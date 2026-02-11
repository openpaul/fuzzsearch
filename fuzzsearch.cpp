#include <atomic>
#include <cereal/archives/binary.hpp>
#include <cereal/types/string.hpp>
#include <cereal/types/vector.hpp>
#include <chrono>
#include <condition_variable>
#include <filesystem>
#include <fstream>
#include <getopt.h>
#include <iostream>
#include <map>
#include <mutex>
#include <queue>
#include <ranges>
#include <seqan3/alphabet/aminoacid/aa27.hpp>
#include <seqan3/alphabet/views/all.hpp>
#include <seqan3/core/debug_stream.hpp>
#include <seqan3/io/sequence_file/all.hpp>
#include <seqan3/search/configuration/all.hpp>
#include <seqan3/search/fm_index/bi_fm_index.hpp>
#include <seqan3/search/search.hpp>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <thread>
#include <unordered_set>
#include <vector>
#include <cstdio>

using seqan3::operator""_aa27;

// Define a type for amino acid sequence file input
using sequence_file_in_t =
    seqan3::sequence_file_input<seqan3::sequence_file_input_default_traits_aa>;
// The value type of a sequence record, which owns its data (unlike the
// reference type returned by the iterator)
using sequence_record_value_t = typename sequence_file_in_t::value_type;
using sequence_record_t = sequence_record_value_t;

// Indexing types
using alphabet_t = seqan3::aa27;
using text_t = std::vector<std::vector<alphabet_t>>;
using bi_index_t =
    seqan3::bi_fm_index<alphabet_t, seqan3::text_layout::collection>;

// Helper functions for index caching
std::string get_index_filename(const std::string &reference_file) {
  return reference_file + ".fuzz.index";
}

std::string get_ref_ids_filename(const std::string &reference_file) {
  return reference_file + ".fuzz.ref_ids";
}

// Helper class to handle reading from potentially gzipped files
class FileReader {
private:
  std::ifstream file_stream;
  FILE* pipe_handle = nullptr;
  std::istream* stream_ptr = nullptr;
  bool is_pipe = false;

public:
  FileReader(const std::string& path) {
    // Check if file is gzipped by extension
    bool is_gzipped = (path.length() >= 3 && 
                       path.substr(path.length() - 3) == ".gz");
    
    if (is_gzipped) {
      // Use pipe from gzip to decompress
      std::string command = "gzip -dc " + path;
      pipe_handle = popen(command.c_str(), "r");
      if (!pipe_handle) {
        throw std::runtime_error("Failed to open gzipped file: " + path);
      }
      is_pipe = true;
    } else {
      file_stream.open(path);
      if (!file_stream) {
        throw std::runtime_error("Failed to open file: " + path);
      }
      stream_ptr = &file_stream;
    }
  }

  ~FileReader() {
    if (pipe_handle) {
      pclose(pipe_handle);
    }
  }

  bool getline(std::string& line) {
    if (is_pipe) {
      if (!pipe_handle) return false;
      char buffer[65536];
      if (fgets(buffer, sizeof(buffer), pipe_handle)) {
        line = buffer;
        // Remove trailing newline if present
        if (!line.empty() && line.back() == '\n') {
          line.pop_back();
        }
        return true;
      }
      return false;
    } else {
      return static_cast<bool>(std::getline(*stream_ptr, line));
    }
  }

  explicit operator bool() const {
    if (is_pipe) {
      return pipe_handle != nullptr;
    } else {
      return stream_ptr && stream_ptr->good();
    }
  }
};

void fast_read_aa_fasta(const std::string &path, std::vector<std::string> &ids,
                        text_t &sequences) {
  FileReader reader(path);
  if (!reader)
    throw std::runtime_error("Failed to open reference file: " + path);

  std::string line, current_id, current_seq;
  size_t sequence_count = 0;
  size_t duplicates_skipped = 0;
  auto start_time = std::chrono::steady_clock::now();
  
  // Track seen IDs and sequences to prevent duplicates
  std::unordered_set<std::string> seen_ids;
  std::unordered_set<std::string> seen_sequences;

  while (reader.getline(line)) {
    if (line.empty())
      continue;

    if (line[0] == '>') {
      if (!current_id.empty()) {
        // Check for duplicate ID
        if (seen_ids.count(current_id) > 0) {
          std::cerr << "Warning: Duplicate ID found and skipped: " << current_id << std::endl;
          current_id.clear();
          current_seq.clear();
          duplicates_skipped++;
          continue;
        }
        
        // Check for duplicate sequence
        if (seen_sequences.count(current_seq) > 0) {
          std::cerr << "Warning: Duplicate sequence found and skipped for ID: " << current_id << std::endl;
          current_id.clear();
          current_seq.clear();
          duplicates_skipped++;
          continue;
        }
        
        std::vector<seqan3::aa27> seq;
        seq.reserve(current_seq.size());
        for (char c : current_seq)
          seq.push_back(seqan3::assign_char_to(c, seqan3::aa27{}));

        sequences.push_back(std::move(seq));
        ids.push_back(current_id);
        seen_ids.insert(current_id);
        seen_sequences.insert(std::move(current_seq));
        sequence_count++;

        if ((sequence_count & ((1 << 17) - 1)) == 0) {
          auto now = std::chrono::steady_clock::now();
          auto elapsed =
              std::chrono::duration_cast<std::chrono::seconds>(now - start_time)
                  .count();
          std::cout << "Processed " << sequence_count << " sequences in "
                    << elapsed << " s. "
                    << "ETA for 100M: "
                    << (elapsed * 100000000 / sequence_count / 60) << " min.\n";
        }
        current_id.clear();
        current_seq.clear();
      }

      current_id = line.substr(1);
      auto pos = current_id.find(' ');
      if (pos != std::string::npos) {
        current_id = current_id.substr(0, pos);
      }
    } else {
      current_seq += line;
    }
  }

  if (!current_id.empty()) {
    // Check for duplicate ID
    if (seen_ids.count(current_id) == 0 && seen_sequences.count(current_seq) == 0) {
      std::vector<seqan3::aa27> seq;
      seq.reserve(current_seq.size());
      for (char c : current_seq)
        seq.push_back(seqan3::assign_char_to(c, seqan3::aa27{}));
      sequences.push_back(std::move(seq));
      ids.push_back(std::move(current_id));
    } else {
      std::cerr << "Warning: Duplicate found and skipped for final sequence ID: " << current_id << std::endl;
      duplicates_skipped++;
    }
  }

  std::cout << "Read " << sequences.size() << " sequences from reference file";
  if (duplicates_skipped > 0) {
    std::cout << " (" << duplicates_skipped << " duplicates skipped)";
  }
  std::cout << "." << std::endl;
}

bool is_index_newer_than_reference(const std::string &index_file,
                                   const std::string &reference_file) {
  if (!std::filesystem::exists(index_file))
    return false;

  auto index_time = std::filesystem::last_write_time(index_file);
  // maybe reference was moved bc its large in that case return true but send a
  // warning
  if (!std::filesystem::exists(reference_file)) {
    std::cerr
        << "Warning: Reference file does not exist, assuming index is valid."
        << std::endl;
    return true;
  }
  auto ref_time = std::filesystem::last_write_time(reference_file);

  return index_time >= ref_time;
}

void save_index(const bi_index_t &index, const std::string &path) {
  std::string index_file = get_index_filename(path);

  std::cout << "Saving index to: " << index_file << std::endl;

  // Save index
  {
    std::ofstream os{index_file, std::ios::binary};
    cereal::BinaryOutputArchive oarchive{os};
    oarchive(index);
  }

  std::cout << "Index saved successfully" << std::endl;
}

void load_index(bi_index_t &index, const std::string &path) {
  std::string index_file = get_index_filename(path);

  if (!std::filesystem::exists(index_file)) {
    throw std::runtime_error("Index file does not exist.");
  }

  if (!is_index_newer_than_reference(index_file, path)) {
    throw std::runtime_error("Index is older than reference file.");
  }

  std::cout << "Loading existing index from: " << index_file << std::endl;

  try {
    // Load index
    {
      std::ifstream is{index_file, std::ios::binary};
      cereal::BinaryInputArchive iarchive{is};
      iarchive(index);
    }

    std::cout << "Index loaded successfully" << std::endl;
  } catch (const std::exception &e) {
    throw std::runtime_error("Error loading index: " + std::string(e.what()));
  }
}

void save_ref_ids(const std::vector<std::string> &ref_ids,
                  const std::string &path) {
  std::string ref_ids_file = get_ref_ids_filename(path);

  std::cout << "Saving reference IDs to: " << ref_ids_file << std::endl;

  // Save reference IDs
  {
    std::ofstream os{ref_ids_file, std::ios::binary};
    cereal::BinaryOutputArchive oarchive{os};
    oarchive(ref_ids);
  }

  std::cout << "Reference IDs saved successfully" << std::endl;
}

void load_ref_ids(std::vector<std::string> &ref_ids, const std::string &path) {
  std::string ref_ids_file = get_ref_ids_filename(path);

  if (!std::filesystem::exists(ref_ids_file)) {
    throw std::runtime_error("Reference IDs file does not exist.");
  }

  try {
    // Load reference IDs
    {
      std::ifstream is{ref_ids_file, std::ios::binary};
      cereal::BinaryInputArchive iarchive{is};
      iarchive(ref_ids);
    }

    std::cout << "Reference IDs loaded successfully (" << ref_ids.size()
              << " sequences)" << std::endl;
  } catch (const std::exception &e) {
    throw std::runtime_error("Error loading reference IDs: " +
                             std::string(e.what()));
  }
}

// A batch of sequences (ID and sequence)
using sequence_batch_t = std::vector<sequence_record_t>;

// Thread-safe bounded queue for sequence batches
template <typename T> class thread_safe_queue {
private:
  mutable std::mutex mtx;
  std::queue<T> data_queue;
  std::condition_variable data_cond;
  std::condition_variable space_cond;
  size_t max_size;
  bool finished = false;

public:
  thread_safe_queue(size_t max_size) : max_size(max_size) {}

  void push(T data) {
    std::unique_lock<std::mutex> lock(mtx);
    space_cond.wait(
        lock, [this] { return data_queue.size() < max_size || finished; });
    if (finished)
      return;
    data_queue.push(std::move(data));
    data_cond.notify_one();
  }

  bool try_pop(T &value) {
    std::unique_lock<std::mutex> lock(mtx);
    data_cond.wait(lock, [this] { return !data_queue.empty() || finished; });
    if (data_queue.empty() && finished) {
      return false;
    }
    value = std::move(data_queue.front());
    data_queue.pop();
    space_cond.notify_one();
    return true;
  }

  void done() {
    std::lock_guard<std::mutex> lock(mtx);
    finished = true;
    data_cond.notify_all();
    space_cond.notify_all();
  }
};

struct Config {
  std::string query_file;
  std::string reference_file;
  std::string output_file;
  std::vector<int> kmer_lengths = {8, 12, 18};
  int max_mismatches = 3;
  size_t batch_size = 10000;
  bool index = false; // Only build index then quit
  bool help = false;
  int threads = 1;
  bool all_hits = false; // false = best hit only (default), true = all hits
};

void print_usage(const char *program_name) {
  std::cout
      << "Usage: " << program_name << " [OPTIONS]\n"
      << "Options:\n"
      << "  -q, --query FILE        Query proteome FASTA file (gzipped or uncompressed)\n"
      << "  -r, --reference FILE    Reference proteome FASTA file (gzipped or uncompressed)\n"
      << "  -o, --output FILE       Output TSV file (required for search, not used with -i)\n"
      << "  -k, --kmer-lengths LIST Comma-separated kmer lengths (default: "
         "8,12,18)\n"
      << "  -m, --max-mismatches N  Maximum mismatches allowed (default: 3)\n"
      << "  -b, --batch-size N      Number of query sequences to process in a "
         "batch (default: 10000)\n"
      << "  -i, --index             Only build index and exit (optional)\n"
      << "  -t, --threads N         Number of threads to use (default: 1)\n"
      << "  -a, --all-hits          Output all hits (default: best hit only)\n"
      << "  -h, --help              Show this help message\n"
      << "\nExample:\n"
      << "  " << program_name
      << " -q query.fasta.gz -r reference.fasta.gz -o output.tsv -k 8,12,18 -m 3 -t 4 -a\n"
      << "  " << program_name
      << " -r reference.fasta.gz -i  # Build index only\n";
}

Config parse_arguments(int argc, char **argv) {
  Config config;

  static struct option long_options[] = {
      {"query", required_argument, 0, 'q'},
      {"reference", required_argument, 0, 'r'},
      {"output", required_argument, 0, 'o'},
      {"kmer-lengths", required_argument, 0, 'k'},
      {"max-mismatches", required_argument, 0, 'm'},
      {"batch-size", required_argument, 0, 'b'},
      {"index", no_argument, 0, 'i'}, // Only build index then quit
      {"help", no_argument, 0, 'h'},
      {"threads", required_argument, 0, 't'},
      {"all-hits", no_argument, 0, 'a'},
      {0, 0, 0, 0}};

  int c;
  while ((c = getopt_long(argc, argv, "q:r:o:k:m:b:t:iah", long_options,
                          nullptr)) != -1) {
    switch (c) {
    case 'q':
      config.query_file = optarg;
      break;
    case 'r':
      config.reference_file = optarg;
      break;
    case 'o':
      config.output_file = optarg;
      break;
    case 'k': {
      config.kmer_lengths.clear();
      std::string lengths_str = optarg;
      size_t pos = 0;
      while (pos < lengths_str.length()) {
        size_t comma_pos = lengths_str.find(',', pos);
        if (comma_pos == std::string::npos)
          comma_pos = lengths_str.length();
        config.kmer_lengths.push_back(
            std::stoi(lengths_str.substr(pos, comma_pos - pos)));
        pos = comma_pos + 1;
      }
      break;
    }
    case 'm':
      config.max_mismatches = std::stoi(optarg);
      break;
    case 'b':
      config.batch_size = std::stoul(optarg);
      break;
    case 'i':
      config.index = true;
      break;
    case 'h':
      config.help = true;
      break;
    case 't':
      config.threads = std::stoi(optarg);
      break;
    case 'a':
      config.all_hits = true;
      break;
    default:
      std::cerr << "Unknown option\n";
      exit(1);
    }
  }

  return config;
}

void worker_function(thread_safe_queue<sequence_batch_t> &queue,
                     thread_safe_queue<std::string> &output_queue,
                     const bi_index_t &index,
                     const std::vector<std::string> &ref_ids,
                     const std::vector<int> &kmer_lengths, int max_mismatches,
                     bool all_hits,
                     std::atomic<size_t> &processed_count) {
  // Pre-compute search configuration
  // Note: No parallel config here - workers already run in parallel threads
  auto search_cfg_base =
      seqan3::search_cfg::max_error_total{seqan3::search_cfg::error_count{
          static_cast<uint8_t>(max_mismatches)}} |
      seqan3::search_cfg::max_error_substitution{
          seqan3::search_cfg::error_count{
              static_cast<uint8_t>(max_mismatches)}} |
      seqan3::search_cfg::max_error_insertion{
          seqan3::search_cfg::error_count{0}} |
      seqan3::search_cfg::max_error_deletion{
          seqan3::search_cfg::error_count{0}};
  
  // Use dynamic hit configuration for optimal performance
  // Best hit only (default): use hit_single_best (most efficient)
  // All hits: use hit_all (return everything)
  seqan3::search_cfg::hit dynamic_hit_cfg = all_hits
      ? seqan3::search_cfg::hit{seqan3::search_cfg::hit_all{}}
      : seqan3::search_cfg::hit{seqan3::search_cfg::hit_single_best{}};
  
  auto search_cfg = search_cfg_base | dynamic_hit_cfg;

  sequence_batch_t batch;
  while (queue.try_pop(batch)) {
    std::stringstream local_output;
    for (const auto &record : batch) {
      auto query_id = record.id();
      auto pos = query_id.find(' ');
      if (pos != std::string::npos)
        query_id = query_id.substr(0, pos);
      const auto &query_seq = record.sequence();

      for (int k : kmer_lengths) {
        if (query_seq.size() < static_cast<size_t>(k))
          continue;

        // Zero-allocation k-mer generation using C++20 views/ranges
        // Create sliding windows of size k over the sequence - NO allocations!
        auto kmers_view = query_seq | std::views::slide(static_cast<size_t>(k));

        // Search using the view directly
        auto results = seqan3::search(kmers_view, index, search_cfg);

        // Output results (seqan3 already handles best hit vs all hits via config)
        for (auto result : results) {
          // result.query_id() IS the k-mer position in the sequence
          size_t query_pos = result.query_id();
          size_t ref_idx = result.reference_id();
          size_t ref_pos = result.reference_begin_position();

          local_output << query_id << "\t" << ref_ids[ref_idx] << "\t" << k
                       << "\t" << query_pos << "\t" << ref_pos << "\n";
        }
      }
      processed_count++;
    }

    // Push output to dedicated writer thread - no lock contention!
    if (local_output.tellp() > 0) {
      output_queue.push(local_output.str());
    }
  }
}

void progress_reporter(
    const std::atomic<size_t> &processed_count, const bool &finished,
    const std::chrono::steady_clock::time_point &start_time) {
  while (!finished) {
    std::this_thread::sleep_for(std::chrono::seconds(10));
    auto now = std::chrono::steady_clock::now();
    auto elapsed_seconds =
        std::chrono::duration_cast<std::chrono::seconds>(now - start_time)
            .count();
    std::cerr << "Processed " << processed_count.load() << " sequences in "
              << elapsed_seconds << " seconds." << std::endl;
  }
}

int main(int argc, char **argv) {
  auto start_time = std::chrono::steady_clock::now();
  Config config = parse_arguments(argc, argv);

  if (config.help) {
    print_usage(argv[0]);
    return 0;
  }

  // For index-only mode, we only need reference file
  if (config.index) {
    if (config.reference_file.empty()) {
      std::cerr << "Error: Reference file (-r) is required for index building\n";
      print_usage(argv[0]);
      return 1;
    }
  } else {
    // For search mode, we need all three files
    if (config.query_file.empty() || config.reference_file.empty() || 
        config.output_file.empty()) {
      std::cerr << "Error: Query (-q), reference (-r), and output (-o) files are required\n";
      print_usage(argv[0]);
      return 1;
    }
  }

  std::string index_path = get_index_filename(config.reference_file);
  std::string ref_ids_path = get_ref_ids_filename(config.reference_file);
  bi_index_t index;
  std::vector<std::string> ref_ids;

  bool index_exists = std::filesystem::exists(index_path);
  bool ref_ids_exists = std::filesystem::exists(ref_ids_path);
  if (index_exists && ref_ids_exists) {
    try {
      load_index(index, config.reference_file);
      load_ref_ids(ref_ids, config.reference_file);
    } catch (const std::exception &e) {
      std::cerr << "Error loading index or ref_ids: " << e.what()
                << "\nRebuilding index from reference file..." << std::endl;
      index_exists = false;
    }
  }
  if (!index_exists || !ref_ids_exists) {
    if (!index_exists) {
      std::cout << "Index does not exist or is outdated. Rebuilding index..."
                << std::endl;
    }
    if (!ref_ids_exists) {
      std::cout << "Reference IDs do not exist. Rebuilding reference IDs..."
                << std::endl;
    }
    std::cout << "Building index from " << config.reference_file << std::endl;

    text_t ref_sequences;

    std::cout << "Reading sequences from " << config.reference_file
              << std::endl;

    auto start_time = std::chrono::steady_clock::now();
    size_t sequence_count = 0;
    fast_read_aa_fasta(config.reference_file, ref_ids, ref_sequences);

    index = bi_index_t{ref_sequences};

    save_index(index, config.reference_file);
    save_ref_ids(ref_ids, config.reference_file);
    // exit if only index flag passed
    std::cout << "Index built successfully with " << ref_sequences.size()
              << " sequences." << std::endl;
  }

  std::cout << "Index and reference IDs loaded successfully." << std::endl;
  if (config.index) {
    std::cout << "Indexing complete. Exiting." << std::endl;
    return 0;
  }
  std::cout << "========================================================="
            << std::endl;
  std::cout << "Starting search" << std::endl;

  std::ofstream out_stream(config.output_file);
  if (!out_stream) {
    std::cerr << "Error: Could not open output file " << config.output_file
              << std::endl;
    return 1;
  }
  out_stream << "query_id\treference_id\tk\tquery_pos\treference_pos\n";

  // Simplified threading: one worker thread per available CPU
  int num_threads = config.threads;
  if (num_threads <= 0) {
    num_threads = std::thread::hardware_concurrency();
  }
  std::cout << "Using " << num_threads << " worker threads." << std::endl;

  // Create bounded queues
  size_t max_queue_size = 100 * num_threads;
  std::cout << "Input queue max size: " << max_queue_size << " batches"
            << std::endl;
  thread_safe_queue<sequence_batch_t> queue(max_queue_size);
  thread_safe_queue<std::string> output_queue(max_queue_size *
                                              2); // Larger for buffering
  std::vector<std::thread> threads;
  std::atomic<size_t> processed_count = 0;
  bool finished_progress = false;

  // Start worker threads
  for (int i = 0; i < num_threads; ++i) {
    threads.emplace_back(worker_function, std::ref(queue),
                         std::ref(output_queue), std::cref(index),
                         std::cref(ref_ids), std::cref(config.kmer_lengths),
                         config.max_mismatches, config.all_hits,
                         std::ref(processed_count));
  }

  // Start dedicated writer thread - eliminates lock contention!
  std::thread writer_thread([&]() {
    std::string output_batch;
    size_t batches_since_flush = 0;
    while (output_queue.try_pop(output_batch)) {
      out_stream << output_batch;

      // Flush every 50 batches
      batches_since_flush++;
      if (batches_since_flush >= 50) {
        out_stream.flush();
        batches_since_flush = 0;
      }
    }
    out_stream.flush(); // Final flush
  });

  std::thread progress_thread(progress_reporter, std::ref(processed_count),
                              std::ref(finished_progress),
                              std::cref(start_time));

  {
    sequence_file_in_t query_fin{config.query_file};
    sequence_batch_t current_batch;

    for (auto &record : query_fin) {
      current_batch.push_back(std::move(record));
      if (current_batch.size() >= config.batch_size) {
        queue.push(std::move(current_batch));
        current_batch.clear();
      }
    }
    if (!current_batch.empty()) {
      queue.push(std::move(current_batch));
    }
  }

  queue.done();

  for (auto &t : threads) {
    t.join();
  }

  // Signal writer thread that workers are done
  output_queue.done();
  writer_thread.join();

  finished_progress = true;
  progress_thread.join();

  auto end_time = std::chrono::steady_clock::now();
  auto elapsed_seconds =
      std::chrono::duration_cast<std::chrono::seconds>(end_time - start_time)
          .count();
  std::cout << "Total execution time: " << elapsed_seconds << " seconds."
            << std::endl;

  return 0;
}
