# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///

"""
End-to-end tests for fuzzsearch.
Validates that reported matches have correct k-mer lengths and mismatch counts.
"""

import subprocess
import tempfile
import sys
import gzip
import shutil
from pathlib import Path


def parse_fasta(filepath):
    """Parse a FASTA file and return dict of {id: sequence}."""
    sequences = {}
    current_id = None
    current_seq = []

    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    sequences[current_id] = "".join(current_seq)
                current_id = line[1:].split()[0]  # Take first word after >
                current_seq = []
            else:
                current_seq.append(line)

        if current_id is not None:
            sequences[current_id] = "".join(current_seq)

    return sequences


def parse_output_tsv(filepath):
    """Parse fuzzsearch output TSV and return list of match dicts."""
    matches = []
    with open(filepath) as f:
        header = f.readline().strip().split("\t")
        for line in f:
            if not line.strip():
                continue
            values = line.strip().split("\t")
            match = dict(zip(header, values))
            # Convert numeric fields
            match["k"] = int(match["k"])  # type: ignore
            match["query_pos"] = int(match["query_pos"])  # type: ignore
            match["reference_pos"] = int(match["reference_pos"])  # type: ignore
            matches.append(match)
    return matches


def count_mismatches(seq1, seq2):
    """Count number of mismatches between two sequences of equal length."""
    if len(seq1) != len(seq2):
        raise ValueError(
            f"Sequences have different lengths: {len(seq1)} vs {len(seq2)}"
        )
    return sum(c1 != c2 for c1, c2 in zip(seq1, seq2))


def run_fuzzsearch(
    fuzzsearch_bin,
    query_file,
    reference_file,
    output_file,
    kmer_lengths,
    max_mismatches,
    threads=1,
    all_hits=False,
):
    """Run fuzzsearch and return True if successful."""
    kmer_str = ",".join(str(k) for k in kmer_lengths)
    cmd = [
        fuzzsearch_bin,
        "-q",
        query_file,
        "-r",
        reference_file,
        "-o",
        output_file,
        "-k",
        kmer_str,
        "-m",
        str(max_mismatches),
        "-t",
        str(threads),
    ]

    if all_hits:
        cmd.append("-a")

    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"fuzzsearch failed with code {result.returncode}")
        print(f"stderr: {result.stderr}")
        return False
    return True


def validate_matches(matches, query_seqs, ref_seqs, max_mismatches):
    """
    Validate that all matches are correct:
    - k-mer extracted from query at query_pos has length k
    - k-mer extracted from reference at reference_pos has length k
    - Number of mismatches between them is <= max_mismatches

    Returns (passed, failed, errors) counts and list of error messages.
    """
    passed = 0
    failed = 0
    errors = []

    for match in matches:
        query_id = match["query_id"]
        ref_id = match["reference_id"]
        k = match["k"]
        query_pos = match["query_pos"]
        ref_pos = match["reference_pos"]

        # Get sequences
        if query_id not in query_seqs:
            errors.append(f"Query ID '{query_id}' not found in query file")
            failed += 1
            continue
        if ref_id not in ref_seqs:
            errors.append(f"Reference ID '{ref_id}' not found in reference file")
            failed += 1
            continue

        query_seq = query_seqs[query_id]
        ref_seq = ref_seqs[ref_id]

        # Bounds check
        if query_pos + k > len(query_seq):
            errors.append(
                f"Query k-mer out of bounds: {query_id} pos={query_pos} k={k} "
                f"seq_len={len(query_seq)}"
            )
            failed += 1
            continue
        if ref_pos + k > len(ref_seq):
            errors.append(
                f"Reference k-mer out of bounds: {ref_id} pos={ref_pos} k={k} "
                f"seq_len={len(ref_seq)}"
            )
            failed += 1
            continue

        # Extract k-mers
        query_kmer = query_seq[query_pos : query_pos + k]
        ref_kmer = ref_seq[ref_pos : ref_pos + k]

        # Count mismatches
        num_mismatches = count_mismatches(query_kmer, ref_kmer)

        if num_mismatches > max_mismatches:
            errors.append(
                f"Too many mismatches: query={query_id} ref={ref_id} k={k} "
                f"query_pos={query_pos} ref_pos={ref_pos} "
                f"query_kmer='{query_kmer}' ref_kmer='{ref_kmer}' "
                f"mismatches={num_mismatches} max_allowed={max_mismatches}"
            )
            failed += 1
        else:
            passed += 1

    return passed, failed, errors


class TestFuzzsearch:
    """Test cases for fuzzsearch."""

    def __init__(self, fuzzsearch_bin, test_data_dir, output_dir):
        self.fuzzsearch_bin = fuzzsearch_bin
        self.test_data_dir = Path(test_data_dir)
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(exist_ok=True)
        self.passed = 0
        self.failed = 0

    def _print_result(self, test_name, success, message=""):
        if success:
            print(f"✓ {test_name}")
            self.passed += 1
        else:
            print(f"✗ {test_name}")
            if message:
                print(f"  {message}")
            self.failed += 1

    def test_exact_matches(self):
        """Test that exact matches (m=0) are correctly reported."""
        query_file = self.test_data_dir / "query.fasta"
        ref_file = self.test_data_dir / "reference.fasta"
        output_file = self.output_dir / "test_exact.tsv"

        kmer_lengths = [4, 6]
        max_mismatches = 0

        if not run_fuzzsearch(
            self.fuzzsearch_bin,
            str(query_file),
            str(ref_file),
            str(output_file),
            kmer_lengths,
            max_mismatches,
            all_hits=True,
        ):
            self._print_result("test_exact_matches", False, "fuzzsearch failed to run")
            return

        query_seqs = parse_fasta(query_file)
        ref_seqs = parse_fasta(ref_file)
        matches = parse_output_tsv(output_file)

        passed, failed, errors = validate_matches(
            matches, query_seqs, ref_seqs, max_mismatches
        )

        if failed > 0:
            self._print_result(
                "test_exact_matches",
                False,
                f"{failed} invalid matches:\n  " + "\n  ".join(errors[:5]),
            )
        else:
            self._print_result(
                "test_exact_matches", True, f"({passed} matches validated)"
            )

    def test_fuzzy_matches(self):
        """Test that fuzzy matches (m>0) have correct mismatch counts."""
        query_file = self.test_data_dir / "query.fasta"
        ref_file = self.test_data_dir / "reference.fasta"
        output_file = self.output_dir / "test_fuzzy.tsv"

        kmer_lengths = [4, 6]
        max_mismatches = 2

        if not run_fuzzsearch(
            self.fuzzsearch_bin,
            str(query_file),
            str(ref_file),
            str(output_file),
            kmer_lengths,
            max_mismatches,
            all_hits=True,
        ):
            self._print_result("test_fuzzy_matches", False, "fuzzsearch failed to run")
            return

        query_seqs = parse_fasta(query_file)
        ref_seqs = parse_fasta(ref_file)
        matches = parse_output_tsv(output_file)

        passed, failed, errors = validate_matches(
            matches, query_seqs, ref_seqs, max_mismatches
        )

        if failed > 0:
            self._print_result(
                "test_fuzzy_matches",
                False,
                f"{failed} invalid matches:\n  " + "\n  ".join(errors[:5]),
            )
        else:
            self._print_result(
                "test_fuzzy_matches", True, f"({passed} matches validated)"
            )

    def test_no_false_positives(self):
        """Test with a query that should have no matches."""
        # Create a temporary query file with a sequence that shouldn't match
        query_file = self.output_dir / "nomatch_query.fasta"
        ref_file = self.test_data_dir / "reference.fasta"
        output_file = self.output_dir / "test_nomatch.tsv"

        # Write a query with characters unlikely to match
        with open(query_file, "w") as f:
            f.write(">NOMATCH\n")
            f.write("WWWWWWWWWWWWWWWWWWWW\n")  # Tryptophan-only, unlikely in test refs

        kmer_lengths = [6]
        max_mismatches = 0

        if not run_fuzzsearch(
            self.fuzzsearch_bin,
            str(query_file),
            str(ref_file),
            str(output_file),
            kmer_lengths,
            max_mismatches,
            all_hits=True,
        ):
            self._print_result(
                "test_no_false_positives", False, "fuzzsearch failed to run"
            )
            return

        matches = parse_output_tsv(output_file)

        if len(matches) == 0:
            self._print_result("test_no_false_positives", True)
        else:
            self._print_result(
                "test_no_false_positives",
                False,
                f"Expected 0 matches, got {len(matches)}",
            )

    def test_kmer_length_relationship(self):
        """Test that smaller k-mers produce >= matches than larger k-mers."""
        query_file = self.test_data_dir / "query.fasta"
        ref_file = self.test_data_dir / "reference.fasta"

        max_mismatches = 1
        results = {}

        for k in [4, 6, 8]:
            output_file = self.output_dir / f"test_k{k}.tsv"
            if not run_fuzzsearch(
                self.fuzzsearch_bin,
                str(query_file),
                str(ref_file),
                str(output_file),
                [k],
                max_mismatches,
                all_hits=True,
            ):
                self._print_result(
                    "test_kmer_length_relationship",
                    False,
                    f"fuzzsearch failed for k={k}",
                )
                return

            matches = parse_output_tsv(output_file)
            results[k] = len(matches)

        # k=4 should have >= matches than k=6 >= k=8
        if results[4] >= results[6] >= results[8]:
            self._print_result(
                "test_kmer_length_relationship",
                True,
                f"(k=4: {results[4]}, k=6: {results[6]}, k=8: {results[8]})",
            )
        else:
            self._print_result(
                "test_kmer_length_relationship",
                False,
                f"Expected k=4 >= k=6 >= k=8, got: k=4={results[4]}, k=6={results[6]}, k=8={results[8]}",
            )

    def test_mismatch_count_relationship(self):
        """Test that higher mismatch tolerance produces >= matches."""
        query_file = self.test_data_dir / "query.fasta"
        ref_file = self.test_data_dir / "reference.fasta"

        kmer_lengths = [6]
        results = {}

        for m in [0, 1, 2]:
            output_file = self.output_dir / f"test_m{m}.tsv"
            if not run_fuzzsearch(
                self.fuzzsearch_bin,
                str(query_file),
                str(ref_file),
                str(output_file),
                kmer_lengths,
                m,
                all_hits=True,
            ):
                self._print_result(
                    "test_mismatch_count_relationship",
                    False,
                    f"fuzzsearch failed for m={m}",
                )
                return

            matches = parse_output_tsv(output_file)
            results[m] = len(matches)

        # m=2 should have >= matches than m=1 >= m=0
        if results[2] >= results[1] >= results[0]:
            self._print_result(
                "test_mismatch_count_relationship",
                True,
                f"(m=0: {results[0]}, m=1: {results[1]}, m=2: {results[2]})",
            )
        else:
            self._print_result(
                "test_mismatch_count_relationship",
                False,
                f"Expected m=2 >= m=1 >= m=0, got: m=0={results[0]}, m=1={results[1]}, m=2={results[2]}",
            )

    def test_index_reuse(self):
        """Test that index files are created and reused."""
        query_file = self.test_data_dir / "query.fasta"
        ref_file = self.test_data_dir / "reference.fasta"
        output_file = self.output_dir / "test_index.tsv"

        index_file = Path(str(ref_file) + ".fuzz.index")
        ref_ids_file = Path(str(ref_file) + ".fuzz.ref_ids")

        # Remove existing index files
        if index_file.exists():
            index_file.unlink()
        if ref_ids_file.exists():
            ref_ids_file.unlink()

        # First run - should create index
        if not run_fuzzsearch(
            self.fuzzsearch_bin,
            str(query_file),
            str(ref_file),
            str(output_file),
            [6],
            0,
            all_hits=True,
        ):
            self._print_result("test_index_reuse", False, "First run failed")
            return

        if not index_file.exists() or not ref_ids_file.exists():
            self._print_result("test_index_reuse", False, "Index files not created")
            return

        # Get modification time
        mtime_before = index_file.stat().st_mtime

        # Second run - should reuse index
        if not run_fuzzsearch(
            self.fuzzsearch_bin,
            str(query_file),
            str(ref_file),
            str(output_file),
            [6],
            0,
            all_hits=True,
        ):
            self._print_result("test_index_reuse", False, "Second run failed")
            return

        mtime_after = index_file.stat().st_mtime

        if mtime_before == mtime_after:
            self._print_result("test_index_reuse", True)
        else:
            self._print_result(
                "test_index_reuse", False, "Index was rebuilt unexpectedly"
            )

    def test_best_hit_only(self):
        """Test default behavior: outputs only best hit per k-mer."""
        query_file = self.test_data_dir / "query.fasta"
        ref_file = self.test_data_dir / "reference.fasta"
        output_all = self.output_dir / "test_all_hits.tsv"
        output_best = self.output_dir / "test_best_hit.tsv"

        kmer_lengths = [6]
        max_mismatches = 2

        # Run with all hits
        if not run_fuzzsearch(
            self.fuzzsearch_bin,
            str(query_file),
            str(ref_file),
            str(output_all),
            kmer_lengths,
            max_mismatches,
            all_hits=True,
        ):
            self._print_result("test_best_hit_only", False, "All hits run failed")
            return

        # Run with best hit only (default)
        if not run_fuzzsearch(
            self.fuzzsearch_bin,
            str(query_file),
            str(ref_file),
            str(output_best),
            kmer_lengths,
            max_mismatches,
            all_hits=False,
        ):
            self._print_result("test_best_hit_only", False, "Best hit run failed")
            return

        matches_all = parse_output_tsv(output_all)
        matches_best = parse_output_tsv(output_best)

        # Validate that best hit matches are valid
        query_seqs = parse_fasta(query_file)
        ref_seqs = parse_fasta(ref_file)

        passed, failed, errors = validate_matches(
            matches_best, query_seqs, ref_seqs, max_mismatches
        )

        if failed > 0:
            self._print_result(
                "test_best_hit_only",
                False,
                f"{failed} invalid best hit matches:\n  " + "\n  ".join(errors[:5]),
            )
            return

        # Best hit should have fewer or equal matches than all hits
        if len(matches_best) > len(matches_all):
            self._print_result(
                "test_best_hit_only",
                False,
                f"Best hit has more matches ({len(matches_best)}) than all hits ({len(matches_all)})",
            )
            return

        # Every k-mer position should have at most 1 best hit
        kmer_positions = {}
        for match in matches_best:
            key = (match["query_id"], match["k"], match["query_pos"])
            kmer_positions[key] = kmer_positions.get(key, 0) + 1

        max_hits_per_kmer = max(kmer_positions.values()) if kmer_positions else 0
        if max_hits_per_kmer > 1:
            self._print_result(
                "test_best_hit_only",
                False,
                f"Found k-mer with {max_hits_per_kmer} hits (expected 1 or 0)",
            )
            return

        self._print_result(
            "test_best_hit_only",
            True,
            f"({len(matches_best)} best hits vs {len(matches_all)} all hits)",
        )

    def test_gzipped_files(self):
        """Test end-to-end with gzipped query and reference files."""
        query_file = self.test_data_dir / "query.fasta"
        ref_file = self.test_data_dir / "reference.fasta"

        # Create gzipped versions
        query_gz = self.output_dir / "query.fasta.gz"
        ref_gz = self.output_dir / "reference.fasta.gz"

        with open(query_file, "rb") as f_in:
            with gzip.open(query_gz, "wb") as f_out:
                shutil.copyfileobj(f_in, f_out)

        with open(ref_file, "rb") as f_in:
            with gzip.open(ref_gz, "wb") as f_out:
                shutil.copyfileobj(f_in, f_out)

        # Run with uncompressed files
        output_uncompressed = self.output_dir / "test_uncompressed.tsv"
        kmer_lengths = [4, 6]
        max_mismatches = 1

        if not run_fuzzsearch(
            self.fuzzsearch_bin,
            str(query_file),
            str(ref_file),
            str(output_uncompressed),
            kmer_lengths,
            max_mismatches,
            all_hits=True,
        ):
            self._print_result("test_gzipped_files", False, "Uncompressed run failed")
            return

        # Run with gzipped files
        output_compressed = self.output_dir / "test_compressed.tsv"

        if not run_fuzzsearch(
            self.fuzzsearch_bin,
            str(query_gz),
            str(ref_gz),
            str(output_compressed),
            kmer_lengths,
            max_mismatches,
            all_hits=True,
        ):
            self._print_result("test_gzipped_files", False, "Gzipped run failed")
            return

        # Parse both outputs
        matches_uncompressed = parse_output_tsv(output_uncompressed)
        matches_compressed = parse_output_tsv(output_compressed)

        # Validate gzipped matches
        query_seqs = parse_fasta(query_file)
        ref_seqs = parse_fasta(ref_file)

        passed, failed, errors = validate_matches(
            matches_compressed, query_seqs, ref_seqs, max_mismatches
        )

        if failed > 0:
            self._print_result(
                "test_gzipped_files",
                False,
                f"{failed} invalid matches with gzipped files:\n  "
                + "\n  ".join(errors[:5]),
            )
            return

        # Compare results: should be identical
        if len(matches_uncompressed) != len(matches_compressed):
            self._print_result(
                "test_gzipped_files",
                False,
                f"Different number of matches: uncompressed={len(matches_uncompressed)}, "
                f"gzipped={len(matches_compressed)}",
            )
            return

        # Convert to sets for comparison (order may differ)
        matches_set_uncompressed = {
            (
                m["query_id"],
                m["reference_id"],
                m["k"],
                m["query_pos"],
                m["reference_pos"],
            )
            for m in matches_uncompressed
        }
        matches_set_compressed = {
            (
                m["query_id"],
                m["reference_id"],
                m["k"],
                m["query_pos"],
                m["reference_pos"],
            )
            for m in matches_compressed
        }

        if matches_set_uncompressed == matches_set_compressed:
            self._print_result(
                "test_gzipped_files",
                True,
                f"({len(matches_compressed)} matches, identical to uncompressed)",
            )
        else:
            diff_count = len(
                matches_set_uncompressed.symmetric_difference(matches_set_compressed)
            )
            self._print_result(
                "test_gzipped_files",
                False,
                f"Results differ: {diff_count} non-matching entries",
            )

    def run_all(self):
        """Run all tests and return exit code."""
        print("=" * 50)
        print("  FuzzSearch Python Tests")
        print("=" * 50)
        print()

        self.test_known_matches()
        self.test_exact_matches()
        self.test_fuzzy_matches()
        self.test_no_false_positives()
        self.test_kmer_length_relationship()
        self.test_mismatch_count_relationship()
        self.test_index_reuse()
        self.test_best_hit_only()
        self.test_gzipped_files()

        print()
        print("=" * 50)
        total = self.passed + self.failed
        print(f"Results: {self.passed}/{total} tests passed")

        if self.failed > 0:
            print(f"\033[91m{self.failed} test(s) failed\033[0m")
            return 1
        else:
            print("\033[92mAll tests passed!\033[0m")
            return 0

    def test_known_matches(self):
        reference_sequences = {
            "ref1": "ACDEFGHIKLMNPQRSTVWY",
            "ref2": "AAABBBCCCDDDEEE",
        }
        k = 10
        queries = {
            "query1": "ACDEFGHIKL",  # Exact match in ref1
            "query2": "AAABBBCCCD",  # Exact match in ref2
            "query3": "ACDEGGHIKL",  # 1 mismatch in ref1
            "query4": "ZZZZZZZZZZ",  # No match
            "query5": "BBBCXXDDDE",  # 2 mismatch in ref2
        }
        max_mismatches = 2
        expected_results = {
            "query1": [("ref1", 0, 0)],
            "query2": [("ref2", 0, 0)],
            "query3": [("ref1", 0, 1)],
            "query4": [],
            "query5": [("ref2", 3, 2)],
        }

        with tempfile.TemporaryDirectory() as tempdir:
            query_file = Path(tempdir) / "known_query.fasta"
            ref_file = Path(tempdir) / "known_reference.fasta"
            output_file = Path(tempdir) / "known_output.tsv"
            # Write query FASTA
            with open(query_file, "w") as f:
                for qid, seq in queries.items():
                    f.write(f">{qid}\n{seq}\n")
            # Write reference FASTA
            with open(ref_file, "w") as f:
                for rid, seq in reference_sequences.items():
                    f.write(f">{rid}\n{seq}\n")
            # Run fuzzsearch
            if not run_fuzzsearch(
                self.fuzzsearch_bin,
                str(query_file),
                str(ref_file),
                str(output_file),
                [k],
                max_mismatches,
                all_hits=True,
            ):
                self._print_result(
                    "test_known_matches", False, "fuzzsearch failed to run"
                )
                return
            matches = parse_output_tsv(output_file)
            # Organize matches by query_id
            actual_results = {}
            for match in matches:
                qid = match["query_id"]
                rid = match["reference_id"]
                rpos = match["reference_pos"]
                qpos = match["query_pos"]
                num_mismatches = count_mismatches(
                    queries[qid][qpos : qpos + k],
                    reference_sequences[rid][rpos : rpos + k],
                )
                actual_results.setdefault(qid, []).append((rid, rpos, num_mismatches))
            # Validate results
            all_passed = True
            for qid, expected in expected_results.items():
                actual = actual_results.get(qid, [])
                if sorted(expected) != sorted(actual):
                    all_passed = False
                    self._print_result(
                        "test_known_matches",
                        False,
                        f"Query {qid}: expected {expected}, got {actual}",
                    )
            if all_passed:
                self._print_result("test_known_matches", True)


def main():
    # Determine paths
    script_dir = Path(__file__).parent
    project_dir = script_dir.parent

    fuzzsearch_bin = project_dir / "build" / "fuzzsearch"
    test_data_dir = script_dir / "data"
    output_dir = script_dir / "output"

    if not fuzzsearch_bin.exists():
        print(f"Error: fuzzsearch binary not found at {fuzzsearch_bin}")
        print("Please build the project first: cd build && cmake .. && make")
        sys.exit(1)

    if not test_data_dir.exists():
        print(f"Error: test data directory not found at {test_data_dir}")
        sys.exit(1)

    tests = TestFuzzsearch(str(fuzzsearch_bin), test_data_dir, output_dir)
    sys.exit(tests.run_all())


if __name__ == "__main__":
    main()
