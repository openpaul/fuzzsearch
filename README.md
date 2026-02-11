# fuzzsearch

Fast fuzzy k-mer search for protein sequences. Finds approximate matches between query sequences and a reference database, allowing for mismatches.

## Build

```bash
mkdir build && cd build
cmake ..
make -j
```

Requires a C++23 compiler (GCC 13+ or Clang 16+). Dependencies (seqan3) are fetched automatically.

## Usage

```bash
# Build index and search (outputs best hit per k-mer by default)
./fuzzsearch -q query.fasta -r reference.fasta -o results.tsv -k 8,12 -m 2 -t 4

# Output all hits instead of just the best hit
./fuzzsearch -q query.fasta -r reference.fasta -o results.tsv -k 8,12 -m 2 -t 4 -a

# Works with gzipped files too
./fuzzsearch -q query.fasta.gz -r reference.fasta.gz -o results.tsv -k 8,12 -m 2 -t 4

# Build index only (for large references, no output file needed)
./fuzzsearch -r reference.fasta -i
```

Options:
- `-q` query FASTA (gzipped or uncompressed)
- `-r` reference FASTA (gzipped or uncompressed)
- `-o` output TSV (required for search, not used with `-i`)
- `-k` k-mer lengths (comma-separated)
- `-m` max mismatches
- `-t` threads
- `-i` index only mode
- `-a`, `--all-hits` output all hits (default: best hit only)

## Output

Tab-separated with columns: `query_id`, `reference_id`, `k`, `query_pos`, `reference_pos`

**Example**
```txt
query_id	reference_id	k	query_pos	reference_pos
QUERY001	REF001	4	3	0
QUERY001	REF003	4	3	1
```

It will output the **best hit per k-mer** by default (lowest number of errors). Use the `-a` / `--all-hits` flag to output all matches within the error bounds, which can be many millions of matches for large datasets.


## Testing

The end to end test can be run with:

```bash
uv run tests/test_fuzzsearch.py
```
