# fuzzsearch

Fast fuzzy k-mer search for protein sequences. Finds approximate matches between query sequences and a reference database, allowing for mismatches.

## Build

```bash
mkdir build && cd build
cmake ..
make -j
```

Requires a C++20 compiler (GCC 12+). Dependencies (seqan3) are fetched automatically.

## Usage

```bash
# Build index and search
./fuzzsearch -q query.fasta -r reference.fasta -o results.tsv -k 8,12 -m 2 -t 4

# Works with gzipped files too
./fuzzsearch -q query.fasta.gz -r reference.fasta.gz -o results.tsv -k 8,12 -m 2 -t 4

# Build index only (for large references)
./fuzzsearch -r reference.fasta -o dummy -i
```

Options:
- `-q` query FASTA (gzipped or uncompressed)
- `-r` reference FASTA (gzipped or uncompressed)
- `-o` output TSV
- `-k` k-mer lengths (comma-separated)
- `-m` max mismatches
- `-t` threads
- `-i` index only mode

## Output

Tab-separated with columns: `query_id`, `reference_id`, `k`, `query_pos`, `reference_pos`

**Example**
```txt
query_id	reference_id	k	query_pos	reference_pos
QUERY001	REF001	4	3	0
QUERY001	REF003	4	3	1
```

It will output *all* matches. Which can be many millions. But this was the usecase this was made for. If you want to limit to a single one you can modify the source code easily. Change `seqan3::search_cfg::hit_all{};` to `hit_single_best` ([https://docs.seqan.de/seqan3/3.0.2/group__search__configuration.html](https://docs.seqan.de/seqan3/3.0.2/group__search__configuration.html))


## Testing

The end to end test can be run with:

```bash
uv run tests/test_fuzzsearch.py
```


## Todos
- add flag for all vs best hit