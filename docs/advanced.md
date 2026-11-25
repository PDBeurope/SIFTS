# Advanced usage

The [quickstart notebook](quickstart.ipynb) runs the pipeline on one PDB entry
with the default settings. This page covers the options it leaves out. See the
[CLI reference](cli.md) for every option of every command.

The examples run from one directory, which is then `BASE_DIR` for every
command (see [Working directory](index.md#working-directory)).

## Prerequisites

`pdbe_sifts download_prereqs` downloads all the prerequisites. To download
only some of them, pass one or more of:

- `--unp-pdb-xref`: the SIFTS UniProt–PDB cross-reference file, and the
  DuckDB index built from it
- `--ncbi-tax-db`: the NCBI taxonomy database
- `--ccd`: the Chemical Component Dictionary, to generate the three-to-one
  letter mapping

Files that already exist are skipped. Pass `--force` to download them again.

The CCD changes more often than the other prerequisites. To refresh the
three-to-one letter mapping only when PDBe has published a newer CCD, run:

```bash
pdbe_sifts update_ccd_mapping
```

## Reference sequences

`build_db` needs a FASTA file with the reference sequences and a taxonomy
mapping file. `prepare_build_db` creates both:

```bash
pdbe_sifts prepare_build_db \
  --output-fasta /my/path/to/myfile.fasta.gz \
  --output-tax-mapping /my/path/to/taxonomy_mapping.tsv
```

Without `--input-fasta`, it downloads the UniProtKB/Swiss-Prot FASTA file.
With `--input-fasta`, it copies the given FASTA file instead, compressing or
decompressing it to match the extension of `--output-fasta`. An existing
output FASTA file is kept unless you pass `--force`.

If the FASTA file is already where you want it and you only need the taxonomy
mapping, create the mapping without copying or downloading anything:

```bash
pdbe_sifts create_tax_file \
  --input-fasta /my/path/to/myfile.fasta.gz \
  --output-tax-mapping /my/path/to/taxonomy_mapping.tsv
```

Both commands accept plain and gzip-compressed FASTA files. The headers must
follow the UniProtKB `sp|...` or `tr|...` format and contain `OX=<taxid>`. The
mapping file has no header and one `ACCESSION<TAB>TAXID` row per compatible
FASTA header.

### Other FASTA header formats

For sequences that are not from UniProtKB, write the taxonomy mapping
yourself: one `sequence_id<TAB>tax_id` row per sequence, with no header row.
Pass it to `build_db` with `-t`.

Accessions that UniProt doesn't know get a dataset score of 0, so their hits
are ranked by the adjusted and taxonomy scores only.

## BLASTP instead of MMseqs2

MMseqs2 is the default search tool. To use BLASTP, install BLAST+ (for
example with `micromamba install -c conda-forge -c bioconda blast`) and pass `--tool blastp`
to both `build_db` and `sequence_match`:

```bash
pdbe_sifts build_db -i myfile.fasta -t taxonomy_mapping.tsv --tool blastp
pdbe_sifts sequence_match -i 1abc.cif --tool blastp
```

MMseqs2 reads gzip-compressed FASTA files; BLAST+ needs an uncompressed one.

## Tuning the search

These `sequence_match` options change how the search runs:

| Option | Default | Description |
|--------|---------|-------------|
| `--mmseqs-sensitivity` | 5.7 | MMseqs2 sensitivity, 1–7.5: higher finds more distant hits, more slowly |
| `--mmseqs-min-seq-id` | 0.9 | Minimum sequence identity, 0–1, of the MMseqs2 hits to keep |
| `--mmseqs-db-load-mode` | 0 | MMseqs2 database load mode (2 = memory-mapped) |
| `--mmseqs-prefilter-mode` | 0 | MMseqs2 prefilter mode (0 = k-mer, 1 = ungapped, 2 = none); use 1 for single-query searches |
| `--blastp-evalue` | 10.0 | BLASTP e-value cut-off |

BLASTP hits are always filtered at 90% sequence identity.

`build_db` has one MMseqs2 option, `--mmseqs-index-subset`, which leaves parts
out of the MMseqs2 index (0–7, default 0). Use 2 to skip the prefiltering
data when you only search single queries.

## Many entries

`sequence_match` also takes a text file with one mmCIF path per line, and
searches all their sequences together:

```bash
pdbe_sifts sequence_match -i entries.txt --threads 8
```

The results go to `./mmseqs_entries/`, named after the input file.
`--batch-size` sets how many mmCIF files are read per batch (default:
100,000).

`segments` handles one entry at a time. Run it once per entry, with the same
output directory, then load the whole directory with `db_load`:

```bash
while read -r cif; do
  pdbe_sifts segments -i "$cif" -o ./segments -d ./mmseqs_entries/hits.duckdb
done < entries.txt

pdbe_sifts db_load -i ./segments -d ./mmseqs_entries/hits.duckdb
```

## UniProt metadata

The SIFTS score includes a dataset score based on whether each UniProt
accession is in Swiss-Prot or TrEMBL and on its annotation score.
`sequence_match` fetches them from the UniProt REST API for every accession in
the hits. To skip those requests, pass a CSV file with `--unp-csv-file`:

```csv
accession,provenance,annotation_score
P29373,Swiss-Prot,5
A0A024R161,TrEMBL,2
```

The file needs a header row and the columns `accession`, `provenance`
(`Swiss-Prot` or `TrEMBL`) and `annotation_score`. Accessions missing from it
are still fetched from UniProt.
