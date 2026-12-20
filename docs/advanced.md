# Advanced usage

The [quickstart notebook](quickstart.ipynb) runs the pipeline on one PDB entry
with the default settings. This page covers all the other available options.
See the [CLI reference](cli.md) for every option of every command.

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

Files that already exist are skipped, except the three-to-one letter mapping:
the CCD changes more often than the other prerequisites, so `--ccd` checks
whether PDBe has published a newer CCD and regenerates the mapping if so.
Pass `--force` to download everything again.

Pass `--progress` to show a progress bar for file downloads.

## Reference sequences

`build_db` needs a FASTA file with the reference sequences and a taxonomy
mapping file. `prepare_build_db` creates both:

```bash
pdbe_sifts prepare_build_db \
  --output-fasta output/dataset.fasta.gz \
  --output-tax-mapping output/taxonomy_mapping.tsv
```

The FASTA file comes from one of two sources, so `--dataset` and
`--input-fasta` can't be used together:

- **`--dataset`** downloads a UniProtKB dataset from the
  [current release](https://ftp.ebi.ac.uk/pub/databases/uniprot/current_release/knowledgebase/complete/).
  This is the default, with `swissprot`.
- **`--input-fasta`** copies a FASTA file you already have, compressing or
  decompressing it to match the extension of `--output-fasta`.

| `--dataset` | Contents | Download size |
|-------------|----------|---------------|
| `swissprot` (default) | Swiss-Prot: entries reviewed by curators (about 570,000) | ~90 MB |
| `trembl` | TrEMBL: unreviewed, automatically annotated entries (hundreds of millions). It doesn't include Swiss-Prot | ~40 GB |
| `all` | Both, which is all of UniProtKB | ~40 GB |

`prepare_build_db` first reads the release's `RELEASE.metalink` file and
checks each downloaded file against the MD5 checksum it lists. If a checksum
doesn't match, nothing is written. For `all`, it joins both files into
`--output-fasta`. It records the dataset, the UniProt release (for example
`2026_04`), the mirror and the checksums in `<output-fasta>.release.json`,
and keeps the original metalink as `<output-fasta>.RELEASE.metalink`. Both
files are replaced or removed whenever the FASTA file is, so they always
describe the FASTA file next to them.

UniProt publishes each release on three mirrors. Choose one with `--mirror`:

| `--mirror` | Site |
|------------|------|
| `ebi` (default) | `ftp.ebi.ac.uk`, UK |
| `uniprot` | `ftp.uniprot.org`, US |
| `expasy` | `ftp.expasy.org`, Switzerland |

The release version, the checksums and the files all come from the chosen
mirror. On a release day, a mirror can lag behind the others, and this avoids
checking its files against another mirror's checksums.

Pass `--progress` to show progress bars, with `--dataset` or with
`--input-fasta`:

- **Downloads**, with `--dataset`: a bar for each file, with its size, the
  download speed and the time left. It restarts from zero if the download
  starts over (see below).

    ```
    uniprot_sprot.fasta.gz: 100%|██████████| 89.5M/89.5M [01:41<00:00, 924kB/s]
    ```

- **The taxonomy mapping**, in both modes: a bar while the command reads the
  FASTA file to write the mapping, which takes a while for TrEMBL. It counts
  the file on disk, so for a `.gz` file it counts compressed bytes.

The bars are written to stderr, like the log messages. They're off by
default, so that logs from scripts and batch jobs aren't filled with progress
updates.

Downloads are retried, with or without `--progress`. If the connection drops,
the download starts over from the beginning, up to 5 attempts in all, with a
longer wait before each one.

An existing output FASTA file is kept unless you pass `--force`. If it was
downloaded for a different `--dataset`, the command stops with an error,
so a Swiss-Prot file can't be mistaken for all of UniProtKB. When it keeps
the file, it also checks which release the mirror serves now, and warns if
that differs from the recorded release. It never downloads the new release
by itself: pass `--force` for that. If the mirror can't be reached, it keeps
the file and warns that it couldn't check.

To search all of UniProtKB, run:

```bash
pdbe_sifts prepare_build_db --dataset all --progress \
  --output-fasta output/uniprot.fasta.gz \
  --output-tax-mapping output/uniprot2taxid.tsv
pdbe_sifts build_db -i output/uniprot.fasta.gz \
  -t output/uniprot2taxid.tsv --threads 32
```

With `trembl` or `all`, plan for much more of everything than Swiss-Prot
needs. The download needs about twice its size in free disk space while it
runs, or more if `--output-fasta` doesn't end in `.gz` (the file is then
decompressed). `build_db` takes hours and needs hundreds of GB of disk for the
MMseqs2 index. It also needs about 50 GB of memory while it adds the taxonomy
mapping: MMseqs2's `createtaxdb` loads the whole mapping, one entry per
accession, into memory. Run it on a machine with at least 64 GB of RAM.
`sequence_match` re-ranks MMseqs2/BLAST hits according to SiftsScore per entity,
so it makes more UniProt API requests (see [UniProt metadata](#uniprot-metadata)).
TrEMBL hits score lower than Swiss-Prot hits with the same annotation score, so
Swiss-Prot accessions still rank first when both match.

If the FASTA file is already where you want it and you only need the taxonomy
mapping, create the mapping without copying or downloading anything:

```bash
pdbe_sifts create_tax_file \
  --input-fasta /my/path/to/myfile.fasta.gz \
  --output-tax-mapping /my/path/to/taxonomy_mapping.tsv
```

It also accepts `--progress`, to show how much of the FASTA file it has read.

Both commands accept plain and gzip-compressed FASTA files. The headers must
follow the UniProtKB `sp|...` or `tr|...` format and contain `OX=<taxid>`. The
mapping file has no header and contains one `ACCESSION<TAB>TAXID` row per
compatible FASTA header.

### Other FASTA header formats

For sequences that are not from UniProtKB, write the taxonomy mapping
yourself: one `sequence_id<TAB>tax_id` row per sequence, with no header row.
Pass it to `build_db` with `-t`.

Accessions that are not present in UniProt get a UNPDatasetProvenanceScore of 0,
so their hits are ranked by the adjusted and taxonomy scores only.

## BLASTP instead of MMseqs2

MMseqs2 is the default sequence search tool. To use BLASTP, install BLAST+ (for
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

`sequence_match` also takes a text file with one structure model file (in mmCIF
format) path per line, and searches all their sequences together in the target
sequence database:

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

The Bash script above is an example that reads each mmCIF file path from
`entries.txt` and runs `segments`  sequentially, using the same DuckDB database
and output directory. Users can implement their own parallel processing
workflows, such as Python-based multiprocessing or Redis-backed job queues, to
process multiple entries concurrently based on their available computational
resources.

## UniProt metadata

The SIFTS score includes a UNPDatasetProvenanceScore based on whether each
UniProt accession is in Swiss-Prot or TrEMBL and on its annotation score.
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
