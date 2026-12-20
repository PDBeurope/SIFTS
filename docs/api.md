# Python API

The pipeline classes can be used directly in Python scripts without going
through the CLI. Like the CLI, they read their cache and download paths and
their alignment settings from [`pdbe_sifts.config`][pdbe_sifts.config], whose base directory
defaults to the current directory. Call `configure` first to use another base
directory or settings:

```python
from pdbe_sifts import config

settings = config.configure(base_dir="/data/sifts")
```

The examples below use `settings.target_db_path`, the reference database
location that the CLI uses by default (`BASE_DIR/.sifts/database/sp.db`).

## `TargetDb` — Build a reference sequence database

```python
from pdbe_sifts.sequence_match.target_database import TargetDb

TargetDb(
    input_path="uniprot_sprot.fasta.gz",
    output_path=settings.target_db_path,
    tax_mapping_file="taxonomy.tsv",
    tool="mmseqs",  # or "blastp"
    threads=8,
).run()
```

## `FastaBuilder` — Extract sequences from mmCIF files

```python
from pdbe_sifts.sifts_fasta_builder import FastaBuilder

fasta_path = FastaBuilder(
    input_path="1abc.cif",  # or .cif.gz, or a .txt file listing CIF paths
    out_dir="./fasta/",
    threads=4,
).build()
```

## `SiftsSequenceMatch` — Run the alignment and scoring pipeline

```python
from pdbe_sifts.sifts_sequence_match import SiftsSequenceMatch

SiftsSequenceMatch(
    input_file="1abc.cif",  # or .fasta, or a .txt list of CIF paths
    out_dir="./results/",
    db_file=settings.target_db_path,
    tool="mmseqs",  # or "blastp"
    threads=8,
).process()
# → writes 1abc.fasta, hits_1abc.tsv and hits.duckdb under ./results/mmseqs_1abc/
```

## `SiftsAlign` — Generate per-entry segment and residue mappings

```python
from pdbe_sifts.sifts_segments_generation import SiftsAlign

# Mode 1: use the scored hits from sequence match. The with block closes the
# DuckDB connection when it ends.
with SiftsAlign(
    cif_file="1abc.cif",
    out_dir="./segments/",
    db_conn_str="./results/mmseqs_1abc/hits.duckdb",
) as sa:
    sa.process_entry("1abc")

# Mode 2: provide a custom FASTA mapping
with SiftsAlign(
    cif_file="1abc.cif",
    out_dir="./segments/",
    mapping_fasta="custom_seqs.fasta",
) as sa:
    sa.process_entry("1abc")

# → each writes ./segments/1abc_seg.csv.gz and ./segments/1abc_res.csv.gz
```

## `SiftsDB` — Bulk-load segment CSVs into DuckDB

```python
import duckdb
from pdbe_sifts.database.sifts_db_wrapper import SiftsDB

conn = duckdb.connect("./results/mmseqs_1abc/hits.duckdb")
SiftsDB(conn).bulk_load_from_entries("./segments/")
conn.close()
```

## Reference

The [API reference](api_reference.md) documents every module, class and function,
generated from the docstrings. These are the main entry points into it:

### Pipeline classes

| Class | Module | Purpose |
|-------|--------|---------|
| [`SiftsSequenceMatch`][pdbe_sifts.sifts_sequence_match.SiftsSequenceMatch] | `pdbe_sifts.sifts_sequence_match` | Alignment and scoring pipeline |
| [`SiftsAlign`][pdbe_sifts.sifts_segments_generation.SiftsAlign] | `pdbe_sifts.sifts_segments_generation` | Per-entry segment and residue mapping |
| [`FastaBuilder`][pdbe_sifts.sifts_fasta_builder.FastaBuilder] | `pdbe_sifts.sifts_fasta_builder` | Extract protein sequences from structure model (in mmCIF format) files into a FASTA |
| [`TargetDb`][pdbe_sifts.sequence_match.target_database.TargetDb] | `pdbe_sifts.sequence_match.target_database` | Build a MMseqs2 or BLAST reference database |
| [`SiftsDB`][pdbe_sifts.database.sifts_db_wrapper.SiftsDB] | `pdbe_sifts.database.sifts_db_wrapper` | DuckDB schema management and bulk loader |
| [`ExportSIFTSTommCIF`][pdbe_sifts.sifts_to_mmcif.main.ExportSIFTSTommCIF] | `pdbe_sifts.sifts_to_mmcif.main` | Write SIFTS-annotated mmCIF files |

### Internals

| Class | Module | Purpose |
|-------|--------|---------|
| [`Settings`][pdbe_sifts.config.Settings] | `pdbe_sifts.config` | Process-wide paths and alignment settings |
| [`UNP`][pdbe_sifts.unp.unp.UNP] | `pdbe_sifts.unp.unp` | UniProt REST client and isoform resolver |
| [`Entry`][pdbe_sifts.mmcif.entry.Entry] | `pdbe_sifts.mmcif.entry` | Parse a PDB mmCIF file into chain objects |
| [`Chain`][pdbe_sifts.mmcif.chain.Chain] | `pdbe_sifts.mmcif.chain` | Per-chain residue maps and segment data |
| [`Entity`][pdbe_sifts.mmcif.entity.Entity] | `pdbe_sifts.mmcif.entity` | Per-entity sequence and isoform alignment |
| [`AlignmentSearch`][pdbe_sifts.sequence_match.base_alignment_search.AlignmentSearch] | `pdbe_sifts.sequence_match.base_alignment_search` | Abstract base for BLAST/MMseqs2 backends |
| [`BlastP`][pdbe_sifts.sequence_match.blastp.BlastP] | `pdbe_sifts.sequence_match.blastp` | BLAST alignment backend |
| [`MmSearch`][pdbe_sifts.sequence_match.mmseqs_search.MmSearch] | `pdbe_sifts.sequence_match.mmseqs_search` | MMseqs2 alignment backend |
| [`SequenceMatchParser`][pdbe_sifts.sequence_match.sequence_match_parser.SequenceMatchParser] | `pdbe_sifts.sequence_match.sequence_match_parser` | Parse and score raw alignment hits |
| [`EntryMapping`][pdbe_sifts.segments_generation.alignment.helper.EntryMapping] | `pdbe_sifts.segments_generation.alignment.helper` | Per-entry segment/residue alignment orchestrator |
| [`ConnectivityCheck`][pdbe_sifts.segments_generation.connectivity.process_connectivity.ConnectivityCheck] | `pdbe_sifts.segments_generation.connectivity.process_connectivity` | Check and refine segment connectivity |
