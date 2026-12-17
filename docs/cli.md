# CLI Reference

All commands are invoked as `pdbe_sifts [global options] COMMAND [options]`.
Run `pdbe_sifts COMMAND --help` for the same information in the terminal.

The section below is generated from the argument parser in
`src/pdbe_sifts/cli.py` by [argparse_to_md](https://github.com/igrr/argparse_to_md).
Do not edit it by hand: change the parser and run `pre-commit run argparse_to_md`.

<!-- argparse_to_md:pdbe_sifts.cli:build_parser:subheading_level=2:pad_lists=1 -->
## Usage:
```
pdbe_sifts [-h] [--version] [--log-level {DEBUG,INFO,WARNING,ERROR,CRITICAL}] [--base-dir BASE_DIR]
           COMMAND ...
```
PDBe SIFTS mapping pipeline.

Positional arguments:

- `COMMAND`: Command to run. See 'pdbe_sifts COMMAND --help' for its options.

Optional arguments:

- `--version`: show program's version number and exit
- `--log-level {DEBUG,INFO,WARNING,ERROR,CRITICAL}`: Set the logging verbosity level. Overrides the SIFTS_LOG_LEVEL environment variable.
- `--base-dir BASE_DIR`: Path to the base directory for all files created by PDBe-SIFTS including the cache and database directories. Defaults to the current working directory.

## Usage of `download_prereqs`:

```
pdbe_sifts download_prereqs [-h] [--unp-pdb-xref] [--ncbi-tax-db] [--ccd] [--force] [--progress]
```
Downloads the SIFTS prerequisite files.

Optional arguments of `download_prereqs`:

- `--unp-pdb-xref`: SIFTS UniProt to PDB cross-reference file, uniprot_pdb.tsv.gz, from PDBe FTP.
- `--ncbi-tax-db`: SIFTS NCBI taxonomy database, through ETE4 toolkit.
- `--ccd`: SIFTS Complete Chemical Component Dictionary, components.cif, from PDBe FTP.
- `--force`: Overwrite existing files.
- `--progress`: Show progress bars on stderr while downloading files.

## Usage of `prepare_build_db`:

```
pdbe_sifts prepare_build_db [-h] [--input-fasta INPUT_FASTA | --dataset {swissprot,trembl,all}]
                            --output-fasta OUTPUT_FASTA --output-tax-mapping OUTPUT_TAX_MAPPING
                            [--mirror {ebi,uniprot,expasy}] [--force] [--progress]
```
Prepare FASTA and taxonomy mapping inputs for target database creation. Downloads a UniProtKB dataset (Swiss-Prot by default) when no input FASTA is provided.

Required arguments of `prepare_build_db`:

- `--output-fasta OUTPUT_FASTA`: Destination FASTA path (.gz).
- `--output-tax-mapping OUTPUT_TAX_MAPPING`: Destination ACCESSION-to-taxid TSV path.

Optional arguments of `prepare_build_db`:

- `--input-fasta INPUT_FASTA`: Existing UniProtKB FASTA file (.fasta or .fasta.gz) to use instead of downloading one. Cannot be combined with --dataset.
- `--dataset {swissprot,trembl,all}`: UniProtKB dataset to download from the current release: swissprot (reviewed, ~90 MB), trembl (unreviewed, ~40 GB) or all (both). Each file is checked against the MD5 checksum in RELEASE.metalink. The release version is recorded in <output-fasta>.release.json, and the metalink is kept as <output-fasta>.RELEASE.metalink. Default: swissprot. Cannot be combined with --input-fasta.
- `--mirror {ebi,uniprot,expasy}`: UniProt mirror to download --dataset from: ebi (UK, ftp.ebi.ac.uk), uniprot (US, ftp.uniprot.org) or expasy (Switzerland, ftp.expasy.org). The release version and MD5 checksums are read from the same mirror. Default: ebi. Cannot be combined with --input-fasta.
- `--force`: Overwrite an existing output FASTA. Without it, an existing download is kept, and must be of the same --dataset.
- `--progress`: Show progress bars on stderr: for each --dataset download, and for reading the FASTA file to write the taxonomy mapping, with either --dataset or --input-fasta.

## Usage of `create_tax_file`:

```
pdbe_sifts create_tax_file [-h] --input-fasta INPUT_FASTA --output-tax-mapping OUTPUT_TAX_MAPPING
                           [--progress]
```
Create an ACCESSION-to-taxid TSV from UniProtKB FASTA headers.

Required arguments of `create_tax_file`:

- `--input-fasta INPUT_FASTA`: Input UniProtKB FASTA file (.fasta or .fasta.gz).
- `--output-tax-mapping OUTPUT_TAX_MAPPING`: Destination ACCESSION-to-taxid TSV path.

Optional arguments of `create_tax_file`:

- `--progress`: Show a progress bar on stderr while reading the FASTA file.

## Usage of `build_db`:

```
pdbe_sifts build_db [-h] [--mmseqs-index-subset INT] -i INPUT_FILE [-o OUTPUT_PATH]
                    -t TAX_MAPPING_FILE [--tool TOOL] [--threads THREADS]
```
Create a reference target database that alignment tools can search against.

Required arguments of `build_db`:

- `-i INPUT_FILE`, `--input-file INPUT_FILE`: Path to the input FASTA file (with at least one sequence).
- `-t TAX_MAPPING_FILE`, `--tax-mapping-file TAX_MAPPING_FILE`: File mapping sequence identifiers to taxonomic identifiers.

Optional arguments of `build_db`:

- `-o OUTPUT_PATH`, `--output-path OUTPUT_PATH`: Path prefix for the target database files. Defaults to BASE_DIR/.sifts/database/sp.db.
- `--tool TOOL`: Tool to use for database creation ('mmseqs' or 'blastp'). Default: mmseqs.
- `--threads THREADS`: Number of CPU threads to use.

MMseqs2 index options of `build_db`:

- `--mmseqs-index-subset INT`: MMseqs2 createindex --index-subset bit flags (0-7): 1 = no headers, 2 = no prefiltering data, 4 = no aligned sequences. Use 2 for single-query searches. Default: 0.

## Usage of `sequence_match`:

```
pdbe_sifts sequence_match [-h] [--mmseqs-sensitivity FLOAT] [--mmseqs-min-seq-id FLOAT]
                          [--mmseqs-db-load-mode {0,1,2,3}] [--mmseqs-prefilter-mode {0,1,2}]
                          [--blastp-evalue FLOAT] -i INPUT_FILE [-o OUTPUT_DIR] [-d DB_FILE]
                          [--tool TOOL] [--unp-csv-file UNP_CSV_FILE] [--threads THREADS]
                          [--batch-size BATCH_SIZE] [--tax-tsv TAX_TSV]
```
Run alignment and scoring to generate SIFTS sequence matches. pdb_cross_references per UniProt accession are read from the local DuckDB index built by `pdbe_sifts download_prereqs`.

Required arguments of `sequence_match`:

- `-i INPUT_FILE`, `--input-file INPUT_FILE`: Input file: a single mmCIF (.cif / .cif.gz), a FASTA (.fasta / .fa / .faa), or a text file listing mmCIF paths (.txt).

Optional arguments of `sequence_match`:

- `-o OUTPUT_DIR`, `--output-dir OUTPUT_DIR`: Directory where all results will be written. Defaults to BASE_DIR.
- `-d DB_FILE`, `--db-file DB_FILE`: Path to the preformatted sequence database (MMseqs or BLAST). Defaults to BASE_DIR/.sifts/database/sp.db.
- `--tool TOOL`: Alignment tool to use ('mmseqs' or 'blastp'). Default: mmseqs.
- `--unp-csv-file UNP_CSV_FILE`: Optional CSV with pre-fetched UniProt metadata (columns: accession, provenance, annotation_score). pdb_cross_references are populated separately from the local DuckDB index built by `pdbe_sifts download_prereqs`.
- `--threads THREADS`: Number of CPU threads to use for parsing and searches.
- `--batch-size BATCH_SIZE`: Number of CIF files to process per batch when using a .txt list (default: 100000).
- `--tax-tsv TAX_TSV`: Optional TSV file overriding query_tax_id per (entry, entity) (columns: entry, entity, tax_id).

MMseqs2 search options of `sequence_match`:

- `--mmseqs-sensitivity FLOAT`: MMseqs2 sensitivity, 1-7.5 (higher is more sensitive and slower). Default: 5.7.
- `--mmseqs-min-seq-id FLOAT`: MMseqs2 minimum sequence identity, 0-1. Default: 0.9.
- `--mmseqs-db-load-mode {0,1,2,3}`: MMseqs2 database load mode (2 = memory-mapped). Default: 0.
- `--mmseqs-prefilter-mode {0,1,2}`: MMseqs2 prefilter mode (0 = k-mer, 1 = ungapped, 2 = none). Use 1 for single-query searches. Default: 0.

BLASTP options of `sequence_match`:

- `--blastp-evalue FLOAT`: BLASTP e-value cut-off for saving hits. Default: 10.0.

## Usage of `fasta_build`:

```
pdbe_sifts fasta_build [-h] -i INPUT_FILE -o OUTPUT_DIR [--threads THREADS]
                       [--batch-size BATCH_SIZE]
```
Build a query FASTA from mmCIF files.

Required arguments of `fasta_build`:

- `-i INPUT_FILE`, `--input-file INPUT_FILE`: Input file (.cif, .cif.gz, .fasta, .fa, .faa, or .txt list of CIF paths).
- `-o OUTPUT_DIR`, `--output-dir OUTPUT_DIR`: Directory where the generated FASTA will be written.

Optional arguments of `fasta_build`:

- `--threads THREADS`: Number of parallel workers for .txt list processing (default: 1).
- `--batch-size BATCH_SIZE`: Number of CIF files per batch for .txt list processing (default: 100000).

## Usage of `segments`:

```
pdbe_sifts segments [-h] -i INPUT_CIF -o OUTPUT_DIR [-d DB_FILE] [--nf90] [--no-connectivity]
                    [-m MAPPING] [--entry ENTRY] [--tax-tsv TAX_TSV]
```
Generate SIFTS segments for a single mmCIF entry.

Required arguments of `segments`:

- `-i INPUT_CIF`, `--input-cif INPUT_CIF`: Input CIF file (.cif / .cif.gz).
- `-o OUTPUT_DIR`, `--output-dir OUTPUT_DIR`: Output directory for CSV files.

Optional arguments of `segments`:

- `-d DB_FILE`, `--db-file DB_FILE`: DuckDB file path. Optional when -m/--mapping is provided.
- `--nf90`: Enable UniRef90 mode (default: False).
- `--no-connectivity`: Disable connectivity mode (default: enabled).
- `-m MAPPING`, `--mapping MAPPING`: Path to a custom FASTA mapping with headers >{entry_id}|{auth_asym_id}|{sequence_id}[|{name}].
- `--entry ENTRY`: PDB entry ID. If omitted, derived from _entry.id in the CIF.
- `--tax-tsv TAX_TSV`: Optional TSV file overriding the taxonomy ID per entity (columns: entity_id, tax_id).

## Usage of `db_load`:

```
pdbe_sifts db_load [-h] -i INPUT_DIR -d DUCKDB
```
Bulk-load segment/residue CSVs from segments generation into DuckDB.

Required arguments of `db_load`:

- `-i INPUT_DIR`, `--input-dir INPUT_DIR`: Directory containing the {entry}_seg.csv.gz and {entry}_res.csv.gz files written by the segments command.
- `-d DUCKDB`, `--duckdb DUCKDB`: Path to the DuckDB file.

## Usage of `update_ccd_mapping`:

```
pdbe_sifts update_ccd_mapping [-h] [--progress]
```
Check whether the remote CCD file is newer than the cached three_to_one_letter_mapping.csv and regenerate it if so.

Optional arguments of `update_ccd_mapping`:

- `--progress`: Show a progress bar on stderr while downloading the CCD.

## Usage of `sifts2mmcif`:

```
pdbe_sifts sifts2mmcif [-h] [--entry ENTRY] -i INPUT_CIF -o OUTPUT_DIR
                       (-s SIFTS_CSV_DIR | -d DB_FILE) [-T] [-p PREV_RUN_DIR]
```
Inject SIFTS mappings into a mmCIF file.

Required arguments of `sifts2mmcif`:

- `-i INPUT_CIF`, `--input-cif INPUT_CIF`: Input mmCIF file (.cif / .cif.gz).
- `-o OUTPUT_DIR`, `--output-dir OUTPUT_DIR`: Output directory where SIFTS mmCIF files will be written.

Optional arguments of `sifts2mmcif`:

- `--entry ENTRY`: PDB entry ID. If omitted, derived from _entry.id in the CIF.
- `-s SIFTS_CSV_DIR`, `--sifts-csv-dir SIFTS_CSV_DIR`: Flat directory with {entry}_seg.csv.gz / _res.csv.gz.
- `-d DB_FILE`, `--db-file DB_FILE`: DuckDB file path.
- `-T`, `--no-track-changes`: Disable comparison with previous run to track mapping changes.
- `-p PREV_RUN_DIR`, `--prev-run-dir PREV_RUN_DIR`: Compare sifts_only.mmcif from this directory for delta tracking.

## Usage of `seq2seq`:

```
pdbe_sifts seq2seq [-h] -i INPUT_CIF [-e ENTITY_ID] [-c CHAIN_ID] [--sample-fasta SAMPLE_FASTA]
```
Align canonical deposited sequence vs coordinate sequence.

Required arguments of `seq2seq`:

- `-i INPUT_CIF`, `--input-cif INPUT_CIF`: mmCIF file path.

Optional arguments of `seq2seq`:

- `-e ENTITY_ID`, `--entity-id ENTITY_ID`: Entity ID (e.g. 1). Omit to process all polypeptide entities.
- `-c CHAIN_ID`, `--chain-id CHAIN_ID`: Author chain ID (e.g. A). Omit to process all chains.
- `--sample-fasta SAMPLE_FASTA`: FASTA file providing canonical sequences per entity instead of reading from the mmCIF file. Header format: >{entity_id}|{chain_id1},{chain_id2}
<!-- argparse_to_md_end -->
