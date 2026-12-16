# pdbe_sifts

Python package to run the [SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/) (Structure Integration with Function, Taxonomy and Sequences) pipeline locally.

Developed at [EMBL-EBI](https://www.ebi.ac.uk/) by the [PDBe](https://www.ebi.ac.uk/pdbe/) team.

---

## What is SIFTS?

SIFTS provides residue-level mappings between structures and sequences. This package automates the full pipeline:

1. **Build** a reference sequence database (MMseqs2 or BLASTP)
2. **Align** structure sequences against it to identify the best match per entity (≥ 90% identity by default) according to the SIFTS scoring function
3. **Generate** precise residue- and segment-level structure-sequence mappings via local alignment (FASTA36 `lalign36`)
4. **Store** results in a DuckDB database and per-entry CSV files
5. **Export** mappings back into annotated mmCIF files

The pipeline also works for structures that are not from the PDB and sequences
that are not from UniProt. Accessions that UniProt doesn't know get a dataset
score of 0, so their hits are ranked by the adjusted and taxonomy scores.

---

## Installation

**Requirements:** Python ≥ 3.10 · 16 GB RAM minimum (32 GB+ recommended for large datasets)

Besides the Python package, the pipeline calls these external tools, which
must be on `PATH`:

| Tool | Purpose |
|------|---------|
| [MMseqs2](https://github.com/soedinglab/MMseqs2) (`mmseqs`) | Fast global sequence search |
| [FASTA36](https://fasta.bioch.virginia.edu/wrpearson/fasta/) (`lalign36`) | Local pairwise alignment |
| [BLAST+](https://blast.ncbi.nlm.nih.gov/) (`blastp`, `makeblastdb`) | Optional alternative to MMseqs2, used with `--tool blastp` |

The simplest way to get everything is a
[micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html)
environment with the tools from conda-forge and bioconda:

```bash
micromamba create -n sifts -c conda-forge -c bioconda python=3.13 pip mmseqs2 fasta3 blast
micromamba activate sifts
pip install pdbe-sifts
```

`conda` and `mamba` accept the same arguments if you already use one of them.
If you install the tools another way, you can run `pip install pdbe-sifts` to
get this package. If you are on Windows, please use the Windows Subsystem for
Linux.

### Docker

The [`pdbegroup/sifts`](https://hub.docker.com/r/pdbegroup/sifts) image on
DockerHub has `pdbe_sifts` and all the tools above. Each release is tagged
with its version, without the leading `v` (for example `pdbegroup/sifts:1.0.4`),
and `latest` points to the most recent release:

```bash
docker pull pdbegroup/sifts:latest
```

The container's working directory is `/data`, so `BASE_DIR/.sifts` lives
there. Mount a host folder on it to keep the downloaded data, caches and
results:

```bash
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD:/data" pdbegroup/sifts \
  pdbe_sifts --help
```

---

## Quickstart

The [quickstart notebook](https://github.com/PDBeurope/SIFTS/blob/master/notebooks/quickstart.ipynb)
walks through the whole pipeline on one PDB entry, with the CLI command and
the Python code for each step: downloading the prerequisites, building the
reference database, sequence match, segment generation, loading the segments
into DuckDB and annotating the mmCIF file. To run it yourself, download
`notebooks/quickstart.ipynb` from the repository.

[Advanced usage](https://github.com/PDBeurope/SIFTS/blob/master/docs/advanced.md)
covers what the notebook leaves out: partial prerequisite downloads, your own
reference sequences and taxonomy mappings, BLASTP, tuning the search, many
entries at once and supplying UniProt metadata from a file.

---

## Working directory

Every command keeps its downloads, caches and default database under
`BASE_DIR/.sifts/`. `BASE_DIR` is the current directory unless you pass
`--base-dir` **before** the command name:

```bash
pdbe_sifts --base-dir /data/sifts COMMAND [options]
```

Use the same base directory for every step, so later steps find what earlier
steps created.

```
BASE_DIR/
└── .sifts/
    ├── downloads/   # uniprot_pdb.tsv.gz and taxdump.tar.gz (download_prereqs)
    ├── data/        # uniprot_pdb.duckdb, ete4/taxa.sqlite and
    │                # three_to_one_letter_mapping.csv (download_prereqs)
    ├── database/    # sp.db* reference database files (build_db default)
    └── cache/       # UniProt entries and CCD components, fetched on demand
```

The pipeline results (sequence match, segments and annotated mmCIF files) go
to the output directories you pass to each command.

---

## CLI reference

Run `pdbe_sifts COMMAND --help`, or see the
[CLI reference](https://github.com/PDBeurope/SIFTS/blob/master/docs/cli.md),
for every option.

| Command | Description |
|---------|-------------|
| `pdbe_sifts download_prereqs` | Download the UniProt–PDB cross-references, the NCBI taxonomy database and the CCD mapping |
| `pdbe_sifts prepare_build_db` | Download UniProtKB (Swiss-Prot, TrEMBL or both) or copy a FASTA file, and prepare the taxonomy mapping for `build_db` |
| `pdbe_sifts create_tax_file` | Create an accession-to-taxid TSV from UniProtKB FASTA headers |
| `pdbe_sifts build_db` | Build a reference sequence database (MMseqs2 or BLAST) from a FASTA file |
| `pdbe_sifts fasta_build` | Extract entity sequences from mmCIF files into a FASTA file |
| `pdbe_sifts sequence_match` | Align structure sequences against the reference database and score the hits into DuckDB |
| `pdbe_sifts segments` | Generate SIFTS segment and residue mappings for a **single** mmCIF entry |
| `pdbe_sifts db_load` | Bulk-load the segment and residue CSV files into DuckDB |
| `pdbe_sifts update_ccd_mapping` | Regenerate the CCD three-to-one letter mapping if a newer CCD is available |
| `pdbe_sifts sifts2mmcif` | Write the SIFTS mappings into an mmCIF file |
| `pdbe_sifts seq2seq` | Align the canonical deposited sequence against the coordinate sequence |

---

## Python API

The pipeline classes can be used directly in Python scripts without going
through the CLI. See the
[Python API guide](https://github.com/PDBeurope/SIFTS/blob/master/docs/api.md)
for examples of each step and links to the reference pages.

---

## Outputs

### Sequence match

Under `OUTPUT_DIR/{tool}_{input_name}/`:

| File | Format | Content |
|------|--------|---------|
| `{input_name}.fasta` | FASTA | Query sequences, one per polypeptide entity |
| `hits_{input_name}.tsv` | TSV | Raw MMseqs2 / BLASTP alignment hits |
| `hits.duckdb` | DuckDB | Scored target sequence candidates per structure entity (`hits` table) |

### Segment generation

Per entry, in the output directory of `segments`:

| File | Format | Content |
|------|--------|---------|
| `{entry}_seg.csv.gz` | CSV (gzip) | One row per contiguous aligned range (structure ↔ sequence positions, identity, conflicts, chimera flag) |
| `{entry}_res.csv.gz` | CSV (gzip) | One row per mapped structure residue (auth seq id, sequence position, one-letter codes, observed flag) |
| `{entry}_nf90_seg.csv.gz` | CSV (gzip) | Segment file written instead of `{entry}_seg.csv.gz` with `--nf90` (no residue file in that mode) |
| `{entry}_delta.csv.gz` | CSV (gzip) | UniProt mapping changes compared with the previous segment file in the same directory (written when the mapping changes) |

After `db_load`, the segments and residues are also in the DuckDB tables
`sifts_xref_segment` and `sifts_xref_residue`.

### Annotated mmCIF files

In the output directory of `sifts2mmcif`:

| File | Format | Content |
|------|--------|---------|
| `{entry}_sifts_updated.cif.gz` | mmCIF (gzip) | The input mmCIF file with the SIFTS categories added |
| `{entry}_sifts_only.cif.gz` | mmCIF (gzip) | Only the SIFTS categories: `_pdbx_sifts_unp_segments`, `_pdbx_sifts_xref_db` and the SIFTS items of `_atom_site` |
| `{entry}_delta_{MM-DD}.csv.gz` | CSV (gzip) | Mapping changes compared with the previous `{entry}_sifts_only.cif.gz` in the output directory (or in `-p`), dated with the next release date; skipped with `-T` |

---

## Environment variables

| Variable | Default | Description |
|----------|---------|-------------|
| `SIFTS_LOG_LEVEL` | `INFO` | Logging verbosity: `DEBUG`, `INFO`, `WARNING`, `ERROR`, `CRITICAL`. The `--log-level` option overrides it. |
| `SIFTS_N_PROC` | auto | Number of parallel lalign36 alignment jobs. Defaults to the CPUs available to the process; set it to cap CPU use. |
| `SIFTS_NO_CACHE_ALL` | unset | If set (any value), disables the UniProt pickle cache and always fetches from the REST API. |
| `SLURM_CPUS_PER_TASK` | unset | Set by SLURM in a job allocation. When present, it is the number of available CPUs, which `SIFTS_N_PROC` defaults to. |

---

## Development setup

The development environment is pinned in `conda-lock.yml` for linux-64,
linux-aarch64 and osx-arm64. It contains the runtime dependencies, the external
tools, and the test, lint and docs tooling.

```bash
git clone https://github.com/PDBeurope/SIFTS
cd SIFTS

micromamba create -n sifts-dev -f conda-lock.yml --category main --category dev --category docs
micromamba activate sifts-dev

pip install --no-deps --no-build-isolation -e .
pre-commit install
```

Run the tests:

```bash
pytest
```

Preview the docs:

```bash
mkdocs serve
```

Build the Docker image from your checkout. The [Dockerfile](https://github.com/PDBeurope/SIFTS/blob/master/Dockerfile)
installs the runtime environment from `conda-lock.yml`:

```bash
docker build . -t sifts
```

To change a dependency, edit `pyproject.toml` (the Python packages are
listed under `[project]`, the conda-only tools and Python version under
`[tool.conda-lock.dependencies]`), then refresh the lock file:

```bash
conda-lock lock --micromamba -f pyproject.toml -e dev -e docs
```

The pre-commit hooks keep generated files in sync:

- `conda-lock` runs the same command, so a commit that changes
  `pyproject.toml` without updating `conda-lock.yml` fails.
- `argparse_to_md` regenerates the [CLI reference](https://github.com/PDBeurope/SIFTS/blob/master/docs/cli.md)
  (`docs/cli.md`) from the argument parser in `src/pdbe_sifts/cli.py`. Edit
  the parser, not the generated section.

---

## Authors

EMBL-EBI PDBe team: Adam Bellaiche, Preeti Choudhary, Sreenath Sasidharan Nair, Jennifer Fleming, Sameer Velankar

## Publications

- Bellaiche, A., Choudhary, P., Nair, S., Harrus, D., Yu, C. W., Tanweer, S. A., Evans, G. L., Lo, S. W., Martin, M. J., Fleming, J. R., & Velankar, S. (2026). PDBe‐SIFTS: An open‐source tool for Structure Integration with Function, Taxonomy, and Sequences, featuring improved alignment, scoring scheme, and accelerated search. Protein Science, 35(11). https://doi.org/10.1002/pro.70819

- Dana, J. M., Gutmanas, A., Tyagi, N., Qi, G., O’Donovan, C., Martin, M., & Velankar, S. (2018). SIFTS: updated Structure Integration with Function, Taxonomy and Sequences resource allows 40-fold increase in coverage of structure-based annotations for proteins. Nucleic Acids Research, 47(D1), D482–D489. https://doi.org/10.1093/nar/gky1114

- Velankar, S., Dana, J. M., Jacobsen, J., van Ginkel, G., Gane, P. J., Luo, J., Oldfield, T. J., O’Donovan, C., Martin, M.-J., & Kleywegt, G. J. (2012). SIFTS: Structure Integration with Function, Taxonomy and Sequences resource. Nucleic Acids Research, 41(D1), D483–D489. https://doi.org/10.1093/nar/gks1258

## License

Apache-2.0
