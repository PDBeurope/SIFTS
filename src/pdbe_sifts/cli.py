import argparse
import logging
import sys
from dataclasses import replace
from importlib.metadata import PackageNotFoundError
from importlib.metadata import version as metadata_version
from pathlib import Path

from pdbe_sifts import config
from pdbe_sifts.base.log import logger


def _mapping_fasta_path(value: str) -> Path:
    """Return an existing mapping FASTA path for argparse."""
    path = Path(value)
    if not path.is_file():
        raise argparse.ArgumentTypeError(
            f"mapping FASTA file does not exist: {value}"
        )
    return path


def _existing_dir(value: str) -> Path:
    """Return an existing directory path for argparse."""
    path = Path(value)
    if not path.is_dir():
        raise argparse.ArgumentTypeError(f"directory does not exist: {value}")
    return path


def _float_in_range(low: float, high: float):
    """Return an argparse type that accepts a float in [low, high]."""

    def parse(value: str) -> float:
        try:
            number = float(value)
        except ValueError:
            raise argparse.ArgumentTypeError(f"not a number: {value}") from None
        if not low <= number <= high:
            raise argparse.ArgumentTypeError(
                f"must be between {low} and {high}, got {value}"
            )
        return number

    return parse


# argparse dest -> field of config.Settings / MmseqsSettings / BlastpSettings.
# Flags default to None, which means "not given": the value in Settings stays.
_FLAG_TO_SETTING = {
    "output_path": "target_db",  # build_db -o
    "db_file": "target_db",  # sequence_match -d
}
_FLAG_TO_MMSEQS = {
    "mmseqs_sensitivity": "sensitivity",
    "mmseqs_min_seq_id": "min_seq_id",
    "mmseqs_db_load_mode": "db_load_mode",
    "mmseqs_prefilter_mode": "prefilter_mode",
    "mmseqs_index_subset": "index_subset",
}
_FLAG_TO_BLASTP = {
    "blastp_evalue": "evalue",
}


def _picked(args: argparse.Namespace, mapping: dict[str, str]) -> dict:
    """Return the settings for flags this subcommand defines and the user set."""
    return {
        field: value
        for flag, field in mapping.items()
        if (value := getattr(args, flag, None)) is not None
    }


def _configure_from_args(args: argparse.Namespace) -> config.Settings:
    """Apply --base-dir and any setting overrides given on the command line."""
    current = config.get_settings()
    overrides = _picked(args, _FLAG_TO_SETTING)
    if mmseqs := _picked(args, _FLAG_TO_MMSEQS):
        overrides["mmseqs"] = replace(current.mmseqs, **mmseqs)
    if blastp := _picked(args, _FLAG_TO_BLASTP):
        overrides["blastp"] = replace(current.blastp, **blastp)
    return config.configure(base_dir=args.base_dir or Path.cwd(), **overrides)


def _required_group(
    parser: argparse.ArgumentParser,
) -> argparse._ArgumentGroup:
    """Return *parser*'s "Required arguments" group, creating it if needed.

    argparse lists every flag under "options" even when it is required, so
    required flags go in this group instead. It is placed right after the
    positional arguments, so they come first in --help and in docs/cli.md.
    """
    for group in parser._action_groups:
        if group.title == "Required arguments":
            return group
    group = parser.add_argument_group("Required arguments")
    parser._action_groups.remove(group)
    parser._action_groups.insert(1, group)
    return group


def _get_pdbe_sifts_version() -> str:
    """Return the installed package version.

    setuptools-scm derives the version from the latest git tag when the
    package is built or installed. When the package is not installed, for
    example when argparse_to_md imports this module from ``src/``, the version
    is unknown.
    """
    try:
        return metadata_version("pdbe_sifts")
    except PackageNotFoundError:
        return "unknown"


def build_parser() -> argparse.ArgumentParser:
    """Build the ``pdbe_sifts`` argument parser.

    Also used by argparse_to_md to generate ``docs/cli.md``.
    """
    pdbe_sifts_version = _get_pdbe_sifts_version()
    parser = argparse.ArgumentParser(
        prog="pdbe_sifts",
        description="PDBe SIFTS mapping pipeline.",
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"pdbe_sifts {pdbe_sifts_version}",
    )
    parser.add_argument(
        "--log-level",
        default="INFO",
        choices=["DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"],
        help=(
            "Set the logging verbosity level. "
            "Overrides the SIFTS_LOG_LEVEL environment variable."
        ),
    )
    parser.add_argument(
        "--base-dir",
        type=Path,
        default=Path.cwd(),
        help="Path to the base directory for all files created by PDBe-SIFTS "
        "including the cache and database directories. Defaults to the current "
        "working directory.",
    )

    subparsers = parser.add_subparsers(
        dest="command",
        metavar="COMMAND",
        help="Command to run. See 'pdbe_sifts COMMAND --help' for its options.",
    )

    def add_command(
        name: str, summary: str, **kwargs
    ) -> argparse.ArgumentParser:
        """Add a subcommand that shows *summary* in the command list and in
        its own --help."""
        return subparsers.add_parser(
            name, help=summary, description=summary, **kwargs
        )

    # Setting overrides shared by subcommands through parents=[...].
    defaults = config.Settings()

    mmseqs_index_opts = argparse.ArgumentParser(add_help=False)
    mmseqs_index_opts.add_argument_group("MMseqs2 index options").add_argument(
        "--mmseqs-index-subset",
        type=int,
        choices=range(8),
        default=None,
        metavar="INT",
        help=(
            "MMseqs2 createindex --index-subset bit flags (0-7): 1 = no headers, "
            "2 = no prefiltering data, 4 = no aligned sequences. Use 2 for "
            f"single-query searches. Default: {defaults.mmseqs.index_subset}."
        ),
    )

    mmseqs_search_opts = argparse.ArgumentParser(add_help=False)
    group = mmseqs_search_opts.add_argument_group("MMseqs2 search options")
    group.add_argument(
        "--mmseqs-sensitivity",
        type=_float_in_range(1.0, 7.5),
        default=None,
        metavar="FLOAT",
        help=(
            "MMseqs2 sensitivity, 1-7.5 (higher is more sensitive and slower). "
            f"Default: {defaults.mmseqs.sensitivity}."
        ),
    )
    group.add_argument(
        "--mmseqs-min-seq-id",
        type=_float_in_range(0.0, 1.0),
        default=None,
        metavar="FLOAT",
        help=(
            "MMseqs2 minimum sequence identity, 0-1. "
            f"Default: {defaults.mmseqs.min_seq_id}."
        ),
    )
    group.add_argument(
        "--mmseqs-db-load-mode",
        type=int,
        choices=range(4),
        default=None,
        help=(
            "MMseqs2 database load mode (2 = memory-mapped). "
            f"Default: {defaults.mmseqs.db_load_mode}."
        ),
    )
    group.add_argument(
        "--mmseqs-prefilter-mode",
        type=int,
        choices=range(3),
        default=None,
        help=(
            "MMseqs2 prefilter mode (0 = k-mer, 1 = ungapped, 2 = none). Use 1 "
            f"for single-query searches. Default: {defaults.mmseqs.prefilter_mode}."
        ),
    )

    blastp_opts = argparse.ArgumentParser(add_help=False)
    blastp_opts.add_argument_group("BLASTP options").add_argument(
        "--blastp-evalue",
        type=float,
        default=None,
        metavar="FLOAT",
        help=(
            "BLASTP e-value cut-off for saving hits. "
            f"Default: {defaults.blastp.evalue}."
        ),
    )

    #########  DOWNLOAD — Download data for the taxonomy, UniProt–PDB, and CCD caches
    download_parser = add_command(
        "download_prereqs",
        summary=("Downloads the SIFTS prerequisite files."),
    )
    download_parser.add_argument(
        "--unp-pdb-xref",
        action="store_true",
        help="SIFTS UniProt to PDB cross-reference file, uniprot_pdb.tsv.gz, from PDBe FTP.",
    )
    download_parser.add_argument(
        "--ncbi-tax-db",
        action="store_true",
        help="SIFTS NCBI taxonomy database, through ETE4 toolkit.",
    )
    download_parser.add_argument(
        "--ccd",
        action="store_true",
        help="SIFTS Complete Chemical Component Dictionary, components.cif, from PDBe FTP.",
    )
    download_parser.add_argument(
        "--force", action="store_true", help="Overwrite existing files."
    )
    download_parser.add_argument(
        "--progress",
        action="store_true",
        help=("Show progress bars on stderr while downloading files."),
    )

    ######### PREPARE BUILD DATABASE INPUTS
    prepare_build_db_parser = add_command(
        "prepare_build_db",
        summary=(
            "Prepare FASTA and taxonomy mapping inputs for target database "
            "creation. Downloads a UniProtKB dataset (Swiss-Prot by default) "
            "when no input FASTA is provided."
        ),
    )
    _prepare_build_db_source = (
        prepare_build_db_parser.add_mutually_exclusive_group()
    )
    _prepare_build_db_source.add_argument(
        "--input-fasta",
        type=Path,
        default=None,
        help=(
            "Existing UniProtKB FASTA file (.fasta or .fasta.gz) to use "
            "instead of downloading one. Cannot be combined with --dataset."
        ),
    )
    _prepare_build_db_source.add_argument(
        "--dataset",
        choices=["swissprot", "trembl", "all"],
        default=None,
        help=(
            "UniProtKB dataset to download from the current release: "
            "swissprot (reviewed, ~90 MB), trembl (unreviewed, ~40 GB) or "
            "all (both). Each file is checked against the MD5 checksum in "
            "RELEASE.metalink. The release version is recorded in "
            "<output-fasta>.release.json, and the metalink is kept as "
            "<output-fasta>.RELEASE.metalink. Default: swissprot. Cannot be "
            "combined with --input-fasta."
        ),
    )
    _required_group(prepare_build_db_parser).add_argument(
        "--output-fasta",
        type=Path,
        required=True,
        help="Destination FASTA path (.gz).",
    )
    _required_group(prepare_build_db_parser).add_argument(
        "--output-tax-mapping",
        type=Path,
        required=True,
        help="Destination ACCESSION-to-taxid TSV path.",
    )
    prepare_build_db_parser.add_argument(
        "--mirror",
        choices=["ebi", "uniprot", "expasy"],
        default=None,
        help=(
            "UniProt mirror to download --dataset from: ebi (UK, "
            "ftp.ebi.ac.uk), uniprot (US, ftp.uniprot.org) or expasy "
            "(Switzerland, ftp.expasy.org). The release version and MD5 "
            "checksums are read from the same mirror. Default: ebi. Cannot "
            "be combined with --input-fasta."
        ),
    )
    prepare_build_db_parser.add_argument(
        "--force",
        action="store_true",
        help=(
            "Overwrite an existing output FASTA. Without it, an existing "
            "download is kept, and must be of the same --dataset."
        ),
    )
    prepare_build_db_parser.add_argument(
        "--progress",
        action="store_true",
        help=(
            "Show progress bars on stderr: for each --dataset download, and "
            "for reading the FASTA file to write the taxonomy mapping, with "
            "either --dataset or --input-fasta."
        ),
    )

    ######### CREATE TAXONOMY MAPPING FILE
    create_tax_file_parser = add_command(
        "create_tax_file",
        summary=(
            "Create an ACCESSION-to-taxid TSV from UniProtKB FASTA headers."
        ),
    )
    _required_group(create_tax_file_parser).add_argument(
        "--input-fasta",
        type=Path,
        required=True,
        help="Input UniProtKB FASTA file (.fasta or .fasta.gz).",
    )
    _required_group(create_tax_file_parser).add_argument(
        "--output-tax-mapping",
        type=Path,
        required=True,
        help="Destination ACCESSION-to-taxid TSV path.",
    )
    create_tax_file_parser.add_argument(
        "--progress",
        action="store_true",
        help="Show a progress bar on stderr while reading the FASTA file.",
    )

    ######### BUILD DATABASE
    targetbuild_parser = add_command(
        "build_db",
        parents=[mmseqs_index_opts],
        summary="Create a reference target database that alignment tools can search against.",
    )
    _required_group(targetbuild_parser).add_argument(
        "-i",
        "--input-file",
        required=True,
        help="Path to the input FASTA file (with at least one sequence).",
    )
    targetbuild_parser.add_argument(
        "-o",
        "--output-path",
        required=False,
        default=None,
        help=(
            "Path prefix for the target database files. "
            "Defaults to BASE_DIR/.sifts/database/sp.db."
        ),
    )
    _required_group(targetbuild_parser).add_argument(
        "-t",
        "--tax-mapping-file",
        required=True,
        help="File mapping sequence identifiers to taxonomic identifiers.",
    )
    targetbuild_parser.add_argument(
        "--tool",
        default="mmseqs",
        help="Tool to use for database creation ('mmseqs' or 'blastp'). Default: mmseqs.",
    )
    targetbuild_parser.add_argument(
        "--threads", type=int, default=1, help="Number of CPU threads to use."
    )

    ######### RUN sifts_sequence_match
    sequence_match_parser = add_command(
        "sequence_match",
        parents=[mmseqs_search_opts, blastp_opts],
        summary=(
            "Run alignment and scoring to generate SIFTS sequence matches. "
            "pdb_cross_references per UniProt accession are read from the local "
            "DuckDB index built by `pdbe_sifts download_prereqs`."
        ),
    )
    _required_group(sequence_match_parser).add_argument(
        "-i",
        "--input-file",
        required=True,
        help=(
            "Input file: a single mmCIF (.cif / .cif.gz), "
            "a FASTA (.fasta / .fa / .faa), "
            "or a text file listing mmCIF paths (.txt)."
        ),
    )
    sequence_match_parser.add_argument(
        "-o",
        "--output-dir",
        required=False,
        default=None,
        help=(
            "Directory where all results will be written. Defaults to BASE_DIR."
        ),
    )
    sequence_match_parser.add_argument(
        "-d",
        "--db-file",
        required=False,
        default=None,
        help=(
            "Path to the preformatted sequence database (MMseqs or BLAST). "
            "Defaults to BASE_DIR/.sifts/database/sp.db."
        ),
    )
    sequence_match_parser.add_argument(
        "--tool",
        default="mmseqs",
        help="Alignment tool to use ('mmseqs' or 'blastp'). Default: mmseqs.",
    )
    sequence_match_parser.add_argument(
        "--unp-csv-file",
        default=None,
        help=(
            "Optional CSV with pre-fetched UniProt metadata "
            "(columns: accession, provenance, annotation_score). "
            "pdb_cross_references are populated separately from the local "
            "DuckDB index built by `pdbe_sifts download_prereqs`."
        ),
    )
    sequence_match_parser.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Number of CPU threads to use for parsing and searches.",
    )
    sequence_match_parser.add_argument(
        "--batch-size",
        type=int,
        default=100000,
        help="Number of CIF files to process per batch when using a .txt list (default: 100000).",
    )
    sequence_match_parser.add_argument(
        "--tax-tsv",
        default=None,
        help=(
            "Optional TSV file overriding query_tax_id per (entry, entity) "
            "(columns: entry, entity, tax_id)."
        ),
    )

    ######### BUILD FASTA
    fasta_parser = add_command(
        "fasta_build", summary="Build a query FASTA from mmCIF files."
    )
    _required_group(fasta_parser).add_argument(
        "-i",
        "--input-file",
        required=True,
        help="Input file (.cif, .cif.gz, .fasta, .fa, .faa, or .txt list of CIF paths).",
    )
    _required_group(fasta_parser).add_argument(
        "-o",
        "--output-dir",
        required=True,
        help="Directory where the generated FASTA will be written.",
    )
    fasta_parser.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Number of parallel workers for .txt list processing (default: 1).",
    )
    fasta_parser.add_argument(
        "--batch-size",
        type=int,
        default=100000,
        help="Number of CIF files per batch for .txt list processing (default: 100000).",
    )

    ######### SEGMENTS GENERATION
    segments_parser = add_command(
        "segments",
        summary="Generate SIFTS segments for a single mmCIF entry.",
    )
    _required_group(segments_parser).add_argument(
        "-i",
        "--input-cif",
        required=True,
        help="Input CIF file (.cif / .cif.gz).",
    )
    _required_group(segments_parser).add_argument(
        "-o",
        "--output-dir",
        required=True,
        help="Output directory for CSV files.",
    )
    segments_parser.add_argument(
        "-d",
        "--db-file",
        required=False,
        default=None,
        help="DuckDB file path. Optional when -m/--mapping is provided.",
    )
    segments_parser.add_argument(
        "--nf90",
        action="store_true",
        default=False,
        help="Enable UniRef90 mode (default: False).",
    )
    segments_parser.add_argument(
        "--no-connectivity",
        dest="connectivity",
        action="store_false",
        default=True,
        help="Disable connectivity mode (default: enabled).",
    )
    segments_parser.add_argument(
        "-m",
        "--mapping",
        type=_mapping_fasta_path,
        help=(
            "Path to a custom FASTA mapping with headers "
            ">{entry_id}|{auth_asym_id}|{sequence_id}[|{name}]."
        ),
    )
    segments_parser.add_argument(
        "--entry",
        required=False,
        default=None,
        help="PDB entry ID. If omitted, derived from _entry.id in the CIF.",
    )
    segments_parser.add_argument(
        "--tax-tsv",
        default=None,
        help=(
            "Optional TSV file overriding the taxonomy ID per entity "
            "(columns: entity_id, tax_id)."
        ),
    )

    ######### DB LOAD
    db_load_parser = add_command(
        "db_load",
        summary="Bulk-load segment/residue CSVs from segments generation into DuckDB.",
    )
    _required_group(db_load_parser).add_argument(
        "-i",
        "--input-dir",
        type=_existing_dir,
        required=True,
        help=(
            "Directory containing the {entry}_seg.csv.gz and "
            "{entry}_res.csv.gz files written by the segments command."
        ),
    )
    _required_group(db_load_parser).add_argument(
        "-d",
        "--duckdb",
        required=True,
        help="Path to the DuckDB file.",
    )

    ######### UPDATE CCD MAPPING
    update_ccd_parser = add_command(
        "update_ccd_mapping",
        summary=(
            "Check whether the remote CCD file is newer than the cached "
            "three_to_one_letter_mapping.csv and regenerate it if so."
        ),
    )
    update_ccd_parser.add_argument(
        "--progress",
        action="store_true",
        help="Show a progress bar on stderr while downloading the CCD.",
    )

    ######### SIFTS → mmCIF
    sifts2mmcif_parser = add_command(
        "sifts2mmcif",
        summary="Inject SIFTS mappings into a mmCIF file.",
    )
    sifts2mmcif_parser.add_argument(
        "--entry",
        required=False,
        default=None,
        help="PDB entry ID. If omitted, derived from _entry.id in the CIF.",
    )
    _required_group(sifts2mmcif_parser).add_argument(
        "-i",
        "--input-cif",
        required=True,
        help="Input mmCIF file (.cif / .cif.gz).",
    )
    _required_group(sifts2mmcif_parser).add_argument(
        "-o",
        "--output-dir",
        required=True,
        help="Output directory where SIFTS mmCIF files will be written.",
    )
    _sifts2mmcif_source = sifts2mmcif_parser.add_mutually_exclusive_group(
        required=True
    )
    _sifts2mmcif_source.add_argument(
        "-s",
        "--sifts-csv-dir",
        help="Flat directory with {entry}_seg.csv.gz / _res.csv.gz.",
    )
    _sifts2mmcif_source.add_argument(
        "-d",
        "--db-file",
        help="DuckDB file path.",
    )
    sifts2mmcif_parser.add_argument(
        "-T",
        "--no-track-changes",
        action="store_true",
        default=False,
        help="Disable comparison with previous run to track mapping changes.",
    )
    sifts2mmcif_parser.add_argument(
        "-p",
        "--prev-run-dir",
        required=False,
        help="Compare sifts_only.mmcif from this directory for delta tracking.",
    )

    ######### seq2seq
    seq2seq_parser = add_command(
        "seq2seq",
        summary="Align canonical deposited sequence vs coordinate sequence.",
    )
    _required_group(seq2seq_parser).add_argument(
        "-i", "--input-cif", required=True, help="mmCIF file path."
    )
    seq2seq_parser.add_argument(
        "-e",
        "--entity-id",
        default=None,
        help="Entity ID (e.g. 1). Omit to process all polypeptide entities.",
    )
    seq2seq_parser.add_argument(
        "-c",
        "--chain-id",
        default=None,
        help="Author chain ID (e.g. A). Omit to process all chains.",
    )
    seq2seq_parser.add_argument(
        "--sample-fasta",
        default=None,
        help=(
            "FASTA file providing canonical sequences per entity instead of "
            "reading from the mmCIF file. "
            "Header format: >{entity_id}|{chain_id1},{chain_id2}"
        ),
    )

    # Lets main() report errors with the usage line of the command that failed.
    for command_parser in subparsers.choices.values():
        command_parser.set_defaults(command_parser=command_parser)

    return parser


def main():
    """Entry point for the ``pdbe_sifts`` command-line interface."""
    parser = build_parser()
    args = parser.parse_args()

    # Apply log level from CLI flag (overrides the env-var default set at import time).
    if args.log_level:
        logger.setLevel(args.log_level)
        try:
            import coloredlogs

            coloredlogs.install(
                level=args.log_level, logger=logger, stream=sys.stderr
            )
        except ImportError:
            pass

    try:
        _run_command(args, parser)
    except KeyboardInterrupt:
        logger.error("Interrupted")
        sys.exit(130)
    except Exception as exc:
        # File, network and input errors carry a readable message. For any
        # other error, the type name makes the message meaningful.
        expected = isinstance(exc, (OSError, ValueError)) and str(exc)
        logger.error("%s", exc if expected else f"{type(exc).__name__}: {exc}")
        logger.debug("Traceback:", exc_info=True)
        if logger.getEffectiveLevel() > logging.DEBUG:
            logger.error("Run with --log-level DEBUG for the full traceback.")
        sys.exit(1)


def _run_command(
    args: argparse.Namespace, parser: argparse.ArgumentParser
) -> None:
    """Run the command selected on the command line."""
    cfg = _configure_from_args(args)
    cfg.data_dir.mkdir(parents=True, exist_ok=True)

    three_to_one_letter_mapping_file = config.get_conf_three_to_one_csv_path()

    if args.command == "download_prereqs":
        downloads_dir = cfg.downloads_dir
        downloads_dir.mkdir(parents=True, exist_ok=True)

        download_all = not (args.unp_pdb_xref or args.ncbi_tax_db or args.ccd)

        if args.unp_pdb_xref or download_all:
            logger.info("Downloading SIFTS uniprot_pdb.tsv.gz...")
            db_path = config.get_conf_unp_pdb_xrefs_path()

            from pdbe_sifts.base.utils import (
                build_uniprot_pdb_duckdb,
                download_uniprot_pdb_tsv,
            )

            tsv_path = downloads_dir / "uniprot_pdb.tsv.gz"
            download_uniprot_pdb_tsv(
                dest=tsv_path, force=args.force, progress=args.progress
            )
            logger.info("Building pdb_xref DuckDB index...")
            build_uniprot_pdb_duckdb(tsv_path, db_path, force=args.force)

            logger.info(f"SIFTS Uniprot DuckDB index written to {db_path}.")

        if args.ncbi_tax_db or download_all:
            logger.info(
                "Initializing NCBI taxonomy database (first run may download ~70 MB)..."
            )

            def download_ncbi_taxdump():
                from ete4 import NCBITaxa
                from ete4.ncbi_taxonomy.ncbiquery import update_local_taxdump

                taxdump_file = config.get_conf_ncbi_taxdump_path()
                db_path = config.get_conf_ncbi_taxa_db_path()

                if db_path.exists() and not args.force:
                    logger.info(
                        "Taxonomy database already present at %s — skipping",
                        db_path,
                    )
                    return

                if args.force or not taxdump_file.exists():
                    update_local_taxdump(taxdump_file)

                db_path.parent.mkdir(parents=True, exist_ok=True)
                NCBITaxa(
                    dbfile=str(db_path),
                    taxdump_file=taxdump_file,
                )
                logger.info(f"NCBI taxonomy database written to {db_path}.")

            download_ncbi_taxdump()

        if args.ccd or download_all:
            logger.info("Generating CCD three-to-one letter mapping …")
            from pdbe_sifts.mmcif.generate_ccd_mapping import (
                DEFAULT_CCD_URL,
                generate_mapping_to_cache,
            )

            if three_to_one_letter_mapping_file.exists() and not args.force:
                logger.info(
                    "CCD mapping already present at %s — skipping download",
                    three_to_one_letter_mapping_file,
                )
                return

            generate_mapping_to_cache(
                DEFAULT_CCD_URL,
                three_to_one_letter_mapping_file,
                progress=args.progress,
            )

            logger.info(
                f"CCD mapping written to {three_to_one_letter_mapping_file}"
            )

    elif args.command == "prepare_build_db":
        from pdbe_sifts.prepare_build_db import prepare_build_db

        if args.input_fasta and args.mirror:
            args.command_parser.error(
                "argument --mirror: not allowed with argument --input-fasta"
            )

        fasta_path, tax_mapping_path = prepare_build_db(
            input_fasta=args.input_fasta,
            dataset=args.dataset,
            mirror=args.mirror,
            output_fasta=args.output_fasta,
            output_tax_mapping=args.output_tax_mapping,
            force=args.force,
            progress=args.progress,
        )
        logger.info(f"FASTA written to: {fasta_path}")
        logger.info(f"Taxonomy mapping written to: {tax_mapping_path}")

    elif args.command == "create_tax_file":
        from pdbe_sifts.prepare_build_db import write_uniprot_tax_mapping

        tax_mapping_path = write_uniprot_tax_mapping(
            fasta_path=args.input_fasta,
            output_tax_mapping=args.output_tax_mapping,
            progress=args.progress,
        )
        logger.info(f"Taxonomy mapping written to: {tax_mapping_path}")

    elif args.command == "sequence_match":
        from pdbe_sifts.config import (
            get_conf_user_base_dir,
            get_conf_user_target_db,
        )
        from pdbe_sifts.sifts_sequence_match import SiftsSequenceMatch

        gb_m = SiftsSequenceMatch(
            input_file=args.input_file,
            out_dir=args.output_dir or get_conf_user_base_dir(),
            db_file=get_conf_user_target_db(),
            unp_csv=args.unp_csv_file,
            tool=args.tool,
            threads=args.threads,
            batch_size=args.batch_size,
            tax_tsv=args.tax_tsv,
        )
        gb_m.process()

    elif args.command == "build_db":
        from pdbe_sifts.config import get_conf_user_target_db
        from pdbe_sifts.sequence_match.target_database import TargetDb

        db_b = TargetDb(
            input_path=args.input_file,
            output_path=get_conf_user_target_db(),
            tax_mapping_file=args.tax_mapping_file,
            tool=args.tool,
            threads=args.threads,
        )
        db_b.run()

    elif args.command == "fasta_build":
        from pdbe_sifts.sifts_fasta_builder import FastaBuilder

        out_dir = Path(args.output_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        fasta_path = FastaBuilder(
            input_path=args.input_file,
            out_dir=out_dir,
            threads=args.threads,
            batch_size=args.batch_size,
        ).build()
        logger.info(f"FASTA written to: {fasta_path}")

    elif args.command == "segments":
        from gemmi import cif as gcif

        from pdbe_sifts.sifts_segments_generation import SiftsAlign

        if not args.db_file and not args.mapping:
            args.command_parser.error(
                "At least one of -d/--db-file or -m/--mapping is required."
            )

        entry_id = args.entry
        if not entry_id:
            block = gcif.read(str(args.input_cif)).sole_block()
            entry_id = block.find_value("_entry.id").strip('"').lower()

        with SiftsAlign(
            args.input_cif,
            args.output_dir,
            args.db_file,
            nf90_mode=args.nf90,
            mapping_fasta=args.mapping,
            connectivity_mode=args.connectivity,
            tax_tsv=args.tax_tsv,
        ) as sifts_align:
            sifts_align.process_entry(entry_id)

    elif args.command == "db_load":
        import duckdb as _duckdb

        from pdbe_sifts.database.sifts_db_wrapper import SiftsDB

        conn = _duckdb.connect(args.duckdb)
        try:
            SiftsDB(conn).bulk_load_from_entries(args.input_dir)
        finally:
            conn.close()
        logger.info("Done.")

    elif args.command == "update_ccd_mapping":
        from pdbe_sifts.mmcif.generate_ccd_mapping import (
            DEFAULT_CCD_URL,
            generate_mapping_to_cache,
            get_cached_ccd_date,
            get_remote_ccd_date,
        )

        readme_path = three_to_one_letter_mapping_file.with_suffix(".README")
        cached_date = get_cached_ccd_date(readme_path)
        remote_date = get_remote_ccd_date(DEFAULT_CCD_URL)
        if cached_date is None or remote_date > cached_date:
            logger.info(
                "Updating CCD mapping (remote: %s) …",
                remote_date.isoformat(),
            )
            generate_mapping_to_cache(
                DEFAULT_CCD_URL,
                three_to_one_letter_mapping_file,
                progress=args.progress,
            )
            logger.info(
                "CCD mapping updated at %s", three_to_one_letter_mapping_file
            )
        else:
            logger.info(
                "CCD mapping is already up-to-date (cached: %s, remote: %s).",
                cached_date.isoformat(),
                remote_date.isoformat(),
            )

    elif args.command == "sifts2mmcif":
        from gemmi import cif as gcif

        from pdbe_sifts.sifts_to_mmcif.main import ExportSIFTSTommCIF

        entry_id = args.entry
        if not entry_id:
            block = gcif.read(str(args.input_cif)).sole_block()
            entry_id = block.find_value("_entry.id").strip('"').lower()
        with ExportSIFTSTommCIF(
            args.input_cif,
            args.output_dir,
            args.sifts_csv_dir,
            args.db_file,
            not args.no_track_changes,
            args.prev_run_dir,
        ) as obj:
            obj.process_entry(entry_id)

    elif args.command == "seq2seq":
        from pdbe_sifts.seq2seq import cli_run

        cli_run(
            args.input_cif,
            args.entity_id,
            args.chain_id,
            args.command_parser,
            sample_fasta=args.sample_fasta,
        )

    else:
        parser.print_help()
