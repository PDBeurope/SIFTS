"""Process-wide runtime settings and path helpers for SIFTS.

The CLI calls :func:`configure` once, right after parsing its arguments.
Everything else reads the values through :func:`get_settings` or the
``get_conf_*`` getters below.

Spawned worker processes start with the defaults, so pools that use the
``spawn`` start method must pass ``initializer=configure`` and
``initargs=(get_settings(),)``.
"""

from dataclasses import dataclass, field, replace
from pathlib import Path

UNIPROT_PDB_TSV_URL = "https://ftp.ebi.ac.uk/pub/databases/msd/sifts/flatfiles/tsv/uniprot_pdb.tsv.gz"


@dataclass(frozen=True)
class MmseqsSettings:
    """MMseqs2 search and index parameters."""

    sensitivity: float = 5.7  # 1–7.5: higher is more sensitive and slower
    min_seq_id: float = 0.9  # 0–1: minimum sequence identity
    alignment_mode: int = 3  # 0–4: 3 = backtrack, required for qaln/taln
    db_load_mode: int = 0  # 0–3: 2 = memory-mapped
    prefilter_mode: int = 0  # 1 for a single-query search
    index_subset: int = 0  # 2 for a single-query search (build_db)


@dataclass(frozen=True)
class BlastpSettings:
    """BLASTP search parameters."""

    evalue: float = 10.0  # e-value cut-off for saving hits


@dataclass(frozen=True)
class Settings:
    """Immutable SIFTS runtime settings.

    Paths left as ``None`` fall back to a location under ``base_dir/.sifts``.
    """

    base_dir: Path = field(default_factory=Path.cwd)
    target_db: Path | None = None
    unp_pdb_xrefs: Path | None = None
    mmseqs: MmseqsSettings = field(default_factory=MmseqsSettings)
    blastp: BlastpSettings = field(default_factory=BlastpSettings)

    @property
    def sifts_dir(self) -> Path:
        return self.base_dir / ".sifts"

    @property
    def data_dir(self) -> Path:
        return self.sifts_dir / "data"

    @property
    def downloads_dir(self) -> Path:
        return self.sifts_dir / "downloads"

    @property
    def cache_dir(self) -> Path:
        return self.sifts_dir / "cache"

    @property
    def uniprot_cache_dir(self) -> Path:
        return self.cache_dir / "uniprot"

    @property
    def ccd_cache_dir(self) -> Path:
        return self.cache_dir / "ccd"

    @property
    def three_to_one_csv(self) -> Path:
        return self.data_dir / "three_to_one_letter_mapping.csv"

    @property
    def ncbi_taxa_db(self) -> Path:
        return self.data_dir / "ete4" / "taxa.sqlite"

    @property
    def ncbi_taxdump_file(self) -> Path:
        return self.downloads_dir / "taxdump.tar.gz"

    @property
    def unp_pdb_xrefs_db(self) -> Path:
        return self.unp_pdb_xrefs or self.data_dir / "uniprot_pdb.duckdb"

    @property
    def target_db_path(self) -> Path:
        return self.target_db or self.sifts_dir / "database" / "sp.db"

    @property
    def data_entry_dir(self) -> Path:
        return self.base_dir / "release" / "data" / "entry"


_settings = Settings()


def configure(settings: Settings | None = None, /, **overrides) -> Settings:
    """Replace the process-wide settings and return the new value.

    Pass a complete :class:`Settings`, keyword overrides applied to the
    current settings, or both (the overrides are applied on top of
    *settings*). Path values may be given as ``str``.
    """
    global _settings
    for key in ("base_dir", "target_db", "unp_pdb_xrefs"):
        if overrides.get(key) is not None:
            overrides[key] = Path(overrides[key])
    _settings = replace(settings or _settings, **overrides)
    return _settings


def get_settings() -> Settings:
    """Return the current process-wide settings."""
    return _settings


def uniprot_cache_dir(accession: str, base_dir: str | None = None) -> str:
    """Local cache directory for a UniProt accession.

    Structure: {base}/{acc[0]}/{acc}/
    Defaults to the configured UniProt cache when base_dir is not provided.
    """
    base = base_dir or _settings.uniprot_cache_dir
    return str(Path(base, accession[0], accession))


def ccd_cache_path(three_letter_code: str, base_dir: str | None = None) -> str:
    """Local CIF file path for a CCD chemical component.

    Structure: {base}/{code[0]}/{code}/{code}.cif
    Defaults to the configured CCD cache when base_dir is not provided.
    """
    code = three_letter_code.upper()
    base = base_dir or _settings.ccd_cache_dir
    return str(Path(base, code[0], code, f"{code}.cif"))


def get_conf_user_base_dir() -> str:
    """Return the base output directory."""
    return str(_settings.base_dir)


def get_conf_user_target_db() -> str:
    """Return the target sequence database path."""
    return str(_settings.target_db_path)


def get_conf_data_entry_dir() -> str:
    """Return the per-entry data directory path."""
    return str(_settings.data_entry_dir)


def get_conf_mmseqs_sensitivity() -> float:
    """Return the MMseqs2 sensitivity parameter."""
    return _settings.mmseqs.sensitivity


def get_conf_mmseqs_min_seq_id() -> float:
    """Return the MMseqs2 minimum sequence identity threshold."""
    return _settings.mmseqs.min_seq_id


def get_conf_mmseqs_alignment_mode() -> int:
    """Return the MMseqs2 alignment mode."""
    return _settings.mmseqs.alignment_mode


def get_conf_mmseqs_db_load_mode() -> int:
    """Return the MMseqs2 database load mode."""
    return _settings.mmseqs.db_load_mode


def get_conf_mmseqs_prefilter_mode() -> int:
    """Return the MMseqs2 prefilter mode."""
    return _settings.mmseqs.prefilter_mode


def get_conf_mmseqs_index_subset() -> int:
    """Return the MMseqs2 index subset."""
    return _settings.mmseqs.index_subset


def get_conf_blastp_evalue() -> float:
    """Return the BLASTP e-value cutoff."""
    return _settings.blastp.evalue


def get_conf_unp_pdb_xrefs_path() -> Path:
    """Return the path to the uniprot_pdb DuckDB index."""
    return _settings.unp_pdb_xrefs_db


def get_conf_three_to_one_csv_path() -> Path:
    """Return the path to the cached three_to_one_letter_mapping.csv."""
    return _settings.three_to_one_csv


def get_conf_ncbi_taxa_db_path() -> Path:
    """Return the path to the ete4 NCBI taxonomy SQLite database."""
    return _settings.ncbi_taxa_db


def get_conf_ncbi_taxdump_path() -> Path:
    """Return the path to the NCBI taxdump.tar.gz archive."""
    return _settings.ncbi_taxdump_file
