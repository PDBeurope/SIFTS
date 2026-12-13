"""Tests for ExportSIFTSTommCIF (sifts_to_mmcif/main.py)."""

import copy
import gzip
from pathlib import Path

import pytest
from gemmi import cif

from pdbe_sifts.base.exceptions import EntryFailedException
from pdbe_sifts.sifts_to_mmcif import def_mmcif_cat
from pdbe_sifts.sifts_to_mmcif.main import ExportSIFTSTommCIF

DATA_DIR = Path(__file__).parent / "data"
CIF_1CBS = DATA_DIR / "cif" / "1cbs.cif"
DUCKDB = DATA_DIR / "mmseqs_hits" / "hits.duckdb"
SIFTS_CSV = DATA_DIR / "sifts_csv"


def make_exporter(tmp_path, duckdb_file):
    return ExportSIFTSTommCIF(
        str(CIF_1CBS),
        str(tmp_path),
        sifts_csv_dir=None,
        duckdb_file=duckdb_file,
        track_changes=False,
        prev_run_dir=None,
    )


def test_context_manager_closes_connection(tmp_path):
    with make_exporter(tmp_path, str(DUCKDB)) as exporter:
        conn = exporter.conn
        assert conn is not None
    assert exporter.conn is None
    with pytest.raises(Exception, match="closed"):
        conn.execute("SELECT 1")


def test_context_manager_closes_connection_on_error(tmp_path):
    def fail():
        raise RuntimeError

    with (
        pytest.raises(RuntimeError),
        make_exporter(tmp_path, str(DUCKDB)) as exporter,
    ):
        fail()  # Avoid bare raise in a with block to prevent unreachable code warnings
    assert exporter.conn is None


def test_close_is_idempotent_without_db(tmp_path):
    exporter = make_exporter(tmp_path, None)
    assert exporter.conn is None
    exporter.close()
    exporter.close()
    assert exporter.conn is None


# ── Checking the output ────────────────────────────────────────────────────


@pytest.fixture
def exported(tmp_path):
    """Export 1CBS from the segment CSVs; return the exporter after the run."""
    with ExportSIFTSTommCIF(
        str(CIF_1CBS),
        str(tmp_path),
        sifts_csv_dir=str(SIFTS_CSV),
        duckdb_file=None,
        track_changes=False,
        prev_run_dir=None,
    ) as exporter:
        exporter.process_entry("1cbs")
    return exporter


def test_output_check_accepts_atoms_without_a_mapping(exported):
    block = cif.read(str(exported.sifts_updated_cif)).sole_block()
    items = def_mmcif_cat.ATOM_SITE_XREF_ITEMS
    table = block.find("_atom_site.", ["label_comp_id", *items])
    unmapped = {
        r[0] for r in table if all(cif.is_null(r[i + 1]) for i in range(4))
    }
    # Waters and the retinoic acid ligand map to nothing, and pass the check
    assert unmapped == {"HOH", "REA"}


def test_output_check_rejects_a_partly_mapped_atom(exported):
    out = Path(exported.sifts_updated_cif)
    doc = cif.read(str(out))
    column = doc.sole_block().find_values("_atom_site.pdbx_sifts_xref_db_num")
    column[0] = "?"
    with gzip.open(out, "wt") as f:
        f.write(doc.as_string())

    with pytest.raises(EntryFailedException, match="some, but not all"):
        exported._check_clean_mmcif(out)


def test_output_check_leaves_primary_keys_unchanged(exported):
    before = copy.deepcopy(def_mmcif_cat.PRIMARY_KEYS)

    exported._check_clean_mmcif(exported.sifts_updated_cif)

    assert before == def_mmcif_cat.PRIMARY_KEYS
