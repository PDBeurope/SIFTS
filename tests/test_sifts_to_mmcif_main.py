"""Tests for ExportSIFTSTommCIF connection handling (sifts_to_mmcif/main.py)."""

from pathlib import Path

import pytest

from pdbe_sifts.sifts_to_mmcif.main import ExportSIFTSTommCIF

DATA_DIR = Path(__file__).parent / "data"
CIF_1CBS = DATA_DIR / "cif" / "1cbs.cif"
DUCKDB = DATA_DIR / "mmseqs_hits" / "hits.duckdb"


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
