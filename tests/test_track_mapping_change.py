import gzip

import pytest

from pdbe_sifts.segments_generation.generate_xref_csv import (
    XRefSegment,
    read_prev_csv,
    track_mapping_change,
    write_seg_csv,
)


def segment(**changes):
    """A segment of chain A of 1CBS: residues 1-137 map to P29373 2-138."""
    fields = dict.fromkeys(XRefSegment._fields, "")
    fields.update(
        entry_id="1cbs",
        entity_id=1,
        id=1,
        auth_asym_id="A",
        struct_asym_id="A",
        accession="P29373",
        unp_start=2,
        pdb_start=1,
        unp_end=138,
        pdb_end=137,
        identity=1.0,
        best_mapping=True,
    )
    fields.update(changes)
    return XRefSegment(**fields)


@pytest.fixture
def out_dir(tmp_path):
    """An output directory holding the files of a previous run."""
    assert write_seg_csv(tmp_path, "1cbs", [segment()], nf90_mode=False)
    # track_mapping_change only compares when the residue CSV exists too
    with gzip.open(tmp_path / "1cbs_res.csv.gz", "wt"):
        pass
    return tmp_path


def test_read_prev_csv(out_dir):
    assert read_prev_csv(out_dir / "1cbs_seg.csv.gz") == {
        "1cbs": {"1": {"A": {"P29373": {"1": ["137,2,138"]}}}}
    }


def test_first_run_reports_every_segment_as_new(tmp_path):
    assert track_mapping_change([segment()], tmp_path / "x_seg.csv.gz", "") == [
        (
            "1cbs",
            "1",
            "A",
            "P29373",
            2,
            "1",
            138,
            137,
            True,
            "New mapped pdb entry",
        )
    ]


def test_unchanged_mapping_is_not_rewritten(out_dir):
    seg_csv = out_dir / "1cbs_seg.csv.gz"
    before = seg_csv.stat().st_mtime_ns

    assert not write_seg_csv(out_dir, "1cbs", [segment()], nf90_mode=False)

    assert seg_csv.stat().st_mtime_ns == before
    assert not (out_dir / "1cbs_delta.csv.gz").exists()


@pytest.mark.parametrize(
    ("changes", "delta"),
    [
        ({"unp_end": 139}, "New segment"),
        ({"pdb_start": 2}, "New pdb_start"),
        ({"accession": "P12345"}, "New unp accession"),
        ({"struct_asym_id": "B"}, "New mapped struct_asym_id"),
        ({"entity_id": 2}, "New mapped pdb entity"),
        ({"entry_id": "2abc"}, "New mapped pdb entry"),
    ],
)
def test_changed_mapping_is_reported(out_dir, changes, delta):
    changed = segment(**changes)

    tracked = track_mapping_change(
        [changed], out_dir / "1cbs_seg.csv.gz", out_dir / "1cbs_res.csv.gz"
    )

    assert [row[-2:] for row in tracked] == [(True, delta)]


def test_changed_mapping_rewrites_files(out_dir):
    assert write_seg_csv(
        out_dir, "1cbs", [segment(unp_end=139)], nf90_mode=False
    )

    with gzip.open(out_dir / "1cbs_delta.csv.gz", "rt") as f:
        assert f.read().strip().endswith("True,New segment")
    assert read_prev_csv(out_dir / "1cbs_seg.csv.gz")["1cbs"]["1"]["A"][
        "P29373"
    ] == {"1": ["137,2,139"]}
