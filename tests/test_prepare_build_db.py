import gzip
import hashlib
import json
from pathlib import Path

import pytest

import pdbe_sifts.prepare_build_db as pbd
from pdbe_sifts.prepare_build_db import (
    parse_uniprot_tax_header,
    prepare_build_db,
    write_uniprot_tax_mapping,
)

# ── Copying an existing FASTA ─────────────────────────────────────────────────


def test_prepare_build_db_with_input_fasta_creates_tax_mapping(tmp_path):
    input_fasta = tmp_path / "input.fasta.gz"
    output_fasta = tmp_path / "prepared.fasta.gz"
    output_tax_mapping = tmp_path / "tax_mapping.tsv"

    with gzip.open(input_fasta, "wt", encoding="utf-8") as handle:
        handle.write(
            ">sp|P83346|3SO3_BUNCA Bucain OS=Bungarus candidus OX=92438 PE=1 SV=1\n"
            "RKCLIKYS\n"
            ">tr|A0A000|A0A000_HUMAN Protein OS=Homo sapiens OX=9606 PE=1 SV=1\n"
            "MPEPTIDE\n"
            ">xx|SKIPME|Unsupported OS=Example OX=1\n"
            "M\n"
        )

    fasta_path, tax_mapping_path = prepare_build_db(
        input_fasta=input_fasta,
        output_fasta=output_fasta,
        output_tax_mapping=output_tax_mapping,
    )

    assert fasta_path == output_fasta
    assert tax_mapping_path == output_tax_mapping
    assert output_fasta.read_bytes() == input_fasta.read_bytes()
    assert output_tax_mapping.read_text(encoding="utf-8").splitlines() == [
        "P83346\t92438",
        "A0A000\t9606",
    ]


def test_prepare_build_db_compresses_plain_input_when_output_is_gzip(tmp_path):
    input_fasta = tmp_path / "input.fasta"
    output_fasta = tmp_path / "prepared.fasta.gz"
    output_tax_mapping = tmp_path / "tax_mapping.tsv"
    input_fasta.write_text(
        ">sp|P29373|RABP2_HUMAN Protein OS=Homo sapiens OX=9606 PE=1\n"
        "MPEPTIDE\n",
        encoding="utf-8",
    )

    prepare_build_db(
        input_fasta=input_fasta,
        output_fasta=output_fasta,
        output_tax_mapping=output_tax_mapping,
    )

    with gzip.open(output_fasta, "rt", encoding="utf-8") as handle:
        assert handle.readline().startswith(">sp|P29373|")
    assert output_tax_mapping.read_text(encoding="utf-8") == "P29373\t9606\n"


def test_prepare_build_db_rejects_missing_input_fasta(tmp_path):
    with pytest.raises(FileNotFoundError, match="Input FASTA not found"):
        prepare_build_db(
            input_fasta=tmp_path / "missing.fasta",
            output_fasta=tmp_path / "prepared.fasta.gz",
            output_tax_mapping=tmp_path / "tax_mapping.tsv",
        )

    assert list(tmp_path.iterdir()) == []


def test_prepare_build_db_uses_input_fasta_already_at_output(tmp_path):
    fasta = tmp_path / "db.fasta"
    content = ">sp|P29373|RABP2_HUMAN Protein OS=Homo sapiens OX=9606 PE=1\nM\n"
    fasta.write_text(content, encoding="utf-8")
    tax = tmp_path / "tax_mapping.tsv"

    fasta_path, _ = prepare_build_db(
        input_fasta=fasta, output_fasta=fasta, output_tax_mapping=tax
    )

    assert fasta_path == fasta
    assert fasta.read_text(encoding="utf-8") == content
    assert tax.read_text(encoding="utf-8") == "P29373\t9606\n"


@pytest.mark.parametrize("force", [False, True])
def test_prepare_build_db_replaces_existing_output_only_with_force(
    tmp_path, force
):
    input_fasta = tmp_path / "input.fasta"
    input_fasta.write_text(
        ">tr|A0A000|A0A000_HUMAN Protein OS=Homo sapiens OX=9606 PE=1\nM\n",
        encoding="utf-8",
    )
    output_fasta = tmp_path / "prepared.fasta"
    output_fasta.write_text(
        ">sp|P29373|RABP2_HUMAN Protein OS=Homo sapiens OX=9606 PE=1\nM\n",
        encoding="utf-8",
    )
    tax = tmp_path / "tax_mapping.tsv"

    prepare_build_db(
        input_fasta=input_fasta,
        output_fasta=output_fasta,
        output_tax_mapping=tax,
        force=force,
    )

    # The mapping always describes the FASTA left at the output path
    expected = "A0A000\t9606\n" if force else "P29373\t9606\n"
    assert tax.read_text(encoding="utf-8") == expected
    if force:
        assert output_fasta.read_bytes() == input_fasta.read_bytes()


@pytest.mark.parametrize("option", [{"dataset": "trembl"}, {"mirror": "ebi"}])
def test_input_fasta_excludes_download_options(tmp_path, option):
    with pytest.raises(ValueError, match="mutually exclusive"):
        prepare_build_db(
            output_fasta=tmp_path / "o.fasta.gz",
            output_tax_mapping=tmp_path / "t.tsv",
            input_fasta=tmp_path / "i.fasta",
            **option,
        )


@pytest.mark.parametrize(
    "option", [["--dataset", "trembl"], ["--mirror", "uniprot"]]
)
def test_cli_rejects_input_fasta_with_download_options(
    tmp_path, monkeypatch, capsys, option
):
    import sys

    from pdbe_sifts import cli

    monkeypatch.setattr(
        sys,
        "argv",
        [
            "pdbe_sifts",
            "--base-dir",
            str(tmp_path),
            "prepare_build_db",
            "--input-fasta",
            "i.fasta",
            *option,
            "--output-fasta",
            "o.fasta.gz",
            "--output-tax-mapping",
            "t.tsv",
        ],
    )

    with pytest.raises(SystemExit):
        cli.main()
    assert "not allowed with argument" in capsys.readouterr().err


# ── UniProtKB dataset downloads ───────────────────────────────────────────────


SPROT = gzip.compress(
    b">sp|P29373|RABP2_HUMAN Protein OS=Homo sapiens OX=9606 PE=1\nMPEP\n"
)

TREMBL = gzip.compress(
    b">tr|A0A000|A0A000_MOUSE Protein OS=Mus musculus OX=10090 PE=4\nMKTA\n"
    b">tr|A0A001|A0A001_MOUSE Protein OS=Mus musculus OX=10090 PE=4\nMKTB\n"
)

REMOTE = {
    "uniprot_sprot.fasta.gz": SPROT,
    "uniprot_trembl.fasta.gz": TREMBL,
}


def metalink(version="2026_04", md5=None, files=REMOTE):
    entries = "".join(
        f'<file name="{name}"><size>{len(data)}</size><verification>'
        f'<hash type="md5">{(md5 or {}).get(name, hashlib.md5(data).hexdigest())}'
        "</hash></verification></file>"
        for name, data in files.items()
    )
    return (
        '<metalink xmlns="http://www.metalinker.org/" version="3.0">'
        f"<version>{version}</version><files>{entries}</files></metalink>"
    )


@pytest.fixture
def remote(mocker):
    """Serve RELEASE.metalink and the FASTA files without the network."""
    state = {"metalink": metalink(), "metalink_error": None}
    downloads = []
    metalink_requests = []
    progress_bars = []

    def download(url, output_file, md5=None, progress=False):
        name = url.rsplit("/", 1)[1]
        if name == "RELEASE.metalink":
            metalink_requests.append(url)
            if state["metalink_error"] is not None:
                raise state["metalink_error"]
            Path(output_file).write_text(state["metalink"])
            return
        data = REMOTE[name]
        downloads.append(url)
        progress_bars.append(progress)
        if md5 is not None and hashlib.md5(data).hexdigest() != md5:
            raise ValueError(f"MD5 checksum mismatch for {url}")
        Path(output_file).write_bytes(data)

    mocker.patch.object(pbd, "download_file_from_url", side_effect=download)
    state["downloads"] = downloads
    state["metalink_requests"] = metalink_requests
    state["progress_bars"] = progress_bars
    return state


def read_fasta(path):
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        return [line.strip() for line in handle if line.startswith(">")]


def leftovers(tmp_path):
    return [p.name for p in tmp_path.iterdir() if p.name.endswith(".part")]


def test_default_dataset_is_swissprot(tmp_path, remote):
    out = tmp_path / "db.fasta.gz"
    prepare_build_db(output_fasta=out, output_tax_mapping=tmp_path / "t.tsv")

    assert out.read_bytes() == SPROT
    info = json.loads(pbd.release_info_path(out).read_text())
    assert info["dataset"] == "swissprot"
    assert info["release"] == "2026_04"
    assert [f["name"] for f in info["files"]] == ["uniprot_sprot.fasta.gz"]


def test_trembl_dataset(tmp_path, remote):
    out = tmp_path / "db.fasta.gz"
    tax = tmp_path / "t.tsv"
    prepare_build_db(output_fasta=out, output_tax_mapping=tax, dataset="trembl")

    assert out.read_bytes() == TREMBL
    assert tax.read_text().splitlines() == [
        "A0A000\t10090",
        "A0A001\t10090",
    ]


@pytest.mark.parametrize("name", ["db.fasta.gz", "db.fasta"])
def test_all_dataset_joins_both_files(tmp_path, remote, name):
    out = tmp_path / name
    tax = tmp_path / "t.tsv"
    prepare_build_db(output_fasta=out, output_tax_mapping=tax, dataset="all")

    assert sorted(h.split("|")[1] for h in read_fasta(out)) == [
        "A0A000",
        "A0A001",
        "P29373",
    ]
    assert sorted(tax.read_text().splitlines()) == [
        "A0A000\t10090",
        "A0A001\t10090",
        "P29373\t9606",
    ]
    # No temporary files are left behind: only the outputs
    assert sorted(p.name for p in tmp_path.iterdir()) == sorted(
        [name, f"{name}.release.json", f"{name}.RELEASE.metalink", "t.tsv"]
    )


@pytest.mark.parametrize(
    ("mirror", "base"),
    [
        # No --mirror: the default, ebi
        (
            None,
            "https://ftp.ebi.ac.uk/pub/databases/uniprot/current_release/"
            "knowledgebase/complete/",
        ),
        (
            "uniprot",
            "https://ftp.uniprot.org/pub/databases/uniprot/current_release/"
            "knowledgebase/complete/",
        ),
        (
            "expasy",
            "https://ftp.expasy.org/databases/uniprot/current_release/"
            "knowledgebase/complete/",
        ),
    ],
)
def test_mirror_serves_metalink_and_files(tmp_path, remote, mirror, base):
    out = tmp_path / "db.fasta.gz"
    prepare_build_db(
        output_fasta=out,
        output_tax_mapping=tmp_path / "t.tsv",
        dataset="all",
        mirror=mirror,
    )

    # Literal URLs, not built from UNIPROT_MIRRORS, so a typo there fails
    assert sorted(remote["downloads"]) == [
        base + "uniprot_sprot.fasta.gz",
        base + "uniprot_trembl.fasta.gz",
    ]
    info = json.loads(pbd.release_info_path(out).read_text())
    assert info["mirror"] == (mirror or "ebi")
    assert sorted(f["url"] for f in info["files"]) == [
        base + "uniprot_sprot.fasta.gz",
        base + "uniprot_trembl.fasta.gz",
    ]


@pytest.mark.parametrize("progress", [False, True])
def test_progress_bar_is_opt_in_for_fasta_downloads(tmp_path, remote, progress):
    prepare_build_db(
        output_fasta=tmp_path / "db.fasta.gz",
        output_tax_mapping=tmp_path / "t.tsv",
        dataset="all",
        progress=progress,
    )

    # One bar per FASTA file, none for the metalink
    assert remote["progress_bars"] == [progress, progress]


def test_metalink_without_a_dataset_file_is_rejected(tmp_path, remote):
    remote["metalink"] = metalink(files={"uniprot_sprot.fasta.gz": SPROT})
    out = tmp_path / "db.fasta.gz"

    with pytest.raises(
        ValueError,
        match="release 2026_04 does not list uniprot_trembl.fasta.gz",
    ):
        prepare_build_db(
            output_fasta=out,
            output_tax_mapping=tmp_path / "t.tsv",
            dataset="all",
        )

    # Rejected before any FASTA download, and nothing is left behind
    assert remote["downloads"] == []
    assert list(tmp_path.iterdir()) == []


def test_existing_download_of_other_dataset_is_refused(tmp_path, remote):
    out = tmp_path / "db.fasta.gz"
    tax = tmp_path / "t.tsv"
    prepare_build_db(output_fasta=out, output_tax_mapping=tax)

    with pytest.raises(ValueError, match="holds the UniProtKB swissprot"):
        prepare_build_db(
            output_fasta=out, output_tax_mapping=tax, dataset="all"
        )

    # --force replaces it
    prepare_build_db(
        output_fasta=out, output_tax_mapping=tax, dataset="all", force=True
    )
    assert (
        json.loads(pbd.release_info_path(out).read_text())["dataset"] == "all"
    )


def test_cli_reports_refused_rerun_without_traceback(
    tmp_path, remote, monkeypatch, capsys, caplog
):
    import sys

    from pdbe_sifts import cli

    out = tmp_path / "db.fasta.gz"
    tax = tmp_path / "t.tsv"
    prepare_build_db(output_fasta=out, output_tax_mapping=tax)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "pdbe_sifts",
            "--base-dir",
            str(tmp_path),
            "prepare_build_db",
            "--dataset",
            "all",
            "--output-fasta",
            str(out),
            "--output-tax-mapping",
            str(tax),
        ],
    )

    with pytest.raises(SystemExit) as exc_info:
        cli.main()

    assert exc_info.value.code == 1
    errors = [r.getMessage() for r in caplog.records if r.levelname == "ERROR"]
    assert any("holds the UniProtKB swissprot dataset" in e for e in errors)
    # Just the error: no traceback, and no usage text as for a bad argument
    captured = capsys.readouterr()
    assert "Traceback" not in captured.err
    assert "usage:" not in captured.out + captured.err


# ── Replacing an existing FASTA ───────────────────────────────────────────────


@pytest.fixture
def downloaded(tmp_path, remote):
    """A Swiss-Prot download with its release record, to be replaced."""
    out = tmp_path / "db.fasta.gz"
    tax = tmp_path / "t.tsv"
    prepare_build_db(output_fasta=out, output_tax_mapping=tax)
    custom = tmp_path / "custom.fasta"
    custom.write_text(">tr|Q00001|X OS=Y OX=1 PE=1\nM\n")
    return out, tax, custom, pbd.release_info_path(out).read_text()


def test_failed_copy_keeps_old_fasta_and_record(tmp_path, downloaded, mocker):
    out, tax, custom, record = downloaded

    def partial_copy(input_path, output_path, compress):
        output_path.write_bytes(b"half a FASTA")
        raise OSError("No space left on device")

    mocker.patch.object(pbd, "_copy_fasta", side_effect=partial_copy)

    with pytest.raises(OSError, match="No space left"):
        prepare_build_db(
            output_fasta=out,
            output_tax_mapping=tax,
            input_fasta=custom,
            force=True,
        )

    assert out.read_bytes() == SPROT
    assert pbd.release_info_path(out).read_text() == record
    assert pbd.release_metalink_path(out).read_text() == metalink()
    assert leftovers(tmp_path) == []


def test_record_that_cannot_be_removed_keeps_old_fasta(tmp_path):
    out = tmp_path / "db.fasta.gz"
    out.write_bytes(SPROT)
    # A directory in place of the record: unlink fails with a real OSError
    pbd.release_info_path(out).mkdir()
    custom = tmp_path / "custom.fasta"
    custom.write_text(">tr|Q00001|X OS=Y OX=1 PE=1\nM\n")

    with pytest.raises(OSError):
        prepare_build_db(
            output_fasta=out,
            output_tax_mapping=tmp_path / "t.tsv",
            input_fasta=custom,
            force=True,
        )

    assert out.read_bytes() == SPROT
    assert leftovers(tmp_path) == []


def test_failed_move_leaves_old_fasta_without_record(
    tmp_path, downloaded, mocker
):
    out, tax, custom, _ = downloaded
    mocker.patch.object(pbd.os, "replace", side_effect=OSError("busy"))

    with pytest.raises(OSError, match="busy"):
        prepare_build_db(
            output_fasta=out,
            output_tax_mapping=tax,
            input_fasta=custom,
            force=True,
        )

    assert out.read_bytes() == SPROT
    assert not pbd.release_info_path(out).exists()
    assert not pbd.release_metalink_path(out).exists()
    assert leftovers(tmp_path) == []


def test_copy_over_download_removes_its_record_and_metalink(
    tmp_path, downloaded
):
    out, tax, custom, _ = downloaded

    prepare_build_db(
        output_fasta=out, output_tax_mapping=tax, input_fasta=custom, force=True
    )

    assert read_fasta(out) == [">tr|Q00001|X OS=Y OX=1 PE=1"]
    assert not pbd.release_info_path(out).exists()
    assert not pbd.release_metalink_path(out).exists()
    assert leftovers(tmp_path) == []


def test_failed_download_keeps_old_fasta_and_record(
    tmp_path, downloaded, remote
):
    out, tax, _, record = downloaded
    remote["metalink"] = metalink(md5={"uniprot_trembl.fasta.gz": "0" * 32})

    with pytest.raises(ValueError, match="MD5 checksum mismatch"):
        prepare_build_db(
            output_fasta=out, output_tax_mapping=tax, dataset="all", force=True
        )

    assert out.read_bytes() == SPROT
    assert pbd.release_info_path(out).read_text() == record
    assert pbd.release_metalink_path(out).read_text() == metalink()
    assert leftovers(tmp_path) == []


def test_failed_record_write_leaves_new_fasta_without_old_record(
    tmp_path, downloaded, mocker
):
    out, tax, _, _ = downloaded
    mocker.patch.object(
        pbd, "_write_atomically", side_effect=OSError("read-only")
    )

    with pytest.raises(OSError, match="read-only"):
        prepare_build_db(
            output_fasta=out,
            output_tax_mapping=tax,
            dataset="trembl",
            force=True,
        )

    assert out.read_bytes() == TREMBL
    # The Swiss-Prot record is gone rather than describing the TrEMBL file.
    # The metalink, installed before the record, belongs to the new download.
    assert not pbd.release_info_path(out).exists()
    assert pbd.release_metalink_path(out).read_text() == metalink()
    assert leftovers(tmp_path) == []


# ── Release check when an existing download is kept ───────────────────────────


@pytest.fixture
def kept(tmp_path, remote, caplog):
    """A TrEMBL download, about to be kept by a second run."""
    out = tmp_path / "db.fasta.gz"
    tax = tmp_path / "t.tsv"
    prepare_build_db(output_fasta=out, output_tax_mapping=tax, dataset="trembl")
    remote["downloads"].clear()
    remote["metalink_requests"].clear()
    caplog.clear()

    def rerun(**kwargs):
        prepare_build_db(
            output_fasta=out, output_tax_mapping=tax, dataset="trembl", **kwargs
        )

    return out, rerun


def logged_warnings(caplog):
    return [r.getMessage() for r in caplog.records if r.levelname == "WARNING"]


def test_kept_download_of_current_release_is_not_flagged(
    tmp_path, remote, kept, caplog
):
    out, rerun = kept

    rerun()

    assert remote["downloads"] == []
    assert len(remote["metalink_requests"]) == 1
    assert logged_warnings(caplog) == []
    assert leftovers(tmp_path) == []


def test_kept_download_warns_about_another_release(
    tmp_path, remote, kept, caplog
):
    out, rerun = kept
    remote["metalink"] = metalink(version="2026_05")

    rerun(mirror="expasy")

    assert remote["downloads"] == []
    assert remote["metalink_requests"] == [
        "https://ftp.expasy.org/databases/uniprot/current_release/knowledgebase/complete/RELEASE.metalink"
    ]
    [message] = logged_warnings(caplog)
    assert "expasy mirror serves UniProt release 2026_05" in message
    assert "is release 2026_04" in message
    assert out.read_bytes() == TREMBL
    # The kept metalink still describes the file, not the newer release
    assert pbd.release_metalink_path(out).read_text() == metalink()
    assert leftovers(tmp_path) == []


@pytest.mark.parametrize("failure", ["unreachable", "broken metalink"])
def test_kept_download_is_used_when_release_cannot_be_checked(
    tmp_path, remote, kept, caplog, failure
):
    import requests

    out, rerun = kept
    if failure == "unreachable":
        remote["metalink_error"] = requests.exceptions.ConnectionError(
            "offline"
        )
    else:
        remote["metalink"] = "<html>Service unavailable</html"

    rerun()

    [message] = logged_warnings(caplog)
    assert "Could not check the ebi mirror" in message
    assert out.read_bytes() == TREMBL
    assert leftovers(tmp_path) == []


def test_file_without_record_is_not_checked(tmp_path, remote, caplog):
    out = tmp_path / "db.fasta.gz"
    out.write_bytes(SPROT)

    prepare_build_db(output_fasta=out, output_tax_mapping=tmp_path / "t.tsv")

    assert remote["metalink_requests"] == []
    [message] = logged_warnings(caplog)
    assert "with no release record" in message


def test_unknown_mirror_is_rejected_when_file_is_kept(kept, remote):
    _, rerun = kept

    with pytest.raises(ValueError, match="Unknown mirror 'ebl'"):
        rerun(mirror="ebl")

    assert remote["metalink_requests"] == []


# ── Taxonomy mapping ──────────────────────────────────────────────────────────


def test_parse_uniprot_tax_header_supports_sp_and_tr():
    assert parse_uniprot_tax_header(
        "sp|P29373|RABP2_HUMAN Protein OS=Homo sapiens OX=9606 PE=1"
    ) == ("P29373", "9606")
    assert parse_uniprot_tax_header(
        "tr|A0A000|A0A000_HUMAN Protein OS=Homo sapiens OX=9606 PE=1"
    ) == ("A0A000", "9606")


@pytest.mark.parametrize("compressed", [False, True])
def test_write_uniprot_tax_mapping_supports_plain_and_gzip_fasta(
    tmp_path, compressed
):
    suffix = ".fasta.gz" if compressed else ".fasta"
    input_fasta = tmp_path / f"input{suffix}"
    output_tax_mapping = tmp_path / "nested" / "tax_mapping.tsv"
    content = (
        ">sp|P83346|3SO3_BUNCA Bucain OS=Bungarus candidus OX=92438 PE=1\n"
        "RKCLIKYS\n"
        ">xx|SKIPME|Unsupported OS=Example OX=1\n"
        "M\n"
        ">tr|A0A000|A0A000_HUMAN Protein OS=Homo sapiens OX=9606 PE=1\n"
        "MPEPTIDE\n"
    )
    if compressed:
        with gzip.open(input_fasta, "wt", encoding="utf-8") as handle:
            handle.write(content)
    else:
        input_fasta.write_text(content, encoding="utf-8")

    result = write_uniprot_tax_mapping(input_fasta, output_tax_mapping)

    assert result == output_tax_mapping
    assert output_tax_mapping.read_text(encoding="utf-8") == (
        "P83346\t92438\nA0A000\t9606\n"
    )


def test_write_uniprot_tax_mapping_rejects_fasta_without_taxonomy_ids(
    tmp_path,
):
    input_fasta = tmp_path / "input.fasta"
    input_fasta.write_text(">custom_identifier\nMPEPTIDE\n", encoding="utf-8")

    with pytest.raises(
        ValueError, match="No UniProtKB taxonomy IDs were parsed"
    ):
        write_uniprot_tax_mapping(input_fasta, tmp_path / "tax_mapping.tsv")
