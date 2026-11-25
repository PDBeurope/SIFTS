import dataclasses
import sys
from importlib.metadata import PackageNotFoundError
from unittest.mock import MagicMock

import pytest

from pdbe_sifts import cli, config


def test_get_pdbe_sifts_version_from_metadata(monkeypatch):
    monkeypatch.setattr(cli, "metadata_version", lambda name: "9.9.9")

    assert cli._get_pdbe_sifts_version() == "9.9.9"


def test_get_pdbe_sifts_version_is_unknown_when_not_installed(monkeypatch):
    def raise_not_found(name):
        raise PackageNotFoundError(name)

    monkeypatch.setattr(cli, "metadata_version", raise_not_found)

    assert cli._get_pdbe_sifts_version() == "unknown"


def test_mapping_fasta_path_rejects_legacy_literal():
    with pytest.raises(
        cli.argparse.ArgumentTypeError,
        match="mapping FASTA file does not exist",
    ):
        cli._mapping_fasta_path("A:P29373")


def test_segments_cli_rejects_legacy_mapping(monkeypatch, capsys):
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "pdbe_sifts",
            "segments",
            "-i",
            "entry.cif",
            "-o",
            "segments",
            "-m",
            "A:P29373",
        ],
    )

    with pytest.raises(SystemExit, match="2"):
        cli.main()

    assert (
        "mapping FASTA file does not exist: A:P29373" in capsys.readouterr().err
    )


def test_segments_cli_passes_mapping_fasta(tmp_path, monkeypatch):
    cif_path = tmp_path / "entry.cif"
    cif_path.write_text("data_1cbs\n_entry.id 1cbs\n", encoding="utf-8")
    fasta_path = tmp_path / "mapping.fasta"
    fasta_path.write_text(">1cbs|A|MYREF\nACDE\n", encoding="utf-8")
    output_dir = tmp_path / "segments"
    align = MagicMock()
    align.__enter__.return_value = align
    constructor = MagicMock(return_value=align)
    monkeypatch.setattr(
        "pdbe_sifts.sifts_segments_generation.SiftsAlign", constructor
    )
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "pdbe_sifts",
            "--base-dir",
            str(tmp_path),
            "segments",
            "-i",
            str(cif_path),
            "-o",
            str(output_dir),
            "--entry",
            "1cbs",
            "-m",
            str(fasta_path),
        ],
    )

    cli.main()

    assert constructor.call_args.kwargs["mapping_fasta"] == fasta_path
    align.process_entry.assert_called_once_with("1cbs")
    align.__exit__.assert_called_once()


def test_create_tax_file_cli_writes_mapping_and_reports_path(
    tmp_path, monkeypatch, caplog
):
    input_fasta = tmp_path / "input.fasta"
    output_tax_mapping = tmp_path / "taxonomy" / "mapping.tsv"
    input_fasta.write_text(
        ">sp|P29373|RABP2_HUMAN Protein OS=Homo sapiens OX=9606 PE=1\nMPEPTIDE\n",
        encoding="utf-8",
    )
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "pdbe_sifts",
            "--base-dir",
            str(tmp_path),
            "create_tax_file",
            "--input-fasta",
            str(input_fasta),
            "--output-tax-mapping",
            str(output_tax_mapping),
        ],
    )

    cli.main()

    assert output_tax_mapping.read_text(encoding="utf-8") == "P29373\t9606\n"
    assert (
        f"Taxonomy mapping written to: {output_tax_mapping}" in caplog.messages
    )


# --- Settings overrides from the command line ------------------------------


def configure_from(*argv):
    """Parse *argv* and apply it to the settings, as main() does."""
    return cli._configure_from_args(cli.build_parser().parse_args(list(argv)))


def test_base_dir_option_sets_the_base_dir(tmp_path):
    settings = configure_from(
        "--base-dir", str(tmp_path), "sequence_match", "-i", "x.cif"
    )

    assert settings.base_dir == tmp_path
    assert config.get_settings() is settings


def test_base_dir_defaults_to_the_current_directory(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)

    assert configure_from("sequence_match", "-i", "x.cif").base_dir == tmp_path


def test_no_override_flags_keep_the_defaults(tmp_path):
    settings = configure_from(
        "--base-dir", str(tmp_path), "sequence_match", "-i", "x.cif"
    )

    assert settings == config.Settings(base_dir=tmp_path)


def test_sequence_match_alignment_flags(tmp_path):
    settings = configure_from(
        "--base-dir",
        str(tmp_path),
        "sequence_match",
        "-i",
        "x.cif",
        "--mmseqs-sensitivity",
        "7.5",
        "--mmseqs-min-seq-id",
        "0.5",
        "--mmseqs-db-load-mode",
        "2",
        "--mmseqs-prefilter-mode",
        "1",
        "--blastp-evalue",
        "1e-5",
    )

    assert settings.mmseqs.sensitivity == 7.5
    assert settings.mmseqs.min_seq_id == 0.5
    assert settings.mmseqs.db_load_mode == 2
    assert settings.mmseqs.prefilter_mode == 1
    assert settings.blastp.evalue == 1e-5


def test_one_mmseqs_flag_keeps_the_other_mmseqs_settings(tmp_path):
    settings = configure_from(
        "--base-dir",
        str(tmp_path),
        "sequence_match",
        "-i",
        "x.cif",
        "--mmseqs-sensitivity",
        "2",
    )

    assert settings.mmseqs == dataclasses.replace(
        config.MmseqsSettings(), sensitivity=2.0
    )


def test_build_db_index_subset_flag(tmp_path):
    settings = configure_from(
        "--base-dir",
        str(tmp_path),
        "build_db",
        "-i",
        "x.fa",
        "-t",
        "t.tsv",
        "--mmseqs-index-subset",
        "2",
    )

    assert settings.mmseqs.index_subset == 2


@pytest.mark.parametrize(
    "argv",
    [
        ["build_db", "-i", "x.fa", "-t", "t.tsv", "-o", "/db/custom"],
        ["sequence_match", "-i", "x.cif", "-d", "/db/custom"],
    ],
    ids=["build_db -o", "sequence_match -d"],
)
def test_database_path_flags_set_target_db(tmp_path, argv):
    configure_from("--base-dir", str(tmp_path), *argv)

    assert config.get_conf_user_target_db() == "/db/custom"


@pytest.mark.parametrize(
    "argv",
    [
        ["build_db", "-i", "x.fa", "-t", "t.tsv"],
        ["sequence_match", "-i", "x.cif"],
    ],
    ids=["build_db", "sequence_match"],
)
def test_target_db_defaults_under_base_dir(tmp_path, argv):
    configure_from("--base-dir", str(tmp_path), *argv)

    assert config.get_conf_user_target_db() == str(
        tmp_path / ".sifts/database/sp.db"
    )


@pytest.mark.parametrize(
    ("flag", "value"),
    [
        ("--mmseqs-sensitivity", "8"),
        ("--mmseqs-sensitivity", "0.5"),
        ("--mmseqs-min-seq-id", "1.5"),
        ("--mmseqs-min-seq-id", "abc"),
        ("--mmseqs-db-load-mode", "4"),
        ("--mmseqs-prefilter-mode", "3"),
    ],
)
def test_out_of_range_values_are_rejected(flag, value, capsys):
    with pytest.raises(SystemExit, match="2"):
        configure_from("sequence_match", "-i", "x.cif", flag, value)

    assert f"argument {flag}" in capsys.readouterr().err


def test_flags_of_other_commands_are_rejected(capsys):
    with pytest.raises(SystemExit, match="2"):
        configure_from(
            "build_db", "-i", "x.fa", "-t", "t.tsv", "--mmseqs-sensitivity", "2"
        )

    assert (
        "unrecognized arguments: --mmseqs-sensitivity"
        in capsys.readouterr().err
    )


# --- Parser layout -----------------------------------------------------------


def subcommand_parsers():
    parser = cli.build_parser()
    action = next(
        a
        for a in parser._actions
        if isinstance(a, cli.argparse._SubParsersAction)
    )
    return action.choices


@pytest.mark.parametrize("name", sorted(subcommand_parsers()))
def test_required_flags_are_listed_first_under_required_arguments(name):
    parser = subcommand_parsers()[name]
    titles = [group.title for group in parser._action_groups]
    in_mutex_group = {
        action.dest
        for group in parser._mutually_exclusive_groups
        for action in group._group_actions
    }
    required = {
        action.dest
        for action in parser._actions
        if action.required and action.option_strings
    } - in_mutex_group

    if not required:
        assert "Required arguments" not in titles
        return
    group = parser._action_groups[titles.index("Required arguments")]
    assert {action.dest for action in group._group_actions} == required
    assert titles.index("Required arguments") == 1


@pytest.mark.parametrize("name", sorted(subcommand_parsers()))
def test_every_command_has_a_description(name):
    parser = subcommand_parsers()[name]

    assert parser.description


def test_description_has_no_version():
    assert cli.build_parser().description == "PDBe SIFTS mapping pipeline."


@pytest.mark.parametrize(
    ("have_taxdump", "have_db", "downloaded", "built"),
    [
        (False, False, True, True),
        # An earlier run downloaded the taxdump but never built the database
        (True, False, False, True),
        (True, True, False, False),
    ],
)
def test_download_prereqs_builds_missing_taxa_db(
    tmp_path, monkeypatch, have_taxdump, have_db, downloaded, built
):
    import ete4
    from ete4.ncbi_taxonomy import ncbiquery

    settings = config.Settings(base_dir=tmp_path)
    if have_taxdump:
        settings.ncbi_taxdump_file.parent.mkdir(parents=True)
        settings.ncbi_taxdump_file.touch()
    if have_db:
        settings.ncbi_taxa_db.parent.mkdir(parents=True)
        settings.ncbi_taxa_db.touch()

    update_local_taxdump = MagicMock()
    ncbi_taxa = MagicMock()
    monkeypatch.setattr(ncbiquery, "update_local_taxdump", update_local_taxdump)
    monkeypatch.setattr(ete4, "NCBITaxa", ncbi_taxa)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "pdbe_sifts",
            "--base-dir",
            str(tmp_path),
            "download_prereqs",
            "--ncbi-tax-db",
        ],
    )

    cli.main()

    assert update_local_taxdump.called is downloaded
    assert ncbi_taxa.called is built
