"""Tests for SiftsSequenceMatch.process: which identity cut-off reaches the parser."""

import dataclasses
from unittest.mock import MagicMock

import pytest

from pdbe_sifts import config
from pdbe_sifts.sequence_match.sequence_match_parser import IDENTITY_CUTOFF
from pdbe_sifts.sifts_sequence_match import SiftsSequenceMatch


@pytest.fixture
def parser_class(monkeypatch):
    """Replace the parser and record how it was constructed."""

    def make_parser(tool, hits_path, result_dir, **kwargs):
        (result_dir / "hits.duckdb").write_bytes(b"db")
        return MagicMock()

    parser_class = MagicMock(side_effect=make_parser)
    monkeypatch.setattr(
        "pdbe_sifts.sifts_sequence_match.SequenceMatchParser", parser_class
    )
    return parser_class


def run_sequence_match(tmp_path, monkeypatch, tool):
    pipeline = SiftsSequenceMatch(
        input_file=tmp_path / "1abc.cif",
        out_dir=tmp_path / "out",
        db_file=tmp_path / "sp.db",
        tool=tool,
    )
    monkeypatch.setattr(
        pipeline,
        "process_input_file",
        lambda result_dir: (result_dir / "1abc.fasta", "1abc"),
    )
    monkeypatch.setattr(
        pipeline,
        "search",
        lambda entry, fasta, result_dir: result_dir / "hits_1abc.tsv",
    )
    pipeline.process()


def test_mmseqs_hits_use_the_configured_min_seq_id(
    tmp_path, monkeypatch, parser_class
):
    config.configure(
        mmseqs=dataclasses.replace(config.MmseqsSettings(), min_seq_id=0.5)
    )

    run_sequence_match(tmp_path, monkeypatch, "mmseqs")

    assert parser_class.call_args.kwargs["identity_cutoff"] == 0.5


def test_mmseqs_hits_use_the_default_min_seq_id(
    tmp_path, monkeypatch, parser_class
):
    run_sequence_match(tmp_path, monkeypatch, "mmseqs")

    assert (
        parser_class.call_args.kwargs["identity_cutoff"]
        == config.MmseqsSettings().min_seq_id
    )


def test_blastp_hits_use_the_fixed_cutoff(tmp_path, monkeypatch, parser_class):
    config.configure(
        mmseqs=dataclasses.replace(config.MmseqsSettings(), min_seq_id=0.5)
    )

    run_sequence_match(tmp_path, monkeypatch, "blastp")

    assert parser_class.call_args.kwargs["identity_cutoff"] == IDENTITY_CUTOFF
