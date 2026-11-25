from unittest.mock import patch

import pytest

from pdbe_sifts import config
from pdbe_sifts.sequence_match.scoring_function_helper import get_tax_weight

_PATCH = "pdbe_sifts.sequence_match.scoring_function_helper.NCBITaxa"


@pytest.fixture(autouse=True)
def taxa_db(tmp_path):
    """Point the settings at an existing (empty) taxa.sqlite."""
    config.configure(config.Settings(base_dir=tmp_path))
    dbfile = config.get_conf_ncbi_taxa_db_path()
    dbfile.parent.mkdir(parents=True)
    dbfile.touch()
    return dbfile


def test_same_taxid():
    assert get_tax_weight(10665, 10665) == 200


def test_child_parent(mock_ncbi):
    with patch(_PATCH, return_value=mock_ncbi):
        assert get_tax_weight(10665, 697290) == 100


def test_sibling(mock_ncbi):
    with patch(_PATCH, return_value=mock_ncbi):
        assert get_tax_weight(10665, 2750851) == 50


def test_cousin(mock_ncbi):
    with patch(_PATCH, return_value=mock_ncbi):
        assert get_tax_weight(10665, 2696339) == 25


def test_distant(mock_ncbi):
    with patch(_PATCH, return_value=mock_ncbi):
        assert get_tax_weight(10665, 3044333) == 0


def test_opens_existing_db_without_rebuilding_and_closes_it(mock_ncbi, taxa_db):
    with patch(_PATCH, return_value=mock_ncbi) as ncbi_taxa:
        get_tax_weight(10665, 697290)
    ncbi_taxa.assert_called_once_with(dbfile=str(taxa_db))
    mock_ncbi.db.close.assert_called_once()


def test_closes_db_when_lineage_fails(mock_ncbi):
    mock_ncbi.get_lineage.side_effect = ValueError("unknown taxid")
    with patch(_PATCH, return_value=mock_ncbi):
        assert get_tax_weight(10665, 697290) == 0
    mock_ncbi.db.close.assert_called_once()


def test_missing_db_raises(taxa_db):
    taxa_db.unlink()
    with (
        patch(_PATCH) as ncbi_taxa,
        pytest.raises(FileNotFoundError, match="download_prereqs"),
    ):
        get_tax_weight(10665, 697290)
    ncbi_taxa.assert_not_called()
