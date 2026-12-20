"""Tests for pdbe_sifts.config: runtime settings, derived paths and getters."""

import dataclasses
import multiprocessing
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pytest

from pdbe_sifts import config
from pdbe_sifts.config import ccd_cache_path, uniprot_cache_dir


class TestDefaults:
    def test_base_dir_is_the_current_directory(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)

        assert config.Settings().base_dir == tmp_path

    def test_alignment_defaults(self):
        settings = config.Settings()

        assert settings.mmseqs == config.MmseqsSettings(
            sensitivity=5.7,
            min_seq_id=0.9,
            alignment_mode=3,
            db_load_mode=0,
            prefilter_mode=0,
            index_subset=0,
        )
        assert settings.blastp.evalue == 10.0

    def test_optional_paths_are_unset(self):
        settings = config.Settings()

        assert settings.target_db is None
        assert settings.unp_pdb_xrefs is None

    def test_settings_are_immutable(self):
        settings = config.Settings()

        with pytest.raises(dataclasses.FrozenInstanceError):
            settings.base_dir = Path("/elsewhere")
        with pytest.raises(dataclasses.FrozenInstanceError):
            settings.mmseqs.sensitivity = 1.0


class TestDerivedPaths:
    @pytest.fixture
    def settings(self, tmp_path):
        return config.Settings(base_dir=tmp_path)

    @pytest.mark.parametrize(
        ("attribute", "relative_path"),
        [
            ("sifts_dir", ".sifts"),
            ("data_dir", ".sifts/data"),
            ("downloads_dir", ".sifts/downloads"),
            ("cache_dir", ".sifts/cache"),
            ("uniprot_cache_dir", ".sifts/cache/uniprot"),
            ("ccd_cache_dir", ".sifts/cache/ccd"),
            ("three_to_one_csv", ".sifts/data/three_to_one_letter_mapping.csv"),
            ("ncbi_taxa_db", ".sifts/data/ete4/taxa.sqlite"),
            ("ncbi_taxdump_file", ".sifts/downloads/taxdump.tar.gz"),
            ("unp_pdb_xrefs_db", ".sifts/data/uniprot_pdb.duckdb"),
            ("target_db_path", ".sifts/database/sp.db"),
            ("data_entry_dir", "release/data/entry"),
        ],
    )
    def test_paths_are_under_base_dir(
        self, settings, tmp_path, attribute, relative_path
    ):
        assert getattr(settings, attribute) == tmp_path / relative_path

    def test_explicit_target_db_wins(self, tmp_path):
        settings = config.Settings(base_dir=tmp_path, target_db=Path("/db/sp"))

        assert settings.target_db_path == Path("/db/sp")

    def test_explicit_unp_pdb_xrefs_wins(self, tmp_path):
        settings = config.Settings(
            base_dir=tmp_path, unp_pdb_xrefs=Path("/xrefs.duckdb")
        )

        assert settings.unp_pdb_xrefs_db == Path("/xrefs.duckdb")


class TestConfigure:
    def test_returns_and_stores_the_new_settings(self, tmp_path):
        settings = config.configure(base_dir=tmp_path)

        assert settings.base_dir == tmp_path
        assert config.get_settings() is settings

    def test_converts_path_strings(self, tmp_path):
        settings = config.configure(
            base_dir=str(tmp_path),
            target_db="/db/sp",
            unp_pdb_xrefs="/xrefs.duckdb",
        )

        assert settings.base_dir == tmp_path
        assert settings.target_db == Path("/db/sp")
        assert settings.unp_pdb_xrefs == Path("/xrefs.duckdb")

    def test_overrides_keep_the_other_values(self, tmp_path):
        config.configure(base_dir=tmp_path)
        settings = config.configure(target_db="/db/sp")

        assert settings.base_dir == tmp_path
        assert settings.target_db == Path("/db/sp")

    def test_none_clears_an_optional_path(self, tmp_path):
        config.configure(base_dir=tmp_path, target_db="/db/sp")
        settings = config.configure(target_db=None)

        assert settings.target_db is None
        assert settings.target_db_path == tmp_path / ".sifts/database/sp.db"

    def test_settings_object_replaces_everything(self, tmp_path):
        config.configure(target_db="/db/sp")
        settings = config.configure(config.Settings(base_dir=tmp_path))

        assert settings == config.Settings(base_dir=tmp_path)

    def test_settings_object_with_overrides(self, tmp_path):
        settings = config.configure(
            config.Settings(base_dir=tmp_path),
            blastp=config.BlastpSettings(evalue=1e-5),
        )

        assert settings.base_dir == tmp_path
        assert settings.blastp.evalue == 1e-5

    def test_unknown_setting_is_rejected(self):
        with pytest.raises(TypeError):
            config.configure(no_such_setting=1)


class TestGetters:
    @pytest.fixture
    def settings(self, tmp_path):
        return config.configure(
            base_dir=tmp_path,
            target_db="/db/sp",
            unp_pdb_xrefs="/xrefs.duckdb",
            mmseqs=config.MmseqsSettings(
                sensitivity=7.5,
                min_seq_id=0.5,
                alignment_mode=4,
                db_load_mode=2,
                prefilter_mode=1,
                index_subset=2,
            ),
            blastp=config.BlastpSettings(evalue=1e-5),
        )

    def test_path_getters(self, settings, tmp_path):
        assert config.get_conf_user_base_dir() == str(tmp_path)
        assert config.get_conf_user_target_db() == "/db/sp"
        assert config.get_conf_data_entry_dir() == str(
            tmp_path / "release/data/entry"
        )
        assert config.get_conf_unp_pdb_xrefs_path() == Path("/xrefs.duckdb")
        assert (
            config.get_conf_three_to_one_csv_path() == settings.three_to_one_csv
        )
        assert config.get_conf_ncbi_taxa_db_path() == settings.ncbi_taxa_db
        assert config.get_conf_ncbi_taxdump_path() == settings.ncbi_taxdump_file

    def test_alignment_getters(self, settings):
        assert config.get_conf_mmseqs_sensitivity() == 7.5
        assert config.get_conf_mmseqs_min_seq_id() == 0.5
        assert config.get_conf_mmseqs_alignment_mode() == 4
        assert config.get_conf_mmseqs_db_load_mode() == 2
        assert config.get_conf_mmseqs_prefilter_mode() == 1
        assert config.get_conf_mmseqs_index_subset() == 2
        assert config.get_conf_blastp_evalue() == 1e-5


class TestUniprotCacheDir:
    def test_structure(self):
        path = uniprot_cache_dir("P00520", base_dir="/cache/uniprot")
        assert path == "/cache/uniprot/P/P00520"

    def test_first_char_subdir(self):
        path = uniprot_cache_dir("Q9Y6K9", base_dir="/tmp")
        assert "/Q/" in path

    def test_accession_in_path(self):
        path = uniprot_cache_dir("A0A000", base_dir="/tmp")
        assert "A0A000" in path

    def test_defaults_to_the_configured_cache(self, tmp_path):
        config.configure(base_dir=tmp_path)

        assert uniprot_cache_dir("P00520") == str(
            tmp_path / ".sifts/cache/uniprot/P/P00520"
        )


class TestCcdCachePath:
    def test_structure(self):
        path = ccd_cache_path("ALA", base_dir="/cache/ccd")
        assert path == "/cache/ccd/A/ALA/ALA.cif"

    def test_lowercase_is_uppercased(self):
        path = ccd_cache_path("ala", base_dir="/tmp")
        assert "ALA" in path
        assert "ala" not in path

    def test_ends_with_cif(self):
        path = ccd_cache_path("GLY", base_dir="/tmp")
        assert path.endswith(".cif")

    def test_first_char_subdir(self):
        path = ccd_cache_path("MET", base_dir="/tmp")
        assert "/M/" in path

    def test_defaults_to_the_configured_cache(self, tmp_path):
        config.configure(base_dir=tmp_path)

        assert ccd_cache_path("ala") == str(
            tmp_path / ".sifts/cache/ccd/A/ALA/ALA.cif"
        )


class TestSpawnedWorkers:
    """Worker processes started with "spawn" re-import the module from scratch."""

    def _settings_in_worker(self, **pool_kwargs) -> config.Settings:
        with ProcessPoolExecutor(
            max_workers=1,
            mp_context=multiprocessing.get_context("spawn"),
            **pool_kwargs,
        ) as pool:
            return pool.submit(config.get_settings).result()

    def test_worker_sees_settings_passed_to_the_initializer(self, tmp_path):
        settings = config.configure(base_dir=tmp_path, target_db="/db/sp")

        worker_settings = self._settings_in_worker(
            initializer=config.configure,
            initargs=(config.get_settings(),),
        )

        assert worker_settings == settings

    def test_worker_without_initializer_has_the_defaults(self, tmp_path):
        config.configure(base_dir=tmp_path, target_db="/db/sp")

        worker_settings = self._settings_in_worker()

        assert worker_settings.target_db is None
        assert worker_settings.base_dir != tmp_path
