"""Tests for adding, removing, writing and reading meteo dataset definitions."""

import os

from cht_meteo import MeteoDatabase, MeteoDataset


def test_missing_file_gives_empty_database(tmp_path):
    db = MeteoDatabase(path=str(tmp_path))
    db.read_datasets()
    assert db.list_dataset_names() == []


def test_write_read_roundtrip(tmp_path):
    db = MeteoDatabase(path=str(tmp_path / "meteo_database"))
    db.add_dataset(
        "gfs_0p25_northsea",
        "gfs_forecast_0p25",
        lon_range=[-5.0, 10.0],
        lat_range=[50.0, 60.0],
        tau=0,
    )
    db.add_dataset(
        "era5_gulf",
        "era5_reanalysis_0p25",
        lon_range=(-98.0, -80.0),
        lat_range=(18.0, 31.0),
    )
    db.write_datasets()
    toml_file = tmp_path / "meteo_database" / "meteo_database.toml"
    assert toml_file.exists()

    db2 = MeteoDatabase(path=str(tmp_path / "meteo_database"))
    db2.read_datasets()
    assert db2.list_dataset_names() == ["gfs_0p25_northsea", "era5_gulf"]
    md = db2.dataset["gfs_0p25_northsea"]
    assert md.source_name == "gfs_forecast_0p25"
    assert list(md.lon_range) == [-5.0, 10.0]
    assert list(md.lat_range) == [50.0, 60.0]
    assert db2.dataset["era5_gulf"].source_name == "era5_reanalysis_0p25"

    # Writing again gives the same file
    before = toml_file.read_text()
    db2.write_datasets()
    assert toml_file.read_text() == before


def test_generic_dataset_write_read_roundtrip(tmp_path):
    db = MeteoDatabase(path=str(tmp_path))
    db.add_dataset("generic", None, lon_range=[-5.0, 10.0])
    db.write_datasets()

    toml_file = tmp_path / "meteo_database.toml"
    before = toml_file.read_text()
    assert "source" not in before

    db2 = MeteoDatabase(path=str(tmp_path))
    db2.read_datasets()
    md = db2.dataset["generic"]
    assert type(md) is MeteoDataset
    assert md.database_entry["source"] is None

    db2.write_datasets()
    assert toml_file.read_text() == before


def test_remove_dataset(tmp_path):
    db = MeteoDatabase(path=str(tmp_path))
    md = db.add_dataset(
        "gfs_test", "gfs_forecast_0p25", lon_range=[0.0, 1.0], lat_range=[0.0, 1.0]
    )
    os.makedirs(md.path)
    db.remove_dataset("gfs_test", delete_files=True)
    assert db.list_dataset_names() == []
    assert not os.path.exists(md.path)
    db.write_datasets()
    db2 = MeteoDatabase(path=str(tmp_path))
    db2.read_datasets()
    assert db2.list_dataset_names() == []
