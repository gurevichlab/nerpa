from pathlib import Path

from src.build_output.mgf_metadata import read_mgf_metadata


def test_metadata_comes_from_mgf(tmp_path: Path) -> None:
    mgf = tmp_path / "spectra.mgf"
    mgf.write_text(
        "RTINSECONDS=333\n"
        "BEGIN IONS\nTITLE=sample=1\nSCANS=10\nPEPMASS=456.78912 200\nrtinseconds = 0\nEND IONS\n"
        "BEGIN IONS\nSCANS=20\nPRECURSOR_MZ=500.5\nRTINSECONDS=NaN\nEND IONS\n"
        "BEGIN IONS\nPEPMASS=600\nEND IONS\n"
        "BEGIN IONS\nTITLE=not matched\nPEPMASS=700\nRTINSECONDS=30\nEND IONS\n",
        encoding="utf-8",
    )
    spectra = {
        "sample=1": {"precursor_mass": 1},
        "20": {},
        "spectrum_3": {},
        "missing_id": {"precursor_mass": 2},
    }

    assert read_mgf_metadata(mgf, spectra) == {
        "sample=1": {"precursor_mass": 456.78912, "retention_time_seconds": 0.0},
        "20": {"precursor_mass": 500.5, "retention_time_seconds": None},
        "spectrum_3": {"precursor_mass": 600.0, "retention_time_seconds": None},
        "missing_id": {"precursor_mass": None, "retention_time_seconds": None},
    }


def test_duplicate_ids_do_not_get_wrong_retention_time(tmp_path: Path) -> None:
    mgf = tmp_path / "duplicates.mgf"
    mgf.write_text(
        "BEGIN IONS\nTITLE=duplicate\nPEPMASS=100\nRTINSECONDS=1\nEND IONS\n"
        "BEGIN IONS\nTITLE=duplicate\nPEPMASS=300\nRTINSECONDS=2\nEND IONS\n"
        "BEGIN IONS\nTITLE=duplicate\nPEPMASS=100\nRTINSECONDS=3\nEND IONS\n",
        encoding="utf-8",
    )
    spectra = {"duplicate_0": {"precursor_mass": 300}, "duplicate_1": {"precursor_mass": 100}}

    assert read_mgf_metadata(mgf, spectra) == {
        "duplicate_0": {"precursor_mass": 300.0, "retention_time_seconds": 2.0},
        "duplicate_1": {"precursor_mass": 100.0, "retention_time_seconds": None},
    }
