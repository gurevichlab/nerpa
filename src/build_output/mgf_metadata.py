"""Read experimental metadata for the Nerpa-MS report."""

from collections.abc import Iterator
from math import isfinite
from pathlib import Path
from typing import TypedDict


class SpectrumMetadata(TypedDict):
    precursor_mass: float | None
    retention_time_seconds: float | None


_ID_FIELDS = ("TITLE", "SPECTRUM_ID", "ID", "FEATURE_ID", "FEATURE", "SCANS", "SCAN")
_PRECURSOR_FIELDS = ("PEPMASS", "PRECURSOR_MZ", "PRECURSORMZ", "PMASS")
_METADATA_FIELDS = {*_ID_FIELDS, *_PRECURSOR_FIELDS, "RTINSECONDS"}


def _mgf_files(path: Path) -> list[Path]:
    """A single MGF file, or every MGF file in a directory (like Kakapo does)."""
    if not path.is_dir():
        return [path]
    return sorted(file for file in path.iterdir()
                  if file.is_file() and file.suffix.lower() == ".mgf")


def _spectrum_headers(path: Path) -> Iterator[dict[str, str]]:
    for mgf_file in _mgf_files(path):
        yield from _spectrum_headers_in_file(mgf_file)


def _spectrum_headers_in_file(path: Path) -> Iterator[dict[str, str]]:
    header: dict[str, str] | None = None
    with path.open(encoding="utf-8", errors="replace") as mgf:
        for line in mgf:
            line = line.strip()
            if line == "BEGIN IONS":
                header = {}
            elif line == "END IONS" and header is not None:
                yield header
                header = None
            elif header is not None:
                key, sep, value = line.partition("=")
                key = key.strip().upper()
                if sep and key in _METADATA_FIELDS:
                    header[key] = value.strip()


def _read_number(text: str) -> float | None:
    try:
        value = float(text)
    except ValueError:
        return None
    return value if isfinite(value) and value >= 0 else None


def read_mgf_metadata(
    path: Path, spectra: dict[str, dict],
) -> dict[str, SpectrumMetadata]:
    """Join MGF headers to Kakapo's exported spectrum IDs."""
    # Kakapo appends _<index> to repeated IDs after filtering spectra. The
    # suffix is not the raw block number, so use the exported precursor to
    # distinguish duplicate headers when it can identify one unambiguously.
    repeated_bases = {
        spectrum_id: base
        for spectrum_id in spectra
        for base, sep, suffix in [spectrum_id.rpartition("_")]
        if sep and suffix.isdecimal()
    }
    requested_ids = spectra.keys() | set(repeated_bases.values())
    headers_by_id: dict[str, list[SpectrumMetadata]] = {}
    for index, header in enumerate(_spectrum_headers(path), start=1):
        spectrum_id = next((header[key] for key in _ID_FIELDS if header.get(key)), f"spectrum_{index}")
        if spectrum_id not in requested_ids:
            continue
        precursor = next((header[key] for key in _PRECURSOR_FIELDS if header.get(key)), "")
        headers_by_id.setdefault(spectrum_id, []).append({
            # PEPMASS may include intensity after the precursor m/z.
            "precursor_mass": _read_number(precursor.split(maxsplit=1)[0]) if precursor else None,
            "retention_time_seconds": _read_number(header.get("RTINSECONDS", "")),
        })

    metadata: dict[str, SpectrumMetadata] = {}
    for spectrum_id, spectrum in spectra.items():
        candidates = headers_by_id.get(spectrum_id, [])
        base_candidates = headers_by_id.get(repeated_bases.get(spectrum_id, ""), [])
        if len(base_candidates) > 1:
            candidates = [*candidates, *base_candidates]
        if len(candidates) > 1:
            candidates = [item for item in candidates if item["precursor_mass"] == spectrum.get("precursor_mass")]
        # If ambiguous, show only values that agree across the remaining headers.
        masses = {item["precursor_mass"] for item in candidates}
        times = {item["retention_time_seconds"] for item in candidates}
        metadata[spectrum_id] = {
            "precursor_mass": masses.pop() if len(masses) == 1 else None,
            "retention_time_seconds": times.pop() if len(times) == 1 else None,
        }
    return metadata
