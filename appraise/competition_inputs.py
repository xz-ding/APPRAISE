"""Read the existing APPRAISE CSV inputs for a custom pairwise competition."""

import csv
import hashlib
import math
import re
from pathlib import Path

from .modeling_backends import discover_structure_files, extract_appraise_job_name


_RECEPTOR_COLUMNS = {
    "name": ("receptor_name", "Receptor name"),
    "sequence": ("receptor_seq", "Sequence used for modeling"),
    "anchor": ("anchor_site", "Anchor site"),
    "dmax_angstrom": ("dmax_angstrom", "Dmax (Å) (HullRad measurement)"),
    "axial_ratio": ("axial_ratio", "Axial ratio * (HullRad measurement)"),
    "rminor_angstrom": ("rminor_angstrom", "Rminor (Å)"),
}
_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")


def csv_rows(path, columns):
    with Path(path).expanduser().open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if not set(columns) <= set(reader.fieldnames or ()):
            raise ValueError(f"Expected columns {', '.join(columns)} in {Path(path).name}.")
        return [{key: (value or "").strip() for key, value in row.items() if key is not None}
                for row in reader]


def _label(value):
    name = re.sub(r"\s+", "-", value.replace("β", "b").replace("₂", "2"))
    if (not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,62}", name)
            or any(separator in name.lower() for separator in
                   ("_and_", "_vs_", "_targeting_peptide_", "_receptor_model", "_relaxed_", "_unrelaxed_"))):
        raise ValueError(f"Use a short APPRAISE-compatible name for {value!r} (letters, numbers, periods, underscores or hyphens).")
    return name


def _sequence(value, name):
    sequence = "".join(value.split()).upper()
    if not sequence or not set(sequence) <= _AMINO_ACIDS:
        raise ValueError(f"Supply an exact protein sequence with standard amino-acid codes for {name!r}.")
    return sequence


def candidates(path):
    rows = csv_rows(path, ("peptide_name", "peptide_seq"))
    names = [_label(row["peptide_name"]) for row in rows]
    if len(names) < 2 or len({name.casefold() for name in names}) != len(names):
        raise ValueError("Supply at least two distinct candidate names in the candidate CSV.")
    return {name: _sequence(row["peptide_seq"], name) for name, row in zip(names, rows)}


def receptor(path, selected_name, known):
    rows = csv_rows(path, ())
    names = _RECEPTOR_COLUMNS["name"]
    if selected_name:
        rows = [row for row in rows if any(row.get(column) == selected_name for column in names)]
    if len(rows) != 1:
        raise ValueError("Supply one receptor row, or select exactly one with --receptor-name.")
    row = rows[0]
    values = {key: next((row[column] for column in columns if row.get(column)), "")
              for key, columns in _RECEPTOR_COLUMNS.items()}
    name = _label(values["name"])
    sequence = _sequence(values["sequence"], name)
    geometry = ("anchor", "dmax_angstrom", "axial_ratio", "rminor_angstrom")
    if sequence == known["sequence"] and not any(values[key] for key in geometry):
        return dict(known, name=name)
    if not all(values[key] for key in geometry):
        raise ValueError("Supply anchor_site, dmax_angstrom, axial_ratio and rminor_angstrom for this exact receptor construct.")
    anchor = re.sub(r"[\s-]", "", values["anchor"]).lower()
    if anchor in {"n", "nterm", "nterminus"}:
        anchor = "N-term"
    elif anchor in {"c", "cterm", "cterminus"}:
        anchor = "C-term"
    elif anchor.isdecimal() and 1 <= int(anchor) <= len(sequence):
        anchor = int(anchor)
    else:
        raise ValueError("Choose N-term, C-term, or a residue number in the modeled receptor construct.")
    numbers = {}
    for key in geometry[1:]:
        try:
            number = float(values[key])
        except ValueError:
            number = math.nan
        if not math.isfinite(number) or number <= 0 or (key == "axial_ratio" and number < 1):
            raise ValueError(f"Invalid {key}. Enter a finite positive number, with axial_ratio at least 1.")
        numbers[key] = number
    return dict(numbers, name=name, sequence=sequence, anchor=anchor)


def imported_structures(directory, jobs, predictions):
    """Freeze the ordered files and their byte hashes before measuring any models."""
    directory = Path(directory).expanduser().resolve()
    if not directory.is_dir():
        raise ValueError("Supply an existing directory containing the predicted structures.")
    sources = {job: [] for job in jobs}
    for file in discover_structure_files(str(directory), use_relaxed=False):
        path = Path(file)
        try:
            job = extract_appraise_job_name(path)
        except ValueError:
            continue
        if job not in sources:
            continue
        sources[job].append({"path": str(path.relative_to(directory)), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
    for job, files in sources.items():
        if len(files) != predictions:
            raise ValueError(f"{job}: expected {predictions} saved predictions, found {len(files)}. "
                             "Keep the APPRAISE job name in each filename or parent folder.")
        if len({f["sha256"] for f in files}) != len(files):
            raise ValueError(f"{job}: saved predictions contain duplicate model files.")
    return sources
