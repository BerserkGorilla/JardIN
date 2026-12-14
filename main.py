"""Run C structure-solution methods and merge results into CIF files."""

from __future__ import annotations

import argparse
from array import array
import ctypes
from dataclasses import dataclass
import gzip
import json
import os
import shutil
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import textwrap
import time
from typing import Sequence

import gemmi


@dataclass(frozen=True)
class Reflection:
    h: int
    k: int
    l: int
    values: tuple[float | None, ...]
    raw_values: tuple[str, ...]


@dataclass(frozen=True)
class HklData:
    reflections: tuple[Reflection, ...]
    columns: tuple[str, ...]
    source: Path | None


@dataclass(frozen=True)
class CrystalData:
    structure: gemmi.Structure | gemmi.SmallStructure
    hkl: HklData
    source_path: Path
    # SHELX SFAC/UNIT of a .ins input, or of a CIF's _chemical_formula_sum
    # (empty / None without either)
    sfac: tuple[str, ...] = ()
    unit: tuple[float, ...] | None = None
    # Z the CIF formula was multiplied by for UNIT (None: not from a CIF)
    formula_z: int | None = None


METHOD_EXECUTABLES = {
    "direct": "direct",
    "intrinsic-phasing": "intrinsic_phasing",
    "charge-flipping": "charge_flipping",
}
# methods run in the solver library (the others call a backend executable)
IN_LIBRARY_METHODS = ("direct", "intrinsic-phasing", "charge-flipping")

SOLVER_LIBRARY_NAME = (
    "direct_methods.dll" if os.name == "nt" else "libdirect_methods.so"
)

# Standard SHELXL weighting scheme (WGHT a b, as in jardin.h) written to every
# generated .res and CIF so a refinement can start from it:
#   w = 1 / [sigma^2(Fo^2) + (a P)^2 + b P],  P = (Fo^2 + 2 Fc^2) / 3
WEIGHT_A = 0.1
WEIGHT_B = 0.0


def _add_weighting_scheme(block: gemmi.cif.Block) -> None:
    """Add the standard weighting scheme to a CIF block (core CIF items, in
    the tag style of the block), unless the block already has one."""
    dotted = bool(block.find_loop("_atom_site.label")) and not block.find_loop(
        "_atom_site_label"
    )
    prefix = "_refine_ls." if dotted else "_refine_ls_"
    if block.find_value(prefix + "weighting_scheme") is not None:
        return
    details = (
        f"w=1/[\\s^2^(Fo^2^)+({WEIGHT_A:.4f}P)^2^+{WEIGHT_B:.4f}P] "
        "where P=(Fo^2^+2Fc^2^)/3"
    )
    block.set_pair(prefix + "weighting_scheme", "calc")
    block.set_pair(prefix + "weighting_details", gemmi.cif.quote(details))


def _read_embedded_hkl(block: gemmi.cif.Block) -> HklData:
    prefix = "_refln."
    h_column = block.find_loop(f"{prefix}index_h")
    if not h_column:
        prefix = "_refln_"
        h_column = block.find_loop(f"{prefix}index_h")
    if not h_column:
        return HklData((), (), None)

    loop = h_column.get_loop()
    all_tags = [str(tag) for tag in loop.tags]
    table = block.find(prefix, [tag[len(prefix):] for tag in all_tags])
    index_columns = [
        all_tags.index(f"{prefix}index_{axis}") for axis in "hkl"
    ]
    value_columns = [
        i for i in range(len(all_tags)) if i not in index_columns
    ]

    reflections = []
    for row_number, row in enumerate(table, start=1):
        try:
            h, k, l = (int(row[i]) for i in index_columns)
            raw_values = tuple(row[i] for i in value_columns)
            values = tuple(_parse_cif_number(value) for value in raw_values)
        except (ValueError, IndexError) as error:
            raise ValueError(
                f"Invalid embedded HKL reflection on CIF row {row_number}"
            ) from error
        reflections.append(Reflection(h, k, l, values, raw_values))

    return HklData(
        tuple(reflections),
        tuple(all_tags[i] for i in value_columns),
        None,
    )


def _split_shelx_hkl(line: str) -> list[str] | None:
    """Fields of a SHELX HKLF record in its fixed columns (3I4, 2F8, then
    the rest, e.g. the batch number, split on whitespace), so that values
    filling their whole field (-12-10, 12345.67 after an index) are read
    correctly.  None when the line does not fit that layout."""
    text = line.rstrip("\r\n")
    if len(text) < 12:
        return None
    fields = [text[i:i + 4].strip() for i in (0, 4, 8)]
    try:
        for field in fields:
            int(field)  # each index must fill its 4 columns alone
        for start in (12, 20):
            chunk = text[start:start + 8].strip()
            if not chunk:
                break
            float(chunk)
            fields.append(chunk)
        else:
            fields.extend(text[28:].split())
    except ValueError:
        return None
    return fields


def _read_hkl_file(path: Path) -> HklData:
    reflections = []
    with path.open(encoding="utf-8") as hkl_file:
        for line_number, line in enumerate(hkl_file, start=1):
            stripped = line.split()
            if not stripped or stripped[0].startswith(("#", "!")):
                continue
            # fields separated by whitespace; when that fails (in SHELX's
            # fixed columns a value that fills its field touches the one
            # before it: -12-10, 112345.67), the SHELX columns 3I4, 2F8
            fields = stripped
            try:
                if len(fields) < 3:
                    raise ValueError("fewer than 3 fields")
                h = int(fields[0])
                k = int(fields[1])
                l = int(fields[2])
                values = tuple(map(float, fields[3:]))
            except ValueError as error:
                fields = _split_shelx_hkl(line)
                if fields is None:
                    raise ValueError(
                        f"Invalid HKL record at {path}:{line_number}: "
                        f"{line.rstrip()!r} (neither whitespace-separated "
                        "nor in the SHELX columns 3I4, 2F8)"
                    ) from error
                h, k, l = (int(field) for field in fields[:3])
                values = tuple(map(float, fields[3:]))
            if h == 0 and k == 0 and l == 0:
                break
            reflections.append(Reflection(h, k, l, values, tuple(fields[3:])))

    return HklData(tuple(reflections), (), path)


def _ins_element(name: str) -> str:
    match = re.match(r"[A-Za-z]+", name)
    if not match:
        return name
    letters = match.group(0)
    if len(letters) >= 2:
        candidate = letters[:2].capitalize()
        try:
            gemmi.Element(candidate)
            return candidate
        except RuntimeError:
            pass
    return letters[0].upper()


# Lattice centring translations for SHELX LATT |n| = 1..7 (P I R F A B C).
_LATT_CENTRING = {
    1: [],
    2: ["1/2,1/2,1/2"],
    3: ["2/3,1/3,1/3", "1/3,2/3,2/3"],
    4: ["0,1/2,1/2", "1/2,0,1/2", "1/2,1/2,0"],
    5: ["0,1/2,1/2"],
    6: ["1/2,0,1/2"],
    7: ["1/2,1/2,0"],
}


def _expand_shelx_symmetry(
    symm: Sequence[str], latt: int, path: Path
) -> list[str]:
    """Return the full list of operations implied by SYMM and LATT.

    SHELX lists neither the identity, nor the operations generated by the
    centre of symmetry (LATT > 0) or the lattice centring (|LATT| > 1).
    """
    try:
        base = [gemmi.Op("x,y,z")] + [gemmi.Op(text) for text in symm]
    except RuntimeError as error:
        raise ValueError(f"Invalid SYMM record in {path}: {error}") from error
    if latt > 0:
        inversion = gemmi.Op("-x,-y,-z")
        base += [inversion * op for op in base]
    centrings = [gemmi.Op("x,y,z")] + [
        gemmi.Op(
            ",".join(
                f"{axis}+{shift}" if shift != "0" else axis
                for axis, shift in zip("xyz", vector.split(","))
            )
        )
        for vector in _LATT_CENTRING[abs(latt)]
    ]
    operations: list[str] = []
    for centring in centrings:
        for op in base:
            triplet = (centring * op).wrap().triplet()
            if triplet not in operations:
                operations.append(triplet)
    return operations


def _read_ins_file(path: str | Path) -> tuple[gemmi.cif.Document, gemmi.SmallStructure]:
    """Parse the structure and unit-cell records from a SHELX .ins file."""
    path = Path(path)
    sfac_elements: list[str] = []
    symmetry_operations: list[str] = []
    atoms: list[tuple[str, str, float, float, float, float, float]] = []
    cell: tuple[float, ...] | None = None
    wavelength: float = 0.0
    latt = 1  # SHELX default: centrosymmetric, primitive

    with path.open(encoding="utf-8-sig") as ins_file:
        for line_number, line in enumerate(ins_file, start=1):
            line = line.strip()
            if not line or line.startswith(("REM", "!", "#")):
                continue
            fields = line.split()
            keyword = fields[0].upper()

            if keyword == "CELL":
                # CELL wavelength a b c alpha beta gamma
                if len(fields) < 8:
                    raise ValueError(
                        f"Incomplete CELL record in {path}:{line_number}; "
                        "expected the wavelength and six cell parameters"
                    )
                try:
                    wavelength = float(fields[1])
                    cell = tuple(float(value) for value in fields[2:8])
                except ValueError as error:
                    raise ValueError(
                        f"Invalid CELL record in {path}:{line_number}"
                    ) from error
            elif keyword == "SFAC":
                sfac_elements.extend(
                    element
                    for element in fields[1:]
                    if element != "!"
                    and not element.startswith("#")
                    and not re.match(r"^-?\d", element)
                )
            elif keyword == "SYMM" and len(fields) >= 2:
                # The operation may contain spaces ("SYMM -X, 1/2+Y, -Z").
                symmetry_operations.append(line.split(None, 1)[1].strip())
            elif keyword == "LATT" and len(fields) >= 2:
                try:
                    latt = int(fields[1])
                except ValueError as error:
                    raise ValueError(
                        f"Invalid LATT record in {path}:{line_number}"
                    ) from error
                if latt == 0 or abs(latt) > 7:
                    raise ValueError(
                        f"Invalid LATT record in {path}:{line_number}; "
                        "expected +-1 to +-7"
                    )
            elif len(fields) >= 7:
                sfac_field = fields[1]
                try:
                    coordinates = tuple(float(value) for value in fields[2:5])
                    occupancy = float(fields[5])
                    if len(fields) >= 7:
                        isotropic_u = float(fields[6])
                    else:
                        isotropic_u = 0.05
                except ValueError:
                    continue

                if sfac_field.isdigit():
                    index = int(sfac_field) - 1
                    element = (
                        sfac_elements[index]
                        if 0 <= index < len(sfac_elements)
                        else _ins_element(fields[0])
                    )
                else:
                    element = sfac_field
                element = _ins_element(element)
                occupancy = 1.0 if occupancy > 2.0 else occupancy
                atoms.append(
                    (
                        fields[0],
                        element,
                        coordinates[0],
                        coordinates[1],
                        coordinates[2],
                        occupancy,
                        isotropic_u,
                    )
                )

    # Core (small-molecule) CIF tags, the same style the CIF reader and
    # gemmi.make_small_structure_from_block expect.
    document = gemmi.cif.Document()
    block = document.add_new_block(path.stem)
    if cell is not None:
        block.set_pair("_cell_length_a", str(cell[0]))
        block.set_pair("_cell_length_b", str(cell[1]))
        block.set_pair("_cell_length_c", str(cell[2]))
        block.set_pair("_cell_angle_alpha", str(cell[3]))
        block.set_pair("_cell_angle_beta", str(cell[4]))
        block.set_pair("_cell_angle_gamma", str(cell[5]))
    if wavelength:
        block.set_pair("_diffrn_radiation_wavelength", str(wavelength))

    operations = _expand_shelx_symmetry(symmetry_operations, latt, path)
    loop = block.init_loop("_symmetry_equiv_", ["pos_as_xyz"])
    for operation in operations:
        loop.add_row([gemmi.cif.quote(operation)])

    if atoms:
        loop = block.init_loop(
            "_atom_site_",
            [
                "label",
                "type_symbol",
                "fract_x",
                "fract_y",
                "fract_z",
                "occupancy",
                "U_iso_or_equiv",
            ],
        )
        for atom in atoms:
            loop.add_row(
                [
                    gemmi.cif.quote(atom[0]),
                    gemmi.cif.quote(atom[1]),
                    str(atom[2]),
                    str(atom[3]),
                    str(atom[4]),
                    str(atom[5]),
                    str(atom[6]),
                ]
            )

    small_structure = gemmi.SmallStructure()
    if cell is not None:
        small_structure.cell = gemmi.UnitCell(*cell)
    if wavelength:
        small_structure.wavelength = wavelength
    small_structure.spacegroup = gemmi.find_spacegroup_by_name("P 1")
    small_structure.symops = operations
    for label, element, x, y, z, occupancy, isotropic_u in atoms:
        atom = gemmi.Atom()
        atom.name = label
        atom.element = gemmi.Element(element)
        atom.pos = gemmi.Position(x, y, z)
        atom.occ = occupancy
        small_structure.add_site(
            gemmi.SmallStructure.Site(atom, small_structure.cell)
        )

    return document, small_structure


def _read_ins_sfac_unit(
    path: str | Path,
) -> tuple[tuple[str, ...], tuple[float, ...] | None]:
    """Return the SFAC entries and UNIT values of a SHELX .ins file.

    Both the short form (SFAC C H N O) and the long form (SFAC label
    followed by scattering-factor coefficients) are read; numbers on SFAC
    lines are skipped.  The element symbols are validated by the C library.
    """
    path = Path(path)
    sfac: list[str] = []
    unit: tuple[float, ...] | None = None
    with path.open(encoding="utf-8-sig") as ins_file:
        for line_number, line in enumerate(ins_file, start=1):
            fields = line.split("!", 1)[0].split()
            if not fields:
                continue
            keyword = fields[0].upper()
            if keyword == "SFAC":
                sfac.extend(
                    field
                    for field in fields[1:]
                    if field != "="
                    and not re.match(r"^[-+]?(\d|\.\d)", field)
                )
            elif keyword == "UNIT":
                try:
                    unit = tuple(float(value) for value in fields[1:])
                except ValueError as error:
                    raise ValueError(
                        f"Invalid UNIT record in {path}:{line_number}"
                    ) from error
    return tuple(sfac), unit


def convert_ins_to_cif(ins_path: Path, output_cif: Path) -> None:
    """Convert SHELX .ins structure metadata to a CIF for C backends."""
    ins_path = Path(ins_path)
    output_cif = Path(output_cif)
    document, _ = _read_ins_file(ins_path)
    _add_weighting_scheme(document.sole_block())
    document.write_file(str(output_cif))


def load_crystal_data(
    cif_path: str | Path, hkl_path: str | Path | None = None
) -> CrystalData:
    """Parse a CIF or SHELX INS structure and companion reflection data.

    When a companion HKL path is supplied, its reflections take precedence
    over any reflection loop embedded in the CIF.
    """
    cif_path = Path(cif_path)
    if cif_path.suffix.lower() == ".ins":
        document, structure = _read_ins_file(cif_path)
        structure_block = next(iter(document), None)
        embedded_hkl = (
            _read_embedded_hkl(structure_block)
            if structure_block is not None
            else HklData((), (), None)
        )
        companion_path = (
            Path(hkl_path)
            if hkl_path is not None
            else cif_path.with_suffix(".hkl")
        )
        if hkl_path is not None or companion_path.is_file():
            hkl = _read_hkl_file(companion_path)
        else:
            hkl = embedded_hkl
        sfac, unit = _read_ins_sfac_unit(cif_path)
        return CrystalData(
            structure=structure,
            hkl=hkl,
            source_path=cif_path,
            sfac=sfac,
            unit=unit,
        )

    document = gemmi.cif.read_file(str(cif_path))
    structure_block = next(
        (
            block
            for block in document
            if block.find_loop("_atom_site.label_atom_id")
            or block.find_loop("_atom_site_label")
        ),
        None,
    )
    if structure_block is None:
        raise ValueError(f"No atom-site structure found in {cif_path}")

    if structure_block.find_loop("_atom_site_label"):
        structure = gemmi.make_small_structure_from_block(structure_block)
    else:
        structure = gemmi.make_structure_from_block(structure_block)
    embedded_hkl = _read_embedded_hkl(structure_block)
    if not embedded_hkl.reflections:
        embedded_hkl = next(
            (
                data
                for block in document
                if (data := _read_embedded_hkl(block)).reflections
            ),
            embedded_hkl,
        )

    companion_path = (
        Path(hkl_path) if hkl_path is not None else cif_path.with_suffix(".hkl")
    )
    if hkl_path is not None or companion_path.is_file():
        hkl = _read_hkl_file(companion_path)
    else:
        hkl = embedded_hkl

    sfac, unit, formula_z = _cif_sfac_unit(document, structure_block, structure)
    return CrystalData(
        structure=structure,
        hkl=hkl,
        source_path=cif_path,
        sfac=sfac,
        unit=unit,
        formula_z=formula_z,
    )


def _parse_formula(text: str) -> list[tuple[str, float]]:
    """Element counts of a CIF formula ('C12 H10 N2 O', 'Ag0.40 Li0.60 S2
    Sb', 'C6H6'), in order of first appearance; D and T count as H."""
    counts: dict[str, float] = {}
    for symbol, number in re.findall(r"([A-Z][a-z]?)\s*(\d+(?:\.\d*)?|\.\d+)?",
                                     text):
        symbol = "H" if symbol in ("D", "T") else symbol
        counts[symbol] = counts.get(symbol, 0.0) + (
            float(number) if number else 1.0)
    return [(symbol, count) for symbol, count in counts.items() if count > 0]


def _cif_sfac_unit(
    document: gemmi.cif.Document,
    structure_block: gemmi.cif.Block,
    structure: gemmi.SmallStructure | gemmi.Structure,
) -> tuple[tuple[str, ...], tuple[float, ...] | None, int | None]:
    """SFAC, UNIT and Z of a CIF input from _chemical_formula_sum: the
    formula times _cell_formula_units_Z, or, without Z, times the Z that
    gives about 18 A^3 per non-H atom.  Empty when the CIF has no formula."""
    blocks = [structure_block] + [b for b in document if b is not structure_block]
    formula = None
    z = None
    for block in blocks:
        if formula is None:
            value = block.find_value("_chemical_formula_sum")
            if value is not None and gemmi.cif.as_string(value).strip() not in (
                    "", "?", "."):
                formula = _parse_formula(gemmi.cif.as_string(value))
        if z is None:
            value = block.find_value("_cell_formula_units_Z")
            parsed = (_value_and_esd(gemmi.cif.as_string(value))
                      if value is not None else None)
            if parsed is not None and parsed[0] >= 1:
                z = parsed[0]
    if not formula:
        return (), None, None
    if z is None:
        heavy = sum(count for symbol, count in formula if symbol != "H")
        volume = structure.cell.volume if structure.cell.is_crystal() else 0.0
        z = max(1, round(volume / (18.0 * heavy))) if heavy > 0 else 1
    z = int(round(z))
    return (tuple(symbol for symbol, _ in formula),
            tuple(round(count * z, 4) for _, count in formula),
            z)


def _parse_cif_number(value: str) -> float | None:
    if value in (".", "?"):
        return None
    return float(re.sub(r"\(\d+\)(?=[eE]|$)", "", value))


def _shelx_number(value: float) -> str:
    """A SHELX F8 field: 2 decimals, fewer when the value needs the room."""
    for decimals in (2, 1, 0):
        text = f"{value:8.{decimals}f}"
        if len(text) <= 8:
            return text
    raise ValueError(f"{value} does not fit the SHELX HKL columns")


# reflection columns (CIF tag without _refln_) usable for SHELX HKLF data:
# (value, sigma, HKLF code: 4 intensities or F^2, 3 amplitudes F)
_SHELX_HKL_COLUMNS = (
    ("F_squared_meas", "F_squared_sigma", 4),
    ("intensity_meas", "intensity_sigma", 4),
    ("pdbx_data_1", "pdbx_data_2", 4),   # a JardIN CIF of an HKLF 4 file
    ("F_meas", "F_sigma", 3),
    ("F_meas_au", "F_meas_sigma_au", 3),
)


def shelx_hkl_text(hkl: HklData) -> tuple[str, int] | None:
    """The reflections as a SHELX .hkl file (3I4, 2F8, I4 batch; ending
    with the 0 0 0 record) and its HKLF code (4: Fo^2 or I, 3: Fo); None
    when no column holds intensities or amplitudes."""
    if hkl.columns:
        names = [
            tag.split(".", 1)[1] if tag.startswith("_refln.")
            else tag[len("_refln_"):]
            for tag in hkl.columns
        ]
        for value_name, sigma_name, code in _SHELX_HKL_COLUMNS:
            if value_name in names:
                value_at = names.index(value_name)
                sigma_at = (names.index(sigma_name)
                            if sigma_name in names else None)
                batch_at = None
                break
        else:
            return None
    else:  # a SHELX .hkl file: Fo^2, sigma, batch
        value_at, sigma_at, batch_at, code = 0, 1, 2, 4
    lines = []
    for r in hkl.reflections:
        if not all(-999 <= i <= 9999 for i in (r.h, r.k, r.l)):
            continue
        value = r.values[value_at] if value_at < len(r.values) else None
        if value is None:
            continue
        sigma = (r.values[sigma_at]
                 if sigma_at is not None and sigma_at < len(r.values)
                 else None)
        line = (f"{r.h:4d}{r.k:4d}{r.l:4d}{_shelx_number(value)}"
                f"{_shelx_number(sigma if sigma is not None else 0.0)}")
        if batch_at is not None and batch_at < len(r.values):
            batch = r.values[batch_at]
            if batch is not None and batch == int(batch) and \
                    -999 <= batch <= 9999:
                line += f"{int(batch):4d}"
        lines.append(line)
    if not lines:
        return None
    lines.append(f"{0:4d}{0:4d}{0:4d}{0.0:8.2f}{0.0:8.2f}")
    return "\n".join(lines), code


def _value_and_esd(text: str) -> tuple[float, float] | None:
    """'11.7770(7)' -> (11.777, 0.0007); '90' -> (90.0, 0.0)."""
    match = re.fullmatch(r"\s*([-+]?\d*\.?\d*)(?:\((\d+)\))?\s*", text)
    if not match or not match.group(1).strip(".+-"):
        return None
    number = match.group(1)
    decimals = len(number.split(".")[1]) if "." in number else 0
    esd = int(match.group(2)) * 10.0 ** -decimals if match.group(2) else 0.0
    return float(number), esd


def input_zerr(data: CrystalData, solver_z: int | None = None) -> str | None:
    """The ZERR line: Z as the solver estimated it for the .res (solver_z),
    so the .res and the CIF agree, and the cell e.s.d.s of the input (a
    SHELX file's own ZERR, or the e.s.d.s of a CIF's cell values).  Without
    a solver Z, the input's Z (ZERR, _cell_formula_units_Z or the Z of its
    formula).  None when the input has no cell e.s.d.s or no Z is known."""
    suffix = data.source_path.suffix.lower()
    if suffix in (".ins", ".res"):
        with data.source_path.open(encoding="utf-8", errors="replace") as f:
            for line in f:
                fields = line.split()
                if fields[:1] and fields[0].upper() == "ZERR":
                    if solver_z is not None and len(fields) > 1:
                        fields[1] = str(solver_z)
                    return " ".join(fields)
        return None
    try:
        document = gemmi.cif.read_file(str(data.source_path))
    except (OSError, ValueError, RuntimeError):
        return None
    for block in document:
        z_text = block.find_value("_cell_formula_units_Z")
        lengths = [block.find_value(f"_cell_length_{a}") for a in "abc"]
        angles = [block.find_value(f"_cell_angle_{a}")
                  for a in ("alpha", "beta", "gamma")]
        if z_text is None and None in lengths:
            continue
        z = solver_z
        if z is None and z_text is not None:
            parsed = _value_and_esd(gemmi.cif.as_string(z_text))
            if parsed is not None and parsed[0] >= 1 and \
                    parsed[0] == int(parsed[0]):
                z = int(parsed[0])
        if z is None:
            z = data.formula_z
        if z is None:
            return None
        esds = []
        for value in lengths + angles:
            parsed = (_value_and_esd(gemmi.cif.as_string(value))
                      if value is not None else None)
            esds.append(parsed[1] if parsed is not None else 0.0)
        return "ZERR " + " ".join([str(z)] + [f"{e:g}" for e in esds])
    return None


def refinement_res_text(
    res_path: Path, data: CrystalData, hklf: int | None = None
) -> str:
    """The solution .res made ready for refinement elsewhere: least-squares
    cycles (L.S. 10 for L.S. 0), the .res's own Z with the input's cell
    e.s.d.s (see input_zerr), and the HKLF code of the reflections."""
    lines = []
    for line in Path(res_path).read_text(encoding="utf-8").splitlines():
        keyword = line.split()[0].upper() if line.split() else ""
        if keyword == "L.S." and line.split()[1:2] == ["0"]:
            line = "L.S. 10"
        elif keyword == "ZERR":
            fields = line.split()
            solver_z = int(fields[1]) if len(fields) > 1 and \
                fields[1].isdigit() else None
            line = input_zerr(data, solver_z) or line
        elif keyword == "HKLF" and hklf is not None:
            line = f"HKLF {hklf}"
        line = line.rstrip()
        if len(line) > 80 and keyword in ("REM", "TITL"):
            # SHELX reads at most 80 characters a line
            words = line.split(None, 1)[1] if len(line.split()) > 1 else ""
            pieces = textwrap.wrap(words, 80 - len(keyword) - 1) or [""]
            lines.append(f"{keyword} {pieces[0]}")
            lines.extend(f"REM {piece}" for piece in pieces[1:])
            continue
        lines.append(line)
    while lines and not lines[-1]:
        lines.pop()
    # END closes the model (residual Q-peaks may be listed after it)
    if not any(line.strip().upper() == "END" for line in lines):
        lines.append("END")
    return "\n".join(lines)


def _text_field(text: str) -> str:
    """A CIF text field (;-delimited); no line may start with ';'."""
    body = "\n".join(
        (" " + line) if line.startswith(";") else line
        for line in text.splitlines()
    )
    return f"\n;\n{body}\n;"


def merge_hkl_into_cif(
    structure_cif: Path, hkl: HklData, output_cif: Path,
    res_path: Path | None = None, data: CrystalData | None = None,
) -> None:
    """Add parsed reflections to a CIF containing the solved structure.

    With ``res_path`` (and ``data``) the CIF also carries the SHELX files
    a refinement starts from, as SHELXL writes them: the .res in
    _shelx_res_file and the reflections in _shelx_hkl_file, so that Olex2,
    shredCIF and the like recreate the .res/.hkl pair from this CIF
    alone."""
    document = gemmi.cif.read_file(str(structure_cif))
    structure_block = next(
        (
            block
            for block in document
            if block.find_loop("_atom_site.label_atom_id")
            or block.find_loop("_atom_site_label")
            or block.find_loop("_atom_site.label")
        ),
        None,
    )
    if structure_block is None:
        raise ValueError(
            f"The C backend did not produce an atom-site structure in {structure_cif}"
        )
    # Match the tag style of the structure block (core CIF "_refln_" or
    # DDLm/mmCIF "_refln.") so the file does not mix the two.
    refln_prefix = (
        "_refln_" if structure_block.find_loop("_atom_site_label") else "_refln."
    )
    if (
        structure_block.find_loop("_refln.index_h")
        or structure_block.find_loop("_refln_index_h")
    ):
        raise ValueError(
            "The C backend output already contains HKL reflections; "
            "backends should write structure data only."
        )

    if hkl.columns:
        value_columns = []
        for tag in hkl.columns:
            if tag.startswith("_refln."):
                value_columns.append(tag[len("_refln."):])
            elif tag.startswith("_refln_"):
                value_columns.append(tag[len("_refln_"):])
            else:
                raise ValueError(f"Unexpected reflection column tag: {tag}")
    else:
        value_count = len(hkl.reflections[0].raw_values)
        if any(
            len(reflection.raw_values) != value_count
            for reflection in hkl.reflections
        ):
            raise ValueError(
                "HKL records have inconsistent numbers of data columns."
            )
        value_columns = [f"pdbx_data_{i}" for i in range(1, value_count + 1)]

    loop = structure_block.init_loop(
        refln_prefix,
        ["index_h", "index_k", "index_l", *value_columns],
    )
    width = len(value_columns)
    if any(len(r.raw_values) != width for r in hkl.reflections):
        raise ValueError(
            "HKL records have inconsistent numbers of data columns."
        )
    # whole columns at once (far faster than a row at a time)
    columns = [
        [str(r.h) for r in hkl.reflections],
        [str(r.k) for r in hkl.reflections],
        [str(r.l) for r in hkl.reflections],
    ]
    columns += [
        [r.raw_values[c] for r in hkl.reflections] for c in range(width)
    ]
    loop.set_all_values(columns)

    _add_weighting_scheme(structure_block)
    if res_path is not None and data is not None:
        hkl_file = shelx_hkl_text(hkl)
        structure_block.set_pair(
            "_shelx_res_file",
            _text_field(refinement_res_text(
                res_path, data, hkl_file[1] if hkl_file else None)),
        )
        if hkl_file is not None:
            structure_block.set_pair("_shelx_hkl_file",
                                     _text_field(hkl_file[0]))
        else:
            print("Note: the reflections have no intensity or amplitude "
                  "column SHELX can read; the CIF carries the .res only.")
    document.write_file(str(output_cif))


def _symmetry_operations(
    structure: gemmi.Structure | gemmi.SmallStructure,
) -> list[str]:
    """Return the symmetry operations as x,y,z strings."""
    operations = [str(op) for op in getattr(structure, "symops", []) or []]
    if operations:
        return operations
    spacegroup = None
    if hasattr(structure, "find_spacegroup"):
        spacegroup = structure.find_spacegroup()
    if spacegroup is None:
        spacegroup = gemmi.find_spacegroup_by_name(
            getattr(structure, "spacegroup_hm", "") or "P 1"
        )
    if spacegroup is None:
        return []
    return [op.triplet() for op in spacegroup.operations()]


# The GUI sets this: the library's printed lines then reach a pipe at once.
UNBUFFERED_OUTPUT = False
_LOADED_LIBRARIES: list[ctypes.CDLL] = []


def _load_solver_library(library_path: Path) -> ctypes.CDLL:
    if not library_path.is_file():
        raise FileNotFoundError(
            f"The solver library was not found at {library_path}. Build "
            "direct_methods.c as a shared library or select it with "
            "--solver-library."
        )
    library = ctypes.CDLL(str(library_path.resolve()))
    if hasattr(library, "jardin_output_flush"):
        library.jardin_output_flush.restype = None
        library.jardin_output_flush.argtypes = []
        library.jardin_output_unbuffered.restype = None
        library.jardin_output_unbuffered.argtypes = []
        if UNBUFFERED_OUTPUT:
            library.jardin_output_unbuffered()
        _LOADED_LIBRARIES.append(library)
    status = ctypes.c_int
    library.crystal_data_create.restype = ctypes.c_void_p
    library.crystal_data_create.argtypes = []
    library.crystal_data_destroy.restype = None
    library.crystal_data_destroy.argtypes = [ctypes.c_void_p]
    library.crystal_data_set_source_paths.restype = status
    library.crystal_data_set_source_paths.argtypes = [
        ctypes.c_void_p, ctypes.c_char_p, ctypes.c_char_p
    ]
    library.crystal_data_add_symmetry_operation.restype = status
    library.crystal_data_add_symmetry_operation.argtypes = [
        ctypes.c_void_p, ctypes.c_char_p
    ]
    library.crystal_data_add_hkl_column.restype = status
    library.crystal_data_add_hkl_column.argtypes = [
        ctypes.c_void_p, ctypes.c_char_p
    ]
    library.crystal_data_add_reflections.restype = status
    library.crystal_data_add_reflections.argtypes = [
        ctypes.c_void_p,
        ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_ubyte),
        ctypes.c_size_t,
        ctypes.c_size_t,
    ]
    library.crystal_data_add_reflection.restype = status
    library.crystal_data_add_reflection.argtypes = [
        ctypes.c_void_p,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_ubyte),
        ctypes.POINTER(ctypes.c_char_p),
        ctypes.c_size_t,
    ]
    library.crystal_data_add_sfac.restype = status
    library.crystal_data_add_sfac.argtypes = [ctypes.c_void_p, ctypes.c_char_p]
    library.crystal_data_set_unit.restype = status
    library.crystal_data_set_unit.argtypes = [
        ctypes.c_void_p, ctypes.POINTER(ctypes.c_double), ctypes.c_size_t
    ]
    library.crystal_data_set_cell.restype = status
    library.crystal_data_set_cell.argtypes = [ctypes.c_void_p] + [
        ctypes.c_double
    ] * 7
    library.crystal_data_expand_hkl_to_p1.restype = status
    library.crystal_data_expand_hkl_to_p1.argtypes = [
        ctypes.c_void_p,
        ctypes.c_int,
        ctypes.c_char_p,
        ctypes.c_char_p,
        ctypes.c_size_t,
    ]
    library.crystal_data_compute_patterson.restype = status
    library.crystal_data_compute_patterson.argtypes = [
        ctypes.c_void_p,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_char_p,
        ctypes.c_char_p,
        ctypes.c_size_t,
    ]
    library.crystal_data_compute_superposition.restype = status
    library.crystal_data_compute_superposition.argtypes = [
        ctypes.c_void_p,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_size_t,
        ctypes.c_double,
        ctypes.c_char_p,
        ctypes.c_char_p,
        ctypes.c_size_t,
    ]
    library.crystal_data_merge_hkl.restype = status
    library.crystal_data_merge_hkl.argtypes = [
        ctypes.c_void_p, ctypes.c_char_p, ctypes.c_size_t
    ]
    library.crystal_data_compute_e_values.restype = status
    library.crystal_data_compute_e_values.argtypes = [
        ctypes.c_void_p,
        ctypes.c_int,
        ctypes.c_char_p,
        ctypes.c_char_p,
        ctypes.c_size_t,
    ]
    # data ... steps_dir, shared by both methods
    shared_head = [
        ctypes.c_void_p,
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_size_t,
        ctypes.c_size_t,
        ctypes.c_uint64,
        ctypes.c_char_p,
        ctypes.c_char_p,
        ctypes.c_char_p,
        ctypes.c_char_p,
        ctypes.c_size_t,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_char_p,
    ]
    # threads, refinement rounds, full-matrix refinement, cycles per
    # round, best, symmetry_recovered, message, capacity
    shared_tail = [
        ctypes.c_size_t,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int),
        ctypes.c_char_p,
        ctypes.c_size_t,
    ]
    # direct methods: free lunch (on, cycles, resolution, weight)
    library.crystal_data_direct_methods.restype = status
    library.crystal_data_direct_methods.argtypes = (
        shared_head
        + [ctypes.c_int, ctypes.c_size_t, ctypes.c_double, ctypes.c_double]
        + shared_tail
    )
    # intrinsic phasing: cycles, m, mask interval, delete interval, delete
    # fraction, mask sigma, stop cycle, stop ratio, free lunch (on,
    # resolution, weight)
    library.crystal_data_intrinsic_phasing.restype = status
    library.crystal_data_intrinsic_phasing.argtypes = (
        shared_head
        + [ctypes.c_size_t, ctypes.c_double, ctypes.c_size_t,
           ctypes.c_size_t, ctypes.c_double, ctypes.c_double,
           ctypes.c_size_t, ctypes.c_double,
           ctypes.c_int, ctypes.c_double, ctypes.c_double]
        + shared_tail
    )
    # charge flipping: cycles, algorithm (0 CFA, 1 AAR), delta mode (0 static, 1 dynamic), k of the
    # static delta, fraction flipped with the dynamic delta, then the free
    # lunch (on, resolution A or 0, weight)
    library.crystal_data_charge_flipping.restype = status
    library.crystal_data_charge_flipping.argtypes = (
        shared_head
        + [ctypes.c_size_t, ctypes.c_int, ctypes.c_int, ctypes.c_double,
           ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_double]
        + shared_tail
    )
    library.solution_status_string.restype = ctypes.c_char_p
    library.solution_status_string.argtypes = [status]
    # the tunable internal parameters (parameters.c)
    library.jardin_parameter_set.restype = ctypes.c_int
    library.jardin_parameter_set.argtypes = [ctypes.c_char_p, ctypes.c_double]
    library.jardin_parameter_reset.restype = None
    library.jardin_parameter_reset.argtypes = []
    library.jardin_parameter_count.restype = ctypes.c_size_t
    library.jardin_parameter_count.argtypes = []
    library.jardin_parameter_info.restype = ctypes.c_int
    library.jardin_parameter_info.argtypes = [
        ctypes.c_size_t, ctypes.c_char_p, ctypes.c_size_t,
        ctypes.POINTER(ctypes.c_char_p), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_char_p),
    ]
    return library


@dataclass(frozen=True)
class SolverParameter:
    """An internal numeric option of the solver library (--set KEY=VALUE)."""

    key: str          # <group>.<name>, e.g. refinement.killed_radius
    group: str        # title of its group
    kind: str         # "float", "int" (count) or "flag" (0/1 switch)
    default: float
    minimum: float
    maximum: float
    help: str


def solver_parameters(library: ctypes.CDLL) -> list[SolverParameter]:
    """Every tunable internal parameter of the library, with its default."""
    kinds = {0: "float", 1: "int", 2: "int"}
    result = []
    for index in range(library.jardin_parameter_count()):
        key = ctypes.create_string_buffer(128)
        title = ctypes.c_char_p()
        kind = ctypes.c_int()
        default = ctypes.c_double()
        low = ctypes.c_double()
        high = ctypes.c_double()
        text = ctypes.c_char_p()
        if library.jardin_parameter_info(
            index, key, len(key), ctypes.byref(title), ctypes.byref(kind),
            ctypes.byref(default), ctypes.byref(low), ctypes.byref(high),
            ctypes.byref(text),
        ) != 0:
            continue
        name = kinds.get(kind.value, "float")
        if name == "int" and low.value == 0 and high.value == 1:
            name = "flag"
        result.append(SolverParameter(
            key.value.decode(), title.value.decode(), name, default.value,
            low.value, high.value, text.value.decode(),
        ))
    return result


def parse_parameter_override(text: str) -> tuple[str, float]:
    """'refinement.killed_radius=0.6' -> ('refinement.killed_radius', 0.6)."""
    key, sep, value = text.partition("=")
    if not sep or not key.strip():
        raise argparse.ArgumentTypeError(
            f"expected NAME=VALUE, got {text!r}"
        )
    try:
        number = float(value)
    except ValueError:
        raise argparse.ArgumentTypeError(
            f"the value of {key.strip()} must be a number, got {value!r}"
        ) from None
    return key.strip(), number


def apply_parameter_overrides(
    library: ctypes.CDLL, overrides: Sequence[tuple[str, float]]
) -> None:
    """Set the internal parameters (the library keeps them for the rest of
    the process); ValueError names a wrong one."""
    library.jardin_parameter_reset()
    known = {p.key: p for p in solver_parameters(library)}
    for key, value in overrides:
        code = library.jardin_parameter_set(key.encode(), value)
        if code == 1:
            raise ValueError(
                f"Unknown parameter {key!r} (see --list-parameters)."
            )
        if code == 2:
            p = known[key]
            noun = "whole number" if p.kind != "float" else "number"
            raise ValueError(
                f"{key} must be a {noun} from {p.minimum:g} to "
                f"{p.maximum:g}, got {value:g}."
            )
        if code != 0:
            raise ValueError(f"Too many parameters set ({key}).")


def _create_crystal_handle(library: ctypes.CDLL, data: CrystalData) -> int:
    """Create a C CrystalData holding the cell, SFAC/UNIT, symmetry and
    reflections of ``data``.  The caller must destroy it."""
    handle = library.crystal_data_create()
    if not handle:
        raise MemoryError("Cannot allocate crystal data in the solver library")

    def check(code: int, action: str) -> None:
        if code != 0:
            reason = library.solution_status_string(code).decode()
            raise ValueError(f"{action} failed: {reason}")

    try:
        hkl = data.hkl
        hkl_source = hkl.source or data.source_path
        check(
            library.crystal_data_set_source_paths(
                handle, os.fsencode(data.source_path), os.fsencode(hkl_source)
            ),
            "Setting source paths",
        )
        cell = data.structure.cell
        if cell.is_crystal():
            check(
                library.crystal_data_set_cell(
                    handle,
                    cell.a,
                    cell.b,
                    cell.c,
                    cell.alpha,
                    cell.beta,
                    cell.gamma,
                    float(getattr(data.structure, "wavelength", 0.0) or 0.0),
                ),
                "Setting the unit cell",
            )
        for element in data.sfac:
            if library.crystal_data_add_sfac(handle, element.encode()) != 0:
                raise ValueError(
                    f"Invalid SFAC entry {element!r} in {data.source_path}: "
                    "not a chemical element symbol."
                )
        if data.sfac and data.unit is not None:
            units = (ctypes.c_double * len(data.unit))(*data.unit)
            if library.crystal_data_set_unit(handle, units, len(units)) != 0:
                raise ValueError(
                    f"Invalid UNIT in {data.source_path}: "
                    f"{len(data.unit)} values for {len(data.sfac)} SFAC "
                    "entries (one non-negative value per entry is needed)."
                )
        for operation in _symmetry_operations(data.structure):
            check(
                library.crystal_data_add_symmetry_operation(
                    handle, operation.encode()
                ),
                f"Adding symmetry operation {operation!r}",
            )
        for column in hkl.columns:
            check(
                library.crystal_data_add_hkl_column(handle, column.encode()),
                f"Adding HKL column {column!r}",
            )
        reflections = hkl.reflections
        width = len(reflections[0].values) if reflections else 0
        if reflections and all(len(r.values) == width for r in reflections):
            # all at once: flat index and value arrays, one library call
            indices = array("i", [i for r in reflections for i in (r.h, r.k, r.l)])
            flat = [v for r in reflections for v in r.values]
            values = array("d", [0.0 if v is None else v for v in flat])
            present = array("B", [v is not None for v in flat])
            n = len(reflections)
            check(
                library.crystal_data_add_reflections(
                    handle,
                    (ctypes.c_int * (3 * n)).from_buffer(indices),
                    (ctypes.c_double * max(len(values), 1)).from_buffer(
                        values if len(values) else array("d", [0.0])
                    ),
                    (ctypes.c_ubyte * max(len(present), 1)).from_buffer(
                        present if len(present) else array("B", [0])
                    ),
                    width,
                    n,
                ),
                f"Adding {n} reflections",
            )
            reflections = ()
        for reflection in reflections:
            count = len(reflection.values)
            values = (ctypes.c_double * count)(
                *(0.0 if value is None else value for value in reflection.values)
            )
            present = (ctypes.c_ubyte * count)(
                *(value is not None for value in reflection.values)
            )
            check(
                library.crystal_data_add_reflection(
                    handle,
                    reflection.h,
                    reflection.k,
                    reflection.l,
                    values,
                    present,
                    None,
                    count,
                ),
                f"Adding reflection {reflection.h} {reflection.k} {reflection.l}",
            )
    except BaseException:
        library.crystal_data_destroy(handle)
        raise
    return handle


def compute_e_values(
    data: CrystalData,
    library_path: Path,
    output_path: Path,
    verbose: bool = False,
) -> None:
    """Compute normalized structure factors E for every reflection of the
    input (.hkl file or CIF reflection loop), in input order.

    The normalization curve and the E statistics come from the reflections
    merged in the Laue group (each unique reflection counted once); they are
    then applied to every input record.  The E values are written to
    ``output_path``; with ``verbose`` the library also prints the shell
    table and the E statistics.
    """
    if not data.structure.cell.is_crystal():
        raise ValueError("A unit cell is needed to compute E values.")
    library = _load_solver_library(library_path)
    handle = _create_crystal_handle(library, data)
    try:
        message = ctypes.create_string_buffer(320)
        sys.stdout.flush()
        code = library.crystal_data_compute_e_values(
            handle,
            int(verbose),
            os.fsencode(output_path),
            message,
            len(message),
        )
        if code != 0:
            raise ValueError(
                "E-value calculation failed: "
                + message.value.decode(errors="replace")
            )
        if not verbose:
            print(message.value.decode(errors="replace"), flush=True)
            print(f"E values: {output_path}", flush=True)
    finally:
        library.crystal_data_destroy(handle)


PATTERSON_STARTS = 3  # superposition vectors tried by direct methods
# density-modification cycles after direct methods (weak reflections are
# phased in the cycles, which makes the integrals, and so the atom types,
# much more reliable than a single pass)
DEFAULT_DENSITY_CYCLES = 10
# CPU cores for the random-start trials (the result does not depend on it)
DEFAULT_THREADS = 4
# rounds of least-squares refinement + Uiso element check after the atom
# identification (more run while elements change)
DEFAULT_REFINE_ROUNDS = 4
# least-squares cycles per refinement round (as in direct_methods.c)
REFINE_CYCLES_GRADIENT = 12
REFINE_CYCLES_FULL = 6
# q of the solving amplitudes E^q |F|^(1-q): intrinsic phasing and charge
# flipping use Q_SOLVING; direct methods use E (q = 1), which solves more of
# the test structures with the tangent formula
Q_SOLVING = 0.5
Q_DIRECT = 1.0


@dataclass(frozen=True)
class DualSpaceSettings:
    """Intrinsic phasing: the dual-space recycling that replaces the tangent
    formula (see dual_space_recycle in intrinsic_phasing.c)."""

    cycles: int = 30            # recycling cycles
    m: float = 3.0              # coefficients m G0 - (m-1) Gc
    mask_interval: int = 1      # a peak mask every this many cycles
    delete_interval: int = 3    # peaks randomly left out every this many
    delete_percent: float = 10  # percentage of the mask peaks left out
    mask_width: float = 0.5     # sigma of the unit-volume Gaussians, A
    stop_cycle: int = 5         # early stop checked at this cycle (0: never)
    stop_ratio: float = 0.8     # ... below this x the best earlier trial
    # free lunch: reflections beyond the data, phased and given amplitudes
    # by the model, join every synthesis (never the CC or the result)
    free_lunch: bool = True
    free_lunch_resolution: float | None = None  # A; None: d_min / 1.25
    free_lunch_weight: float = 0.5


@dataclass(frozen=True)
class ChargeFlippingSettings:
    """Charge flipping: the charge-flipping algorithm (Oszlanyi & Suto 2004)
    that replaces the tangent formula, run on every P1 reflection (see
    charge_flipping_run in charge_flipping.c)."""

    cycles: int = 500           # most cycles per trial (ends after convergence)
    algorithm: str = "cfa"      # "cfa": rho' = P_M R_D rho; "aar":
                                # rho' = 1/2 (R_M R_D + I) rho
    delta: str = "static"       # "static": k sigma(rho); "dynamic": a fixed
                                # fraction of the grid flipped every cycle
    k: float = 1.1              # static delta = k sigma(rho)
    flip_fraction: float = 0.85  # dynamic delta: fraction of grid flipped
    free_lunch: bool = False    # extend beyond the data while flipping
    free_lunch_resolution: float | None = None  # A; None: d_min / 1.25
    free_lunch_weight: float = 0.5  # x rms outer-shell amplitude


CF_DELTA_MODES = {"static": 0, "dynamic": 1}
CF_ALGORITHMS = {"cfa": 0, "aar": 1}
CF_AAR_FLIP_FRACTION = 0.90  # AAR's default (dynamic delta)


@dataclass
class DirectFreeLunchSettings:
    """Direct methods: the free lunch on the best tangent-formula solution
    before the density modification (dm_direct_free_lunch in
    direct_methods.c): cycles of G0 with the model phases plus the
    extended reflections, times the peak mask."""

    cycles: int = 10
    resolution: float | None = None  # A; None: d_min / 1.25
    weight: float = 0.5


def solve_direct_methods(
    data: CrystalData,
    library_path: Path,
    patterson_res: Path,
    random_res: Path,
    image_res: Path,
    solved_res: Path,
    verbose: bool = False,
    e_min: float = 1.5,
    start_fraction: float = 0.2,
    random_trials: int = 50,
    seed: int = 1,
    density_cycles: int = DEFAULT_DENSITY_CYCLES,
    similarity: float = 0.20,
    q_direct: float | None = None,
    q_assign: float = 0.5,
    steps_dir: Path | None = None,
    dual_space: DualSpaceSettings | None = None,
    threads: int = DEFAULT_THREADS,
    free_lunch: DirectFreeLunchSettings | None = None,
    refine_rounds: int = DEFAULT_REFINE_ROUNDS,
    refine_full_matrix: bool = False,
    refine_cycles: int | None = None,
    patterson_starts: int = PATTERSON_STARTS,
    charge_flipping: ChargeFlippingSettings | None = None,
) -> tuple[Path, bool]:
    """Run tangent-formula direct methods with three starting strategies,
    or, with ``dual_space``, intrinsic phasing, or, with
    ``charge_flipping``, charge flipping.

    Charge flipping uses the same starts on every P1 reflection (weak ones
    included, E values unless ``q_direct`` is given): the density below
    delta has its sign flipped, its transform gives new phases for the
    observed amplitudes, until the R value drops (convergence).  delta is
    static (k sigma(rho)) or dynamic (a fixed fraction of the grid flipped
    every cycle).  The best trial converged with the lowest R; its phases
    of all reflections go to the symmetry recovery.

    Intrinsic phasing uses the same starts, but replaces the tangent formula
    by dual-space recycling: G0 = E^q |F|^(1-q) (q = ``q_direct``), cycles of
    Gc from the current density -> m G0 - (m-1) Gc with the model phases ->
    new density, and every few cycles a mask of unit-volume Gaussians on the
    density peaks (a percentage randomly deleted, all kept in the last
    cycle) multiplied into the density.  The best trial and approach have the
    highest CC(G0, Gc).  The rest (symmetry, density modification, atom
    types, structure building) is the same.

    The strong reflections (|E| > ``e_min``) are phased in P1 from a
    starting set of ``start_fraction`` of them, whose phases come from
    (1) a Patterson superposition (both of its inverse-related images),
    (2) random values (``random_trials`` trials), or (3) the same
    superposition reduced to one image by resolving its inversion symmetry
    about v/2; the tangent formula extends and refines the rest.  The E-map
    peaks of each approach's best trial are written to ``patterson_res``,
    ``random_res`` and ``image_res`` (P1, arbitrary origin).

    The best solution (lowest R_alpha) is then placed in the space group by
    the symmetry-recovery step (origin, hand, symmetry-averaged phases, peaks
    in the asymmetric unit) and written to ``solved_res``; with
    ``density_cycles`` > 0 its density modification is iterated (modified
    density -> new phases -> symmetry average -> density).  The peaks are
    then identified as atoms (carbon network, boron cage, oxyanions or the
    heaviest element set the scale; ``similarity`` is the tolerance on the
    integrals) and written with their types.  ``refine_rounds`` rounds of
    least-squares refinement (x y z Uiso per atom) follow, each ending with
    the Uiso check of the elements: an atom much sharper than its bonded
    neighbours is made heavier, a much more diffuse one lighter (0: no
    refinement).  The refinement is by gradient steps scaled per atom (no
    full normal matrix) unless ``refine_full_matrix``.

    The amplitudes are E^q |F|^(1-q) (scaled to an rms of 1): ``q_direct``
    for the tangent formula, G0 or the flipped amplitudes, E-maps and phase
    comparisons (None: Q_DIRECT = 1, i.e. E, for direct methods, Q_SOLVING =
    0.5 for intrinsic phasing and charge flipping), and
    ``q_assign`` for the symmetry recovery, density modification and the
    integrals that set the atom types.

    With ``free_lunch`` (direct methods only) the best solution is first
    improved by the free lunch (reflections beyond the data phased by the
    peak-masked model), then goes to symmetry recovery.

    With ``steps_dir`` (educational mode) every step is recorded there:
    the maps as compressed CCP4 files and a steps.json manifest (see
    finish_educational_steps).  Returns the .res
    to build the structure from and whether it is in the space group
    (``solved_res``) or, if symmetry recovery failed, the best P1 solution.
    """
    if dual_space is not None and charge_flipping is not None:
        raise ValueError("Choose intrinsic phasing or charge flipping.")
    name = ("Charge flipping" if charge_flipping
            else "Intrinsic phasing" if dual_space else "Direct methods")
    if q_direct is None:
        q_direct = (Q_SOLVING if dual_space is not None
                    or charge_flipping is not None else Q_DIRECT)
    if not data.structure.cell.is_crystal():
        raise ValueError(f"{name} needs a unit cell.")
    library = _load_solver_library(library_path)
    handle = _create_crystal_handle(library, data)
    try:
        message = ctypes.create_string_buffer(320)
        best = ctypes.c_int(-1)
        symmetry_ok = ctypes.c_int(0)
        sys.stdout.flush()
        common = [
            handle,
            int(verbose),
            e_min,
            start_fraction,
            random_trials,
            patterson_starts,
            seed,
            os.fsencode(patterson_res),
            os.fsencode(random_res),
            os.fsencode(image_res),
            os.fsencode(solved_res),
            density_cycles,
            similarity,
            q_direct,
            q_assign,
            os.fsencode(steps_dir) if steps_dir is not None else None,
        ]
        results = [
            ctypes.byref(best),
            ctypes.byref(symmetry_ok),
            message,
            len(message),
        ]
        if charge_flipping is not None:
            cf = charge_flipping
            code = library.crystal_data_charge_flipping(
                *common,
                cf.cycles,
                CF_ALGORITHMS[cf.algorithm],
                CF_DELTA_MODES[cf.delta],
                cf.k,
                cf.flip_fraction,
                int(cf.free_lunch),
                cf.free_lunch_resolution or 0.0,
                cf.free_lunch_weight,
                threads,
                refine_rounds,
                int(refine_full_matrix),
                refine_cycles or 0,
                *results,
            )
        elif dual_space is None:
            fl = free_lunch
            code = library.crystal_data_direct_methods(
                *common,
                int(fl is not None),
                fl.cycles if fl is not None else 0,
                (fl.resolution or 0.0) if fl is not None else 0.0,
                fl.weight if fl is not None else 0.0,
                threads,
                refine_rounds,
                int(refine_full_matrix),
                refine_cycles or 0,
                *results,
            )
        else:
            code = library.crystal_data_intrinsic_phasing(
                *common,
                dual_space.cycles,
                dual_space.m,
                dual_space.mask_interval,
                dual_space.delete_interval,
                dual_space.delete_percent / 100.0,
                dual_space.mask_width,
                dual_space.stop_cycle,
                dual_space.stop_ratio,
                int(dual_space.free_lunch),
                dual_space.free_lunch_resolution or 0.0,
                dual_space.free_lunch_weight,
                threads,
                refine_rounds,
                int(refine_full_matrix),
                refine_cycles or 0,
                *results,
            )
        if code != 0:
            raise ValueError(
                f"{name} failed: " + message.value.decode(errors="replace")
            )
    finally:
        library.crystal_data_destroy(handle)
    if steps_dir is not None:
        finish_educational_steps(
            steps_dir, data,
            "charge_flipping" if charge_flipping
            else "intrinsic_phasing" if dual_space else "direct",
        )
    if symmetry_ok.value:
        return solved_res, True
    return {0: patterson_res, 1: random_res, 2: image_res}[best.value], False


STEPS_FORMAT_VERSION = 1


def prepare_educational_steps(steps_dir: Path) -> None:
    """Create the steps directory, removing the files of an earlier run
    (only those this mode writes)."""
    steps_dir.mkdir(parents=True, exist_ok=True)
    for pattern in ("[0-9][0-9]_*.ccp4", "[0-9][0-9]_*.ccp4.gz",
                    "steps.jsonl", "steps.json"):
        for old in steps_dir.glob(pattern):
            old.unlink()


def finish_educational_steps(steps_dir: Path, data: CrystalData,
                             method: str) -> None:
    """Compress the step maps (CCP4 -> .ccp4.gz) and turn the C library's
    steps.jsonl into steps.json:

        {"format": "jardin-steps", "version": 1, "method": "direct",
         "cell": [a, b, c, alpha, beta, gamma],
         "symmetry_operations": [...], "steps": [step, ...]}

    Each step has "step", "name", "title", "description", "frame",
    "map" (file name or null), and for maps "grid", "cell", "minimum",
    "maximum", "rms"; "peaks" (u, v, w, height, value[, element]) where
    there are peaks or atoms; and "extra" with step-specific values."""
    log = steps_dir / "steps.jsonl"
    if not log.is_file():
        return
    steps = []
    for line in log.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        step = json.loads(line)
        if step.get("map"):
            raw = steps_dir / step["map"]
            packed = raw.with_name(raw.name + ".gz")
            with raw.open("rb") as source, gzip.open(packed, "wb") as target:
                shutil.copyfileobj(source, target)
            raw.unlink()
            step["map"] = packed.name
        steps.append(step)
    cell = data.structure.cell
    manifest = {
        "format": "jardin-steps",
        "version": STEPS_FORMAT_VERSION,
        "method": method,
        "source": str(data.source_path),
        "cell": [cell.a, cell.b, cell.c, cell.alpha, cell.beta, cell.gamma],
        "symmetry_operations": _symmetry_operations(data.structure),
        "steps": steps,
    }
    (steps_dir / "steps.json").write_text(
        json.dumps(manifest, indent=1), encoding="utf-8")
    log.unlink()
    maps = sum(1 for s in steps if s.get("map"))
    print(f"Educational steps: {len(steps)} steps, {maps} maps in {steps_dir}",
          flush=True)
    viewer = Path(__file__).resolve().parent / "gui" / "index.html"
    if viewer.is_file():
        print(f"  View them: open {viewer} in a browser and choose that "
              "folder", flush=True)


def write_structure_cif_from_res(
    res_path: Path,
    data: CrystalData,
    output_cif: Path,
    in_space_group: bool = False,
) -> None:
    """Write the atoms of a solution .res file as a structure CIF with the
    input cell.

    Identified atoms (e.g. C1, S1, with their SFAC element) are written;
    unassigned Q-peaks are left out.  A .res with Q-peaks only (a P1
    solution) gives atoms Q1, Q2, ... of type C.  With ``in_space_group``
    the atoms are the asymmetric unit of the input space group, whose
    symmetry operations are written; otherwise they are a P1 solution."""
    sfac: list[str] = []
    atoms = []
    q_peaks = []
    in_atoms = False
    with Path(res_path).open(encoding="utf-8") as res_file:
        for line in res_file:
            fields = line.split()
            if not fields:
                continue
            keyword = fields[0].upper()
            if keyword == "SFAC":
                sfac.extend(fields[1:])
            elif keyword == "FVAR":
                in_atoms = True
            elif keyword in ("HKLF", "END"):
                in_atoms = False
            elif in_atoms and len(fields) >= 7 and fields[1].isdigit():
                position = (float(fields[2]), float(fields[3]),
                            float(fields[4]))
                if re.fullmatch(r"Q\d+", fields[0]):
                    q_peaks.append((fields[0], "C", *position, 0.05))
                else:
                    index = int(fields[1]) - 1
                    element = sfac[index] if 0 <= index < len(sfac) else "C"
                    try:  # the refined Uiso, when the .res has one
                        u_iso = float(fields[6])
                    except (IndexError, ValueError):
                        u_iso = 0.05
                    atoms.append((fields[0], element, *position, u_iso))
    peaks = atoms or q_peaks
    if not peaks:
        raise ValueError(f"No atoms or peaks found in {res_path}")

    cell = data.structure.cell
    document = gemmi.cif.Document()
    block = document.add_new_block(Path(res_path).stem)
    block.set_pair("_cell_length_a", str(cell.a))
    block.set_pair("_cell_length_b", str(cell.b))
    block.set_pair("_cell_length_c", str(cell.c))
    block.set_pair("_cell_angle_alpha", str(cell.alpha))
    block.set_pair("_cell_angle_beta", str(cell.beta))
    block.set_pair("_cell_angle_gamma", str(cell.gamma))
    wavelength = float(getattr(data.structure, "wavelength", 0.0) or 0.0)
    if wavelength:
        block.set_pair("_diffrn_radiation_wavelength", str(wavelength))
    operations = ["x,y,z"]
    space_group = "P 1"
    if in_space_group:
        operations = _symmetry_operations(data.structure) or ["x,y,z"]
        space_group = getattr(data.structure, "spacegroup_hm", "") or ""
        if not space_group:
            try:
                found = gemmi.find_spacegroup_by_ops(
                    gemmi.GroupOps([gemmi.Op(op) for op in operations])
                )
            except RuntimeError:
                found = None
            space_group = found.hm if found is not None else "?"
    if space_group != "?":
        block.set_pair(
            "_symmetry_space_group_name_H-M", gemmi.cif.quote(space_group)
        )
    loop = block.init_loop("_symmetry_equiv_", ["pos_as_xyz"])
    for operation in operations:
        loop.add_row([gemmi.cif.quote(operation)])
    loop = block.init_loop(
        "_atom_site_",
        [
            "label",
            "type_symbol",
            "fract_x",
            "fract_y",
            "fract_z",
            "occupancy",
            "U_iso_or_equiv",
            "calc_flag",
        ],
    )
    for label, element, x, y, z, u_iso in peaks:
        loop.add_row(
            [label, element, f"{x:.5f}", f"{y:.5f}", f"{z:.5f}", "1.0",
             f"{u_iso:.5f}", "d"]
        )
    _add_weighting_scheme(block)
    document.write_file(str(output_cif))


def expand_hkl_to_p1(
    data: CrystalData,
    library_path: Path,
    output_hkl: Path,
    verbose: bool = False,
    patterson_map: Path | None = None,
    remove_origin: bool = False,
    superposition_map: Path | None = None,
    superposition_peak: int = 1,
    superposition_cutoff: float = 0.10,
) -> HklData:
    """Merge reflections in the Laue group and expand them to P1.

    The C solver library writes the expanded reflections to ``output_hkl``
    in SHELX HKLF 4 format; the returned HklData is read back from it.
    With ``verbose`` the library also prints a merging summary.

    When ``patterson_map`` is given, the Patterson map of the expanded
    reflections is written there in CCP4 format (with ``remove_origin``,
    the origin peak is removed first); ``verbose`` adds a peak list.

    When ``superposition_map`` is given, the Patterson map is superposed
    (minimum function) with a copy moved by its ``superposition_peak``-th
    strongest non-origin peak and the result is written there; ``verbose``
    lists the coinciding peaks of at least ``superposition_cutoff`` times
    the height of the shift peak.
    """
    library = _load_solver_library(library_path)
    handle = _create_crystal_handle(library, data)
    cell = data.structure.cell
    try:
        message = ctypes.create_string_buffer(256)
        sys.stdout.flush()
        code = library.crystal_data_expand_hkl_to_p1(
            handle,
            int(verbose),
            os.fsencode(output_hkl),
            message,
            len(message),
        )
        if code != 0:
            raise ValueError(
                "Laue merging and P1 expansion failed: "
                + message.value.decode(errors="replace")
            )
        if not verbose:
            print(message.value.decode(errors="replace"), flush=True)

        if patterson_map is not None:
            if not cell.is_crystal():
                print(
                    "Warning: no unit cell; the Patterson map is on an "
                    "arbitrary scale.",
                    flush=True,
                )
            code = library.crystal_data_compute_patterson(
                handle,
                int(verbose),
                int(remove_origin),
                os.fsencode(patterson_map),
                message,
                len(message),
            )
            if code != 0:
                raise ValueError(
                    "Patterson synthesis failed: "
                    + message.value.decode(errors="replace")
                )
            if not verbose:
                print(message.value.decode(errors="replace"), flush=True)
                print(f"Patterson map: {patterson_map}", flush=True)

        if superposition_map is not None:
            code = library.crystal_data_compute_superposition(
                handle,
                int(verbose),
                int(remove_origin),
                superposition_peak,
                superposition_cutoff,
                os.fsencode(superposition_map),
                message,
                len(message),
            )
            if code != 0:
                raise ValueError(
                    "Patterson superposition failed: "
                    + message.value.decode(errors="replace")
                )
            if not verbose:
                print(message.value.decode(errors="replace"), flush=True)
                print(f"Superposition map: {superposition_map}", flush=True)
    finally:
        library.crystal_data_destroy(handle)

    return _read_hkl_file(output_hkl)


def run_method(
    method: str,
    cif_path: Path,
    hkl: HklData,
    backend_dir: Path,
    structure_output: Path,
) -> int:
    """Run a C backend that writes its solved structure as a CIF."""
    executable_name = METHOD_EXECUTABLES[method]
    if os.name == "nt":
        executable_name += ".exe"
    executable = backend_dir / executable_name
    if not executable.is_file():
        raise FileNotFoundError(
            f"The {method} backend was not found at {executable}. "
            "Build the C backend or select its directory with --backend-dir."
        )

    command = [
        str(executable),
        "--cif",
        str(cif_path.resolve()),
        "--output-cif",
        str(structure_output.resolve()),
    ]
    if hkl.source is not None:
        command.extend(["--hkl", str(hkl.source.resolve())])

    print(
        f"Running {method} with {len(hkl.reflections)} reflections",
        flush=True,
    )
    return subprocess.run(command, check=False).returncode


def _flush_c_output() -> None:
    """Write out what the solver library has printed: its C runtime keeps
    stdout in a buffer of its own, emptied only at exit, so its last lines
    would otherwise appear after anything Python prints later."""
    if _LOADED_LIBRARIES:
        # the runtime the library really uses (a bundled program may carry
        # another copy of ucrtbase, whose fflush would miss these lines)
        _LOADED_LIBRARIES[-1].jardin_output_flush()
        return
    names = ("ucrtbase", "msvcrt") if os.name == "nt" else (None,)
    for name in names:
        try:
            ctypes.CDLL(name).fflush(None)
        except (OSError, AttributeError):
            continue


def _format_duration(seconds: float) -> str:
    """12.34 s, 3 min 05.2 s or 1 h 02 min 05 s."""
    if seconds < 60.0:
        return f"{seconds:.2f} s"
    minutes, rest = divmod(seconds, 60.0)
    if minutes < 60:
        return f"{int(minutes)} min {rest:04.1f} s"
    hours, minutes = divmod(int(minutes), 60)
    return f"{hours} h {minutes:02d} min {int(rest):02d} s"


def build_parser() -> argparse.ArgumentParser:
    """The command line of main(); the GUI (jardin_gui.py) reads its
    options, defaults and help from here."""
    parser = argparse.ArgumentParser(
        description=(
            "Select a structure-solution method and run its C command-line "
            "backend, and/or merge the reflections, expand them to P1 and "
            "compute a Patterson map."
        ),
        epilog=(
            "Backends receive --cif <path> and, when HKL data is in a separate "
            "file, --hkl <path>. They write the solved structure to the path "
            "provided with --output-cif; Python adds the reflections."
        ),
    )
    parser.add_argument(
        "cif",
        type=Path,
        nargs="?",
        help="input CIF or SHELX INS file",
    )
    parser.add_argument(
        "--hkl",
        type=Path,
        help="companion HKL file (defaults to a same-name .hkl file if present)",
    )
    parser.add_argument(
        "--method",
        choices=METHOD_EXECUTABLES,
        help=(
            "structure-solution method to run ('direct' runs the "
            "tangent-formula direct methods of the solver library, comparing "
            "Patterson-superposition starts (both images, and one image) "
            "with random starts; 'intrinsic-phasing' uses the same starts "
            "with dual-space recycling instead of the tangent formula; "
            "'charge-flipping' uses them with the charge-flipping algorithm "
            "on every reflection); may be "
            "omitted with --expand-p1, --patterson, --superposition or "
            "--evalues to only prepare the data"
        ),
    )
    parser.add_argument(
        "--backend-dir",
        type=Path,
        default=Path(__file__).resolve().parent / "backends",
        help="directory containing the compiled C method executables",
    )
    parser.add_argument(
        "--output",
        type=Path,
        help="output CIF (defaults to <input-name>_solved.cif)",
    )
    parser.add_argument(
        "--expand-p1",
        action="store_true",
        help=(
            "merge the reflections in the Laue group and expand them to P1 "
            "before running the backend"
        ),
    )
    parser.add_argument(
        "--patterson",
        action="store_true",
        help=(
            "compute the Patterson map from the P1-expanded reflections "
            "(implies --expand-p1) and write <hkl-name>_patterson.ccp4"
        ),
    )
    parser.add_argument(
        "--superposition",
        nargs="?",
        const=1,
        type=int,
        metavar="N",
        help=(
            "superpose the Patterson map with a copy moved by its N-th "
            "strongest non-origin peak (default 1), list the coinciding "
            "peaks and write <hkl-name>_superposition.ccp4 "
            "(implies --expand-p1)"
        ),
    )
    parser.add_argument(
        "--superposition-cutoff",
        type=float,
        default=0.10,
        metavar="FRACTION",
        help=(
            "with --superposition, list peaks of at least this fraction of "
            "the shift-peak height (default 0.10)"
        ),
    )
    parser.add_argument(
        "--emin",
        type=float,
        default=1.5,
        help="with --method direct, intrinsic-phasing or charge-flipping, use reflections with |E| above this "
        "(default 1.5)",
    )
    parser.add_argument(
        "--start-fraction",
        type=float,
        default=0.2,
        metavar="FRACTION",
        help="with --method direct, intrinsic-phasing or charge-flipping, fraction of the strong reflections in "
        "the starting set (default 0.2)",
    )
    parser.add_argument(
        "--trials",
        type=int,
        default=50,
        help="with --method direct, intrinsic-phasing or charge-flipping, number of random-start trials "
        "(default 50)",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=1,
        help="with --method direct, intrinsic-phasing or charge-flipping, random seed (default 1)",
    )
    parser.add_argument(
        "--educational",
        action="store_true",
        help="with --method direct, intrinsic-phasing or charge-flipping, record every step for the educational "
        "GUI in <hkl-name>_steps/: the 3-D maps as compressed CCP4 files "
        "(.ccp4.gz) and steps.json describing each step; view them with "
        "gui/index.html",
    )
    parser.add_argument(
        "--q-solving",
        type=float,
        default=None,
        metavar="Q",
        help="with --method direct, intrinsic-phasing or charge-flipping, the amplitudes of the "
        "tangent formula (direct), G0 = E^Q |F|^(1-Q) (intrinsic phasing) or "
        "the flipped amplitudes (charge flipping), E-maps and phase "
        f"comparisons, 0 <= Q <= 1 (default {Q_DIRECT:g}, i.e. E, for direct "
        f"methods; {Q_SOLVING:g} for intrinsic phasing and charge flipping)",
    )
    parser.add_argument(
        "--q-assign",
        type=float,
        default=0.5,
        metavar="Q",
        help="with --method direct, intrinsic-phasing or charge-flipping, the amplitudes of the symmetry recovery, "
        "density modification and the integrated densities that set the "
        "atom types are E^Q |F|^(1-Q), 0 <= Q <= 1 (default 0.5)",
    )
    parser.add_argument(
        "--similarity",
        type=float,
        default=0.20,
        metavar="FRACTION",
        help="with --method direct, intrinsic-phasing or charge-flipping, atom identification: peaks whose "
        "integrated densities differ by at most this fraction of the larger "
        "are similar (carbon networks, boron cages, oxyanion oxygens); "
        "default 0.20",
    )
    parser.add_argument(
        "--density-cycles",
        type=int,
        default=None,
        metavar="N",
        help="with --method direct, intrinsic-phasing or charge-flipping, iterate the density modification of the "
        f"symmetry recovery up to N extra times (default {DEFAULT_DENSITY_CYCLES}; "
        "modified density -> new phases, weak reflections included -> "
        "symmetry average -> density; stops early when the phases converge); "
        "0 gives a single pass",
    )
    defaults = DualSpaceSettings()
    parser.add_argument(
        "--ip-cycles",
        type=int,
        default=defaults.cycles,
        metavar="N",
        help="with --method intrinsic-phasing, dual-space cycles per trial "
        f"(default {defaults.cycles})",
    )
    parser.add_argument(
        "--ip-m",
        type=float,
        default=defaults.m,
        metavar="M",
        help="with --method intrinsic-phasing, the new coefficients are "
        f"M G0 - (M-1) Gc (default {defaults.m:g})",
    )
    parser.add_argument(
        "--ip-mask-every",
        type=int,
        default=defaults.mask_interval,
        metavar="N",
        help="with --method intrinsic-phasing, multiply the density by the "
        "peak mask every N cycles, and always in the last one "
        f"(default {defaults.mask_interval}: every cycle)",
    )
    parser.add_argument(
        "--ip-delete-every",
        type=int,
        default=defaults.delete_interval,
        metavar="N",
        help="with --method intrinsic-phasing, every N cycles the mask "
        "leaves out --ip-delete percent of its peaks at random; never in "
        f"the last cycle (default {defaults.delete_interval})",
    )
    parser.add_argument(
        "--ip-delete",
        type=float,
        default=defaults.delete_percent,
        metavar="PERCENT",
        help="with --method intrinsic-phasing, percentage of the mask peaks "
        "randomly deleted in those cycles "
        f"(default {defaults.delete_percent:g})",
    )
    parser.add_argument(
        "--ip-mask-width",
        type=float,
        default=defaults.mask_width,
        metavar="SIGMA",
        help="with --method intrinsic-phasing, sigma in A of the "
        f"unit-volume Gaussians of the mask (default {defaults.mask_width:g})",
    )
    cf_defaults = ChargeFlippingSettings()
    parser.add_argument(
        "--cf-cycles",
        type=int,
        default=cf_defaults.cycles,
        metavar="N",
        help="with --method charge-flipping, at most N cycles per trial; a "
        "trial ends soon after it converges (the R value drops) "
        f"(default {cf_defaults.cycles})",
    )
    parser.add_argument(
        "--cf-algorithm",
        choices=tuple(CF_ALGORITHMS),
        default=cf_defaults.algorithm,
        help="with --method charge-flipping, the iteration (Palatinus 2013): "
        "'cfa' is the charge-flipping algorithm, rho' = P_M R_D rho; 'aar' "
        "is averaged alternating reflections, rho' = 1/2 (R_M R_D + I) rho, "
        "i.e. the CFA cycle with the old low density (below delta) added "
        f"back (default {cf_defaults.algorithm})",
    )
    parser.add_argument(
        "--cf-delta",
        choices=tuple(CF_DELTA_MODES),
        default=None,
        help="with --method charge-flipping, the flipping threshold delta: "
        "'static' is --cf-k times sigma(rho), the same in every cycle; "
        "'dynamic' is chosen anew every cycle so that --cf-flip-fraction "
        "of the grid is flipped (default static with --cf-algorithm cfa, "
        "dynamic with aar: a static delta runs away with AAR)",
    )
    parser.add_argument(
        "--cf-k",
        type=float,
        default=cf_defaults.k,
        metavar="K",
        help="with --method charge-flipping and a static delta, "
        "delta = K sigma(rho); 0.9 to 1.3 usually works best "
        f"(default {cf_defaults.k:g})",
    )
    parser.add_argument(
        "--cf-flip-fraction",
        type=float,
        default=None,
        metavar="F",
        help="with --method charge-flipping and a dynamic delta, the "
        "fraction of the grid points flipped in every cycle "
        f"(default {cf_defaults.flip_fraction:g} with --cf-algorithm cfa, "
        f"{CF_AAR_FLIP_FRACTION:g} with aar; with cfa and --free-lunch about "
        "0.90 works better, the finer grid has more noise points)",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=DEFAULT_THREADS,
        metavar="N",
        help="with --method direct, intrinsic-phasing or charge-flipping, run the random-start "
        f"trials on N CPU cores (default {DEFAULT_THREADS}; this machine has "
        f"{os.cpu_count() or 1}); the solution is the same for any N",
    )
    parser.add_argument(
        "--refine-rounds",
        type=int,
        default=DEFAULT_REFINE_ROUNDS,
        metavar="N",
        help="with --method direct, intrinsic-phasing or charge-flipping, end the atom "
        "identification with at least N rounds of least-squares refinement "
        "(x y z Uiso per atom); each round checks the elements by Uiso "
        "(much sharper than the bonded neighbours: heavier; much more "
        "diffuse: lighter), kills atoms at impossible distances and adds "
        "difference-map peaks above 1 electron as atoms, every change kept "
        "only if wR2 drops; more rounds run while the model changes or the "
        "fit improves, at most 10 (or N if larger); the final difference "
        "map's peaks above 1 electron are listed as Q-peaks; 0 skips the "
        f"refinement (default {DEFAULT_REFINE_ROUNDS})",
    )
    parser.add_argument(
        "--refinement",
        choices=("gradient", "full-matrix"),
        default="gradient",
        help="with --method direct, intrinsic-phasing or charge-flipping, how the atoms are "
        "refined: 'gradient' (default) steps along the gradient scaled by "
        "each atom's own curvature (4 x 4 blocks of x y z Uiso, no full "
        "normal matrix; fast, cost grows linearly with the atoms) or "
        "'full-matrix' least squares with every parameter correlation "
        "(slower for large structures, converges in fewer cycles)",
    )
    parser.add_argument(
        "--refine-cycles",
        type=int,
        default=None,
        metavar="N",
        help="with --method direct, intrinsic-phasing or charge-flipping, least-squares "
        "cycles in each refinement round of the atom identification "
        f"(default {REFINE_CYCLES_GRADIENT} with --refinement gradient, "
        f"{REFINE_CYCLES_FULL} with full-matrix)",
    )
    parser.add_argument(
        "--check-chemistry",
        action="store_true",
        help="with --method direct, intrinsic-phasing or charge-flipping, "
        "check the built structure as SHELXT does: the CHEM figure of merit "
        "(fraction of the angles between 1.1-1.8 A bonds that lie between "
        "95 and 135 deg), and the element types from the bonding (an O with "
        "three or more bonds to non-metals becomes N or C, an F with two or "
        "more O, N or C, a Cl, Br or I bonded to two atoms other than O or "
        "halogens S, Se or Te, an isolated B or C a water O; only to SFAC "
        "elements), with warnings for short contacts, acute angles and "
        "over-coordinated atoms; the chemistry.* parameters (--set) tune it",
    )
    parser.add_argument(
        "--ip-stop-cycle",
        type=int,
        default=defaults.stop_cycle,
        metavar="N",
        help="with --method intrinsic-phasing, stop a trial at cycle N when "
        "its CC is below --ip-stop-ratio times the best CC of the earlier "
        "trials at that cycle (the first 6 trials always run to the end); "
        f"0 never stops early (default {defaults.stop_cycle})",
    )
    parser.add_argument(
        "--ip-stop-ratio",
        type=float,
        default=defaults.stop_ratio,
        metavar="R",
        help="with --method intrinsic-phasing, see --ip-stop-cycle "
        f"(default {defaults.stop_ratio:g})",
    )
    parser.add_argument(
        "--free-lunch",
        action=argparse.BooleanOptionalAction,
        default=None,
        help="extend the resolution while solving: reflections beyond the "
        "data take amplitudes and phases from the current peak-masked "
        "density and are added to every synthesis (they never enter the CC "
        "or the final phases). With --method intrinsic-phasing it runs inside "
        "the dual-space recycling and is on by default (--no-free-lunch "
        "turns it off); with --method charge-flipping it is off by default "
        "and, when given, the extended reflections take their amplitudes "
        "and phases from the flipped density every cycle; with --method "
        "direct it is off by default and, when given, improves the best "
        "solution in --free-lunch-cycles cycles before the density "
        "modification",
    )
    parser.add_argument(
        "--free-lunch-cycles",
        type=int,
        default=DirectFreeLunchSettings().cycles,
        metavar="N",
        help="with --method direct --free-lunch, the cycles on the best "
        f"solution (default {DirectFreeLunchSettings().cycles})",
    )
    parser.add_argument(
        "--free-lunch-resolution",
        type=float,
        default=None,
        metavar="D",
        help="with the free lunch, extend to D A (default: d_min / 1.25 of "
        "the strong reflections)",
    )
    parser.add_argument(
        "--free-lunch-weight",
        type=float,
        default=defaults.free_lunch_weight,
        metavar="W",
        help="with the free lunch, the extended amplitudes are W times the "
        "rms G0 of the outer data shell, distributed as the model's "
        f"(default {defaults.free_lunch_weight:g})",
    )
    parser.add_argument(
        "--evalues",
        action="store_true",
        help=(
            "write normalized structure factors E for every input "
            "reflection to <hkl-name>_E.txt (normalization and statistics "
            "from the Laue-merged unique set); needs a unit cell"
        ),
    )
    parser.add_argument(
        "--remove-origin",
        action="store_true",
        help=(
            "with --patterson or --superposition, subtract the mean "
            "intensity in resolution shells to remove the origin peak"
        ),
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help=(
            "with --expand-p1, print merging statistics and keep the "
            "expanded reflections as <hkl-name>_P1expanded.hkl; with "
            "--patterson or --superposition, also print the map summary "
            "and peak list; with --evalues, print the shell table and E "
            "statistics; with --method direct, intrinsic-phasing or charge-flipping, print "
            "every trial"
        ),
    )
    parser.add_argument(
        "--solver-library",
        type=Path,
        help=(
            "compiled direct_methods.c shared library used by --expand-p1, "
            "--patterson, --superposition and --evalues "
            f"(defaults to <backend-dir>/{SOLVER_LIBRARY_NAME})"
        ),
    )
    parser.add_argument(
        "--patterson-starts",
        type=int,
        default=PATTERSON_STARTS,
        metavar="N",
        help=(
            "with --method direct, intrinsic-phasing or charge-flipping, the Patterson "
            "superposition vectors tried as starts, each as both images and "
            f"as one image (default {PATTERSON_STARTS}; 0: random starts only)"
        ),
    )
    parser.add_argument(
        "--set",
        dest="overrides",
        action="append",
        default=[],
        type=parse_parameter_override,
        metavar="NAME=VALUE",
        help=(
            "change an internal parameter of the solver, e.g. --set "
            "refinement.killed_radius=0.6 (repeat for several); "
            "--list-parameters lists them all with their defaults"
        ),
    )
    parser.add_argument(
        "--list-parameters",
        action="store_true",
        help="list the internal parameters (--set) with defaults and exit",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    start_time = time.perf_counter()
    parser = build_parser()
    args = parser.parse_args(argv)
    library_path = args.solver_library or args.backend_dir / SOLVER_LIBRARY_NAME
    if args.check_chemistry:
        args.overrides = [*(args.overrides or []), ("chemistry.enabled", 1.0)]
    if args.list_parameters or args.overrides:
        try:
            library = _load_solver_library(library_path)
            apply_parameter_overrides(library, args.overrides)
        except (OSError, ValueError) as error:
            parser.error(str(error))
        if args.list_parameters:
            group = None
            for p in solver_parameters(library):
                if p.group != group:
                    group = p.group
                    print(f"\n{group}")
                print(f"  {p.key:38s} {p.default:<10g} "
                      f"[{p.minimum:g} .. {p.maximum:g}]  {p.help}")
            return 0
    if args.cif is None:
        parser.error("the input file (CIF or SHELX INS) is required.")
    if args.patterson_starts < 0:
        parser.error("--patterson-starts must be 0 or larger.")
    if not args.emin > 0.0:
        parser.error("--emin must be positive.")
    if not 0.0 < args.start_fraction <= 1.0:
        parser.error("--start-fraction must be in (0, 1].")
    if args.trials < 0:
        parser.error("--trials must be 0 or larger.")
    in_library = args.method in IN_LIBRARY_METHODS
    if args.density_cycles is not None and not in_library:
        parser.error(
            "--density-cycles requires --method direct, intrinsic-phasing or "
            "charge-flipping."
        )
    if args.density_cycles is None:
        args.density_cycles = DEFAULT_DENSITY_CYCLES
    if args.density_cycles < 0:
        parser.error("--density-cycles must be 0 or larger.")
    if not 0.0 < args.similarity < 1.0:
        parser.error("--similarity must be between 0 and 1.")
    if args.educational and not in_library:
        parser.error(
            "--educational requires --method direct, intrinsic-phasing or "
            "charge-flipping."
        )
    if args.ip_cycles < 1:
        parser.error("--ip-cycles must be 1 or larger.")
    if not args.ip_m > 0.0:
        parser.error("--ip-m must be positive.")
    if args.ip_mask_every < 1:
        parser.error("--ip-mask-every must be 1 or larger.")
    if args.ip_delete_every < 1:
        parser.error("--ip-delete-every must be 1 or larger.")
    if not 0.0 <= args.ip_delete < 100.0:
        parser.error("--ip-delete must be a percentage in [0, 100).")
    if not args.ip_mask_width > 0.0:
        parser.error("--ip-mask-width must be positive.")
    if args.cf_cycles < 1:
        parser.error("--cf-cycles must be 1 or larger.")
    if not args.cf_k > 0.0:
        parser.error("--cf-k must be positive.")
    # delta defaults by algorithm: CFA static (k sigma), AAR dynamic
    if args.cf_delta is None:
        args.cf_delta = "dynamic" if args.cf_algorithm == "aar" else "static"
    if args.cf_flip_fraction is None:
        args.cf_flip_fraction = (
            CF_AAR_FLIP_FRACTION if args.cf_algorithm == "aar"
            else ChargeFlippingSettings().flip_fraction
        )
    if not 0.0 < args.cf_flip_fraction < 1.0:
        parser.error("--cf-flip-fraction must be between 0 and 1.")
    if args.threads < 1:
        parser.error("--threads must be 1 or larger.")
    if not 0 <= args.refine_rounds <= 16:
        parser.error("--refine-rounds must be between 0 and 16.")
    if args.refine_cycles is not None and not 1 <= args.refine_cycles <= 100:
        parser.error("--refine-cycles must be between 1 and 100.")
    if args.ip_stop_cycle < 0:
        parser.error("--ip-stop-cycle must be 0 or larger.")
    if not 0.0 < args.ip_stop_ratio <= 1.0:
        parser.error("--ip-stop-ratio must be in (0, 1].")
    if args.free_lunch and not in_library:
        parser.error(
            "--free-lunch requires --method direct, intrinsic-phasing or "
            "charge-flipping."
        )
    if args.free_lunch_cycles < 1:
        parser.error("--free-lunch-cycles must be 1 or larger.")
    if (args.free_lunch_resolution is not None
            and not args.free_lunch_resolution > 0.0):
        parser.error("--free-lunch-resolution must be positive.")
    if not args.free_lunch_weight > 0.0:
        parser.error("--free-lunch-weight must be positive.")
    for option, value in (("--q-solving", args.q_solving),
                          ("--q-assign", args.q_assign)):
        if value is not None and not 0.0 <= value <= 1.0:
            parser.error(f"{option} must be between 0 and 1.")
    if not 0 <= args.seed < 2**64:
        parser.error("--seed must be a non-negative integer.")
    superposing = args.superposition is not None
    if superposing and args.superposition < 1:
        parser.error("--superposition N must be 1 or larger.")
    if not 0.0 < args.superposition_cutoff <= 1.0:
        parser.error("--superposition-cutoff must be in (0, 1].")
    if args.remove_origin and not (args.patterson or superposing):
        parser.error("--remove-origin requires --patterson or --superposition.")
    if args.patterson or superposing:
        args.expand_p1 = True
    if args.verbose and not (args.expand_p1 or args.evalues or in_library):
        parser.error(
            "--verbose requires --method direct, intrinsic-phasing, "
            "charge-flipping, "
            "--expand-p1, --patterson, "
            "--superposition or --evalues."
        )
    if args.method is None and not (args.expand_p1 or args.evalues):
        parser.error(
            "Nothing to do: give --method, --expand-p1, --patterson, "
            "--superposition or --evalues."
        )
    if args.method is None and args.output is not None:
        parser.error("--output requires --method.")

    try:
        data = load_crystal_data(args.cif, args.hkl)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    if not data.hkl.reflections:
        parser.error("No HKL reflections found in the CIF or companion HKL file.")

    hkl_base = data.hkl.source or args.cif
    expanded_name = f"{hkl_base.stem}_P1expanded.hkl"

    def expand(expanded_path: Path) -> HklData:
        return expand_hkl_to_p1(
            data,
            args.solver_library or args.backend_dir / SOLVER_LIBRARY_NAME,
            expanded_path,
            verbose=args.verbose,
            patterson_map=(
                hkl_base.with_name(f"{hkl_base.stem}_patterson.ccp4")
                if args.patterson
                else None
            ),
            remove_origin=args.remove_origin,
            superposition_map=(
                hkl_base.with_name(f"{hkl_base.stem}_superposition.ccp4")
                if superposing
                else None
            ),
            superposition_peak=args.superposition or 1,
            superposition_cutoff=args.superposition_cutoff,
        )

    def evalues() -> None:
        compute_e_values(
            data,
            args.solver_library or args.backend_dir / SOLVER_LIBRARY_NAME,
            hkl_base.with_name(f"{hkl_base.stem}_E.txt"),
            verbose=args.verbose,
        )

    if args.method is None:
        # Data preparation only: the expanded reflections are the result,
        # so they are always kept next to the HKL file.
        try:
            if args.evalues:
                evalues()
            if args.expand_p1:
                expanded_path = hkl_base.with_name(expanded_name)
                expand(expanded_path)
                if not args.verbose:
                    print(f"Expanded reflections: {expanded_path}")
        except (OSError, ValueError) as error:
            parser.error(str(error))
        return 0

    output_cif = args.output or args.cif.with_name(
        f"{args.cif.stem}_solved.cif"
    )
    if output_cif.suffix.lower() != ".cif":
        parser.error("The output file must have a .cif extension.")

    try:
        output_cif.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(
            prefix="structure-solution-", dir=output_cif.parent
        ) as temp_dir:
            temp_dir_path = Path(temp_dir)
            structure_output = temp_dir_path / "solved_structure.cif"
            backend_input = args.cif
            if args.cif.suffix.lower() == ".ins":
                backend_input = temp_dir_path / "input_structure.cif"
                convert_ins_to_cif(args.cif, backend_input)
            merged_output = temp_dir_path / "merged.cif"
            backend_hkl = data.hkl
            if args.evalues:
                evalues()
            if args.expand_p1:
                backend_hkl = expand(
                    hkl_base.with_name(expanded_name)
                    if args.verbose
                    else temp_dir_path / expanded_name
                )
            if args.method in IN_LIBRARY_METHODS:
                # Direct methods and intrinsic phasing run in the solver
                # library; the best approach becomes the solved structure.
                intrinsic = args.method == "intrinsic-phasing"
                flipping = args.method == "charge-flipping"
                prefix = ("cf" if flipping
                          else "intrinsic" if intrinsic else "direct")
                steps_dir = None
                if args.educational:
                    steps_dir = hkl_base.with_name(f"{hkl_base.stem}_steps")
                    prepare_educational_steps(steps_dir)
                best_res, in_space_group = solve_direct_methods(
                    data,
                    args.solver_library
                    or args.backend_dir / SOLVER_LIBRARY_NAME,
                    hkl_base.with_name(
                        f"{hkl_base.stem}_{prefix}_patterson.res"
                    ),
                    hkl_base.with_name(f"{hkl_base.stem}_{prefix}_random.res"),
                    hkl_base.with_name(
                        f"{hkl_base.stem}_{prefix}_patterson_image.res"
                    ),
                    hkl_base.with_name(f"{hkl_base.stem}_solved.res"),
                    verbose=args.verbose,
                    e_min=args.emin,
                    start_fraction=args.start_fraction,
                    random_trials=args.trials,
                    seed=args.seed,
                    density_cycles=args.density_cycles,
                    similarity=args.similarity,
                    q_direct=args.q_solving,
                    q_assign=args.q_assign,
                    steps_dir=steps_dir,
                    dual_space=(
                        DualSpaceSettings(
                            cycles=args.ip_cycles,
                            m=args.ip_m,
                            mask_interval=args.ip_mask_every,
                            delete_interval=args.ip_delete_every,
                            delete_percent=args.ip_delete,
                            mask_width=args.ip_mask_width,
                            stop_cycle=args.ip_stop_cycle,
                            stop_ratio=args.ip_stop_ratio,
                            free_lunch=args.free_lunch is not False,
                            free_lunch_resolution=args.free_lunch_resolution,
                            free_lunch_weight=args.free_lunch_weight,
                        )
                        if intrinsic
                        else None
                    ),
                    threads=args.threads,
                    refine_rounds=args.refine_rounds,
                    refine_full_matrix=args.refinement == "full-matrix",
                    refine_cycles=args.refine_cycles,
                    patterson_starts=args.patterson_starts,
                    free_lunch=(
                        DirectFreeLunchSettings(
                            cycles=args.free_lunch_cycles,
                            resolution=args.free_lunch_resolution,
                            weight=args.free_lunch_weight,
                        )
                        if not intrinsic and not flipping and args.free_lunch
                        else None
                    ),
                    charge_flipping=(
                        ChargeFlippingSettings(
                            cycles=args.cf_cycles,
                            algorithm=args.cf_algorithm,
                            delta=args.cf_delta,
                            k=args.cf_k,
                            flip_fraction=args.cf_flip_fraction,
                            free_lunch=bool(args.free_lunch),
                            free_lunch_resolution=args.free_lunch_resolution,
                            free_lunch_weight=args.free_lunch_weight,
                        )
                        if flipping
                        else None
                    ),
                )
                write_structure_cif_from_res(
                    best_res, data, structure_output, in_space_group
                )
                solved_res_path = best_res
                result = 0
            else:
                solved_res_path = None
                result = run_method(
                    args.method,
                    backend_input,
                    backend_hkl,
                    args.backend_dir,
                    structure_output,
                )
            _flush_c_output()
            if result != 0:
                return result
            if not structure_output.is_file():
                raise FileNotFoundError(
                    f"The {args.method} backend succeeded but did not create "
                    f"its output CIF at {structure_output}."
                )
            merge_hkl_into_cif(
                structure_output, data.hkl, merged_output,
                res_path=solved_res_path, data=data,
            )
            os.replace(merged_output, output_cif)
        print(f"Final CIF: {output_cif}")
        print(
            "Total time: "
            + _format_duration(time.perf_counter() - start_time)
            + " (whole solution, from reading the input to the final CIF)"
        )
        return 0
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    raise SystemExit(main())