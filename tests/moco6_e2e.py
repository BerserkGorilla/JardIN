"""Synthetic Mo(CO)6 crystal test structure in Pnma.

Octahedral Mo(CO)6 (Mo-C 2.06 A, C-O 1.14 A) in Pnma, Z = 4, with an
orthorhombic cell close to that of the real crystal (a 11.97, b 11.30,
c 6.48 A; approximate values) and Mo on the mirror plane y = 1/4 (site 4c,
x 1/4 z), as in the real structure.  The molecule is oriented so that one of
its own mirror planes lies in the crystal mirror:
  - "4 in plane": four CO groups in the mirror (asymmetric unit Mo + 5 CO);
  - "2 in plane": two trans CO groups in the mirror (Mo + 4 CO);
with a random rotation about b and a random Mo position; an arrangement is
kept when every intermolecular contact is at least 2.9 A.  Intensities from
IT92 atomic form factors (Mo, C, O), B = 3 A^2, optional Gaussian noise.
Writes mol.ins, mol.hkl, mol_atoms.txt so that mol_e2e.py check works on it.

usage: python moco6_e2e.py <dir> <seed> [noise]
"""
import math
import random
import sys
from pathlib import Path

import gemmi
import numpy as np

CELL = (11.97, 11.30, 6.48, 90.0, 90.0, 90.0)
OPS = ("x,y,z", "-x+1/2,-y,z+1/2", "-x,y+1/2,-z", "x+1/2,-y+1/2,-z+1/2",
       "-x,-y,-z", "x+1/2,y,-z+1/2", "x,-y+1/2,z", "-x+1/2,y+1/2,z+1/2")
MO_C, C_O = 2.06, 1.14


def molecule(rng):
    """(orientation kind, [(element, Cartesian offset from Mo)])"""
    t = rng.uniform(0.0, 2.0 * math.pi)
    b = np.array([0.0, 1.0, 0.0])               # the mirror normal (b axis)
    p = np.array([math.cos(t), 0.0, math.sin(t)])
    q = np.array([-math.sin(t), 0.0, math.cos(t)])
    if rng.random() < 0.5:
        kind, axes = "4 in plane", (p, b, q)     # sigma_h: b is a C4 axis
    else:                                       # sigma_d: p in the plane, the
        kind = "2 in plane"                     # other two axes symmetric
        axes = (p, (q + b) / math.sqrt(2.0), (q - b) / math.sqrt(2.0))
    atoms = [("Mo", np.zeros(3))]
    for u in axes:
        for sign in (1.0, -1.0):
            atoms.append(("C", sign * MO_C * u))
            atoms.append(("O", sign * (MO_C + C_O) * u))
    return kind, atoms


def crystal(cell_lengths, mo, atoms):
    """every atom of the cell: (element, continuous fractional, molecule id)"""
    frac = [(el, np.array([mo[0], mo[1], mo[2]]) + off / cell_lengths) for el, off in atoms]
    sites, centres = [], []
    for op in OPS:
        o = gemmi.Op(op)
        centre = np.array(o.apply_to_xyz(list(frac[0][1])))
        found = [i for i, c in enumerate(centres) if np.allclose((centre - c + 0.5) % 1.0 - 0.5, 0, atol=1e-6)]
        if found:
            continue                             # the mirror maps a molecule to itself
        centres.append(centre)
        mol = len(centres) - 1
        for el, x in frac:
            y = np.array(o.apply_to_xyz(list(x)))
            if not any(np.allclose((y - s + 0.5) % 1.0 - 0.5, 0, atol=1e-6) for _, s, _ in sites):
                sites.append((el, y, mol))
        # the mirror image of each atom is in the same molecule
        mirror = gemmi.Op("x,-y+1/2,z")
        for el, x in frac:
            y = np.array(mirror.apply_to_xyz(list(o.apply_to_xyz(list(x)))))
            if not any(np.allclose((y - s + 0.5) % 1.0 - 0.5, 0, atol=1e-6) for _, s, _ in sites):
                sites.append((el, y, mol))
    return sites


def packs(cell_lengths, sites, minimum=2.9):
    """every contact between different molecules (lattice translations too)"""
    xyz = np.array([s[1] for s in sites]) * cell_lengths
    mol = np.array([s[2] for s in sites])
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            for k in (-1, 0, 1):
                shifted = xyz + np.array([i, j, k]) * cell_lengths
                d = np.linalg.norm(xyz[:, None, :] - shifted[None, :, :], axis=2)
                if (i, j, k) == (0, 0, 0):
                    d[mol[:, None] == mol[None, :]] = np.inf
                if d.min() < minimum:
                    return False
    return True


def main() -> None:
    directory, seed = Path(sys.argv[1]), int(sys.argv[2])
    noise = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
    directory.mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)
    cell = gemmi.UnitCell(*CELL)
    lengths = np.array(CELL[:3])
    for attempt in range(20000):
        kind, atoms = molecule(rng)
        mo = (rng.random(), 0.25, rng.random())
        sites = crystal(lengths, mo, atoms)
        if len(sites) == 52 and packs(lengths, sites):
            break
    else:
        sys.exit("could not pack Mo(CO)6")
    rows = []
    for h in range(0, 15):
        for k in range(0, 14):
            for l in range(0, 8):
                if (h, k, l) == (0, 0, 0):
                    continue
                d = cell.calculate_d([h, k, l])
                if d < 0.85:
                    continue
                stol2 = 1.0 / (4 * d * d)
                f = {el: gemmi.Element(el).it92.calculate_sf(stol2) for el in ("Mo", "C", "O")}
                re = sum(f[el] * math.cos(2 * math.pi * (h * x + k * y + l * w)) for el, (x, y, w), _ in sites)
                im = sum(f[el] * math.sin(2 * math.pi * (h * x + k * y + l * w)) for el, (x, y, w), _ in sites)
                rows.append((h, k, l, (re * re + im * im) * math.exp(-2 * 3.0 * stol2)))
    scale = 9999.0 / max(r[3] for r in rows)
    with open(directory / "mol.hkl", "w") as out:
        for h, k, l, i in rows:
            i *= scale
            sigma = 1.0 + noise * i + noise * 20.0
            if noise:
                i += rng.gauss(0.0, sigma)
            out.write(f"{h:4d}{k:4d}{l:4d} {i:9.2f} {sigma:9.2f}\n")
        out.write(f"{0:4d}{0:4d}{0:4d} {0:9.2f} {0:9.2f}\n")
    (directory / "mol.ins").write_text(
        "TITL Mo(CO)6, synthetic, Pnma, Z = 4\n"
        f"CELL 0.71073 {' '.join(str(c) for c in CELL)}\n"
        "ZERR 4 0 0 0 0 0 0\nLATT 1\n"
        "SYMM 0.5-X, -Y, 0.5+Z\nSYMM -X, 0.5+Y, -Z\nSYMM 0.5+X, 0.5-Y, 0.5-Z\n"
        "SFAC C O Mo\nUNIT 24 24 4\nHKLF 4\nEND\n")
    with open(directory / "mol_atoms.txt", "w") as out:
        for el, p, _ in sites:
            q = p % 1.0
            out.write(f"{el} {q[0]:.6f} {q[1]:.6f} {q[2]:.6f}\n")
    on_mirror = sum(1 for el, p in [(a[0], a[1]) for a in atoms] if abs(p[1]) < 1e-6)
    print(f"Mo(CO)6 in Pnma: {len(rows)} reflections, {len(sites)} atoms in the cell, "
          f"orientation '{kind}' ({on_mirror} of 13 atoms on the mirror; asymmetric unit "
          f"{on_mirror + (13 - on_mirror) // 2} atoms), Mo at ({mo[0]:.3f}, 1/4, {mo[2]:.3f}), "
          f"packed after {attempt + 1} tries")


if __name__ == "__main__":
    main()
