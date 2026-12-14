"""End-to-end check of --method direct on a synthetic P2(1)/c structure.

usage: python dm_e2e.py make <dir> <seed>     -> writes <dir>/dm.ins, dm.hkl, dm_atoms.txt
       python dm_e2e.py check <dir>           -> compares the .res peaks with the atoms
"""
import math
import random
import sys
from pathlib import Path

import gemmi

CELL = (9.5, 10.5, 11.5, 90.0, 104.0, 90.0)


def distance(cell, a, b):
    """Shortest distance (A) between fractional points a and b."""
    d = [a[i] - b[i] - round(a[i] - b[i]) for i in range(3)]
    best = float("inf")
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            for k in (-1, 0, 1):
                v = cell.orthogonalize(gemmi.Fractional(d[0] + i, d[1] + j, d[2] + k))
                best = min(best, v.length())
    return best


def equivalents(x, y, z):
    return [(x, y, z), (-x, y + 0.5, 0.5 - z), (-x, -y, -z), (x, 0.5 - y, z + 0.5)]


def make(directory: Path, seed: int) -> None:
    rng = random.Random(seed)
    cell = gemmi.UnitCell(*CELL)
    asu = []
    sites = []
    while len(asu) < 13:
        p = (rng.random(), rng.random(), rng.random())
        cand = [tuple(c % 1.0 for c in e) for e in equivalents(*p)]
        ok = all(
            distance(cell, a, b) >= 1.2
            for a in cand for b in sites + cand if a is not b
        )
        if ok:
            asu.append(("S" if not asu else "C", p))
            sites += cand
    atoms = [(16 if el == "S" else 6, e) for el, p in asu for e in equivalents(*p)]
    rows = []
    for h in range(0, 15):
        for k in range(-15, 16):
            for l in range(-15, 16):
                if (h, k, l) == (0, 0, 0):
                    continue
                d = cell.calculate_d([h, k, l])
                if d < 0.85:
                    continue
                re = sum(z * math.cos(2 * math.pi * (h * x + k * y + l * w)) for z, (x, y, w) in atoms)
                im = sum(z * math.sin(2 * math.pi * (h * x + k * y + l * w)) for z, (x, y, w) in atoms)
                i = (re * re + im * im) * math.exp(-2 * 3.0 / (4 * d * d))
                rows.append((h, k, l, i))
    scale = 9999.0 / max(r[3] for r in rows)
    with open(directory / "dm.hkl", "w") as f:
        for h, k, l, i in rows:
            f.write(f"{h:4d}{k:4d}{l:4d}{i * scale:8.2f}{1 + 0.01 * i * scale:8.2f}\n")
        f.write(f"{0:4d}{0:4d}{0:4d}{0:8.2f}{0:8.2f}\n")
    (directory / "dm.ins").write_text(
        "TITL synthetic P2(1)/c\n"
        f"CELL 0.71073 {' '.join(str(c) for c in CELL)}\n"
        "ZERR 4 0 0 0 0 0 0\nLATT 1\nSYMM -X, 1/2+Y, 1/2-Z\n"
        "SFAC C S\nUNIT 48 4\nHKLF 4\nEND\n"
    )
    with open(directory / "dm_atoms.txt", "w") as f:
        for el, p in asu:
            for e in equivalents(*p):
                f.write(f"{el} {e[0] % 1:.6f} {e[1] % 1:.6f} {e[2] % 1:.6f}\n")
    print(f"{len(rows)} reflections, {len(sites)} atoms in the cell")


def peaks_from_res(path: Path):
    out = []
    for line in path.read_text().splitlines():
        f = line.split()
        if len(f) >= 8 and f[0].startswith("Q") and f[0][1:].isdigit():
            out.append((float(f[2]), float(f[3]), float(f[4])))
    return out


def match(peaks, atoms, cell, tol=0.5):
    """Best number of peaks within tol (A) of an atom over origin shifts and both hands."""
    best = 0
    for sign in (1, -1):
        for p in peaks[:10]:
            for a in atoms:
                shift = [a[i] - sign * p[i] for i in range(3)]
                n = 0
                for q in peaks:
                    x = [sign * q[i] + shift[i] for i in range(3)]
                    n += min(distance(cell, x, b) for b in atoms) < tol
                best = max(best, n)
    return best


def check(directory: Path) -> None:
    cell = gemmi.UnitCell(*CELL)
    atoms = [tuple(map(float, l.split()[1:])) for l in (directory / "dm_atoms.txt").read_text().splitlines()]
    for name in ("dm_direct_patterson.res", "dm_direct_patterson_image.res", "dm_direct_random.res",
                 "dm_solved.res"):
        peaks = peaks_from_res(directory / name)
        print(f"{name}: {match(peaks, atoms, cell)} of {len(peaks)} peaks within 0.5 A of an atom "
              f"({len(atoms)} atoms in the cell)")


if __name__ == "__main__":
    if sys.argv[1] == "make":
        make(Path(sys.argv[2]), int(sys.argv[3]))
    else:
        check(Path(sys.argv[2]))
