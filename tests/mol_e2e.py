"""Synthetic P2(1)/c crystal of a small molecule, and a check of the solved atoms.

usage: python mol_e2e.py make <dir> <seed>    -> <dir>/mol.ins, mol.hkl, mol_atoms.txt
       python mol_e2e.py check <dir>          -> compare <dir>/mol_solved.res with the atoms
"""
import math
import random
import sys
from pathlib import Path

import gemmi

sys.path.insert(0, str(Path(__file__).parent))
from dm_e2e import distance, equivalents  # noqa: E402

CELL = (9.5, 10.5, 11.5, 90.0, 104.0, 90.0)
Z = {"C": 6, "O": 8, "S": 16, "Br": 35, "I": 53}
HEAVY = "S"  # element at the S position (argument 5 of make)
FORM_FACTORS = False  # argument 6 of make: "ff" for IT92 atomic form factors


def molecule():
    """4-(methylthio)benzyl alcohol, Cartesian A (no H)."""
    atoms = []
    for i in range(6):  # phenyl ring, C-C 1.39
        t = math.pi / 3 * i
        atoms.append(("C", 1.39 * math.cos(t), 1.39 * math.sin(t), 0.0))
    atoms.append((HEAVY, 1.39 + 1.77, 0.0, 0.0))                         # C1-S 1.77
    atoms.append(("C", 1.39 + 1.77 + 1.81 * math.cos(math.radians(77)),  # S-CH3 1.81, C-S-C 103
                  1.81 * math.sin(math.radians(77)), 0.0))
    atoms.append(("C", -1.39 - 1.51, 0.0, 0.0))                          # C4-CH2 1.51
    atoms.append(("O", -1.39 - 1.51 - 1.43 * math.cos(math.radians(70)),  # CH2-O 1.43
                  1.43 * math.sin(math.radians(70)), 0.0))
    return atoms


def random_rotation(rng):
    q = [rng.gauss(0, 1) for _ in range(4)]
    n = math.sqrt(sum(x * x for x in q))
    a, b, c, d = (x / n for x in q)
    return [[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)],
            [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
            [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]]


def make(directory: Path, seed: int, noise: float = 0.0) -> None:
    rng = random.Random(seed)
    cell = gemmi.UnitCell(*CELL)
    mol = molecule()
    for _ in range(2000):
        rot = random_rotation(rng)
        centre = [rng.random(), rng.random(), rng.random()]
        frac = []
        for el, x, y, z in mol:
            p = [sum(rot[i][j] * (x, y, z)[j] for j in range(3)) for i in range(3)]
            f = cell.fractionalize(gemmi.Position(*p))
            frac.append((el, (f.x + centre[0], f.y + centre[1], f.z + centre[2])))
        sites = [(el, e) for el, p in frac for e in equivalents(*p)]
        ok = True  # symmetry copies at least 3 A from each other
        for i, (_, a) in enumerate(sites):
            for j, (_, b) in enumerate(sites[i + 1:], start=i + 1):
                if i // 4 != j // 4 and i % 4 != j % 4 and distance(cell, a, b) < 3.0:
                    ok = False
                    break
                if i // 4 == j // 4 and distance(cell, a, b) < 3.0:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            break
    else:
        sys.exit("could not pack the molecule")
    atoms = [(Z[el], p) for el, p in sites]
    elements = [el for el, _ in sites]
    rows = []
    for h in range(0, 15):
        for k in range(-15, 16):
            for l in range(-15, 16):
                if (h, k, l) == (0, 0, 0):
                    continue
                d = cell.calculate_d([h, k, l])
                if d < 0.85:
                    continue
                if FORM_FACTORS:  # real atoms: IT92 scattering factors f(sin(theta)/lambda)
                    stol2 = 1.0 / (4 * d * d)
                    f = {el: gemmi.Element(el).it92.calculate_sf(stol2) for el in set(elements)}
                    weights = [f[el] for el in elements]
                else:             # point atoms of weight Z
                    weights = [z for z, _ in atoms]
                re = sum(wt * math.cos(2 * math.pi * (h * x + k * y + l * w)) for wt, (_, (x, y, w)) in zip(weights, atoms))
                im = sum(wt * math.sin(2 * math.pi * (h * x + k * y + l * w)) for wt, (_, (x, y, w)) in zip(weights, atoms))
                rows.append((h, k, l, (re * re + im * im) * math.exp(-2 * 3.0 / (4 * d * d))))
    scale = 9999.0 / max(r[3] for r in rows)
    with open(directory / "mol.hkl", "w") as f:
        for h, k, l, i in rows:
            i *= scale
            sigma = 1.0 + noise * i + noise * 20.0
            if noise:
                i += rng.gauss(0.0, sigma)   # measurement error
            f.write(f"{h:4d}{k:4d}{l:4d} {i:9.2f} {sigma:9.2f}\n")
        f.write(f"{0:4d}{0:4d}{0:4d}{0:8.2f}{0:8.2f}\n")
    (directory / "mol.ins").write_text(
        "TITL 4-(methylthio)benzyl alcohol, synthetic, P2(1)/c\n"
        f"CELL 0.71073 {' '.join(str(c) for c in CELL)}\n"
        "ZERR 4 0 0 0 0 0 0\nLATT 1\nSYMM -X, 1/2+Y, 1/2-Z\n"
        f"SFAC C O {HEAVY}\nUNIT 32 4 4\nHKLF 4\nEND\n")
    with open(directory / "mol_atoms.txt", "w") as f:
        for el, p in sites:
            f.write(f"{el} {p[0] % 1:.6f} {p[1] % 1:.6f} {p[2] % 1:.6f}\n")
    print(f"{len(rows)} reflections, {len(sites)} atoms in the cell ({len(mol)} in the molecule)")


def cell_of(directory: Path) -> gemmi.UnitCell:
    """the cell of <dir>/mol.ins (structures with other cells, e.g. Mo(CO)6)"""
    for line in (directory / "mol.ins").read_text().splitlines():
        f = line.split()
        if f and f[0].upper() == "CELL":
            return gemmi.UnitCell(*map(float, f[2:8]))
    return gemmi.UnitCell(*CELL)


def ops_of(directory: Path) -> list:
    """all symmetry operations of <dir>/mol.ins: identity, SYMM, the inversion
    centre (LATT > 0) and the lattice centring (|LATT|)"""
    centring = {1: [], 2: ["1/2,1/2,1/2"], 3: ["2/3,1/3,1/3", "1/3,2/3,2/3"],
                4: ["0,1/2,1/2", "1/2,0,1/2", "1/2,1/2,0"], 5: ["0,1/2,1/2"],
                6: ["1/2,0,1/2"], 7: ["1/2,1/2,0"]}
    symm, latt = [], 1
    for line in (directory / "mol.ins").read_text().splitlines():
        f = line.split(None, 1)
        if f and f[0].upper() == "SYMM":
            symm.append(f[1].strip())
        elif f and f[0].upper() == "LATT":
            latt = int(f[1])
    base = [gemmi.Op("x,y,z")] + [gemmi.Op(s) for s in symm]
    if latt > 0:
        base += [gemmi.Op("-x,-y,-z") * op for op in base]
    shifts = [gemmi.Op("x,y,z")] + [
        gemmi.Op(",".join(f"{a}+{t}" for a, t in zip("xyz", v.split(","))))
        for v in centring[abs(latt)]]
    ops, seen = [], set()
    for c in shifts:
        for op in base:
            o = (c * op).wrap()
            if o.triplet() not in seen:
                seen.add(o.triplet())
                ops.append(o)
    return ops


def check(directory: Path) -> None:
    cell = cell_of(directory)
    truth = []
    for line in (directory / "mol_atoms.txt").read_text().splitlines():
        f = line.split()
        truth.append((f[0], tuple(map(float, f[1:]))))
    sfac, solved, in_atoms = [], [], False
    for line in (directory / "mol_solved.res").read_text().splitlines():
        f = line.split()
        if not f:
            continue
        if f[0] == "SFAC":
            sfac = f[1:]
        elif f[0] == "FVAR":
            in_atoms = True
        elif f[0] in ("HKLF", "END"):
            in_atoms = False
        elif in_atoms and len(f) >= 7 and f[1].isdigit():
            element = "Q" if f[0].startswith("Q") and f[0][1:].isdigit() else sfac[int(f[1]) - 1]
            solved.append((f[0], element, tuple(map(float, f[2:5]))))
    ops = ops_of(directory)
    best = None
    for sign in (1, -1):
        for _, _, p0 in solved[:3]:
            for op in ops:
                q0 = op.apply_to_xyz(list(p0))
                for _, t in truth:
                    shift = [t[i] - sign * q0[i] for i in range(3)]
                    matches = []
                    for label, el, p in solved:
                        hit = None
                        for op2 in ops:
                            q = op2.apply_to_xyz(list(p))
                            x = [sign * q[i] + shift[i] for i in range(3)]
                            for tel, b in truth:
                                if distance(cell, x, b) < 0.5:
                                    hit = tel
                                    break
                            if hit:
                                break
                        matches.append((label, el, hit))
                    n = sum(m[2] is not None for m in matches)
                    if best is None or n > best[0]:
                        best = (n, matches)
    n, matches = best
    right = sum(1 for _, el, t in matches if t is not None and el == t)
    print(f"{n} of {len(solved)} solved atoms on true atoms; {right} with the right element")
    atoms = [(label, p) for label, el, p in solved if el != "Q"]
    shortest = min(
        (distance(cell, a, op.apply_to_xyz(list(b)))
         for i, (_, a) in enumerate(atoms) for j, (_, b) in enumerate(atoms)
         for op in ops if i != j or op.triplet() != "x,y,z"),
        default=float("nan"))
    print(f"shortest distance between solved atoms (symmetry included): {shortest:.3f} A")
    for label, el, t in matches:
        print(f"  {label:<6} {el:<2} -> {t or 'no atom'}{'' if t is None or t == el else '   <-- wrong'}")


if __name__ == "__main__":
    if sys.argv[1] == "make":
        if len(sys.argv) > 5:
            HEAVY = sys.argv[5]
        if len(sys.argv) > 6:
            FORM_FACTORS = sys.argv[6] == "ff"
        make(Path(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]) if len(sys.argv) > 4 else 0.0)
    else:
        check(Path(sys.argv[2]))
