# Synthetic test structures

Generators for test crystals with known atoms, and a checker that compares a
solution with the truth.

| Script | Structure |
|---|---|
| `dm_e2e.py make <dir> <seed>` | P2(1)/c: random S + 12 C atoms (no chemical bonding) |
| `mol_e2e.py make <dir> <seed> [noise] [heavy] [ff]` | P2(1)/c: 4-(methylthio)benzyl alcohol; `heavy` replaces S (e.g. `Br`, `I`), `ff` uses real IT92 form factors |
| `moco6_e2e.py <dir> <seed> [noise]` | Pnma: Mo(CO)6, Z = 4, Mo on the mirror plane (site 4c) as in the real crystal; cell close to the real one (a 11.97, b 11.30, c 6.48 A, approximate); Mo-C 2.06 A, C-O 1.14 A; IT92 form factors |

`seed` sets the orientation of the molecule, `noise` the relative intensity
error (e.g. `0.05`). Each writes `mol.ins`, `mol.hkl` and `mol_atoms.txt`
(the true atoms of the cell).

Check a solution:

```
python main.py tests/data/moco6/mol.ins --method direct
python tests/mol_e2e.py check tests/data/moco6
```

The checker reports how many solved atoms in `mol_solved.res` lie on true
atoms (any origin shift, hand and symmetry copy of the space group in
`mol.ins`) and how many have the right element.

## Reference data

`data/moco6/` is Mo(CO)6 in Pnma, seed 1, no noise
(`moco6_e2e.py data/moco6 1 0`): the molecule has two trans CO groups in the
mirror plane, so the asymmetric unit is Mo + 4 C + 4 O (52 atoms in the
cell).

It is a hard case and is only partly solved at present (7 of 10 peaks on
atoms, few correct elements). The packing puts Mo close to z = 0, so the
four Mo atoms are related almost exactly by (1/2, 0, 1/2): the heavy-atom
phases carry that pseudo-translation and light-atom peaks come out as ghost
copies shifted by it.
