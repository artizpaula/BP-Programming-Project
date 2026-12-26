# Part A: Preparation and energy engine (Steps 1 and 2)

Builds the working structure of the 2VGB tetramer, finds the interface residues by distance,
and computes the interaction energy of each interface and of each residue. Everything in
Parts B and C is measured against the numbers produced here.

## Structure preparation

2VGB is the biological assembly of human LPKR: four identical chains A B C D, residues
56-574. Heteroatoms were removed, and the structure was prepared with the AMBER route:

```
gmx pdb2gmx -f 2vgb_corrected.pdb -water spce -ff amber99sb-ildn
gmx grompp -pp 2vgb_pp.top ...        # expands the #include directives
python prepare_files_from_gromacs.py 2vgb_pp.top 2vgb.gro --output_prefix 2vgb_amberff
```

This writes **`2vgb_amberff.pdbqt`** (coordinates, hydrogens, partial charges, atom types) and
**`2vgb_amberff.vdwprm`** (the Lennard-Jones and solvation parameters for those atom types).
Total charge of the tetramer: −7.00.

The ACE/NME capping groups at residues 56 and 574 come from this step. They sit at the
termini, far from every interface, but they are part of the molecule the energies describe.

## Scripts

| Script | Role |
|---|---|
| `prepare_files_from_gromacs.py` | GROMACS topology + .gro → PDBQT and vdwprm (course script) |
| `interface.py` | distance-based interface residues, for one chain pair or all of them |
| `energy.py` | interaction energy per interface and per residue |
| `forcefield.py` | parameter container used by `energy.py` |

```bash
# interface residues of every chain pair
python interface.py --pdbqt 2vgb_amberff.pdbqt --cutoff 6.0 --out interface

# interaction energy of one interface
python energy.py --vdw 2vgb_amberff.vdwprm --chains A B \
                 --cutoff 6.0 --vdw-cap 2.0 --out AB_cap2.0 2vgb_amberff.pdbqt
```

`energy.py` writes `<out>_summary.txt`, `_residues.csv` (per-residue contribution),
`_pairs.csv` (contacting residue pairs and interaction type), `_clashes.csv` (most repulsive
atom pairs) and the figures `_residues.png` and `_dist_vs_energy.png`.

**Note on `--vdw`.** Its default is the course file `data/vdwprm`, but every result in
`Results/Part_A/` was produced with the per-structure `2vgb_amberff.vdwprm`, which matches the
AMBER atom types in the PDBQT. Pass `--vdw` explicitly; the default will silently give
different numbers.

## Energy model

```
dG(A-B) = E_elec + E_vdw + dG_solv(A-B) - dG_solv(A) - dG_solv(B)
```

- **E_vdw**: Lennard-Jones, geometric combination rule.
- **E_elec**: Coulomb with the Mehler-Solmajer distance-dependent dielectric.
- **dG_solv**: sum of sigma_i × ASA_i over all atom types, ASA from NACCESS.

The model is rigid: the same conformation is used bound and unbound, so there is no
relaxation term. This is what makes the Part C mutant ddG so large for bulky substitutions.

## Which interfaces exist

From `interface_log.txt`, at a 6.0 Å cutoff:

| Pair | Residues | Status |
|---|---|---|
| A-B, C-D | 44 / 43 | real interface (the smaller one) |
| A-C, B-D | 84 / 87 | real interface (the larger one) |
| A-D, B-C | 1 / 1 | contact of Asp67 only, not an interface |

The tetramer is a dimer of dimers: only two distinct interfaces exist, so **A-B** and **A-C**
were analysed, with chain A as the reference.

## Results (vdW cap 2.0 kcal/mol, cutoff 6.0 Å)

| Interface | E_elec | E_vdw | dG_solv | **total** | Buried surface (Å²) |
|---|---|---|---|---|---|
| A-B | −18.22 | −149.59 | +73.39 | **−94.42** | 2998.9 |
| A-C | −135.10 | −291.50 | +50.68 | **−375.92** | 5851.4 |
| B-D | −136.80 | −301.47 | +40.09 | **−398.17** | 5679.1 |

A-C buries roughly twice the surface of A-B and is about four times stronger. The difference
is mostly electrostatic: A-B is almost entirely van der Waals (−18 elec against −150 vdW),
while A-C has a large polar component (−135 elec).

The residues the distance criterion selects carry **90-95%** of the total energy in every
case, which is the check that the 6.0 Å cutoff is reasonable. The elec share for A-B reads
107%, i.e. the non-interface residues contribute slightly favourably in the opposite
direction.

**B-D against A-C.** These are the same interface by symmetry, yet they differ by 22 kcal/mol
(−398.17 against −375.92), and their residue lists differ by a few residues (Cys360 and
Glu429 appear in B-D but not in A-C). The crystal structure is not perfectly symmetric, so
this gap is the practical precision of the method rather than a real energetic difference.
Any comparison of two variants closer than ~20 kcal/mol should be read with that in mind.

## Effect of the vdW cap

Atom pairs that nearly overlap in the crystal structure give enormous Lennard-Jones
repulsion. `--vdw-cap` limits the energy of a single atom pair. For A-B:

| Cap (kcal/mol) | E_vdw | dG(A-B) total |
|---|---|---|
| none | −108.53 | −53.36 |
| 5.0 | −131.10 | −75.93 |
| 2.0 | −149.59 | **−94.42** |
| 1.0 | −160.48 | −105.31 |

The total moves by 52 kcal/mol across that range, so the cap is a real choice and not a
detail. A-C behaves the same way over a wider span: −266.47 (no cap), −351.18 (5.0),
−375.92 (2.0), −397.68 (1.0), a spread of 131 kcal/mol. **2.0 was used everywhere**, in
Part C too. The clashes it absorbs are visible in the
`_clashes.csv` files: A:Arg442.NH2 – B:Arg442.NH2 at 2.38 Å for A-B, and A:Glu347.HG2 –
C:Ala423.HB1 at 1.46 Å for A-C, a hydrogen-hydrogen distance no real structure would hold.

## Files in `Results/Part_A/`

- `interface_*_contacts.csv`, `interface_log.txt` — residue lists for all six chain pairs
- `AB_cap2.0_*`, `AC_cap2.0_*`, `BD_cap2.0_*` — full output at the chosen cap
  (summary, per-residue CSV, pairs, clashes, two figures)
- `AB_cap{none,1.0,5.0}_summary.txt`, `AC_cap{none,1.0,5.0}_summary.txt` — the cap test above

## Conventions

- Energies in kcal/mol, distances in Å. Negative dG = favourable interaction.
- Interface cutoff 6.0 Å between heavy atoms; vdW cap 2.0 kcal/mol per atom pair.
- Chain A is the reference chain throughout.
