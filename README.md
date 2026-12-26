# Energy analysis of the LPKR tetramer interfaces (2VGB)

Project 2026-27: protein-protein interfaces and mutational analysis of human erythrocyte/liver pyruvate kinase (LPKR, UniProt P30613).

#### Alicia Mañas, Lídia Sánchez and Paula Artiz

## Objective

Evaluate how much each interface residue contributes to the stability of the LPKR tetramer, and how known sequence variants change the interaction energy. We use our own energy model and compare it with FoldX.

The interaction energy between two chains is calculated with a rigid model (the structure does not change between bound and unbound states):

```
dG(A-B) = dG_elec + dG_vdw + dG_solv(A-B) - dG_solv(A) - dG_solv(B)
```

- **vdW**: Lennard-Jones with combination rules.
- **Electrostatics**: Coulomb with the Mehler-Solmajer distance-dependent dielectric.
- **Solvation**: sum of sigma_i x ASA_i over all atom types (ASA from NACCESS).

Interfaces analysed: **A-B** and **A-C** of the biological assembly (chain A is used as the reference chain because of the symmetry).

## Wild-type reference energies

Every ddG in this repository is measured against these values, obtained by passing the
unmutated structure through the same preparation as the mutants (`mutants/wt_check.sh`):

| Interface | dG (kcal/mol) | Buried surface (Å²) | Interface residues |
|---|---|---|---|
| A-B | −94.42 | 2998.9 | 44 in A, 43 in B |
| A-C | −375.92 | 5851.4 | 84 in A, 87 in C |

Full breakdown in `Results/Part_C/WT_AB.txt` and `WT_AC.txt`.

## Status of each part

| Part | Scripts | Results | Notes |
|---|---|---|---|
| A — preparation and energy engine | complete | complete | `energy.py`, `interface.py`, per-interface and per-residue energies at four vdW caps |
| B — Ala scanning and figures | pending | pending | `alascan.py` and the Ala-scan results are still to be added by the author of Part B |
| C — variants and FoldX | complete | variants complete, Ala scan stale | 34 CNSHA2 variants rerun 2026-12-25 with the AMBER preparation |

**Part C, two different vintages.** The variant results (`WT_*.txt`, `variants_*.csv`,
`table6_*.csv`, `var_foldx.csv`) were regenerated on 2026-12-25 with the AMBER preparation
of Parts A and B and now cover all 34 variants. The FoldX alanine scan
(`ala_foldx.csv`, `foldx_AB.csv`, `foldx_AC.csv`, `scan_positions.txt`, `cmp_AB.png`,
`cmp_AC.png`) still comes from the earlier `prepare.py` route and the earlier wild-type
reference, so its numbers are **not** on the same footing and should not be compared term by
term with the variant tables. See `READMEs/README_PartC.md`.

## Our method vs FoldX (question 6)

Over the 34 variants: Pearson r = 0.59, Spearman rho = 0.39.

This agreement is carried by the steric artifacts of the rigid model. Six variants (N393K,
G358E, G458D, V320L, K348N, I342F) have ddG > 35 kcal/mol, almost entirely in the vdW term,
because the side chain is substituted into the rigid crystal structure with no repacking;
FoldX repacks with its rotamer library and these collapse to 0.4–18.7. Excluding them,
r = 0.22. The `CLASH` flag in `table6_final.csv` marks them.

The two methods also disagree in the opposite direction on charged interactions: at the
Lys348–Glu427 salt bridge our unscreened Coulomb term gives +39.0 (K348N) and +21.2 (E427A)
where FoldX gives +3.5 and −2.3. Both methods flag the site; they disagree on magnitude.

## Team and tasks

### Person A: Preparation and energy engine (Steps 1 and 2)
- Download 2VGB, inspect the biological assembly and identify the interfaces.
- Remove heteroatoms and run `biobb_structure_checking` to obtain the PDBQT (hydrogens, CMIP charges, side chains).
- Choose the distance cut-off in PyMOL (+1-2 Å) and write the interface residue script.
- Write `energy.py` (vdW, Mehler-Solmajer electrostatics, NACCESS solvation, total dG).
- Per-residue energies; check that the interface holds most of the energy; plots, table and classification of interactions.
- **Delivers to B and C:** the PDBQT, the list of interface residues and `energy.py` with a clear API.

### Person B: Ala-scanning and figures (Steps 3 and 4)
- Write `alascan.py` (removes side-chain atoms beyond CB and recomputes dG with A's functions).
- Plot ddG per residue, highlight the most relevant ones and discuss them by amino-acid type.
- Compare Ala scanning with the direct interaction energies (question 4).
- PyMOL figures of the interface with key residues and interactions.
- Compare the distance-based and the energy-based interface (question 2).

### Person C: Variants and FoldX (Step 5 + FoldX)
- Find LPKR natural variants (UniProt / PMut) and keep those that fall in the interfaces.
- Build the mutants and recalculate dG with A's code (ddG = dG mutant - dG WT).
- Run FoldX (RepairPDB, AnalyseComplex, PositionScan / BuildModel) on the wild type and the mutants.
- Compare our results with FoldX (question 6).

## Workflow

```
2VGB --> clean + prepare (A) --> 2vgb_fixed.pdb / .pdbqt
                                   |
              interface residues (A) --> interface_*_contacts.csv
                                   |
              energy.py (A): dG per interface and per residue
               /                  |                        \
   alascan.py (B)        variants (C)                  FoldX (C)
   Ala-scan ddG          get_variants.py               foldx_run.sh
                         make_mutants_amber.py         make_scan_list.py
                         run_all_amber.sh -> energy.py run_foldx.py
                         collect_all.py
               \                  |                        /
                  compare_foldx.py  +  join_table6.py  -->  tables and plots
```

### Part C scripts, in order

| # | Script | Output |
|---|--------|--------|
| 1 | `get_variants.py` (or `variants.py`) | `variants_interface.csv`, `variants_all.csv` |
| 2 | `make_mutants_amber.py` | `mutants/*.sh`, `mutants/wt_check.sh`, `foldx/individual_list.txt` |
| 3 | `run_all_amber.sh` (runs every `mutants/<variant>.sh`) | `mutants/<variant>_AB.txt`, `_AC.txt` |
| 4 | `collect_all.py` (or `collect_variants.py`, `collect_amber.py`) | `table6_all.csv` / `table6_ours.csv` |
| 5 | `make_scan_list.py` | `foldx/scan_positions.txt` |
| 6 | `foldx_run.sh` | `foldx/out/` |
| 7 | `run_foldx.py --prefix ala` / `--prefix var --runs 5` | `ala_foldx.csv`, `foldx_AB.csv`, `foldx_AC.csv`, `var_foldx.csv` |
| 8 | `compare_foldx.py` | Ala-scan comparison plot |
| 9 | `join_table6.py` | `table6_final.csv` |

Step 2 replaces the earlier `make_mutants.py`: mutants are prepared with
`gmx pdb2gmx` (amber99sb-ildn) plus `prepare_files_from_gromacs.py`, the same route as
Parts A and B, instead of `prepare.py`.

## Requirements

- Python 3 with numpy, scipy, matplotlib and Biopython
- `biobb_structure_checking` (conda: `conda install -c bioconda biobb_structure_checking`)
- GROMACS (`gmx pdb2gmx`, `gmx grompp`) with the amber99sb-ildn force field, for the mutant preparation
- NACCESS (surface areas)
- Force-field parameters and helper scripts from the course repository (https://github.com/jlgelpi/BioPhysics/tree/master/Energy_analysis_project)
- FoldX 5 (academic licence, https://foldxsuite.crg.eu): `foldx` binary and `rotabase.txt`. They are not included in this repository.
- Structure files (`2vgb_fixed.pdb`, `2vgb_amberff.pdbqt`, `2vgb_amberff.vdwprm`) are not
  included either: 2VGB comes from the PDB and the prepared files are regenerated with the
  commands in `READMEs/README_PartA.md`.

## Conventions

- Energies in kcal/mol. ddG = E(mutant) - E(WT); positive = the interface loses stability.
- Our mutants are built in all 4 chains at once (symmetric tetramer). The FoldX variant runs
  mutate only the 2 chains of the interface being measured, which gives the same interaction
  energy because the other two chains do not take part in it.
- In `table6_final.csv`, the flag `CLASH` marks variants where our vdW term changes by more than 10 kcal/mol (atom overlap in the rigid model, not a real effect).
- FoldX ddG of binding is averaged over 5 BuildModel runs on the repaired structure, and is
  ddG_complex − (ddG_chain1 + ddG_chain2). Each variant was run only at its own interface, so
  the opposite `ddg_*` column of `var_foldx.csv` is empty.
- `variants_all.csv` and `variants_interface.csv` are currently identical, as are
  `table6_all.csv` and `table6_ours.csv`: all 34 variants sit at an interface, so the
  earlier interface subset no longer exists. Both names are kept because different scripts
  read each.

## Repository layout

```
READMEs/            one README per part
Scripts/Part_A/     energy.py, forcefield.py, interface.py, prepare_files_from_gromacs.py
Scripts/Part_B/     alascan.py (pending)
Scripts/Part_C/     variants, mutant building, FoldX and table scripts
Results/Part_A/     per-interface and per-residue energies, contact lists, figures
Results/Part_B/     Ala-scan ddG tables and figures (pending)
Results/Part_C/     variant tables, FoldX tables, wild-type references, comparison plots
README.md
```

## Report questions

1. Which residues form the interfaces?
2. Distance criterion vs energy criterion (B).
3. Energies of the interface residues (A).
4. Ala scanning vs direct interaction energies (B).
5. Specific interactions relevant to the stability (A, B).
6. Direct analysis vs FoldX (C).
