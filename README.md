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

## Team and tasks

### Person A: Preparation and energy engine (Steps 1 and 2)
- Download 2VGB, inspect the biological assembly and identify the interfaces.
- Remove heteroatoms and run `biobb_structure_checking` to obtain the PDBQT (hydrogens, CMIP charges, side chains).
- Choose the distance cut-off in PyMOL (+1-2 Å) and write the interface residue script.
- Write `energy.py` (vdW, Mehler-Solmajer electrostatics, NACCESS solvation, total dG).
- Per-residue energies; check that the interface holds most of the energy; plots, table and classification of interactions.
- Optional: energy-based interface definition and PBSA.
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
              interface residues (A) --> interface_residues.txt
                                   |
              energy.py (A): dG per interface and per residue
               /                  |                        \
   alascan.py (B)        variants (C)                  FoldX (C)
   Ala-scan ddG          variants.py                   foldx_run.sh
                         make_mutants.py               make_scan_list.py
                         mutants/*.sh -> energy.py     run_foldx.py
                         collect_variants.py
               \                  |                        /
                  compare_foldx.py  +  join_table6.py  -->  tables and plots
```

### Part C scripts, in order

| # | Script | Output |
|---|--------|--------|
| 1 | `variants.py` (or `get_variants.py`) | `variants_interface.csv` |
| 2 | `make_mutants.py` | `mutants/*.sh`, `foldx/individual_list.txt` |
| 3 | run each `mutants/<variant>.sh` | `mutants/<variant>_AB.txt`, `_AC.txt` |
| 4 | `collect_variants.py` (or `collect_all.py`) | `table6_ours.csv` / `table6_all.csv` |
| 5 | `make_scan_list.py` | `foldx/scan_positions.txt` |
| 6 | `foldx_run.sh` | `foldx/out/` |
| 7 | `run_foldx.py --prefix ala` / `--prefix var --runs 3` | `ala_foldx.csv`, `foldx_AB.csv`, `foldx_AC.csv`, `var_foldx.csv` |
| 8 | `compare_foldx.py` | Ala-scan comparison plot |
| 9 | `join_table6.py` | `table6_final.csv` |

## Requirements

- Python 3 with numpy, scipy, matplotlib and Biopython
- `biobb_structure_checking` (conda: `conda install -c bioconda biobb_structure_checking`)
- NACCESS (surface areas)
- Force-field parameters and helper scripts from the course repository (https://github.com/jlgelpi/BioPhysics/tree/master/Energy_analysis_project)
- FoldX 5 (academic licence, https://foldxsuite.crg.eu): `foldx` binary and `rotabase.txt`. They are not included in this repository.

## Conventions

- Energies in kcal/mol. ddG = E(mutant) - E(WT); positive = the interface loses stability.
- Variants are mutated in all 4 chains at once (symmetric tetramer).
- In `table6_final.csv`, the flag `CLASH` marks variants where our vdW term changes by more than 10 kcal/mol (atom overlap in the rigid model, not a real effect).

## Repository layout

```
scripts/    all .py and .sh files
data/       variants_interface.csv, interface_residues.txt, FoldX mutation lists
results/    result tables (CSV) and final figures (PNG)
README.md
```

## Report questions

1. Which residues form the interfaces?
2. Distance criterion vs energy criterion (B).
3. Energies of the interface residues (A).
4. Ala scanning vs direct interaction energies (B).
5. Specific interactions relevant to the stability (A, B).
6. Direct analysis vs FoldX (C).
