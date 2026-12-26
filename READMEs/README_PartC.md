# Part C: LPKR variants and FoldX (Step 5 + FoldX)

## Objectives

1. Find the natural variants of LPKR (UniProt P30613) and keep those that fall on the interface residues of the 2VGB tetramer (A-B and A-C).
2. Build the mutant structures and recalculate the interface ΔG with our own energy code (ddG = ΔG mutant − ΔG WT).
3. Run FoldX (RepairPDB, AnalyseComplex, PositionScan / BuildModel) on the wild type and on the mutants.
4. Compare our results with FoldX (report question 6).

## Workflow

| # | Step | Script | Output |
|---|------|--------|--------|
| 1 | Variants in the interfaces (UniProt) | `variants.py` (reads `interface_residues.txt`) or `get_variants.py` (reads the PDBQT) | `variants_interface.csv` |
| 2 | Build mutants + FoldX mutation list | `make_mutants_amber.py` | `mutants/*.sh`, `mutants/wt_check.sh`, `foldx/individual_list.txt` |
| 3 | Run every `mutants/<variant>.sh` (mutate, AMBER prep, `energy.py` for A-B and A-C) | `run_all_amber.sh` | `mutants/<variant>_AB.txt`, `_AC.txt` |
| 4 | ddG of our method per variant | `collect_all.py` (all variants) or `collect_amber.py` | `table6_all.csv`, `ddG_amber.csv` |
| 5 | Ala-scan positions for FoldX | `make_scan_list.py` | `foldx/scan_positions.txt` |
| 6 | FoldX: Repair, WT energies, PositionScan, BuildModel | `foldx_run.sh` | `foldx/out/` |
| 7 | FoldX ddG for Ala scan and variants (resumable) | `run_foldx.py --prefix ala` / `--prefix var --runs 5` | `ala_foldx.csv`, `foldx_AB.csv`, `foldx_AC.csv`, `var_foldx.csv` |
| 8 | Compare Ala scan: ours vs FoldX | `compare_foldx.py` | correlation plot (Pearson, Spearman, top-10 overlap) |
| 9 | Final variants table: ours vs FoldX | `join_table6.py` | `table6_final.csv` (CLASH flag if our vdW change > 10 kcal/mol) |

## Notes

- Sign convention: ddG = E(mutant) − E(WT); positive = the interface loses stability.
- Requirements: Person A's code (`interface.py`, `energy.py`), `prepare_files_from_gromacs.py`, GROMACS (`gmx pdb2gmx`, amber99sb-ildn), `biobb_structure_checking`, NACCESS and the FoldX binary (`./foldx` + `rotabase.txt`).
- Variants are mutated in all 4 chains at once (the tetramer is symmetric).

### State of the results (regenerated 2026-12-25)

The variant results were rerun with the **AMBER preparation of Parts A and B**
(`make_mutants_amber.py`: `gmx pdb2gmx` with amber99sb-ildn, then
`prepare_files_from_gromacs.py`), replacing the earlier `prepare.py` route, and now cover
**all 34 CNSHA2 variants** instead of the 9-variant interface subset. `WT_AB.txt` /
`WT_AC.txt` come from `mutants/wt_check.sh`, the wild type through the identical protocol,
so that ddG = dG(mutant) − dG(wt_check):

| Interface | WT interaction energy (kcal/mol) |
|---|---|
| A-B | −94.42 |
| A-C | −375.92 |

FoldX ddG of binding is now averaged over **5 BuildModel runs** on the repaired structure,
and `var_foldx.csv` also carries the per-chain terms (`ddG_complex`, `SD`, `ddG_chain1`,
`ddG_chain2`), so the interaction term is
ddG_interaction = ddG_complex − (ddG_chain1 + ddG_chain2).
Each variant was run only at its own interface, so the opposite `ddg_*` column is empty.

Agreement over the 34 variants: Pearson r = 0.59, Spearman rho = 0.39. Dropping the six
variants with our ddG > 35 kcal/mol (all vdW-dominated, see the CLASH flag) leaves
r = 0.22: the correlation is carried by the steric artifacts of the rigid model, not by
genuine agreement.

**Not regenerated:** the alanine scan outputs (`ala_foldx.csv`, `foldx_AB.csv`,
`foldx_AC.csv`, `scan_positions.txt`, `cmp_AB.png`, `cmp_AC.png`) still come from the older
`prepare.py` route and the old wild-type reference, and `alascan.py` is missing from the
project folder. They are not on the same footing as the variant results above and should
not be compared term by term with them.
