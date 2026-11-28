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
| 2 | Build mutants + FoldX mutation list | `make_mutants.py` | `mutants/*.sh`, `foldx/individual_list.txt` |
| 3 | Run each `mutants/<variant>.sh` (mutate, `prepare.py`, `energy.py` for A-B and A-C) | shell | `mutants/<variant>_AB.txt`, `_AC.txt` |
| 4 | ddG of our method per variant | `collect_variants.py` (or `collect_all.py` for all variants) | `table6_ours.csv` / `table6_all.csv` |
| 5 | Ala-scan positions for FoldX | `make_scan_list.py` | `foldx/scan_positions.txt` |
| 6 | FoldX: Repair, WT energies, PositionScan, BuildModel | `foldx_run.sh` | `foldx/out/` |
| 7 | FoldX ddG for Ala scan and variants (resumable) | `run_foldx.py --prefix ala` / `--prefix var --runs 3` | `ala_foldx.csv`, `foldx_AB.csv`, `foldx_AC.csv`, `var_foldx.csv` |
| 8 | Compare Ala scan: ours vs FoldX | `compare_foldx.py` | correlation plot (Pearson, Spearman, top-10 overlap) |
| 9 | Final variants table: ours vs FoldX | `join_table6.py` | `table6_final.csv` (CLASH flag if our vdW change > 10 kcal/mol) |

## Notes

- Sign convention: ddG = E(mutant) − E(WT); positive = the interface loses stability.
- Requirements: Person A's code (`interface.py`, `prepare.py`, `energy.py`), `biobb_structure_checking`, NACCESS and the FoldX binary (`./foldx` + `rotabase.txt`).
- Variants are mutated in all 4 chains at once (the tetramer is symmetric).
