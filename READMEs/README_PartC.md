# Part C: LPKR variants and FoldX

This part looks at how known disease variants of LPKR (UniProt P30613) change the interface energy of the 2VGB tetramer, and compares our energy model with FoldX.

## What it does

1. Takes the UniProt variants that fall on interface residues of A-B or A-C: 34 variants, all annotated as pathogenic (CNSHA2).
2. Builds each mutant in all four chains, prepares it with the same AMBER protocol as Parts A and B, and computes the interface energy for A-B and A-C with our code. ddG = dG(mutant) - dG(wild type); positive means the interface loses stability.
3. Runs FoldX on the same variants and compares the two methods.

## Scripts, in order

| Step | Script | Output |
|------|--------|--------|
| Variants on the interface (UniProt) | `get_variants.py` (reads the PDBQT) or `variants.py` (reads the Part A contact lists, `interface_AB_contacts.csv` / `interface_AC_contacts.csv`) | `variants_interface.csv` |
| Mutant structures and FoldX mutation list | `make_mutants_amber.py` | `mutants/*.sh`, `mutants/wt_check.sh`, `foldx/individual_list.txt` |
| Run every mutant (mutate, AMBER preparation, energies for A-B and A-C) | `run_all_amber.sh` | `mutants/<variant>_AB.txt`, `_AC.txt` |
| ddG of our method | `collect_all.py` or `collect_variants.py` | `table6_all.csv`, `table6_ours.csv` |
| Positions for the FoldX alanine scan | `make_scan_list.py` | `foldx/scan_positions.txt` |
| FoldX: RepairPDB, wild-type energies, PositionScan, BuildModel | `foldx_run.sh` | `foldx/out/` |
| FoldX ddG for the alanine scan and the variants | `run_foldx.py --prefix ala` and `--prefix var --runs 5` | `ala_foldx.csv`, `foldx_AB.csv`, `foldx_AC.csv`, `var_foldx.csv` |
| Alanine scan, ours against FoldX | `compare_foldx.py` | correlation plot |
| Final table of variants, ours against FoldX | `join_table6.py` | `table6_final.csv` (CLASH flag when our van der Waals change is above 10 kcal/mol) |

To start: `python make_mutants_amber.py --csv variants_interface.csv --pdb 2vgb_fixed.pdb --chains A B C D`, then `sh mutants/wt_check.sh` and `run_all_amber.sh`.

## Results

- Wild-type reference, run through the same protocol as the mutants: A-B -94.42 and A-C -375.92 kcal/mol. Every ddG is measured against these values.
- FoldX: the interaction term is ddG_complex - (ddG_chain1 + ddG_chain2), averaged over 5 BuildModel runs on the repaired structure. Each variant was run only at its own interface.
- Over the 34 variants, the two methods give Pearson r = 0.59 and Spearman rho = 0.38. The sign of ddG agrees in 25 (two near-zero values counted as agreeing).
- Our model gives much larger values than FoldX. For bulky substitutions such as N393K (+127.5 against +2.6) the energy comes from van der Waals overlaps, because the side chain is placed in the rigid structure without repacking. K348N (+39.0 against +3.5) is large because of the electrostatic term.
- Without the six variants above +35 kcal/mol in our model, the correlation falls to r = 0.22, so the agreement rests on a few large values.
- G358E and G458D are among the three most destabilising variants in both methods.

## Notes

- Our mutants are built in all four chains at once, since the tetramer is symmetric. The FoldX
  variant runs instead mutate only the two chains of the interface being measured (`LA73P,LC73P;`
  for A-C, `GA458D,GB458D;` for A-B): chains C and D do not contribute to an A-B interaction
  energy, so mutating them would change nothing. See `foldx/bm_AB/` and `foldx/bm_AC/`.
- Requirements: the code of Part A (`interface.py`, `energy.py`), `prepare_files_from_gromacs.py`, GROMACS (`gmx pdb2gmx`, amber99sb-ildn), `biobb_structure_checking`, NACCESS and the FoldX binary (`./foldx` and `rotabase.txt`).
- The alanine-scan comparison files (`ala_foldx.csv`, `foldx_AB.csv`, `foldx_AC.csv`, `scan_positions.txt`, `cmp_AB.png`, `cmp_AC.png`) were made with the earlier preparation (`prepare.py`), so they are not directly comparable with the variant results above.
