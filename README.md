# Energy analysis of the LPKR tetramer interfaces (2VGB)

Project 2026–27: protein–protein interfaces and mutational analysis of human erythrocyte/liver pyruvate kinase (LPKR, UniProt P30613).

#### Alicia Mañas, Lídia Sánchez and Paula Artiz

## Objective

Evaluate how much each interface residue contributes to the stability of the LPKR tetramer, and how sequence variants change the interaction energy. The analysis uses an in-house energy model and compares its results with FoldX.

The interaction energy between two chains is calculated with a rigid model, in which the structure does not change between bound and unbound states:

```text
dG(A-B) = dG_elec + dG_vdw + dG_solv(A-B) - dG_solv(A) - dG_solv(B)
```

- **van der Waals:** Lennard-Jones potential.
- **Electrostatics:** Coulomb interaction with a distance-dependent dielectric.
- **Solvation:** estimated from solvent-accessible surface areas.

The interfaces analysed are **A–B** and **A–C** of the biological assembly. Chain A is used as the reference chain.

## Wild-type reference energies

The unmutated structure was processed using the same preparation protocol as the variants. The reference interaction energies are:

| Interface | dG (kcal/mol) |
|---|---:|
| A–B | −94.42 |
| A–C | −375.92 |

An independent wild-type check gave −94.418 kcal/mol for A–B and −375.923 kcal/mol for A–C, consistent with the reference values to within 0.003 kcal/mol.

All mutation-induced energy changes are measured relative to the corresponding wild-type interface:

```text
ddG = dG(mutant) - dG(WT)
```

## Status of the analysis

The project covers the main stages required to analyse protein–protein interfaces and their sequence variants:

| Analysis stage | Description |
|---|---|
| Structure preparation | Preparation of the biological assembly and identification of the interfaces. |
| Interface energetics | Calculation of total and residue-level interaction energies. |
| Residue contributions | Analysis of the energetic contributions and chemical properties of interface residues. |
| Variant analysis | Evaluation of the effects of 34 sequence variants relative to the wild-type structure. |
| Method comparison | Comparison of the in-house energy model with FoldX. |

## Our method vs FoldX

The comparison uses interface ΔΔG values for **34 variants**. FoldX results are averaged over five runs on the repaired structure.

The A–B comparison plot reports a correlation of **r = −0.94**. The accompanying report text gives **−0.95**; this discrepancy should be checked against the final plot.

The comparison highlights limitations of the rigid energy model. Large values from the in-house calculation are often dominated by van der Waals contributions because mutations are evaluated without structural relaxation or side-chain repacking. FoldX can repack side chains, so the two methods may differ substantially in magnitude.

Two variants stand out in both methods:

- **G458D** is the strongest A–B variant in both methods, with reported values of **+81.1** (in-house model) and **+25.7** (FoldX).
- **G358E** is the strongest FoldX A–C variant and the second strongest in the in-house model, with reported values of **+119.6** and **+18.7**, respectively.

These are the most consistent high-impact examples in the comparison. Large in-house values should be treated cautiously when they are driven mainly by steric effects in the rigid structure. For proline variants, the FoldX values shown in the analysis refer to `ddG_complex` rather than `ddG_interface`.

## Team and tasks

The project combines structure preparation, interface energy calculations, residue-level analysis, variant evaluation and comparison with FoldX. These activities form a shared workflow, with outputs from the structural and energetic analyses used as the basis for the variant analysis and final interpretation.

## Workflow

```text
2VGB structure
      |
      v
Structure preparation
      |
      v
Identification of A–B and A–C interfaces
      |
      v
Wild-type interaction energies
      |
      +-----------------------------+
      |                             |
      v                             v
Residue-level analysis        Variant analysis
      |                             |
      |                             v
      |                       FoldX calculations
      |                             |
      +--------------+--------------+
                     |
                     v
          Comparison and interpretation
```

## Requirements

The analysis uses computational tools for molecular structure preparation, energy calculations, solvent-accessible surface area estimation, plotting and variant analysis. The environment includes:

- Python 3 and scientific Python packages.
- Biopython for handling molecular structures.
- Structure-preparation and molecular-modelling tools.
- NACCESS for solvent-accessible surface areas.
- FoldX for comparative calculations.

## Conventions

- Energies and ΔΔG values are reported in kcal/mol.
- ΔΔG = E(mutant) − E(WT); positive values indicate a less favourable interface interaction.
- The A–B and A–C interfaces are analysed using chain A as the reference.
- The structure is treated as rigid in the in-house energy model; structural relaxation and side-chain repacking are not included.
- Large van der Waals contributions may reflect steric overlaps in the rigid structure and should not automatically be interpreted as realistic physical effects.
- FoldX results are averaged over five runs on the repaired structure.

## Repository layout

```text
Scripts/       Structure preparation, energy calculations and variant analysis
Results/       Interface energies, residue contributions, variant results, tables and figures
README.md      Main project overview
```

## Report questions

1. Which residues form the A–B and A–C interfaces?
2. How do the distance-based and energy-based definitions of the interfaces compare?
3. What are the energetic contributions of interface residues?
4. Which residues and chemical interactions are most relevant to interface stability?
5. How do sequence variants affect the interface interaction energies?
6. How do the in-house energy model and FoldX compare, and what are the limitations of each approach?
