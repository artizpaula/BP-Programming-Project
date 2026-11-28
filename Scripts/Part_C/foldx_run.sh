#!/bin/sh
# Step FoldX: RepairPDB, AnalyseComplex (WT + mutants), AlaScan/PositionScan, BuildModel.
# Input: 2vgb_fixed.pdb = the structure after prepare.py WITHOUT hydrogens added by us is fine, FoldX rebuilds side chains.

# Stop the script as soon as any command fails
set -e

# Name of the structure file, without the .pdb extension
PDB=2vgb_fixed

# Make the working folder (foldx/out holds the results), go into it and copy the input structure there
mkdir -p foldx/out
cd foldx
cp ../$PDB.pdb .

# 1. Repair (needed once, minimises clashes / bad rotamers before any calculation)
./foldx --command=RepairPDB --pdb=$PDB.pdb
# -> creates ${PDB}_Repair.pdb

# 2. Interaction energy per interface, wild type
./foldx --command=AnalyseComplex --pdb=${PDB}_Repair.pdb --analyseComplexChains=A,B --output-dir=out --output-file=WT_AB
./foldx --command=AnalyseComplex --pdb=${PDB}_Repair.pdb --analyseComplexChains=A,C --output-dir=out --output-file=WT_AC

# 3. Computational Ala scan of the interface residues
./foldx --command=PositionScan --pdb=${PDB}_Repair.pdb --positions=$(cat scan_positions.txt) --output-dir=out
# Per-mutation ddG of binding = AnalyseComplex(mutant) - AnalyseComplex(WT), see step 4.

# 4. Variants: BuildModel makes the mutant (3 runs, averaged) + the WT reference
./foldx --command=BuildModel --pdb=${PDB}_Repair.pdb --mutant-file=individual_list.txt --numberOfRuns=3 --output-dir=out

# Binding energy change of each variant
NUMBER_OF_VARIANTS=$(wc -l < individual_list.txt)
for VARIANT_NUMBER in $(seq 1 $NUMBER_OF_VARIANTS); do
  # each interface is written as NAME:CHAINS, e.g. AB:A,B
  for INTERFACE in AB:A,B AC:A,C; do
    INTERFACE_NAME=${INTERFACE%%:*} # part before the ':'  (AB or AC)
    INTERFACE_CHAINS=${INTERFACE#*:} # part after the ':'   (A,B or A,C)

    # interaction energy of the mutant model
    ./foldx --command=AnalyseComplex --pdb=${PDB}_Repair_${VARIANT_NUMBER}_0.pdb    --analyseComplexChains=$INTERFACE_CHAINS --output-dir=out --output-file=mut${VARIANT_NUMBER}_${INTERFACE_NAME}
    
    # interaction energy of the wild-type reference model
    ./foldx --command=AnalyseComplex --pdb=WT_${PDB}_Repair_${VARIANT_NUMBER}_0.pdb --analyseComplexChains=$INTERFACE_CHAINS --output-dir=out --output-file=wt${VARIANT_NUMBER}_${INTERFACE_NAME}
  done
done

echo "ddG_bind = Interaction Energy(mut) - Interaction Energy(WT); read 'Interaction Energy' from out/Interaction_*_AC.fxout"