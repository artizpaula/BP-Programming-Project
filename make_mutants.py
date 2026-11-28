#!/usr/bin/env python3

"""Step 5b: build the mutant structures and the FoldX mutation files from variants_interface.csv.
Usage: python make_mutants.py --csv variants_interface.csv --pdb 2vgb_fixed.pdb --chains A B C D
"""

import argparse
import csv
import os

# One-letter -> three-letter amino-acid code (needed by check_structure)
ONE_TO_THREE = {'A': 'Ala', 'R': 'Arg', 'N': 'Asn', 'D': 'Asp', 'C': 'Cys',
                'Q': 'Gln', 'E': 'Glu', 'G': 'Gly', 'H': 'His', 'I': 'Ile',
                'L': 'Leu', 'K': 'Lys', 'M': 'Met', 'F': 'Phe', 'P': 'Pro',
                'S': 'Ser', 'T': 'Thr', 'W': 'Trp', 'Y': 'Tyr', 'V': 'Val'}

# 1. Command-line arguments
parser = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument('--csv', default='variants_interface.csv')
parser.add_argument('--pdb', default='2vgb_fixed.pdb')
parser.add_argument('--chains', nargs='+', default=list('ABCD'))
args = parser.parse_args()

# 2. Output folders
os.makedirs('mutants', exist_ok=True)
os.makedirs('foldx', exist_ok=True)

# FoldX mutation list: one line per variant
foldx_list_file = open('foldx/individual_list.txt', 'w')

# 3. One shell script (and one FoldX line) for each variant
variants_file = open(args.csv)
for variant in csv.DictReader(variants_file):
    wt_aa = variant['wt']
    position = variant['position']
    mut_aa = variant['mut']
    variant_name = f'{wt_aa}{position}{mut_aa}' # example: R337Q

    # biobb format, mutating the same residue in every chain -> A:Arg337Gln,B:Arg337Gln,..
    biobb_parts = []
    for chain in args.chains:
        biobb_parts.append(f'{chain}:{ONE_TO_THREE[wt_aa]}{position}{ONE_TO_THREE[mut_aa]}')
    biobb_mutation = ','.join(biobb_parts)

    # The chains written in the comment of the script
    chains_text = ' '.join(args.chains)

    # One shell script per variant: build the mutant, prepare it and compute its energies
    script_file = open(f'mutants/{variant_name}.sh', 'w')
    script_file.write(f'''#!/bin/sh

# Mutant {variant_name} in chains {chains_text}   (interface: {variant['interfaces']})
check_structure -i {args.pdb} -o mutants/{variant_name}.pdb --force_save mutateside --mut {biobb_mutation}
python prepare.py --pdb mutants/{variant_name}.pdb --out mutants/{variant_name}_fixed # hydrogens + charges, as for the wild type
# same commands/options as the wild type (Appendix of the report); repeat for the A-C pair
python3 energy.py --pdbqt mutants/{variant_name}_fixed.pdbqt --vdwprm $PRM --chains A B --asa naccess --naccess $NAC --vdw-cap 2.0 > mutants/{variant_name}_AB.txt
python3 energy.py --pdbqt mutants/{variant_name}_fixed.pdbqt --vdwprm $PRM --chains A C --asa naccess --naccess $NAC --vdw-cap 2.0 > mutants/{variant_name}_AC.txt
''')
    script_file.close()

    # FoldX format, e.g. RA337Q,RB337Q,RC337Q,RD337Q;
    foldx_parts = []
    for chain in args.chains:
        foldx_parts.append(f'{wt_aa}{chain}{position}{mut_aa}')
    foldx_list_file.write(','.join(foldx_parts) + ';\n')

variants_file.close()
foldx_list_file.close()

print('done: see mutants/ and foldx/individual_list.txt')
