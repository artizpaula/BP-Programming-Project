#!/usr/bin/env python3

"""Step 5b (AMBER version): build the mutant structures and the FoldX mutation files
from variants_interface.csv, and prepare/score every mutant with the AMBER pipeline
used in parts A and B (prepare_files_from_gromacs.py + energy.py).

Differences from make_mutants.py:
  - hydrogens + charges + atom types come from prepare_files_from_gromacs.py
    (AMBER99SB-ILDN), not from prepare.py
  - energies come from energy.py with the vdwprm written for each mutant
  - a wt_check.sh is written: the unmutated structure goes through exactly the same
    prepare step, so that ddG = dG(mutant) - dG(wt_check)

Usage: python make_mutants_amber.py --csv variants_interface.csv --pdb 2vgb/2vgb_fixed.pdb --chains A B C D
Then run: sh mutants/wt_check.sh; sh mutants/<variant>.sh
"""

import argparse
import csv
import os

ONE_TO_THREE = {'A': 'Ala', 'R': 'Arg', 'N': 'Asn', 'D': 'Asp', 'C': 'Cys',
                'Q': 'Gln', 'E': 'Glu', 'G': 'Gly', 'H': 'His', 'I': 'Ile',
                'L': 'Leu', 'K': 'Lys', 'M': 'Met', 'F': 'Phe', 'P': 'Pro',
                'S': 'Ser', 'T': 'Thr', 'W': 'Trp', 'Y': 'Tyr', 'V': 'Val'}

# The exact AMBER preparation of parts A and B (practical of 26 Nov), as recorded in
# the header of 2vgb/p2g.top and reproduced byte for byte on the wild type:
#   1. rename CA -> CH3 in the ACE/NME caps (Amber ff residue library)
#   2. gmx pdb2gmx, amber99sb-ildn + spce
#   3. gmx grompp -pp, to expand the #include directives (prepare_files_from_gromacs.py
#      does not accept preprocessing directives)
#   4. prepare_files_from_gromacs.py -> {out}.pdbqt + {out}.vdwprm
# {pdb} = input pdb, {out} = output prefix.
AMBER_PREPARE = (
    "sed 's/CA  ACE/CH3 ACE/; s/CA  NME/CH3 NME/' {pdb} > {out}_corrected.pdb && "
    "gmx -nobackup -nocopyright pdb2gmx -f {out}_corrected.pdb -o {out}.gro "
    "-p {out}.top -water spce -ff amber99sb-ildn -i {out}_posre.itp && "
    ": > {out}_empty.mdp && "
    "gmx -nobackup -nocopyright grompp -f {out}_empty.mdp -p {out}.top -c {out}.gro "
    "-pp {out}_pp.top -po {out}_mdout.mdp -o {out}.tpr -maxwarn 50 && "
    "python3 prepare_files_from_gromacs.py {out}_pp.top {out}.gro --output_prefix {out}"
)

parser = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument('--csv', default='variants_interface.csv')
parser.add_argument('--pdb', default='2vgb/2vgb_fixed.pdb')
parser.add_argument('--chains', nargs='+', default=list('ABCD'))
parser.add_argument('--analysis', default='energy.py',
                    help='the energy script of parts A and B (energy.py)')
args = parser.parse_args()

os.makedirs('mutants', exist_ok=True)
os.makedirs('foldx', exist_ok=True)


def energy_lines(name):
    """energy.py for the two interfaces (same options as parts A and B)"""
    lines = ''
    for pair in ('A B', 'A C'):
        tag = pair.replace(' ', '')
        lines += (f'python3 {args.analysis} --vdw mutants/{name}_amber.vdwprm '
                  f'--chains {pair} --cutoff 6.0 --vdw-cap 2.0 '
                  f'--out mutants/{name}_{tag} mutants/{name}_amber.pdbqt '
                  f'> mutants/{name}_{tag}.txt\n')
    return lines


# Wild-type reference: same prepare step, no mutation (the 'protocol control' of the report)
with open('mutants/wt_check.sh', 'w') as f:
    f.write('#!/bin/sh\n\n# Wild type through the same protocol as the mutants\n')
    f.write(AMBER_PREPARE.format(pdb=args.pdb, out='mutants/wt_check_amber') + '\n')
    f.write(energy_lines('wt_check'))

foldx_list_file = open('foldx/individual_list.txt', 'w')

variants_file = open(args.csv)
for variant in csv.DictReader(variants_file):
    wt_aa = variant['wt']
    # the UniProt export calls these columns 'pos' and 'interface'
    position = variant.get('position') or variant['pos']
    mut_aa = variant['mut']
    interfaces = variant.get('interfaces') or variant['interface']
    variant_name = f'{wt_aa}{position}{mut_aa}'

    # the export already carries the biobb mutation string; build it only if it does not
    biobb_mutation = variant.get('biobb') or ','.join(
        f'{c}:{ONE_TO_THREE[wt_aa]}{position}{ONE_TO_THREE[mut_aa]}' for c in args.chains)
    chains_text = ' '.join(args.chains)

    with open(f'mutants/{variant_name}.sh', 'w') as script_file:
        script_file.write(f'''#!/bin/sh

# Mutant {variant_name} in chains {chains_text}   (interface: {interfaces})
check_structure -i {args.pdb} -o mutants/{variant_name}.pdb --force_save mutateside --mut {biobb_mutation}
{AMBER_PREPARE.format(pdb=f'mutants/{variant_name}.pdb', out=f'mutants/{variant_name}_amber')}
''' + energy_lines(variant_name))

    foldx_line = variant.get('foldx') or (
        ','.join(f'{wt_aa}{c}{position}{mut_aa}' for c in args.chains) + ';')
    foldx_list_file.write(foldx_line.rstrip(';') + ';\n')

variants_file.close()
foldx_list_file.close()
print('done: see mutants/ (wt_check.sh first) and foldx/individual_list.txt')
