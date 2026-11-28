#!/usr/bin/env python3

"""Print the FoldX PositionScan --positions string (Ala scan) for the interface residues of one chain.
Usage: python make_scan_list.py --interfaces interface_residues.txt --chain A > foldx/scan_positions.txt"""

import argparse

# Three-letter -> one-letter amino-acid code
THREE_TO_ONE = {'Ala': 'A', 'Arg': 'R', 'Asn': 'N', 'Asp': 'D', 'Cys': 'C',
                'Gln': 'Q', 'Glu': 'E', 'Gly': 'G', 'His': 'H', 'Ile': 'I',
                'Leu': 'L', 'Lys': 'K', 'Met': 'M', 'Phe': 'F', 'Pro': 'P',
                'Ser': 'S', 'Thr': 'T', 'Trp': 'W', 'Tyr': 'Y', 'Val': 'V'}

# 1. Command-line arguments
parser = argparse.ArgumentParser()
parser.add_argument('--interfaces', default='interface_residues.txt')
parser.add_argument('--chain', default='A')
args = parser.parse_args()

# 2. Read the interface residues -> aa_by_resnum: residue number -> one-letter code.
aa_by_resnum = {}

interfaces_file = open(args.interfaces)
for line in interfaces_file:
    # skip comments and lines without a residue list
    if line.startswith('#') or ':' not in line:
        continue
    # each line looks like "A-B: Arg337 Asp339 ...":
    residues_text = line.split(':', 1)[1]
    for residue_label in residues_text.split():
        # example: Arg337 -> three-letter name 'Arg' and residue number '337'
        residue_name = residue_label[:3]
        residue_number = int(residue_label[3:])
        # Ala is already alanine and Gly has no side chain, so they are not scanned
        if residue_name != 'Ala' and residue_name != 'Gly':
            aa_by_resnum[residue_number] = THREE_TO_ONE[residue_name]
interfaces_file.close()

# 3. Print the positions in order of residue number.
positions = []
for residue_number in sorted(aa_by_resnum):
    one_letter = aa_by_resnum[residue_number]
    positions.append(f'{one_letter}{args.chain}{residue_number}a')
print(','.join(positions))
