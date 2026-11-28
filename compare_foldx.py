#!/usr/bin/env python3
"""Question 6: compare our per-residue ddG (Ala scan) with FoldX.
Usage: python compare_foldx.py --ours ours_AC.csv --foldx foldx_AC.csv --label A-C --out cmp_AC.png
"""

import argparse
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg') # 'Agg' = draw to a file, no window needed
import matplotlib.pyplot as plt
from scipy.stats import pearsonr, spearmanr

def load_ddg(path):
    """Read a chain,resnum,ddg CSV and return {(chain, resnum): ddg}."""
    ddg_by_residue = {}
    csv_file = open(path)
    for row in csv.DictReader(csv_file):
        residue = (row['chain'], int(row['resnum']))
        ddg_by_residue[residue] = float(row['ddg'])
    csv_file.close()
    return ddg_by_residue

def get_ddg_value(residue_item):
    """Return the ddG of a (residue, ddg) pair (used for sorting)."""
    return residue_item[1]


def top_residues(ddg_by_residue, n_top=10):
    """Set of the n_top residues with the highest ddG."""
    # Sort from the highest ddG to the lowest
    ranked = sorted(ddg_by_residue.items(), key=get_ddg_value, reverse=True)
    top_set = set()
    for residue, ddg in ranked[:n_top]:
        top_set.add(residue)
    return top_set

# 1. Command-line arguments
parser = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument('--ours', required=True)
parser.add_argument('--foldx', required=True)
parser.add_argument('--label', default='interface')
parser.add_argument('--out', default='cmp.png')
parser.add_argument('--hot', type=float, default=2.0,
                    help='hot-spot threshold for each method (kcal/mol); FoldX values are usually smaller, use e.g. 1.0')
args = parser.parse_args()

# 2. Load both files
our_ddg = load_ddg(args.ours)
foldx_ddg = load_ddg(args.foldx)

# Only residues present in both files can be compared
common_residues = sorted(set(our_ddg) & set(foldx_ddg))

# Two lists of values in the same residue order
our_list = []
foldx_list = []
our_ddg_common = {}
foldx_ddg_common = {}
for residue in common_residues:
    our_list.append(our_ddg[residue])
    foldx_list.append(foldx_ddg[residue])
    our_ddg_common[residue] = our_ddg[residue]
    foldx_ddg_common[residue] = foldx_ddg[residue]
our_values = np.array(our_list)
foldx_values = np.array(foldx_list)

# 3. Statistics -> Pearson = linear correlation and Spearman = correlation of the rankings
pearson_r = pearsonr(our_values, foldx_values)[0]
spearman_rho = spearmanr(our_values, foldx_values)[0]

# How many of the 10 strongest residues are the same in both methods?
our_top = top_residues(our_ddg_common)
foldx_top = top_residues(foldx_ddg_common)
top_in_both = our_top & foldx_top

print(f'{args.label}: {len(common_residues)} common residues, Pearson r={pearson_r:.2f}, '
      f'Spearman rho={spearman_rho:.2f}, top-10 overlap={len(top_in_both)}/10')

top_labels = []
for chain, resnum in sorted(top_in_both):
    top_labels.append(f'{chain}:{resnum}')
print('top-10 in both:', ' '.join(top_labels))

# 4. Scatter plot: our ddG (x) vs FoldX ddG (y), one point per residue
fig, ax = plt.subplots(figsize=(4.5, 4.5))
ax.scatter(our_values, foldx_values, s=18, alpha=.7)

# Label only the extreme points (above the 90th percentile in either method)
our_90th_percentile = np.percentile(abs(our_values), 90)
foldx_90th_percentile = np.percentile(abs(foldx_values), 90)
for residue, our_value, foldx_value in zip(common_residues, our_values, foldx_values):
    if abs(our_value) > our_90th_percentile or abs(foldx_value) > foldx_90th_percentile:
        residue_number = residue[1]
        ax.annotate(f'{residue_number}', (our_value, foldx_value), fontsize=6)

# Grey lines at zero, axis names and title
ax.axhline(0, c='grey', lw=.5)
ax.axvline(0, c='grey', lw=.5)
ax.set_xlabel('Our Ala-scan ddG (kcal/mol)')
ax.set_ylabel('FoldX ddG (kcal/mol)')
ax.set_title(f'{args.label}: r={pearson_r:.2f}, rho={spearman_rho:.2f}')
fig.tight_layout()
fig.savefig(args.out, dpi=200)
