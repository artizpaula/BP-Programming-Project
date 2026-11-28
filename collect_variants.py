#!/usr/bin/env python3
"""Table 6: ddG = dG(mutant) - dG(WT) per variant and interface (kcal/mol).
Positive = the interface loses stability. Uses the 'All residues' column."""

import csv
import os
import re

"""
Pattern for the lines of the energy.py output that we need.
Group 1 = name of the energy term, group 2 = its value (a decimal number).
Example lines:
E_elec -12.34
dG(A-B) total -5.67
"""
energy_line_pattern = re.compile(r'^(E_elec|E_vdw|dG_solv|dG\(.*?\) total)\s+(-?\d+\.\d+)') # regex for energy terms

def read_energy_file(path):
    """Read one energy.py output file and return a dictionary {term: value}."""
    energies = {}
    energy_file = open(path)
    for line in energy_file:
        match = energy_line_pattern.match(line)
        if match:
            term_name = match.group(1)
            value = float(match.group(2))
            # The total line is called e.g. "dG(A-B) total"; we store it simply as 'total'
            if term_name.startswith('dG('):
                term_name = 'total'
            energies[term_name] = value
    energy_file.close()
    return energies

def get_position(variant_item):
    """Return the residue position (as a number) of a (variant_name, info) pair."""
    info = variant_item[1]
    return int(info['position'])

# 1. Wild-type energies of each interface (A-B and A-C) -> they are the reference for every ddG.
wt_energies = {}
for pair in ('AB', 'AC'):
    wt_energies[pair] = read_energy_file(f'WT_{pair}.txt')

# 2. Variant information from the CSV, indexed by variant name -> example: R337Q
variants_info = {}
variants_file = open('variants_interface.csv') # variants interface read
for row in csv.DictReader(variants_file):
    variant_name = row['wt'] + row['position'] + row['mut']
    variants_info[variant_name] = row
variants_file.close()

# Name used in the output columns -> name of the term in the energy files
energy_terms = {'elec': 'E_elec', 'vdw': 'E_vdw', 'solv': 'dG_solv', 'total': 'total'}

# 3. Compute the ddG of every variant, ordered by residue position
table_rows = []
sorted_variants = sorted(variants_info.items(), key=get_position)

for variant_name, info in sorted_variants:
    # Start the row with the 3 descriptive columns
    table_row = {}
    table_row['variant'] = variant_name
    table_row['interface'] = info['interfaces']
    table_row['category'] = info['category']
    for pair in ('AB', 'AC'):
        mutant_file = f'mutants/{variant_name}_{pair}.txt'
        if not os.path.exists(mutant_file):
            # this variant was not calculated for this interface
            continue
        mutant_energies = read_energy_file(mutant_file)
        # ddG of each term = mutant energy - wild-type energy
        for term_name, energy_key in energy_terms.items():
            ddg = mutant_energies[energy_key] - wt_energies[pair][energy_key]
            table_row[f'ddG_{pair}_{term_name}'] = round(ddg, 2)
    table_rows.append(table_row)

# 4. Column order
# First the 3 descriptive columns (in alphabetical order: category, interface, variant),
# then the ddG columns in alphabetical order.
descriptive_columns = ['category', 'interface', 'variant']
all_columns = set()
for table_row in table_rows:
    for column in table_row:
        all_columns.add(column)

ddg_columns = []
for column in all_columns:
    if column not in descriptive_columns:
        ddg_columns.append(column)
ddg_columns.sort()

column_names = descriptive_columns + ddg_columns

# 5. CSV file generation
out_file = open('table6_ours.csv', 'w', newline='')
csv_writer = csv.DictWriter(out_file, fieldnames=column_names)
csv_writer.writeheader()
csv_writer.writerows(table_rows)
out_file.close()

# 6. Summary on terminal
for table_row in table_rows:
    print(table_row['variant'], table_row['interface'],
          'AB:', table_row.get('ddG_AB_total'), 'AC:', table_row.get('ddG_AC_total'))
