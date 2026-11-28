#!/usr/bin/env python3
"""
join_table6.py - table 6: our ddG vs FoldX ddG for the variants.
Run from ~/pc: python3 join_table6.py --ours table6_all.csv --foldx foldx/var_foldx.csv
"""
import argparse
import csv
def get_residue_number(row):
    """Residue number of a row: the digits inside the variant name (R337Q -> 337)."""
    digits = ""
    for character in row["variant"]:
        if character.isdigit():
            digits = digits + character
    return int(digits)

# 1. Command-line arguments
parser = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--ours", default="table6_all.csv")
parser.add_argument("--foldx", default="foldx/var_foldx.csv")
parser.add_argument("--out", default="table6_final.csv")
args = parser.parse_args()

# 2. Our results indexed by variant name, so each FoldX row can find its match
our_results = {}
ours_file = open(args.ours)
for row in csv.DictReader(ours_file):
    our_results[row["variant"]] = row
ours_file.close()

# 3. Join our rows with the FoldX rows
joined_rows = []
foldx_file = open(args.foldx)
for foldx_row in csv.DictReader(foldx_file):
    variant_name = foldx_row["variant"]
    our_row = our_results.get(variant_name)
    if our_row is None:
        print(f"WARNING: {variant_name} not in {args.ours}")
        continue
    # Use the columns of the interface where the variant is located
    if our_row["interface"] == "A-B":
        pair = "AB"
    else:
        pair = "AC"
    our_vdw = float(our_row[f"ddG_{pair}_vdw"])
    # a huge vdW change means atoms overlap in our rigid model (not a real effect)
    if our_vdw > 10:
        flag = "CLASH"
    else:
        flag = ""
    joined_row = dict(variant=variant_name,
                      interface=our_row["interface"],
                      category=our_row["category"],
                      ours_total=float(our_row[f"ddG_{pair}_total"]),
                      ours_elec=float(our_row[f"ddG_{pair}_elec"]),
                      ours_vdw=our_vdw,
                      ours_solv=float(our_row[f"ddG_{pair}_solv"]),
                      foldx=float(foldx_row[f"ddg_{pair}"]),
                      flag=flag)
    joined_rows.append(joined_row)
foldx_file.close()

# Sort by residue number (the digits inside the variant name, e.g. R337Q -> 337)
joined_rows.sort(key=get_residue_number)

# 4. CSV file generation
out_file = open(args.out, "w", newline="")
csv_writer = csv.DictWriter(out_file, fieldnames=list(joined_rows[0]))
csv_writer.writeheader()
csv_writer.writerows(joined_rows)
out_file.close()

# 5. Summary on terminal
print(f"{'variant':<8}{'iface':<6}{'ours':>8}{'elec':>8}{'vdw':>8}{'solv':>8}{'FoldX':>8}  flag")
for row in joined_rows:
    print(f"{row['variant']:<8}{row['interface']:<6}{row['ours_total']:8.1f}{row['ours_elec']:8.1f}"
          f"{row['ours_vdw']:8.1f}{row['ours_solv']:8.1f}{row['foldx']:8.1f}  {row['flag']}")
print(f"\nWrote {args.out}")
