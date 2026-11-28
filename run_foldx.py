#!/usr/bin/env python3

"""
run_foldx.py - FoldX binding ddG for a list of mutations (Ala scan or variants).
Examples: python3 run_foldx.py --mutfile ala_list.txt --prefix ala --runs 1 --only 1   # test
  python3 run_foldx.py --mutfile ala_list.txt --prefix ala --runs 1
  python3 run_foldx.py --mutfile individual_list.txt --prefix var --runs 3
"""

import argparse
import csv
import glob
import os
import re
import statistics
import subprocess
import time

REPAIRED_PDB_NAME = "2vgb_fixed_Repair" # structure after RepairPDB (no .pdb)
CHAIN_PAIRS = {"AB": "A,B", "AC": "A,C"} # interface name -> chains for AnalyseComplex

def run_foldx(*foldx_args):
    """Run ./foldx with the given options, sending its output to foldx.log."""
    log_file = open("foldx.log", "a")
    command = ["./foldx"] + list(foldx_args)
    subprocess.run(command, check=True, stdout=log_file, stderr=log_file)
    log_file.close()

def interaction_energy(pdb_file, chains):
    """Interaction energy (kcal/mol) between the given chains in one PDB file."""
    # Remove old Interaction files so the one left afterwards is the new one
    for old_file in glob.glob("out/Interaction_*.fxout"):
        os.remove(old_file)
    run_foldx("--command=AnalyseComplex", f"--pdb={pdb_file}", "--pdb-dir=out",
              f"--analyseComplexChains={chains}", "--output-dir=out")
    interaction_files = glob.glob("out/Interaction_*.fxout")
    if not interaction_files:
        raise SystemExit(f"No Interaction_*.fxout for {pdb_file}. "
                         "Check foldx.log and 'ls out'.")
    result_file = open(interaction_files[0])
    lines = result_file.read().splitlines()
    result_file.close()

    # The output is a tab-separated table: find the header line
    for line_index in range(len(lines)):
        header_cells = []
        for cell in lines[line_index].split("\t"):
            header_cells.append(cell.strip())
        if "Interaction Energy" in header_cells:
            energy_column = header_cells.index("Interaction Energy")
            value_line = lines[line_index + 1]
            return float(value_line.split("\t")[energy_column])
    raise SystemExit(f"'Interaction Energy' column not found in {interaction_files[0]}")


def find_models(mutation_number=1):
    """Names of the mutant models and of the wild-type reference models made by BuildModel."""
    mutant_models = []
    wt_models = []
    for filename in sorted(os.listdir("out")):
        if re.fullmatch(rf"{REPAIRED_PDB_NAME}_{mutation_number}(_\d+)?\.pdb", filename):
            mutant_models.append(filename)
        elif re.fullmatch(rf"WT_{REPAIRED_PDB_NAME}_{mutation_number}(_\d+)?\.pdb", filename):
            wt_models.append(filename)
    return mutant_models, wt_models

def clean_models():
    """Delete the model PDB files so they do not pile up between mutations."""
    mutant_files = glob.glob(f"out/{REPAIRED_PDB_NAME}_*.pdb")
    wt_files = glob.glob(f"out/WT_{REPAIRED_PDB_NAME}_*.pdb")
    for filename in mutant_files + wt_files:
        os.remove(filename)

def average_interaction_energy(model_files, chains):
    """Average interaction energy over several model files."""
    energies = []
    for model_file in model_files:
        energies.append(interaction_energy(model_file, chains))
    return statistics.mean(energies)

def main():
    # 1. Command-line arguments
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--mutfile", required=True)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--runs", type=int, default=1)
    parser.add_argument("--only", type=int, help="only mutation line N (test)")
    args = parser.parse_args()

    os.makedirs("out", exist_ok=True)

    # Read the mutation lines (ignore empty lines)
    mutation_lines = []
    mutfile = open(args.mutfile)
    for line in mutfile:
        if line.strip():
            mutation_lines.append(line.strip())
    mutfile.close()

    output_csv = f"{args.prefix}_foldx.csv"
    csv_columns = ["n", "variant", "chain", "resnum", "ddg_AB", "ddg_AC"]

    # 2. If the script was stopped before, skip the mutations already in the CSV
    already_done = set()
    if os.path.exists(output_csv):
        old_file = open(output_csv)
        for row in csv.DictReader(old_file):
            already_done.add(int(row["n"]))
        old_file.close()
    else:
        new_file = open(output_csv, "w", newline="")
        csv.writer(new_file).writerow(csv_columns)
        new_file.close()

    # 3. Run FoldX for every mutation line
    line_number = 0
    for mutation_line in mutation_lines:
        line_number += 1

        if line_number in already_done:
            continue
        if args.only and line_number != args.only:
            continue

        start_time = time.time()

        # Chains are mutated together, so the first mutation of the line is enough to name the variant
        first_mutation = mutation_line.rstrip(";").split(",")[0]
        match = re.fullmatch(r"([A-Z])([A-Z])(\d+)([A-Z])", first_mutation)#example: RA337Q
        if not match:
            raise SystemExit(f"Cannot parse mutation line {line_number}: {mutation_line}")
        wt_aa, chain, resnum, new_aa = match.groups()
        variant = f"{wt_aa}{resnum}{new_aa}"

        # Build the mutant and the WT reference with FoldX (one mutation per run)
        clean_models()
        mutation_file = open("mut_tmp.txt", "w")
        mutation_file.write(mutation_line + "\n")
        mutation_file.close()

        run_foldx("--command=BuildModel", f"--pdb={REPAIRED_PDB_NAME}.pdb",
                  "--mutant-file=mut_tmp.txt", f"--numberOfRuns={args.runs}",
                  "--output-dir=out")

        mutant_models, wt_models = find_models(1)
        if not mutant_models or not wt_models:
            raise SystemExit(f"No models found in out/ for line {line_number}. "
                             "Check foldx.log and 'ls out'.")

        # ddG of binding = interaction energy of the mutant - that of the WT
        ddg_by_pair = {}
        for pair_name, chains in CHAIN_PAIRS.items():
            energy_mutant = average_interaction_energy(mutant_models, chains)
            energy_wt = average_interaction_energy(wt_models, chains)
            ddg_by_pair[pair_name] = energy_mutant - energy_wt
        clean_models()

        # Add the result to the CSV
        results_file = open(output_csv, "a", newline="")
        csv.writer(results_file).writerow([line_number, variant, chain, resnum,
                                           f"{ddg_by_pair['AB']:.3f}", f"{ddg_by_pair['AC']:.3f}"])
        results_file.close()

        elapsed_seconds = time.time() - start_time
        print(f"[{line_number}/{len(mutation_lines)}] {variant:<8} ddg AB={ddg_by_pair['AB']:7.2f}  "
              f"AC={ddg_by_pair['AC']:7.2f}  ({elapsed_seconds:.0f} s)", flush=True)

    # 4. For the Ala scan, also write one file per interface
    if args.prefix == "ala":
        results_file = open(output_csv)
        result_rows = list(csv.DictReader(results_file))
        results_file.close()

        for pair_name in CHAIN_PAIRS:
            out_file = open(f"foldx_{pair_name}.csv", "w", newline="")
            csv_writer = csv.writer(out_file)
            csv_writer.writerow(["chain", "resnum", "ddg"])
            for row in result_rows:
                csv_writer.writerow([row["chain"], row["resnum"], row[f"ddg_{pair_name}"]])
            out_file.close()
        print("Wrote foldx_AB.csv and foldx_AC.csv")


if __name__ == "__main__":
    main()
