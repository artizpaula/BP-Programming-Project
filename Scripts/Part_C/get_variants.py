#!/usr/bin/env python3
"""
Step 5 (part 1): UniProt natural variants of LPKR that fall in the interfaces of the 2VGB tetramer.
Usage: python get_variants.py --pdbqt 2vgb_fixed.pdbqt --pairs A:B A:C \
                         --cutoff 6.0 --out variants_interface
  python get_variants.py --json P30613.json ... # offline: local UniProt JSON
"""

import argparse
import csv
import json
import urllib.request

import interface as interface_utils # interface.py of the project

# One-letter -> three-letter amino-acid code (A -> Ala)
ONE_TO_THREE = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys",
                "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His", "I": "Ile",
                "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro",
                "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val"}

# Three-letter (upper case) -> one-letter code (ALA -> A).
THREE_TO_ONE = {}
for one_letter, three_letter in ONE_TO_THREE.items():
    THREE_TO_ONE[three_letter.upper()] = one_letter
# Histidine can have different names depending on its protonation state
THREE_TO_ONE["HIE"] = "H"
THREE_TO_ONE["HID"] = "H"
THREE_TO_ONE["HIP"] = "H"

TETRAMER_CHAINS = "ABCD"

def fetch_uniprot(accession):
    """Download the UniProt entry (JSON format) for one accession."""
    url = f"https://rest.uniprot.org/uniprotkb/{accession}.json"
    with urllib.request.urlopen(url, timeout=60) as response:
        return json.load(response)

def natural_variants(uniprot_data):
    """Return a list of (position, wt, mutant, id, description) for single substitutions."""
    variants = []
    for feature in uniprot_data.get("features", []):
        # We only want the features of type "Natural variant"
        if feature.get("type") != "Natural variant":
            continue
        location = feature["location"]
        start = location["start"]["value"]
        end = location["end"]["value"]
        alt_sequence = feature.get("alternativeSequence", {})
        wt_residue = alt_sequence.get("originalSequence", "")
        mutant_residues = alt_sequence.get("alternativeSequences", [])
        # Keep only changes of exactly one residue into exactly one other residue
        if start != end:
            continue
        if len(wt_residue) != 1:
            continue
        if len(mutant_residues) != 1:
            continue
        if len(mutant_residues[0]) != 1:
            continue
        variant_id = feature.get("featureId", "")
        description = feature.get("description", "")
        variants.append((start, wt_residue, mutant_residues[0], variant_id, description))
    return variants


def interface_positions(pdbqt_file, chain_pairs, cutoff):
    """Return {resnum: 'AB'|'AC'|'AB+AC'} using chain A (first chain of each pair)."""
    atoms = interface_utils.load_pdbqt(pdbqt_file)
    # For every residue number we keep a set with the names of its interfaces
    pair_names_of_position = {}
    for chain1, chain2 in chain_pairs:
        # residues of chain1 that are closer than the cutoff to chain2
        residues_chain1, _, _ = interface_utils.interface_residues(atoms, chain1, chain2, cutoff)
        for chain, resnum, insertion_code, resname in residues_chain1:
            # a residue can belong to more than one interface, so we keep a set of pair names
            if resnum not in pair_names_of_position:
                pair_names_of_position[resnum] = set()
            pair_names_of_position[resnum].add(chain1 + chain2)
    # Join the pair names of each position into one text, e.g. "AB+AC"
    interface_of_position = {}
    for resnum, pair_names in pair_names_of_position.items():
        interface_of_position[resnum] = "+".join(sorted(pair_names))
    return interface_of_position

def get_row_position(row):
    """Position of one output row (used to sort the rows)."""
    return row["pos"]

def main():
    # 1. Command-line arguments
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pdbqt", required=True)
    parser.add_argument("--pairs", nargs="+", default=["A:B", "A:C"],
                        help="chain pairs, e.g. A:B A:C")
    parser.add_argument("--cutoff", type=float, default=6.0)
    parser.add_argument("--uniprot", default="P30613")
    parser.add_argument("--json", help="local UniProt JSON (skip the download)")
    parser.add_argument("--out", default="variants_interface")
    args = parser.parse_args()

    # 2. Interface residues and UniProt data
    chain_pairs = []
    for pair_text in args.pairs:
        chain_pairs.append(tuple(pair_text.split(":")))
    interface_of_position = interface_positions(args.pdbqt, chain_pairs, args.cutoff)
    if args.json:
        json_file = open(args.json)
        uniprot_data = json.load(json_file)
        json_file.close()
    else:
        uniprot_data = fetch_uniprot(args.uniprot)

    # 3. Wild-type residue at each position of chain A, to check the numbering
    atoms = interface_utils.load_pdbqt(args.pdbqt)
    chain_a = atoms[atoms.chain == "A"]
    pdb_sequence = {}
    for resnum, resname in zip(chain_a.resnum, chain_a.resname):
        pdb_sequence[int(resnum)] = THREE_TO_ONE.get(resname.upper(), "?")

    # 4. Go through the variants and keep those in an interface
    rows = []
    n_variants_total = 0
    n_numbering_mismatch = 0
    for position, wt_residue, mutant_residue, variant_id, description in natural_variants(uniprot_data):
        n_variants_total += 1
        if position not in interface_of_position:
            continue # variant is not in an interface
        # UniProt and the PDB must agree on which residue is at this position
        if pdb_sequence.get(position) != wt_residue:
            n_numbering_mismatch += 1
            print(f"WARNING: {wt_residue}{position}{mutant_residue}: PDB has {pdb_sequence.get(position)} at {position}")
            continue
        # mutation strings for the two programs, applied to the 4 chains at once
        biobb_parts = []
        foldx_parts = []
        for chain in TETRAMER_CHAINS:
            biobb_parts.append(f"{chain}:{ONE_TO_THREE[wt_residue]}{position}{ONE_TO_THREE[mutant_residue]}")
            foldx_parts.append(f"{wt_residue}{chain}{position}{mutant_residue}")
        biobb_mutation = ",".join(biobb_parts)
        foldx_mutation = ",".join(foldx_parts) + ";"
        row = dict(pos=position, wt=wt_residue, mut=mutant_residue,
                   interface=interface_of_position[position],
                   uniprot_id=variant_id, description=description,
                   biobb=biobb_mutation, foldx=foldx_mutation)
        rows.append(row)

    # Sort the rows by residue position
    rows.sort(key=get_row_position)

    # 5. CSV file generation
    if rows:
        column_names = list(rows[0])
    else:
        column_names = ["pos"]

    out_file = open(f"{args.out}.csv", "w", newline="")
    csv_writer = csv.DictWriter(out_file, fieldnames=column_names)
    csv_writer.writeheader()
    csv_writer.writerows(rows)
    out_file.close()

    # 6. Summary on screen
    print(f"{n_variants_total} single-substitution variants in UniProt {args.uniprot}; "
          f"{len(rows)} fall on interface residues "
          f"({n_numbering_mismatch} skipped: numbering mismatch)")
    for row in rows:
        print(f"  {row['wt']}{row['pos']}{row['mut']:<2} {row['interface']:<6} "
              f"{row['uniprot_id']:<11} {row['description'][:70]}")
    print(f"Wrote {args.out}.csv")


if __name__ == "__main__":
    main()

"""
Output:
102 single-substitution variants in UniProt P30613; 34 fall on interface residues (0 skipped: numbering mismatch)
  L73P  AC     VAR_058469  in CNSHA2
  S80P  AC     VAR_011436  in CNSHA2
  G222A  AC     VAR_011445  in CNSHA2; Katsushika
  V320L  AC     VAR_058474  in CNSHA2; dbSNP:rs549295725
  R337P  AC     VAR_004042  in CNSHA2
  R337Q  AC     VAR_004043  in CNSHA2; dbSNP:rs1167329263
  D339H  AC     VAR_004044  in CNSHA2; dbSNP:rs747097960
  G341A  AC     VAR_004045  in CNSHA2; dbSNP:rs1227427396
  G341D  AC     VAR_011454  in CNSHA2
  I342F  AC     VAR_011455  in CNSHA2
  K348N  AC     VAR_011456  in CNSHA2; Kamata
  A352D  AC     VAR_011477  in CNSHA2; dbSNP:rs1240481888
  I357T  AC     VAR_004047  in CNSHA2; dbSNP:rs779152555
  G358E  AC     VAR_058475  in CNSHA2
  R359C  AC     VAR_004048  in CNSHA2; Aomori; dbSNP:rs138871700
  R359H  AC     VAR_004049  in CNSHA2; dbSNP:rs1376070580
  N361D  AC     VAR_004050  in CNSHA2; dbSNP:rs765903674
  L374P  AC     VAR_058476  in CNSHA2
  T384M  AC     VAR_004052  in CNSHA2; Tokyo/Beirut; no conformational change; dbSNP:rs74315362
  R385W  AC     VAR_011478  in CNSHA2
  E387G  AC     VAR_011460  in CNSHA2
  D390N  AC     VAR_011461  in CNSHA2; Mantova; almost complete inactivation; dbSNP:rs147034239
  A392T  AC     VAR_004053  in CNSHA2; dbSNP:rs1403323591
  N393K  AC     VAR_004054  in CNSHA2; dbSNP:rs1168490341
  N393S  AC     VAR_004055  in CNSHA2; Paris; dbSNP:rs776594413
  E427A  AC     VAR_011465  in CNSHA2
  E427D  AC     VAR_011466  in CNSHA2
  A431T  AC     VAR_004061  in CNSHA2; dbSNP:rs762591322
  G458D  AB     VAR_004062  in CNSHA2; dbSNP:rs755522396
  A459V  AB     VAR_004063  in CNSHA2
  A468G  AB     VAR_011479  in CNSHA2; dbSNP:rs750540943
  A468V  AB     VAR_004065  in CNSHA2; Hadano
  N566K  AB     VAR_004076  in CNSHA2
  R569Q  AB     VAR_011482  in CNSHA2; dbSNP:rs61755431
Wrote variants_interface.csv
"""
