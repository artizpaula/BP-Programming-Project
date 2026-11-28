#!/usr/bin/env python3

"""Step 5a: list UniProt natural variants of LPKR (P30613) and keep those in the interfaces.
Usage: python variants.py --uniprot P30613 --interfaces interface_residues.txt --out variants_interface.csv
python variants.py --json P30613.json ...
"""

import argparse
import csv
import json
import sys
import urllib.request

# Three-letter -> one-letter amino-acid code
THREE_TO_ONE = {'Ala': 'A', 'Arg': 'R', 'Asn': 'N', 'Asp': 'D', 'Cys': 'C',
                'Gln': 'Q', 'Glu': 'E', 'Gly': 'G', 'His': 'H', 'Ile': 'I',
                'Leu': 'L', 'Lys': 'K', 'Met': 'M', 'Phe': 'F', 'Pro': 'P',
                'Ser': 'S', 'Thr': 'T', 'Trp': 'W', 'Tyr': 'Y', 'Val': 'V'}

def read_interfaces(path):
    """Read interface_residues.txt and return {resnum: (one-letter wt, {interface names})}."""
    interface_residues = {}
    interfaces_file = open(path)
    for line in interfaces_file:
        # skip comments and lines without a residue list
        if line.startswith('#') or ':' not in line:
            continue
        # each line looks like "A-B: Arg337 Asp339 ..."
        interface_name, residues = line.split(':', 1)
        interface_name = interface_name.strip()
        for residue_label in residues.split():
            # example: Arg337 -> three-letter name 'Arg' and residue number 337
            residue_name = residue_label[:3]
            residue_number = int(residue_label[3:])
            # a residue can be in two interfaces, so we collect the interface names in a set
            if residue_number not in interface_residues:
                interface_residues[residue_number] = (THREE_TO_ONE[residue_name], set())
            interface_residues[residue_number][1].add(interface_name)
    interfaces_file.close()
    return interface_residues

def load_uniprot(accession, json_path=None):
    """Load the UniProt entry from a local JSON file, or download it if no file is given."""
    if json_path:
        json_file = open(json_path)
        uniprot_data = json.load(json_file)
        json_file.close()
        return uniprot_data
    url = f'https://rest.uniprot.org/uniprotkb/{accession}.json'
    with urllib.request.urlopen(url, timeout=60) as response:
        return json.load(response)

def classify_variant(description):
    """Rough category of a variant from its UniProt description text."""
    description_lower = description.lower()
    if ('cnsha' in description_lower or 'pkrd' in description_lower
            or 'hemolytic' in description_lower or 'deficiency' in description_lower):
        return 'pathologic'
    if 'dbsnp' in description_lower and 'in ' not in description_lower.replace('dbsnp', ''):
        return 'unclassified/polymorphism'
    return 'unclassified'

def main():
    # 1. Command-line arguments
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--uniprot', default='P30613')
    parser.add_argument('--json')
    parser.add_argument('--interfaces', default='interface_residues.txt')
    parser.add_argument('--out', default='variants_interface.csv')
    args = parser.parse_args()

    # 2. Read the interface residues and the UniProt entry
    interface_residues = read_interfaces(args.interfaces)
    uniprot_data = load_uniprot(args.uniprot, args.json)

    # 3. Go through the natural variants of UniProt
    rows = []
    n_single_variants = 0
    n_wt_mismatch = 0
    for feature in uniprot_data.get('features', []):
        # only the features of type "Natural variant"
        if feature.get('type') != 'Natural variant':
            continue
        location = feature['location']
        if location['start']['value'] != location['end']['value']:
            continue                                    # skip multi-residue changes
        alt_sequence = feature.get('alternativeSequence', {})
        wt_aa = alt_sequence.get('originalSequence')
        # first alternative residue (None if there is none)
        alternatives = alt_sequence.get('alternativeSequences')
        if alternatives:
            mut_aa = alternatives[0]
        else:
            mut_aa = None
        if not wt_aa or not mut_aa or len(wt_aa) != 1 or len(mut_aa) != 1:
            continue # skip deletions / frameshifts
        n_single_variants += 1
        position = location['start']['value']
        if position not in interface_residues:
            continue # variant is not in an interface
        # numbering sanity check vs the 2VGB residue
        pdb_residue = interface_residues[position][0]
        if pdb_residue != wt_aa:
            n_wt_mismatch += 1
            print(f'WARNING: {wt_aa}{position}{mut_aa}: UniProt wt differs from 2VGB residue {pdb_residue}',
                  file=sys.stderr)
            continue
        description = feature.get('description', '')
        interfaces_text = '+'.join(sorted(interface_residues[position][1]))
        category = classify_variant(description)
        rows.append([position, wt_aa, mut_aa, interfaces_text, category, description])

    # sorted by position (first column)
    rows.sort()

    # 4. CSV file generation

    out_file = open(args.out, 'w', newline='')
    csv_writer = csv.writer(out_file)
    csv_writer.writerow(['position', 'wt', 'mut', 'interfaces', 'category', 'description'])
    csv_writer.writerows(rows)
    out_file.close()

    print(f'{n_single_variants} single-residue variants, {len(rows)} in the interfaces '
          f'({n_wt_mismatch} skipped for wt mismatch) -> {args.out}')


if __name__ == '__main__':
    main()
