#!/usr/bin/env python3
"""
interface.py - Step 1: PDBQT reader + distance-based interface residues.

Usage:
    python interface.py --pdbqt 2vgb_amberff.pdbqt --cutoff 6.0 --out interface   # all chain pairs
    python interface.py --pdbqt 2vgb_amberff.pdbqt --chains A B --cutoff 6.0 --out interface
Reusable API:  load_pdbqt(path) -> DataFrame ; interface_residues(df, chA, chB, cutoff)
"""
import argparse
import itertools
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


def load_pdbqt(path, chains=None):
    """Read ATOM records of a PDBQT/PDB file. Charge and atom type are the last
    two whitespace-separated fields of a PDBQT line (AutoDock/CMIP convention)."""
    rows = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith('ATOM'):
                continue
            tok = line[54:].split()
            try:
                q, atype = float(tok[-2]), tok[-1]
            except (ValueError, IndexError):
                raise ValueError(f"Cannot read charge/type (is this a PDBQT?): {line!r}")
            rows.append(dict(
                serial=int(line[6:11]), name=line[12:16].strip(),
                resname=line[17:20].strip(), chain=line[21], resnum=int(line[22:26]),
                icode=line[26].strip(),
                x=float(line[30:38]), y=float(line[38:46]), z=float(line[46:54]),
                q=q, atype=atype))
    df = pd.DataFrame(rows)
    if chains is not None:
        df = df[df.chain.isin(chains)]
    return df.reset_index(drop=True)


def is_hydrogen(df):
    return df.atype.str.upper().str.startswith('H')


def interface_residues(df, chA, chB, cutoff, heavy_only=True):
    """Return (resA, resB, mindist): lists of (chain,resnum,icode,resname) and a
    DataFrame of residue-residue minimum distances (<= cutoff)."""
    d = df[~is_hydrogen(df)] if heavy_only else df
    a, b = d[d.chain == chA].reset_index(drop=True), d[d.chain == chB].reset_index(drop=True)
    xa, xb = a[['x', 'y', 'z']].values, b[['x', 'y', 'z']].values
    keyA = list(zip(a.chain, a.resnum, a.icode, a.resname))
    keyB = list(zip(b.chain, b.resnum, b.icode, b.resname))
    pairs = cKDTree(xa).query_ball_tree(cKDTree(xb), cutoff)
    best = {}
    for i, js in enumerate(pairs):
        for j in js:
            dist = float(np.linalg.norm(xa[i] - xb[j]))
            k = (keyA[i], keyB[j])
            if k not in best or dist < best[k]:
                best[k] = dist
    mind = pd.DataFrame([dict(chainA=k[0][0], resnumA=k[0][1], icodeA=k[0][2], resnameA=k[0][3],
                              chainB=k[1][0], resnumB=k[1][1], icodeB=k[1][2], resnameB=k[1][3],
                              mindist=v) for k, v in best.items()])
    resA = sorted({k[0] for k in best}, key=lambda t: (t[1], t[2]))
    resB = sorted({k[1] for k in best}, key=lambda t: (t[1], t[2]))
    return resA, resB, mind


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--pdbqt', required=True)
    ap.add_argument('--chains', nargs=2, metavar=('A', 'B'),
                    help="chain pair; default: all pairs present")
    ap.add_argument('--cutoff', type=float, default=6.0,
                    help="distance cutoff in A (pick in PyMOL: max contact distance + 1-2 A)")
    ap.add_argument('--out', help="prefix for output files (CSV of residue lists)")
    a = ap.parse_args()

    df = load_pdbqt(a.pdbqt)
    chains = sorted(df.chain.unique())
    print(f"Chains found: {chains}")
    pairs = [tuple(a.chains)] if a.chains else list(itertools.combinations(chains, 2))
    for cA, cB in pairs:
        rA, rB, mind = interface_residues(df, cA, cB, a.cutoff)
        print(f"\n=== Interface {cA}-{cB} (cutoff {a.cutoff} A): "
              f"{len(rA)} residues in {cA}, {len(rB)} in {cB}")
        if not rA:
            continue
        print(f"  {cA}: " + ' '.join(f"{r[3]}{r[1]}{r[2]}" for r in rA))
        print(f"  {cB}: " + ' '.join(f"{r[3]}{r[1]}{r[2]}" for r in rB))
        if a.out:
            mind.sort_values('mindist').to_csv(f"{a.out}_{cA}{cB}_contacts.csv", index=False)


if __name__ == '__main__':
    main()
