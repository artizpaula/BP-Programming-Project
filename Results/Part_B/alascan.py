#!/usr/bin/env python3
"""
alascan.py - Step 3: computational Ala-scanning of an A-B interface.

Each interface residue is "mutated" to Ala by deleting its side-chain atoms
beyond CB (and their hydrogens) through the `keep` mask of
energy.interaction_energy(). No new structure is built: Ala's side chain (CB)
is contained in every residue except Gly.

    ddG = dG(A-B, mutant) - dG(A-B, wild type)
    ddG > 0  -> the residue stabilises the interface (hot spot if >= 2 kcal/mol)

Gly (no CB) and Ala are skipped. Pro is treated the same way (ring opened at CB).
Approximation: the charge on CB is the one of the original residue, not Ala's.

Example (AMBER setup from the 26 Nov session: prepare_files_from_gromacs.py)
  python alascan.py --pdbqt 2vgb_amberff.pdbqt --vdwprm 2vgb_amberff.vdwprm \
                    --no-type-map --chains A B --cutoff 6.0 --asa naccess \
                    --naccess ./naccess --vdw-cap 2.0 --out alascan_AB
Example (CMIP setup)
  python alascan.py --pdbqt 2vgb_fixed.pdbqt --vdwprm data/vdwprm \
                    --chains A B --cutoff 6.0 --asa naccess --naccess ./naccess \
                    --out alascan_AB
Outputs
  prefix.csv                ddG per residue (elec / vdw / solv / total) + direct energy
  prefix_ddG.png            bar plot of ddG, coloured by residue class
  prefix_vs_direct.png      ddG vs direct per-residue energy (question 4)
"""
import argparse
import sys
import time

import numpy as np

import energy as en

# Atoms that survive in an Ala: backbone, CB and their hydrogens
ALA_ATOMS = {"N", "CA", "C", "O", "OXT", "OC1", "OC2", "CB",
             "H", "H1", "H2", "H3", "HN", "HA", "HA2", "HA3",
             "HB", "HB1", "HB2", "HB3"}

CLASS = {**{r: "charged" for r in ("ASP", "GLU", "LYS", "ARG", "HIP")},
         **{r: "polar" for r in ("ASH", "GLH", "LYN")},
         **{r: "polar" for r in ("SER", "THR", "ASN", "GLN", "HIS", "HIE",
                                 "HID", "TYR", "CYS", "CYX")},
         **{r: "apolar" for r in ("ALA", "VAL", "LEU", "ILE", "MET", "PHE",
                                  "TRP", "PRO", "GLY")}}
COLORS = {"charged": "#2a78d6", "polar": "#1baf7a", "apolar": "#eb6834"}


def ala_mask(system, chain, resnum, icode=""):
    """Boolean mask over all atoms: False for side-chain atoms beyond CB of
    the given residue, True for everything else."""
    in_res = ((system["chain"] == chain) & (system["resnum"] == resnum)
              & (system["icode"] == icode))
    beyond_cb = np.array([n not in ALA_ATOMS for n in system["name"]])
    return ~(in_res & beyond_cb)


def load_system(pdbqt, vdwprm, type_map=True):
    params = en.read_vdwprm(vdwprm)
    system = en.read_pdbqt(pdbqt)
    if type_map:
        en.map_cmip_types(system)
    en.assign_params(system, params)
    return system


def ala_scan(system, ch1, ch2, cutoff=6.0, residues=None, **kw):
    """Return (wt_result, rows). `residues` = list of reslabels to scan;
    default: all interface residues of the wild type (distance criterion)."""
    wt = en.interaction_energy(system, ch1, ch2, cutoff, **kw)
    direct = {r["residue"]: r for r in wt["residues"]}
    if residues is None:
        residues = [r["residue"] for r in wt["residues"] if r["interface"]]

    rows = []
    for n, lab in enumerate(residues, 1):
        r = direct[lab]
        if r["resname"] in ("GLY", "ALA"):
            continue
        i0 = np.where(system["reslabel"] == lab)[0][0]
        mask = ala_mask(system, r["chain"], r["resnum"], system["icode"][i0])
        t0 = time.time()
        mut = en.interaction_energy(system, ch1, ch2, cutoff, keep=mask, **kw)
        d = {k: mut["totals"][k] - wt["totals"][k]
             for k in ("elec", "vdw", "solv", "total")}
        rows.append(dict(residue=lab, chain=r["chain"], resnum=r["resnum"],
                         resname=r["resname"],
                         res_class=CLASS.get(r["resname"], "other"),
                         ddG_elec=d["elec"], ddG_vdw=d["vdw"],
                         ddG_solv=d["solv"], ddG=d["total"],
                         direct=r["total"], min_dist=r["min_dist"]))
        print(f"[{n}/{len(residues)}] {lab:<12} ddG = {d['total']:7.2f} "
              f"kcal/mol  ({time.time() - t0:.1f} s)", file=sys.stderr)
    rows.sort(key=lambda x: -x["ddG"])
    return wt, rows


def plots(rows, prefix, hot=2.0):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    x = np.arange(len(rows))
    fig, ax = plt.subplots(figsize=(max(8, 0.3 * len(rows)), 4.5))
    ax.bar(x, [r["ddG"] for r in rows],
           color=[COLORS.get(r["res_class"], "0.5") for r in rows])
    ax.axhline(hot, color="0.3", ls="--", lw=1)
    ax.axhline(0, color="0.4", lw=0.8)
    ax.set_xticks(x, [r["residue"] for r in rows], rotation=70, ha="right",
                  fontsize=7)
    ax.set_ylabel("ddG (Ala - WT), kcal/mol")
    ax.set_title(f"Computational Ala-scanning (dashed: hot spot {hot} kcal/mol)")
    ax.legend(handles=[Patch(color=c, label=k) for k, c in COLORS.items()],
              frameon=False, fontsize=8)
    ax.grid(axis="y", color="0.9")
    ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(f"{prefix}_ddG.png", dpi=200)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.5, 5))
    dx = np.array([r["direct"] for r in rows])
    dy = np.array([r["ddG"] for r in rows])
    ax.scatter(dx, dy, s=20,
               c=[COLORS.get(r["res_class"], "0.5") for r in rows])
    for r in rows[:8]:
        ax.annotate(r["residue"], (r["direct"], r["ddG"]), fontsize=7,
                    xytext=(3, 3), textcoords="offset points")
    lim = [min(dx.min(), -dy.max()) - 1, max(dx.max(), -dy.min()) + 1]
    ax.plot(lim, [-v for v in lim], color="0.6", ls=":", lw=1,
            label="ddG = -E_direct")
    rho = np.corrcoef(dx, dy)[0, 1] if len(rows) > 2 else np.nan
    ax.set_xlabel("Direct residue contribution to dG (kcal/mol)")
    ax.set_ylabel("Ala-scan ddG (kcal/mol)")
    ax.set_title(f"Ala-scan vs direct energy (r = {rho:.2f})")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(color="0.9")
    ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(f"{prefix}_vs_direct.png", dpi=200)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pdbqt", required=True)
    p.add_argument("--vdwprm", required=True)
    p.add_argument("--chains", nargs=2, required=True, metavar=("CH1", "CH2"))
    p.add_argument("--cutoff", type=float, default=6.0)
    p.add_argument("--comb", choices=("geom", "lb"), default="geom")
    p.add_argument("--asa", choices=("shrake", "naccess"), default="naccess")
    p.add_argument("--naccess", default="naccess")
    p.add_argument("--residues", nargs="*",
                   help="only these residues, e.g. A:ARG442 B:GLU300")
    p.add_argument("--vdw-cap", type=float, default=None,
                   help="cap each atom-pair E_vdw (kcal/mol), e.g. 1.0, to stop "
                        "crystal clashes (A/B Arg442) dominating ddG")
    p.add_argument("--no-type-map", action="store_true",
                   help="do not translate CMIP types (use with the AMBER "
                        "vdwprm made by prepare_files_from_gromacs.py)")
    p.add_argument("--hot", type=float, default=2.0,
                   help="hot-spot threshold, kcal/mol [2.0]")
    p.add_argument("--out", default=None)
    a = p.parse_args()

    out = a.out or f"alascan_{a.chains[0]}{a.chains[1]}"
    system = load_system(a.pdbqt, a.vdwprm, type_map=not a.no_type_map)
    wt, rows = ala_scan(system, *a.chains, cutoff=a.cutoff,
                        residues=a.residues, comb=a.comb,
                        asa_backend=a.asa, naccess_bin=a.naccess,
                        vdw_cap=a.vdw_cap)

    print(f"\nWT dG({a.chains[0]}-{a.chains[1]}) = {wt['totals']['total']:.2f} kcal/mol")
    print(f"{'Residue':<12}{'class':<9}{'ddG':>8}{'elec':>8}{'vdw':>8}"
          f"{'solv':>8}{'direct':>8}")
    for r in rows:
        flag = "  <-- hot spot" if r["ddG"] >= a.hot else ""
        print(f"{r['residue']:<12}{r['res_class']:<9}{r['ddG']:8.2f}"
              f"{r['ddG_elec']:8.2f}{r['ddG_vdw']:8.2f}{r['ddG_solv']:8.2f}"
              f"{r['direct']:8.2f}{flag}")

    f = "{:.3f}"
    en.write_csv(f"{out}.csv", rows,
                 ["residue", "chain", "resnum", "resname", "res_class", "ddG",
                  "ddG_elec", "ddG_vdw", "ddG_solv", "direct", "min_dist"],
                 dict(ddG=f, ddG_elec=f, ddG_vdw=f, ddG_solv=f, direct=f,
                      min_dist="{:.2f}"))
    if rows:
        plots(rows, out, a.hot)
    print(f"\nWrote {out}.csv, {out}_ddG.png, {out}_vs_direct.png")


if __name__ == "__main__":
    main()
