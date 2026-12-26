"""
pymol_figs.py - Step 4: PyMOL figures of an interface coloured by Ala-scan ddG.

Command line (no GUI, writes PNG + PyMOL session):
    pymol -cq pymol_figs.py -- 2vgb_fixed.pdbqt alascan_AB.csv A B fig_AB

Inside PyMOL (GUI), to adjust the view by hand:
    run pymol_figs.py
    ddg_figure 2vgb_fixed.pdbqt, alascan_AB.csv, A, B, fig_AB
    (rotate/zoom with the mouse, then)  png fig_AB_custom.png, width=2400, height=1800, dpi=300, ray=1

What the figure shows
  * the two chains as transparent cartoon (ch1 grey, ch2 wheat)
  * residues with |ddG| >= hot as sticks, coloured by ddG:
        red  = stabilising (hot spot, ddG > 0)
        blue = destabilising (ddG < 0, e.g. the Arg cluster of A-B)
  * yellow dashes: polar contacts (H-bonds / salt bridges) made by those
    residues across the interface
  * labels on the `top` residues with the largest ddG and the most negative ones
"""
import csv
import sys

from pymol import cmd


def _sel(rows):
    parts = [f"(chain {r['chain']} and resi {r['resnum']})" for r in rows]
    return " or ".join(parts) if parts else "none"


def ddg_figure(pdb, csvfile, ch1, ch2, out="fig", top=6, hot=2.0,
               label_chain=None):
    """label_chain: label only this chain (the other one is identical by
    symmetry); default ch1. Use a higher `hot` for large interfaces."""
    top, hot = int(top), float(hot)
    label_chain = label_chain or ch1
    cmd.reinitialize()
    cmd.load(pdb, "prot")
    cmd.remove("hydro")
    cmd.remove(f"prot and not chain {ch1}+{ch2}")

    with open(csvfile) as fh:
        rows = list(csv.DictReader(fh))
    for r in rows:
        r["ddG"] = float(r["ddG"])

    # store ddG in the B-factor column so PyMOL can colour by it
    cmd.alter("all", "b=0.0")
    for r in rows:
        cmd.alter(f"chain {r['chain']} and resi {r['resnum']}", f"b={r['ddG']}")

    hot_rows = [r for r in rows if r["ddG"] >= hot]
    neg_rows = [r for r in rows if r["ddG"] <= -hot]
    cmd.select("hotspots", _sel(hot_rows))
    cmd.select("destab", _sel(neg_rows))

    # look
    cmd.bg_color("white")
    cmd.hide("everything")
    cmd.show("cartoon")
    cmd.set("cartoon_transparency", 0.65)
    cmd.color("grey80", f"chain {ch1}")
    cmd.color("wheat", f"chain {ch2}")
    cmd.show("sticks", "(hotspots or destab) and not name N+C+O")
    cmd.spectrum("b", "blue_white_red", "hotspots or destab",
                  minimum=-5, maximum=5)
    cmd.color("blue", "(hotspots or destab) and elem N and not name N")
    cmd.color("red", "(hotspots or destab) and elem O and not name O")
    cmd.set("stick_radius", 0.22)

    # polar contacts across the interface made by the selected residues
    key = "(hotspots or destab)"
    cmd.distance("polar", f"{key} and chain {ch1}", f"chain {ch2}", mode=2)
    cmd.distance("polar2", f"{key} and chain {ch2}", f"chain {ch1}", mode=2)
    for d in ("polar", "polar2"):
        cmd.color("yellow", d)
        cmd.hide("labels", d)
    cmd.set("dash_width", 2.5)

    # labels: top stabilising + top destabilising
    ranked = sorted([r for r in rows if r["chain"] == label_chain],
                    key=lambda r: -r["ddG"])
    to_label = ranked[:top] + [r for r in ranked[::-1][:max(1, top // 3)]
                               if r["ddG"] <= -hot]
    for r in to_label:
        cmd.label(f"chain {r['chain']} and resi {r['resnum']} and name CB",
                  f'"{r["resname"].title()}{r["resnum"]} ({r["ddG"]:+.1f})"')
    cmd.set("label_size", 14)
    cmd.set("label_color", "black")
    cmd.set("label_outline_color", "white")
    cmd.set("label_position", (0, 0, 4))
    cmd.set("float_labels", 1)

    # view and output
    cmd.orient("hotspots or destab")
    cmd.zoom("hotspots or destab", buffer=4)
    cmd.set("ray_opaque_background", 1)
    cmd.set("antialias", 2)
    cmd.save(f"{out}.pse")
    cmd.png(f"{out}.png", width=2400, height=1800, dpi=300, ray=1)
    print(f"Wrote {out}.png and {out}.pse  "
          f"({len(hot_rows)} hot spots, {len(neg_rows)} destabilising residues)")


def closeup(pdb, chain, resi, partner, out="closeup", radius=4.5):
    """Close-up of one residue and the residues of the partner chain within
    `radius` A: sticks, polar contacts with distances in A, labels."""
    radius = float(radius)
    cmd.reinitialize()
    cmd.load(pdb, "prot")
    cmd.remove("hydro")
    cmd.bg_color("white")
    cmd.hide("everything")
    center = f"chain {chain} and resi {resi}"
    cmd.select("focus", center)
    cmd.select("partners", f"byres (chain {partner} within {radius} of "
                           f"({center} and not name N+C+O))")
    cmd.show("cartoon", f"chain {chain}+{partner}")
    cmd.set("cartoon_transparency", 0.75)
    cmd.color("grey80", f"chain {chain}")
    cmd.color("wheat", f"chain {partner}")
    cmd.show("sticks", "(focus or partners) and not name N+C+O")
    cmd.show("sticks", "(focus or partners) and name N+C+O and "
                       f"(byres (chain {chain}+{partner} within 3.5 of focus))")
    cmd.color("salmon", "focus and elem C")
    cmd.color("lightblue", "partners and elem C")
    cmd.color("blue", "(focus or partners) and elem N")
    cmd.color("red", "(focus or partners) and elem O")
    cmd.color("yellow", "(focus or partners) and elem S")
    cmd.set("stick_radius", 0.25)
    cmd.distance("polar", "focus", "partners", mode=2)
    cmd.color("yellow", "polar")
    cmd.set("label_size", 16)
    cmd.set("label_color", "black")
    cmd.set("label_distance_digits", 1)
    cmd.label("(focus or partners) and name CA",
              '"%s:%s%s" % (chain, resn.title(), resi)')
    cmd.set("float_labels", 1)
    cmd.orient("focus or partners")
    cmd.zoom("focus or partners", buffer=2)
    cmd.set("antialias", 2)
    cmd.save(f"{out}.pse")
    cmd.png(f"{out}.png", width=2000, height=1500, dpi=300, ray=1)
    print(f"Wrote {out}.png and {out}.pse")


cmd.extend("ddg_figure", ddg_figure)
cmd.extend("closeup", closeup)

# command-line use:
#   pymol -cq pymol_figs.py -- pdb csv ch1 ch2 out [top] [hot]
#   pymol -cq pymol_figs.py -- closeup pdb chain resi partner out
if len(sys.argv) >= 7 and sys.argv[1] == "closeup":
    closeup(*sys.argv[2:7])
elif len(sys.argv) >= 6 and sys.argv[2].endswith(".csv"):
    ddg_figure(*sys.argv[1:8])