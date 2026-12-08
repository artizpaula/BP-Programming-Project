#!/usr/bin/env python

"""
    Interaction energy between two chains of a protein complex.

    dG(X-Y) = E_elec(X-Y) + E_vdw(X-Y) + G_solv(XY) - G_solv(X) - G_solv(Y)

    Built on the course template analysis.py (= basic_setup.py) and the energy
    functions written in the practical session (26 Nov). Added for the project:
      --chains X Y   any pair of chains (default A B)
      --cutoff       distance in A (heavy atoms) that defines the interface residues
      --vdw-cap      upper limit to the vdW energy of each atom pair
      --out          prefix for the output files:
          _summary.txt   energy terms, buried surface, share of the interface residues
          _residues.csv  contribution of each residue
          _pairs.csv     residue pairs in contact, their energy and type of interaction
          _clashes.csv   the most repulsive atom pairs
          _residues.png, _dist_vs_energy.png   figures

    Usage:
      python energy.py --vdw 2vgb/2vgb_amberff.vdwprm --chains A B \
             --vdw-cap 2.0 --out results/AB_cap2.0 2vgb/2vgb_amberff.pdbqt
"""
import argparse
import math
import os

from Bio.PDB.PDBParser import PDBParser
from Bio.PDB.NACCESS import NACCESS_atomic
from Bio.PDB.NeighborSearch import NeighborSearch
from Bio.PDB.Model import Model
from Bio.PDB.Structure import Structure
from forcefield import VdwParamset


# ---------------------------------------------------------------------------
# Energy functions (practical session, steps 9-10)
# ---------------------------------------------------------------------------

def MH_diel(r):
    """Mehler-Solmajer distance-dependent dielectric (r in Å)."""
    return 86.9525 / (1 + 7.7839 * math.exp(-0.3153 * r)) - 8.5525


def elec_int(at1, at2, r):
    """Electrostatic interaction energy (kcal/mol) between two atoms at distance r (Å)."""
    return 332.16 * at1.xtra['charge'] * at2.xtra['charge'] / (MH_diel(r) * r)


def vdw_int(at1, at2, r):
    """Lennard-Jones vdW interaction energy (kcal/mol) between two atoms at distance r (Å).
    Good-Hope combination rules (geometric means for both parameters):
        eps_ij = sqrt(eps_i * eps_j)   sigma_ij = sqrt(sigma_i * sigma_j)
    """
    eps12 = math.sqrt(at1.xtra['vdw'].eps * at2.xtra['vdw'].eps)
    sig12 = math.sqrt(at1.xtra['vdw'].sig * at2.xtra['vdw'].sig)
    sr6 = (sig12 / r) ** 6
    return 4 * eps12 * (sr6 * sr6 - sr6)


def calc_solvation(entity):
    """Surface-based solvation energy (kcal/mol): sum of fsrf_i * ASA_i.
    Requires NACCESS to have been run on this entity (fills xtra['EXP_NACCESS']).
    """
    solv = 0.
    for at in entity.get_atoms():
        if 'EXP_NACCESS' in at.xtra:
            solv += at.xtra['vdw'].fsrf * float(at.xtra['EXP_NACCESS'])
    return solv


def make_model(chains):
    """New Model holding copies of the given chains (copies keep their own xtra)."""
    s = Structure('tmp')   # NACCESS_atomic needs the model to have a parent structure
    m = Model(0)
    s.add(m)
    for ch in chains:
        c = ch.copy()
        # Drop hydrogens: NACCESS ignores H by default, but reads 4-letter H names
        # (HG21, HE21...) as Hg/He atoms. H have fsrf = 0, so nothing is lost.
        for res in c:
            for at in [a for a in res if a.element == 'H']:
                res.detach_child(at.get_id())
        m.add(c)
    return m


# ---------------------------------------------------------------------------
# Residue names and types of interaction
# (same rules as the energy.py script we used before)
# ---------------------------------------------------------------------------
POS_ATOMS = [('LYS', 'NZ'), ('ARG', 'NE'), ('ARG', 'NH1'), ('ARG', 'NH2')]
NEG_ATOMS = [('ASP', 'OD1'), ('ASP', 'OD2'), ('GLU', 'OE1'), ('GLU', 'OE2')]
APOLAR_RES = ['ALA', 'VAL', 'LEU', 'ILE', 'MET', 'PHE', 'TRP', 'PRO', 'TYR', 'CYS']


def residue_name(res):
    """Label of a residue, e.g. A:PHE350"""
    return res.get_parent().id + ':' + res.get_resname() + str(res.id[1])


def contact_type(at1, at2, d):
    """Types of interaction of two heavy atoms at distance d (distance only, no angles):
    salt bridge: charged N of Lys/Arg and charged O of Asp/Glu within 4.0 Å
    H-bond:      N or O with N or O within 3.5 Å
    hydrophobic: side-chain carbons of two non-polar residues within 4.5 Å"""
    res1 = at1.get_parent().get_resname()
    res2 = at2.get_parent().get_resname()
    name1 = at1.get_id()
    name2 = at2.get_id()
    types = set()
    if d <= 4.0:
        if (res1, name1) in POS_ATOMS and (res2, name2) in NEG_ATOMS:
            types.add('salt bridge')
        if (res1, name1) in NEG_ATOMS and (res2, name2) in POS_ATOMS:
            types.add('salt bridge')
    if d <= 3.5 and at1.element in ('N', 'O') and at2.element in ('N', 'O'):
        types.add('H-bond')
    if (d <= 4.5 and at1.element == 'C' and at2.element == 'C'
            and res1 in APOLAR_RES and res2 in APOLAR_RES
            and name1 not in ('C', 'CA') and name2 not in ('C', 'CA')):
        types.add('hydrophobic')
    return types


# ---------------------------------------------------------------------------
# Input (course template analysis.py / basic_setup.py)
# ---------------------------------------------------------------------------
parser = argparse.ArgumentParser(
    prog='energy',
    description='Interaction energy between two chains'
)

parser.add_argument(
    '--naccess',
    action='store',
    dest='naccess_bin',
    default=os.path.dirname(os.path.abspath(__file__)) + '/NACCESS/naccess',
    help='NACCESS binary'
)
parser.add_argument(
    '--vdw',
    action='store',
    dest='vdwprm_file',
    default=os.path.dirname(os.path.abspath(__file__)) + '/data/vdwprm',
    help='Vdw parameters'
)
# added for the project
parser.add_argument('--chains', nargs=2, default=['A', 'B'], help='pair of chains (default A B)')
parser.add_argument('--cutoff', type=float, default=6.0, help='interface cutoff in Å (default 6.0)')
parser.add_argument('--vdw-cap', type=float, default=None, dest='vdw_cap',
                    help='upper limit to the vdW energy of each atom pair (kcal/mol)')
parser.add_argument('--out', default=None, help='prefix for the output files')

parser.add_argument('pdbqt_file', help='Input PDBQT', type=open)

args = parser.parse_args()

print("PDBQT File:", args.pdbqt_file.name)
print("Parameters File:", args.vdwprm_file)

# loading VdW parameters
ff_params = VdwParamset(args.vdwprm_file)

parser = PDBParser(PERMISSIVE=1)
print('Parsing PDB', args.pdbqt_file.name)

# load structure from PDB file of PDB ifle handler
st = parser.get_structure('STR', args.pdbqt_file.name)

# We will use the xtra attribute in Bio.PDB.Atom to hold the new data
# Getting Charges and Atom type from PDBQT
params = [{}]

# Fix atom numbers when they do not start in 1
i = 1
for at in st.get_atoms():
    at.serial_number = i
    i += 1

for line in args.pdbqt_file:
    line = line.rstrip()
    # Skip TER records from PDBQT
    if line.find('TER') != -1:
        continue
    params.append({'charge': line[69:76], 'type': line[77:].replace(' ', '')})

total_charge = 0.
for at in st.get_atoms():
    at.xtra['atom_type'] = params[at.serial_number]['type']
    at.xtra['charge'] = float(params[at.serial_number]['charge'])
    at.xtra['vdw'] = ff_params.at_types[at.xtra['atom_type']]
    total_charge += at.xtra['charge']
print(f'Total Charge: {total_charge:8.2f}')

X, Y = args.chains
chX = st[0][X]
chY = st[0][Y]
cap = args.vdw_cap

# ---------------------------------------------------------------------------
# 1. Electrostatic + vdW: all atom pairs between X and Y (practical session, step 10)
#    Added: the vdW cap, the energy of each atom (to split it by residue later)
#    and the list of the most repulsive pairs.
# ---------------------------------------------------------------------------
for at in list(chX.get_atoms()) + list(chY.get_atoms()):
    at.xtra['E_elec'] = 0.
    at.xtra['E_vdw'] = 0.

elec_XY = 0.
vdw_XY = 0.
clashes = []
for at1 in chX.get_atoms():
    for at2 in chY.get_atoms():
        r = float(at1 - at2)   # distance in Å (float(): Biopython coords are float32)
        e = elec_int(at1, at2, r)
        v = vdw_int(at1, at2, r)
        if v > 2.0:
            clashes.append((v, at1, at2, r))   # value before the cap
        if cap is not None and v > cap:
            v = cap
        elec_XY += e
        vdw_XY += v
        at1.xtra['E_elec'] += e
        at2.xtra['E_elec'] += e
        at1.xtra['E_vdw'] += v
        at2.xtra['E_vdw'] += v

# ---------------------------------------------------------------------------
# 2. Solvation: NACCESS on X+Y alone (not the whole complex), X alone, Y alone
#    (practical session, step 10). Added: ASA of each atom, kept on the original
#    atoms, to give each residue its own solvation change.
# ---------------------------------------------------------------------------
st_XY = make_model([chX, chY])
st_X = make_model([chX])
st_Y = make_model([chY])
for m in (st_XY, st_X, st_Y):
    NACCESS_atomic(m, naccess_binary=args.naccess_bin)

solv_XY = calc_solvation(st_XY)
solv_X = calc_solvation(st_X)
solv_Y = calc_solvation(st_Y)
solv = solv_XY - solv_X - solv_Y

for m, key in ((st_XY, 'ASA_complex'), (st_X, 'ASA_free'), (st_Y, 'ASA_free')):
    for at in m.get_atoms():
        res = at.get_parent()
        original = st[0][res.get_parent().id][res.id][at.get_id()]
        original.xtra[key] = float(at.xtra.get('EXP_NACCESS', 0.))

buried_surface = 0.
for at in list(chX.get_atoms()) + list(chY.get_atoms()):
    asa_free = at.xtra.get('ASA_free', 0.)
    asa_complex = at.xtra.get('ASA_complex', 0.)
    at.xtra['E_solv'] = at.xtra['vdw'].fsrf * (asa_complex - asa_free)
    buried_surface += asa_free - asa_complex

dG = elec_XY + vdw_XY + solv

print(f'Elec  {X}-{Y}   : {elec_XY:12.3f} kcal/mol')
print(f'Vdw   {X}-{Y}   : {vdw_XY:12.3f} kcal/mol')
print(f'Solv  {X}{Y}    : {solv_XY:12.3f} kcal/mol')
print(f'Solv  {X}     : {solv_X:12.3f} kcal/mol')
print(f'Solv  {Y}     : {solv_Y:12.3f} kcal/mol')
print(f'Solv  diff  : {solv:12.3f} kcal/mol')
print(f'dG    {X}-{Y}   : {dG:12.3f} kcal/mol')

if args.out is None:
    raise SystemExit

# ---------------------------------------------------------------------------
# 3. Interface: residues with a heavy atom closer than the cutoff to the other
#    chain (same definition as interface.py), and type of each contact
# ---------------------------------------------------------------------------
heavy_Y = [a for a in chY.get_atoms() if a.element != 'H']
search = NeighborSearch(heavy_Y)
contacts = {}   # (residue of X, residue of Y) -> shortest distance
types = {}      # (residue of X, residue of Y) -> types of interaction
for at1 in chX.get_atoms():
    if at1.element == 'H':
        continue
    for at2 in search.search(at1.coord, args.cutoff):
        d = float(at1 - at2)
        key = (at1.get_parent(), at2.get_parent())
        if key not in contacts or d < contacts[key]:
            contacts[key] = d
        if key not in types:
            types[key] = set()
        types[key].update(contact_type(at1, at2, d))

# shortest distance of each residue to the other chain
min_dist = {}
for (res1, res2), d in contacts.items():
    for res in (res1, res2):
        if res not in min_dist or d < min_dist[res]:
            min_dist[res] = d

# ---------------------------------------------------------------------------
# 4. Contribution of each residue: half of the elec and vdW energy of its atoms
#    (the other half goes to the partner residue) + solvation change of its atoms.
#    The contributions of all residues of both chains add up exactly to dG.
# ---------------------------------------------------------------------------
residues = []
for ch in (chX, chY):
    for res in ch:
        elec = 0.5 * sum(a.xtra['E_elec'] for a in res)
        vdw = 0.5 * sum(a.xtra['E_vdw'] for a in res)
        solv_res = sum(a.xtra['E_solv'] for a in res)
        residues.append({'residue': residue_name(res), 'chain': ch.id, 'resnum': res.id[1],
                         'resname': res.get_resname(), 'elec': elec, 'vdw': vdw,
                         'solv': solv_res, 'total': elec + vdw + solv_res,
                         'min_dist': min_dist.get(res), 'interface': res in min_dist})

# ---------------------------------------------------------------------------
# 5. Energy of each pair of residues in contact (elec + vdW of all their atom pairs)
# ---------------------------------------------------------------------------
pairs = []
for (res1, res2), d in contacts.items():
    elec = 0.
    vdw = 0.
    for at1 in res1:
        for at2 in res2:
            r = float(at1 - at2)
            elec += elec_int(at1, at2, r)
            v = vdw_int(at1, at2, r)
            if cap is not None and v > cap:
                v = cap
            vdw += v
    if types[(res1, res2)]:
        label = ' + '.join(sorted(types[(res1, res2)]))
    else:
        label = 'vdW contact'
    pairs.append({'res1': residue_name(res1), 'res2': residue_name(res2), 'min_dist': d,
                  'elec': elec, 'vdw': vdw, 'elec_vdw': elec + vdw, 'type': label})
pairs.sort(key=lambda p: p['elec_vdw'])

clashes.sort(key=lambda c: -c[0])
clashes = clashes[:25]

# ---------------------------------------------------------------------------
# 6. Output files
# ---------------------------------------------------------------------------
with open(args.out + '_residues.csv', 'w') as fh:
    fh.write('residue,chain,resnum,resname,elec,vdw,solv,total,min_dist,interface\n')
    for r in residues:
        dist = f"{r['min_dist']:.2f}" if r['min_dist'] is not None else 'nan'
        fh.write(f"{r['residue']},{r['chain']},{r['resnum']},{r['resname']},{r['elec']:.3f},"
                 f"{r['vdw']:.3f},{r['solv']:.3f},{r['total']:.3f},{dist},{r['interface']}\n")

with open(args.out + '_pairs.csv', 'w') as fh:
    fh.write('res1,res2,min_dist,elec,vdw,elec_vdw,type\n')
    for p in pairs:
        fh.write(f"{p['res1']},{p['res2']},{p['min_dist']:.2f},{p['elec']:.3f},"
                 f"{p['vdw']:.3f},{p['elec_vdw']:.3f},{p['type']}\n")

with open(args.out + '_clashes.csv', 'w') as fh:
    fh.write('atom1,atom2,dist,E_vdw\n')
    for v, at1, at2, r in clashes:
        fh.write(f"{residue_name(at1.get_parent())}.{at1.get_id()},"
                 f"{residue_name(at2.get_parent())}.{at2.get_id()},{r:.2f},{v:.2f}\n")

interface = [r for r in residues if r['interface']]
lines = [f'Interaction energy {X}-{Y}   ({os.path.basename(args.pdbqt_file.name)})',
         f'vdW cap: {cap} | interface cutoff: {args.cutoff} A',
         f'Buried surface (dASA): {buried_surface:.1f} A^2',
         '',
         f"{'Component':<22}{'All residues':>15}{'Interface':>12}{'Share':>8}"]
for key, name, total in (('elec', 'E_elec', elec_XY), ('vdw', 'E_vdw', vdw_XY),
                         ('solv', 'dG_solv', solv), ('total', f'dG({X}-{Y}) total', dG)):
    part = sum(r[key] for r in interface)
    lines.append(f'{name:<22}{total:>15.2f}{part:>12.2f}{100 * part / total:>7.0f}%')
n_X = len([r for r in interface if r['chain'] == X])
n_Y = len([r for r in interface if r['chain'] == Y])
lines += ['', f'Interface (distance < {args.cutoff} A): {n_X} residues in {X}, {n_Y} in {Y}',
          'Energies in kcal/mol.']
if clashes:
    v, at1, at2, r = clashes[0]
    lines.append(f'Worst atom pair: {residue_name(at1.get_parent())}.{at1.get_id()} - '
                 f'{residue_name(at2.get_parent())}.{at2.get_id()} at {r:.2f} A, '
                 f'E_vdw = {v:.1f} (see _clashes.csv)')
with open(args.out + '_summary.txt', 'w') as fh:
    fh.write('\n'.join(lines) + '\n')
print('\n'.join(lines))

# Figures
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# 25 most stabilising residues, with their three terms
top = sorted(residues, key=lambda r: r['total'])[:25]
x = list(range(len(top)))
fig, ax = plt.subplots(figsize=(11, 4.5))
ax.bar([i - 0.27 for i in x], [r['elec'] for r in top], 0.25, color='#2a78d6', label='E_elec')
ax.bar(x, [r['vdw'] for r in top], 0.25, color='#eb6834', label='E_vdw')
ax.bar([i + 0.27 for i in x], [r['solv'] for r in top], 0.25, color='#1baf7a', label='dG_solv')
ax.plot(x, [r['total'] for r in top], 'k_', ms=14, mew=2, label='Total')
ax.axhline(0, color='0.4', lw=0.8)
ax.set_xticks(x)
ax.set_xticklabels([r['residue'] for r in top], rotation=60, ha='right', fontsize=8)
ax.set_ylabel('Energy (kcal/mol)')
ax.set_title('Most stabilising residues (top 25 by total)')
ax.legend(frameon=False, ncol=4, fontsize=8)
fig.tight_layout()
fig.savefig(args.out + '_residues.png', dpi=200)
plt.close(fig)

# contribution of each interface residue against its distance to the other chain
fig, ax = plt.subplots(figsize=(6, 4.5))
ax.scatter([r['min_dist'] for r in interface], [r['total'] for r in interface], s=18, color='#2a78d6')
ax.axvline(args.cutoff, color='0.4', ls='--', lw=1)
ax.axhline(0, color='0.4', lw=0.8)
ax.set_xlabel('Shortest heavy-atom distance to partner chain (Å)')
ax.set_ylabel('Residue contribution to ΔG (kcal/mol)')
ax.set_title('Distance vs energy criterion')
fig.tight_layout()
fig.savefig(args.out + '_dist_vs_energy.png', dpi=200)
plt.close(fig)
