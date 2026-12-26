#!/usr/bin/env python3
"""ddG = dG(mutant) - dG(wt_check) for A-B and A-C, from the energy.py outputs.
Usage: python collect_amber.py variants_interface.csv  > ddG_amber.csv"""
import csv, re, sys

def read(name, pair):
    vals = {}
    try:
        for line in open(f'mutants/{name}_{pair}.txt'):
            m = re.match(r'\s*(Elec|Vdw|Solv\s+diff|dG)\b.*?:\s*(-?\d+\.\d+)\s*kcal/mol', line)
            if m:
                vals[m.group(1).split()[0]] = float(m.group(2))
    except FileNotFoundError:
        pass
    return vals if len(vals) == 4 else None

wt = {p: read('wt_check', p) for p in ('AB', 'AC')}
print('WT check: A-B dG =', wt['AB'] and wt['AB']['dG'], '| A-C dG =', wt['AC'] and wt['AC']['dG'], file=sys.stderr)
print('variant,interface,ddG_AB,ddG_AC,dElec,dVdw,dSolv')
for v in csv.DictReader(open(sys.argv[1])):
    # the UniProt export calls these columns 'pos' and 'interface'
    name = f"{v['wt']}{v.get('position') or v['pos']}{v['mut']}"
    interfaces = v.get('interfaces') or v['interface']
    row = {}
    for p in ('AB', 'AC'):
        mu = read(name, p)
        row[p] = None if not (mu and wt[p]) else {k: mu[k] - wt[p][k] for k in mu}
    main = 'AC' if 'AC' in interfaces.replace('-', '').replace(' ', '').upper() else 'AB'
    r = row[main]
    f = lambda x: '' if x is None else f'{x:.1f}'
    print(','.join([name, interfaces, f(row['AB'] and row['AB']['dG']), f(row['AC'] and row['AC']['dG']),
                    f(r and r['Elec']), f(r and r['Vdw']), f(r and r['Solv'])]))
