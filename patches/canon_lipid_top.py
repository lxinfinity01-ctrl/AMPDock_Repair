#!/usr/bin/env python3
"""Canonicalize PRODRG CNS top/param (lipid_topoaa smoke recipe v2):
1. canonicalize raw atom TYPES -> base types (word-boundary, top & param) FIRST,
2. rebuild MASS block (unique base types) before Residue,
3. dedup param entries by (cmd, types),
4. THEN rename atoms to X### (word-boundary; safe now types are base).
Usage: canon_lipid_top.py top param out_top out_param
"""
import re, sys

def main(top_in, par_in, top_out, par_out):
    top = open(top_in).read()
    par = open(par_in).read()

    tmap = {}
    for m in re.finditer(r'^MASS\s+(\S+)\s+\S+\s*!+\s*equivalent to\s+(\S+)', top, re.M):
        tmap[m.group(1)] = m.group(2)
    types_sorted = sorted(tmap, key=len, reverse=True)

    def canon_types(text):
        for t in types_sorted:
            text = re.sub(rf'(?<![\w:]){re.escape(t)}(?![\w:])', tmap[t], text)
        return text
    top = canon_types(top)
    par = canon_types(par)

    seen, new_mass = set(), []
    for m in re.finditer(r'^MASS\s+(\S+)\s+(\S+)', top, re.M):
        base, val = m.group(1), m.group(2)
        if base in seen:
            continue
        seen.add(base)
        new_mass.append(f' MASS {base} {val}')
    top = '\n'.join(l for l in top.splitlines() if not l.startswith('MASS '))
    par = '\n'.join(l for l in par.splitlines() if not l.startswith('MASS '))
    mass_block = '\n'.join(new_mass)
    top = re.sub(r'^(Residue\s)', mass_block + '\n\n\\1', top, count=1, flags=re.M)
    par = re.sub(r'^(Residue\s)', mass_block + '\n\n\\1', par, count=1, flags=re.M)

    def dedup(text):
        seen_keys, out = set(), []
        for line in text.splitlines():
            s = line.strip()
            if not s or s.startswith('!'):
                out.append(line); continue
            km = re.match(r'^(?:eval\s*\([^)]*\)\s*)?(BOND|ANGLE|NONBonded|NONBONDED|DIHedral|DIHEDRAL|IMPRoper|IMPR)\s+(.*)$', s)
            if not km:
                out.append(line); continue
            toks = km.group(2).split()
            ts = tuple(t for t in toks if not re.match(r'^[-\d.]+$', t) and t not in ('END',) and not t.startswith('$'))
            key = (km.group(1).upper(), ts)
            if key in seen_keys:
                continue
            seen_keys.add(key); out.append(line)
        return '\n'.join(out)
    par = dedup(par)

    # rename atom names in top: ATOM lines give the mapping; rewrite the
    # name field on ATOM lines and atom-name tokens on BOND/ANGLE/DIHEDRAL/
    # IMPROPER lines (RESIDUE geometry references atom NAMES; TYPE= values are
    # base types and stay untouched). Params contain only types -> untouched.
    atoms = re.findall(r'^\s*ATOM\s+(\S+)\s+TYPE', top, re.M)
    amap = {a: f'X{i:03d}' for i, a in enumerate(atoms, 1)}

    out_lines = []
    for line in top.splitlines():
        s = line.strip()
        first = s.split(' ', 1)[0] if s else ''
        if first in ('ATOM', 'BOND', 'ANGLE', 'DIHEDRAL', 'IMPROPER'):
            indent = line[:len(line) - len(line.lstrip())]
            trail = line[len(line.rstrip()):]
            toks = line.strip().split()
            if first == 'ATOM':
                toks[1] = amap.get(toks[1], toks[1])
            else:
                toks = [amap.get(t, t) for t in toks[1:]]
                toks = [first] + toks
            line = indent + '  '.join(toks) + trail
        out_lines.append(line)
    top = '\n'.join(out_lines)

    open(top_out, 'w').write(top + '\n')
    open(par_out, 'w').write(par + '\n')
    print(f'types merged: {len(tmap)} -> {len(new_mass)}; atoms renamed: {len(atoms)}')

if __name__ == '__main__':
    main(*sys.argv[1:5])
