#!/usr/bin/env python3
"""
Specific interactions (salt bridges, H-bonds, hydrophobic contacts) of the
Ala-scanning hotspots, plus a PyMOL script that draws them.

For every chain pair, the hotspots are the residues with ddG_total >= --ddg in
ala_scan_all.csv. For each hotspot, all atoms of the OTHER chain of the pair
that are close enough are classified with simple distance criteria:

  salt bridge : Lys NZ / Arg NE,NH1,NH2  with  Asp OD1,OD2 / Glu OE1,OE2   <= 4.0 A
  H-bond      : donor N/O ... acceptor N/O   <= 3.5 A and D-H...A angle >= 120 deg
                (hydrogens are taken from the pdbqt file)
  hydrophobic : side-chain C atoms of Ala, Val, Leu, Ile, Met, Phe, Trp, Pro   <= 4.5 A

Residues with a very negative ddG (<= --clash, i.e. steric clashes) get their
shortest contacts with the other chain listed.

Outputs in --outdir:
  <pair>_interactions_atoms.csv    one row per atom pair
  <pair>_hotspot_summary.csv       one row per hotspot (ddG + interactions)
  <pair>_clash_contacts.csv        shortest contacts of the clash residues
  2vgb_pymol.pdb                   heavy-atom copy of the pdbqt, for PyMOL
  show_hotspots_<pair>.pml         PyMOL script (scenes: salt, hbond, hydrophobic, clash, + one per focus residue)

Usage:
  python3 specific_interactions.py 2vgb_params.pdbqt ala_scan_results/ala_scan_all.csv --pairs A-C A-B
"""
import argparse
import os

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

POS = {('LYS', 'NZ'), ('ARG', 'NE'), ('ARG', 'NH1'), ('ARG', 'NH2')}
NEG = {('ASP', 'OD1'), ('ASP', 'OD2'), ('GLU', 'OE1'), ('GLU', 'OE2')}
DONORS = {('ARG', 'NE'), ('ARG', 'NH1'), ('ARG', 'NH2'), ('ASN', 'ND2'), ('GLN', 'NE2'),
          ('HIE', 'ND1'), ('HIE', 'NE2'), ('LYS', 'NZ'), ('SER', 'OG'), ('THR', 'OG1'),
          ('TYR', 'OH'), ('TRP', 'NE1')}
ACCEPTORS = {('ASP', 'OD1'), ('ASP', 'OD2'), ('GLU', 'OE1'), ('GLU', 'OE2'), ('ASN', 'OD1'),
             ('GLN', 'OE1'), ('SER', 'OG'), ('THR', 'OG1'), ('TYR', 'OH'),
             ('HIE', 'ND1'), ('HIE', 'NE2')}
HYDROPHOBIC = {'ALA', 'VAL', 'LEU', 'ILE', 'MET', 'PHE', 'TRP', 'PRO'}
CUT_SALT, CUT_HB, CUT_HYD, ANGLE_HB = 4.0, 3.5, 4.5, 120.0
CHAIN_COLOR = {'A': 'tv_red', 'B': 'tv_blue', 'C': 'tv_green', 'D': 'tv_yellow'}


def is_h(name):
    return name.lstrip('0123456789').startswith('H')


def is_donor(resn, name):
    return name == 'N' and resn != 'PRO' or (resn, name) in DONORS


def is_acceptor(resn, name):
    return name in ('O', 'OXT') or (resn, name) in ACCEPTORS


def read_atoms(pdbqt):
    rows = []
    for line in open(pdbqt):
        if line.startswith(('ATOM', 'HETATM')):
            rows.append((line[12:16].strip(), line[17:20].strip(), line[21], int(line[22:26]),
                         float(line[30:38]), float(line[38:46]), float(line[46:54]), line))
    df = pd.DataFrame(rows, columns=['name', 'resn', 'chain', 'resi', 'x', 'y', 'z', 'line'])
    df['h'] = df['name'].map(is_h)
    return df


def write_pymol_pdb(atoms, path):
    with open(path, 'w') as f:
        for _, a in atoms[~atoms['h']].iterrows():
            elem = a['name'].lstrip('0123456789')[0]
            f.write(a['line'][:54] + '  1.00  0.00' + ' ' * 10 + elem.rjust(2) + '\n')
        f.write('END\n')


def hbond_angle(D, H, A):
    v1, v2 = D - H, A - H
    c = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


def find_interactions(atoms, pair, hotspots):
    """Atom-level interactions between each hotspot residue and the other chain of the pair."""
    c1, c2 = pair.split('-')
    heavy = atoms[~atoms['h']]
    trees, sub = {}, {}
    for c in (c1, c2):
        sub[c] = heavy[heavy['chain'] == c].reset_index(drop=True)
        trees[c] = cKDTree(sub[c][['x', 'y', 'z']].to_numpy())
    recs = []
    for chain, resi in hotspots:
        other = c2 if chain == c1 else c1
        q = sub[chain][sub[chain]['resi'] == resi]
        for _, a in q.iterrows():
            xa = np.array([a['x'], a['y'], a['z']])
            for j in trees[other].query_ball_point(xa, CUT_HYD):
                b = sub[other].iloc[j]
                d = float(np.linalg.norm(xa - np.array([b['x'], b['y'], b['z']])))
                ka, kb = (a['resn'], a['name']), (b['resn'], b['name'])
                typ = None
                if d <= CUT_SALT and ((ka in POS and kb in NEG) or (ka in NEG and kb in POS)):
                    typ = 'salt bridge'
                else:
                    for don, acc in ((a, b), (b, a)):
                        if d <= CUT_HB and is_donor(don['resn'], don['name']) and \
                                is_acceptor(acc['resn'], acc['name']):
                            hs = atoms[(atoms['chain'] == don['chain']) & (atoms['resi'] == don['resi'])
                                       & atoms['h']]
                            D = np.array([don['x'], don['y'], don['z']])
                            Aa = np.array([acc['x'], acc['y'], acc['z']])
                            for _, h in hs.iterrows():
                                H = np.array([h['x'], h['y'], h['z']])
                                if np.linalg.norm(H - D) < 1.3 and hbond_angle(D, H, Aa) >= ANGLE_HB:
                                    typ = 'H-bond'
                                    break
                        if typ:
                            break
                if typ is None and d <= CUT_HYD and a['resn'] in HYDROPHOBIC and \
                        b['resn'] in HYDROPHOBIC and a['name'].startswith('C') and \
                        b['name'].startswith('C') and a['name'] not in ('C', 'CA') and \
                        b['name'] not in ('C', 'CA'):
                    typ = 'hydrophobic'
                if typ:
                    recs.append(dict(pair=pair, type=typ, hot_chain=chain, hot_resi=int(resi),
                                     hot_resn=a['resn'], hot_atom=a['name'],
                                     partner_chain=other, partner_resi=int(b['resi']),
                                     partner_resn=b['resn'], partner_atom=b['name'],
                                     distance=round(d, 2)))
    df = pd.DataFrame(recs)
    if len(df):
        # a contact between two hotspots is found twice (once from each side): keep one
        key = df.apply(lambda r: tuple(sorted([(r.hot_chain, r.hot_resi, r.hot_atom),
                                               (r.partner_chain, r.partner_resi, r.partner_atom)]))
                       + (r.type,), axis=1)
        df = df[~key.duplicated()].reset_index(drop=True)
    return df


def clash_contacts(atoms, pair, chain, resi, n=5):
    c1, c2 = pair.split('-')
    other = c2 if chain == c1 else c1
    heavy = atoms[~atoms['h']]
    tree = cKDTree(heavy[heavy['chain'] == other][['x', 'y', 'z']].to_numpy())
    oth = heavy[heavy['chain'] == other].reset_index(drop=True)
    q = heavy[(heavy['chain'] == chain) & (heavy['resi'] == resi)]
    d, j = tree.query(q[['x', 'y', 'z']].to_numpy())
    rows = [dict(pair=pair, chain=chain, resi=resi, resn=q.iloc[i]['resn'], atom=q.iloc[i]['name'],
                 partner_chain=other, partner_resi=int(oth.iloc[j[i]]['resi']),
                 partner_resn=oth.iloc[j[i]]['resn'], partner_atom=oth.iloc[j[i]]['name'],
                 distance=round(float(d[i]), 2)) for i in range(len(q))]
    return sorted(rows, key=lambda r: r['distance'])[:n]


# ---- PyMOL -----------------------------------------------------------------
def at(chain, resi, name):
    return f'(pklr and chain {chain} and resi {resi} and name {name})'


def res_sel(pairs):
    """Selection string for a set of (chain, resi)."""
    by = {}
    for c, r in sorted(set(pairs)):
        by.setdefault(c, []).append(str(r))
    return ' or '.join(f'(pklr and chain {c} and resi {"+".join(rs)})' for c, rs in by.items())


def write_pml(path, pair, pdb_name, hot, inter, clash, focus):
    c1, c2 = pair.split('-')
    L = [f'# PyMOL script for pair {pair}: hotspots and their specific interactions',
         '# Run it with:  @show_hotspots_%s.pml  in the PyMOL command line (after cd to this folder)' % pair,
         '# Scenes: sc_salt, sc_hbond, sc_hydrophobic, sc_clash (all contacts) and one sc_<chain><resi> per focus residue',
         'reinitialize', f'load {pdb_name}, pklr', 'bg_color white', 'hide everything',
         f'show cartoon, chain {c1}+{c2}']
    for c in (c1, c2):
        L.append(f'color {CHAIN_COLOR[c]}, chain {c}')
    L += ['util.cnc pklr', 'set cartoon_transparency, 0.6', 'set depth_cue, 0', 'set ray_trace_fog, 0',
          'set label_color, black', 'set label_size, 16', 'set label_outline_color, white',
          'set label_position, (0, 0, 4)', 'set dash_gap, 0.3', 'set dash_radius, 0.08',
          'set stick_radius, 0.2', 'set ray_opaque_background, on', '']

    L.append(f'select hot, {res_sel(hot)}')
    styles = {'salt bridge': ('salt', 'magenta', True), 'H-bond': ('hbond', 'orange', True),
              'hydrophobic': ('hydrophobic', 'gray50', False)}
    scenes = []          # (short name, scene name, distance objects, selection)

    def closest_per_residue_pair(d):
        return d.sort_values('distance').drop_duplicates(
            ['hot_chain', 'hot_resi', 'partner_chain', 'partner_resi'])

    for typ, (short, color, lab) in styles.items():
        d = inter[inter['type'] == typ] if len(inter) else inter
        if not len(d):
            continue
        if typ == 'hydrophobic':   # one dashed line per residue pair (the closest atoms)
            d = closest_per_residue_pair(d)
        for _, r in d.iterrows():
            L.append(f'distance dist_{short}, {at(r.hot_chain, r.hot_resi, r.hot_atom)}, '
                     f'{at(r.partner_chain, r.partner_resi, r.partner_atom)}')
        L.append(f'color {color}, dist_{short}')
        if not lab:
            L.append(f'hide labels, dist_{short}')
        involved = list(zip(d.hot_chain, d.hot_resi)) + list(zip(d.partner_chain, d.partner_resi))
        L.append(f'select sel_{short}, {res_sel(involved)}')
        scenes.append((short, f'sc_{short}', [f'dist_{short}'], f'sel_{short}'))

    for fc, fr in focus:       # one scene per focus residue: only its own contacts
        if not len(inter):
            break
        m = inter[((inter.hot_chain == fc) & (inter.hot_resi == fr)) |
                  ((inter.partner_chain == fc) & (inter.partner_resi == fr))]
        if not len(m):
            continue
        tag = f'{fc}{fr}'
        objs, partners = [], [(fc, fr)]
        pol, hyd = m[m['type'] != 'hydrophobic'], m[m['type'] == 'hydrophobic']
        for _, r in pol.iterrows():
            L.append(f'distance dist_f{tag}, {at(r.hot_chain, r.hot_resi, r.hot_atom)}, '
                     f'{at(r.partner_chain, r.partner_resi, r.partner_atom)}')
            partners += [(r.hot_chain, r.hot_resi), (r.partner_chain, r.partner_resi)]
        if len(pol):
            L.append(f'color magenta, dist_f{tag}')
            objs.append(f'dist_f{tag}')
        if len(hyd):
            for _, r in closest_per_residue_pair(hyd).iterrows():
                L.append(f'distance dist_f{tag}_h, {at(r.hot_chain, r.hot_resi, r.hot_atom)}, '
                         f'{at(r.partner_chain, r.partner_resi, r.partner_atom)}')
                partners += [(r.hot_chain, r.hot_resi), (r.partner_chain, r.partner_resi)]
            L += [f'color gray50, dist_f{tag}_h', f'hide labels, dist_f{tag}_h']
            objs.append(f'dist_f{tag}_h')
        L.append(f'select foc_{tag}, {res_sel(partners)}')
        scenes.append((f'focus {tag}', f'sc_{tag}', objs, f'foc_{tag}'))

    if clash:
        for r in clash:
            L.append(f'distance dist_clash, {at(r["chain"], r["resi"], r["atom"])}, '
                     f'{at(r["partner_chain"], r["partner_resi"], r["partner_atom"])}')
        L.append('color black, dist_clash')
        L.append('select sel_clash, ' + res_sel([(r['chain'], r['resi']) for r in clash] +
                                                [(r['partner_chain'], r['partner_resi']) for r in clash]))
        scenes.append(('clash', 'sc_clash', ['dist_clash'], 'sel_clash'))
    L.append('')
    all_d = sorted({o for _, _, objs, _ in scenes for o in objs})
    for short, name, objs, sel in scenes:
        L.append(f'# ---- scene: {short}')
        L += [f'disable {dn}' for dn in all_d]
        L += [f'enable {o}' for o in objs]
        L += ['hide sticks', 'hide labels, pklr', f'show sticks, {sel}',
              f'label {sel} and name CA, "%s%s:%s" % (resn, resi, chain)',
              f'zoom {sel}, 4', f'scene {name}, store', '']
    if scenes:
        L.append(f'scene {scenes[0][1]}, recall')
    first = scenes[0][1] if scenes else 'sc_salt'
    L += ['', '# To save a figure (choose a scene, rotate/zoom, then):',
          f'#   png fig_{pair}_{first[3:]}.png, width=1800, height=1400, dpi=300, ray=1']
    open(path, 'w').write('\n'.join(L) + '\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('pdbqt')
    ap.add_argument('ala_scan_csv')
    ap.add_argument('--pairs', nargs='+', default=['A-C', 'A-B'])
    ap.add_argument('--ddg', type=float, default=5.0, help='hotspot threshold (kcal/mol)')
    ap.add_argument('--clash', type=float, default=-20.0, help='ddG below this = clash residue')
    ap.add_argument('--focus', nargs='*', default=None,
                    help='residues for focus scenes, e.g. C:348 A:350 (default: the 3 top hotspots per pair)')
    ap.add_argument('--outdir', default='interaction_results')
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    atoms = read_atoms(args.pdbqt)
    scan = pd.read_csv(args.ala_scan_csv)
    write_pymol_pdb(atoms, os.path.join(args.outdir, '2vgb_pymol.pdb'))

    for pair in args.pairs:
        s = scan[scan['pair'] == pair]
        hot = list(zip(s[s['ddG_total'] >= args.ddg]['chain'], s[s['ddG_total'] >= args.ddg]['resnum']))
        cl = s[s['ddG_total'] <= args.clash]
        inter = find_interactions(atoms, pair, hot)
        inter.to_csv(os.path.join(args.outdir, f'{pair}_interactions_atoms.csv'), index=False)

        rows = []
        for _, h in s[s['ddG_total'] >= args.ddg].sort_values('ddG_total', ascending=False).iterrows():
            m = inter[((inter.hot_chain == h.chain) & (inter.hot_resi == h.resnum)) |
                      ((inter.partner_chain == h.chain) & (inter.partner_resi == h.resnum))] \
                if len(inter) else inter
            def desc(typ):
                out = []
                for _, r in m[m['type'] == typ].iterrows():
                    own = (r.hot_chain, r.hot_resi) == (h.chain, h.resnum)
                    pc, pr, pn = ((r.partner_chain, r.partner_resi, r.partner_resn) if own
                                  else (r.hot_chain, r.hot_resi, r.hot_resn))
                    a1, a2 = ((r.hot_atom, r.partner_atom) if own else (r.partner_atom, r.hot_atom))
                    out.append((f'{pn}{pr}({pc}) {a1}-{a2} {r.distance:.1f}A', r.distance))
                return out
            salt, hb, hy = desc('salt bridge'), desc('H-bond'), desc('hydrophobic')
            hyd_res = sorted({x[0].split()[0] for x in hy})
            rows.append(dict(pair=pair, chain=h.chain, resnum=h.resnum, resname=h.resname,
                             ddG_vdw=h.ddG_vdw, ddG_elec=h.ddG_elec, ddG_solv=h.ddG_solv,
                             ddG_total=h.ddG_total, n_salt=len(salt), n_hbond=len(hb),
                             n_hydrophobic_atom_contacts=len(hy),
                             salt_bridges='; '.join(x[0] for x in salt),
                             hbonds='; '.join(x[0] for x in hb),
                             hydrophobic_partners=', '.join(hyd_res)))
        summ = pd.DataFrame(rows)
        summ.to_csv(os.path.join(args.outdir, f'{pair}_hotspot_summary.csv'), index=False,
                    float_format='%.2f')

        clash = []
        for _, r in cl.iterrows():
            clash += clash_contacts(atoms, pair, r.chain, int(r.resnum), n=2)
        seen, uniq = set(), []      # the same contact is found from both residues: keep one
        for c in clash:
            k = frozenset([(c['chain'], c['resi'], c['atom']),
                           (c['partner_chain'], c['partner_resi'], c['partner_atom'])])
            if k not in seen:
                seen.add(k)
                uniq.append(c)
        clash = uniq
        pd.DataFrame(clash).to_csv(os.path.join(args.outdir, f'{pair}_clash_contacts.csv'), index=False)

        if args.focus is not None:
            focus = [(f.split(':')[0], int(f.split(':')[1])) for f in args.focus
                     if f.split(':')[0] in pair.split('-')]
        else:   # 3 strongest hotspots with different residue numbers
            focus, seen = [], set()
            for _, h in s[s['ddG_total'] >= args.ddg].sort_values('ddG_total', ascending=False).iterrows():
                if h.resnum not in seen and len(focus) < 3:
                    seen.add(h.resnum)
                    focus.append((h.chain, int(h.resnum)))
        write_pml(os.path.join(args.outdir, f'show_hotspots_{pair}.pml'), pair, '2vgb_pymol.pdb',
                  hot, inter, clash, focus)

        print(f'\n== {pair}: {len(hot)} hotspots (ddG >= {args.ddg}) ==')
        print(inter['type'].value_counts().to_string() if len(inter) else 'no interactions')
        print(summ[['chain', 'resnum', 'resname', 'ddG_total', 'n_salt', 'n_hbond',
                    'n_hydrophobic_atom_contacts']].to_string(index=False))
        if clash:
            print(f'clash residues: {sorted({(c["chain"], c["resi"]) for c in clash})}')
            print(pd.DataFrame(clash).head(8).to_string(index=False))


if __name__ == '__main__':
    main()
