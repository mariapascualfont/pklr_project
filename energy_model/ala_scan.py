#!/usr/bin/env python3
"""
Computational Ala-scanning of the interface residues (atom-removal approach).

For every interface residue of every chain pair, the side-chain atoms beyond CB
(and their hydrogens) are deleted, the interface energy of the pair is
recomputed with the same model as interface_energy.py, and

    ddG = E(mutant) - E(wild type)          (kcal/mol)

Positive ddG  -> the side chain stabilised the interface (hotspot if large).
Negative ddG  -> removing the side chain relaxes the interface (e.g. clashes).

One residue is mutated at a time, in ONE chain of the pair, and only the energy
of that pair is evaluated (A-B, A-C, B-D, C-D; pairs without interface are skipped).

  vdW, elec : exact. The energy is pairwise additive, so the change is minus the
              interaction of the removed atoms with the other chain.
  solvation : NACCESS is re-run on the mutant dimer and on the mutant chain alone
              (2 runs per mutation). Use --no-solv to skip it (fast, for testing).

Atom charges and vdW types of the remaining atoms are kept unchanged.

Usage:
  python3 ala_scan.py 2vgb_params.pdbqt ../interface_residues/interface_results/interface_residues_by_pair.csv \
      --vdw 2vgb_params.vdwprm --naccess /path/to/NACCESS/naccess --direct energy_results --jobs 4
"""
import argparse
import os
import re
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd
from Bio.PDB.NACCESS import NACCESS_atomic
from Bio.PDB.Structure import Structure

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'provided_files'))   # forcefield.py
import interface_energy as ie                              # noqa: E402

SKIP = {'ALA', 'GLY'}
# Atoms kept after the mutation: backbone, CB, and the hydrogens bonded to them.
KEEP = {'N', 'CA', 'C', 'O', 'OXT', 'CB', 'H', 'H1', 'H2', 'H3', 'HA'}


def is_kept(name):
    return name in KEEP or name.startswith('HB')


# ---- per-atom vdW / electrostatics ---------------------------------------
def atom_interaction(X, Y):
    """Per-atom (vdW, elec) of chain X and of chain Y against the other chain."""
    nx, ny = len(X['q']), len(Y['q'])
    vx, ex = np.zeros(nx), np.zeros(nx)
    vy, ey = np.zeros(ny), np.zeros(ny)
    for s, e in zip(X['starts'], X['ends']):          # residue blocks keep memory low
        r = np.linalg.norm(X['xyz'][s:e, None] - Y['xyz'][None], axis=2)
        ev = ie.lennard_jones(X['eps'][s:e, None], X['sig'][s:e, None], Y['eps'], Y['sig'], r)
        ee = ie.coulomb(X['q'][s:e, None], Y['q'], r)
        vx[s:e], ex[s:e] = ev.sum(axis=1), ee.sum(axis=1)
        vy += ev.sum(axis=0)
        ey += ee.sum(axis=0)
    return vx, ex, vy, ey


# ---- NACCESS on a mutated structure --------------------------------------
def asa_mutant(model, chains, mut_chain, mut_resnum, removed_names, naccess):
    """Per-atom ASA with only `chains` present and the side chain of one residue removed."""
    st = Structure('tmp')
    st.add(model.copy())
    sub = st[0]
    for ch in list(sub):
        if ch.id not in chains:
            sub.detach_child(ch.id)
    if mut_chain in chains:
        res = next(r for r in sub[mut_chain] if r.id[1] == mut_resnum)
        for n in removed_names:
            res.detach_child(n)
    for at in sub.get_atoms():
        if len(at.get_name()) < 4:
            at.fullname = (' ' + at.get_name()).ljust(4)
    NACCESS_atomic(sub, naccess_binary=naccess)
    return {(at.get_parent().get_parent().id, at.get_parent().id[1], at.get_id()):
            float(at.xtra.get('EXP_NACCESS', 0.0)) for at in sub.get_atoms()}


# ---- worker state (one copy per process) ----------------------------------
G = {}


def init_worker(pdbqt, vdw, naccess, no_solv):
    G['model'] = ie.load(pdbqt, vdw)
    G['naccess'] = naccess
    G['no_solv'] = no_solv
    G['cache'] = {}


def pair_baseline(cX, cY):
    """Per-atom wild-type interactions and wild-type solvation of a pair (cached)."""
    key = cX + cY
    if key not in G['cache']:
        model = G['model']
        X, Y = ie.chain_data(model[cX]), ie.chain_data(model[cY])
        vx, ex, vy, ey = atom_interaction(X, Y)
        b = dict(X=X, Y=Y, vx=vx, ex=ex, vy=vy, ey=ey)
        if not G['no_solv']:
            memo = {}
            dimer = ie.get_asa(model, [cX, cY], G['naccess'], memo)
            b['dimer'] = dimer
            b['alone_X'] = ie.get_asa(model, [cX], G['naccess'], memo)
            b['alone_Y'] = ie.get_asa(model, [cY], G['naccess'], memo)
            b['solv_X'] = ie.solvation(X, dimer, b['alone_X']).sum()
            b['solv_Y'] = ie.solvation(Y, dimer, b['alone_Y']).sum()
        G['cache'][key] = b
    return G['cache'][key]


def scan_one(task):
    """Ala-scan one residue: mutate in chain `mut` of the pair (mut, other)."""
    pair, mut, other, resnum = task
    model = G['model']
    b = pair_baseline(*pair.split('-'))
    cX = pair.split('-')[0]
    # chain that is mutated / the other one, in the baseline's X/Y labelling
    M, O = (b['X'], b['Y']) if mut == cX else (b['Y'], b['X'])
    vM, eM = (b['vx'], b['ex']) if mut == cX else (b['vy'], b['ey'])

    i = M['resnum'].index(resnum)
    s, e = M['starts'][i], M['ends'][i]
    names = [M['keys'][k][2] for k in range(s, e)]
    removed = [k for k, n in zip(range(s, e), names) if not is_kept(n)]
    removed_names = [M['keys'][k][2] for k in removed]

    out = dict(pair=pair, chain=mut, resnum=resnum, resname=M['resname'][i],
               n_removed=len(removed),
               ddG_vdw=-vM[removed].sum(), ddG_elec=-eM[removed].sum(), ddG_solv=np.nan)

    if not G['no_solv']:
        chains = [mut, other]
        dimer_m = asa_mutant(model, chains, mut, resnum, removed_names, G['naccess'])
        alone_m = asa_mutant(model, [mut], mut, resnum, removed_names, G['naccess'])
        sM = ie.solvation(M, dimer_m, alone_m).sum()
        alone_o = b['alone_Y'] if mut == cX else b['alone_X']
        sO = ie.solvation(O, dimer_m, alone_o).sum()
        wt = b['solv_X'] + b['solv_Y']
        out['ddG_solv'] = (sM + sO) - wt
    out['ddG_total'] = out['ddG_vdw'] + out['ddG_elec'] + (0 if G['no_solv'] else out['ddG_solv'])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('pdbqt')
    ap.add_argument('pairs_csv')
    ap.add_argument('--vdw', required=True)
    ap.add_argument('--naccess', default=next(
        (p for p in (HERE + '/soft/NACCESS/naccess', HERE + '/NACCESS/naccess')
         if os.path.exists(p)), 'naccess'))
    ap.add_argument('--direct', default=None,
                    help='folder with <pair>_residue_energies.csv (adds the direct dG_total column)')
    ap.add_argument('--outdir', default='ala_scan_results')
    ap.add_argument('--jobs', type=int, default=1)
    ap.add_argument('--no-solv', action='store_true', help='skip NACCESS (vdW + elec only)')
    ap.add_argument('--limit', type=int, default=None, help='only first N residues per chain (testing)')
    ap.add_argument('--hotspot', type=float, default=2.0, help='ddG threshold (kcal/mol)')
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    pairs = pd.read_csv(args.pairs_csv, sep=None, engine='python')
    resnames = {}
    tasks = []
    for _, row in pairs.iterrows():
        if str(row['Interface detected']).strip() != 'True':
            continue
        pair = str(row['Pair']).strip()
        cX, cY = pair.split('-')
        ifX = sorted({int(n) for n in re.findall(r'\d+', str(row['Residues chain 1']))})
        ifY = sorted({int(n) for n in re.findall(r'\d+', str(row['Residues chain 2']))})
        # pairs with a single contact residue (A-D, B-C) are not a real interface
        if len(ifX) < 3 and len(ifY) < 3:
            print(f'skipping {pair}: only {len(ifX)} interface residue(s)')
            continue
        if args.limit:
            ifX, ifY = ifX[:args.limit], ifY[:args.limit]
        tasks += [(pair, cX, cY, n) for n in ifX] + [(pair, cY, cX, n) for n in ifY]

    # drop Ala/Gly (nothing to remove); done after loading the model once
    model = ie.load(args.pdbqt, args.vdw)
    keep = []
    for t in tasks:
        res = next((r for r in model[t[1]] if r.id[1] == t[3]), None)
        if res is not None and res.get_resname() not in SKIP:
            keep.append(t)
    print(f'{len(keep)} mutations ({len(tasks) - len(keep)} Ala/Gly/missing skipped)')

    with Pool(args.jobs, initializer=init_worker,
              initargs=(args.pdbqt, args.vdw, args.naccess, args.no_solv)) as pool:
        results = []
        for k, r in enumerate(pool.imap(scan_one, keep, chunksize=1), 1):
            results.append(r)
            if k % 20 == 0 or k == len(keep):
                print(f'  {k}/{len(keep)} done', flush=True)

    df = pd.DataFrame(results)
    if args.direct:
        parts = []
        for pair in df['pair'].unique():
            d = pd.read_csv(os.path.join(args.direct, f'{pair}_residue_energies.csv'))
            d['pair'] = pair
            parts.append(d[['pair', 'chain', 'resnum', 'E_vdw', 'E_elec', 'dG_solv', 'dG_total']]
                         .rename(columns={c: 'direct_' + c for c in
                                          ('E_vdw', 'E_elec', 'dG_solv', 'dG_total')}))
        df = df.merge(pd.concat(parts), on=['pair', 'chain', 'resnum'], how='left')
    df.to_csv(os.path.join(args.outdir, 'ala_scan_all.csv'), index=False, float_format='%.4f')
    for pair, d in df.groupby('pair'):
        d.to_csv(os.path.join(args.outdir, f'{pair}_ala_scan.csv'), index=False, float_format='%.4f')
    hot = df[df['ddG_total'] >= args.hotspot].sort_values('ddG_total', ascending=False)
    hot.to_csv(os.path.join(args.outdir, 'hotspots.csv'), index=False, float_format='%.4f')
    print(f'\n{len(hot)} hotspots (ddG >= {args.hotspot} kcal/mol). Top 15:')
    print(hot.head(15)[['pair', 'chain', 'resnum', 'resname', 'ddG_vdw', 'ddG_elec',
                        'ddG_solv', 'ddG_total']].to_string(index=False))


if __name__ == '__main__':
    main()
