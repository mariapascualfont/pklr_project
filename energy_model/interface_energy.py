#!/usr/bin/env python3
"""
Interaction energy across protein-protein interfaces, per residue.

  dG(A-B) = E_vdw + E_elec + dG_solv(A-B) - dG_solv(A) - dG_solv(B)

  E_vdw   Lennard-Jones, Lorentz-Berthelot (sigma mean, epsilon geometric)
  E_elec  Coulomb with Mehler-Solmajer dielectric (kcal/mol, Angstrom)
  dG_solv sum(fsrf * ASA) over all atoms; ASA from NACCESS on the A+B dimer
          and on each chain alone, so the interaction term is
          sum(fsrf * (ASA_dimer - ASA_alone))

Usage:
  python3 interface_energy.py file.pdbqt interface_pairs.csv --vdw file.vdwprm
"""
import argparse
import os
import re
import warnings

import numpy as np
import pandas as pd
from Bio.PDB.NACCESS import NACCESS_atomic
from Bio.PDB.PDBExceptions import PDBConstructionWarning
from Bio.PDB.PDBParser import PDBParser
from Bio.PDB.Structure import Structure

from forcefield import VdwParamset

HERE = os.path.dirname(os.path.abspath(__file__))


# ---- energy terms ---------------------------------------------------------
def dielectric(r):
    return 86.9525 / (1 + 7.7839 * np.exp(-0.3153 * r)) - 8.5525


def lennard_jones(eps_i, sig_i, eps_j, sig_j, r):
    eps, sig = np.sqrt(eps_i * eps_j), 0.5 * (sig_i + sig_j)
    s6 = (sig / r) ** 6
    return 4 * eps * (s6 * s6 - s6)


def coulomb(q_i, q_j, r):
    return 332.16 * q_i * q_j / (dielectric(r) * r)


# ---- loading --------------------------------------------------------------
def load(pdbqt, vdwprm):
    """Structure with charge and vdW parameters attached to every atom."""
    ff = VdwParamset(vdwprm)
    params = {}
    for line in open(pdbqt):
        if line.startswith(('ATOM', 'HETATM')):
            params[int(line[6:11])] = (float(line[69:76]), line[77:].strip())
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', PDBConstructionWarning)
        model = PDBParser(QUIET=True).get_structure('S', pdbqt)[0]
    for at in model.get_atoms():
        charge, atype = params[at.get_serial_number()]
        at.xtra['charge'] = charge
        at.xtra['vdw'] = ff.at_types[atype]
    return model


def chain_data(chain):
    """Atom arrays of a chain, atoms ordered by residue."""
    atoms, keys, starts, resnum, resname = [], [], [], [], []
    for res in chain:
        starts.append(len(atoms))
        resnum.append(res.id[1])
        resname.append(res.get_resname())
        for at in res:
            atoms.append(at)
            keys.append((chain.id, res.id[1], at.get_id()))
    starts = np.array(starts)
    return dict(keys=keys, starts=starts, ends=np.append(starts[1:], len(atoms)),
                resnum=resnum, resname=resname,
                xyz=np.array([a.coord for a in atoms]),
                q=np.array([a.xtra['charge'] for a in atoms]),
                eps=np.array([a.xtra['vdw'].eps for a in atoms]),
                sig=np.array([a.xtra['vdw'].sig for a in atoms]),
                fsrf=np.array([a.xtra['vdw'].fsrf for a in atoms]))


# ---- vdW + electrostatics -------------------------------------------------
def interaction(X, Y):
    """Per-residue (vdW, elec) of chain X and of chain Y against the other chain."""
    vdw_x, elec_x = [], []
    vdw_y, elec_y = np.zeros(len(Y['q'])), np.zeros(len(Y['q']))
    for s, e in zip(X['starts'], X['ends']):
        r = np.linalg.norm(X['xyz'][s:e, None] - Y['xyz'][None], axis=2)
        ev = lennard_jones(X['eps'][s:e, None], X['sig'][s:e, None], Y['eps'], Y['sig'], r)
        ee = coulomb(X['q'][s:e, None], Y['q'], r)
        vdw_x.append(ev.sum())
        elec_x.append(ee.sum())
        vdw_y += ev.sum(axis=0)
        elec_y += ee.sum(axis=0)
    return (np.array(vdw_x), np.array(elec_x),
            np.add.reduceat(vdw_y, Y['starts']), np.add.reduceat(elec_y, Y['starts']))


# ---- solvation ------------------------------------------------------------
def get_asa(model, chains, naccess, memo):
    """Per-atom ASA with only `chains` present (results kept in memo)."""
    name = ''.join(chains)
    if name not in memo:
        st = Structure('tmp')          # NACCESS wrapper needs model.get_parent()
        st.add(model.copy())
        sub = st[0]
        for ch in list(sub):
            if ch.id not in chains:
                sub.detach_child(ch.id)
        for at in sub.get_atoms():     # standard PDB column alignment of names
            if len(at.get_name()) < 4:
                at.fullname = (' ' + at.get_name()).ljust(4)
        print(f"  NACCESS on chain(s) {name} ...", flush=True)
        NACCESS_atomic(sub, naccess_binary=naccess)
        memo[name] = {(at.get_parent().get_parent().id, at.get_parent().id[1], at.get_id()):
                      float(at.xtra.get('EXP_NACCESS', 0.0)) for at in sub.get_atoms()}
    return memo[name]


def solvation(C, asa_dimer, asa_alone):
    """Per-residue sum of fsrf * (ASA dimer - ASA chain alone)."""
    d = np.array([asa_dimer.get(k, 0.0) - asa_alone.get(k, 0.0) for k in C['keys']])
    return np.add.reduceat(C['fsrf'] * d, C['starts'])


# ---- one chain pair -------------------------------------------------------
def analyze(model, pair, cX, cY, ifX, ifY, naccess, memo, outdir):
    print(f"\n== Pair {pair} ==")
    X, Y = chain_data(model[cX]), chain_data(model[cY])
    vx, ex, vy, ey = interaction(X, Y)
    dimer = get_asa(model, [cX, cY], naccess, memo)
    sx = solvation(X, dimer, get_asa(model, [cX], naccess, memo))
    sy = solvation(Y, dimer, get_asa(model, [cY], naccess, memo))

    rows = []
    for C, chain, v, e, s, iface in ((X, cX, vx, ex, sx, ifX), (Y, cY, vy, ey, sy, ifY)):
        for i in range(len(v)):
            rows.append(dict(chain=chain, resnum=C['resnum'][i], resname=C['resname'][i],
                             in_interface=C['resnum'][i] in iface, E_vdw=v[i], E_elec=e[i],
                             dG_solv=s[i], dG_total=v[i] + e[i] + s[i]))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(outdir, f"{pair}_residue_energies.csv"), index=False, float_format='%.4f')

    # Totals. vdW/elec: each pair of atoms is counted once, so use chain X's sum.
    mX = np.array([n in ifX for n in X['resnum']])
    mY = np.array([n in ifY for n in Y['resnum']])
    tot = dict(pair=pair, E_vdw=vx.sum(), E_elec=ex.sum(), dG_solv=sx.sum() + sy.sum())
    tot['dG_total'] = tot['E_vdw'] + tot['E_elec'] + tot['dG_solv']
    # Interface residues only (vdW/elec averaged over both chains' views)
    tot['dG_interface'] = (0.5 * (vx[mX].sum() + vy[mY].sum() + ex[mX].sum() + ey[mY].sum())
                           + sx[mX].sum() + sy[mY].sum())
    tot['fraction_interface'] = tot['dG_interface'] / tot['dG_total']
    print(f"  vdW {tot['E_vdw']:.2f}  elec {tot['E_elec']:.2f}  solv {tot['dG_solv']:.2f}"
          f"  ->  dG = {tot['dG_total']:.2f} kcal/mol")
    print(f"  interface residues carry {100 * tot['fraction_interface']:.0f}% of it")
    return tot


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('pdbqt')
    ap.add_argument('pairs_csv')
    ap.add_argument('--vdw', required=True, help='vdwprm file made with the PDBQT')
    ap.add_argument('--naccess', default=next(
        (p for p in (HERE + '/soft/NACCESS/naccess', HERE + '/NACCESS/naccess')
         if os.path.exists(p)), 'naccess'))
    ap.add_argument('--outdir', default='results')
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    model = load(args.pdbqt, args.vdw)
    pairs = pd.read_csv(args.pairs_csv, sep=None, engine='python')
    memo, summary = {}, []
    for _, row in pairs.iterrows():
        if str(row['Interface detected']).strip() != 'True':
            continue
        pair = str(row['Pair']).strip()
        cX, cY = pair.split('-')
        ifX = {int(n) for n in re.findall(r'\d+', str(row['Residues chain 1']))}
        ifY = {int(n) for n in re.findall(r'\d+', str(row['Residues chain 2']))}
        summary.append(analyze(model, pair, cX, cY, ifX, ifY, args.naccess, memo, args.outdir))
    out = pd.DataFrame(summary)
    out.to_csv(os.path.join(args.outdir, 'summary.csv'), index=False, float_format='%.3f')
    print('\n', out.to_string(index=False, float_format=lambda v: f'{v:9.2f}'))


if __name__ == '__main__':
    main()