#!/usr/bin/env python3
"""
Plots from the output of interface_energy.py.

Reads  <results>/summary.csv  and  <results>/<pair>_residue_energies.csv
Writes (PNG, in --outdir):
  1_summary_components.png     vdW, electrostatics, solvation and total per pair
  2_residues_<pair>.png        per-residue components, interface residues
  3_interface_share.png        share of each term carried by the interface residues
  4_hotspots.png               most favourable residues of each pair

Pairs with |dG_total| < --min-dg (kcal/mol) are left out of plots 2-4: they have
no real interface and their ratios are meaningless.

Usage:
  python3 visualize_energies.py results --outdir figures
"""
import argparse
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

TERMS = [('E_vdw', 'van der Waals', '#4c72b0'),
         ('E_elec', 'Electrostatics', '#dd8452'),
         ('dG_solv', 'Solvation', '#55a868')]
CHAIN_COLORS = {'A': '#4c72b0', 'B': '#dd8452', 'C': '#55a868', 'D': '#c44e52'}


def plot_summary(summary, path):
    """Grouped bars: the terms largely cancel, so show all of them."""
    x, w = np.arange(len(summary)), 0.2
    fig, ax = plt.subplots(figsize=(8, 4.5))
    for k, (col, label, color) in enumerate(TERMS):
        ax.bar(x + (k - 1.5) * w, summary[col], w, label=label, color=color)
    ax.bar(x + 1.5 * w, summary['dG_total'], w, label='Total dG', color='#333333')
    ax.axhline(0, color='black', lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(summary['pair'])
    ax.set_xlabel('Chain pair')
    ax.set_ylabel('Energy (kcal/mol)')
    ax.set_title('Interaction energy across each interface')
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_residues(df, pair, path):
    """Per-residue components for the interface residues of both chains."""
    chains = list(df['chain'].unique())
    fig, axes = plt.subplots(len(chains), 1, figsize=(11, 3.8 * len(chains)), sharey=True)
    for ax, chain in zip(np.atleast_1d(axes), chains):
        d = df[(df['chain'] == chain) & df['in_interface']].sort_values('resnum')
        x, w = np.arange(len(d)), 0.27
        for k, (col, label, color) in enumerate(TERMS):
            ax.bar(x + (k - 1) * w, d[col], w, label=label, color=color)
        ax.plot(x, d['dG_total'], 'ko', ms=3, label='Total')
        ax.axhline(0, color='black', lw=0.8)
        ax.set_xticks(x)
        ax.set_xticklabels(d['resname'] + d['resnum'].astype(str), rotation=90, fontsize=7)
        ax.set_ylabel('kcal/mol')
        ax.set_title(f'Pair {pair}: chain {chain} interface residues')
    np.atleast_1d(axes)[0].legend(frameon=False, ncol=4)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_shares(frames, path):
    """Fraction of each energy term that comes from interface residues.
    Values close to 1 mean the interface captures that term."""
    rows = []
    for pair, df in frames.items():
        inside = df[df['in_interface']]
        net = lambda d: 0.5 * (d['E_vdw'] + d['E_elec']).sum() + d['dG_solv'].sum()
        rows.append({'pair': pair,
                     'van der Waals': inside['E_vdw'].sum() / df['E_vdw'].sum(),
                     'Electrostatics': inside['E_elec'].sum() / df['E_elec'].sum(),
                     'Solvation': inside['dG_solv'].sum() / df['dG_solv'].sum(),
                     'Total dG': net(inside) / net(df)})
    shares = pd.DataFrame(rows).set_index('pair')
    colors = [c for _, _, c in TERMS] + ['#333333']
    ax = shares.plot.bar(figsize=(8, 4.5), color=colors, width=0.8, rot=0)
    ax.axhline(1, color='black', ls='--', lw=0.8)
    ax.set_xlabel('Chain pair')
    ax.set_ylabel('Fraction carried by interface residues')
    ax.set_title('How much of the energy does the distance-based interface capture?')
    ax.legend(frameon=False, fontsize=8)
    ax.figure.tight_layout()
    ax.figure.savefig(path, dpi=200)
    plt.close(ax.figure)


def plot_hotspots(frames, path, n=10):
    """The n most favourable interface residues of each pair (both chains)."""
    ncols = 2
    nrows = int(np.ceil(len(frames) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(10, 3.6 * nrows), squeeze=False)
    for ax, (pair, df) in zip(axes.flat, frames.items()):
        top = df[df['in_interface']].nsmallest(n, 'dG_total').iloc[::-1]
        labels = top['chain'] + ':' + top['resname'] + top['resnum'].astype(str)
        ax.barh(labels, top['dG_total'], color=[CHAIN_COLORS.get(c, 'grey') for c in top['chain']])
        ax.axvline(0, color='black', lw=0.8)
        ax.set_title(f'Pair {pair}')
        ax.set_xlabel('dG_total (kcal/mol)')
    for ax in axes.flat[len(frames):]:
        ax.axis('off')
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('results', help='folder written by interface_energy.py')
    ap.add_argument('--outdir', default='figures')
    ap.add_argument('--min-dg', dest='min_dg', type=float, default=5.0,
                    help='skip pairs with |dG_total| below this in plots 2-4')
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    summary = pd.read_csv(os.path.join(args.results, 'summary.csv'))
    plot_summary(summary, os.path.join(args.outdir, '1_summary_components.png'))

    strong = summary[summary['dG_total'].abs() >= args.min_dg]['pair']
    frames = {p: pd.read_csv(os.path.join(args.results, f'{p}_residue_energies.csv'))
              for p in strong}
    print('Pairs plotted in detail:', ', '.join(frames) or 'none')
    if not frames:
        return
    for pair, df in frames.items():
        plot_residues(df, pair, os.path.join(args.outdir, f'2_residues_{pair}.png'))
    plot_shares(frames, os.path.join(args.outdir, '3_interface_share.png'))
    plot_hotspots(frames, os.path.join(args.outdir, '4_hotspots.png'))
    print('Figures written to', args.outdir)


if __name__ == '__main__':
    main()