#!/usr/bin/env python3
"""
Plots from the output of ala_scan.py.

Reads  <results>/ala_scan_all.csv  and writes (PNG, in --outdir):
  1_ddG_<pair>.png          ddG per interface residue (vdW, elec, solv stacked)
  2_ala_vs_direct.png       Ala-scan ddG vs minus the direct per-residue dG_total
  3_top_hotspots.png        the residues with the largest ddG, per pair

Usage:
  python3 visualize_ala_scan.py ala_scan_results --outdir ala_scan_figures
"""
import argparse
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

TERMS = [('ddG_vdw', 'van der Waals', '#4c72b0'),
         ('ddG_elec', 'Electrostatics', '#dd8452'),
         ('ddG_solv', 'Solvation', '#55a868')]
CHAIN_COLORS = {'A': '#4c72b0', 'B': '#dd8452', 'C': '#55a868', 'D': '#c44e52'}


def plot_pair(df, pair, path):
    chains = sorted(df['chain'].unique())
    fig, axes = plt.subplots(len(chains), 1, figsize=(11, 3.8 * len(chains)), sharey=True)
    for ax, chain in zip(np.atleast_1d(axes), chains):
        d = df[df['chain'] == chain].sort_values('resnum')
        x = np.arange(len(d))
        pos, neg = np.zeros(len(d)), np.zeros(len(d))
        for col, label, color in TERMS:
            v = d[col].fillna(0).to_numpy()
            base = np.where(v >= 0, pos, neg)
            ax.bar(x, v, bottom=base, label=label, color=color)
            pos += np.where(v >= 0, v, 0)
            neg += np.where(v < 0, v, 0)
        ax.plot(x, d['ddG_total'], 'k.', label='Total ddG')
        ax.axhline(0, color='black', lw=0.8)
        ax.set_xticks(x)
        ax.set_xticklabels([f'{r}{n}' for r, n in zip(d['resname'], d['resnum'])],
                           rotation=90, fontsize=7)
        ax.set_ylabel('ddG (kcal/mol)')
        ax.set_title(f'Pair {pair}, residue mutated in chain {chain}')
    np.atleast_1d(axes)[0].legend(frameon=False, ncol=4)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_vs_direct(df, path):
    d = df.dropna(subset=['direct_dG_total', 'ddG_total'])
    x = -d['direct_dG_total']
    fig, ax = plt.subplots(figsize=(5.5, 5))
    for pair, g in d.groupby('pair'):
        ax.scatter(-g['direct_dG_total'], g['ddG_total'], s=14, label=pair, alpha=0.8)
    lim = [min(x.min(), d['ddG_total'].min()), max(x.max(), d['ddG_total'].max())]
    ax.plot(lim, lim, color='grey', lw=0.8, ls='--')
    r = np.corrcoef(x, d['ddG_total'])[0, 1]
    ax.set_title(f'Ala-scan vs direct energy (Pearson r = {r:.2f}, n = {len(d)})')
    ax.set_xlabel('- direct dG_total of the residue (kcal/mol)')
    ax.set_ylabel('Ala-scan ddG (kcal/mol)')
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return r


def plot_top(df, path, n=12):
    pairs = sorted(df['pair'].unique())
    fig, axes = plt.subplots(1, len(pairs), figsize=(3.6 * len(pairs), 4.2), sharex=True)
    for ax, pair in zip(np.atleast_1d(axes), pairs):
        d = df[df['pair'] == pair].nlargest(n, 'ddG_total').iloc[::-1]
        labels = [f'{c}:{r}{k}' for c, r, k in zip(d['chain'], d['resname'], d['resnum'])]
        ax.barh(labels, d['ddG_total'], color=[CHAIN_COLORS[c] for c in d['chain']])
        ax.set_title(pair)
        ax.set_xlabel('ddG (kcal/mol)')
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('results')
    ap.add_argument('--outdir', default='ala_scan_figures')
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    df = pd.read_csv(os.path.join(args.results, 'ala_scan_all.csv'))
    for pair, d in df.groupby('pair'):
        plot_pair(d, pair, os.path.join(args.outdir, f'1_ddG_{pair}.png'))
    if 'direct_dG_total' in df:
        r = plot_vs_direct(df, os.path.join(args.outdir, '2_ala_vs_direct.png'))
        print(f'Pearson r (Ala-scan vs direct) = {r:.3f}')
    plot_top(df, os.path.join(args.outdir, '3_top_hotspots.png'))


if __name__ == '__main__':
    main()
