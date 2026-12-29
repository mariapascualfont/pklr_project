#!/usr/bin/env python3
"""
split_chains.py - prepare the PDB files FoldX needs for one interface.

For each requested chain pair (e.g. A-C) it writes
  <prefix>_A.pdb, <prefix>_C.pdb      the individual chains
  <prefix>_AC.pdb                     the dimer (complex)
so that, for a mutation, ddG(interface) = ddG(complex) - ddG(chain).

Usage:
  python split_chains.py 2vgb_fixed_nocaps_Repair.pdb --pairs A-C --outdir chains_AC
  python split_chains.py 2vgb_fixed_nocaps_Repair.pdb --pairs A-C,A-B --prefix 2vgb
Options:
  --prefix   file name prefix (default: input name without .pdb)
  --outdir   output folder (default: current folder)
"""
import argparse
import os
import sys


def read_chains(path):
    """{chain: [ATOM lines]} for ATOM records only, in file order."""
    chains = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("ATOM"):
                chains.setdefault(line[21], []).append(line)
    return chains


def write_pdb(path, chain_ids, chains):
    with open(path, "w") as out:
        for cid in chain_ids:
            out.writelines(chains[cid])
            out.write("TER\n")
        out.write("END\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pdb")
    ap.add_argument("--pairs", default="A-C", help="comma-separated, e.g. A-C,B-D")
    ap.add_argument("--prefix")
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args()

    chains = read_chains(a.pdb)
    if not chains:
        sys.exit(f"no ATOM records found in {a.pdb}")
    prefix = a.prefix or os.path.basename(a.pdb)[:-4]
    os.makedirs(a.outdir, exist_ok=True)
    print(f"[split] {a.pdb}: chains {', '.join(f'{c} ({len(l)} atoms)' for c, l in chains.items())}")

    written = []
    needed = []
    for pair in a.pairs.split(","):
        cids = pair.strip().split("-")
        if len(cids) != 2 or any(c not in chains for c in cids):
            sys.exit(f"bad pair '{pair}': chains available are {sorted(chains)}")
        needed.append(cids)
        for c in cids:
            p = os.path.join(a.outdir, f"{prefix}_{c}.pdb")
            if p not in written:
                write_pdb(p, [c], chains)
                written.append(p)
        p = os.path.join(a.outdir, f"{prefix}_{cids[0]}{cids[1]}.pdb")
        write_pdb(p, cids, chains)
        written.append(p)
    for p in written:
        print(f"[split] wrote {p}")


if __name__ == "__main__":
    main()
