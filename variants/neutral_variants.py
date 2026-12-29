#!/usr/bin/env python3
"""
neutral_variants.py - neutral (benign / common) missense variants of PKLR that
lie on interface residues. Uses the EBI Proteins API (ClinVar + gnomAD-type
population data), because UniProt natural variants are almost all disease-linked.

Rule for "neutral" (either):
  A) a clinical significance containing "benign" (benign / likely benign), or
  B) no pathogenic/disease annotation AND a population frequency >= --minfreq

Run from the folder containing select_variants.py:
  python neutral_variants.py \
     --interface interface_residues/interface_results/interface_residues_by_chain.csv \
     --pdb ~/BioPhysics/Energy_analysis_project/2vgb/2vgb_fixed.pdb \
     --out variants/variants_results
"""
import argparse, csv, json, os, urllib.request
from select_variants import parse_interface, pdb_residues

URL = "https://www.ebi.ac.uk/proteins/api/variation/{}"


def fetch(acc):
    req = urllib.request.Request(URL.format(acc), headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        data = json.load(r)
    # the API may return a list with one entry or a dict
    return data[0] if isinstance(data, list) else data


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--interface", required=True)
    ap.add_argument("--pdb", required=True)
    ap.add_argument("--uniprot", default="P30613")
    ap.add_argument("--minfreq", type=float, default=1e-3)
    ap.add_argument("--out", default="variants_results")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    entry = fetch(a.uniprot)
    iface = parse_interface(a.interface)
    pdb = pdb_residues(a.pdb)
    by_num = {}
    for (ch, num) in iface:
        by_num.setdefault(num, []).append(ch)

    rows = []
    for f in entry.get("features", []):
        if f.get("type") != "VARIANT":
            continue
        wt, mut = f.get("wildType", ""), f.get("alternativeSequence", "")
        if len(wt) != 1 or len(mut) != 1 or mut == "*":
            continue
        try:
            pos = int(f["begin"])
        except (KeyError, ValueError):
            continue
        if pos not in by_num:
            continue
        clin = [c.get("type", "") for c in f.get("clinicalSignificances", []) or []]
        clin_l = " ".join(clin).lower()
        freqs = [p.get("frequency", 0) or 0 for p in f.get("populationFrequencies", []) or []]
        maxf = max(freqs) if freqs else 0.0
        diseased = ("pathogenic" in clin_l and "benign" not in clin_l) or bool(f.get("association"))
        if "benign" in clin_l:
            why = "ClinVar benign/likely benign"
        elif not diseased and maxf >= a.minfreq:
            why = f"population freq {maxf:.2g}"
        else:
            continue
        chains = sorted(by_num[pos])
        ok = all(pdb.get((c, pos)) == wt for c in chains)
        rows.append({"variant": f"{wt}{pos}{mut}", "position": pos, "wt": wt, "mut": mut,
                     "class": "neutral", "chains": ";".join(chains),
                     "wt_check": "OK" if ok else "MISMATCH", "evidence": why,
                     "clinical": ";".join(clin), "max_freq": maxf})

    rows.sort(key=lambda r: r["position"])
    path = os.path.join(a.out, "variants_neutral_interface.csv")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()) if rows else ["variant"])
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} neutral missense variants on interface residues -> {path}")
    for r in rows:
        print(f"  {r['variant']:<8} {r['wt_check']:<8} {r['evidence']}")
    if not rows:
        print("None found: lower --minfreq (e.g. 1e-4) or add PMut/ClinVar by hand.")


if __name__ == "__main__":
    main()
