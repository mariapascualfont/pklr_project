#!/usr/bin/env python3
"""
select_variants.py - Step 5 (variant selection) of the PKLR energy-analysis project.

1. Gets the natural variants of a UniProt entry (default P30613, PKLR_HUMAN).
2. Classifies each one as disease-associated ("pathogenic") or "neutral"
   from the UniProt variant description.
3. Cross-matches them with the interface residues found in step 1 of the project.
4. (Optional) checks the numbering against the PDB: the wild-type residue of the
   variant must be the residue found in the structure at that position.

Usage (examples):
  python select_variants.py --interface interface_residues_by_chain.csv \
      --pdb 2vgb_fixed.pdb --out variants_results
  # without internet on the machine: download the JSON by hand and use
  python select_variants.py --interface ... --uniprot-json P30613.json

Output (in --out):
  variants_all.csv        every single-residue variant, with interface flag
  variants_interface.csv  only variants on interface residues
  summary.txt             counts
"""
import argparse
import csv
import json
import os
import re
import sys
import urllib.request

THREE2ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "HID": "H", "HIE": "H", "HIP": "H", "CYX": "C",
}


# ---------------------------------------------------------------- UniProt
def load_uniprot(accession, json_path=None):
    if json_path:
        with open(json_path) as fh:
            return json.load(fh)
    url = f"https://rest.uniprot.org/uniprotkb/{accession}.json"
    with urllib.request.urlopen(url, timeout=60) as resp:
        return json.load(resp)


def classify(description):
    """Heuristic on the UniProt description.
    'In CNSHA2; ...' -> disease-associated. No disease mention -> neutral."""
    d = description or ""
    # UniProt writes "in CNSHA2" (lower case) or "In CNSHA2"; dbSNP-only entries are not disease
    if re.search(r"\b(?i:in) (?!dbSNP)[A-Z][A-Z0-9-]{2,}", d) or \
       re.search(r"hemolytic|anemia|elevated erythrocyte", d, re.I):
        return "pathogenic"
    return "neutral"


def parse_variants(entry):
    out = []
    for f in entry.get("features", []):
        if f.get("type") != "Natural variant":
            continue
        loc = f["location"]
        start, end = loc["start"]["value"], loc["end"]["value"]
        alt = f.get("alternativeSequence", {})
        orig = alt.get("originalSequence", "")
        news = alt.get("alternativeSequences", [""])
        new = news[0] if news else ""
        desc = f.get("description", "")
        single = (start == end and len(orig) == 1 and len(new) == 1)
        out.append({
            "position": start, "end": end, "wt": orig, "mut": new,
            "variant": f"{orig}{start}{new}" if single else
                       f"{orig}{start}-{end}>{new or 'del'}",
            "single_substitution": single,
            "class": classify(desc),
            "description": desc,
            "feature_id": f.get("featureId", ""),
        })
    return out


# ------------------------------------------------------------- interface
def parse_interface(path):
    """Return dict {(chain, resnum): resname_or_None} with whatever the CSV has.
    Columns are detected by name; falls back to patterns like 'ARG442'."""
    with open(path, newline="") as fh:
        sample = fh.read(4096)
        fh.seek(0)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters=",;\t")
        except csv.Error:
            dialect = csv.excel
        rows = list(csv.DictReader(fh, dialect=dialect))
    if not rows:
        sys.exit(f"{path}: empty file")
    cols = list(rows[0].keys())
    low = {c: c.lower().strip() for c in cols}

    def pick(cands):
        for c in cols:
            if low[c] in cands:
                return c
        return None

    chain_c = pick({"chain", "chain_id", "chainid"})
    num_c = pick({"resnum", "res_num", "residue_number", "resseq", "residue_id",
                  "resid", "res_id", "number", "position", "residue_num", "res"})
    name_c = pick({"resname", "res_name", "residue_name", "residue", "aa", "name"})
    pair_c = pick({"pair", "chain_pair", "pairs", "interface"})
    if pair_c is None:  # e.g. "Interacting partner(s)"
        pair_c = next((c for c in cols if "partner" in low[c]), None)

    print(f"[interface] columns found: {cols}")
    print(f"[interface] using chain={chain_c} num={num_c} name={name_c} pair={pair_c}")

    res = {}
    for r in rows:
        chain = (r.get(chain_c) or "").strip() if chain_c else ""
        resnum = resname = None
        if num_c and (r.get(num_c) or "").strip().lstrip("-").isdigit():
            resnum = int(r[num_c])
            resname = (r.get(name_c) or "").strip().upper() if name_c else None
        else:  # fallback: look for something like ARG442 / R442 in any cell
            for v in r.values():
                m = re.search(r"\b([A-Za-z]{3})[-_: ]?(\d+)\b", str(v))
                if m:
                    resname, resnum = m.group(1).upper(), int(m.group(2))
                    break
        if resnum is None:
            continue
        if resname and resname not in THREE2ONE:
            # could be a 1-letter code or junk
            resname = {v: k for k, v in THREE2ONE.items()}.get(resname, None)
        key = (chain, resnum)
        entry = res.setdefault(key, {"resname": resname, "pairs": set()})
        if pair_c and r.get(pair_c):
            # partners may be "C" or "B,C" or "B;C": build real chain pairs (A-C, B-D...)
            for partner in re.findall(r"[A-Za-z]", r[pair_c]):
                if chain and partner.upper() != chain.upper():
                    entry["pairs"].add("-".join(sorted((chain.upper(), partner.upper()))))
    if not res:
        sys.exit("Could not read any residue from the interface file. "
                 "Send me `head` of the CSV and I will adapt the parser.")
    return res


# ------------------------------------------------------------------- PDB
def pdb_residues(path):
    """{(chain, resnum): one-letter} for ATOM records (no biopython needed)."""
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("ATOM"):
                chain = line[21].strip()
                try:
                    resnum = int(line[22:26])
                except ValueError:
                    continue
                name = line[17:20].strip().upper()
                out.setdefault((chain, resnum), THREE2ONE.get(name, "X"))
    return out


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--interface", required=True, help="interface_residues_by_chain.csv")
    ap.add_argument("--pdb", help="fixed PDB, to check numbering/wild-type residues")
    ap.add_argument("--uniprot", default="P30613")
    ap.add_argument("--uniprot-json", help="local UniProt JSON instead of downloading")
    ap.add_argument("--out", default="variants_results")
    a = ap.parse_args()

    os.makedirs(a.out, exist_ok=True)
    entry = load_uniprot(a.uniprot, a.uniprot_json)
    variants = parse_variants(entry)
    seq_len = entry.get("sequence", {}).get("length")
    print(f"[uniprot] {a.uniprot}: sequence length {seq_len}, "
          f"{len(variants)} natural-variant features")

    iface = parse_interface(a.interface)
    pdb = pdb_residues(a.pdb) if a.pdb else None
    iface_by_num = {}
    for (chain, num), info in iface.items():
        iface_by_num.setdefault(num, []).append((chain, info))

    rows = []
    for v in variants:
        hits = iface_by_num.get(v["position"], []) if v["single_substitution"] else []
        chains = sorted({c for c, _ in hits})
        pairs = sorted({p for _, i in hits for p in i["pairs"]})
        # numbering check against PDB / interface file
        check = ""
        if v["single_substitution"] and hits:
            oks = []
            for c, info in hits:
                if pdb is not None:
                    oks.append(pdb.get((c, v["position"])) == v["wt"])
                elif info["resname"] in THREE2ONE:
                    oks.append(THREE2ONE[info["resname"]] == v["wt"])
            if oks:
                check = "OK" if all(oks) else "MISMATCH"
        rows.append({**v, "on_interface": bool(hits),
                     "chains": ";".join(chains), "pairs": ";".join(pairs),
                     "wt_check": check})

    fields = ["variant", "position", "wt", "mut", "class", "on_interface",
              "chains", "pairs", "wt_check", "single_substitution",
              "feature_id", "description"]
    with open(os.path.join(a.out, "variants_all.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    on = [r for r in rows if r["on_interface"]]
    with open(os.path.join(a.out, "variants_interface.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(on)

    single = [r for r in rows if r["single_substitution"]]
    lines = [
        f"UniProt {a.uniprot}: {len(variants)} natural variants, "
        f"{len(single)} single-residue substitutions",
        f"  pathogenic (disease-associated): {sum(r['class']=='pathogenic' for r in single)}",
        f"  neutral:                         {sum(r['class']=='neutral' for r in single)}",
        f"Interface residues read: {len(iface)} (chain, residue) entries",
        f"Variants on interface residues: {len(on)}",
        f"  pathogenic: {sum(r['class']=='pathogenic' for r in on)}",
        f"  neutral:    {sum(r['class']=='neutral' for r in on)}",
        f"Numbering check: {sum(r['wt_check']=='OK' for r in on)} OK, "
        f"{sum(r['wt_check']=='MISMATCH' for r in on)} MISMATCH, "
        f"{sum(r['wt_check']=='' for r in on)} not checked",
    ]
    if any(r["wt_check"] == "MISMATCH" for r in on):
        lines.append("WARNING: wild-type residues do not match the structure; "
                     "UniProt and PDB numbering may be offset.")
    text = "\n".join(lines)
    print(text)
    with open(os.path.join(a.out, "summary.txt"), "w") as fh:
        fh.write(text + "\n")
    print("\nVariants on the interface:")
    for r in on:
        print(f"  {r['variant']:<10} {r['class']:<10} chains={r['chains']:<8} "
              f"pairs={r['pairs']:<10} check={r['wt_check']:<9} {r['description'][:60]}")


if __name__ == "__main__":
    main()
