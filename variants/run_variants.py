#!/usr/bin/env python3
"""
run_variants.py - build PKLR variant structures, re-parametrise them with the
same GROMACS pipeline as the wild type, run YOUR energy script on each one and
compute ddG = E(mutant) - E(wild type) per chain pair.

Each variant is introduced in ALL FOUR chains at once (homotetramer: the variant
is present in every subunit). The wild type goes through the identical pipeline.

Steps per structure:
  1. check_structure ... mutateside --mut A:Lys348Asn,B:...      (biobb_structure_checking)
  2. gmx pdb2gmx (amber99sb-ildn, spce)  -> .gro + .top
  3. gmx dump -p  -> topology txt
  4. prepare_files_from_gromacs.py -> .pdbqt + .vdwprm
  5. your energy script (--energy-cmd)  -> CSV with a 'pair' column and energy columns

--energy-cmd is a template with {pdbqt} {vdwprm} {out}; adapt it to the command
line of interface_energy.py (see `python interface_energy.py -h`). It must write
a CSV with columns: pair,E_vdw,E_elec,dG_solv,dG_total (as in your summary table).

Example:
  python run_variants.py \
    --variants variants/variants_results/variants_interface.csv \
               variants/variants_results/variants_neutral_interface.csv \
    --select K348N R385W E427A E427D D390N R359C G458D N566K R569Q \
    --pdb ~/BioPhysics/Energy_analysis_project/2vgb/2vgb_fixed.pdb \
    --prep ~/BioPhysics/Energy_analysis_project/prepare_files_from_gromacs.py \
    --energy-cmd "python energy_model/interface_energy.py --pdbqt {pdbqt} --vdw {vdwprm} --out {out}" \
    --out variants/mutant_energies
"""
import argparse, csv, os, subprocess, sys

ONE2THREE = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln",
             "E": "Glu", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys",
             "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
             "Y": "Tyr", "V": "Val"}
CHAINS = "ABCD"
NUM = ["E_vdw", "E_elec", "dG_solv", "dG_total"]


def run(cmd, cwd=None, stdout=None):
    print("   $", cmd if isinstance(cmd, str) else " ".join(cmd))
    r = subprocess.run(cmd, shell=isinstance(cmd, str), cwd=cwd, stdout=stdout,
                       stderr=subprocess.STDOUT if stdout else None, text=True)
    if r.returncode != 0:
        sys.exit(f"command failed ({r.returncode})")


def build(name, pdb, mutation, args):
    """Return path to the energy CSV of one structure (wild type if mutation is None)."""
    d = os.path.abspath(os.path.join(args.out, name))
    os.makedirs(d, exist_ok=True)
    result = os.path.join(d, "energy.csv")
    if os.path.exists(result) and not args.force:
        print(f"[{name}] already done, skipping")
        return result
    print(f"[{name}]")
    src = os.path.abspath(pdb)
    if mutation:
        wt, pos, mut = mutation
        muts = ",".join(f"{c}:{ONE2THREE[wt]}{pos}{ONE2THREE[mut]}" for c in CHAINS)
        run(f"check_structure -i {src} -o {d}/mut.pdb --force_save mutateside --mut {muts}")
        src = f"{d}/mut.pdb"
    run(f"gmx -nobackup -nocopyright pdb2gmx -f {src} -o {d}/s.gro -p {d}/s.top "
        f"-water spce -ff amber99sb-ildn -i {d}/posre.itp -ignh", cwd=d)
    with open(f"{d}/topology.txt", "w") as fh:
        run(f"gmx dump -p {d}/s.top", cwd=d, stdout=fh)
    run(f"python {args.prep} --output_prefix {d}/{name} {d}/topology.txt {d}/s.gro", cwd=d)
    cmd = args.energy_cmd.format(pdbqt=f"{d}/{name}.pdbqt", vdwprm=f"{d}/{name}.vdwprm", out=result)
    run(cmd)
    if not os.path.exists(result):
        sys.exit(f"energy script did not write {result}")
    return result


def read_energy(path):
    with open(path, newline="") as fh:
        return {r["pair"]: {k: float(r[k]) for k in NUM if k in r} for r in csv.DictReader(fh)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--variants", nargs="+", required=True, help="CSV(s) with columns variant,class")
    ap.add_argument("--select", nargs="*", help="only these variants (e.g. K348N); default all")
    ap.add_argument("--pdb", required=True, help="fixed wild-type PDB (no hydrogens)")
    ap.add_argument("--prep", required=True, help="prepare_files_from_gromacs.py")
    ap.add_argument("--energy-cmd", required=True)
    ap.add_argument("--out", default="mutant_energies")
    ap.add_argument("--force", action="store_true", help="recompute even if results exist")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    todo = {}
    for p in args.variants:
        with open(p, newline="") as fh:
            for r in csv.DictReader(fh):
                if args.select and r["variant"] not in args.select:
                    continue
                todo[r["variant"]] = (r["wt"], int(r["position"]), r["mut"], r["class"])
    print(f"{len(todo)} variants to model: {', '.join(todo)}")

    wt = read_energy(build("WT", args.pdb, None, args))
    rows = []
    for v, (w, pos, m, cls) in todo.items():
        mut = read_energy(build(v, args.pdb, (w, pos, m), args))
        for pair in ("A-B", "A-C", "B-D", "C-D"):
            if pair in wt and pair in mut:
                row = {"variant": v, "class": cls, "pair": pair}
                for k in NUM:
                    if k in wt[pair] and k in mut[pair]:
                        row["ddG_" + k.split("_", 1)[1]] = round(mut[pair][k] - wt[pair][k], 4)
                rows.append(row)

    out = os.path.join(args.out, "ddG_variants.csv")
    fields = ["variant", "class", "pair", "ddG_vdw", "ddG_elec", "ddG_solv", "ddG_total"]
    with open(out, "w", newline="") as fh:
        w_ = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w_.writeheader()
        w_.writerows(rows)
    print(f"\nWrote {out}\n")
    print(f"{'variant':<9}{'class':<11}{'pair':<6}{'vdW':>9}{'elec':>9}{'solv':>9}{'total':>9}")
    for r in rows:
        print(f"{r['variant']:<9}{r['class']:<11}{r['pair']:<6}{r.get('ddG_vdw', 0):>9.2f}"
              f"{r.get('ddG_elec', 0):>9.2f}{r.get('ddG_solv', 0):>9.2f}{r.get('ddG_total', 0):>9.2f}")
    print("\nNote: dG_total is the interaction energy (negative = stable), so ddG > 0 means the "
          "variant weakens the interface.")


if __name__ == "__main__":
    main()
