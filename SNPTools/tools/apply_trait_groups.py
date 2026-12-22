#!/usr/bin/env python3
"""Write the trait groups from data/traits/<family>.trait_groups.tsv into the trait side-file.

Each dictionary entry of data/traits/<family>.traits.json gains "group" and "subgroup" (and
"condition" and "qc" when set), and the file gains "traitGroups", the group names in display order
(the order they first appear in the TSV). The Accession Explorer files traits under these groups
in its column picker and sidebar.

Run it after the builders that rewrite the side-file (make catalog, make published-traits): it fails
if a trait with values has no group, or the TSV names a trait the side-file does not have.

    python tools/apply_trait_groups.py [--family zmgrin2026]
"""
import argparse, csv, json, os, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--family", default="zmgrin2026")
    a = ap.parse_args()
    tdir = os.path.join(ROOT, "data", "traits")
    traits_path = os.path.join(tdir, f"{a.family}.traits.json")
    groups_path = os.path.join(tdir, f"{a.family}.trait_groups.tsv")

    with open(groups_path, encoding="utf-8") as fh:
        rows = list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))
    with open(traits_path, encoding="utf-8") as fh:
        tj = json.load(fh)
    dic = tj["dictionary"]

    with_values = {k for s in tj.get("samples", {}).values() for k in s.get("traits", {})}
    with_values |= set((tj.get("publishedValues") or {}).get("traits", {}))
    unknown = [r["code"] for r in rows if r["code"] not in dic]
    by_code = {r["code"]: r for r in rows}
    missing = sorted(k for k in dic if k in with_values and k not in by_code)
    if unknown or missing:
        if unknown: print("in the TSV but not the side-file:", ", ".join(unknown), file=sys.stderr)
        if missing: print("traits with values but no group:", ", ".join(missing), file=sys.stderr)
        sys.exit(1)

    order = []
    for code, d in dic.items():
        for k in ("group", "subgroup", "condition", "qc"): d.pop(k, None)
        r = by_code.get(code)
        if not r: continue
        d["group"], d["subgroup"] = r["group"], r["subgroup"]
        if r["condition"]: d["condition"] = r["condition"]
        if r["qc"] == "1": d["qc"] = True
    for r in rows:
        if r["group"] not in order: order.append(r["group"])
    tj["traitGroups"] = order

    tmp = traits_path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(tj, fh, separators=(",", ":"), ensure_ascii=False)
    os.replace(tmp, traits_path)
    print(f"[trait-groups] {len(by_code)} traits in {len(order)} groups -> {traits_path}")


if __name__ == "__main__":
    main()
