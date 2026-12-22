#!/usr/bin/env python3
"""
build_maize_trait_catalog.py -- Accession Explorer data for the maize GRIN-linked release (v1.4).

Outputs (paths relative to --outdir, which mirrors the SNPTools/ tree)
------------------------------------------------------------------------
  js/zmgrin.catalog.js
      * window.SNP_CATALOG.families[<family>]   -- merged INTO the catalog that
        js/accessions.catalog.js already defines (load this file after it and
        before data.js). Same families -> projects -> groups -> accessions shape
        as fusarium js/strains.catalog.js; each accession carries the base keys
        (id, run, founder, label, rep, reps, namFounder) plus the flat, scalar
        metadata strings Accession Explorer facets on.
      * window.SNPACCESSION_SCHEMA[<family>]    -- a schema object with exactly
        the shape of TRAIT_SCHEMA.graminearum / .vert in fusarium js/snptrait.js
        (fusarium's name for the module; here js/snpaccession.js, which also
        reads the former name window.SNPTRAIT_SCHEMA).
  data/traits/<family>.traits.json
      Full per-sample GRIN trait summary (all T4b traits, all scale types) plus
      the trait dictionary, for a later numeric-range facet / trait column view.
      Not read by the current fusarium JS.

Sources: sample manifest (build_maize_samples.py), T5 (passport), T4b (trait
summary by accession), T4c (trait dictionary), crosswalk (Grzybowski
Subpopulation / ImprovementEra for every VCF column, incl. class C).

Faceting rules (the fusarium SNPTrait matches facets by exact string equality):
  * one scalar string per facet per sample; missing -> key omitted (JS shows 'Unknown')
  * panel membership is multi-valued (B73 is NAM + Ames282 + WiDiv), so it is
    exposed as three yes/no facets plus a single-valued `panel` used for grouping
    (precedence NAM > Ames282 > WiDiv > Other GRIN); every sample sits in exactly
    one project, so Data.accessionsFor() never duplicates a sample
  * coded GRIN descriptors are decoded to their labels ("C" -> "Dent")
  * numeric GRIN descriptors are not binned: Accession Explorer filters and shows them by their
    per-accession means from the trait side-file (data/traits/<family>.traits.json)

Usage:
  python3 build_maize_trait_catalog.py --samples data/zmgrin2026_samples.tsv \
     --t5 T5.tsv --t4b T4b.tsv --t4c T4c.tsv --crosswalk crosswalk.tsv --outdir out/SNPTools
"""
import argparse, csv, datetime, json, math, os, re, sys
from collections import Counter, OrderedDict, defaultdict

FAMILY = "zmgrin2026"
FAMILY_LABEL = "MaizeGDB GRIN-linked 2026 (release v1.4)"
PANEL_ORDER = ["NAM", "Ames282", "WiDiv", "Other GRIN"]
# Panel colours (SNPTree tips, SNPCompare points, SNPVersity chips, Accession Explorer). NAM was purple
# (#7c3aed), which readers with red-green colour blindness cannot tell from the MAP blue (CIELAB dE ~2
# simulated); amber keeps every pair of panels at least ~40 apart for normal vision and simulated
# deuteranopia, protanopia and tritanopia.
PANEL_META = {
    "NAM":        ("NAM founders + B73",          "#e69f00", "Nested Association Mapping founders (and the B73 reference)."),
    "Ames282":    ("Maize Association Panel",     "#2563eb", "Maize Association Panel (MAP), also known as the Maize 282, Goodman, or Goodman-Buckler Panel; members not already listed under NAM."),
    "WiDiv":      ("Wisconsin Diversity panel",   "#1f8a4c", "WiDiv members not already listed under NAM or MAP."),
    "Other GRIN": ("Other GRIN accessions",       "#999999", "Grzybowski 2023 lines linked to a GRIN accession outside the three panels (class C; provisional IDs)."),
}
# coded / nominal descriptors surfaced as facets  (trait_code -> (facet key, label))
CODED_FACETS = OrderedDict([
    ("KERNEL-TYPE",  ("kernelType", "Kernel type")),
    ("COB-COLOR",    ("cobColor",   "Cob color")),
    ("KERNEL-COLOR", ("kernelColor","Kernel color")),
    ("STEWARTS-WILT",("stewartsWilt","Stewart's wilt score")),
])
# KERNEL-ROW-NUMBER: 485 of 841 v1 values are 0 (not a possible row count), i.e. the GRIN
# export mixes 0-as-missing with real counts. It stays in data/traits/<family>.traits.json
# unchanged; see the design doc.


ORIGIN_PREFIX = re.compile(r"^\s*(Developed|Donated|Collected|Unknown)\s*[\u2013-]\s*", re.I)


def origin_parts(origin):
    """'Developed – Iowa, United States' -> ('Developed', 'Iowa', 'United States')."""
    o = origin or ""
    m = ORIGIN_PREFIX.match(o)
    kind = m.group(1).capitalize() if m else ""
    parts = [x.strip() for x in ORIGIN_PREFIX.sub("", o).split(",") if x.strip()]
    country = parts[-1] if parts else ""
    admin1 = ", ".join(parts[:-1]) if len(parts) > 1 else ""
    return kind, admin1, country


def read_tsv(p):
    with open(p, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def truthy(v):
    return str(v).strip().lower() == "true"


def num(v):
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


# misspellings in GRIN's code definitions, corrected wherever a label is read
GRIN_LABEL_FIXES = {"Ristance": "Resistance"}


def fix_label(lab):
    for bad, good in GRIN_LABEL_FIXES.items():
        lab = re.sub(r"\b%s\b" % re.escape(bad), good, lab)
    return lab


def number_scores(out):
    """A numbered score scale (every code a number) whose labels are long or repeat (GRIN often
    gives every middle score the scale's definition, e.g. Plant Vigor 2-8 "(1 = good, 9 = poor)")
    -> "4 \u00b7 label" for every code, so each score keeps its own value and sorts by number.
    The label is kept whole: Accession Explorer shortens it on screen and shows it in full on hover."""
    if out and all(k.isdigit() for k in out) and (
            any(len(v) > 24 for v in out.values()) or len(set(out.values())) < len(out)):
        return {k: f"{k} \u00b7 {v}" for k, v in out.items()}
    return out


def parse_codes(defn):
    """'1=WHITE; 2=RED' -> {'1':'White','2':'Red'}  (title-cased, full text, GRIN typos fixed)."""
    out = {}
    for part in re.split(r";\s*(?=[A-Za-z0-9]{1,4}=)", defn or ""):
        m = re.match(r"\s*([A-Za-z0-9]{1,4})=(.+)", part)
        if not m:
            continue
        lab = m.group(2).strip()
        lab = re.sub(r"^\(\d+\)\s*", "", lab)          # "(1) Little or no spread." -> ...
        lab = re.sub(r"\s+", " ", lab).rstrip(" .") or lab
        if lab.isupper():
            lab = lab.capitalize()
        out[m.group(1)] = fix_label(lab)
    return number_scores(out)


def grin_unit(code, unit):
    """T4c gives "%" for the days-to-silk / days-to-shed descriptors, which count days."""
    return "days" if code.startswith("DAYS-TO-") and unit == "%" else unit


def plain_text(v):
    """GRIN passport names sometimes arrive as an HTML link (e.g. '<a href="...">Duplicate of PI
    151090</a>'): keep the link text, drop the markup, and decode entities."""
    import html
    return html.unescape(re.sub(r"<[^>]*>", "", v or "")).strip()


def clean(v):
    s = plain_text(v)
    return "" if s.lower() in {"", ".", "na", "n/a", "nan", "none", "null", "unknown"} else s


def main():
    ap = argparse.ArgumentParser()
    for k in ("samples", "t5", "t4b", "t4c", "crosswalk"):
        ap.add_argument("--" + k, required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--family", default=FAMILY)
    a = ap.parse_args()

    samples = read_tsv(a.samples)
    t5 = {r["accession_number"]: r for r in read_tsv(a.t5)}
    t4c = {r["trait_code"]: r for r in read_tsv(a.t4c)}
    xw = {r["VCFname"]: r for r in read_tsv(a.crosswalk)}
    t4b = defaultdict(dict)
    for r in read_tsv(a.t4b):
        t4b[r["accession_number"]][r["trait_code"]] = r

    grins = {s["grin_accession"] for s in samples}
    # ---- trait dictionary (only traits observed on the v1 set) --------------------
    used = sorted({c for g in grins for c in t4b.get(g, {})})
    codes = {c: parse_codes(t4c[c]["code_definitions"]) for c in used if c in t4c}
    dictionary = OrderedDict()
    for c in used:
        d = t4c.get(c)
        if not d:
            print(f"!! trait {c} missing from T4c"); continue
        dictionary[c] = {"name": d["trait_name"], "class": d["trait_class"], "category": d["category"],
                         "scale": d["scale_type"], "unit": grin_unit(c, d["unit"]), "url": d["grin_descriptor_url"]}
        if codes.get(c):
            dictionary[c]["codes"] = codes[c]

    # ---- per-sample accession objects --------------------------------------------
    by_panel = defaultdict(list)
    values = OrderedDict()
    fill = Counter()
    for s in samples:
        sid, grin = s["sample_id"], s["grin_accession"]
        p5 = t5.get(grin, {})
        xr = xw.get(s["vcf_name"], {})
        tr = t4b.get(grin, {})
        name = clean(p5.get("accession_name")) or plain_text(s["accession_name"]) or s["vcf_name"]
        acc = OrderedDict([
            ("id", sid), ("run", s["vcf_name"]), ("founder", s["base_id"]),
            ("label", f"{name} ({grin})" if grin else name),
            ("rep", int(s["rep"])), ("reps", int(s["reps"])),
            ("namFounder", s["nam_founder"] or None),
        ])
        meta = OrderedDict()
        meta["strain"] = name                              # Accession Explorer display name
        meta["grin"] = grin
        meta["genotypeId"] = s["genotype_id"]
        meta["panel"] = s["primary_panel"]
        meta["inNAM"] = "yes" if truthy(s["pop_NAM"]) else "no"
        meta["inAmes282"] = "yes" if truthy(s["pop_Ames282"]) else "no"
        meta["inWiDiv"] = "yes" if truthy(s["pop_WiDiv"]) else "no"
        # passport (T5) -- class C has no T5 row; fall back to the crosswalk GRIN origin text
        if p5:
            _, _, ctry = origin_parts(clean(p5.get("origin")))
            meta["country"] = ctry or p5.get("country_iso3", "")
            meta["state"] = clean(p5.get("admin1_name"))
            meta["originType"] = clean(p5.get("origin_type"))
            meta["improvement"] = clean(p5.get("improvement_status"))
            meta["pedigree"] = clean(p5.get("pedigree"))
        else:
            kind, adm1, ctry = origin_parts(xr.get("grin_origin", ""))
            meta["country"], meta["state"], meta["originType"] = ctry, adm1, kind
        meta["subpop"] = clean(xr.get("Subpopulation"))
        era = clean(xr.get("ImprovementEra"))
        meta["era"] = {"expvp": "ExPVP"}.get(era.lower(), era)
        meta["species"] = clean(xr.get("Species"))
        for c, (key, _) in CODED_FACETS.items():
            v = tr.get(c, {}).get("mode_value", "")
            if v:
                meta[key] = codes.get(c, {}).get(v, v)
        meta["nTraits"] = str(len(tr))
        for k, v in list(meta.items()):
            if v in ("", None):
                del meta[k]                                 # JS renders absent keys as 'Unknown'
            else:
                fill[k] += 1
        acc.update(meta)
        by_panel[s["primary_panel"]].append(acc)
        # full trait values for the JSON side-file
        tv = OrderedDict()
        for c in sorted(tr):
            r = tr[c]
            if r["scale_type"] == "numeric":
                tv[c] = [int(r["n_obs"] or 0), num(r["mean"]), num(r["sd"]), num(r["min"]), num(r["max"])]
            else:
                tv[c] = [int(r["n_obs"] or 0), r["mode_value"]]
        values[sid] = {"grin": grin, "traits": tv}

    projects = []
    for i, pnl in enumerate([p for p in PANEL_ORDER if by_panel.get(p)]):
        title, color, desc = PANEL_META[pnl]
        rows = sorted(by_panel[pnl], key=lambda r: (r["founder"].lower(), r["rep"]))
        projects.append({
            "id": f"{a.family}_{re.sub(r'[^a-z0-9]', '', pnl.lower())}", "title": title,
            "bioprojects": [], "ncbiUrl": "", "referenceUrl": "https://doi.org/10.1111/tpj.16123",
            "description": desc, "statedTotal": len(rows), "color": color, "count": len(rows),
            "namFounders": sorted({r["namFounder"] for r in rows if r["namFounder"]}),
            "groups": [{"name": None, "accessions": rows}],
        })
    family = {"label": FAMILY_LABEL, "count": sum(p["count"] for p in projects),
              "namFounders": sorted({n for p in projects for n in p["namFounders"]}),
              "projects": projects}

    # ---- Accession Explorer schema: exact TRAIT_SCHEMA shape ------------------------------
    facets = [["panel", "Primary panel"], ["inNAM", "In NAM"], ["inAmes282", "In MAP"],
              ["inWiDiv", "In WiDiv"], ["subpop", "Subpopulation (Grzybowski 2023)"],
              ["country", "Country of origin"], ["state", "State / province"],
              ["improvement", "Improvement status (GRIN)"], ["originType", "Origin type (GRIN)"],
              ["era", "Improvement era"]]
    facets += [[k, l] for _, (k, l) in CODED_FACETS.items()]
    schema = {
        "groupBy": "panel", "groupLabel": "germplasm panel",
        "groupOrder": [p for p in PANEL_ORDER],
        "groupColors": {p: PANEL_META[p][1] for p in PANEL_ORDER},
        "groupNames": {p: PANEL_META[p][0] for p in PANEL_ORDER},
        "facets": facets,
        "columns": [["grin", "GRIN accession"], ["strain", "Name"], ["subpop", "Subpopulation"],
                    ["country", "Country"], ["state", "State"], ["kernelType", "Kernel type"]],
        "search": ["id", "strain", "grin", "pedigree", "state", "country", "subpop", "genotypeId"],
        # line fields holding a decoded GRIN descriptor (field -> descriptor code): Accession Explorer lists
        # them with the GRIN phenotypes and leaves the descriptor itself out (the same values)
        "grinFields": {k: c for c, (k, _) in CODED_FACETS.items()},
    }

    # ---- emit -------------------------------------------------------------------
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    js_path = os.path.join(a.outdir, "js", "zmgrin.catalog.js")
    os.makedirs(os.path.dirname(js_path), exist_ok=True)
    with open(js_path, "w", encoding="utf-8") as fh:
        fh.write("/* AUTO-GENERATED by build_maize_trait_catalog.py -- do not edit by hand.\n"
                 f"   Adds family '{a.family}' (maize GRIN-linked release v1.4, Grzybowski et al. 2023 sites) to\n"
                 "   window.SNP_CATALOG and its Accession Explorer schema to window.SNPACCESSION_SCHEMA.\n"
                 "   Load AFTER js/accessions.catalog.js and BEFORE js/data.js.\n"
                 "   Accession id = release VCF sample column (sample_id); run = Grzybowski VCFname;\n"
                 "   founder = base id (replicate columns share it). */\n")
        fh.write("window.SNP_CATALOG = window.SNP_CATALOG || {generated:null, families:{}};\n")
        fh.write(f"window.SNP_CATALOG.families[{json.dumps(a.family)}] = ")
        json.dump(family, fh, separators=(",", ":"), ensure_ascii=False)
        fh.write(";\n")
        fh.write("window.SNPACCESSION_SCHEMA = window.SNPACCESSION_SCHEMA || {};\n")
        fh.write(f"window.SNPACCESSION_SCHEMA[{json.dumps(a.family)}] = ")
        json.dump(schema, fh, separators=(",", ":"), ensure_ascii=False)
        fh.write(";\n")
    tr_path = os.path.join(a.outdir, "data", "traits", f"{a.family}.traits.json")
    os.makedirs(os.path.dirname(tr_path), exist_ok=True)
    with open(tr_path, "w", encoding="utf-8") as fh:
        json.dump({"generated": now, "family": a.family,
                   "valueLayout": {"numeric": ["n_obs", "mean", "sd", "min", "max"],
                                   "ordinal_or_nominal_coded": ["n_obs", "mode_code"],
                                   "text": ["n_obs", "mode_text"]},
                   "dictionary": dictionary, "samples": values},
                  fh, separators=(",", ":"), ensure_ascii=False)

    n = family["count"]
    print(f"[catalog]  family {a.family}: {n} samples in {len(projects)} projects -> {js_path} "
          f"({os.path.getsize(js_path)/1024:.0f} KB)")
    for p in projects:
        print(f"             {p['title']:30s} {p['count']:4d}")
    print(f"[schema]   {len(facets)} facets, {len(schema['columns'])} columns")
    print("[coverage] facet fill (samples with a value):")
    for k, _ in facets:
        print(f"             {k:>12}: {fill.get(k, 0)}/{n}")
    print(f"[traits]   {len(dictionary)} traits, {sum(len(v['traits']) for v in values.values())} "
          f"sample x trait values -> {tr_path} ({os.path.getsize(tr_path)/1024:.0f} KB)")
    notr = [s for s, v in values.items() if not v["traits"]]
    if notr:
        print(f"!! {len(notr)} samples without any GRIN trait record (e.g. {notr[:5]})")


if __name__ == "__main__":
    main()
