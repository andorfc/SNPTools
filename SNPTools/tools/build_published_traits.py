#!/usr/bin/env python3
"""
build_published_traits.py -- merge published per-line trait values into the Accession Explorer side-file.

Adds trait values from two published compilations to data/traits/<family>.traits.json, the
file build_maize_trait_catalog.py writes (run this after `make catalog`; it is idempotent: the
traits it added before are taken out first, by their `compilation` field):

  mural2022  Mural et al. 2022, GigaScience 11:giac080, doi:10.1093/gigascience/giac080
             Supplemental Data File S2 (GenotypesAndTraitValues.xlsx): 1,049 lines x 162 traits
             (WiDiv, SAM and Ames panels) and File S3 (PhenotypeMetaData.xlsx): one row per trait
             with its original publication, the name it had there, phenotype group, population
             scored, locations and years.
  kb2023     Khaipho-Burch et al. 2023, PLoS Genetics 19:e1010664, doi:10.1371/journal.pgen.1010664
             S3 Table (journal.pgen.1010664.s003.csv): 281 MAP (Goodman) lines x 222 traits; each
             column is <trait>_<statistic>_<Author>_<Year>[_n]_goodman. Its S2 Table (NAM and IBM
             RILs) has no row for any line of this release, so it is not read.

Each trait keeps two attributions: `compilation` (and `compilationDoi`; `url` is the compilation's
DOI link) and `study`, the original publication as the compilation names it. `sourceColumn` is
the trait's column in the compilation's file.

Lines are matched by the Grzybowski VCF name (the name both Mural et al. and the release use),
then by line name, then by GRIN accession number (Mural et al. only; its PINumber column has
errors, so a number is used only when no other row claims that line by name). A line claimed by
two rows of one file gets neither row's values; the builder lists those.

Repeats (Pearson r >= 0.999 and the same mean on the lines both have): a trait that repeats one
already in the side-file (Mural et al.'s copy of the Mazaheri et al. 2019 stalk BLUPs) is left out.
New traits that repeat each other (the Leiboff et al. 2015 traits both compilations carry; a later
paper reusing an earlier one's values, e.g. Buckler et al. 2009 and Hung et al. 2012a flowering time)
become one trait, attributed to the earliest study (`study`); the later studies are listed in
`alsoIn` and named "via <study>" after it, and the lines of every copy are combined (they agree where
they overlap). `mergedFrom` lists the copies' columns.

Studies as the compilations name them, with three corrections: Mural et al.'s "Unpublished, UNL" traits
are cited as Mural et al. 2022 (first reported there); Khaipho-Burch et al.'s Hung_2012 and Hung_2012_1
columns are split as Khaipho-Burch et al.'s S1 Table assigns each trait: Hung_2012_1 (incl. DTA, DTS, ASI)
to Hung et al. 2012a (Heredity), Hung_2012 (GDD photoperiod response, per environment) to Hung et al.
2012b (PNAS, ZmCCT); Lipka et al. 2014 is 2013 (the paper Khaipho-Burch et al. cite).
Every trait has `studyDoi` from STUDY_DOIS (a study without one stops the build).

The values are stored column-wise, once per trait, in the side-file's `publishedValues` block:
{"samples": [sample ids], "traits": {code: {"i": [sample index], "v": [value]}}}, rounded to 6
significant digits. The readers (js/snpaccession.js, tools/snpq.py) expand each value into the
sample's `traits` as [1, value, null, value, value], the record of the other published traits
(one value per line: n_obs 1, sd null). `published` lists the compilations, with the sha256 of
each source file.

Usage:
  python3 build_published_traits.py --mural-s2 S2.xlsx --mural-s3 S3.xlsx --kb-s3 s003.csv \
      [--traits data/traits/zmgrin2026.traits.json] [--samples data/zmgrin2026_samples.tsv]
Needs openpyxl for the two .xlsx files.
"""
import argparse, csv, hashlib, json, math, os, re, statistics, sys
from collections import Counter, OrderedDict, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

COMPILATIONS = OrderedDict([
    ("mural2022", {"citation": "Mural et al. 2022", "journal": "GigaScience", "doi": "10.1093/gigascience/giac080",
                   "code": "Mural2022"}),
    ("kb2023", {"citation": "Khaipho-Burch et al. 2023", "journal": "PLoS Genetics", "doi": "10.1371/journal.pgen.1010664",
                "code": "KB2023"}),
])
# original studies already in the side-file from the GRIN-side tables (T4b): not added again; their
# entries are given `study` so Accession Explorer groups and cites them like the others
ALREADY_IN = {"Mazaheri et al. 2019": "https://doi.org/10.1186/s12870-019-1653-x"}
CLASS = "LITERATURE"            # published per-line values; the older stalk BLUPs are LITERATURE_BLUP

GROUPS = {"FloweringTime": "Flowering time", "SeedComposition": "Seed composition", "Cellular/Biochemical": "Cellular / biochemical",
          "Inflorescence": "Inflorescence", "Vegetative": "Vegetative", "Root": "Root", "Agronomic": "Agronomic",
          "Disease": "Disease", "Insect": "Insect"}
POPULATIONS = {"WiDiv": "WiDiv", "SAM": "SAM diversity panel", "Ames": "Ames inbred panel", "MAP": "MAP"}


def norm(s):
    return re.sub(r"[^A-Z0-9]", "", str(s if s is not None else "").upper())


def sig(x, n=6):
    return float(f"{x:.{n}g}")


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def safe_code(s):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", s).strip("_")


def cap1(s):
    s = re.sub(r"\s+", " ", s).strip()
    return s[:1].upper() + s[1:] if s else s


# ---- line matching -------------------------------------------------------------------------
class Lines:
    def __init__(self, samples_tsv):
        with open(samples_tsv, encoding="utf-8", newline="") as fh:
            self.rows = list(csv.DictReader(fh, delimiter="\t"))
        self.idx = {k: defaultdict(set) for k in ("vcf", "name", "grin")}
        for s in self.rows:
            sid = s["sample_id"]
            self.idx["vcf"][norm(s["vcf_name"])].add(sid)
            for k in ("accession_name", "base_id"):
                self.idx["name"][norm(re.sub(r"^ZmG_", "", s[k]))].add(sid)
            if s["grin_accession"]:
                self.idx["grin"][norm(s["grin_accession"])].add(sid)

    def match(self, names, grin=None):
        """-> (sample ids, how) for one source row: VCF name, then line name, then GRIN number."""
        for how in ("vcf", "name"):
            for n in names:
                got = self.idx[how].get(norm(n))
                if n and got:
                    return frozenset(got), how
        g = norm(grin)
        if g and g != "NA" and self.idx["grin"].get(g):
            return frozenset(self.idx["grin"][g]), "grin"
        return frozenset(), None


def assign(rows, label):
    """rows: [(ids, how, payload)] -> {sample id: payload}; a sample claimed by a name match beats a
    GRIN-number match; two claims of the same strength drop the sample."""
    best = defaultdict(list)
    rank = {"vcf": 0, "name": 1, "grin": 2}
    for ids, how, payload in rows:
        for sid in ids:
            best[sid].append((rank[how], payload))
    out, clash = {}, []
    for sid, c in best.items():
        c.sort(key=lambda x: x[0])
        if len(c) > 1 and c[0][0] == c[1][0]:
            clash.append(sid); continue
        out[sid] = c[0][1]
    if clash:
        print(f"!! {label}: {len(clash)} lines claimed by two rows, left out: {sorted(clash)}")
    return out


# ---- trait names ---------------------------------------------------------------------------
ACRONYMS = {"gdd": "GDD", "asi": "ASI", "sam": "SAM", "dta": "DTA", "dts": "DTS", "dai": "DAI", "gt": "GT",
            "scmv": "SCMV", "smv": "SCMV", "pbaa": "PBAA", "audpc": "AUDPC", "ph": "PH", "eh": "EH", "dtr": "DTR"}
MURAL_NAMES = {   # TraitID base -> readable name, where splitting the camel case is not enough
    "SMVAUPDC": "SCMV area under the disease progress curve",
    "PH-EH": "Plant height minus ear height", "EHdivPH": "Ear height / plant height",
    "PHdivDTR": "Plant height / days to anthesis", "ASIGDD": "Anthesis-silking interval (GDD)",
    "ASI": "Anthesis-silking interval", "SilkingGDD": "Silking (GDD)", "AnthesisGDD": "Anthesis (GDD)",
    "avgEH": "Ear height", "peri": "Stalk rind periphery", "diffStalkDiamThickThin": "Stalk diameter difference (thick - thin)",
    "SAMHeight/Radius": "SAM height / radius", "SAMLog2vol": "SAM volume (log2)", "TotSugar": "Total sugar",
    "Ncombustion": "Nitrogen (combustion)", "Nkjeltec": "Nitrogen (Kjeltec)", "AnkomCrudeFiber": "Crude fiber (Ankom)",
    "Toruosity": "Tortuosity", "BulliformColNumber": "Bulliform column number", "BulliformColWidth": "Bulliform column width",
    "TasselOpenness": "Tassel openness", "TillersPerPlant": "Tillers per plant (presence / absence)",
    "SAMheight": "SAM height", "SAMarcLength": "SAM arc length", "Tassellength": "Tassel length",
    "StalkDiamThick": "Stalk diameter (thick side)", "StalkDiamThin": "Stalk diameter (thin side)",
    "CobWeightGrams": "Cob weight (moisture-adjusted)", "HundredKernelMassGrams": "100-kernel mass (moisture-adjusted)",
    "TotalGrainMassGrams": "Total grain mass", "RootLodgingPct": "Root lodging", "StalkLodgingPct": "Stalk lodging",
    "GrainPercentMoisture": "Grain moisture", "BushelAcreEquivalent": "Yield (bushels per acre equivalent)",
    "BraceRoot": "Brace roots",
}
MURAL_UNITS = {"CobWeightGrams": "g", "HundredKernelMassGrams": "g", "TotalGrainMassGrams": "g", "RootLodgingPct": "%",
               "StalkLodgingPct": "%", "GrainPercentMoisture": "%", "PercentFill": "%", "SilkingGDD": "GDD",
               "AnthesisGDD": "GDD", "ASIGDD": "GDD"}
STUDY_LABELS = {"Unpublished, UNL": "Mural et al. 2022",     # first reported in Mural et al. 2022
                "Lipka et al. 2014": "Lipka et al. 2013"}     # Khaipho-Burch et al.'s columns say 2014; the paper they cite is 2013
# DOI of every original study, from the two compilations' own reference lists (CrossRef deposits of
# doi:10.1093/gigascience/giac080 and doi:10.1371/journal.pgen.1010664), each checked on CrossRef on
# 2026-12-07 (first author, year, title). Labels are the compilations' author-year (online year where
# it differs from print: Azodi 2020 is online 2019, Cook 2012 online 2011, Zheng 2019 print 2020), with
# STUDY_LABELS' corrections. Hung et al. 2012b: Khaipho-Burch et al.'s list gives no DOI; found on CrossRef.
STUDY_DOIS = {
    "Azodi et al. 2020": "10.1105/tpc.19.00332", "Buckler et al. 2009": "10.1126/science.1174276",
    "Cook et al. 2012": "10.1104/pp.111.185033", "Gage et al. 2018": "10.1534/genetics.118.301487",
    "Gustafson et al. 2018": "10.2135/cropsci2017.11.0675", "Harjes et al. 2008": "10.1126/science.1150255",
    "Hirsch et al. 2014": "10.1105/tpc.113.119982", "Hu et al. 2018": "10.3389/fpls.2018.00110",
    "Hung et al. 2012a": "10.1038/hdy.2011.103", "Hung et al. 2012b": "10.1073/pnas.1203189109",
    "Krill et al. 2010": "10.1371/journal.pone.0009958", "Leiboff et al. 2015": "10.1038/ncomms9974",
    "Lin et al. 2017": "10.1186/s13059-017-1328-6", "Lin et al. 2020": "10.1534/g3.119.400884",
    "Lipka et al. 2013": "10.1534/g3.113.006148", "Mazaheri et al. 2019": "10.1186/s12870-019-1653-x",
    "Mural et al. 2022": "10.1093/gigascience/giac080", "Olukolu et al. 2013": "10.1534/genetics.112.147595",
    "Owens et al. 2014": "10.1534/genetics.114.169979", "Peiffer et al. 2014": "10.1534/genetics.113.159152",
    "Qiao et al. 2019": "10.1534/g3.119.400757", "Renk et al. 2021": "10.1002/tpg2.20115",
    "Romay et al. 2013": "10.1186/gb-2013-14-6-r55", "Samayoa et al. 2015": "10.1186/s12870-014-0403-3",
    "Schneider et al. 2021": "10.1111/pce.14135", "Sekhon et al. 2019": "10.1105/tpc.18.00930",
    "Shrestha et al. 2022": "10.1093/plphys/kiab390", "Zheng et al. 2019": "10.1104/pp.19.00752",
    "Zhou et al. 2021": "10.1093/plcell/koab134",
}


def study_year(st):
    m = re.search(r"(\d{4})", st or "")
    return int(m.group(1)) if m else 9999
SMV_DAI = re.compile(r"^SMV(\d+)DAI$")


def split_camel(s):
    s = s.replace("_", " ")
    s = re.sub(r"(?<=[a-z0-9])(?=[A-Z])|(?<=[A-Z])(?=[A-Z][a-z])", " ", s)
    words = []
    for w in s.split():
        lw = w.lower()
        words.append(ACRONYMS.get(lw, w if (w.isupper() and len(w) > 1) else lw))
    return cap1(" ".join(words))


def mural_base(trait_id):
    """'LeafCuticularConductance4_H' -> ('LeafCuticularConductance', '4')."""
    b = re.sub(r"_[A-Z]$", "", trait_id)
    m = re.match(r"^(.*?)(\d*)$", b)
    return m.group(1), m.group(2)


KB_TOKENS = OrderedDict([   # applied in order to the trait part of a KB2023 column, lower case, on word edges
    ("tassprimbranchno", "tassel primary branch number"), ("tasslength", "tassel length"),
    ("upperleafangle", "upper leaf angle"), ("cobdiam", "cob diameter"), ("coblength", "cob length"),
    ("earrowno", "ear row number"), ("kernelnoperrow", "kernels per row"), ("earmass", "ear mass"), ("cobmass", "cob mass"),
    ("totalkernelweight", "total kernel weight"), ("weight20kernels", "20-kernel weight"), ("totalkernelno", "total kernel number"),
    ("nodenumberbelowear", "nodes below ear"), ("nodenumberaboveear", "nodes above ear"), ("numbraceroots", "brace root number"),
    ("plantheight", "plant height"), ("earheight", "ear height"), ("leaflength", "leaf length"), ("leafwidth", "leaf width"),
    ("gossswilt", "Goss's wilt"), ("lesionmean", "lesion (mean)"), ("heightmean", "height (mean)"),
    ("leafnummean", "leaf number (mean)"), ("lesionestimate", "lesion (estimate)"),
    ("shootapicalmeristem", "SAM"), ("zeaxanth in", "zeaxanthin"), ("beta crypto xanthin", "beta-cryptoxanthin"),
    ("alpha carote", "alpha-carotene"), ("provitamina", "provitamin A"), ("um cubed", "(um^3)"),
    ("photo resp", "photoperiod response"), ("totalcarotenoids", "total carotenoids"),
    ("totalcarotenes", "total carotenes"), ("totalxanthophylls", "total xanthophylls"), ("betacarotene", "beta carotene"),
    ("starch kernel", "kernel starch"), ("protein kernel", "kernel protein"), ("oil kernel", "kernel oil"),
    ("sweet", "sweet corn"),
])
KB_PHRASES = [  # whole-string rewrites after the tokens
    (r"^dta$", "days to anthesis"), (r"^dts$", "days to silking"), (r"^asi$", "anthesis-silking interval"),
    (r"^gdd dta\b", "GDD to anthesis"), (r"^gdd dts\b", "GDD to silking"), (r"^gdd asi\b", "anthesis-silking interval (GDD)"),
    (r"^dta\b", "days to anthesis"), (r"^dts\b", "days to silking"),
]


KB_FAMILIES = {"Aspartate": "aspartate", "Glutamate": "glutamate", "BCAA": "BCAA", "Shikimate": "shikimate"}


def kb_trait_name(t):
    # Shrestha et al. 2022 amino acids: one-letter codes keep their case
    m = re.match(r"^(.+?)_(Aspartate|Glutamate|BCAA|Shikimate)_family_related_ratios_kernel_aminoacid$", t, re.I)
    if m:
        fam = next(v for k, v in KB_FAMILIES.items() if k.lower() == m.group(2).lower())
        return f"{m.group(1).replace('_div_', ' / ').upper()} ({fam}-family ratio)"
    m = re.match(r"^([A-Z][a-z]{2})(?:_div)?_Total_Relative_composition_PBAA_kernel_aminoacid$", t)
    if m:
        return f"{m.group(1)} (relative to total, PBAA)"
    s = t.replace("_div_", " / ").replace("_plus_", " + ").replace("startparen_", "(").replace("_endparen", ")")
    s = s.replace("_", " ")
    # amino acids: 'Ala Absolute PBAA kernel aminoacid' and the ratio families
    s = re.sub(r"\s*kernel aminoacid$", "", s)
    s = re.sub(r"\s+Absolute PBAA$", " (absolute, PBAA)", s)
    s = re.sub(r"\s+Total Relative composition PBAA$", " (relative to total, PBAA)", s)
    s = re.sub(r"\s+/ Total Relative composition PBAA$", " / total (PBAA)", s)
    s = re.sub(r"\s+Aspartate family related ratios$", " (aspartate-family ratio)", s)
    s = re.sub(r"\s+Glutamate family related ratios$", " (glutamate-family ratio)", s)
    s = re.sub(r"\s+mediterranean corn borer$", " (Mediterranean corn borer)", s)
    s = re.sub(r"\s+(no aluminum control|aluminum treatment)$", lambda m: f" ({m.group(1)})", s)
    low = s.lower()
    for k, v in KB_TOKENS.items():
        low = re.sub(r"\b%s\b" % re.escape(k), v, low)
    for pat, rep in KB_PHRASES:
        low = re.sub(pat, rep, low)
    low = re.sub(r"\b(alpha|beta|gamma|delta|zeta) (carotenes?|cryptoxanthin|tocopherols?|tocotrienols?|xanthophylls)\b", r"\1-\2", low)
    low = re.sub(r" (long|short)$", r", \1 days", low)
    low = re.sub(r" ((?:nc|mo|il|fl|pr|ny)0\d)$", lambda m: f" ({m.group(1).upper()})", low)
    low = low.replace("mediterranean", "Mediterranean").replace("goss's", "Goss's")
    for a in ("gdd", "asi", "sam", "pbaa", "dta", "dts", "nc06", "mo06", "il06", "fl06", "pr06", "nc07", "ny07", "il07", "fl07"):
        low = re.sub(r"\b%s\b" % a, a.upper(), low)
    low = re.sub(r"\b(ala|arg|asx|glx|his|ile|leu|lys|met|phe|pro|ser|thr|tyr|val)\b", lambda m: m.group(1).capitalize(), low)
    low = re.sub(r"\b(mm|cm|um)\b(?!\))", r"(\1)", low)
    return cap1(low)


KB_COL = re.compile(r"^(?P<t>.+?)_(?P<stat>BLUP_BLUP|BLUP|BLUE|blup|blue|lsmeans|least_square_means|raw)_"
                    r"(?P<a>[A-Z][A-Za-z]+)_(?P<y>\d{4})(?P<n>_\d+)?_goodman$")
KB_STAT = {"blup": "BLUP", "blup_blup": "BLUP", "blue": "BLUE", "lsmeans": "LS mean", "least_square_means": "LS mean", "raw": "raw mean"}


def kb_group(study, t):
    tl = t.lower()
    if study.startswith(("Owens", "Lipka", "Harjes", "Cook", "Shrestha")) or "sweet" in tl: return "Seed composition"
    if study.startswith("Samayoa"): return "Insect"
    if study.startswith(("Hu ", "Olukolu")): return "Disease"
    if study.startswith("Krill") or "braceroot" in tl: return "Root"
    if re.search(r"\b(dta|dts|asi)\b|gdd", tl.replace("_", " ")): return "Flowering time"
    if "shootapicalmeristem" in tl: return "Cellular / biochemical"
    if re.search(r"tass|cob|ear(rowno|mass)|kernel|diameter_(ear|above|below)", tl): return "Inflorescence"
    return "Vegetative"


def trial_places(v):
    """Mural et al.'s FieldExperimentLocations -> readable places:
    'Arlington_WI; WestMadison_WI' -> 'Arlington, WI and West Madison, WI'; 'Limpopo_SouthAfrica' -> 'Limpopo, South Africa'."""
    if not v: return ""
    out = []
    for part in str(v).split(";"):
        bits = [re.sub(r"(?<=[a-z])(?=[A-Z])", " ", b.strip()) for b in part.strip().split("_") if b.strip()]
        if bits: out.append(", ".join(bits))
    return out[0] if len(out) == 1 else ", ".join(out[:-1]) + " and " + out[-1] if out else ""


def trial_years(v):
    """'2008; 2009; 2010; 2013; 2014; 2015' -> '2008–2010, 2013–2015' (consecutive years as a range)."""
    ys = sorted({int(y) for y in re.findall(r"\d{4}", str(v or ""))})
    runs = []
    for y in ys:
        if runs and y == runs[-1][1] + 1: runs[-1][1] = y
        else: runs.append([y, y])
    return ", ".join(str(a) if a == b else f"{a}–{b}" for a, b in runs)


def unit_of(text, stat_name=""):
    m = re.search(r"\((cm|mm|um|um\^3|g|grams|%)\)", text)
    if m: return {"grams": "g", "um": "µm", "um^3": "µm³"}.get(m.group(1), m.group(1))
    t = text.lower()
    if "(gdd)" in t or t.startswith("gdd") or "growing degree days" in t: return "GDD"
    if t.startswith(("days to",)): return "days"
    return ""


# ---- sources -------------------------------------------------------------------------------
def read_mural(s2, s3, lines):
    import openpyxl
    M = list(openpyxl.load_workbook(s3, read_only=True).worksheets[0].iter_rows(values_only=True))
    mh = [str(x) for x in M[0]]
    meta = {r[0]: dict(zip(mh, r)) for r in M[1:] if r[0]}
    G = list(openpyxl.load_workbook(s2, read_only=True).worksheets[0].iter_rows(values_only=True))
    h = [str(x) for x in G[0]]
    first = h.index("SilkingGDD_L") if "SilkingGDD_L" in h else 10
    cols = h[first:]
    missing = [c for c in cols if c not in meta]
    if missing: sys.exit(f"Mural S3 has no metadata row for {missing}")
    rows, how = [], Counter()
    for r in G[1:]:
        alt = [x.strip() for x in str(r[h.index("AlternateNames")] or "").split(";")]
        ids, kind = lines.match([r[0]], r[h.index("PINumber")])
        if not ids:
            ids, kind = lines.match(alt)
        how[kind] += 1
        if ids: rows.append((ids, kind, r))
    print(f"[mural2022] {len(G) - 1} rows: " + ", ".join(f"{k or 'unmatched'} {n}" for k, n in how.most_common()))
    per = assign(rows, "mural2022")
    # names: base from the TraitID, qualified within a study by the original name or the TraitID's number
    bases = defaultdict(list)
    for c in cols:
        b, n = mural_base(c)
        bases[(meta[c]["SourcePaper"], b.lower())].append(c)
    clean = lambda v: re.sub(r"\s+", " ", str(v or "").replace("_", " ")).strip()
    where = lambda x: f"{clean(meta[x]['FieldExperimentLocations']).replace(';', ',')} {clean(meta[x]['FieldExperimentYears'])}".strip()
    traits = OrderedDict()
    for c in cols:
        m = meta[c]
        b, n = mural_base(c)
        dai = SMV_DAI.match(b)
        name = (f"SCMV incidence, {dai.group(1)} days after inoculation (%)" if dai
                else MURAL_NAMES.get(b) or split_camel(b))
        orig = re.sub(r"\s+", " ", str(m["TraitNameInOriginalSource"] or "")).strip()
        grp = bases[(m["SourcePaper"], b.lower())]
        if len(grp) > 1:      # qualify: by place and year where those differ, else by the original name, else the number
            origs = {norm(meta[x]["TraitNameInOriginalSource"]) for x in grp}
            if len({where(x) for x in grp}) == len(grp):
                name = f"{name}, {where(c)}"
            elif len(origs) == len(grp) and norm(orig) != norm(name):
                name = f"{name} ({clean(orig)})"
            elif n:
                name = f"{name} {n}"
        i = h.index(c)
        vals = {sid: float(r[i]) for sid, r in per.items() if isinstance(r[i], (int, float)) and math.isfinite(r[i])}
        study = str(m["SourcePaper"]).strip()
        traits[c] = {
            "name": name, "study": STUDY_LABELS.get(study, study),
            "originalName": orig, "group": GROUPS.get(m["PhenotypeGroup"], m["PhenotypeGroup"]),
            "population": POPULATIONS.get(m["PopulationScored"], m["PopulationScored"]),
            "locations": trial_places(m.get("FieldExperimentLocations")),
            "years": trial_years(m.get("FieldExperimentYears")), "note": m.get("Comments") or "",
            "unit": MURAL_UNITS.get(b) or unit_of(orig) or unit_of(name), "stat": "", "values": vals}
    return traits


def read_kb(s003, lines):
    with open(s003, encoding="cp1252", newline="") as fh:
        R = list(csv.DictReader(fh))
    h = list(R[0])
    cols = h[h.index("Subpopulation") + 1:]
    rows, how = [], Counter()
    for r in R:
        ids, kind = lines.match([r["Entry_ID"], r["Entry_ID_noSpaces"], re.sub(r"^282set_", "", r["hapmap_names"])], r["accession"])
        how[kind] += 1
        if ids: rows.append((ids, kind, r))
        else: print(f"   kb2023: no line for {r['Entry_ID']} ({r['accession']})")
    print(f"[kb2023]    {len(R)} rows: " + ", ".join(f"{k or 'unmatched'} {n}" for k, n in how.most_common()))
    # a line listed twice (P39) keeps its values only where the rows agree
    by = defaultdict(list)
    for ids, kind, r in rows:
        by[ids].append((kind, r))
    traits = OrderedDict()
    for c in cols:
        m = KB_COL.match(c)
        if not m: sys.exit(f"kb2023: cannot read column {c!r}")
        study = f"{m.group('a')} et al. {m.group('y')}" + (f" [{m.group('n')[1:]}]" if m.group("n") else "")
        study = STUDY_LABELS.get(study, study)
        if m.group("a") == "Hung" and m.group("y") == "2012":
            # two papers from the same field trials. Khaipho-Burch et al.'s S1 Table (per-trait publication DOIs)
            # puts every Hung_2012_1 column (incl. DTA, DTS, ASI) in the Heredity paper (2012a) and the Hung_2012
            # columns (GDD photoperiod response, per-environment GDD) in the PNAS ZmCCT paper (2012b)
            study = "Hung et al. 2012a" if m.group("n") == "_1" else "Hung et al. 2012b"
        name = kb_trait_name(m.group("t"))
        vals = {}
        for ids, rs in by.items():
            v = {r[c] for _, r in rs if r[c] not in ("", "NA")}
            if len(v) == 1:
                x = float(v.pop())
                if math.isfinite(x):
                    for sid in ids: vals[sid] = x
            elif len(v) > 1:
                print(f"   kb2023: {sorted(ids)} has two values for {c}; left out")
        traits[c] = {"name": name, "study": study, "originalName": c, "group": kb_group(study, m.group("t")),
                     "population": "MAP", "locations": "", "years": "", "note": "",
                     "unit": unit_of(name), "stat": KB_STAT[m.group("stat").lower()], "values": vals}
    return traits


# ---- duplicates ----------------------------------------------------------------------------
def study_key(s):
    return norm(re.sub(r"\s*\[\d+\]$", "", s or ""))


def same_values(a, b):
    k = [x for x in a if x in b]
    if len(k) < 20: return False
    # cheap screen: copies agree line by line (to rounding) on the first few lines they share
    if any(abs(a[x] - b[x]) > 0.02 * (abs(a[x]) + abs(b[x])) + 1e-9 for x in k[:5]): return False
    xa, xb = [a[x] for x in k], [b[x] for x in k]
    if len(set(xa)) < 2 or len(set(xb)) < 2: return False
    sd = statistics.pstdev(xb)
    return statistics.correlation(xa, xb) >= 0.999 and abs(statistics.mean(xa) - statistics.mean(xb)) <= 0.01 * sd


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--mural-s2", required=True); ap.add_argument("--mural-s3", required=True)
    ap.add_argument("--kb-s3", required=True)
    ap.add_argument("--traits", default=os.path.join(ROOT, "data", "traits", "zmgrin2026.traits.json"))
    ap.add_argument("--samples", default=os.path.join(ROOT, "data", "zmgrin2026_samples.tsv"))
    a = ap.parse_args()

    lines = Lines(a.samples)
    with open(a.traits, encoding="utf-8") as fh:
        tj = json.load(fh, object_pairs_hook=OrderedDict)
    dic, samples = tj["dictionary"], tj["samples"]
    # idempotent: take out what an earlier run added
    old = [k for k, d in dic.items() if d.get("compilation")]
    tj.pop("publishedValues", None); tj.pop("published", None)
    for k in old:
        del dic[k]
    for s in samples.values():
        for k in old:
            s["traits"].pop(k, None)
    if old: print(f"[reset]     removed {len(old)} traits from an earlier run")

    sources = OrderedDict([("mural2022", read_mural(a.mural_s2, a.mural_s3, lines)), ("kb2023", read_kb(a.kb_s3, lines))])
    files = {"mural2022": [a.mural_s2, a.mural_s3], "kb2023": [a.kb_s3]}

    # numeric traits already in the side-file, for the repeat check (they always win)
    existing = {}
    for k, d in dic.items():
        if d.get("scale") == "numeric":
            existing[k] = {sid: s["traits"][k][1] for sid, s in samples.items()
                           if k in s["traits"] and isinstance(s["traits"][k][1], (int, float))}
    present = {d.get("url") for d in dic.values()}
    for st, url in ALREADY_IN.items():        # name the original study of the traits already there
        for d in dic.values():
            if d.get("url") == url and not d.get("compilation"):
                d["study"], d["studyDoi"] = st, STUDY_DOIS[st]
                d["alsoCompiledIn"] = [COMPILATIONS["mural2022"]["citation"]]   # Mural et al. carry them too (left out here)
    for cid, ts in sources.items():
        for col in [c for c, t in ts.items() if ALREADY_IN.get(t["study"]) in present]:
            print(f"   {cid}: {col} ({ts[col]['study']}) is already in the side-file; left out")
            del ts[col]
    nodoi = sorted({t["study"] for ts in sources.values() for t in ts.values() if t["study"] not in STUDY_DOIS})
    if nodoi: sys.exit(f"no DOI in STUDY_DOIS for {nodoi}")
    candidates = [(cid, col, t) for cid, ts in sources.items() for col, t in ts.items() if t["values"]]
    empty = [(cid, col) for cid, ts in sources.items() for col, t in ts.items() if not t["values"]]
    for cid, col in empty:
        print(f"   {cid}: {col} has no value for any line of this release; left out")
    order = {(cid, col): i for i, (cid, col) in enumerate((c, k) for c, ts in sources.items() for k in ts)}
    cand, dropped = [], []
    for cid, col, t in candidates:          # 1. repeats of a trait already in the side-file: left out
        dup = next((k for k, v in existing.items() if same_values(t["values"], v)), None)
        if dup: dropped.append((cid, col, dup))
        else: cand.append((cid, col, f"{COMPILATIONS[cid]['code']}.{safe_code(col)}", t))
    for cid, col, dup in dropped:
        print(f"   {cid}: {col} repeats {dup} (r >= 0.999, same mean); left out")
    # 2. new traits that repeat each other: one trait, the earliest study first
    parent = list(range(len(cand)))
    def find(i):
        while parent[i] != i: parent[i] = parent[parent[i]]; i = parent[i]
        return i
    for i in range(len(cand)):
        for j in range(i + 1, len(cand)):
            if find(i) != find(j) and same_values(cand[i][3]["values"], cand[j][3]["values"]):
                parent[find(j)] = find(i)
    groups = defaultdict(list)
    for i, c in enumerate(cand): groups[find(i)].append(c)
    keep = []
    for g in groups.values():
        g.sort(key=lambda c: (study_year(c[3]["study"]), -len(c[3]["values"]), order[(c[0], c[1])]))
        cid, col, code, t = g[0]
        t = dict(t)
        vals = {}
        for c in reversed(g): vals.update(c[3]["values"])      # every copy's lines; the first copy's value wins
        t["values"] = vals
        t["alsoIn"] = []
        for c in g[1:]:
            st = c[3]["study"]
            if study_key(st) != study_key(t["study"]) and st not in t["alsoIn"]: t["alsoIn"].append(st)
        t["mergedFrom"] = [f"{COMPILATIONS[c[0]]['code']}:{c[1]}" for c in g[1:]]
        t["compilations"] = sorted({c[0] for c in g}, key=list(COMPILATIONS).index)
        t["unit"] = t["unit"] or next((c[3]["unit"] for c in g if c[3]["unit"]), "")
        keep.append((cid, col, code, t))
        if len(g) > 1:
            print(f"   {code} ({t['study']}{''.join(', via ' + s for s in t['alsoIn'])}) also stands for "
                  f"{', '.join(t['mergedFrom'])}: {len(vals)} lines")
    keep.sort(key=lambda x: order[(x[0], x[1])])

    # names must be unique across the side-file: add the study, then the compilation if needed
    taken = Counter(d.get("name") for d in dic.values())
    full = {}
    src = lambda t: t["study"] + "".join(", via " + s for s in t["alsoIn"])
    for cid, col, code, t in keep:
        full[code] = f"{t['name']} ({src(t)})"
    clash = Counter(full.values())
    comps_of = defaultdict(set)          # a study taken from both compilations names the compilation on every trait
    for _, _, _, t in keep: comps_of[study_key(t["study"])].update(t["compilations"])
    for cid, col, code, t in keep:
        if clash[full[code]] > 1 or taken[full[code]] or len(comps_of[study_key(t["study"])]) > 1:
            full[code] = f"{t['name']} ({src(t)}, via {COMPILATIONS[cid]['citation']})"
    if len(set(full.values())) != len(full):
        sys.exit("trait names are not unique: " + str([n for n, c in Counter(full.values()).items() if c > 1]))

    n_vals = 0
    added = Counter()
    order_ids = list(samples)
    pos = {sid: i for i, sid in enumerate(order_ids)}
    pv = tj["publishedValues"] = OrderedDict([("samples", order_ids), ("traits", OrderedDict())])
    for cid, col, code, t in keep:
        C = COMPILATIONS[cid]
        d = OrderedDict([("name", full[code]), ("class", CLASS), ("category", t["group"]), ("scale", "numeric"),
                         ("unit", t["unit"]), ("url", "https://doi.org/" + C["doi"]),
                         ("compilation", C["citation"]), ("compilationDoi", C["doi"]), ("study", t["study"]),
                         ("sourceColumn", col), ("originalName", t["originalName"]), ("population", t["population"])])
        for k in ("stat", "locations", "years", "note"):
            if t[k]: d[k] = t[k]
        d["studyDoi"] = STUDY_DOIS[t["study"]]
        if t["alsoIn"]: d["alsoIn"], d["alsoInDoi"] = t["alsoIn"], [STUDY_DOIS[x] for x in t["alsoIn"]]
        if len(t["compilations"]) > 1: d["alsoCompiledIn"] = [COMPILATIONS[c]["citation"] for c in t["compilations"] if c != cid]
        if t["mergedFrom"]: d["mergedFrom"] = t["mergedFrom"]
        dic[code] = d
        added[cid] += 1
        ii = sorted(pos[sid] for sid in t["values"])
        pv["traits"][code] = {"i": ii, "v": [sig(t["values"][order_ids[i]]) for i in ii]}
        n_vals += len(ii)

    tj["published"] = [OrderedDict([("id", cid), ("citation", C["citation"]), ("journal", C["journal"]), ("doi", C["doi"]),
                                    ("traits", added[cid]),
                                    ("lines", len({i for k, c in pv["traits"].items() if k.startswith(C["code"] + ".") for i in c["i"]})),
                                    ("files", {os.path.basename(p): sha256(p) for p in files[cid]})])
                       for cid, C in COMPILATIONS.items()]
    tmp = a.traits + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(tj, fh, separators=(",", ":"), ensure_ascii=False)
    os.replace(tmp, a.traits)
    for p in tj["published"]:
        print(f"[{p['id']}] {p['traits']} traits on {p['lines']} lines")
    print(f"[traits]    {len(dropped)} repeats left out; {n_vals} values added; {len(dic)} traits in all -> "
          f"{a.traits} ({os.path.getsize(a.traits) / 1024:.0f} KB)")


if __name__ == "__main__":
    main()
