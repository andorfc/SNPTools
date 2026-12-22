#!/usr/bin/env python3
"""snpq.py -- the query library behind the Maize SNPToolBox MCP server (mcp.php).

One call = one process, like processForm.php -> h5_to_vcf.py: mcp.php validates the JSON-RPC
request, then runs

    python tools/snpq.py            (request JSON on stdin: {"tool": ..., "args": {...}, "site": "https://.../"})

and relays the JSON answer. Every tool reads the same files the pages read -- the variant stores
and their site-QC sidecars (hdf5/grin2026), js/zmgrin.catalog.js (passport), data/traits
(GRIN descriptors), js/zmgrin.lineqc.js, js/snpcurate.data.js (the SNPCurate registry as built),
data/qc/zmgrin2026.scorecal.json (composite calibration), gff/genes_index.txt, data/gwas and
distance/zmgrin2026 -- through the mirrors of the page logic in tools/build_snpcurate.py (site QC
rule, consequence classes, composite z and priority tiers, annotation parsing), so an answer here
agrees with what the same question shows on the page.

Answers are bounded (CAPS below) and every one carries `links`: Maize SNPToolBox permalinks (#tool/thing
hash routes) that open the same view on the site. Errors are {"ok": false, "error": {"code",
"message"}}; the codes are invalid_params, not_found, too_large and unavailable.

    python tools/snpq.py --list            the tool names
    python tools/snpq.py <tool> '<json>'   one call from the command line
"""
import bisect, csv, glob, json, os, re, signal, sys, time
from collections import Counter, OrderedDict
T_START = time.time()

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import numpy as np                                                   # noqa: E402
import h5py                                                          # noqa: E402
from build_snpcurate import (site_qc, impact_class, impact_priority, annotations, entry_for,   # noqa: E402
                             scores_of, composite_of, parse_info, num, clean_tok, SEVERITY,
                             FIXED, GT_WORD, B73, load_catalog, gene_index, trait_by_genotype)

FAMILY = 'zmgrin2026'
CHROMS = ['chr%d' % i for i in range(1, 11)]
DATASETS = OrderedDict([
    ('zmgrin2026_imp', {'suffix': '_impute', 'name': 'MaizeGDB GRIN-linked 2026 · Imputed (Grzybowski 2023 sites)',
                        'note': 'Beagle 5-imputed calls at the Grzybowski et al. 2023 sites; every line has a call at every site.'}),
    ('zmgrin2026_hq', {'suffix': '_HQ', 'name': 'MaizeGDB GRIN-linked 2026 · High Quality',
                       'note': 'The same lines at the sites that pass the High Quality rule (>= 1 carrier and, at sites with >= 10 carriers, LD max R² >= 0.2).'}),
])
CAPS = {'max_span_bp': 250000, 'max_flank_bp': 50000, 'max_rows': 500, 'default_rows': 100,
        'max_lines': 100, 'max_sites': 50, 'max_names': 200, 'max_list': 200, 'max_top': 100,
        'tree_span_bp': 10_000_000, 'inline_matrix_lines': 100, 'inline_genotype_cells': 20_000}
# The VCF a call may build (sites x lines): ~13 M calls/s and ~0.28 bytes/call gzipped, so 2e8 is ~15 s and ~56 MB
GENOTYPES_MAX_CELLS = int(float(os.environ.get('SNPMAIZE_GENOTYPES_MAX_CELLS') or 2e8))
DOWNLOAD_DIR = 'vcf'                     # the folder processForm.php serves its VCFs from; files here are pruned after a TTL
CLASSES = ('missense', 'lof', 'splice', 'indel', 'syn', 'other')
TIERS = ('TOP', 'HIGH', 'MODERATE', 'LOW')
QC_SETS = {'usable': ('PASS', 'HET_ELEVATED'), 'pass': ('PASS',),
           'all': ('PASS', 'HET_ELEVATED', 'HET_ONLY', 'HET_EXCESS', 'NO_CARRIER')}
PANELS = {'nam': 'inNAM', 'map': 'inAmes282', 'widiv': 'inWiDiv'}
# The catalog stores the MAP panel as "Ames282" (and the flag inAmes282); the API names it MAP, as the pages do.
PANEL_NAME = {'Ames282': 'MAP'}
PASSPORT_KEY = {'inAmes282': 'inMAP'}
def panel_name(p): return PANEL_NAME.get(p, p)
PASSPORT = ('id', 'label', 'strain', 'grin', 'genotypeId', 'run', 'namFounder', 'panel', 'inNAM', 'inAmes282', 'inWiDiv',
            'country', 'state', 'originType', 'improvement', 'pedigree', 'subpop', 'era', 'species', 'kernelType',
            'cobColor', 'kernelColor', 'nTraits')
MAIZEGDB_GENE = 'https://www.maizegdb.org/gene_center/gene/'
MAIZEGDB_MCP = 'https://beta.maizegdb.org/mcp'
GRIN_SEARCH = 'https://npgsweb.ars-grin.gov/gringlobal/search?q='


class QueryError(Exception):
    def __init__(self, message, code='invalid_params', **extra):
        super().__init__(message)
        self.code, self.extra = code, extra


# ---------------------------------------------------------------- loaders (each file once per process)
_C = {}


def cached(name, fn):
    if name not in _C: _C[name] = fn()
    return _C[name]


def js_object(path, assign_re):
    s = open(os.path.join(ROOT, path), encoding='utf-8').read()
    m = re.search(assign_re, s)
    if not m: raise QueryError(f'{path} does not carry the expected assignment', 'unavailable')
    return json.JSONDecoder().raw_decode(s, m.end())[0]


def catalog():       return cached('catalog', lambda: load_catalog(ROOT))
def family():        return cached('family', lambda: js_object('js/zmgrin.catalog.js', r'families\["zmgrin2026"\]\s*=\s*'))
def load_traits(path):
    """The trait side-file, with the published values (stored column-wise in `publishedValues` by
    tools/build_published_traits.py) expanded into each sample's traits as [1, value, None, value, value]."""
    t = json.load(open(path, encoding='utf-8'))
    pv = t.pop('publishedValues', None)
    if pv:
        ids = pv['samples']
        for code, c in pv['traits'].items():
            for i, x in zip(c['i'], c['v']):
                t['samples'].setdefault(ids[i], {'traits': {}}).setdefault('traits', {})[code] = [1, x, None, x, x]
    return t


def traits():        return cached('traits', lambda: load_traits(os.path.join(ROOT, 'data', 'traits', 'zmgrin2026.traits.json')))
PUBLISHED_FIELDS = ('study', 'studyDoi', 'alsoIn', 'alsoInDoi', 'compilation', 'compilationDoi', 'alsoCompiledIn',
                    'stat', 'population', 'locations', 'years')


def published_fields(d):
    """A published trait's attribution: the original study and the compilation it was taken from."""
    return {k: d[k] for k in PUBLISHED_FIELDS if d.get(k)}
def line_qc():       return cached('lineqc', lambda: js_object('js/zmgrin.lineqc.js', r'window\.SNP_LINE_QC\["zmgrin2026"\]\s*=\s*'))
def curate():        return cached('curate', lambda: js_object('js/snpcurate.data.js', r'window\.SNP_CURATE\s*=\s*'))
def scorecal():      return cached('scorecal', lambda: json.load(open(os.path.join(ROOT, 'data', 'qc', 'zmgrin2026.scorecal.json'), encoding='utf-8')))
def genes():         return cached('genes', lambda: gene_index(ROOT))
def siteqc_summary():
    p = os.path.join(ROOT, 'data', 'qc', 'zmgrin2026.siteqc.summary.json')
    return cached('siteqc', lambda: json.load(open(p, encoding='utf-8')) if os.path.isfile(p) else None)
def gwas_manifest(): return cached('gwas', lambda: json.load(open(os.path.join(ROOT, 'data', 'gwas', 'manifest.json'), encoding='utf-8')))


def norm_key(s):   return str('' if s is None else s).replace('﻿', '').strip().strip('"\'').lower()
def loose_key(s):  return re.sub(r'[^a-z0-9]+', '', norm_key(s))


def acc_index():      # buildAccIndex in js/snpversity.js: id, run, founder, label, GRIN accession, line name, genotype id
    def build():
        idx = {}
        def add(k, i):
            if k: idx.setdefault(k, set()).add(i)
        for a in catalog().values():
            keys = [a.get(k) for k in ('id', 'run', 'founder', 'label', 'grin', 'strain', 'genotypeId')]
            if a.get('founder') and a.get('run'):
                keys += [a['founder'] + '_' + a['run'], a['run'] + '_' + a['founder']]
            for v in keys:
                if v: add(norm_key(v), a['id']); add(loose_key(v), a['id'])
        return idx
    return cached('accidx', build)


def resolve_line(raw):
    """One name -> {query, ids, via} (ids: the accession ids it names) or None."""
    line = str(raw or '').replace('﻿', '').strip()
    if not line: return None
    idx = acc_index()
    for t in [line] + [x.strip().strip('"\'') for x in re.split(r'[,\t;|]+', line)]:
        hit = idx.get(norm_key(t)) or idx.get(loose_key(t))
        if hit: return {'query': line, 'ids': sorted(hit), 'via': t}
    return {'query': line, 'ids': [], 'via': None}


def resolve_lines(names, cap=CAPS['max_lines']):
    names = [str(n) for n in as_list(names) if str(n).strip()]
    if not names: raise QueryError('lines: give at least one line name, GRIN accession (PI 550473) or id (ZmG_B73).')
    if len(names) > cap: raise QueryError(f'lines: at most {cap} names per call ({len(names)} given).', 'too_large')
    ids, seen, unresolved = [], set(), []
    for n in names:
        r = resolve_line(n)
        if not r: continue
        if not r['ids']: unresolved.append(n); continue
        for i in r['ids']:
            if i not in seen: seen.add(i); ids.append(i)
    return ids, unresolved


def one_line(name):
    r = resolve_line(name)
    if not r or not r['ids']:
        cands = search_lines(str(name or ''))[:8]
        hint = ('; did you mean ' + ', '.join(f"{a['label']} ({a['id']})" for a in cands) + '?') if cands else ''
        raise QueryError(f'No line answers to "{name}"{hint}', 'not_found')
    if len(r['ids']) > 1:
        raise QueryError(f'"{name}" names {len(r["ids"])} lines: ' + ', '.join(r['ids'][:10]) + '. Give one id.', 'invalid_params')
    return catalog()[r['ids'][0]]


def search_lines(q, pedigree=False):
    """Lines whose id, name, GRIN accession or genotype id contain q (or whose pedigree does, with pedigree=True);
    the lines q names exactly come first."""
    q = norm_key(q)
    if not q: return []
    exact = (resolve_line(q) or {}).get('ids') or []
    out = []
    for a in catalog().values():
        keys = ('id', 'label', 'strain', 'grin', 'run', 'genotypeId') + (('pedigree',) if pedigree else ())
        hay = ' '.join(str(a.get(k) or '') for k in keys).lower()
        if q in hay or a['id'] in exact: out.append(a)
    return sorted(out, key=lambda a: (a['id'] not in exact, a.get('label') or a['id']))


def line_qc_of(sid):
    q = (line_qc().get('lines') or {}).get(sid)
    if not q: return None
    labels = {'I': 'Inbred', 'E': 'Elevated heterozygosity', 'H': 'Heterozygous sample'}
    return {'het_share': q[0], 'class': q[1], 'label': labels.get(q[1], q[1])}


def line_brief(a):
    return {'id': a['id'], 'label': a.get('label'), 'grin': a.get('grin'), 'subpop': a.get('subpop'), 'country': a.get('country'),
            'kernel_type': a.get('kernelType'), 'panel': panel_name(a.get('panel')),
            'panels': [n for n, k in (('NAM', 'inNAM'), ('MAP', 'inAmes282'), ('WiDiv', 'inWiDiv')) if a.get(k) == 'yes'],
            'nam_founder': a.get('namFounder'), 'line_qc': line_qc_of(a['id'])}


# ---------------------------------------------------------------- arguments
def as_list(v):
    if v is None: return []
    if isinstance(v, (list, tuple)): return list(v)
    return [x.strip() for x in re.split(r'[,\n;]+', str(v)) if x.strip()]


def arg_int(args, key, default=None, lo=None, hi=None):
    v = args.get(key, default)
    if v in (None, ''): return default
    try: v = int(v)
    except (TypeError, ValueError): raise QueryError(f'{key}: an integer is required, not {v!r}')
    if lo is not None and v < lo: raise QueryError(f'{key}: at least {lo}')
    if hi is not None and v > hi: raise QueryError(f'{key}: at most {hi}', 'too_large')
    return v


def arg_float(args, key, default=None):
    v = args.get(key, default)
    if v in (None, ''): return default
    try: return float(v)
    except (TypeError, ValueError): raise QueryError(f'{key}: a number is required, not {v!r}')


def arg_enum(args, key, allowed, default=None):
    v = args.get(key, default)
    if v in (None, ''): return default
    v = str(v).strip()
    for a in allowed:
        if v.lower() == a.lower(): return a
    raise QueryError(f'{key}: one of {", ".join(allowed)}')


def arg_dataset(args):
    return arg_enum(args, 'dataset', list(DATASETS), 'zmgrin2026_imp')


def parse_region(text):
    s = str(text or '').strip().replace(',', '').replace(' ', '')
    m = re.match(r'^(?:chr)?(\d{1,2})[:\-_.](\d+)(?:[\-_.]{1,2}|:)(\d+)$', s, re.I)
    if not m: raise QueryError(f'region: use chr:start-end on B73 v5, e.g. chr4:46640000-46660000 (got {text!r})')
    chrom, start, end = 'chr' + m.group(1), int(m.group(2)), int(m.group(3))
    if chrom not in CHROMS: raise QueryError(f'region: chromosome must be chr1..chr10 (got {chrom})')
    if start < 1 or end < start: raise QueryError('region: start must be >= 1 and end >= start')
    return chrom, start, end


def check_span(chrom, start, end, cap=CAPS['max_span_bp']):
    if end - start + 1 > cap:
        raise QueryError(f'{chrom}:{start}-{end} spans {end - start + 1:,} bp; at most {cap:,} bp per call. '
                         'Ask for a gene, or a smaller window, or page through the region.', 'too_large')


def resolve_gene(text):
    """Gene id (Zm00001eb175150, a transcript/protein id of it) or a registry symbol (tga1) -> (id, chrom, start, end)."""
    s = str(text or '').strip()
    if not s: raise QueryError('gene: a B73 v5 gene id (Zm00001eb175150) or a symbol from the SNPCurate registry (tga1) is required.')
    g = re.sub(r'_[TP]\d{3}$', '', s)
    gi = genes()
    if g in gi: return (g,) + gi[g]
    for k in gi:
        if k.lower() == g.lower(): return (k,) + gi[k]
    for e in curate()['entries']:
        if (e.get('symbol') or '').lower() == s.lower() and e.get('gene') in gi:
            return (e['gene'],) + gi[e['gene']]
    raise QueryError(f'gene {s!r} is not a B73 v5 (Zm00001eb) gene model in this release and not a registry symbol. '
                     'Resolve names to gene ids with the MaizeGDB MCP (maizegdb_resolve).', 'not_found')


def region_or_gene(args, need=True, cap=CAPS['max_span_bp']):
    """-> dict(chrom, start, end, gene?, flank, label)."""
    flank = arg_int(args, 'flank', 0, 0, CAPS['max_flank_bp'])
    if args.get('gene'):
        gid, chrom, gs, ge = resolve_gene(args['gene'])
        r = {'chrom': chrom, 'start': max(1, gs - flank), 'end': ge + flank, 'gene': gid, 'gene_start': gs, 'gene_end': ge, 'flank': flank}
    elif args.get('region'):
        chrom, s, e = parse_region(args['region'])
        r = {'chrom': chrom, 'start': s, 'end': e, 'gene': None, 'flank': 0}
    elif need:
        raise QueryError('Give a gene (id or registry symbol) or a region (chr:start-end on B73 v5).')
    else:
        return None
    check_span(r['chrom'], r['start'], r['end'], cap)
    r['label'] = f"{r['chrom']}:{r['start']:,}-{r['end']:,}"
    return r


# ---------------------------------------------------------------- stores
def Store(chrom, dataset='zmgrin2026_imp'):
    """One open store per (chromosome, dataset) per process."""
    return cached(('store', chrom, dataset), lambda: _Store(chrom, dataset))


class _Store:
    """One chromosome of one dataset, read-only, with its site-QC sidecar (checked against the store as the builder does)."""
    def __init__(self, chrom, dataset='zmgrin2026_imp'):
        suf = DATASETS[dataset]['suffix']
        self.dataset, self.chrom = dataset, chrom
        self.path = os.path.join(ROOT, 'hdf5', 'grin2026', f'{FAMILY}_{chrom}{suf}.h5')
        if not os.path.isfile(self.path):
            raise QueryError(f'The {DATASETS[dataset]["name"]} store for {chrom} is not installed on this server.', 'unavailable')
        self.f = h5py.File(self.path, 'r')
        self.pos = self.f['POS'][:].astype(np.int64)
        self.samples = [k for k in self.f.keys() if k not in FIXED]
        side = self.path[:-3] + '.siteqc.h5'
        self.s = None
        if os.path.isfile(side):
            s = h5py.File(side, 'r')
            if int(s.attrs['n_sites']) == len(self.pos) and int(s.attrs['store_bytes']) == os.path.getsize(self.path):
                self.s = s

    def span(self, lo, hi):
        return int(np.searchsorted(self.pos, lo, 'left')), int(np.searchsorted(self.pos, hi, 'right'))

    def qc_arrays(self, a, b):
        if self.s is not None:
            return self.s['NHET'][a:b], self.s['NHOM'][a:b], self.s['NMISS'][a:b]
        # no usable sidecar: count from the genotypes (slow path, small windows only)
        het = np.zeros(b - a, dtype=np.int64); hom = np.zeros(b - a, dtype=np.int64); mis = np.zeros(b - a, dtype=np.int64)
        for k in self.samples:
            g = self.f[k][a:b]
            het += (g == 1); hom += (g == 2); mis += (g >= 3)
        return het, hom, mis

    def column(self, sid, a, b):
        return self.f[sid][a:b] if sid in self.f else None

    def at(self, pos, ref=None, alt=None):
        a, b = self.span(pos, pos)
        rows = [i for i in range(a, b) if (ref is None or self.f['REF'][i].decode() == ref) and (alt is None or self.f['ALT'][i].decode() == alt)]
        return rows

    def record(self, i):
        return {'chr': self.chrom, 'pos': int(self.pos[i]), 'ref': self.f['REF'][i].decode(), 'alt': self.f['ALT'][i].decode(),
                'info': parse_info(self.f['INFO'][i])}


def site_row(st, i, info, het, hom, mis, gene=None):
    """One variant as the pages describe it: consequence for `gene` (or the most severe), scores, composite, tier, QC."""
    cal = scorecal()
    ann = annotations(info)
    e = entry_for(info, gene) if gene else None
    if e is None:
        e = max(ann, key=lambda x: SEVERITY[x['impact']]) if ann else {'gene': '—', 'effect': 'intergenic', 'impact': 'MODIFIER', 'sub': '', 'esm': True}
    cls = impact_class(e['effect'])
    sc = scores_of(info, e)
    comb, n = composite_of(sc, cal)
    tier = impact_priority(cls, comb, e['impact'], cal['composite']['tiers'])
    pct = None
    if comb is not None:
        pct = int(min(100, bisect.bisect_left(cal['composite']['percentiles'], comb)))
    return {'chr': st.chrom, 'pos': int(st.pos[i]), 'ref': st.f['REF'][i].decode(), 'alt': st.f['ALT'][i].decode(),
            'gene': None if e['gene'] == '—' else e['gene'], 'consequence': cls['label'], 'class': cls['klass'],
            'impact': e['impact'], 'sub': e['sub'] or None, 'other_genes': sorted({x['gene'] for x in ann if x['gene'] not in (e['gene'], '—')}),
            'scores': {k: v for k, v in sc.items() if v is not None}, 'composite': comb, 'composite_n': n,
            'composite_percentile': pct, 'tier': tier,
            'maf': num(info.get('MAF')), 'maxr2': num(info.get('MAXR2')),
            'n_het': int(het), 'n_hom': int(hom), 'n_missing': int(mis), 'site_qc': site_qc(int(het), int(hom))}


def scan(st, r, gene=None):
    a, b = st.span(r['start'], r['end'])
    het, hom, mis = st.qc_arrays(a, b)
    infos = st.f['INFO'][a:b]
    for j, i in enumerate(range(a, b)):
        yield i, site_row(st, i, parse_info(infos[j]), het[j], hom[j], mis[j], gene)


# ---------------------------------------------------------------- links
# Accession Explorer's link key was 'snptrait' until it became 'snpaccession' (2026-12). The old key is
# sent as well, with the same URL, for one release so MCP clients that read it keep working; then drop it.
DEPRECATED_LINK_KEYS = {'snpaccession': 'snptrait'}


def links_for(site, **routes):
    out = {}
    for k, h in routes.items():
        if h: out[k] = (site or '') + h
    for k, old in DEPRECATED_LINK_KEYS.items():
        if k in out: out[old] = out[k]
    return out


def route(tool, thing=None, query=None):
    from urllib.parse import quote
    return '#' + tool + ('/' + quote(str(thing), safe='') if thing else '') + ('?' + query if query else '')


def region_route(r, dataset):
    return route('snpversity', None, f"ds={dataset}&chr={r['chrom']}&start={r['start']}&end={r['end']}")


# ---------------------------------------------------------------- tools
def t_datasets(args, site):
    fam, sq, cal, cu, lq = family(), siteqc_summary(), scorecal(), curate(), line_qc()
    installed = {d: [c for c in CHROMS if os.path.isfile(os.path.join(ROOT, 'hdf5', 'grin2026', f'{FAMILY}_{c}{m["suffix"]}.h5'))]
                 for d, m in DATASETS.items()}
    marks = Counter(e.get('mark') for e in cu['entries'])
    out = {
        'release': {'family': FAMILY, 'label': fam.get('label'), 'reference': cu.get('reference') or 'B73 v5 (Zm-B73-REFERENCE-NAM-5.0)',
                    'lines': fam.get('count'), 'nam_founders': fam.get('namFounders'),
                    'sites': (sq or {}).get('total', {}).get('sites'), 'coordinates': '1-based, B73 v5; chromosomes chr1..chr10'},
        'datasets': [{'id': d, 'name': m['name'], 'note': m['note'], 'chromosomes_installed': installed[d], 'default': d == 'zmgrin2026_imp'}
                     for d, m in DATASETS.items()],
        'site_qc': {'rule': (sq or {}).get('rule'), 'codes': (sq or {}).get('codes'), 'usable': (sq or {}).get('usable'),
                    'flagged': (sq or {}).get('flagged'), 'counts': (sq or {}).get('total'),
                    'default_filter': 'usable (PASS or HET_ELEVATED); ask qc=all to see every site'},
        'line_qc': {'thresholds': lq.get('thresholds'), 'labels': {'I': 'Inbred', 'E': 'Elevated heterozygosity', 'H': 'Heterozygous sample'},
                    'counts': Counter(v[1] for v in lq.get('lines', {}).values()), 'share': 'heterozygous calls at clean sites / clean sites'},
        'scores': {'per_site': {'plantcad1_score': 'pc1', 'plantcad2_score': 'pc2', 'plantcad2_onepass_score': 'pc2op', 'evo2_score': 'evo2',
                                'ESM1_score': 'esm1', 'ESM2_score': 'esm2', 'ESM3_score': 'esm3', 'ESMC_score': 'esmc'},
                   'direction': 'more negative = more likely damaging; ESM scores are set only at missense sites',
                   'composite': {'of': cal['composite']['of'], 'definition': cal['composite']['definition'],
                                 'reference': f"{cal['n_reference']:,} {cal['reference']}", 'tiers': cal['composite']['tiers'],
                                 'tier_percentiles': cal['composite']['tier_percentiles'],
                                 'rule': 'severe consequences (stop gained, frameshift, start/stop lost, splice site) are TOP regardless of score; '
                                         'missense and in-frame indels take the tier of their composite; other consequences follow SnpEff impact'}},
        'registry': {'entries': len(cu['entries']), 'by_mark': dict(marks), 'marks': cu.get('marks'), 'built': cu.get('built')},
        'traits': {'descriptors': len(traits()['dictionary']), 'keys': sorted(traits()['dictionary']),
                   'published': [{k: p[k] for k in ('citation', 'journal', 'doi', 'traits', 'lines')} for p in traits().get('published', [])],
                   'lines_with_traits': sum(1 for s in traits()['samples'].values() if s.get('traits'))},
        'gwas': {'studies': len(gwas_manifest()), 'populations': sorted({g.get('population') for g in gwas_manifest()}),
                 'publications': sorted({g.get('publication') for g in gwas_manifest()}),
                 'phenotype_sources': sorted({g['phenotypeSource'] for g in gwas_manifest() if g.get('phenotypeSource')}),
                 'grin_descriptors': sorted({g['grinDescriptor'] for g in gwas_manifest() if g.get('grinDescriptor')}),
                 'thresholds': list(GWAS_THRESHOLDS)},
        'tools': ['snpmaize_datasets', 'snpmaize_lines', 'snpmaize_line', 'snpmaize_variants', 'snpmaize_gene', 'snpmaize_carriers',
                  'snpmaize_curated', 'snpmaize_alleles', 'snpmaize_similarity', 'snpmaize_tree', 'snpmaize_genotypes', 'snpmaize_structure', 'snpmaize_geo', 'snpmaize_gwas'],
        'caps': CAPS,
        'notes': ['Genotypes: 0/0 ref, 1/0 het, 1/1 alt; the Imputed set has no missing calls, the High Quality set may.',
                  'Line names resolve by id (ZmG_B73), line name (B73), GRIN accession (PI 550473) or genotype id (ZmG:B73).',
                  'Gene records, sequences, expression, GO, QTL and literature live on the MaizeGDB MCP at ' + MAIZEGDB_MCP
                  + '; use it to turn a gene name into a Zm00001eb id, then query Maize SNPToolBox by that id.'],
        'links': links_for(site, snpversity=route('snpversity'), snpcurate=route('snpcurate'), snpaccession=route('snpaccession')),
    }
    if site: out['links']['site'] = site
    return out


def trait_value(desc, v):
    d = traits()['dictionary'].get(desc) or {}
    if not v: return None
    out = {'descriptor': desc, 'name': d.get('name') or desc, 'category': d.get('category'), 'scale': d.get('scale'), 'unit': d.get('unit') or None, 'n_obs': v[0]}
    out.update(published_fields(d))
    if d.get('scale') == 'numeric':
        out.update({'mean': v[1], 'sd': v[2] if len(v) > 2 else None, 'min': v[3] if len(v) > 3 else None, 'max': v[4] if len(v) > 4 else None})
    elif d.get('scale') == 'ordinal_or_nominal_coded':
        out.update({'code': v[1], 'label': (d.get('codes') or {}).get(str(v[1]), str(v[1]))})
    else:
        out.update({'text': v[1]})
    return out


def find_descriptor(text):
    s = str(text or '').strip()
    dic = traits()['dictionary']
    if s in dic: return s
    for k, d in dic.items():
        if s.lower() in (k.lower(), (d.get('name') or '').lower()): return k
    hits = [k for k, d in dic.items() if s.lower() in k.lower() or s.lower() in (d.get('name') or '').lower()]
    if len(hits) == 1: return hits[0]
    if hits: raise QueryError(f'trait {s!r} matches several descriptors: ' + ', '.join(hits[:12]), 'invalid_params')
    raise QueryError(f'trait {s!r} is not a GRIN descriptor or published trait of this release; snpmaize_datasets lists the keys.', 'not_found')


def descriptor_summary(desc):
    d = traits()['dictionary'][desc]
    vals = [(sid, s['traits'][desc]) for sid, s in traits()['samples'].items() if s.get('traits', {}).get(desc)]
    out = {'descriptor': desc, 'name': d.get('name'), 'category': d.get('category'), 'scale': d.get('scale'), 'unit': d.get('unit') or None,
           'url': d.get('url'), 'lines_measured': len(vals)}
    out.update(published_fields(d))
    if d.get('scale') == 'numeric':
        xs = np.array([v[1] for _, v in vals if v[1] is not None], dtype=float)
        if len(xs):
            q = np.percentile(xs, [0, 25, 50, 75, 100])
            out.update({'mean': round(float(xs.mean()), 3), 'min': float(q[0]), 'q1': float(q[1]), 'median': float(q[2]), 'q3': float(q[3]), 'max': float(q[4])})
    else:
        c = Counter(str(v[1]) for _, v in vals)
        codes = d.get('codes') or {}
        out['values'] = [{'code': k, 'label': codes.get(k, k), 'lines': n} for k, n in c.most_common()]
    return out


def code_number(code):
    """A coded value as a number when the code is one (the 1-9 disease scores), else None."""
    try: return float(code)
    except (TypeError, ValueError): return None


def t_lines(args, site):
    limit = arg_int(args, 'limit', 50, 1, CAPS['max_list'])
    q = str(args.get('query') or '').strip()
    desc = find_descriptor(args['trait']) if args.get('trait') else None
    tval = args.get('trait_value')
    tmin, tmax = arg_float(args, 'trait_min'), arg_float(args, 'trait_max')
    ranged = tmin is not None or tmax is not None
    if ranged and not desc: raise QueryError('trait_min and trait_max need a trait.', 'invalid_params')
    if ranged and traits()['dictionary'][desc].get('scale') != 'numeric':
        # A coded descriptor takes a range when its codes are numbers (GRAY-LEAF-SPOT, 1-9); a nominal one
        # (KERNEL-TYPE: D, F, P ...) cannot, and silently returning every line would read as a match.
        if traits()['dictionary'][desc].get('scale') != 'ordinal_or_nominal_coded' or not any(
                code_number(v[1]) is not None for s in traits()['samples'].values() for k, v in (s.get('traits') or {}).items() if k == desc and v):
            raise QueryError(f'{desc} is not on a numeric scale, so trait_min / trait_max do not apply; use trait_value with a code or label '
                             '(calling with the trait alone lists them).', 'invalid_params')
    if str(args.get('panel') or '').strip().lower() == 'ames282': args = dict(args, panel='MAP')   # the catalog's name, still accepted
    panel = arg_enum(args, 'panel', ['NAM', 'MAP', 'WiDiv'])
    filters = {k: str(args[k]).strip() for k in ('subpop', 'country', 'kernel_type', 'improvement', 'era', 'species', 'state') if args.get(k)}
    key_of = {'kernel_type': 'kernelType'}
    pedigree = str(args.get('pedigree', '')).lower() in ('1', 'true', 'yes')
    rows = search_lines(q, pedigree) if q else sorted(catalog().values(), key=lambda a: a.get('label') or a['id'])
    samples = traits()['samples']
    out_rows = []
    for a in rows:
        ok = True
        for k, v in filters.items():
            if norm_key(a.get(key_of.get(k, k))) != norm_key(v) and norm_key(v) not in norm_key(a.get(key_of.get(k, k))): ok = False; break
        if not ok: continue
        if panel and a.get(PANELS[panel.lower()]) != 'yes': continue
        tv = None
        if desc:
            tv = (samples.get(a['id']) or {}).get('traits', {}).get(desc)
            if not tv: continue
            d = traits()['dictionary'][desc]
            if d.get('scale') == 'numeric':
                x = tv[1]
                if x is None or (tmin is not None and x < tmin) or (tmax is not None and x > tmax): continue
            elif ranged:
                x = code_number(tv[1])
                if x is None or (tmin is not None and x < tmin) or (tmax is not None and x > tmax): continue
            if tval is not None and d.get('scale') != 'numeric':
                lab = (d.get('codes') or {}).get(str(tv[1]), '')
                tl, ll = norm_key(tval), norm_key(lab)       # code, label, or a label the value abbreviates (Pop / Popcorn, Red / Red / uniform)
                if tl != norm_key(tv[1]) and tl != ll and not ll.startswith(tl + ' ') and not (len(ll) >= 3 and tl.startswith(ll)): continue
        b = line_brief(a)
        if desc: b['trait'] = trait_value(desc, tv)
        out_rows.append(b)
    facets = {k: Counter(r.get(k) for r in out_rows).most_common(12) for k in ('subpop', 'country', 'kernel_type', 'panel')}
    out = {'matched': len(out_rows), 'returned': min(limit, len(out_rows)), 'truncated': len(out_rows) > limit,
           'lines': out_rows[:limit], 'facets': {k: [{'value': v, 'lines': n} for v, n in c] for k, c in facets.items()},
           'links': links_for(site, snpaccession=route('snpaccession'), snpversity=route('snpversity'))}
    if desc:
        out['descriptor'] = descriptor_summary(desc)
        dd = traits()['dictionary'][desc]
        if dd.get('compilation'):
            out['descriptor']['note'] = (f"One published value per line ({dd.get('stat') or 'as the compilation gives it'}) from {dd.get('study')}, "
                                         f"as compiled by {dd['compilation']} (doi:{dd.get('compilationDoi')}); not GRIN observations.")
        elif desc.endswith('-BLUP') or 'BLUP' in desc: out['descriptor']['note'] = 'BLUP values from the source study, not raw GRIN observations.'
    if not any([q, desc, panel, filters]):
        out['note'] = 'No filter given: the first lines of the panel. Filter by query, subpop, country, panel, kernel_type, improvement, era, species or a trait.'
    return out


def t_line(args, site):
    a = one_line(args.get('line') or args.get('name') or args.get('id'))
    s = traits()['samples'].get(a['id']) or {}
    tr = [trait_value(k, v) for k, v in sorted((s.get('traits') or {}).items())]
    out = {'line': line_brief(a), 'passport': {PASSPORT_KEY.get(k, k): (panel_name(a.get(k)) if k == 'panel' else a.get(k)) for k in PASSPORT if a.get(k) not in (None, '')},
           'is_nam_founder': bool(a.get('namFounder')), 'traits': tr, 'n_traits': len(tr),
           'links': links_for(site, snpaccession=route('snpaccession'), snpcompare=route('snpcompare'), snpversity=route('snpversity'))}
    if a.get('grin'): out['links']['grin_search'] = GRIN_SEARCH + a['grin'].replace(' ', '%20')
    reg = [e for e in curate()['entries'] if a['id'] in ((e.get('site') or {}).get('carriers') or {}).get('hom', [])
           or a['id'] in ((e.get('site') or {}).get('carriers') or {}).get('het', [])]
    if reg:
        out['curated_alleles_carried'] = [{'id': e['id'], 'symbol': e.get('symbol'), 'gene': e.get('gene'), 'label': e.get('label'), 'trait': e.get('trait'),
                                           'genotype': 'alt' if a['id'] in e['site']['carriers']['hom'] else 'het', 'favorable': e.get('favorable'),
                                           'link': (site or '') + route('snpcurate', e['id'], 'lines=' + a['id'])} for e in reg]
    return out


def t_variants(args, site):
    r = region_or_gene(args)
    ds = arg_dataset(args)
    limit = arg_int(args, 'limit', CAPS['default_rows'], 1, CAPS['max_rows'])
    classes = [arg_enum({'c': c}, 'c', CLASSES) for c in as_list(args.get('consequence'))]
    tier = arg_enum(args, 'tier', TIERS)
    qc = arg_enum(args, 'qc', list(QC_SETS), 'usable')
    min_maf = arg_float(args, 'min_maf')
    sort = arg_enum(args, 'sort', ['composite', 'position', 'maf'], 'composite')
    gene_only = str(args.get('gene_only', 'true')).lower() not in ('0', 'false', 'no') if r['gene'] else False
    ids, unresolved = ([], [])
    if args.get('lines'): ids, unresolved = resolve_lines(args['lines'])
    st = Store(r['chrom'], ds)
    a, b = st.span(r['start'], r['end'])
    cols = {sid: st.column(sid, a, b) for sid in ids}
    b73 = st.column(B73, a, b)
    total, kept = 0, []
    by_class, by_qc, by_tier = Counter(), Counter(), Counter()
    tier_rank = {t: i for i, t in enumerate(TIERS)}
    for j, (i, row) in enumerate(scan(st, r, r['gene'])):
        total += 1
        by_qc[row['site_qc']] += 1
        if gene_only and row['gene'] != r['gene']: continue
        if row['site_qc'] not in QC_SETS[qc]: continue
        if classes and row['class'] not in classes: continue
        if tier and tier_rank[row['tier']] > tier_rank[tier]: continue
        if min_maf is not None and (row['maf'] is None or row['maf'] < min_maf): continue
        if ids:
            carry = {sid: int(cols[sid][j]) for sid in ids if cols[sid] is not None}
            alt_in = [sid for sid, g in carry.items() if g in (1, 2)]
            if not alt_in: continue
            row['lines'] = {'alt_carriers': alt_in, 'genotypes': {sid: GT_WORD.get(g, 'missing') for sid, g in carry.items()}}
        if b73 is not None: row['b73'] = GT_WORD.get(int(b73[j]), 'missing')
        by_class[row['class']] += 1; by_tier[row['tier']] += 1
        kept.append(row)
    if sort == 'position': kept.sort(key=lambda x: x['pos'])
    elif sort == 'maf': kept.sort(key=lambda x: -(x['maf'] or 0))
    else: kept.sort(key=lambda x: (x['composite'] if x['composite'] is not None else 9e9, -SEVERITY[x['impact']], x['pos']))
    out = {'dataset': ds, 'region': {k: r[k] for k in ('chrom', 'start', 'end', 'label', 'gene', 'flank') if k in r},
           'sites_in_window': total, 'matched': len(kept), 'returned': min(limit, len(kept)), 'truncated': len(kept) > limit,
           'filters': {'qc': qc, 'consequence': classes or None, 'tier': tier, 'min_maf': min_maf, 'gene_only': gene_only, 'lines': ids or None,
                       'unresolved_lines': unresolved or None},
           'by_site_qc_in_window': dict(by_qc), 'by_class': dict(by_class), 'by_tier': dict(by_tier),
           'sort': sort, 'variants': kept[:limit],
           'links': links_for(site, snpversity=region_route(r, ds),
                              snpfunction=route('snpfunction', r['gene']) if r['gene'] else None,
                              snpfold=route('snpfold', r['gene']) if r['gene'] else None,
                              maizegdb_gene=None)}
    if r['gene']: out['links']['maizegdb_gene'] = MAIZEGDB_GENE + r['gene']
    if st.s is None: out['note'] = 'Site QC counted from the genotypes (no sidecar for this store).'
    return out


def t_gene(args, site):
    gid, chrom, gs, ge = resolve_gene(args.get('gene'))
    ds = arg_dataset(args)
    r = {'chrom': chrom, 'start': gs, 'end': ge, 'gene': gid, 'label': f'{chrom}:{gs:,}-{ge:,}'}
    check_span(chrom, gs, ge, CAPS['max_span_bp'] * 4)
    st = Store(chrom, ds)
    by_class, by_qc, by_tier = Counter(), Counter(), Counter()
    top, total, in_gene = [], 0, 0
    for i, row in scan(st, r, gid):
        total += 1
        if row['gene'] != gid: continue
        in_gene += 1
        by_qc[row['site_qc']] += 1
        if row['site_qc'] not in QC_SETS['usable']: continue
        by_class[row['class']] += 1
        if row['class'] in ('missense', 'indel', 'lof', 'splice'): by_tier[row['tier']] += 1
        if row['tier'] in ('TOP', 'HIGH'): top.append(row)
    top.sort(key=lambda x: (0 if x['impact'] == 'HIGH' and x['tier'] == 'TOP' else 1, x['composite'] if x['composite'] is not None else 9e9))
    reg = [{'id': e['id'], 'label': e.get('label'), 'mark': e.get('mark'), 'role': e.get('role'), 'status': e.get('status'), 'trait': e.get('trait'),
            'favorable': e.get('favorable'),
            'site': (f"{e['chr']}:{e['pos']}" + (f" {e['ref']}>{e['alt']}" if e.get('ref') and e.get('alt') else '')) if e.get('pos') else None,   # white entries may carry a position but no alleles
            'link': (site or '') + route('snpcurate', e['id'])} for e in curate()['entries'] if e.get('gene') == gid]
    gw = gwas_hits({'chrom': chrom, 'start': max(1, gs - 10000), 'end': ge + 10000}, None, None, True, 5)
    out = {'gene': gid, 'symbol': next((e.get('symbol') for e in curate()['entries'] if e.get('gene') == gid and e.get('symbol')), None),
           'location': {'chr': chrom, 'start': gs, 'end': ge, 'length_bp': ge - gs + 1}, 'dataset': ds,
           'sites_in_gene': in_gene, 'sites_in_window_other_genes': total - in_gene,
           'by_site_qc': dict(by_qc), 'by_class_usable': dict(by_class), 'by_tier_coding_usable': dict(by_tier),
           'top_variants': top[:10], 'n_top_or_high': len(top),
           'curated_alleles': reg,
           'gwas_within_10kb': {'significant_hits': gw['matched'], 'by_study': gw['by_study'], 'top': gw['hits']},
           'protein_sites_available': os.path.isfile(os.path.join(ROOT, 'data', 'sites', 'by_gene', gid + '.tsv')),
           'links': links_for(site, snpfunction=route('snpfunction', gid), snpfold=route('snpfold', gid), snpgeo=route('snpgeo', gid),
                              paneffect=route('paneffect', gid), snpversity=region_route(r, ds))}
    out['links']['maizegdb_gene'] = MAIZEGDB_GENE + gid
    return out


def registry_site(chrom, pos, ref=None, alt=None):
    for e in curate()['entries']:
        if e.get('chr') == chrom and e.get('pos') == pos and (ref is None or e.get('ref') == ref) and (alt is None or e.get('alt') == alt):
            return e
    return None


def locate_site(args, ds):
    """site args -> (Store, index, registry entry or None)."""
    if args.get('curated'):
        e = next((x for x in curate()['entries'] if x['id'].lower() == str(args['curated']).lower()), None)
        if not e: raise QueryError(f'registry id {args["curated"]!r} not found (ids look like SC0001).', 'not_found')
        if not e.get('pos') or e.get('status') == 'absent' or e.get('mark') == 'white':
            raise QueryError(f'{e["id"]} ({e.get("label")}) is not a site of this marker set; there are no calls to show.', 'not_found')
        chrom, pos, ref, alt = e['chr'], int(e['pos']), e['ref'], e['alt']
    else:
        s = str(args.get('site') or '').strip().replace(',', '')
        m = re.match(r'^(?:chr)?(\d{1,2})[:\s_-](\d+)(?:[:\s_/>-]+([ACGTN]+)[:\s_/>-]+([ACGTN]+))?$', s, re.I)
        if not m: raise QueryError('site: chr:pos or chr:pos:ref:alt on B73 v5, e.g. chr4:46648374:C:G; or curated=SC0001.')
        chrom, pos = 'chr' + m.group(1), int(m.group(2))
        ref = (args.get('ref') or m.group(3) or '').upper() or None
        alt = (args.get('alt') or m.group(4) or '').upper() or None
        if chrom not in CHROMS: raise QueryError('site: chromosome must be chr1..chr10')
    st = Store(chrom, ds)
    rows = st.at(pos, ref, alt)
    if not rows:
        near = st.span(pos - 50, pos + 50)
        hint = ', '.join(f'{int(st.pos[i])}:{st.f["REF"][i].decode()}>{st.f["ALT"][i].decode()}' for i in range(near[0], min(near[1], near[0] + 6)))
        raise QueryError(f'No site at {chrom}:{pos}' + (f' {ref}>{alt}' if ref and alt else '') + f' in {ds}.' + (f' Nearby: {hint}' if hint else ''), 'not_found')
    if len(rows) > 1:
        alts = ', '.join(f'{st.f["REF"][i].decode()}>{st.f["ALT"][i].decode()}' for i in rows)
        raise QueryError(f'{len(rows)} records at {chrom}:{pos} ({alts}); give ref and alt.', 'invalid_params')
    i = rows[0]
    return st, i, registry_site(chrom, pos, st.f['REF'][i].decode(), st.f['ALT'][i].decode())


def t_carriers(args, site):
    ds = arg_dataset(args)
    limit = arg_int(args, 'limit', 50, 0, CAPS['max_names'])
    st, i, reg = locate_site(args, ds)
    info = parse_info(st.f['INFO'][i])
    gt = {sid: int(st.f[sid][i]) for sid in st.samples}
    het, hom, mis = sum(g == 1 for g in gt.values()), sum(g == 2 for g in gt.values()), sum(g >= 3 for g in gt.values())
    row = site_row(st, i, info, het, hom, mis, reg.get('gene') if reg else None)
    cat = catalog()
    def grp(key):
        c = {}
        for sid, g in gt.items():
            k = (cat.get(sid) or {}).get(key) or 'unknown'
            d = c.setdefault(k, {'lines': 0, 'hom': 0, 'het': 0, 'missing': 0})
            d['lines'] += 1
            if g == 2: d['hom'] += 1
            elif g == 1: d['het'] += 1
            elif g >= 3: d['missing'] += 1
        rows = [{key: k, **v, 'alt_allele_freq': round((2 * v['hom'] + v['het']) / (2 * max(1, v['lines'] - v['missing'])), 4)}
                for k, v in c.items()]
        return sorted(rows, key=lambda x: (-(x['hom'] + x['het']), -x['lines']))
    def names(code):
        ids = sorted(sid for sid, g in gt.items() if g == code)
        return {'n': len(ids), 'lines': [line_brief(cat[s]) if s in cat else {'id': s} for s in ids[:limit]], 'truncated': len(ids) > limit}
    out = {'dataset': ds, 'site': row,
           'genotypes': {'ref_hom': sum(g == 0 for g in gt.values()), 'het': het, 'alt_hom': hom, 'missing': mis, 'lines': len(gt),
                         'alt_allele_freq': round((2 * hom + het) / (2 * max(1, len(gt) - mis)), 4)},
           'b73': GT_WORD.get(gt.get(B73, 3), 'missing'),
           'carriers': {'alt_hom': names(2), 'het': names(1)},
           'by_subpop': grp('subpop'), 'by_country': grp('country')[:25],
           'links': links_for(site, snpgeo=route('snpgeo', row['gene']) if row['gene'] else None,
                              snpversity=region_route({'chrom': st.chrom, 'start': max(1, row['pos'] - 2000), 'end': row['pos'] + 2000}, ds))}
    carriers_qc = Counter((line_qc_of(sid) or {}).get('class') for sid, g in gt.items() if g in (1, 2))
    out['carrier_line_qc'] = dict(carriers_qc)
    if reg:
        out['curated'] = {'id': reg['id'], 'symbol': reg.get('symbol'), 'label': reg.get('label'), 'mark': reg.get('mark'), 'role': reg.get('role'),
                          'trait': reg.get('trait'), 'favorable': reg.get('favorable'), 'favorable_note': reg.get('favorable_note')}
        out['links']['snpcurate'] = (site or '') + route('snpcurate', reg['id'])
    if args.get('trait'):
        desc = find_descriptor(args['trait'])
        out['trait_by_genotype'] = trait_by_genotype(desc, gt, traits())
        out['trait_by_genotype']['note'] = 'Means of the GRIN descriptor by genotype class at this one site: a description of the panel, not an association test.'
    return out


def t_curated(args, site):
    cu = curate()
    if args.get('id'):
        e = next((x for x in cu['entries'] if x['id'].lower() == str(args['id']).lower()), None)
        if not e: raise QueryError(f'registry id {args["id"]!r} not found (ids look like SC0001).', 'not_found')
        out = dict(e)
        out['links'] = links_for(site, snpcurate=route('snpcurate', e['id']),
                                 snpfunction=route('snpfunction', e['gene']) if e.get('gene') else None,
                                 snpgeo=route('snpgeo', e['gene']) if e.get('gene') else None)
        if e.get('gene'): out['links']['maizegdb_gene'] = MAIZEGDB_GENE + e['gene']
        out['marks'] = cu.get('marks')
        return out
    limit = arg_int(args, 'limit', 50, 1, CAPS['max_list'])
    mark = arg_enum(args, 'mark', ['gold', 'silver', 'white'])
    role = str(args.get('role') or '').strip().lower() or None
    gene = str(args.get('gene') or '').strip()
    q = norm_key(args.get('query') or args.get('trait') or '')
    rows = []
    for e in cu['entries']:
        if mark and e.get('mark') != mark: continue
        if role and (e.get('role') or '').lower() != role: continue
        if gene and gene.lower() not in ((e.get('gene') or '').lower(), (e.get('symbol') or '').lower()): continue
        if q:
            hay = ' '.join(str(e.get(k) or '') for k in ('symbol', 'gene', 'label', 'trait', 'note', 'published_as', 'role')).lower()
            if q not in hay: continue
        s = e.get('site') or {}
        rows.append({'id': e['id'], 'symbol': e.get('symbol'), 'gene': e.get('gene'), 'label': e.get('label'), 'mark': e.get('mark'),
                     'role': e.get('role'), 'variant_type': e.get('variant_type'), 'status': e.get('status'), 'trait': e.get('trait'),
                     'site': (f"{e['chr']}:{e['pos']}" + (f" {e['ref']}>{e['alt']}" if e.get('ref') and e.get('alt') else '')) if e.get('pos') else None,   # white entries may carry a position but no alleles
                     'favorable': e.get('favorable'), 'b73': s.get('b73'), 'carriers_hom': (s.get('nHom')), 'carriers_het': s.get('nHet'),
                     'site_qc': s.get('qc'), 'tier': s.get('priority'), 'composite': s.get('combined'),
                     'link': (site or '') + route('snpcurate', e['id'])})
    return {'matched': len(rows), 'returned': min(limit, len(rows)), 'truncated': len(rows) > limit, 'entries': rows[:limit],
            'marks': cu.get('marks'), 'genes': sorted({r['gene'] for r in rows if r['gene']}),
            'links': links_for(site, snpcurate=route('snpcurate'))}


def t_alleles(args, site):
    ds = arg_dataset(args)
    if str(args.get('founders', '')).lower() in ('1', 'true', 'yes'):
        ids, unresolved = ['ZmG_' + f for f in family().get('namFounders', []) if 'ZmG_' + f in catalog()], []
    else:
        ids, unresolved = resolve_lines(args.get('lines'))
    sites = as_list(args.get('sites'))
    if not sites: raise QueryError('sites: registry ids (SC0001) and/or chr:pos[:ref:alt] sites, at most %d.' % CAPS['max_sites'])
    if len(sites) > CAPS['max_sites']: raise QueryError(f'sites: at most {CAPS["max_sites"]} per call.', 'too_large')
    cols, carried = [], {sid: 0 for sid in ids}
    for s in sites:
        a = {'curated': s} if re.match(r'^SC\d+$', s, re.I) else {'site': s}
        try:
            st, i, reg = locate_site(a, ds)
        except QueryError as ex:
            cols.append({'site': s, 'error': ex.args[0]}); continue
        gt = {sid: int(st.f[sid][i]) if sid in st.f else 3 for sid in ids}
        fav = (reg or {}).get('favorable')
        def carry(g):
            if fav not in ('ref', 'alt'): return None
            if g >= 3: return 'missing'
            want = 2 if fav == 'alt' else 0
            return 'yes' if g == want else ('het' if g == 1 else 'no')
        col = {'site': f"{st.chrom}:{int(st.pos[i])}:{st.f['REF'][i].decode()}:{st.f['ALT'][i].decode()}",
               'curated': ({'id': reg['id'], 'symbol': reg.get('symbol'), 'label': reg.get('label'), 'trait': reg.get('trait'), 'favorable': fav,
                            'favorable_note': reg.get('favorable_note'), 'mark': reg.get('mark')} if reg else None),
               'b73': GT_WORD.get(int(st.f[B73][i]) if B73 in st.f else 3, 'missing'),
               'genotypes': {sid: GT_WORD.get(g, 'missing') for sid, g in gt.items()},
               'favorable_carry': {sid: carry(g) for sid, g in gt.items()} if fav in ('ref', 'alt') else None}
        for sid, g in gt.items():
            if col['favorable_carry'] and col['favorable_carry'][sid] == 'yes': carried[sid] += 1
        if reg: col['link'] = (site or '') + route('snpcurate', reg['id'], 'lines=' + ','.join(ids))
        cols.append(col)
    cat = catalog()
    return {'dataset': ds, 'lines': [line_brief(cat[s]) for s in ids if s in cat], 'unresolved_lines': unresolved or None,
            'sites': cols, 'favorable_sites_per_line': carried,
            'legend': {'genotypes': 'ref = homozygous reference (B73 v5 allele), het, alt = homozygous alternate, missing',
                       'favorable_carry': 'yes = homozygous for the favorable allele of the registry entry, het, no, missing; null when the registry does not name one'},
            'links': links_for(site, snpcurate=route('snpcurate'))}


def similarity_rows(focals, which):
    """Rows of the genome-wide IBS matrix for the given line ids, read in one pass -> (ids, {focal: vals})."""
    d = os.path.join(ROOT, 'distance', FAMILY)
    ids = [l.strip() for l in open(os.path.join(d, 'ids.txt')) if l.strip()]
    for f in focals:
        if f not in ids: raise QueryError(f'{f} is not in the genome-wide IBS set.', 'not_found')
    want = {ids.index(f): f for f in focals}
    csvp = os.path.join(d, 'similarity.csv' if which == 'all' else 'similarity_snp.csv')
    if not os.path.isfile(csvp): raise QueryError('The genome-wide similarity matrix is not installed on this server.', 'unavailable')
    rows = {}
    with open(csvp) as fh:
        for n, line in enumerate(fh):
            if n in want:
                rows[want[n]] = [float(x) for x in line.strip().split(',')]
                if len(rows) == len(want): break
    return ids, rows


def similarity_row(focal, which):
    ids, rows = similarity_rows([focal], which)
    return ids, rows[focal]


def t_similarity(args, site):
    mode = arg_enum(args, 'mode', ['genome', 'region'], 'region' if (args.get('region') or args.get('gene')) else 'genome')
    top = arg_int(args, 'top', 20, 1, CAPS['max_top'])
    which = arg_enum(args, 'sites', ['all', 'snp'], 'all')
    cat = catalog()
    if mode == 'genome' and not (args.get('line') or args.get('focal')):
        if not args.get('lines'):
            raise QueryError('Give a focal line (line), or at least two lines (lines) to compare as all pairs.')
        sub, unresolved = resolve_lines(args['lines'])
        if len(sub) < 2:
            raise QueryError('Give at least two lines that resolve, or a focal line (line).' + (f' Unresolved: {", ".join(unresolved)}.' if unresolved else ''),
                             'not_found' if unresolved else 'invalid_params')
        ids, rows = similarity_rows(sub, which)
        pairs = []
        for i in range(len(sub)):
            for j in range(i + 1, len(sub)):
                pairs.append({'a': sub[i], 'b': sub[j], 'ibs_similarity': round(rows[sub[i]][ids.index(sub[j])], 6)})
        pairs.sort(key=lambda x: -x['ibs_similarity'])
        ibs = json.load(open(os.path.join(ROOT, 'distance', FAMILY, 'ibs_summary.json'))) if os.path.isfile(os.path.join(ROOT, 'distance', FAMILY, 'ibs_summary.json')) else {}
        return {'mode': 'genome', 'sites': which, 'sites_compared': ibs.get('sites_all' if which == 'all' else 'sites_snp'),
                'lines': [line_brief(cat[s]) if s in cat else {'id': s} for s in sub], 'unresolved_lines': unresolved or None,
                'pairs': pairs[:max(top, 1) * 5] if len(pairs) > top * 5 else pairs, 'n_pairs': len(pairs),
                'definition': 'genome-wide identity-by-state: 1 - mean allele distance / 2 over sites called in both lines',
                'links': links_for(site, snpcompare=route('snpcompare'), snptree=route('snptree'))}
    if mode == 'genome':
        focal = one_line(args.get('line') or args.get('focal'))
        ids, vals = similarity_row(focal['id'], which)
        subset = None
        if args.get('lines'):
            subset, _ = resolve_lines(args['lines'])
        pairs = [(ids[j], v) for j, v in enumerate(vals) if ids[j] != focal['id'] and (subset is None or ids[j] in subset)]
        pairs.sort(key=lambda x: -x[1])
        fmt = lambda p: {'line': line_brief(cat[p[0]]) if p[0] in cat else {'id': p[0]}, 'ibs_similarity': round(p[1], 6)}
        ibs = json.load(open(os.path.join(ROOT, 'distance', FAMILY, 'ibs_summary.json'))) if os.path.isfile(os.path.join(ROOT, 'distance', FAMILY, 'ibs_summary.json')) else {}
        return {'mode': 'genome', 'focal': line_brief(focal), 'sites': which,
                'sites_compared': ibs.get('sites_all' if which == 'all' else 'sites_snp'),
                'most_similar': [fmt(p) for p in pairs[:top]], 'least_similar': [fmt(p) for p in pairs[-min(5, len(pairs)):]][::-1],
                'mean_similarity': round(float(np.mean([p[1] for p in pairs])), 6) if pairs else None,
                'definition': 'genome-wide identity-by-state: 1 - mean allele distance / 2 over sites called in both lines',
                'links': links_for(site, snpcompare=route('snpcompare'), snptree=route('snptree'))}
    r = region_or_gene(args)
    ds = arg_dataset(args)
    st = Store(r['chrom'], ds)
    a, b = st.span(r['start'], r['end'])
    if b <= a: raise QueryError(f'No sites in {r["label"]} ({ds}).', 'not_found')
    focal = one_line(args.get('line') or args.get('focal')) if (args.get('line') or args.get('focal')) else None
    if args.get('lines'):
        ids, unresolved = resolve_lines(args['lines'])
    else:
        ids, unresolved = list(st.samples), []
    if focal and focal['id'] not in ids: ids = [focal['id']] + ids
    if focal is None and len(ids) < 2: raise QueryError('Give a focal line, or at least two lines to compare in the region.')
    if focal is None and len(ids) > CAPS['max_lines']: raise QueryError(f'At most {CAPS["max_lines"]} lines for an all-pairs region comparison.', 'too_large')
    qc = arg_enum(args, 'qc', ['usable', 'all'], 'usable')
    keep = usable_mask(st, a, b) if qc == 'usable' else np.ones(b - a, dtype=bool)
    if not keep.any(): raise QueryError(f'No usable sites in {r["label"]}; ask qc=all to use every site.', 'not_found')
    D, C, used, _ = region_distance(st, ids, a, b, keep)     # the tree's distances: similarity = 1 - distance
    def sim(i, j):
        n = int(C[i, j])
        return (round(1.0 - float(D[i, j]), 6) if n else None), n
    out = {'mode': 'region', 'dataset': ds, 'region': {k: r[k] for k in ('chrom', 'start', 'end', 'label', 'gene', 'flank') if k in r},
           'qc': qc, 'sites_in_region': b - a, 'sites_used': used, 'unresolved_lines': unresolved or None,
           'definition': 'identity-by-state in the region: 1 - mean |g1 - g2| / 2 over sites called in both lines (g: 0 ref, 1 het, 2 alt); '
                         'usable sites (PASS, HET_ELEVATED) unless qc=all, as SNPCompare\'s region scope does',
           'links': links_for(site, snpcompare=route('snpcompare'), snpversity=region_route(r, ds))}
    if focal:
        k = ids.index(focal['id'])
        rows = []
        for j, s in enumerate(ids):
            if j == k: continue
            v, n = sim(k, j)
            rows.append({'line': line_brief(cat[s]) if s in cat else {'id': s}, 'ibs_similarity': v, 'sites_co_called': n})
        rows.sort(key=lambda x: -(x['ibs_similarity'] if x['ibs_similarity'] is not None else -1))
        out.update({'focal': line_brief(focal), 'lines_compared': len(rows), 'most_similar': rows[:top], 'least_similar': rows[-min(5, len(rows)):][::-1]})
    else:
        pairs = []
        for i in range(len(ids)):
            for j in range(i + 1, len(ids)):
                v, n = sim(i, j)
                pairs.append({'a': ids[i], 'b': ids[j], 'ibs_similarity': v, 'sites_co_called': n})
        pairs.sort(key=lambda x: -(x['ibs_similarity'] if x['ibs_similarity'] is not None else -1))
        out.update({'lines': [line_brief(cat[s]) for s in ids if s in cat], 'pairs': pairs[:max(top, 1) * 5] if len(pairs) > top * 5 else pairs,
                    'n_pairs': len(pairs)})
    return out


# ---------------------------------------------------------------- trees (mirrors js/snptree.js)
def tree_leaf(name):
    return {'name': name, 'children': None, 'length': 0.0, 'height': 0.0, 'size': 1}


def _merge_matrix(D, mi, mj, new_row):
    """Drop rows/columns mi, mj and append the merged node last, as snptree.js rebuilds its list."""
    keep = [k for k in range(len(D)) if k != mi and k != mj]
    m = len(keep)
    nD = np.zeros((m + 1, m + 1))
    nD[:m, :m] = D[np.ix_(keep, keep)]
    nD[m, :m] = nD[:m, m] = new_row[keep]
    return keep, nD


def tree_upgma(D0, labels):
    """UPGMA as snptree.js upgma(): nearest pair first in (a < b) row order, weighted-average merge."""
    nodes = [tree_leaf(l) for l in labels]
    D = np.array(D0, dtype=float)
    while len(nodes) > 1:
        m = len(nodes)
        k = int(np.argmin(np.where(np.triu(np.ones((m, m), dtype=bool), 1), D, np.inf)))
        mi, mj = divmod(k, m)
        A, B, h = nodes[mi], nodes[mj], D[mi, mj] / 2
        A['length'] = max(0.0, h - A['height']); B['length'] = max(0.0, h - B['height'])
        U = {'name': None, 'children': [A, B], 'length': 0.0, 'height': h, 'size': A['size'] + B['size']}
        new_row = (A['size'] * D[mi] + B['size'] * D[mj]) / (A['size'] + B['size'])
        keep, D = _merge_matrix(D, mi, mj, new_row)
        nodes = [nodes[k] for k in keep] + [U]
    return nodes[0], False


def tree_nj(D0, labels):
    """Neighbour-joining as snptree.js nj(); the last two nodes are joined under a display root (the tree is unrooted)."""
    nodes = [tree_leaf(l) for l in labels]
    D = np.array(D0, dtype=float)
    while len(nodes) > 2:
        m = len(nodes)
        r = np.cumsum(D, axis=1)[:, -1]                # sequential sums, as the page adds them
        Q = (m - 2) * D - r[:, None] - r[None, :]
        k = int(np.argmin(np.where(np.triu(np.ones((m, m), dtype=bool), 1), Q, np.inf)))
        mi, mj = divmod(k, m)
        A, B, dij = nodes[mi], nodes[mj], D[mi, mj]
        la = 0.5 * dij + (r[mi] - r[mj]) / (2 * (m - 2))
        A['length'] = max(0.0, la); B['length'] = max(0.0, dij - la)
        U = {'name': None, 'children': [A, B], 'length': 0.0, 'height': 0.0, 'size': A['size'] + B['size']}
        keep, D = _merge_matrix(D, mi, mj, 0.5 * (D[mi] + D[mj] - dij))
        nodes = [nodes[k] for k in keep] + [U]
    if len(nodes) == 1: return nodes[0], True
    A, B, d = nodes[0], nodes[1], D[0, 1]
    A['length'] = B['length'] = max(0.0, d / 2)
    return {'name': None, 'children': [A, B], 'length': 0.0, 'height': 0.0, 'size': A['size'] + B['size']}, True


def _fixed5(x):
    """JavaScript toFixed(5): the exact value rounded, ties away from zero."""
    from decimal import Decimal, ROUND_HALF_UP
    return str(Decimal(float(x)).quantize(Decimal('0.00001'), rounding=ROUND_HALF_UP))


def tree_newick(root):
    """Newick as snptree.js toNewick(): every leaf carries a length, an internal node only a non-zero one."""
    def name(s): return "'" + s.replace("'", "''") + "'" if re.search(r"[\s(),:;']", s) else s
    def rec(nd):
        if not nd['children']: return name(nd['name']) + ':' + _fixed5(nd['length'] or 0)
        return '(' + ','.join(rec(c) for c in nd['children']) + ')' + (':' + _fixed5(nd['length']) if nd['length'] else '')
    sys.setrecursionlimit(max(sys.getrecursionlimit(), 4 * root['size'] + 100))   # a caterpillar tree is size deep
    return rec(root) + ';'


def usable_mask(st, a, b):
    """Sites a..b whose site QC is usable (PASS, HET_ELEVATED), the default of SNPTree and SNPCompare's region scope."""
    het, hom, _ = st.qc_arrays(a, b)
    return np.array([site_qc(int(h), int(o)) in QC_SETS['usable'] for h, o in zip(het, hom)], dtype=bool)


def region_distance(st, ids, a, b, keep_mask, chunk=8192):
    """IBS distance as snptree.js ibsMatrix(): mean |g1 - g2| / 2 over sites called in both lines, 1 when none are.
    -> (D, C co-called counts, sites used, informative sites). Sites are taken in chunks, so a 10 Mb region of the
    whole panel stays in a few hundred MB; float32 products are exact for counts up to 2^24, summed in float64."""
    n = len(ids)
    C = np.zeros((n, n)); S = np.zeros((n, n))
    used = informative = 0
    idx = np.flatnonzero(keep_mask)
    for c0 in range(0, len(idx), chunk):
        sel = idx[c0:c0 + chunk]
        lo, hi = a + int(sel[0]), a + int(sel[-1]) + 1
        G = np.stack([st.f[s][lo:hi] if s in st.f else np.full(hi - lo, 3, dtype=np.int8) for s in ids])[:, sel - (lo - a)]
        I0, I1, I2 = ((G == v).astype(np.float32) for v in (0, 1, 2))
        called = I0 + I1 + I2
        C += called @ called.T
        S += (I0 @ I1.T + I1 @ I2.T).astype(np.float64) + 2.0 * (I0 @ I2.T)
        nonmiss = called.sum(axis=0)
        kinds = (I0.sum(axis=0) > 0).astype(int) + (I1.sum(axis=0) > 0) + (I2.sum(axis=0) > 0)
        informative += int(((nonmiss > 1) & (kinds > 1)).sum())
        used += len(sel)
    S = S + S.T                                        # sum of |g1 - g2| over co-called sites
    with np.errstate(divide='ignore', invalid='ignore'):
        D = np.where(C > 0, (S / 2.0) / np.where(C > 0, C, 1), 1.0)
    np.fill_diagonal(D, 0.0)
    return D, C, used, informative


# Every download in the folder, ours and processForm.php's VCFs: one budget for both (processForm.php has the twin).
DOWNLOAD_RE = re.compile(r'^((?:snpq|snpv)_[A-Za-z0-9_]+)\.(?:csv|phy|vcf|vcf\.gz|vcf\.acc\.json|vcf\.gz\.acc\.json)(?:\.tmp)?$')


def env_num(key, default):
    try: return float(os.environ.get(key) or default)
    except ValueError: return float(default)


def download_budget():
    """The download folder's limits, shared with processForm.php so repeated calls of either cannot fill the disk:
    SNPTOOLS_DOWNLOAD_MAX_MB in all (default 2000) and SNPTOOLS_DOWNLOAD_MAX_FILES (default 2000), past which the
    oldest go first, before their time; files younger than SNPTOOLS_DOWNLOAD_GRACE_S (default 300) are never taken
    early (a page may still be fetching them), so a folder full of new files refuses new writes instead; and nothing
    is written when the disk would keep less than SNPTOOLS_DOWNLOAD_MIN_FREE_MB free (default 2048). Files expire after
    SNPTOOLS_VCF_TTL_HOURS (default 24)."""
    return {'ttl_h': env_num('SNPTOOLS_VCF_TTL_HOURS', 24), 'max_bytes': env_num('SNPTOOLS_DOWNLOAD_MAX_MB', 2000) * 1e6,
            'max_files': int(env_num('SNPTOOLS_DOWNLOAD_MAX_FILES', 2000)), 'grace_s': env_num('SNPTOOLS_DOWNLOAD_GRACE_S', 300),
            'min_free': env_num('SNPTOOLS_DOWNLOAD_MIN_FREE_MB', 2048) * 1e6}


def make_room(d, need_bytes, need_files, lim, keep=None):
    """Remove expired downloads, then the oldest past the grace period (a file set at a time) until need_bytes and
    need_files fit; the file set named `keep` (a stem, snpv_... or snpq_...) is never removed.
    -> None when there is room, else the reason there is not."""
    if need_bytes > lim['max_bytes'] or need_files > lim['max_files']:
        return f'the file ({need_bytes / 1e6:.0f} MB) would be larger than the download budget of this server'
    now, sets = time.time(), {}
    for f in os.listdir(d):
        m = DOWNLOAD_RE.match(f)
        if not m: continue
        p = os.path.join(d, f)
        try: st = os.stat(p)
        except OSError: continue
        e = sets.setdefault(m.group(1), {'paths': [], 'bytes': 0, 'mtime': 0})
        e['paths'].append(p); e['bytes'] += st.st_size; e['mtime'] = max(e['mtime'], st.st_mtime)
    def drop(e):
        for p in e['paths']:
            try: os.remove(p)
            except OSError: pass
    kept = sets.pop(keep, None)
    live = []
    for e in sets.values():
        if lim['ttl_h'] > 0 and e['mtime'] < now - lim['ttl_h'] * 3600: drop(e)
        else: live.append(e)
    live.sort(key=lambda e: e['mtime'])
    if kept: need_bytes += kept['bytes']; need_files += len(kept['paths'])
    total, count = sum(e['bytes'] for e in live), sum(len(e['paths']) for e in live)
    while live and live[0]['mtime'] < now - lim['grace_s'] and (total + need_bytes > lim['max_bytes'] or count + need_files > lim['max_files']):
        e = live.pop(0); drop(e); total -= e['bytes']; count -= len(e['paths'])
    if total + need_bytes > lim['max_bytes'] or count + need_files > lim['max_files']:
        return 'the server is writing many downloads right now'
    import shutil
    if shutil.disk_usage(d).free - need_bytes < lim['min_free']:
        return 'the server is short of disk space'
    return None


def write_matrix_files(D, ids, site, stem):
    """The distance matrix as downloads beside the VCFs: CSV (header row of ids) and relaxed PHYLIP (full ids, not cut
    to 10 characters, so ZmG_C_Ames28398 and its neighbours stay distinct). -> {format: url}, or {'unavailable': why}
    when the folder is not writable or the budget (download_budget) leaves no room; the tree is answered either way.
    Each file is written under .tmp and renamed, so a half-written matrix is never served."""
    d = os.path.join(ROOT, DOWNLOAD_DIR)
    if not os.path.isdir(d) or not os.access(d, os.W_OK):
        return {'unavailable': 'The download folder is not writable on this server.'}
    lim = download_budget()
    n = len(ids)
    need = 2 * (n * (n * 9 + 2) + n * 20 + 40)          # both files: n x n values of "0.123456" plus a separator, and the ids
    why = make_room(d, need, 2, lim)
    if why:
        return {'unavailable': f'The distance matrix file was not written: {why.replace("the file", "the matrix")}. Name at most '
                               f'{CAPS["inline_matrix_lines"]} lines to get it inline, or try again later.'}
    base = f'snpq_{stem}_{int(time.time())}_{os.urandom(6).hex()}'
    fmt = lambda v: f'{v:.6f}'
    def write(ext, head, sep, lead):
        tmp = os.path.join(d, base + ext + '.tmp')
        try:
            with open(tmp, 'w', newline='') as fh:
                fh.write(head)
                for i, row in zip(ids, D): fh.write(i + lead + sep.join(fmt(v) for v in row) + '\n')
            os.replace(tmp, os.path.join(d, base + ext))
        except OSError:
            try: os.remove(tmp)
            except OSError: pass
            raise
    try:
        write('.csv', 'line,' + ','.join(ids) + '\n', ',', ',')
        write('.phy', f' {n}\n', ' ', '  ')
    except OSError:
        for ext in ('.csv', '.phy'):
            try: os.remove(os.path.join(d, base + ext))
            except OSError: pass
        return {'unavailable': 'The distance matrix file could not be written on this server.'}
    url = (site or '') + DOWNLOAD_DIR + '/' + base
    return {'csv': url + '.csv', 'phylip': url + '.phy', 'expires_hours': lim['ttl_h'] if lim['ttl_h'] > 0 else None,
            'note': 'Download soon: the files last up to expires_hours, and may go sooner when the server needs the room. '
                    'PHYLIP is the relaxed form (full line ids, space-separated), which PHYLIP-reading tools such as '
                    'FastME, ape and phangorn accept; distances to 6 decimals.'}


def t_tree(args, site):
    mode = arg_enum(args, 'mode', ['genome', 'region'], 'region' if (args.get('region') or args.get('gene')) else 'genome')
    method = arg_enum(args, 'method', ['upgma', 'nj'], 'upgma')
    with_matrix = str(args.get('matrix', 'true')).lower() not in ('0', 'false', 'no')
    cat = catalog()
    founders = str(args.get('founders', '')).lower() in ('1', 'true', 'yes')
    unresolved = []
    if founders:
        ids = ['ZmG_' + f for f in family().get('namFounders', []) if 'ZmG_' + f in cat]
    elif args.get('lines'):
        ids, unresolved = resolve_lines(args['lines'], cap=len(cat))
    else:
        ids = None                                     # every line of the dataset (region) or of the matrix (genome)
    out = {'mode': mode, 'method': method, 'rooted': method == 'upgma', 'unresolved_lines': unresolved or None}
    if mode == 'genome':
        which = arg_enum(args, 'sites', ['all', 'snp'], 'all')
        d = os.path.join(ROOT, 'distance', FAMILY)
        if not os.path.isfile(os.path.join(d, 'ids.txt')):
            raise QueryError('The genome-wide similarity matrix is not installed on this server.', 'unavailable')
        all_ids = [l.strip() for l in open(os.path.join(d, 'ids.txt')) if l.strip()]
        if ids is None: ids = all_ids
        missing = [s for s in ids if s not in all_ids]
        ids = [s for s in ids if s in all_ids]
        if len(ids) < 2: raise QueryError('Give at least two lines that are in the genome-wide IBS set.', 'not_found')
        _, rows = similarity_rows(ids, which)
        pos = {s: all_ids.index(s) for s in ids}
        D = np.array([[1.0 - rows[s][pos[t]] for t in ids] for s in ids])
        np.fill_diagonal(D, 0.0)
        ibs = json.load(open(os.path.join(d, 'ibs_summary.json'))) if os.path.isfile(os.path.join(d, 'ibs_summary.json')) else {}
        out.update({'sites': which, 'sites_used': ibs.get('sites_all' if which == 'all' else 'sites_snp'),
                    'not_in_matrix': missing or None,
                    'distance': 'genome-wide 1 - identity-by-state, from the precomputed matrix SNPCompare reads',
                    'links': links_for(site, snpcompare=route('snpcompare'), snptree=route('snptree'))})
    else:
        qc = arg_enum(args, 'qc', ['usable', 'all'], 'usable')
        r = region_or_gene(args, cap=CAPS['tree_span_bp'])
        ds = arg_dataset(args)
        st = Store(r['chrom'], ds)
        a, b = st.span(r['start'], r['end'])
        if b <= a: raise QueryError(f'No sites in {r["label"]} ({ds}).', 'not_found')
        if ids is None: ids = list(st.samples)
        if len(ids) < 2: raise QueryError('Give at least two lines that resolve.' + (f' Unresolved: {", ".join(unresolved)}.' if unresolved else ''),
                                          'not_found' if unresolved else 'invalid_params')
        keep = usable_mask(st, a, b) if qc == 'usable' else np.ones(b - a, dtype=bool)
        if not keep.any(): raise QueryError(f'No usable sites in {r["label"]}; ask qc=all to use every site.', 'not_found')
        D, C, used, informative = region_distance(st, ids, a, b, keep)
        iu = np.triu_indices(len(ids), 1)
        out.update({'dataset': ds, 'region': {k: r[k] for k in ('chrom', 'start', 'end', 'label', 'gene', 'flank') if k in r},
                    'qc': qc, 'sites_in_region': b - a, 'sites_used': used, 'informative_sites': informative,
                    'mean_sites_co_called': round(float(C[iu].mean()), 1), 'min_sites_co_called': int(C[iu].min()),
                    'distance': 'mean |g1 - g2| / 2 over the sites called in both lines (g: 0 ref, 1 het, 2 alt); 1 when none are; '
                                'usable sites (PASS, HET_ELEVATED) unless qc=all, as SNPTree does',
                    'links': links_for(site, snpversity=region_route(r, ds), snptree=route('snptree'), snpcompare=route('snpcompare'))})
    root, _ = (tree_nj if method == 'nj' else tree_upgma)(D, ids)
    out['newick'] = tree_newick(root)
    small = len(ids) <= CAPS['max_lines']               # past 100 leaves: id, name, GRIN accession, subpopulation only
    out['leaves'] = [(line_brief(cat[s]) if small else {k: cat[s].get(k) for k in ('id', 'label', 'grin', 'subpop')}) if s in cat else {'id': s}
                     for s in ids]
    out['n_leaves'] = len(ids)
    if with_matrix and len(ids) <= CAPS['inline_matrix_lines']:
        out['matrix'] = {'labels': ids, 'distances': [[round(float(v), 6) for v in row] for row in D]}
    elif with_matrix:                                   # 933 x 933 is ~9 MB of JSON: a download, not an answer
        out['matrix_files'] = write_matrix_files(D, ids, site, 'tree_' + (out.get('region', {}).get('chrom') or 'genome'))
    out['note'] = ('Leaves are line ids (ZmG_...); leaves gives their names, GRIN accessions and passport. '
                   + ('UPGMA: rooted, ultrametric.' if method == 'upgma' else 'Neighbour-joining: unrooted; the root shown joins the last two nodes.'))
    return out


# ---------------------------------------------------------------- geography (mirrors js/snpgeo.js)
def geo_regions():
    """js/snpgeo.regions.js: SNPGEO_REGIONS (per-line iso3, country, GRIN state, admin1Code) and SNPGEO_COUNTRY_ISO."""
    def load():
        text = open(os.path.join(ROOT, 'js', 'snpgeo.regions.js'), encoding='utf-8').read()
        reg = json.loads(re.search(r'window\.SNPGEO_REGIONS\s*=\s*(\{.*?\});', text, re.S).group(1))
        iso = json.loads(re.search(r'window\.SNPGEO_COUNTRY_ISO\s*=\s*(\{.*?\});', text, re.S).group(1))
        return reg, iso
    return cached('geo_regions', load)


def geo_key(geo, iso_by_name):
    """snpgeo.js geoKey: the record's ISO code, else its country's code, else its name."""
    if geo.get('iso3'): return geo['iso3']
    if geo.get('country') and geo['country'] in iso_by_name: return iso_by_name[geo['country']]
    return 'name:' + (geo.get('country') or 'Unknown')


def geo_stats(gt, ds_ids, carriers_limit=0):
    """snpgeo.js aggregateGeoData for one site, every line of the dataset queried (as SNPGeo's gene search).
    gt: {line id: code 0/1/2/3}. Denominators kept apart as on the page: total = the dataset's lines known from the
    place; called = those genotyped; alleles = 2 per called line (a het is one alternative allele)."""
    REG, ISO = geo_regions()
    res = OrderedDict()
    def node(geo):
        k = geo_key(geo, ISO)
        if k not in res:
            res[k] = {'country': geo.get('country') or 'Unknown', 'iso3': None if k.startswith('name:') else k, 'total': 0, 'called': 0,
                      'carriers': 0, 'het': 0, 'ref': 0, 'missing': 0, 'alt_alleles': 0, 'called_alleles': 0, 'ids': [], 'states': OrderedDict()}
        return res[k]
    def st_node(c, geo):
        name = geo.get('state') or geo.get('county') or 'Unknown'
        if name not in c['states']:
            c['states'][name] = {'state': name, 'admin1_code': geo.get('admin1Code') or None, 'total': 0, 'called': 0, 'carriers': 0,
                                 'het': 0, 'ref': 0, 'alt_alleles': 0, 'called_alleles': 0, 'ids': []}
        return c['states'][name]
    for sid, geo in REG.items():                         # step 1: every line of the dataset known from each place
        if sid not in ds_ids: continue
        c = node(geo); c['total'] += 1; st_node(c, geo)['total'] += 1
    unmapped = 0
    for sid, g in gt.items():                             # step 2: every queried line's call
        geo = REG.get(sid)
        if not geo or sid not in ds_ids: unmapped += 1; continue
        c = res.get(geo_key(geo, ISO))
        if not c: continue
        s_ = st_node(c, geo)
        if g >= 3 or g < 0: c['missing'] += 1; continue
        alt = 2 if g == 2 else (1 if g == 1 else 0)
        for x in (c, s_): x['called'] += 1; x['alt_alleles'] += alt; x['called_alleles'] += 2
        if alt:
            for x in (c, s_):
                x['carriers'] += 1; x['ids'].append(sid)
                if g == 1: x['het'] += 1
        else:
            c['ref'] += 1; s_['ref'] += 1
    def finish(x):
        x['carrier_fraction'] = round(x['carriers'] / x['total'], 6) if x['total'] else 0
        x['carriers_among_called'] = round(x['carriers'] / x['called'], 6) if x['called'] else None
        x['alt_allele_freq'] = round(x['alt_alleles'] / x['called_alleles'], 6) if x['called_alleles'] else None
        ids = x.pop('ids')
        if carriers_limit: x['carrier_lines'] = ids[:carriers_limit]; x['carrier_lines_truncated'] = len(ids) > carriers_limit
        return x
    out = []
    for c in res.values():
        c['states'] = [finish(v) for v in c['states'].values()]
        c['states'].sort(key=lambda v: (-v['carriers'], -v['total'], v['state']))
        out.append(finish(c))
    out.sort(key=lambda c: (-c['carriers'], -c['total'], c['country']))
    return out, unmapped


def t_geo(args, site):
    ds = arg_dataset(args)
    cat = catalog()
    ds_ids = set(cat)                                     # Data.accessionsFor: the release's lines
    with_states = str(args.get('states', 'true')).lower() not in ('0', 'false', 'no')
    defs = {'total': "the dataset's lines known from the place (genotyped or not)", 'called': 'those with a call at the site',
            'carrier_fraction': 'carriers / total: the map\'s "Variant frequency" mode',
            'carriers_among_called': 'carriers / called: the map\'s default "Reference ↔ Alternative" mode',
            'alt_allele_freq': 'alternative alleles / called alleles (a het is one): the map\'s "Alternative allele frequency" mode',
            'states': 'GRIN state of origin (U.S. states, Canadian provinces, Mexican states and others), with the same counts'}
    REG, _ = geo_regions()
    if args.get('site') or args.get('curated'):
        limit = arg_int(args, 'limit', 50, 0, CAPS['max_names'])
        st, i, reg = locate_site(args, ds)
        gt = {sid: int(st.f[sid][i]) for sid in st.samples}
        het, hom, mis = (sum(g == v for g in gt.values()) for v in (1, 2, 3))
        row = site_row(st, i, parse_info(st.f['INFO'][i]), het, hom, mis, reg.get('gene') if reg else None)
        countries, unmapped = geo_stats(gt, ds_ids, limit)
        if not with_states:
            for c in countries: c.pop('states')
        out = {'dataset': ds, 'site': row, 'curated': {'id': reg['id'], 'mark': reg.get('mark')} if reg else None,
               'lines_mapped': sum(1 for s_ in gt if s_ in REG and s_ in ds_ids), 'lines_unmapped': unmapped,
               'countries': countries, 'definitions': defs,
               'links': links_for(site, snpgeo=route('snpgeo', row['gene']) if row['gene'] else None)}
        return out
    r = region_or_gene(args)
    limit = arg_int(args, 'limit', CAPS['default_rows'], 1, CAPS['max_rows'])
    st = Store(r['chrom'], ds)
    a, b = st.span(r['start'], r['end'])
    if b <= a: raise QueryError(f'No sites in {r["label"]} ({ds}).', 'not_found')
    het, hom, mis = st.qc_arrays(a, b)
    infos = st.f['INFO'][a:b]
    n = min(b - a, limit)
    G = {sid: st.f[sid][a:a + n] for sid in st.samples}
    sites = []
    for j in range(n):
        row = site_row(st, a + j, parse_info(infos[j]), het[j], hom[j], mis[j], r.get('gene'))
        countries, _ = geo_stats({sid: int(G[sid][j]) for sid in st.samples}, ds_ids)
        if not with_states:
            for c in countries: c.pop('states')
        e = registry_site(r['chrom'], row['pos'], row['ref'], row['alt'])
        sites.append({'site': {k: row[k] for k in ('chr', 'pos', 'ref', 'alt', 'gene', 'consequence', 'sub', 'composite', 'tier', 'site_qc', 'n_het', 'n_hom')},
                      'curated': {'id': e['id'], 'mark': e.get('mark')} if e else None, 'countries': countries})
    return {'dataset': ds, 'region': {k: r[k] for k in ('chrom', 'start', 'end', 'label', 'gene', 'flank') if k in r},
            'sites_in_window': b - a, 'returned': n, 'truncated': b - a > n, 'sites': sites, 'definitions': defs,
            'note': 'Every site of the window, as SNPGeo shows them (it hides nothing; each site carries its site QC class). '
                    'Ask for one site for its carrier lines by country and state.',
            'links': links_for(site, snpgeo=route('snpgeo', r['gene']) if r.get('gene') else None, snpversity=region_route(r, ds))}


# ---------------------------------------------------------------- protein structure (mirrors js/snpfold.js)
STRUCT_SOURCES = (('alphafold', 'AlphaFold2'), ('boltz', 'Boltz2'), ('esmfold', 'ESMFold'))   # 'best' tries them in this order
SS_LABEL = {'H': 'α-helix', 'E': 'β-strand', 'C': 'loop / coil'}
IUPRED_DIR, IUPRED_DATE, IUPRED_MAX_ISOFORM = 'data/B73_iupred2a_data_28april2026', '2026-04-28', 20
AA3 = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
       'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
       'TER': '*', 'SEC': 'U'}
SITE_PROGRAM_NAME = {'CDD': 'Conserved Domains Database', 'PIRSR': 'PIR Site Rules', 'SFLD': 'Structure–Function Linkage Database'}


def load_structure(gene, pref='best'):
    """structure-<gene>.js of the first source that has it (SNPFold's order) -> (source key, label, struct dict) or None.
    Only the SNPFOLD_STRUCT line is parsed; the PDB text beside it is not needed here."""
    for key, label in STRUCT_SOURCES:
        if pref not in ('best', key): continue
        path = os.path.join(ROOT, 'data', 'structures', key, f'structure-{gene}.js')
        if not os.path.isfile(path): continue
        with open(path, encoding='utf-8') as fh:
            for line in fh:
                m = re.match(r'\s*(?:window\.)?SNPFOLD_STRUCT\[["\']' + re.escape(gene) + r'["\']\]\s*=\s*(\{.*\})\s*;?\s*$', line)
                if m: return key, label, json.loads(m.group(1))
    return None


def plddt_band(b): return 'Very high' if b >= 90 else 'Confident' if b >= 70 else 'Low' if b >= 50 else 'Very low'


def load_iupred(gene, length):
    """IUPred2A disorder and ANCHOR2 of the isoform whose length matches the structure, else the first found (as SNPFold)."""
    fallback = None
    for i in range(1, IUPRED_MAX_ISOFORM + 1):
        iso = f'P{i:03d}'
        path = os.path.join(ROOT, IUPRED_DIR, f'{gene}_{iso}_iupred2a_results_{IUPRED_DATE}.txt')
        if not os.path.isfile(path): continue
        dis, anc = [], []
        for line in open(path, encoding='utf-8', errors='replace'):
            if not line.strip() or line[0] == '#': continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 4: continue
            dis.append(num(f[2])); anc.append(num(f[3]))
        if not dis: continue
        hit = {'isoform': iso, 'disorder': dis, 'anchor2': anc}
        if fallback is None: fallback = hit
        if length and len(dis) == length: return hit
    return fallback


def load_sites(gene, length):
    """InterProScan sites of the gene: data/sites/by_gene/<gene>.tsv when the split is installed, else the rows of
    data/results.sites.tsv for the gene. The isoform whose seq_length matches the structure, else the one with most rows."""
    split = os.path.join(ROOT, 'data', 'sites', 'by_gene')
    if os.path.isfile(os.path.join(split, 'MANIFEST.json')):
        src = os.path.join(split, gene + '.tsv')
    else:
        src = os.path.join(ROOT, 'data', 'results.sites.tsv')
    if not os.path.isfile(src): return None
    by_iso = OrderedDict()
    with open(src, encoding='utf-8', errors='replace') as fh:
        for line in fh:
            if not line.startswith(gene + '_'): continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 12: continue
            m = re.match(r'^(.*)_([A-Za-z]\d+)$', f[0])
            if not m or m.group(1) != gene: continue
            try:
                row = {'length': int(f[2]), 'program': (re.match(r'^([A-Za-z]+)', f[3]) or [None, f[3]])[1], 'analysis': f[3],
                       'signature': f[4], 'site_start': int(f[9]), 'site_end': int(f[10]), 'residue': f[8],
                       'description': re.sub(r'^null:\s*', '', f[11].strip(), flags=re.I)}
            except ValueError:
                continue
            by_iso.setdefault(m.group(2), []).append(row)
    best_iso = best = None
    for iso, rows in by_iso.items():
        if length and rows and rows[0]['length'] == length: best_iso, best = iso, rows; break
        if best is None or len(rows) > len(best): best_iso, best = iso, rows
    if not best: return None
    by_res = {}
    for r in best:
        for p in range(r['site_start'], r['site_end'] + 1): by_res.setdefault(p, []).append(r)
    return {'isoform': best_iso, 'rows': best, 'by_residue': by_res}


def gene_model(chrom, gene):
    """The gene's CDS model from data/genemodels/by_chr/<chr>.json (SNPImpact's), or None when not installed."""
    path = os.path.join(ROOT, 'data', 'genemodels', 'by_chr', chrom + '.json')
    if not os.path.isfile(path): return None
    return cached(('gm', chrom), lambda: json.load(open(path, encoding='utf-8'))).get(gene)


def model_cds(model):
    if not model: return []
    cds = model.get('cds') or model.get('CDS') or model.get('cdsIntervals') or model.get('coding') or (model.get('intervals_by_feature') or {}).get('cds') or []
    out = []
    for iv in cds if isinstance(cds, list) else []:
        a, b = (iv[0], iv[1]) if isinstance(iv, (list, tuple)) and len(iv) >= 2 else ((iv.get('start'), iv.get('end')) if isinstance(iv, dict) else (None, None))
        a, b = num(a), num(b)
        if a is not None and b is not None: out.append((int(min(a, b)), int(max(a, b))))
    return out


def plausible_residue(v, max_len=None):
    if v is None or v < 1 or int(v) != v: return None
    return None if (max_len is not None and v > max_len) else int(v)


def genomic_to_residue(pos, model):
    """One-based genomic position -> one-based residue, walking the CDS in transcript order (snpfold.js genomicToResidue)."""
    minus = str((model or {}).get('strand') or '+') == '-'
    done = 0
    for a, b in sorted(model_cds(model), key=lambda iv: -iv[0] if minus else iv[0]):
        if a <= pos <= b: return plausible_residue((done + ((b - pos) if minus else (pos - a))) // 3 + 1)
        done += b - a + 1
    return None


def parse_protein_label(label):
    """Protein notation only (N6K, p.Asn6Lys, Q12*, p.L5fs): -> (ref, residue, alt); a genomic label gives no residue."""
    raw = str(label or '').strip()
    if not raw: return '', None, ''
    had_p = bool(re.match(r'^p\.', raw, re.I))
    t = re.sub(r'[()\s]', '', re.sub(r'^p\.', '', raw, flags=re.I))
    if not had_p and not re.match(r'^(?:[A-Z*]|[A-Za-z]{3})\d+', t): return '', None, ''
    m = re.match(r'^([A-Z*])(\d+)(fs\*?|ins|del|ext\*?\d*|\?|[A-Z*]|=)?$', t, re.I)
    if m: return m.group(1).upper(), int(m.group(2)), re.sub(r'^fs\*$', 'fs', m.group(3) or '', flags=re.I)
    m = re.match(r'^([A-Za-z]{3})(\d+)([A-Za-z]{3}|Ter|\*|fs\*?|ins|del|ext\*?\d*|\?)?', t, re.I)
    if m:
        tok = m.group(3) or ''
        return AA3.get(m.group(1).upper(), ''), int(m.group(2)), AA3.get(tok.upper()) or ('fs' if re.match(r'^fs', tok, re.I) else tok)
    return '', None, ''


def protein_label(consequence, resi, ref, alt):
    c = str(consequence or '').lower()
    r = ref or 'X'
    if re.search(r'stop gained|nonsense', c): return f'p.{r}{resi}*'
    if 'frameshift' in c: return f'p.{r}{resi}fs'
    if 'start lost' in c: return f'p.{"M" if r == "X" else r}{resi}?'
    if 'stop lost' in c: return f'p.*{resi}{alt if alt and alt != "*" else "ext"}'
    if re.search(r'in-?frame insertion', c): return f'p.{r}{resi}ins'
    if re.search(r'in-?frame deletion', c): return f'p.{r}{resi}del'
    return f'p.{r}{resi}{alt or "?"}'


def fold_readout(row, resi, length, ctx):
    """SNPFold's per-variant interpretation (snpfold.js interpret) -> (tone, text)."""
    cons, cls = row['consequence'], row['class']
    if not ctx['in_model']:
        if resi is None:
            return ('lof' if cls == 'lof' else 'mid'), f'{cons} at genomic position {row["pos"]} — the VCF does not provide a protein residue, so it is listed but cannot be placed on the structure.'
        return 'mid', f'Residue {resi} is outside the modeled region (1–{length} aa) — shown in the list, but not placed on the structure.'
    d = ctx['domain']
    in_dom = d and d.get('kind') == 'domain'
    where = f' in the {d["name"]} domain' if in_dom else (f' in the {d["name"]}' if d and d.get('kind') == 'region' else ' in an inter-domain region')
    if cls == 'lof':
        after = f'within / before the {d["name"]} domain' if in_dom else f'at residue {resi} of {length}'
        what = 'Disrupts the start codon' if cons == 'Start lost' else 'Removes the stop codon' if cons == 'Stop lost' else 'Truncates the protein'
        return 'lof', f'{what} {after} — position shown; downstream effect not modeled.'
    if cls == 'indel':
        return 'mid', f'{cons}{where} — in-frame length change; position shown, folding effect not modeled.'
    if row['composite'] is None:
        return 'mid', f'Missense{where} — no language-model score available.'
    sev = {'TOP': 'Likely damaging', 'HIGH': 'Possibly damaging'}.get(row['tier'], 'Likely tolerated')
    tone = {'Likely damaging': 'bad', 'Possibly damaging': 'mid'}.get(sev, 'ok')
    return tone, f'{sev}: {"well-structured" if (ctx["plddt"] or 0) >= 70 else "low-confidence"} {ctx["ss_label"]}{where}.'


def t_structure(args, site):
    gid, chrom, gs, ge = resolve_gene(args.get('gene'))
    ds = arg_dataset(args)
    pref = arg_enum(args, 'model', ['best'] + [k for k, _ in STRUCT_SOURCES], 'best')
    qc = arg_enum(args, 'qc', ['usable', 'all'], 'usable')
    limit = arg_int(args, 'limit', CAPS['default_rows'], 1, CAPS['max_rows'])
    want_res = arg_int(args, 'residue', None, 1, 100000)
    with_tracks = str(args.get('tracks', 'false')).lower() in ('1', 'true', 'yes')
    got = load_structure(gid, pref)
    if not got:
        raise QueryError(f'No {"" if pref == "best" else dict(STRUCT_SOURCES)[pref] + " "}structure model for {gid} on this server; '
                         'SNPFold covers the genes with a model.', 'not_found')
    src, src_label, S = got
    L = int(S.get('length') or len(S.get('plddt') or []))
    plddt, ss = S.get('plddt') or [], S.get('ss') or []
    if isinstance(ss, str): ss = list(ss)
    seq = re.sub(r'[^A-Za-z*]', '', ''.join(S.get('seq') or S.get('sequence') or '')).upper()
    domains = S.get('domains') or []
    iup = load_iupred(gid, L)
    sites = load_sites(gid, L)
    model = gene_model(chrom, gid)
    cds_len = (sum(b - a + 1 for a, b in model_cds(model)) // 3) if model_cds(model) else None
    def domain_at(r):
        if r is None: return None
        return (next((d for d in domains if d.get('kind') == 'domain' and d.get('start', 0) <= r <= d.get('end', -1)), None)
                or next((d for d in domains if d.get('start', 0) <= r <= d.get('end', -1)), None))
    st = Store(chrom, ds)
    r = {'chrom': chrom, 'start': gs, 'end': ge, 'gene': gid}
    reg = {(e.get('chr'), e.get('pos'), e.get('ref'), e.get('alt')): e for e in curate()['entries']}
    rows, hidden = [], Counter()
    for _, row in scan(st, r, gid):
        if row['gene'] != gid or row['class'] not in ('missense', 'lof', 'indel'): continue
        if row['site_qc'] not in QC_SETS[qc]: hidden[row['site_qc']] += 1; continue
        pref_, resi, alt = parse_protein_label(row['sub'])
        resi = plausible_residue(resi, cds_len)
        if resi is None and model: resi = genomic_to_residue(row['pos'], model)
        if want_res is not None and resi != want_res: continue
        in_model = resi is not None and 0 < resi <= len(plddt)
        ctx = {'in_model': in_model, 'plddt': plddt[resi - 1] if in_model else None,
               'ss': (ss[resi - 1] if in_model and resi - 1 < len(ss) and ss[resi - 1] else 'C') if in_model else None,
               'domain': domain_at(resi)}
        ctx['ss_label'] = SS_LABEL.get(ctx['ss'] or 'C', 'loop / coil')
        ref_aa = (seq[resi - 1] if resi and resi <= len(seq) and seq[resi - 1] in 'ARNDCQEGHILKMFPSTWYVUO' else '') or pref_
        tone, text = fold_readout(row, resi, L, ctx)
        hits = (sites or {}).get('by_residue', {}).get(resi) or []
        seen, site_list = set(), []
        for h in hits:
            key = (h['program'], h['signature'], h['description'])
            if key in seen: continue
            seen.add(key); site_list.append({'program': h['program'], 'program_name': SITE_PROGRAM_NAME.get(h['program']),
                                             'signature': h['signature'], 'description': h['description'] or None,
                                             'site': f'{h["site_start"]}-{h["site_end"]}' if h['site_end'] != h['site_start'] else str(h['site_start'])})
        i = (resi - 1) if resi else None
        e = reg.get((chrom, row['pos'], row['ref'], row['alt']))
        rows.append({'variant': protein_label(row['consequence'], resi, ref_aa, alt) if resi else f'{row["pos"]} {row["ref"]}>{row["alt"]}',
                     'chr': chrom, 'pos': row['pos'], 'ref': row['ref'], 'alt': row['alt'], 'consequence': row['consequence'],
                     'class': row['class'], 'residue': resi, 'residue_aa': ref_aa or None,
                     'domain': {k: ctx['domain'].get(k) for k in ('name', 'kind', 'start', 'end', 'pfam', 'acc') if ctx['domain'].get(k) is not None} if ctx['domain'] else None,
                     'plddt': ctx['plddt'], 'plddt_band': plddt_band(ctx['plddt']) if ctx['plddt'] is not None else None,
                     'secondary_structure': ctx['ss_label'] if in_model else None,
                     'disorder': iup['disorder'][i] if iup and i is not None and i < len(iup['disorder']) else None,
                     'anchor2': iup['anchor2'][i] if iup and i is not None and i < len(iup['anchor2']) else None,
                     'interpro_sites': site_list,
                     'composite': row['composite'], 'tier': row['tier'], 'scores': row['scores'], 'site_qc': row['site_qc'],
                     'n_het': row['n_het'], 'n_hom': row['n_hom'],
                     'curated': {'id': e['id'], 'mark': e.get('mark')} if e else None,
                     'readout': text, 'readout_tone': tone})
    rows.sort(key=lambda x: (x['residue'] is None, x['residue'] or 0, x['pos']))
    out = {'gene': gid, 'dataset': ds, 'qc': qc,
           'structure': {'model': src_label, 'source': src, 'length': L,
                         'mean_plddt': round(sum(plddt) / len(plddt), 2) if plddt else None,
                         'domains': [{k: d.get(k) for k in ('name', 'kind', 'start', 'end', 'pfam', 'acc') if d.get(k) is not None} for d in domains],
                         'disorder_isoform': iup['isoform'] if iup else None,
                         'disorder_matches_structure': (len(iup['disorder']) == L) if iup else None,
                         'interpro_sites_isoform': sites['isoform'] if sites else None,
                         'interpro_site_count': len(sites['rows']) if sites else 0},
           'matched': len(rows), 'returned': min(limit, len(rows)), 'truncated': len(rows) > limit,
           'hidden_by_site_qc': dict(hidden) if hidden else None, 'variants': rows[:limit],
           'legend': {'plddt': 'model confidence 0-100: >= 90 very high, >= 70 confident, >= 50 low, < 50 very low',
                      'disorder': 'IUPred2A, 0-1; >= 0.5 predicted disordered', 'anchor2': 'ANCHOR2 disordered-binding-region score, 0-1',
                      'readout': 'SNPFold\'s interpretation: verdict from the composite AI score tier, with local confidence, secondary structure and domain'},
           'links': links_for(site, snpfold=route('snpfold', gid), paneffect=route('paneffect', gid), snpfunction=route('snpfunction', gid))}
    missing = [n for n, v in (('disorder (IUPred2A)', iup), ('InterProScan sites', sites)) if not v]
    if missing: out['not_available'] = missing
    if with_tracks:
        out['tracks'] = {'plddt': plddt, 'secondary_structure': ''.join(x or 'C' for x in ss),
                         'disorder': iup['disorder'] if iup else None, 'anchor2': iup['anchor2'] if iup else None, 'sequence': seq or None}
    return out


def t_genotypes(args, site):
    """SNPVersity's VCF for a gene or region and a set of lines, built by h5_to_vcf.py exactly as processForm.php builds
    it (every site, with NHET/NHOM/SITEQC in INFO), as a download under the shared budget; small requests also inline."""
    r = region_or_gene(args, cap=10 ** 9)               # bounded by sites x lines below, not by span
    ds = arg_dataset(args)
    st = Store(r['chrom'], ds)
    cat = catalog()
    unresolved = []
    if str(args.get('founders', '')).lower() in ('1', 'true', 'yes'):
        ids = ['ZmG_' + f for f in family().get('namFounders', []) if 'ZmG_' + f in cat]
    elif args.get('lines'):
        ids, unresolved = resolve_lines(args['lines'], cap=len(cat))
    else:
        ids = list(st.samples)
    missing = [i for i in ids if i not in st.f]
    ids = [i for i in ids if i in st.f]
    if not ids: raise QueryError('None of the lines is in this dataset.' + (f' Unresolved: {", ".join(unresolved)}.' if unresolved else ''), 'not_found')
    a, b = st.span(r['start'], r['end'])
    n_sites, cells = b - a, (b - a) * len(ids)
    if n_sites == 0: raise QueryError(f'No sites in {r["label"]} ({ds}).', 'not_found')
    if cells > GENOTYPES_MAX_CELLS:
        raise QueryError(f'{n_sites:,} sites x {len(ids)} lines = {cells:,} genotypes; at most {GENOTYPES_MAX_CELLS:,} per call. '
                         'Ask for a smaller region or fewer lines, or page through the region.', 'too_large')
    want_vcf = str(args.get('vcf', 'true')).lower() not in ('0', 'false', 'no')
    small = cells <= CAPS['inline_genotype_cells']
    if not want_vcf and not small:
        raise QueryError(f'{cells:,} genotypes are too many to answer inline (at most {CAPS["inline_genotype_cells"]:,}); '
                         'leave vcf on to get them as a VCF file.', 'too_large')
    out = {'dataset': ds, 'region': {k: r[k] for k in ('chrom', 'start', 'end', 'label', 'gene', 'flank') if k in r},
           'sites': n_sites, 'lines': len(ids), 'genotypes': cells, 'unresolved_lines': unresolved or None,
           'not_in_dataset': missing or None,
           'links': links_for(site, snpversity=region_route(r, ds))}
    if small:
        het, hom, _ = st.qc_arrays(a, b)
        G = np.stack([st.f[s][a:b] for s in ids])
        code = np.array(list('012.'))
        out['table'] = {'lines': ids, 'encoding': 'gt: one character per line, in the order of lines: 0 = ref (0/0), 1 = het, 2 = alt (1/1), . = missing',
                        'rows': [{'pos': int(st.pos[a + j]), 'ref': st.f['REF'][a + j].decode(), 'alt': st.f['ALT'][a + j].decode(),
                                  'site_qc': site_qc(int(het[j]), int(hom[j])), 'gt': ''.join(code[np.clip(G[:, j], 0, 3)])}
                                 for j in range(n_sites)]}
    if want_vcf:
        out['vcf'] = write_genotype_vcf(st, r, ids, site, cells)
    out['note'] = ('The VCF is the one SNPVersity builds: every site of the window, genotypes 0/0, 1/0, 1/1, ./., and INFO with the '
                   'annotations, AI scores and NHET/NHOM/SITEQC (site QC over all lines of the release; filter on SITEQC for usable sites).')
    return out


def write_genotype_vcf(st, r, ids, site, cells):
    """Run h5_to_vcf.py (as processForm.php does) into the download folder, within the shared budget and the call's time."""
    import subprocess
    d = os.path.join(ROOT, DOWNLOAD_DIR)
    if not os.path.isdir(d) or not os.access(d, os.W_OK):
        return {'unavailable': 'The download folder is not writable on this server.'}
    lim = download_budget()
    stem = f'snpv_api_{int(time.time())}_{os.urandom(6).hex()}_{r["start"]}_{r["end"]}'
    why = make_room(d, int(cells * 0.35) + 4096, 2, lim)  # ~0.28 bytes per genotype gzipped, with headroom
    if why:
        return {'unavailable': f'The VCF was not written: {why}. Ask for a smaller region or fewer lines, or try again later.'}
    vcf, acc = os.path.join(d, stem + '.vcf.gz'), os.path.join(d, stem + '.vcf.gz.acc.json')
    budget = float(os.environ.get('SNPQ_TIMEOUT') or 0)
    left = budget - (time.time() - T_START) - 2 if budget > 0 else None
    ok = False
    try:
        with open(acc, 'w') as fh: json.dump(ids, fh)
        p = subprocess.run([sys.executable, '-I', os.path.join(ROOT, 'h5_to_vcf.py'), st.path, vcf, str(r['start']), str(r['end']), acc],
                           capture_output=True, text=True, cwd=ROOT, timeout=left)
        m = re.search(r'^variants:\s*(\d+)', p.stdout or '', re.M)
        ok = p.returncode == 0 and os.path.isfile(vcf)
        if not ok:
            if 'TOO_LARGE' in (p.stdout or ''): raise QueryError('The VCF is too large to build on this server; ask for less.', 'too_large')
            raise QueryError('The VCF could not be built on this server.', 'unavailable')
    except subprocess.TimeoutExpired:
        raise QueryError('Building the VCF took longer than this call may run; ask for a smaller region or fewer lines.', 'timeout')
    finally:
        for p_ in ([acc] if ok else [acc, vcf]):
            try: os.remove(p_)
            except OSError: pass
    make_room(d, 0, 0, lim, keep=stem)                   # back under the budget, never taking this VCF
    return {'url': (site or '') + DOWNLOAD_DIR + '/' + stem + '.vcf.gz', 'bytes': os.path.getsize(vcf),
            'variants': int(m.group(1)) if m else None, 'format': 'VCF 4.2, gzip',
            'expires_hours': lim['ttl_h'] if lim['ttl_h'] > 0 else None,
            'note': 'Download soon: the file lasts up to expires_hours, and may go sooner when the server needs the room.'}


GWAS_THRESHOLDS = ('default', 'simplem', 'bonferroni', 'fdr')


def gwas_study_info(g):
    """A manifest entry as the API reports it. GRIN-trait GWAS (source 'grin') were run by Maize SNPToolBox on
    GRIN descriptors of this release's own lines; they have no published threshold (threshold_p is their default,
    SimpleM at alpha 0.05) and their p column is p_spa, the saddlepoint-corrected P."""
    d = {'id': g['id'], 'trait': g.get('trait'), 'category': g.get('traitCategory'), 'measure': g.get('measure'),
         'population': g.get('population'), 'publication': g.get('publication'), 'publication_url': g.get('publicationUrl'),
         'phenotype_source': g.get('phenotypeSource'), 'phenotype_source_url': g.get('phenotypeSourceUrl'),
         'threshold_p': g.get('threshP'), 'threshold_method': g.get('thresholdMethod'),
         'threshold_published': g.get('thresholdPublished', True) is not False,
         'markers': g.get('totalMarkers'), 'effective_markers': g.get('effectiveMarkers'), 'method': g.get('gwasMethod'),
         'p_column': 'p_spa' if g.get('pColumn') == 'p_SPA' else 'p', 'fdr': bool(g.get('fdrColumn'))}
    if g.get('source') == 'grin':
        d.update({'source': 'GRIN traits', 'trait_type': g.get('traitType'), 'grin_descriptor': g.get('grinDescriptor'),
                  'coding': {'1': g.get('caseLabel'), '0': g.get('controlLabel')},
                  'lines': {'cases': g.get('nCases'), 'controls': g.get('nControls')},
                  'left_out': g.get('excludedValues'), 'panel_lines_in_release': True})
    return {k: v for k, v in d.items() if v is not None}


def gwas_hits(r, study, trait, significant, limit, threshold='default', alpha=0.05):
    """Hits by each study's threshold: 'default' = the published one (GRIN traits: SimpleM, alpha 0.05),
    'simplem' / 'bonferroni' = alpha over the effective / total marker count, 'fdr' = BH q <= alpha (GRIN traits
    only; studies without q values are listed in no_fdr and skipped when significant_only is on)."""
    man = gwas_manifest()
    studies = [g for g in man if (not study or study.lower() in (g['id'].lower(), g.get('trait', '').lower()) or study.lower() in g['id'].lower())
               and (not trait or trait.lower() in (g.get('trait', '') + ' ' + g.get('traitCategory', '')).lower())]
    if not studies: raise QueryError('No GWAS study matches; call snpmaize_gwas with no arguments to list them.', 'not_found')
    hits, by_study, applied, no_fdr = [], Counter(), {}, []
    pre = (r['chrom'][3:] + ',') if r else None
    for g in studies:
        p = os.path.join(ROOT, 'data', 'gwas', g['file'])
        if not os.path.isfile(p): continue
        if threshold == 'default': thr = float(g.get('threshP') or 0)
        elif threshold == 'fdr': thr = None
        else:
            denom = g.get('effectiveMarkers' if threshold == 'simplem' else 'totalMarkers')
            thr = alpha / denom if denom else float(g.get('threshP') or 0)
        with open(p) as fh:
            head = fh.readline().strip().split(',')
            pkey = 'p_spa' if len(head) > 8 and head[8] == 'p_SPA' else 'p'
            qi = head.index('q') if 'q' in head else None
            ni = head.index('N') if 'N' in head else None
            if threshold == 'fdr' and qi is None:
                no_fdr.append(g['id'])
                if significant: continue
            applied[g['id']] = ({'method': 'fdr', 'alpha': alpha, 'rule': 'q <= alpha'} if threshold == 'fdr' and qi is not None
                                else {'method': (g.get('thresholdMethod') or 'published').lower() if threshold == 'default' else threshold,
                                      'alpha': g.get('thresholdAlpha') if threshold == 'default' else alpha, 'p': thr} if thr else None)
            for line in fh:
                if pre and not line.startswith(pre): continue
                t = line.rstrip('\n').split(',')
                if len(t) < 9: continue
                bp = int(t[2])
                if r and (bp < r['start'] or bp > r['end']): continue
                try: pv = float(t[8])
                except ValueError: continue
                qv = float(t[qi]) if qi is not None and len(t) > qi and t[qi] else None
                if threshold == 'fdr': sig = (qv <= alpha) if qv is not None else None
                else: sig = pv <= thr if thr else None
                if significant and not sig: continue
                by_study[g['id']] += 1
                h = {'study': g['id'], 'trait': g.get('trait'), 'population': g.get('population'), 'chr': 'chr' + t[0], 'pos': bp, 'snp': t[1],
                     'a1': t[3], 'a2': t[4], 'freq_a1': float(t[5]) if t[5] else None, 'beta': float(t[6]) if t[6] else None,
                     'se': float(t[7]) if t[7] else None, pkey: pv}
                if qv is not None: h['q'] = qv
                if ni is not None and len(t) > ni and t[ni]: h['n'] = int(t[ni])
                h['significant'] = sig
                hits.append((pv, h))
    hits.sort(key=lambda x: x[0])
    out = {'matched': len(hits), 'by_study': dict(by_study), 'hits': [h for _, h in hits[:limit]], 'truncated': len(hits) > limit,
           'threshold': {'choice': threshold, 'alpha': alpha if threshold != 'default' else None, 'by_study': applied},
           'studies': [gwas_study_info(g) for g in studies]}
    if no_fdr: out['no_fdr'] = no_fdr
    return out


def t_gwas(args, site):
    limit = arg_int(args, 'limit', CAPS['default_rows'], 1, CAPS['max_rows'])
    study = str(args.get('study') or '').strip() or None
    trait = str(args.get('trait') or '').strip() or None
    significant = str(args.get('significant_only', 'true')).lower() not in ('0', 'false', 'no')
    threshold = arg_enum(args, 'threshold', GWAS_THRESHOLDS, 'default')
    alpha = arg_float(args, 'alpha', 0.05)
    if not 0 < alpha < 1: raise QueryError('alpha: between 0 and 1')
    r = region_or_gene(dict(args, flank=args.get('flank', 10000 if args.get('gene') else 0)), need=False)
    if not r and not study and not trait:
        man = gwas_manifest()
        return {'studies': [dict(gwas_study_info(g), link=(site or '') + route('snpgwas', g['id'])) for g in man],
                'note': 'Give a gene or region (and optionally study or trait) for hits; study alone lists its top hits genome-wide. '
                        'Studies with source "GRIN traits" are GWAS run by Maize SNPToolBox on GRIN descriptors of this release\'s MAP and WiDiv lines '
                        '(no publication yet); their p column is p_spa (saddlepoint-corrected) and they also offer threshold = fdr.',
                'links': links_for(site, snpgwas=route('snpgwas'))}
    if r:
        check_span(r['chrom'], r['start'], r['end'], CAPS['max_span_bp'] * 8)
    out = gwas_hits(r, study, trait, significant, limit, threshold, alpha)
    out.update({'region': ({k: r[k] for k in ('chrom', 'start', 'end', 'label', 'gene', 'flank') if k in r} if r else None),
                'significant_only': significant, 'returned': min(limit, out['matched']),
                'note': 'Positions are B73 v5. Significance uses each study\'s published threshold unless threshold says otherwise; GRIN-trait '
                        'studies have none and default to SimpleM at alpha 0.05. Hits carry p (unadjusted) for the published studies and p_spa '
                        '(saddlepoint-corrected, GCTA fastGWA-GLMM) plus q (Benjamini-Hochberg FDR) and n for the GRIN traits. The NAM '
                        'GWAS was run on RILs, not on the lines here; the GRIN-trait GWAS were run on this release\'s MAP and WiDiv lines.',
                'links': links_for(site, snpgwas=route('snpgwas', out['studies'][0]['id']) if len(out['studies']) == 1 else route('snpgwas'))})
    if r and r.get('gene'): out['links']['snpfunction'] = (site or '') + route('snpfunction', r['gene'])
    return out


TOOLS = {'snpmaize_datasets': t_datasets, 'snpmaize_lines': t_lines, 'snpmaize_line': t_line, 'snpmaize_variants': t_variants,
         'snpmaize_gene': t_gene, 'snpmaize_carriers': t_carriers, 'snpmaize_curated': t_curated, 'snpmaize_alleles': t_alleles,
         'snpmaize_similarity': t_similarity, 'snpmaize_tree': t_tree, 'snpmaize_genotypes': t_genotypes, 'snpmaize_structure': t_structure, 'snpmaize_geo': t_geo, 'snpmaize_gwas': t_gwas}


def run(tool, args, site=''):
    t0 = time.time()
    if tool not in TOOLS: raise QueryError(f'unknown tool {tool!r}', 'invalid_params')
    if not isinstance(args, dict): raise QueryError('arguments must be an object')
    out = TOOLS[tool](args, site)
    out['meta'] = {'release': family().get('label'), 'reference': 'B73 v5', 'seconds': round(time.time() - t0, 3), 'tool': tool}
    return out


def jsonable(o):
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, (np.floating,)): return None if np.isnan(o) else float(o)
    if isinstance(o, np.ndarray): return o.tolist()
    if isinstance(o, (set, tuple)): return list(o)
    if isinstance(o, bytes): return o.decode()
    raise TypeError(f'not JSON serialisable: {type(o).__name__}')


def main(argv):
    if argv[1:2] == ['--list']:
        print('\n'.join(TOOLS)); return 0
    if argv[1:]:
        req = {'tool': argv[1], 'args': json.loads(argv[2]) if len(argv) > 2 else {}, 'site': os.environ.get('SNPMAIZE_SITE', '')}
    else:
        req = json.loads(sys.stdin.read() or '{}')
    budget = float(os.environ.get('SNPQ_TIMEOUT') or 0)      # wall-time budget set by mcp.php, from process start
    alarm = budget > 0 and hasattr(signal, 'SIGALRM')        # no SIGALRM on Windows: run without the in-process budget there
    def expire(*_):
        raise QueryError(f'The query took longer than {budget:g} s and was stopped. Ask for a smaller region or fewer lines.', 'timeout')
    try:
        if alarm:
            left = budget - (time.time() - T_START)
            if left <= 0: expire()
            signal.signal(signal.SIGALRM, expire)
            signal.setitimer(signal.ITIMER_REAL, left)
        out = run(req.get('tool'), req.get('args') or {}, req.get('site') or '')
        out['ok'] = True
    except QueryError as e:
        out = {'ok': False, 'error': {'code': e.code, 'message': str(e), **e.extra}}
    finally:
        if alarm: signal.setitimer(signal.ITIMER_REAL, 0)
    sys.stdout.reconfigure(encoding='utf-8')   # mcp.php runs python -I, which ignores PYTHONIOENCODING; Windows would write cp1252
    json.dump(out, sys.stdout, default=jsonable, ensure_ascii=False)
    sys.stdout.write('\n')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
