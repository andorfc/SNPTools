#!/usr/bin/env python3
"""
build_grin_gwas.py -- prepare the GRIN-descriptor GWAS (Maize SNPToolBox's own fastGWA-GLMM runs on the
MAP and WiDiv lines of the GRIN-linked 2026 release) for GWAS Explorer.

Input: the final run's FDR export (fdr_export.R), one gzipped CSV per panel x trait,
  <results>/fastgwa_final_<Ames282|WiDiv>/<COB_RED|KERNEL_YELLOW>_logP3.csv.gz
with every GCTA .fastGWA column (CHR SNP POS A1 A2 N AF1 T SE_T P_noSPA BETA SE P CONVERGE) plus neglog10P and
P_FDR (Benjamini-Hochberg over ALL tested markers, not just the rows kept), filtered to P < 0.001.
P is fastGWA-GLMM's saddlepoint-corrected p value; it is the p used here and for the FDR.
Optional: --phenotypes <color_phenotypes_by_vcf_sample.tsv>, the per-line table the GWAS phenotypes were made
from (fastgwa_inputs.R), to record which lines were cases and controls in each GWAS.

Output (data/gwas/):
  grin2026_fastgwa_<panel>_<trait>.csv   Chr,SNP,bp,A1,A2,Freq,b,se,p_SPA,N,q
      the first nine columns sit where GWAS Explorer's format has them (Freq = AF1, frequency of A1; b = BETA,
      A1's effect for the 0/1 trait), but the ninth is p_SPA, not p: fastGWA-GLMM's saddlepoint-corrected P,
      named apart from the unadjusted p of the other studies. The explorer and snpq.py take the ninth column's
      name from the header. N (lines with a genotype call and phenotype at the marker) and q (the BH-adjusted
      p_SPA) are extra columns.
  grin2026_fastgwa.samples.json          {gwas id: {cases: [sample ids], controls: [...]}} (with --phenotypes)
  manifest entries for the four GWAS: merged into manifest.json with --merge (replacing what an earlier run
      added, by id prefix "grin2026_"); otherwise written to --entries-out for review.

Thresholds: Bonferroni = alpha / markers tested, SimpleM = alpha / Meff, FDR(alpha) = the largest P whose
BH q <= alpha (q is monotone in P, so "P <= that value" and "q <= alpha" pick the same markers).
"""
import argparse, csv, gzip, hashlib, json, os, re, sys

PANELS = {  # dir name in the results -> what users see (never "Ames282"), totals from the run
    'Ames282': {'label': 'MAP', 'markers': 13378663, 'meff': 332333},
    'WiDiv':   {'label': 'WiDiv', 'markers': 12086941, 'meff': 783953},
}
TRAITS = {
    'KERNEL_YELLOW': {
        'trait': 'Kernel Color', 'measure': 'Yellow vs. white (binary)', 'descriptor': 'KERNEL-COLOR',
        'case': 'yellow or orange-red', 'control': 'white',
        'cases': ('YELLOW', 'ORANGE-RED'), 'controls': ('WHITE',), 'column': 'KERNEL-COLOR'},
    'COB_RED': {
        'trait': 'Cob Color', 'measure': 'Red vs. white (binary)', 'descriptor': 'COB-COLOR',
        'case': 'red', 'control': 'white',
        'cases': ('RED',), 'controls': ('WHITE',), 'column': 'COB-COLOR'},
}
ID_PREFIX = 'grin2026_'
ALPHA = 0.05


def g(x, digits):
    v = float(x)
    return '%.*g' % (digits, v)


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''): h.update(chunk)
    return h.hexdigest()


def fdr_threshold(rows, alpha):
    """Largest P with q <= alpha among the kept rows (None if no marker reaches it). clamped=True when the
    cut-off would reach past the file's P < 0.001 floor, i.e. markers that were not exported would also pass."""
    ok = [r['p'] for r in rows if r['q'] <= alpha]
    if not ok: return None, False
    max_q = max(r['q'] for r in rows)
    return max(ok), alpha >= max_q


def convert(src, dst):
    rows = []
    with gzip.open(src, 'rt', newline='') as fi, open(dst, 'w', newline='') as fo:
        rd = csv.DictReader(fi)
        fo.write('Chr,SNP,bp,A1,A2,Freq,b,se,p_SPA,N,q\n')
        last = (0, 0)
        for r in rd:
            if r['CONVERGE'] not in ('1', 'TRUE', 'True'): continue
            key = (int(r['CHR']), int(r['POS']))
            if key < last: sys.exit('%s: not sorted by chromosome and position at %s' % (src, r['SNP']))
            last = key
            p, q = float(r['P']), float(r['P_FDR'])
            fo.write(','.join([r['CHR'], r['SNP'], r['POS'], r['A1'], r['A2'], g(r['AF1'], 4), g(r['BETA'], 5),
                               g(r['SE'], 5), g(r['P'], 6), r['N'], g(r['P_FDR'], 4)]) + '\n')
            rows.append({'p': p, 'q': q})
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--results', required=True, help='folder holding fastgwa_final_Ames282/ and fastgwa_final_WiDiv/')
    ap.add_argument('--phenotypes', help='color_phenotypes_by_vcf_sample.tsv (records each GWAS\'s case/control lines)')
    ap.add_argument('--out', default=os.path.join(os.path.dirname(__file__), '..', 'data', 'gwas'))
    ap.add_argument('--merge', action='store_true', help='merge the entries into <out>/manifest.json')
    ap.add_argument('--entries-out', help='write the manifest entries here (default: <out>/grin2026_entries.draft.json)')
    a = ap.parse_args()

    pheno = None
    if a.phenotypes:
        with open(a.phenotypes, newline='', encoding='utf-8') as fh:
            pheno = list(csv.DictReader(fh, delimiter='\t'))

    entries, samples, report = [], {}, []
    for pdir, P in PANELS.items():
        for tkey, T in TRAITS.items():
            src = os.path.join(a.results, 'fastgwa_final_' + pdir, tkey + '_logP3.csv.gz')
            gid = ID_PREFIX + P['label'].lower() + '_' + tkey.lower()
            fname = 'grin2026_fastgwa_%s_%s.csv' % (P['label'], tkey)
            rows = convert(src, os.path.join(a.out, fname))

            n_case = n_ctrl = None; excluded = {}
            if pheno is not None:
                inpan = [r for r in pheno if r['pop_' + pdir].strip().upper() == 'TRUE']
                cases = sorted(r['sample'] for r in inpan if r[T['column']] in T['cases'])
                ctrls = sorted(r['sample'] for r in inpan if r[T['column']] in T['controls'])
                samples[gid] = {'cases': cases, 'controls': ctrls}
                n_case, n_ctrl = len(cases), len(ctrls)
                for r in inpan:   # the panel's lines the GWAS left out, by descriptor value
                    v = r[T['column']].strip() or 'not scored'
                    if v not in T['cases'] + T['controls']: excluded[v] = excluded.get(v, 0) + 1

            bonf = ALPHA / P['markers']; simplem = ALPHA / P['meff']
            fdr05, fdr05_clamped = fdr_threshold(rows, 0.05)
            fdr10, _ = fdr_threshold(rows, 0.10)
            cnt = lambda thr: sum(1 for r in rows if thr is not None and r['p'] <= thr)
            e = {
                'id': gid,
                'trait': T['trait'],
                'traitCategory': 'Ear & Kernel Color',
                'measure': T['measure'],
                'file': fname,
                'population': P['label'],
                'publication': 'GRIN traits',          # shown as the Source; no publication yet
                'source': 'grin',
                'traitType': 'binary',
                'grinDescriptor': T['descriptor'],
                'caseLabel': T['case'], 'controlLabel': T['control'],
                'nCases': n_case, 'nControls': n_ctrl,
                'excludedValues': dict(sorted(excluded.items(), key=lambda kv: -kv[1])) if pheno is not None else None,
                'samplesFile': 'grin2026_fastgwa.samples.json' if pheno is not None else None,
                'threshP': simplem,                    # no published threshold: the default is SimpleM, alpha 0.05
                'thresholdMethod': 'SimpleM',
                'thresholdAlpha': ALPHA,
                'thresholdPublished': False,
                'totalMarkers': P['markers'],
                'effectiveMarkers': P['meff'],
                'pColumn': 'p_SPA',
                'fdrColumn': 'q',
                'gwasMethod': 'MLM (GCTA --fastGWA-mlm-binary)',
                'sourceFile': os.path.basename(os.path.dirname(src)) + '/' + os.path.basename(src),
                'sourceSha256': sha256(src),
            }
            entries.append({k: v for k, v in e.items() if v is not None})
            report.append((P['label'], tkey, len(rows), n_case, n_ctrl, bonf, cnt(bonf), simplem, cnt(simplem),
                           fdr05, cnt(fdr05), fdr05_clamped, fdr10, cnt(fdr10)))

    if samples:
        with open(os.path.join(a.out, 'grin2026_fastgwa.samples.json'), 'w', encoding='utf-8') as fh:
            json.dump(samples, fh, indent=1)
            fh.write('\n')

    if a.merge:
        mpath = os.path.join(a.out, 'manifest.json')
        with open(mpath, encoding='utf-8') as fh: man = json.load(fh)
        man = [e for e in man if not e['id'].startswith(ID_PREFIX)] + entries
        text = json.dumps(man, indent=2, ensure_ascii=False)
        text = re.sub(r'(\d)e([+-])0(\d)\b', r'\1e\2\3', text)   # 4.750729e-7, as manifest.json writes exponents
        with open(mpath, 'w', encoding='utf-8') as fh:
            fh.write(text + '\n')
    else:
        epath = a.entries_out or os.path.join(a.out, 'grin2026_entries.draft.json')
        with open(epath, 'w', encoding='utf-8') as fh:
            json.dump(entries, fh, indent=2, ensure_ascii=False); fh.write('\n')

    fmt = lambda v: '-' if v is None else '%.3g' % v
    print('panel  trait          rows   case/ctrl  Bonf p (n)        SimpleM p (n)     FDR.05 p (n)       FDR.10 p (n)')
    for r in report:
        print('%-6s %-14s %6d  %4s/%-4s  %-9s (%5d)  %-9s (%5d)  %-9s (%5d)%s  %-9s (%5d)' % (
            r[0], r[1], r[2], r[3], r[4], fmt(r[5]), r[6], fmt(r[7]), r[8], fmt(r[9]), r[10], '*' if r[11] else ' ', fmt(r[12]), r[13]))


if __name__ == '__main__':
    main()
