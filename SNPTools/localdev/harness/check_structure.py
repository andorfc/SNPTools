#!/usr/bin/env python3
"""check_structure.py -- snpmaize_structure (SNPFold's per-variant readout in the API), in-process.

The IUPred2A, InterProScan-sites and gene-model files are not in the repo, so their loaders are run on small
synthetic files in a temporary root, as SNPFold would read them:
  - IUPred2A: the isoform whose length matches the structure wins over the first one found;
  - InterProScan sites: from results.sites.tsv without the split's manifest, from by_gene/<gene>.tsv with it; the
    isoform whose seq_length matches wins; "null: " is dropped from descriptions;
  - the CDS fallback maps a genomic position to its residue on both strands.
Then one real call on a gene with a local structure model (Zm00001eb404760, chr10), when the store is installed.

    python3 check_structure.py [site root]
"""
import json, os, shutil, sys, tempfile
if hasattr(sys.stdout, "reconfigure"): sys.stdout.reconfigure(encoding="utf-8")   # residue labels such as α-helix on a Windows console

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'tools'))
import snpq                                                          # noqa: E402
bad = 0


def check(ok, msg):
    global bad
    print(('ok   ' if ok else 'FAIL ') + msg)
    if not ok: bad += 1


G, L = 'Zm00001eb999990', 300
tmp = tempfile.mkdtemp(prefix='snpt_struct_')
real_root = snpq.ROOT
try:
    snpq.ROOT = tmp
    d = os.path.join(tmp, snpq.IUPRED_DIR); os.makedirs(d)
    with open(os.path.join(d, f'{G}_P001_iupred2a_results_{snpq.IUPRED_DATE}.txt'), 'w') as fh:
        fh.write('# POS\tRES\tIUPRED2\tANCHOR2\n' + ''.join(f'{i}\tA\t0.9\t0.9\n' for i in range(1, 11)))
    with open(os.path.join(d, f'{G}_P003_iupred2a_results_{snpq.IUPRED_DATE}.txt'), 'w') as fh:
        fh.write('# POS\tRES\tIUPRED2\tANCHOR2\n' + ''.join(f'{i}\tA\t{i / 1000:.4f}\t0.25\n' for i in range(1, L + 1)))
    iup = snpq.load_iupred(G, L)
    check(iup and iup['isoform'] == 'P003' and len(iup['disorder']) == L and iup['disorder'][199] == 0.2 and iup['anchor2'][199] == 0.25,
          f"IUPred2A: the isoform matching the structure length (P003) over the first found (P001): {iup and iup['isoform']}")
    check(snpq.load_iupred(G, 999)['isoform'] == 'P001', 'IUPred2A: no isoform of that length -> the first found')

    row = lambda iso, n, prog, a, b, desc: '\t'.join([f'{G}_{iso}', 'md5', str(n), prog + '-1.0', 'sig' + prog, '1', str(n), 'g', 'K', str(a), str(b), desc]) + '\n'
    os.makedirs(os.path.join(tmp, 'data'), exist_ok=True)
    with open(os.path.join(tmp, 'data', 'results.sites.tsv'), 'w') as fh:
        fh.write(row('P001', L, 'CDD', 198, 202, 'active site') + row('P001', L, 'SFLD', 200, 200, 'null: metal binding')
                 + ''.join(row('P002', 250, 'PIRSR', k, k, 'x') for k in range(1, 6)) + row('P001', L, 'CDD', 1, 1, 'other').replace(G, 'Zm00001eb999991'))
    s = snpq.load_sites(G, L)
    hits = s and s['by_residue'].get(200) or []
    check(s and s['isoform'] == 'P001' and len(s['rows']) == 2 and {h['program'] for h in hits} == {'CDD', 'SFLD'}
          and any(h['description'] == 'metal binding' for h in hits) and 203 not in s['by_residue'],
          f"InterProScan sites from results.sites.tsv: isoform {s and s['isoform']} (length match over more rows), residue 200 hits {[h['program'] for h in hits]}, 'null: ' dropped")
    sd = os.path.join(tmp, 'data', 'sites', 'by_gene'); os.makedirs(sd)
    open(os.path.join(sd, 'MANIFEST.json'), 'w').write('{}')
    open(os.path.join(sd, G + '.tsv'), 'w').write(row('P001', L, 'PIRSR', 10, 12, 'binding'))
    s = snpq.load_sites(G, L)
    check(s and len(s['rows']) == 1 and s['rows'][0]['program'] == 'PIRSR' and snpq.load_sites('Zm00001eb999992', L) is None,
          'InterProScan sites: with the split manifest, the gene\'s own file is read; a gene without a file has none')

    gm = os.path.join(tmp, 'data', 'genemodels', 'by_chr'); os.makedirs(gm)
    json.dump({G: {'strand': '+', 'cds': [[100, 105], [200, 211]]}, 'Zm00001eb999993': {'strand': '-', 'cds': [{'start': 200, 'end': 211}, {'start': 100, 'end': 105}]}},
              open(os.path.join(gm, 'chr10.json'), 'w'))
    mp, mm = snpq.gene_model('chr10', G), snpq.gene_model('chr10', 'Zm00001eb999993')
    check(snpq.genomic_to_residue(202, mp) == 3 and snpq.genomic_to_residue(100, mp) == 1 and snpq.genomic_to_residue(150, mp) is None
          and snpq.genomic_to_residue(202, mm) == 4 and snpq.genomic_to_residue(105, mm) == 5,
          'CDS fallback: genomic position -> residue on + and - strands, none outside the CDS')
finally:
    snpq.ROOT = real_root
    shutil.rmtree(tmp, ignore_errors=True)

if os.path.isfile(os.path.join(ROOT, 'hdf5', 'grin2026', 'zmgrin2026_chr10_impute.h5')) and snpq.load_structure('Zm00001eb404760'):
    d = snpq.run('snpmaize_structure', {'gene': 'Zm00001eb404760', 'qc': 'all', 'limit': 500})
    v = next((x for x in d['variants'] if x['residue'] == 200), {})
    check(d['structure']['model'] == 'AlphaFold2' and d['structure']['length'] == 528 and d['matched'] == len(d['variants']) > 0
          and v.get('variant') == 'p.S200L' and v.get('plddt') == 95.24 and v.get('secondary_structure') == 'α-helix' and v['domain']['name'] == 'p450'
          and v['readout'] == 'Likely tolerated: well-structured α-helix in the p450 domain.' and d['links']['snpfold'].endswith('#snpfold/Zm00001eb404760'),
          f"Zm00001eb404760 (AlphaFold2, 528 aa): {d['matched']} coding variants; S200L in p450, pLDDT 95.24, α-helix, '{v.get('readout')}'")
    u = snpq.run('snpmaize_structure', {'gene': 'Zm00001eb404760', 'residue': 200, 'tracks': True})
    check(u['matched'] == 1 and len(u['tracks']['plddt']) == 528 and len(u['tracks']['secondary_structure']) == 528 and u['hidden_by_site_qc'],
          f"residue filter and tracks: {u['matched']} variant at residue 200, 528-residue pLDDT and structure tracks; flagged sites counted ({u['hidden_by_site_qc']})")
    try:
        snpq.run('snpmaize_structure', {'gene': 'Zm00001eb404760', 'model': 'boltz'}); check(False, 'a model with no file: not_found')
    except snpq.QueryError as e:
        check(e.code == 'not_found', f'a model with no file for the gene (Boltz2): not_found')
else:
    print('skip chr10 store or local structure not installed: real snpmaize_structure call not checked')

print(f'{"FAIL" if bad else "ok"}: check_structure {bad} failures')
sys.exit(1 if bad else 0)
