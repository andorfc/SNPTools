#!/usr/bin/env python3
"""check_downloads.py -- the download folder's budget, shared by processForm.php (VCFs) and tools/snpq.py
(tree matrices), so repeated requests cannot fill the disk.

Runs processForm.php through php_shim.php in a temporary root (its own vcf/ folder, the real stores linked in)
and tools/snpq.py's make_room on the same folder, with small limits:
  - past SNPTOOLS_DOWNLOAD_MAX_FILES, the oldest file sets older than the grace period are removed first, a set
    (VCF + accession list, CSV + PHYLIP) at a time, and the new VCF is written;
  - a folder full of files newer than SNPTOOLS_DOWNLOAD_GRACE_S refuses the query (busy) and writes nothing,
    counting the MCP server's tree matrices as well as VCFs;
  - after a VCF is written the folder is trimmed back under SNPTOOLS_DOWNLOAD_MAX_MB, never taking the new VCF;
  - SNPTOOLS_DOWNLOAD_MIN_FREE_MB above the disk's free space refuses the query;
  - snpq.py's make_room sees the VCFs and refuses a matrix for the same reasons.

    python3 check_downloads.py [site root]
"""
import json, os, shutil, subprocess, sys, tempfile, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, '..', '..'))
PHP = os.environ.get('PHP_BIN') or 'php'
bad = 0


def check(ok, msg):
    global bad
    print(('ok   ' if ok else 'FAIL ') + msg)
    if not ok: bad += 1


def php(root, post, env):
    req = {'method': 'POST', 'get': {}, 'post': post, 'root': root, 'script': 'processForm.php'}
    out = subprocess.run([PHP, os.path.join(HERE, 'php_shim.php')], capture_output=True, text=True,
                         env=dict(os.environ, SNPT_REQ=json.dumps(req), **env))
    try: return json.loads(out.stdout)
    except ValueError: return {'raw': out.stdout[:300], 'stderr': out.stderr[:300]}


def put(vdir, names, age_s, size=10):
    t = time.time() - age_s
    for n in names:
        p = os.path.join(vdir, n)
        with open(p, 'wb') as fh: fh.write(b'x' * size)
        os.utime(p, (t, t))


if not os.path.isfile(os.path.join(ROOT, 'hdf5', 'grin2026', 'zmgrin2026_chr9_impute.h5')):
    print('skip chr9 store not installed: check_downloads not run'); sys.exit(0)

sys.path.insert(0, os.path.join(ROOT, 'tools'))
import snpq                                                          # noqa: E402

win = {'chr': 'chr9', 'start': '13118306', 'end': '13124164', 'dataSet': 'zmgrin2026_imp', 'genotypes': json.dumps(['ZmG_B73', 'ZmG_CML103'])}
tmp = tempfile.mkdtemp(prefix='snpt_dl_')
try:
    for f in ('processForm.php', 'h5_to_vcf.py'):
        shutil.copy(os.path.join(ROOT, f), tmp)
    os.makedirs(os.path.join(tmp, 'hdf5'))
    src, dst = os.path.join(ROOT, 'hdf5', 'grin2026'), os.path.join(tmp, 'hdf5', 'grin2026')
    try:
        os.symlink(src, dst)
    except OSError:                                  # Windows without the symlink privilege: a junction needs none
        subprocess.run(['cmd', '/c', 'mklink', '/J', dst, src], check=True, capture_output=True)
    vdir = os.path.join(tmp, 'vcf'); os.makedirs(vdir)
    lim = {'SNPTOOLS_DOWNLOAD_MAX_FILES': '6', 'SNPTOOLS_DOWNLOAD_GRACE_S': '300'}

    # 1. past the file limit: the oldest sets past the grace period go first; the new VCF is written
    put(vdir, ['snpv_1_a_1_2.vcf.gz', 'snpv_1_a_1_2.vcf.gz.acc.json'], 3600)
    put(vdir, ['snpq_tree_chr9_2_b.csv', 'snpq_tree_chr9_2_b.phy'], 1800)
    put(vdir, ['snpv_3_c_1_2.vcf.gz', 'snpv_3_c_1_2.vcf.gz.acc.json'], 900)
    put(vdir, ['notes.txt'], 3600)
    j = php(tmp, win, lim)
    left = sorted(os.listdir(vdir))
    new = os.path.basename(j.get('outFile', ''))
    check(j.get('status') == 'success' and new in left and 'snpv_1_a_1_2.vcf.gz' not in left and 'snpv_1_a_1_2.vcf.gz.acc.json' not in left
          and 'snpq_tree_chr9_2_b.csv' in left and 'snpv_3_c_1_2.vcf.gz' in left and 'notes.txt' in left,
          f'6-file limit, 6 old files: the oldest set (VCF + accession list) removed, the tree matrix kept, the VCF written: {left}')

    # 2. a folder full of new files (VCFs and tree matrices) refuses the query and writes nothing
    for f in os.listdir(vdir): os.remove(os.path.join(vdir, f))
    put(vdir, ['snpv_4_d_1_2.vcf.gz', 'snpv_4_d_1_2.vcf.gz.acc.json', 'snpv_5_e_1_2.vcf.gz'], 60)
    put(vdir, ['snpq_tree_chr9_6_f.csv', 'snpq_tree_chr9_6_f.phy'], 30)
    before = sorted(os.listdir(vdir))
    j = php(tmp, win, lim)
    check(j.get('status') == 'error' and j.get('busy') is True and 'try again' in j.get('message', '') and sorted(os.listdir(vdir)) == before,
          f"a folder full of files newer than the grace period: busy, nothing removed or written ({j.get('message')})")

    # 3. after the write, back under the size limit without taking the new VCF (even when it alone is over)
    for f in os.listdir(vdir): os.remove(os.path.join(vdir, f))
    put(vdir, ['snpv_7_g_1_2.vcf.gz'], 900, size=200_000)
    j = php(tmp, win, {'SNPTOOLS_DOWNLOAD_MAX_MB': '0.1'})
    left = sorted(os.listdir(vdir))
    new = os.path.basename(j.get('outFile', ''))
    check(j.get('status') == 'success' and left == [new],
          f'0.1 MB limit with a 0.2 MB old VCF: the old one removed after the write, the new one kept: {left}')

    # 4. the disk's free-space floor
    j = php(tmp, win, {'SNPTOOLS_DOWNLOAD_MIN_FREE_MB': str(10 ** 12)})
    check(j.get('status') == 'error' and 'disk space' in j.get('message', '') and sorted(os.listdir(vdir)) == left,
          f"free space under SNPTOOLS_DOWNLOAD_MIN_FREE_MB: refused, nothing written ({j.get('message')})")

    # 5. the MCP side counts the VCFs too: snpq.py make_room on the same folder
    for f in os.listdir(vdir): os.remove(os.path.join(vdir, f))
    put(vdir, ['snpv_8_h_1_2.vcf.gz', 'snpv_8_h_1_2.vcf.gz.acc.json', 'snpv_9_i_1_2.vcf.gz', 'snpv_9_i_1_2.vcf.gz.acc.json'], 60)
    os.environ.update({'SNPTOOLS_DOWNLOAD_MAX_FILES': '5', 'SNPTOOLS_DOWNLOAD_GRACE_S': '300'})
    why = snpq.make_room(vdir, 1000, 2, snpq.download_budget())
    check(why == 'the server is writing many downloads right now' and len(os.listdir(vdir)) == 4,
          f'snpq.py: 4 new VCF files and a 5-file limit leave no room for a matrix: "{why}"')
    os.utime(os.path.join(vdir, 'snpv_8_h_1_2.vcf.gz'), (time.time() - 900,) * 2)
    os.utime(os.path.join(vdir, 'snpv_8_h_1_2.vcf.gz.acc.json'), (time.time() - 900,) * 2)
    why = snpq.make_room(vdir, 1000, 2, snpq.download_budget())
    check(why is None and sorted(os.listdir(vdir)) == ['snpv_9_i_1_2.vcf.gz', 'snpv_9_i_1_2.vcf.gz.acc.json'],
          'snpq.py: once a VCF set is past the grace period it is removed to make room for the matrix')
finally:
    shutil.rmtree(tmp, ignore_errors=True)

print(f'{"FAIL" if bad else "ok"}: check_downloads {bad} failures')
sys.exit(1 if bad else 0)
