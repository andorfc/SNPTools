# Running the maize SNPToolBox instance locally (Accession Explorer + SNPGeo port)

Tree: `~/Documents/code/SNPTools_maize_port` (the branch `maize-grin-2026` on github andorfc/SNPTools =
`main` @ `4bf370d8` + the patches in `patches/`, applied in order). Dataset with metadata and a local
test store: **MaizeGDB GRIN-linked 2026 · Imputed (Grzybowski 2023 sites)** (`zmgrin2026_imp`,
933 lines, release v1.4 = 926 imputed + 7 separately called, incl. NAM founder CML103) -- since
patch 0029 the only dataset offered (initial release; the MaizeGDB 2026 sets are commented out in
`js/data.js` with everything that serves them left in place). The server is a PHP built-in web server bound to 127.0.0.1 only; no admin rights needed.

## 1. One-time environment (no admin rights)

Either reuse the environment built for this port:

    ENV=~/.claude-science/conda/envs/snptools-local
    export PHP_BIN=$ENV/bin/php PYTHON_PATH=$ENV/bin/python PATH=$ENV/bin:$PATH

or create your own with any conda/mamba:

    conda create -y -n snptools-local -c conda-forge python=3.12 php nodejs h5py numpy
    conda activate snptools-local
    export PHP_BIN=$(which php) PYTHON_PATH=$(which python)

Versions used here: PHP 8.5.9 (CLI built-in server), Python 3.12 + h5py + numpy, Node 24 (tests only).

## 2. Variant stores

**All ten chromosomes (release v1.4.3 builds, installed 2026-10-07).**
`hdf5/grin2026/zmgrin2026_chr{1..10}_impute.h5` are the full builds of the v1.4.3 annotation update
(the lines, sites and genotypes of release v1.4, unchanged, and every INFO field of v1.4.2
byte-identical): 46,054,265 sites x 933 samples in all
(chr1 6,706,560; chr2 5,179,690; chr3
5,192,152; chr4 5,793,751; chr5 4,774,127; chr6 3,625,217; chr7 3,893,628; chr8 3,886,650; chr9
3,589,160; chr10 3,413,330), 1.5-3.0 GB each, with INFO for SnpEff fields, MAF, MAXR2,
PlantCAD1, PlantCAD2 (masked, 512 bp), the PlantCAD2 one-pass score (`plantcad2_onepass_score`, new in
v1.4.3: the unmasked base scored with 8,192-bp windows; the score the PlantCAD2 columns show) and Evo2,
rounded to 0.1 (every SNP: 43,296,332 sites), ESM1/2/3 and ESM-C, and
the site-QC fields NHET, NHOM and SITEQC on every row, on every chromosome. Every region
works. They are the Ceres builds of
`/90daydata/maizegdb/carson/grz2023/snptools_build_v1.4.3/chr<N>/`, each md5 as in its
`logs/MD5SUMS.txt`: chr1 df3c30eaac930c0bce1c3eacb155c6cd, chr2 5481fc9a3850dd8403ad309e9cc1e1a8, chr3
15dbe4e3734cb1b40b8004e10dcc1ec9, chr4 93cbf90c9d5725257e2f1ffe143792a4, chr5 2f3464c2a67d89d7b3926484c9d20440,
chr6 b540d08fedd48a36b54e9b0982b349e7, chr7 8ed472bdba5e11cf1922d54e78356526, chr8
9d6ba7d60cf12944f7b0ff7c595f4fc0, chr9 b4b4eace708c62910ffc7b65e33df3c1, chr10 670086e9233afc9d23ff334ddef3917a.
Their sizes changed, so the site-QC sidecars were rebuilt (`tools/build_site_qc.py --jobs 1`;
`make site-qc-check` 10 of 10, class totals as in v1.4.2). They replaced the release v1.4.2 builds
installed 2026-10-04 (no one-pass score; chr2 md5 cca26c2cc96bfc90e0c4ecf05d21deb0), which had
replaced the release v1.4 builds installed by 2026-10-02, in which Evo2 covered the SNPs within 1 kb
of a gene and INFO had no site-QC fields (chr2: `grz2023/snptools_build/chr2/`, md5
9b8a52df8d08df7a875f3c84f4bf7d3b). The
earlier test stores are kept beside them as
`zmgrin2026_<chr>_impute.testregions.h5` (chr2's as `.demo.h5`); the app does not read them.

**High Quality set (`zmgrin2026_hq`).** Its stores are `hdf5/grin2026/zmgrin2026_chr{1..10}_HQ.h5`:
the Ceres builds of `/90daydata/maizegdb/carson/grz2023/release_v1.4.3_HQ/hdf5/` (2026-10-17), 27,787,101
sites in all (chr1 4,134,314; chr2 3,177,718; chr3 3,118,577; chr4 3,446,252; chr5 2,809,932; chr6
2,201,885; chr7 2,344,946; chr8 2,291,274; chr9 2,173,856; chr10 2,088,347), 0.95-1.9 GB each, 12.9 GB
for the ten; md5s in that folder's `logs/chr<N>/MD5SUMS.txt`. Their site-QC sidecars
(`zmgrin2026_chr<N>_HQ.siteqc.h5`, 112.5 MB) are installed here; the stores themselves did not fit on
this Mac. **Local test stores in their place** (2026-10-17): `make local-hq-store` (that is,
`localdev/build_hq_test_store.sh`) cuts 500-kb windows around the example genes, the SNPVersity
default window and the SNPCurate genes from the HQ release VCFs on Ceres (`bcftools view -r`, over
ssh) and stores them with `tools/vcf_to_h5.py`: 162,764 sites, about 100 MB. Checked against the full
Imputed stores over the same windows: the HQ rows are exactly the Imputed rows the rule keeps, with
identical genotypes and INFO equal by value (bcftools writes `0` where the Imputed stores, built from
the annotator's own output, read `0.0000`). Outside the windows an HQ query returns "No variants".
The sidecars describe the full stores, so `h5_to_vcf.py` prints a "does not match its store" Note and
reads NHET, NHOM and SITEQC from each row's INFO, which the HQ stores carry; with the full stores
installed the Note goes away. The script never replaces a store larger than 50 MB, so the full
stores can be copied over the test ones. `make site-qc-hq` rebuilds the HQ sidecars and
`data/qc/zmgrin2026_HQ.*` + `js/zmgrinHQ.lineqc.js` from the full HQ stores (the installed files were
built that way on Ceres with this `tools/build_site_qc.py`, md5 787fb0cc40ef400346f6fbc82436aad8).

**Without the full stores**, `make local-store PYTHON_PATH=$PYTHON_PATH` builds small test stores
from `localdev/fixtures/zmgrin2026_v1.4_chr*_testregions.vcf.gz` (3,495 sites x 933 samples in the
windows of `fixtures/README.md`; ZmG_CML103 is the last column). It skips any store larger than
50 MB (`FORCE=1` replaces it with the test cut). Queries outside the fixture windows then return
"No variants", and the score columns other than ESM1-3 are empty.

Measured through processForm.php -> h5_to_vcf.py (PHP CLI, this Mac), on the full chr2 store:
gene Zm00001eb067740 (127 variants) 0.26 s for 26 NAM lines / 0.49 s for all 933; chr2:4-5 Mb
(16,583 variants) 0.43 s / 2.6 s including the browser-side parse (0.33 s / 0.85 s in PHP + Python);
the first query after installing the file is slower (0.41 s / 0.71 s for the gene) while the OS
cache warms.

**Site QC sidecars.** `make site-qc` writes `zmgrin2026_<chr>_impute.siteqc.h5` beside each store
(per site: heterozygous, homozygous-alternate and missing calls over all 933 lines; 179 MB for the
ten), then `data/qc/zmgrin2026.siteqc.summary.json`, `data/qc/zmgrin2026.lineqc.tsv` and
`js/zmgrin.lineqc.js`. It reads every sample column twice and never writes to a store: about 1.5
minutes with the default `JOBS=4` on this Mac. `make site-qc-check` verifies each sidecar against its
store (site count, store size in bytes, positions). A rebuilt or replaced store invalidates its
sidecar: run `make site-qc` again. `make local-store` builds the sidecar of each test store it writes.
With the sidecars in place every VCF the app builds ends each INFO with `NHET`, `NHOM` (carriers among
all 933 lines, whatever lines were selected) and `SITEQC`; the pages do not show them yet. Start the
server with `SNPTOOLS_SITEQC=0 make start` to build VCFs without them, exactly as before. Cost,
measured on this Mac for all 933 lines: a gene (su1, 208 sites) 0.45 s either way, chr10:96-97 Mb
0.81 -> 0.82 s, peak footprint 0.33 GB; a whole chromosome for five lines 13.8 -> 15.3 s.
The v1.4.2 and v1.4.3 stores carry the three fields in their own INFO: `h5_to_vcf.py` writes those rows as
stored, the sidecar adds nothing to them (`make curate` and the summary still read it), and
`SNPTOOLS_SITEQC=0` takes the stored fields out of every row and their three `##INFO` lines out of
the header (all of chr10 for five lines: 15.9 s as stored, 17.4 s with the switch).

**Genome-wide IBS for SNPCompare / SNPTree (GRIN-linked set).** Copy the Ceres matrices to
`distance/zmgrin2026/` (similarity.csv, missing_pct.csv, similarity_snp.csv, missing_pct_snp.csv,
ids.txt, tree_nj.nwk, tree_upgma.nwk; allele_distance.csv / co_called_sites.csv may sit there too).
They are data, not part of the patches. MaizeGDB 2026 keeps its files directly in `distance/`.

## 3. Start / stop

    cd ~/Documents/code/SNPTools_maize_port/SNPTools
    make start PHP_BIN=$PHP_BIN PYTHON_PATH=$PYTHON_PATH      # = localdev/start.sh
    open http://127.0.0.1:8877/index.html
    ...
    make stop                                                 # = localdev/stop.sh

`PORT=8899 make start` changes the port (8765 is used by Claude Science). Log: `localdev/server.log`; PID: `localdev/server.pid`.
If `stop` reports no PID but the port is busy: `lsof -iTCP:8877 -sTCP:LISTEN` and `kill <pid>`.
The page loads d3 v5 and fonts from public CDNs, so the browser needs internet access.

## 4. What to try

1. **Accession Explorer** (sidebar, "Visualization & Search"): click the *MaizeGDB GRIN-linked 2026* pill.
   Lines are grouped by panel (NAM 26, MAP 254, WiDiv 623, Other GRIN 30). Try
   Subpopulation = SS, In MAP = yes, Kernel type = Dent (14 lines), then search `iowa` (6).
   Under *GRIN trait ranges* pick *1000 Kernel Weight*, min 250, max 300, Add (299 lines).
   Within a filter section, ticked values combine with OR (SS and NSS: 182 + 117 = 299 lines);
   sections combine with AND. Each section is counted under the other sections' filters, so its
   other values stay listed with +n (patch 0035); before, ticking one value hid the rest.
   The same selector opens from SNPVersity (prototype, patch 0032): step 3 shows the selection
   (count, panel bar, subpopulation mix, chips), quick picks (NAM founders + B73 26, MAP 280,
   WiDiv 831, Other GRIN 30 -- panel membership, so a line can be in several -- random 2-25 %, All),
   each with Undo, and the paste/upload box (now also GRIN accessions such as `PI 550473` and line
   names). *Browse & filter lines…* opens Accession Explorer as a drawer on a draft of the selection; the
   footer shows +added / -removed against SNPVersity, *Apply to SNPVersity* writes it back (Undo
   offered), Cancel / Escape / the backdrop drop it. The drawer keeps its own filters between
   openings and leaves the Accession Explorer page's selection and filters alone.
   The top bar's **selection chip** (list icon + count, patch 0033) shows SNPVersity's selection in
   every tool and opens the same drawer; outside SNPVersity, Apply sets the selection SNPVersity
   queries next and a toast offers Undo / Open SNPVersity. On a 375 px screen the top bar now fits
   (16 px gutters; "Maize SNPToolBox ›" and the button labels drop to icons below 560 px).
   *Send N lines to SNPVersity…* opens a dialog like GWAS Explorer's: *replace* the accessions
   selected in SNPVersity (pre-ticked) or *keep them and add* (it says how many lines are new).
   Accession Explorer starts with nothing selected and keeps its own selection between visits.
2. **SNPGeo** ("Explore & Analyze"): pick the GRIN-linked dataset card; the gene box is
   pre-filled with `Zm00001eb374090` (chr9:12,838,008-12,843,999; 164 variants x 933 lines).
   Switch *North America (states / provinces)* / *World*, and the colour modes
   (Reference ↔ Alternative = carriers among called, the default since patch 0036; variant
   frequency = carrier fraction; alternative allele frequency). The Overview takes about a third
   of the row (300-480 px); the variant table has PlantCAD1 | PlantCAD2 | Evo2 | ESM1-3 | ESM-C
   (filled wherever the store has a score). Click a country
   for the state table and carrier list; arrow keys step through variants; PNG/SVG export.
   Other genes in the test store: Zm00001eb374230, Zm00001eb067740, Zm00001eb056510,
   Zm00001eb233650, Zm00001eb313510, Zm00001eb404740, Zm00001eb404760.
3. **SNPVersity -> SNPGeo**: choose the GRIN-linked dataset, region chr10:9,788,000-9,826,500,
   the default NAM selection, *Run*; then *Send to SNPGeo*. SNPGeo re-queries the region for
   all 933 lines (1,297 variants).

4. **GWAS Explorer -> SNPVersity with the GRIN-linked set** (NAM GWAS, Tibbs-Cortes et al. 2024):
   - *GWAS Explorer* (sidebar) -> trait dropdown -> **Tassel Branch Number** -> chip
     **Tassel Branch Number - Trait** (NAM · Tibbs-Cortes et al. 2024).
   - Type `chr2:4491424..4499434` in *Jump to SNP or region…* and press Enter; click
     **Select region** and drag across the visible window (the view is padded by ~8 %, so the
     panel shows roughly Chr2:4.490–4.500 Mb; the headless test selects exactly
     4,491,424–4,499,434: 85 SNPs, 11 above the threshold, lead S2_4498985, p = 3.6e-14).
   - **Send to SNPVersity →**. *Send this genomic region* and **Send accessions — replace ...** are
     pre-ticked. Each entry of **VCF set in SNPVersity** shows how many of the 26 NAM lines
     (B73 + 25 founders) it contains, and the text under the checkboxes names the missing ones:
     - (while MaizeGDB 2026 was offered: *High Quality* / *High Coverage*: "24 of 26 ... → 81
       samples (all runs); B73 = 4 samples" and "Not available in this set: CML52, NC358";)
     - *MaizeGDB GRIN-linked 2026 · Imputed (Grzybowski 2023 sites) (zmgrin2026_imp)*:
       "26 of 26 ... → 26 samples (ZmG_*); B73 = 1 sample", with no "Not available" line (release
       v1.4 adds ZmG_CML103; before v1.4 this set reported CML103 as not available).
     Choose the GRIN-linked set -> **Send**.
   - SNPVersity opens on the GRIN-linked set with chr2:4,491,424-4,499,434 and the 26 ZmG_* NAM
     lines (banner: "26 of 26 NAM lines incl. B73 (26 samples ...)"). **Build VCF & view** -> 249 variants.
   - **Send to SNPGeo** (re-queries all 933 lines) -> click the row `4494625 ...` (a GWAS SNP with
     p = 6.6e-9 that is also a release site) to map it.
   (Before patch 0029:) with *MaizeGDB 2026 · High Quality* SNPVersity received 81 accessions = all runs of the 24 NAM
   lines in that catalogue, including the 4 B73 reference runs (there is no local HDF5 for it, so
   the query itself fails locally). Note: SNPVersity's own default selection on page load is 23
   accessions (one run per tagged NAM founder, no B73); that is what remains if the accession
   checkbox is unticked.

With the full stores every region of every chromosome answers. The two `mgdb2026_*` datasets
(commented out) have no HDF5 locally.

**Sites with several consequences (patch 0029).** SnpEff writes one consequence per gene: 1,464 of
the 3,744 GRIN-linked fixture sites list more than one (`GENEMODEL=Zm00001eb374100,Zm00001eb374090;
TYPE=downstream_gene_variant,intron_variant`). SNPVersity and SNPImpact show the first (most
severe) entry, and SNPVersity's Gene model column marks the rest with "+N" (hover). SNPFunction,
SNPFold and SNPGeo's gene search read the gene's own entry (`Data.rowForGene`); they had kept only
sites whose FIRST gene was theirs: Zm00001eb374230 kept 24 of its 63 sites (11 of 25 missense),
Zm00001eb374090 99 of 164, Zm00001eb404750 2 of 18. Try SNPFunction on `Zm00001eb374230`. A site
carries ONE ESM score, computed for the first missense entry of TYPE (`tools/annotate_release_info.py`),
so a gene whose substitution is not that entry shows no ESM there (13 of Zm00001eb374230's 25
missense sites) rather than its neighbour's score.

**SNPVersity annotation columns (GRIN-linked set).** 11 columns (Gene model ... ESM3): MQ and COMP
are left out for this set (patch 0030; status 'hidden' in `Data.annotationFields`), because the
Grzybowski et al. 2023 call set records no per-site MQ or coverage. Filled: Gene model, Effect, SNPEff
Impact (SnpEff 5.2a fields of the MaizeGDB Schnable scored VCFs), MAF (from the 933 release
genotypes), ESM1/ESM2/ESM3 (missense sites only; ESM2 = store ESM-2 650M, `esm2_store_score`).
Evo2 (INFO `evo2_score`: every SNP in the v1.4.2 stores; the SNPs within 1 kb of a gene before
them) and ESM-C (`ESMC_score`: missense) are
columns after PlantCAD2 and ESM3 (patch 0033), filled on every chromosome (chr2 GWAS window:
158 and 10 of 249 sites; Evo2 on 120 before v1.4.2). The PlantCAD2 column shows the one-pass score
(`plantcad2_onepass_score`, release v1.4.3; patch 0064) in every tool, coloured like the 512-bp score
at the same percentile; the 512-bp `plantcad2_score` stays in the VCF and the CSV/TSV exports. SNPImpact, SNPFunction (catalog, burden means, CSV), SNPFold and SNPGeo always show
them beside PlantCAD and ESM (patches 0036-0037), empty where the store has no score
(Zm00001eb067740: Evo2 on 92 sites, ESM-C on 10).
Domain is the Pfam block covering the site in `data/domains/by_chr/<chr>.json` (canonical proteins'
domains mapped to the genome); "—" is the usual answer, since the blocks cover 0.8-1.0% of each
chromosome (46,930 of chr2's 5,179,690 sites fall in one). On the fixture sites the lookup agrees
with the protein-coordinate domains (`domains.by_gene.json`) on 232 of 237 coding sites; the other 5
lie 1-4 residues from a domain edge (residue numbering of another isoform, or the edge codon).
maxR² (highest PLINK 1.9 r² with any variant 400-5,000 bp away, from the 933 release genotypes, no
filtering; blank = no partner variant in range or monomorphic), PlantCAD1/PlantCAD2 and Evo2 (SNPs;
indels read N/A) are filled on every chromosome (chr2 GWAS window: maxR² on 233 of 249 sites);
PlantCAD and Evo2 are rounded to 0.1 like the ESM scores. Since patch 0040 no column of this set is
'pending' (`Data.annotationFields`); the pending mechanism stays for a set whose scores arrive
chromosome by chromosome (a dashed header and a note above the table).

5. **SNPCompare genome-wide (GRIN-linked set)**: open *SNPCompare*, choose **Dataset = MaizeGDB
   GRIN-linked 2026** (or arrive from SNPVersity with that set), focal `ZmG_B73`, scope
   **Genome-wide** -> **Table**: 933 lines; nearest ZmG_DJ7 (0.99823), ZmG_F42 (0.99575).
   *Genome-wide sites* switches between all 46,054,265 sites and SNPs only. `ZmG_MO17` -> nearest
   ZmG_SEAGULLSEVENTEEN (0.95391). Without `distance/zmgrin2026/` the scope stays disabled with a note.
6. **SNPTree**: with the GRIN-linked set, a *Genome-wide tree* card offers the precomputed
   Neighbour-Joining and UPGMA trees (933 tips) as Newick downloads; region trees are unchanged.
7. **SNPFunction Gene Ontology & pathways** (needs internet): pick the GRIN-linked dataset and
   analyze `Zm00001eb056510` (adh1). The *Gene Ontology & pathways* card is MaizeGDB's own view,
   read live from `https://beta.maizegdb.org/api/v1/records/gene/<id>?fields=function` (CORS
   open, ~0.4 s): 10 GO terms, 11 of 94 plant-slim categories lit, the ancestry graph per aspect;
   *Pathways* shows 6 E2P2 pathways (adh1's step in gold) and 4 KEGG maps. Set
   `window.SNPTOOLS_MAIZEGDB_BASE` before `js/snpfunction-ontology.js` loads to read another
   MaizeGDB host. Offline, or if MaizeGDB fails, the card says so and the old GO/KEGG lists from
   `data/function/annotations/` are shown instead.
8. **Site QC** (from the fields in the v1.4.2 and later stores' own INFO; a store without them needs its
   sidecar, `make site-qc`): in SNPVersity query su1, `Zm00001eb174590`
   (chr4:43,430,007-43,438,753), with the NAM lines. The *Site QC* column follows MAF; the line under
   the filters reads "14 flagged, 104 with no carrier in this release, of 208 sites", and the *Site
   QC* filter leaves 90 rows (hide flagged and no-carrier) or 84 (passing only). *Send to SNPImpact*:
   90 rows, "14 flagged and 104 no-carrier variants hidden. Show all." In SNPFunction, su1 lists only
   K662E (het elevated), with G627W under *Flagged calls* and V17M under *No carrier in this
   release*, and "104 of 208 sites vary among the 933 lines". `Zm00001eb116160` (ZmWAK) shows the
   banner (12 of 20 protein-changing sites with a carrier are flagged), 0 knockout lines and "25 more
   lines only in flagged calls". SNPFold on `Zm00001eb406050` shows "8 of 10 coding variants" with
   *Usable alleles only*. SNPTree on chr6:91,593,082-91,793,082 for the NAM lines uses 2,705 of 5,919
   sites; *Sites: All* uses every site. `SNPTOOLS_SITEQC=0 make start` brings back the pages as they
   were (SNPFunction and SNPFold still class sites from SNPFunction's own carrier counts).
9. **Sample heterozygosity** (`js/zmgrin.lineqc.js`): Accession Explorer's last filter section, *Sample
   heterozygosity*, lists Inbred 887, Elevated heterozygosity 26, Heterozygous sample 20. Tick
   *Heterozygous sample*, select visible and send them to SNPVersity: the 20 lines carry a "het" marker
   in the selection chips and the table header (ZmG_CH9: heterozygous at 27.1% of clean sites). The
   CSV and JSON exports add `sampleQC` and `hetShare`. SNPFunction marks them in the carrier chips.
10. **SNPCurate** ("Explore & Analyze"): 76 published variants of 17 genes, gold 4 / silver 17 / white 55. Open
   *tga1* (SC0001): homozygous in 7 of 7 *Z. parviglumis* lines and no other, priority LOW (composite
   +1.22 z, 4 of 4 scores, 94th percentile of the release's missense sites). *Carriers in SNPVersity* selects those 7 lines on the tga1 interval, *Gene in SNPFunction*
   opens Zm00001eb175150, *Send to SNPGeo* shows the site for all 933 lines in SNPGeo. *p1* (SC0019) shows
   pericarp color by genotype from the GRIN descriptor. A white entry such as *su1* W578R (SC0010) says
   why the release cannot show it. Rebuild with `make curate` after editing
   `data/curate/snpcurate.source.json`. The marks also appear in the other tools: SNPVersity on the
   tga1 interval (chr4:46,647,932-46,652,896) shows the gold ★ beside 46,648,374 and "Curated alleles in
   this interval"; SNPFunction for su1 lists F163L (★ silver) and W578R (○, not a site in this release) above the
   allele table, and for DGAT1-2 the Phe469 insertion (★) that the list does not rank; SNPImpact keeps a
   curated allele whatever the Site QC and score filters say.

**Server limits and VCF clean-up (patch 0038).** `h5_to_vcf.py` refuses a request of more than
`SNPTOOLS_MAX_CELLS` genotype cells (variants x accessions, default 2e9: about 100 Mb for all 933
GRIN-linked lines) before writing anything; SNPVersity's run bar warns ahead of time and the
failed-query card shows the server's message. It now reads the store in chunk-aligned blocks with
no HDF5 chunk cache, so memory no longer scales with the interval. Peak physical footprint
(`/usr/bin/time -l`, "peak memory footprint"): chr2 whole for 5 lines 6.6 GB -> 0.29 GB;
chr2:100-130 Mb for 933 lines 1.9 GB -> 0.35 GB; 100-160 Mb for 933 lines 0.35 GB (byte-identical
VCFs). On macOS the *resident size* still climbs to ~0.6-0.9 GB over a long request: that is freed
memory the allocator keeps mapped as reusable (`vmmap`: MALLOC_LARGE_REUSABLE), reclaimed by the
OS on demand, not a leak; live malloc memory stays near 70 MB. Not measured on Linux.

**Gene lookups (patch 0039).** `lookupGeneModel.php` binary-searches `gff/genes_index.txt` (sorted,
fixed-width, 1.8 MB) instead of unserializing the 5.7 MB `gff/genes_data.serialized` for every
call: 8.6 ms and 34 MB -> 0.04 ms and 0.5 MB per lookup, identical answers for all 39,756 genes.
The index header records the store's byte size; if the store changes, the endpoint rebuilds the
index (when `gff/` is writable) or reads the store as before. `php tools/build_gene_index.php`
rebuilds it by hand.
`processForm.php` deletes its own `vcf/snpv_*` files older than `SNPTOOLS_VCF_TTL_HOURS` (default
24; 0 turns it off), at most once every 10 minutes (`vcf/.last_prune`). Its replies name no server
path (patch 0040): a failed build answers "the variant extraction failed on the server" and logs
the command and output to the PHP error log (`localdev/server.log` here); start the server with
`SNPTOOLS_DEBUG=1` to get them back in the reply and the browser console. Running the harness or the
local server therefore clears day-old query VCFs from `vcf/`.

## 4b. The MCP server

`mcp.php` at the site root is a Model Context Protocol server (JSON-RPC 2.0 over HTTP, stateless,
the same transport as https://claude.maizegdb.org/mcp). It runs `tools/snpq.py` once per tool call
(as processForm.php runs h5_to_vcf.py) with the same `PYTHON_PATH`. With the local server up:

    curl -s http://127.0.0.1:$(cat localdev/server.port)/mcp.php                       # what it is, how to connect
    curl -s -X POST -H 'Content-Type: application/json' http://127.0.0.1:$(cat localdev/server.port)/mcp.php \
         -d '{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"snpmaize_gene","arguments":{"gene":"tga1"}}}'
    python tools/snpq.py snpmaize_carriers '{"curated":"SC0001"}'                      # the library alone

Tools, arguments, caps and the environment variables (`SNPMAIZE_SITE`, `SNPMAIZE_MCP_MAX_CONCURRENT`,
`SNPMAIZE_MCP_TIMEOUT`) are in `MCP.md`. In Claude Code: `claude mcp add --transport http snpmaize
http://127.0.0.1:<port>/mcp.php`.

## 5. Headless checks (no browser)

    cd ~/Documents/code/SNPTools_maize_port/SNPTools
    make test PHP_BIN=$PHP_BIN PYTHON_PATH=$PYTHON_PATH    # npm install + jsdom scenarios + independent checks
    ls localdev/out/                                       # results.json, map PNG/SVG, HTML snapshots

## 6. Turning the tree into the git branch

The folder is a plain tree (no `.git`); the branch `maize-grin-2026` on GitHub carries the same
patches as commits. To rebuild the branch from the patches:

    git clone https://github.com/andorfc/SNPTools.git SNPTools_git && cd SNPTools_git
    git checkout -b maize-grin-2026 4bf370d892615783aa52bcec979ad6340b30e4da
    git am --whitespace=nowarn /path/to/patches/*.patch      # author: "SNPTools maize port"
    # optional: git rebase -r --exec 'git commit --amend --no-edit --reset-author' 4bf370d8

`diff -r SNPTools_git/SNPTools ~/Documents/code/SNPTools_maize_port/SNPTools` should then
differ only in ignored local files (hdf5/grin2026/*.h5, vcf/*, localdev/out, node_modules).
