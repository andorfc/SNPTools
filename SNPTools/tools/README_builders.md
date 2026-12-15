# Maize Accession Explorer / SNPGeo data builders

All builders are Python 3.8+ standard library unless noted. Outputs mirror `SNPTools/`.

| Script | Output | Inputs |
|---|---|---|
| `build_maize_samples.py` | `data/zmgrin2026_samples.tsv` | T0 population members, `grz2023_grin_crosswalk.tsv`, optional `--release-manifest` (vcf_name -> sample_id as written to the release VCFs) and `--extra-samples` (separately called lines) |
| `build_maize_trait_catalog.py` | `js/zmgrin.catalog.js` (`SNP_CATALOG.families.zmgrin2026`, `SNPACCESSION_SCHEMA.zmgrin2026`), `data/traits/zmgrin2026.traits.json` | samples TSV, T5 passport/geo, T4b trait summary, T4c trait dictionary, crosswalk |
| `build_published_traits.py` (openpyxl) | adds published traits to `data/traits/zmgrin2026.traits.json` (`make published-traits`; run after `make catalog`, which rewrites the file) | Mural et al. 2022 Data Files S2 + S3 (doi:10.1093/gigascience/giac080), Khaipho-Burch et al. 2023 S3 Table (doi:10.1371/journal.pgen.1010664) |
| `build_grin_gwas.py` | `data/gwas/grin2026_fastgwa_<panel>_<trait>.csv`, `data/gwas/grin2026_fastgwa.samples.json`, the four `grin2026_*` entries of `data/gwas/manifest.json` (`make grin-gwas`) | the fastGWA-GLMM FDR export (`fastgwa_final_<Ames282\|WiDiv>/<COB_RED\|KERNEL_YELLOW>_logP3.csv.gz`), `color_phenotypes_by_vcf_sample.tsv` |
| `build_maize_snpgeo_data.py` | `js/snpgeo.regions.js` (and `data/geo/countries.geo.json`) | Natural Earth admin-0, samples TSV, T5, crosswalk |
| `build_geo_layers.py` | `data/geo/countries.geo.json`, `data/geo/admin1_na.geo.json` | Natural Earth v5.1.2 admin-0 110m, admin-1 10m (see `data/geo/PROVENANCE.md`) |
| `vcf_to_h5.py` (h5py, numpy) | `hdf5/grin2026/zmgrin2026_<chr>_impute.h5` | one release VCF per chromosome |
| `build_snpcurate.py` (h5py, numpy) | `js/snpcurate.data.js`; with `--table`, the benchmark table (.tsv + .md) | `data/curate/snpcurate.source.json`, the stores and sidecars, `js/zmgrin.catalog.js`, `data/traits/zmgrin2026.traits.json`, `gff/genes_index.txt` |
| `build_site_qc.py` (h5py, numpy) | `hdf5/grin2026/zmgrin2026_<chr>_impute.siteqc.h5`; with `--summary`, `data/qc/zmgrin2026.siteqc.summary.json`, `data/qc/zmgrin2026.lineqc.tsv`, `js/zmgrin.lineqc.js` | the stores (read-only) |
| `split_sites.py` | `data/sites/by_gene/<gene>.tsv` + `MANIFEST.json` (`make sites-split`): SNPFold fetches one gene's InterProScan sites instead of the 55 MB table | `data/results.sites.tsv` |
| `build_score_cal.py` (h5py, numpy) | `data/qc/zmgrin2026.scorecal.json`, `js/zmgrin.scorecal.js`: the composite AI score's reference distributions, percentiles and priority tiers (`make score-cal`) | the stores (read-only) |

The files committed in this branch were built for release v1.4 (933 samples = 926 imputed
+ 7 companion direct-call lines; v1.4 adds NAM founder CML103, `ZmG_CML103`, PI 690319). Numeric GRIN
descriptors are no longer binned into tertiles (Accession Explorer filters and shows their per-accession
means). The committed catalogue and trait side-file have not been regenerated since the builder began keeping
code labels whole, so they still carry the old 32-character labels (see the next section). The CML103 trait values come from the v1.4 genotype-phenotype linkage table (see its `source` field). The region
record for CML103 was taken from `build_maize_snpgeo_data.py` and added to the v1.3 file (the
builder in this tree also resolves ISO3 for 27 class-C lines and writes "United States of America";
regenerating the whole file would change those 776 records, which is left as a follow-up). Run order and pinned sources are in
`../Makefile` (`make help`). The prototype validators from the design phase
(`validate_maize_port.py`, `smoke_test_snptools.js`) ran the unmodified fusarium modules
with proposed patches; they are superseded by `localdev/harness/` now that the changes are
applied. `validate_maize_port.py` is kept for its structural checks of the catalogue shape.

## build_maize_trait_catalog.py (GRIN traits and passport for Accession Explorer)

`make catalog T5=... T4B=... T4C=... CROSSWALK=...`. None of the four inputs is in the repo. T4b holds the
per-accession trait summary; T4c is the trait dictionary, and its `code_definitions` column
(`1=WHITE; 2=RED; ...`) is the only source of the coded traits' labels. `parse_codes` splits it,
fixes GRIN typos (`GRIN_LABEL_FIXES`) and keeps each label's **full text**. A numbered score scale
whose labels are long or repeat becomes `"<score> · <label>"` (`number_scores`). Accession Explorer
shortens long labels on screen and shows the full text on hover; both output files keep the full
text. The builder rewrites `js/zmgrin.catalog.js` and `data/traits/zmgrin2026.traits.json`
whole, so afterwards run `make published-traits`, then `make trait-groups`.

**Pending rebuild.** The committed files were built when the builder cut every label at 32 characters
and added "…". The builder no longer does that (commit 9e54951), but the files have not been rebuilt
since, because T4c was not to hand. Eighteen coded traits still show cut labels: ten disease scores
(Anthracnose Stalk Rot, Common Rust, Common Rust Race RP1-D, Common Smut, Diplodia Stalk Rot, Eyespot,
Maize Dwarf Mosaic Virus, Northern Leaf Blight, Northern Leaf Blight Race O, Stewart's Wilt), five insect
scores (Black Cutworm, the three Rootworm scores, Spider Mite), and Root Lodging, Stalk Lodging and Tassel
Type. To fix them, run `make catalog`, then `published-traits`, then `trait-groups` on a machine that has
the T4c export. Check that no code label in either output ends in "…", then commit both files.
For many of these traits, GRIN gives the middle scores the scale's definition instead of a description
(Common Rust 2–8 all begin "(0 = no symptoms, 9 = severe di…" in the cut labels). The rebuild shows
that text in full but does not replace it with a description.

## build_published_traits.py (published traits for Accession Explorer)

Adds the per-line trait values of two published compilations to the trait side-file: Mural et al.
2022 (GigaScience; 162 traits on WiDiv, SAM and Ames lines, with a metadata table naming each trait's
original publication) and Khaipho-Burch et al. 2023 (PLoS Genetics; S3 Table, 222 traits on 281 MAP lines;
its S2 Table holds NAM and IBM RILs only, none of them a line of this release). Every trait carries
`compilation` / `compilationDoi` (the paper it was taken from; `url` is its DOI) and `study` (the
original publication), with `sourceColumn`, `stat` (BLUP, BLUE, LS mean, raw mean where the column says),
`population`, and for Mural et al. `locations` / `years`. Codes are `Mural2022.<TraitID>` and
`KB2023.<column>`. Lines match by Grzybowski VCF name, then line name, then GRIN number.

Attribution: Mural et al.'s "Unpublished, UNL" traits are cited as Mural et al. 2022; the Hung et al. 2012
columns of Khaipho-Burch et al. are split as their S1 Table assigns each trait: Hung_2012_1 (incl. DTA, DTS, ASI)
to 2012a (Heredity), Hung_2012 (GDD photoperiod response, per environment) to 2012b (PNAS, ZmCCT), and Lipka et al. 2014 is relabelled 2013 (the paper Khaipho-Burch et al. cite).
Every original study has a DOI (`studyDoi`, from `STUDY_DOIS`), taken from the two compilations' reference
lists as deposited with CrossRef and checked there on 2026-12-07; Hung et al. 2012b (10.1073/pnas.1203189109)
was found on CrossRef, since Khaipho-Burch et al.'s list gives none. The existing Mazaheri et al. 2019 stalk
BLUPs get `study`, `studyDoi` and `alsoCompiledIn` (Mural et al. 2022). Accession Explorer groups the published
traits by original study and shows each trait's citations with DOI links. Traits with the same values
(r >= 0.999, same mean) become one trait under the earliest study; later studies are in `alsoIn` and
named "via <study>" (Buckler et al. 2009 via Hung et al. 2012b; Leiboff et al. 2015 via Lin et al. 2017),
the lines of every copy are combined, and `mergedFrom` lists the other copies. A study taken from both
compilations names the compilation too ("via Mural et al. 2022"). The five Mazaheri et al. 2019 stalk traits
are left out (already in the file as the `-BLUP` descriptors, which the builder tags `study`).

The values sit column-wise in `publishedValues`; `js/snpaccession.js` and `tools/snpq.py` expand them on load.
Built 2026-12-07: 156 + 211 traits, 897 + 276 lines, 131,499 values; `published` records the sha256 of
each source file. Re-running replaces what an earlier run added.

## build_grin_gwas.py (GRIN-trait GWAS for GWAS Explorer)

GWAS Explorer's "GRIN traits" source: GCTA fastGWA-GLMM (`--fastGWA-mlm-binary`, shown as MLM) on two binary GRIN
descriptors in the MAP (results folder `Ames282`) and WiDiv lines of this release: KERNEL-COLOR (1 = YELLOW or
ORANGE-RED, 0 = WHITE) and COB-COLOR (1 = RED, 0 = WHITE); other values are left out (counts per value in each
entry's `excludedValues`). The CSVs keep the explorer's nine columns, except that the ninth is `p_SPA`
(saddlepoint-corrected P; the published studies' `p` is unadjusted), then `N` and `q` (Benjamini-Hochberg over all
markers tested). Thresholds: SimpleM (default, α 0.05; Meff MAP 332,333, WiDiv 783,953), Bonferroni (markers MAP
13,378,663, WiDiv 12,086,941) and FDR (largest p_SPA with q <= α, computed in the browser and by `snpq.py`). Entries
carry `thresholdPublished: false`, `source: "grin"`, `pColumn`, `fdrColumn`, and `samplesFile` (the case and control
lines of each GWAS, which the SNPVersity hand-off sends). With `--merge`, earlier `grin2026_*` entries are replaced.
Built 2026-12-09; the FDR counts (n at q < 0.05 / 0.10) equal the run's `fdr_summary_final.tsv`.

## build_site_qc.py (site QC sidecars and line QC)

`make site-qc` (= `build_site_qc.py --jobs 4`, then `--summary`). For each store
`<name>.h5` it writes `<name>.siteqc.h5` in the same folder, never opening the store for writing.
Datasets, in the store's site order, chunked (65,536,) with gzip level 4 like the store: `POS` int64
(a copy, for alignment checks), `NHET`, `NHOM`, `NMISS` int16 (heterozygous, homozygous-alternate and
missing calls over all the store's samples). Attributes: `format` = `snptools-siteqc-1`, `store`,
`store_bytes`, `n_sites`, `n_samples`, `built`. The file is written under a temporary name and
renamed. A sidecar is valid while its `n_sites`, `store_bytes` and `POS` match its store;
`--check` (`make site-qc-check`) verifies that and exits 1 on any mismatch. `h5_to_vcf.py` uses a
sidecar while its `n_sites` and `store_bytes` match (positions are not re-read per request) and
appends `NHET`, `NHOM` and `SITEQC` to every row's INFO that does not have them already (the release
v1.4.2 and later stores carry them in their own rows, see `annotate_release_info.py` below); otherwise it
prints a `Note:` line and writes the rows as stored. `SNPTOOLS_SITEQC=0` writes every VCF without
the three, whatever their source: nothing is merged, the fields a store carries itself are taken out
of its rows, and the header has no `##INFO` line for them.

Only counts are stored; the class is derived by one rule (first match wins), written once per
language: `site_qc_codes` here and in `h5_to_vcf.py`, `site_qc` in `annotate_release_info.py`:

| Code | Rule | Group |
|---|---|---|
| `NO_CARRIER` | NHET + NHOM = 0 | no carrier |
| `HET_ONLY` | NHOM = 0 | flagged |
| `HET_EXCESS` | NHET > NHOM | flagged |
| `HET_ELEVATED` | 4 x NHET >= NHET + NHOM | caution (usable) |
| `PASS` | everything else | usable |

`--summary` reads the stores and sidecars again and writes the class counts per chromosome and in
total, and the per-line table. A clean site is `PASS` with NHOM >= 3 (16,463,157 sites in release
v1.4). A line's share is its heterozygous calls at clean sites over the clean sites: class H
(heterozygous sample) above 0.05, E (elevated heterozygosity) above 0.02, I (inbred) otherwise.
Release v1.4: 20 H, 26 E, 887 I.

## build_score_cal.py (the composite AI score)

`make score-cal` (= `build_score_cal.py --jobs 4`, about 10 s). It reads the INFO of every site of the ten
Imputed stores and keeps the missense sites that carry all four of PlantCAD1 (`plantcad1_score`),
PlantCAD2 one-pass (`plantcad2_onepass_score`), ESM1 (`ESM1_score`) and ESM2 (`ESM2_score`): 412,221 of
46,054,265 sites in release v1.4.3. For each score it stores the mean and standard deviation over those
sites; the **composite score** of a variant is the mean of its standardized scores, z = (score − mean) / sd,
over the scores it has (a missense site has all four; a non-coding SNP the two DNA scores; an indel none),
rounded to two decimals. The **priority tiers** are percentile cutoffs of the composite over the same
sites: TOP at or below the 5th percentile, HIGH the 25th, MODERATE the 80th, LOW above (v1.4.3:
−1.535, −0.444, 0.613). The file also holds the composite's 0–100th percentiles, which the app uses to
show "nth percentile of the release's missense sites". `js/data.js` (`Data.compositeScore`,
`Data.impactPriority`), `build_snpcurate.py` and the harness read the same file, so the four agree.
Both outputs are in git; rebuild after replacing a store, before `make curate`.

## build_snpcurate.py (SNPCurate)

`make curate`. The registry is `data/curate/snpcurate.source.json`, edited by hand (its `fields` block
describes each field). One entry per variant a publication names, never a tagging site or lead SNP we
pick ourselves: gene and symbol, label, `published_as` (the paper's own name for it), role `causal` /
`proposed` / `allele` / `associated` / `lead_snp` / `marker`, variant type, status `site` / `not_a_site` /
`different_allele` / `not_locatable` / `structural` / `unreliable` / `not_annotated`, the site (chr, pos,
ref, alt) or the position or interval where known, `site_gene` when the site is annotated in another
gene, the trait and its GRIN descriptor, the favorable allele as the publication reads it (`favorable`: alt, ref,
depends or unknown, with `favorable_note`), references with DOIs (required), a note, `needs_review`, and an
`expect` block of het / hom / class for tests. Induced alleles (EMS, TILLING, transposon tagging,
CRISPR), candidates a paper rejects and variants whose position cannot be had from the paper stay out.
For each site entry the builder finds exactly one site (else it stops) and computes the carriers
(per subpopulation and country of origin, with each group's total), the Site QC class, the allele
frequency, MAF and maxR², the consequence and substitution of `site_gene` or `gene` read as the app
reads them, the seven scores, the composite score and priority (as `Data.compositeScore` and
`Data.impactPriority`, from `data/qc/zmgrin2026.scorecal.json`), the trait by
genotype, and for a missense entry its rank by each score among the gene's missense variants with a
carrier. A non-site entry is checked to have no site at its position or codon (a `different_allele`
entry: sites there, none with its alleles). It stops when a count differs from the `expect` block, an
entry has no reference, or a role or status is unknown. Marks: gold (role `causal` and a site), silver
(any other role and a site), white (not in this marker set). Release v1.4.3, registry re-read from the
papers on 2026-10-20: 76 entries for 17 genes, 21 sites; gold 4, silver 17, white 55.
`--table <out.tsv>` also writes the benchmark table, one row per entry, and the same as Markdown.

## annotate_release_info.py (SNPVersity annotation INFO for zmgrin2026_imp)

Adds TYPE/EFFECT/GENEMODEL/SUB (from the MaizeGDB Schnable scored VCFs, SnpEff 5.2a), MAF (from
the release genotypes) and ESM1_score/ESM2_score/ESM3_score (missense ESM table; ESM2 = store
ESM-2 650M = esm2_store_score) to a release VCF before `vcf_to_h5.py`. Streams both sorted VCFs
(one chromosome per run); run it per chromosome on the full release to annotate the 46M-site
store. MQ/CVC/CVP are deliberately not written (not available for the Grzybowski et al. 2023 call
set; see the docstring). `--dna-scores <tsv>` (chr,pos,ref,alt,plantcad1_score,plantcad2_score,
plantcad2_onepass_score,evo2_score; position-sorted) adds the Atlas PlantCAD1, PlantCAD2 (masked,
512 bp), PlantCAD2 one-pass and Evo2 scores (all SNPs; until release v1.4.2 the Evo2 table held the
genic +/-1 kb SNPs only), rounded to 1 decimal like ESM (`--pc-decimals`, default 1; full precision
stays in the score tables). The one-pass score (release v1.4.3) is ln P(alt)/P(ref) at the unmasked
base with 8,192-bp windows; it is not on the scale of plantcad2_score (its median is about -3.4
against -0.7). Any of the four score columns may be present: only those are written and declared,
so a v1.4.2 table without the one-pass column still works. ESMC_score (llr_esmc) is written with the other ESM scores. `--maxr2 <tsv>`
(chr,pos,ref,alt,MAXR2; position-sorted) adds MAXR2: the highest PLINK 1.9 --r2 of the site with
any variant 400-5,000 bp away, from the 933 release genotypes with no MAF/missingness/r2 filtering,
written with up to 6 decimals (1.0, 0.509182) like the MaizeGDB 2026 stores. NHET, NHOM and SITEQC
(site QC, the rule of `build_site_qc.py`) are counted from the file's own genotypes and written last;
a store built from such a VCF carries them itself, and `h5_to_vcf.py` then adds nothing to its rows. The rebuilt
full-chromosome stores on Ceres use both options. The installed stores are the release v1.4.3 builds
(2026-10-07, `grz2023/snptools_build_v1.4.3/chr<N>/` on Ceres; the annotated VCFs are in
`grz2023/release_v1.4.3/annotated_933/`): an annotation-only update of v1.4 with the same lines,
sites and genotypes (v1.4.3 adds plantcad2_onepass_score to v1.4.2, every other field
byte-identical), in which 43,296,332 SNPs carry PlantCAD1, PlantCAD2, the PlantCAD2 one-pass score
and Evo2 and all
46,054,265 sites carry NHET, NHOM and SITEQC. Each store was built from the annotator's own output,
so its INFO reads `MAF=0.0000` or a score of `-1.0` where the bgzipped release VCF, rewritten by
bcftools, reads `0` and `-1`: the same values. The MAXR2 table comes from `maxr2_chr.sh <chr>`
(Ceres: bcftools + PLINK 1.9 --r2 on the 933-sample merge, max over partners 400-5,000 bp away);
`check_r2.py` recomputes 300 random pairs from the PLINK .bed as an independent check.

Natural Earth: https://github.com/nvkelso/natural-earth-vector tag v5.1.2
(f1890d9f152c896d250a77557a5751a93d494776), public domain.
