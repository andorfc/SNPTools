SHELL := /bin/bash
# SNPToolBox maize (zmgrin2026) data build + local instance.   make help
# Default to the conda env built for this port when it exists; override with PHP_BIN=/PYTHON_PATH=.
LOCAL_ENV ?= $(HOME)/.claude-science/conda/envs/snptools-local
PY        ?= $(if $(wildcard $(LOCAL_ENV)/bin/python),$(LOCAL_ENV)/bin/python,python3)
PHP_BIN   ?= $(if $(wildcard $(LOCAL_ENV)/bin/php),$(LOCAL_ENV)/bin/php,php)
PYTHON_PATH ?= $(PY)
NE_TAG    ?= f1890d9f152c896d250a77557a5751a93d494776   # natural-earth-vector v5.1.2
NE_RAW    := https://raw.githubusercontent.com/nvkelso/natural-earth-vector/$(strip $(NE_TAG))/geojson
NE_DIR    ?= build/ne
# project tables (set on the command line)
T0 ?=
CROSSWALK ?=
T4B ?=
T4C ?=
T5 ?=
RELEASE_MANIFEST ?=
EXTRA_SAMPLES ?=
# published trait compilations (make published-traits): Mural et al. 2022 Data Files S2 + S3, Khaipho-Burch et al. 2023 S3 Table
MURAL_S2 ?=
MURAL_S3 ?=
KB_S3 ?=
# GRIN-trait GWAS (make grin-gwas): the fastGWA-GLMM FDR export (fastgwa_final_<panel>/<trait>_logP3.csv.gz) and the phenotype table
GRIN_GWAS_RESULTS ?=
GRIN_GWAS_PHENO ?=
# release VCFs, one per chromosome: $(RELEASE_VCF_DIR)/grz2023_release_v1.4_all_chr<N>.vcf.gz
RELEASE_VCF_DIR ?=
CHRS := 1 2 3 4 5 6 7 8 9 10
# stores processed in parallel by the site-QC builder
JOBS ?= 4

.PHONY: help samples catalog published-traits grin-gwas trait-groups regions geo-layers store site-qc site-qc-hq site-qc-check score-cal curate sites-split local-store local-hq-store start stop test
help:
	@echo "After a git pull on a deployed instance: read UPGRADING.md for the rebuilds a change needs before it is live."
	@echo "samples     data/zmgrin2026_samples.tsv       (T0= CROSSWALK= [RELEASE_MANIFEST=] [EXTRA_SAMPLES=])"
	@echo "catalog     js/zmgrin.catalog.js + data/traits (T5= T4B= T4C= CROSSWALK=); then run published-traits"
	@echo "published-traits  add the Mural 2022 + Khaipho-Burch 2023 published traits to data/traits (MURAL_S2= MURAL_S3= KB_S3=; needs openpyxl); then trait-groups"
	@echo "grin-gwas   GWAS Explorer's GRIN-trait GWAS: data/gwas/grin2026_* + manifest entries (GRIN_GWAS_RESULTS= GRIN_GWAS_PHENO=)"
	@echo "trait-groups  file every trait under its Accession Explorer group (data/traits/zmgrin2026.trait_groups.tsv)"
	@echo "regions     js/snpgeo.regions.js               (T5= CROSSWALK=)"
	@echo "geo-layers  data/geo/*.geo.json from Natural Earth v5.1.2"
	@echo "store       hdf5/grin2026/zmgrin2026_chr*_impute.h5 from RELEASE_VCF_DIR (full release; large)"
	@echo "site-qc     per-site counts beside each store (*.siteqc.h5), data/qc/ + js/zmgrin.lineqc.js  [JOBS=4]"
	@echo "site-qc-hq  the same for the High Quality stores (zmgrin2026_chr*_HQ.h5): data/qc/zmgrin2026_HQ.* + js/zmgrinHQ.lineqc.js"
	@echo "site-qc-check  verify the sidecars against their stores"
	@echo "score-cal   data/qc/zmgrin2026.scorecal.json + js/zmgrin.scorecal.js: the composite AI score's reference distributions and tiers  [JOBS=4]"
	@echo "curate      js/snpcurate.data.js from data/curate/snpcurate.source.json (needs the stores, sidecars + score-cal)"
	@echo "sites-split data/sites/by_gene/<gene>.tsv + MANIFEST.json from data/results.sites.tsv (SNPFold fetches one gene's file)"
	@echo "local-store small test store from localdev/fixtures"
	@echo "local-hq-store  small High Quality test stores: 500-kb windows cut from the HQ release VCFs on Ceres (ssh)"
	@echo "start/stop  local PHP server on 127.0.0.1:8877;  test  headless end-to-end checks"

samples:
	$(PY) tools/build_maize_samples.py --t0 $(T0) --crosswalk $(CROSSWALK) \
	  $(if $(RELEASE_MANIFEST),--release-manifest $(RELEASE_MANIFEST)) $(if $(EXTRA_SAMPLES),--extra-samples $(EXTRA_SAMPLES)) \
	  --out data/zmgrin2026_samples.tsv
catalog:
	$(PY) tools/build_maize_trait_catalog.py --samples data/zmgrin2026_samples.tsv --t5 $(T5) --t4b $(T4B) --t4c $(T4C) \
	  --crosswalk $(CROSSWALK) --outdir .
published-traits:
	$(PY) tools/build_published_traits.py --mural-s2 $(MURAL_S2) --mural-s3 $(MURAL_S3) --kb-s3 $(KB_S3)
	$(PY) tools/apply_trait_groups.py
trait-groups:
	$(PY) tools/apply_trait_groups.py
grin-gwas:
	$(PY) tools/build_grin_gwas.py --results $(GRIN_GWAS_RESULTS) --phenotypes $(GRIN_GWAS_PHENO) --merge
$(NE_DIR)/%.geojson:
	mkdir -p $(NE_DIR) && curl -fsSL -o $@ $(NE_RAW)/$*.geojson
regions: $(NE_DIR)/ne_110m_admin_0_countries.geojson
	$(PY) tools/build_maize_snpgeo_data.py --ne $< --samples data/zmgrin2026_samples.tsv --t5 $(T5) \
	  --crosswalk $(CROSSWALK) --outdir . --catalog js/zmgrin.catalog.js
geo-layers: $(NE_DIR)/ne_110m_admin_0_countries.geojson $(NE_DIR)/ne_10m_admin_1_states_provinces.geojson
	$(PY) tools/build_geo_layers.py --ne0 $(word 1,$^) --out data/geo/countries.geo.json \
	  --ne1 $(word 2,$^) --out1 data/geo/admin1_na.geo.json
store:
	@test -n "$(RELEASE_VCF_DIR)" || { echo "set RELEASE_VCF_DIR"; exit 1; }
	for c in $(CHRS); do $(PYTHON_PATH) tools/vcf_to_h5.py $(RELEASE_VCF_DIR)/grz2023_release_v1.4_all_chr$$c.vcf.gz \
	  hdf5/grin2026/zmgrin2026_chr$${c}_impute.h5 --samples <(cut -f1 data/zmgrin2026_samples.tsv | tail -n +2) || exit 1; done
site-qc:
	$(PYTHON_PATH) tools/build_site_qc.py --jobs $(JOBS)
	$(PYTHON_PATH) tools/build_site_qc.py --summary --jobs $(JOBS)
HQ_STORES = $(foreach c,$(CHRS),hdf5/grin2026/zmgrin2026_chr$(c)_HQ.h5)
site-qc-hq:
	$(PYTHON_PATH) tools/build_site_qc.py --jobs $(JOBS) $(HQ_STORES)
	$(PYTHON_PATH) tools/build_site_qc.py --summary --jobs $(JOBS) --family zmgrin2026_HQ --prefix zmgrinHQ \
	  --release "zmgrin2026 v1.4.3 High Quality" $(HQ_STORES)
site-qc-check:
	$(PYTHON_PATH) tools/build_site_qc.py --check
score-cal:
	$(PYTHON_PATH) tools/build_score_cal.py --jobs $(JOBS)
curate:
	$(PYTHON_PATH) tools/build_snpcurate.py
sites-split:
	$(PY) tools/split_sites.py
local-store:
	PYTHON_PATH=$(PYTHON_PATH) localdev/build_test_store.sh
local-hq-store:
	PYTHON_PATH=$(PYTHON_PATH) localdev/build_hq_test_store.sh
start:
	PHP_BIN=$(PHP_BIN) PYTHON_PATH=$(PYTHON_PATH) localdev/start.sh
stop:
	localdev/stop.sh
test:
	cd localdev/harness && npm install --no-audit --no-fund && PHP_BIN=$(PHP_BIN) PYTHON_PATH=$(PYTHON_PATH) npm test
