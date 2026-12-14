# Upgrading a deployed instance

Read this after every `git pull` on a server (or on the machine that builds the data for one).
Some changes in git only take effect once a generated file is rebuilt from the full stores, which
git cannot do for you. Each entry below says what to run and how to check that it worked.
Newest first. Work through every entry dated after your last upgrade.

When you add an entry: date it, name the change, give the exact commands and a check. Leave old
entries in place; they are the record of what each upgrade needed.

---

## 2026-12-14 · Accession Explorer id is snpaccession

**What changed.** Accession Explorer's internal id, formerly `snptrait`, is now `snpaccession`, to match
GWAS Explorer (`snpgwas`): the address `#snpaccession`, the module `js/snpaccession.js` (was
`js/snptrait.js`) and the catalog global `window.SNPACCESSION_SCHEMA` (was `window.SNPTRAIT_SCHEMA`).
Old `#snptrait` links still open it, permanently. MCP answers carry `links.snpaccession`, and for this
release also `links.snptrait` with the same URL (`DEPRECATED_LINK_KEYS` in `tools/snpq.py`; drop it in the
next release). A deployment that sets `window.SNPTRAIT_ORGANISM` keeps working; the new name is
`window.SNPACCESSION_ORGANISM`.

**What to run.** Nothing: `git pull` brings the regenerated `js/zmgrin.catalog.js`, and the page also
reads a catalog built before the change. The script tags carry no version, so a browser holding a
cached older page may need a hard refresh.

**Check.** Open `<site>/#snptrait`: Accession Explorer opens and the address reads `#snpaccession`.
`snpmaize_datasets` returns `links.snpaccession` (and `links.snptrait`, the same URL).

---

## 2026-12-10 · GRIN coded scores: every observed code, and ranges on numeric codes

**What changed.** `trait_by_genotype` in `tools/build_snpcurate.py` (used by SNPCurate and by the MCP
tool `snpmaize_carriers`) now lists every observed code of a coded GRIN descriptor, not only the
codes GRIN labels, and adds a `het` count per code. GRAY-LEAF-SPOT labels only 2, 5, 8 and 9 of its
1-9 scale, so lines scored 3, 4, 6 or 7 (17 of the 48 scored lines) were missing from its table.
`snpmaize_lines` now applies `trait_min` / `trait_max` to coded descriptors with numeric codes and
refuses them on nominal ones (it used to ignore them and return every line).

**Live without a rebuild:** the MCP answers (`snpmaize_carriers`, `snpmaize_lines`), once the new
`tools/snpq.py` and `mcp.php` are on the server.

**Needs a rebuild:** `js/snpcurate.data.js` is generated and committed; the copy in git still has the
old tables. Until it is rebuilt, the SNPCurate page and `snpmaize_curated` show the short tables
(e.g. ZmCCoAOMT2, SC0016 / SC0043: 31 of 48 GRAY-LEAF-SPOT lines).

**Steps** (where the full stores, sidecars and score calibration are installed):

```bash
cd SNPTools
make curate PYTHON_PATH=/path/to/python          # rewrites js/snpcurate.data.js
python localdev/harness/check_snpcurate.py       # needs the full stores; must pass
python localdev/harness/check_mcp.py .           # with all ten chromosome stores, the carriers check runs too
```

Then commit the rebuilt `js/snpcurate.data.js` (so other instances get it from git) and redeploy
the MCP endpoint (`mcp.php` + `tools/snpq.py`).

**Check.** `snpmaize_curated` with `id: SC0016` lists GRAY-LEAF-SPOT codes 2 through 9 whose `lines`
add up to 48, each row with a `het` count; the SC0016 card on the SNPCurate page shows the same.
`snpmaize_lines` with `trait: GRAY-LEAF-SPOT, trait_min: 8` returns 8 lines, not 48.

- [ ] `js/snpcurate.data.js` rebuilt and committed
- [ ] `check_snpcurate.py` passes on the full stores
- [ ] MCP endpoint redeployed and the checks above confirmed
