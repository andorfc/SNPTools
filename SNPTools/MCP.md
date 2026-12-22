# The Maize SNPToolBox MCP server

`mcp.php` makes the Maize SNPToolBox instance a [Model Context Protocol](https://modelcontextprotocol.io) server, so an
LLM client (Claude, Claude Code, Cursor, any MCP client) can ask it about variants, lines, passport and
trait data, curated alleles, identity-by-state and GWAS, and get answers that agree with the pages and
carry permalinks back to them. It is built to work alongside the MaizeGDB MCP server
(https://beta.maizegdb.org/mcp), which holds the gene records, names, sequences, expression, GO terms,
QTL and literature: resolve a gene name there, query its variants here.

## Connecting

Endpoint: `https://<host>/mcp.php` (Streamable HTTP, stateless, no authentication; JSON-RPC 2.0 over
POST; `GET` answers a short plain-text page, or 405 when it asks for `text/event-stream`, since the server
opens no event stream; `OPTIONS` answers CORS).

    claude mcp add --transport http snpmaize https://snptoolbox.maizegdb.org/maize/mcp.php
    claude mcp add --transport http maizegdb https://beta.maizegdb.org/mcp

    curl -s -X POST -H 'Content-Type: application/json' https://snptoolbox.maizegdb.org/maize/mcp.php \
         -d '{"jsonrpc":"2.0","id":1,"method":"tools/list"}'

Protocol versions 2025-06-18, 2025-03-26 and 2024-11-05 are accepted; `initialize`, `ping`,
`tools/list`, `tools/call`, `prompts/list` and `resources/list` (both empty) are served; notifications get
202 and no body; batches of up to 20 are answered as batches; bodies are capped at 256 KB.

## Tools

All tools are read-only. Every answer is JSON in `structuredContent` (and the same text in `content[0].text`)
with `ok`, `tool`, the payload, `links` (permalinks that open the same view on the site: `#snpcurate/SC0001`,
`#snpfunction/<gene>`, `#snpversity?ds=&chr=&start=&end=` ...) and `meta` (release, seconds). An expected
failure is an `isError` result with `error.code` one of `invalid_params`, `not_found`, `too_large`,
`unavailable`, `timeout`, `busy`, and a message the model can act on.

| tool | what it answers | main arguments |
|---|---|---|
| `snpmaize_datasets` | the release, the two variant sets, site-QC codes and rule, line-QC classes, the scores and the composite/tier calibration, registry counts, trait keys (GRIN descriptors and published traits), GWAS studies, caps, conventions | none |
| `snpmaize_lines` | lines matching passport facets, a name query and/or a trait (GRIN or published) value or range; facet counts; the descriptor's distribution | `query`, `subpop`, `country`, `state`, `panel`, `kernel_type`, `improvement`, `era`, `species`, `trait`, `trait_value`, `trait_min`, `trait_max`, `limit` |
| `snpmaize_line` | one line: passport, every trait decoded (GRIN and published, with each published trait's study), line QC, NAM founder, curated alleles carried | `line` |
| `snpmaize_variants` | the sites of a gene or region with consequence, scores, composite, percentile, tier, MAF, max R², carrier counts, site QC; filters; optional restriction to sites carried by given lines | `gene` or `region`, `flank`, `dataset`, `consequence`, `tier`, `qc`, `min_maf`, `lines`, `gene_only`, `sort`, `limit` |
| `snpmaize_gene` | one gene: coordinates, counts by QC/class/tier, TOP/HIGH variants, registry alleles, GWAS within 10 kb, protein sites, links | `gene`, `dataset` |
| `snpmaize_carriers` | one site: annotation, genotype counts, carriers with passport, by subpopulation and country, B73, carrier line QC, registry entry, trait by genotype | `site` or `curated`, `ref`, `alt`, `dataset`, `trait`, `limit` |
| `snpmaize_curated` | the SNPCurate registry: one record, or the list by gene, text, mark, role | `id`, `gene`, `query`, `mark`, `role`, `limit` |
| `snpmaize_alleles` | genotypes of lines at sites, with favorable-allele carry calls for curated sites | `lines` or `founders`, `sites`, `dataset` |
| `snpmaize_similarity` | identity-by-state: genome-wide nearest lines from the precomputed matrix, or computed in a gene/region on usable sites unless `qc=all`, as SNPCompare (focal vs panel, or all pairs) | `line`, `lines`, `gene`, `region`, `mode`, `sites`, `qc`, `top`, `dataset` |
| `snpmaize_tree` | the tree SNPTree builds, as text: UPGMA (rooted, default) or neighbour-joining Newick with line-id leaves, the leaves' passport, and the distance matrix (inline up to 100 lines, else CSV and PHYLIP download links that expire with the VCFs); in a gene/region of up to 10 Mb from the genotypes on usable sites (or `qc=all`), genome-wide from the precomputed IBS matrix; named lines, the NAM founders, or every line | `lines` or `founders`, `gene`, `region`, `flank`, `mode`, `method`, `qc`, `sites`, `matrix`, `dataset` |
| `snpmaize_genotypes` | the SNPVersity VCF of a gene/region for a set of lines, as a gzipped download (identical to the page's), any length up to 200 M genotypes (sites × lines); small requests (≤ 20,000) also inline, one character per line per site | `gene` or `region`, `flank`, `lines` or `founders`, `dataset`, `vcf` |
| `snpmaize_structure` | SNPFold's per-variant readout for a gene with a structure model: residue, domain, local pLDDT, secondary structure, IUPred2A disorder and ANCHOR2, InterProScan sites at the residue, composite tier and SNPFold's interpretation; the model, its domains and (`tracks`) the per-residue arrays | `gene`, `model`, `qc`, `residue`, `tracks`, `dataset`, `limit` |
| `snpmaize_geo` | SNPGeo's numbers: for one site (or curated id) or every site of a gene/region, the lines of each country of origin and each GRIN state within it, with total / called / carriers / het and carriers ÷ total, carriers ÷ called and the alternative-allele frequency; one site lists the carrier lines of each place | `site` or `curated` or `gene` or `region`, `ref`, `alt`, `flank`, `states`, `dataset`, `limit` |
| `snpmaize_gwas` | the GWAS studies (published, and GRIN traits run on this release's MAP and WiDiv lines); hits in a gene/region, by study or trait; a study's top hits; by the published threshold (GRIN traits: SimpleM, α 0.05) or `threshold` = simplem / bonferroni / fdr (q ≤ α, GRIN traits only). GRIN-trait hits carry `p_spa` (saddlepoint-corrected) with `q` and `n` instead of `p` | `gene`, `region`, `flank`, `study`, `trait`, `significant_only`, `threshold`, `alpha`, `limit` |

Conventions: coordinates are 1-based on B73 v5 (chr1..chr10); genes are `Zm00001eb` ids (a transcript id or a
registry symbol such as `tga1` is accepted); lines resolve by id (`ZmG_B73`), name (`B73`), GRIN accession
(`PI 550473`) or genotype id (`ZmG:B73`); genotypes are `ref`, `het`, `alt`, `missing`; `dataset` is
`zmgrin2026_imp` (default) or `zmgrin2026_hq`.

Caps (per call): regions up to 250,000 bp (genes up to 1 Mb for the summary, 10 Mb for a tree), flank up to 50,000 bp, 500
rows, 100 lines, 50 sites, 200 carrier names, 100 similar lines. Counts in an answer cover the whole window
even when rows are cut (`truncated: true`).

## How it works

`mcp.php` validates the JSON-RPC request and the tool arguments (types, enums, caps), then runs
`tools/snpq.py` once per call (`PYTHON_PATH`, as processForm.php runs h5_to_vcf.py) with the request on
stdin and relays its JSON. The library reads what the pages read, the variant stores and their site-QC
sidecars, `js/zmgrin.catalog.js`, `data/traits`, `js/zmgrin.lineqc.js`, `js/snpcurate.data.js`,
`data/qc/zmgrin2026.scorecal.json`, `gff/genes_index.txt`, `data/gwas` and `distance/zmgrin2026`, through
the page mirrors in `tools/build_snpcurate.py` (site-QC rule, consequence classes, composite z and tiers,
annotation parsing), so an answer agrees with the same question on the page; `localdev/harness/check_mcp.py`
checks that against `js/snpcurate.data.js` on every `make test`.

Environment (set where processForm.php's `PYTHON_PATH` is set):

| variable | default | meaning |
|---|---|---|
| `PYTHON_PATH` | `python3` | the interpreter with h5py and numpy |
| `SNPMAIZE_SITE` | the request's scheme, host and folder | public URL used in permalinks (set it behind a proxy) |
| `SNPMAIZE_MCP_MAX_CONCURRENT` | 4 | tool calls running at once; more answer `busy` with `retry_after_s` |
| `SNPMAIZE_MCP_TIMEOUT` | 60 | seconds per call; the library stops itself and answers `timeout` |
| `SNPTOOLS_VCF_TTL_HOURS` | 24 | hours a download is kept: a tree's distance matrix (`vcf/snpq_*.csv`/`.phy`) or a page's VCF (`vcf/snpv_*`) |
| `SNPTOOLS_DOWNLOAD_MAX_MB` | 2000 | the download folder in all, tree matrices and processForm.php's VCFs together; past it the oldest go early, and a matrix bigger than it is not written |
| `SNPTOOLS_DOWNLOAD_MAX_FILES` | 2000 | the same, by number of files |
| `SNPTOOLS_DOWNLOAD_GRACE_S` | 300 | a download this new is never removed early (a page may still be fetching it); when the folder is full of new files, new matrices and queries are refused instead |
| `SNPTOOLS_DOWNLOAD_MIN_FREE_MB` | 2048 | nothing is written when the disk would keep less free; a tree is still answered |
| `SNPMAIZE_GENOTYPES_MAX_CELLS` | 2e8 | the most genotypes (sites × lines) one `snpmaize_genotypes` call builds (~13 M/s, ~0.28 bytes each gzipped) |
| `SNPTOOLS_DEBUG` | unset | `1` adds the library's stderr to internal-error results |

Every call is one line in the PHP error log (`snpmaize-mcp {"event":"tools/call","tool":...,"ms":...}`),
arguments shortened, no server paths in replies.

## Example

> Which NAM founders carry the teosinte allele of tga1, and what else in the gene looks damaging?

1. `snpmaize_gene {"gene":"tga1"}`: coordinates, 88 sites, the registry entry SC0001 (gold), the TOP/HIGH
   variants (S376F, E68K).
2. `snpmaize_alleles {"founders":true,"sites":["SC0001"]}`: all 26 founders are `ref` (the maize
   asparagine), the alternate is confined to the 7 parviglumis lines.
3. `snpmaize_carriers {"site":"chr4:46652277:C:T"}`: who carries S376F, by subpopulation and country.
4. The `links` open SNPCurate, SNPFunction and SNPGeo on the same gene; the MaizeGDB MCP's
   `maizegdb_record` gives the gene's function and literature.
