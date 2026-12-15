/* =====================================================================
 *  snpapi.js — "API and MCP" page: programmatic access to the Maize SNPToolBox.
 *
 *  Registers itself as the 'snpapi' tool (sidebar: External plugin). A documentation page,
 *  no data of its own. The API comes first: mcp.php answers JSON-RPC 2.0 over HTTP POST, which
 *  any script can call. The same endpoint speaks the Model Context Protocol, so AI assistants
 *  can use it too; that is described second, as an optional layer. Also covers the permalink
 *  routes the tools answer to and the lower-level endpoints the pages call. Keep the method
 *  table and the caps in step with mcp.php tools() and tools/snpq.py CAPS.
 *
 *  Reuses the Help page's styles (SNPHelp.injectCSS, hp-* classes) and adds a few of its own
 *  (api-*) for code blocks. Depends on core.js (SNPToolBox, ICONS, go).
 * ===================================================================== */
const SNPApi = (function () {

  const SITE = 'https://snptoolbox.maizegdb.org/maize/';
  const API_URL = SITE + 'mcp.php';
  const MAIZEGDB_API = 'https://beta.maizegdb.org/api';
  const MAIZEGDB_MCP = 'https://beta.maizegdb.org/mcp';

  function esc(s){ return String(s==null?'':s).replace(/[&<>"']/g, c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c])); }
  function ico(n){ return (typeof ICONS!=='undefined' && ICONS[n]) || ''; }

  /* ---- the methods (MCP "tools"), as mcp.php serves them ---- */
  const METHODS = [
    ['snpmaize_datasets', 'The release, the two variant sets, site-QC codes and rule, line-QC classes, the AI scores and the composite/tier calibration, registry counts, trait keys (GRIN descriptors and published traits), GWAS studies, caps and naming conventions. Call it first when unsure what a field means.', 'none'],
    ['snpmaize_lines', 'Lines matching passport facets, a name query and/or a GRIN or published trait value or range, with facet counts and the trait’s panel-wide distribution.', 'query, pedigree, subpop, country, state, panel, kernel_type, improvement, era, species, trait, trait_value, trait_min, trait_max, limit'],
    ['snpmaize_line', 'One line: passport, every GRIN trait decoded, its published trait values, line QC, NAM founder status, and the curated alleles it carries.', 'line'],
    ['snpmaize_variants', 'The sites of a gene or region with consequence, AI scores, composite, percentile, tier, MAF, max R², carrier counts and site QC; filters; optionally only sites carried by given lines.', 'gene or region, flank, dataset, consequence, tier, qc, min_maf, lines, gene_only, sort, limit'],
    ['snpmaize_gene', 'One gene: coordinates, site counts by QC, class and tier, its TOP/HIGH variants, registry alleles, GWAS hits within 10 kb, and links to SNPFunction, SNPFold, SNPGeo and PanEffect.', 'gene, dataset'],
    ['snpmaize_carriers', 'One site: annotation, genotype counts, carriers with passport, breakdown by subpopulation and country, B73’s genotype, registry entry, and a GRIN or published trait by genotype class.', 'site or curated, ref, alt, dataset, trait, limit'],
    ['snpmaize_curated', 'The SNPCurate registry: one record, or the list filtered by gene, text, mark (gold, silver, white) or role.', 'id, gene, query, mark, role, limit'],
    ['snpmaize_alleles', 'Genotypes of chosen lines (or the 26 NAM founders) at chosen sites, with a favorable-allele call per line for curated sites.', 'lines or founders, sites, dataset'],
    ['snpmaize_similarity', 'Identity-by-state, genome-wide from the precomputed matrix or computed within a gene or region: one line against the panel or a subset (line, optionally lines), or all pairs among named lines (lines alone). In a gene or region it uses usable sites unless qc = all, as SNPCompare does.', 'line, lines, gene, region, flank, mode, sites, qc, top, dataset'],
    ['snpmaize_tree', 'The tree SNPTree builds, as text to take elsewhere: UPGMA (rooted, default) or neighbour-joining, in Newick with line ids as leaves, the leaves’ names and passport, and the pairwise distance matrix (inline for up to 100 lines; for more, CSV and PHYLIP download links that last a day). In a gene or region (up to 10 Mb) the distances come from the genotypes, on usable sites unless qc = all, as on the page; genome-wide they are 1 − the precomputed identity-by-state. Lines: named, the 26 NAM founders, or every line.', 'lines or founders, gene, region, flank, mode, method, qc, sites, matrix, dataset'],
    ['snpmaize_genotypes', 'The genotype table SNPVersity builds, for a gene or region and a set of lines (named, the 26 NAM founders, or every line), as a gzipped VCF download identical to the page’s: every site, with the annotations, AI scores and site QC in INFO. Any region length, up to 200 million genotypes (sites × lines) per call; small requests also answer inline. The link lasts up to a day.', 'gene or region, flank, lines or founders, dataset, vcf'],
    ['snpmaize_structure', 'SNPFold’s per-variant readout for a gene with a structure model: each coding variant’s residue, domain, local pLDDT confidence, secondary structure, IUPred2A disorder and ANCHOR2 binding, the InterProScan sites at that residue, its composite AI score tier and SNPFold’s interpretation; plus the model, its domains and, with tracks, the per-residue values.', 'gene, model, qc, residue, tracks, dataset, limit'],
    ['snpmaize_geo', 'SNPGeo’s numbers, behind its maps: for one site or every site of a gene or region, the lines of each country of origin and each GRIN state within it (total, genotyped, carriers, heterozygotes), carriers over all lines and over genotyped lines, and the alternative-allele frequency; one site also lists each place’s carrier lines.', 'site or curated or gene or region, ref, alt, flank, states, dataset, limit'],
    ['snpmaize_gwas', 'The GWAS studies in GWAS Explorer (published studies and GRIN traits); hits in a gene or region, by study or trait; a study’s top hits genome-wide, by its published threshold or by SimpleM, Bonferroni or FDR (GRIN traits).', 'gene, region, flank, study, trait, significant_only, threshold, alpha, limit'],
  ];

  /* ---- example questions (run in Claude with the MCP server added as a connector) ---- */
  const EXAMPLES = [
    ['Genes and variants', 'What damaging variants are in tga1, and which lines carry the teosinte allele?',
      'snpmaize_gene (tga1) · snpmaize_curated (gene = tga1) · snpmaize_carriers (SC0001)',
      'The gene’s coordinates and site counts, its HIGH-tier missense changes with carriers and MAF, and the published causal N6K change (SC0001) with every line that carries the teosinte allele.'],
    ['Genes and variants', 'Which coding changes does Mo17 carry in y1 that B73 doesn’t?',
      'snpmaize_variants (gene = y1, lines = Mo17, consequence = missense / lof / splice / indel, qc = all)',
      'The non-synonymous sites where Mo17 carries the alternate allele, each with its tier, composite score, site QC and SNPCurate entry where there is one.'],
    ['Comparing lines', 'How similar are B73 and B104, and how many SNPs differ between them in r1 and wus2?',
      'maizegdb_resolve on the MaizeGDB MCP (r1 = Zm00001eb429330, wus2 = Zm00001eb433010) · snpmaize_similarity (lines = B73 and B104, genome-wide, then with gene = each gene) · snpmaize_variants (each gene, lines = B104 and B73)',
      'Genome-wide IBS for the pair, then per gene the IBS and the number of differing sites by class. The gene names are turned into B73 v5 IDs with the MaizeGDB server first.'],
    ['Comparing lines', 'Find a GRIN accession closely related to B73 that has red pericarp.',
      'snpmaize_lines (trait = PERICARP-COLOR, trait_value = Red) · snpmaize_similarity (line = B73, lines = the red-pericarp lines) · snpmaize_line · snpmaize_carriers (SC0019)',
      'The red-pericarp lines ranked by IBS with B73, with passport details and caveats where the pedigree and the genotype disagree.'],
    ['Germplasm and traits', 'Which lines have the heaviest kernels?',
      'snpmaize_lines (trait = KERNEL-WEIGHT-1000, trait_min = 400, then 360)',
      'The panel-wide distribution of 1000-kernel weight and the heaviest lines, with the number of GRIN observations behind each mean and any line-QC flags.'],
    ['Published alleles', 'Does the y1 T344N allele track endosperm color in this panel?',
      'snpmaize_carriers (SC0002, trait = ENDOSPERM-COLOR)',
      'Genotype counts by GRIN endosperm color and allele frequency by subpopulation. A description of the panel, not an association test.'],
    ['GWAS', 'Are there flowering-time GWAS hits on chr10?',
      'snpmaize_gwas (no arguments for the study list, then study = each flowering study with limit = 500, keeping hits where chr = chr10) · maizegdb_region on the MaizeGDB MCP · snpmaize_variants (gene = Zm00001eb418700 for cct1, consequence = missense / lof / splice / indel)',
      'Per-study hit counts and best hits on chr10, the genes under the main peak, and the coding variants of the candidate gene. There is no chromosome filter (regions are capped at 250 kb), so the chr10 hits are picked out of each study’s genome-wide top hits.'],
    ['NAM founders', 'Which NAM founders carry the favorable alleles at y1 T344N and lcyE D70E?',
      'snpmaize_alleles (sites = SC0002, SC0004; founders = true)',
      'The 26 founders split into those carrying both favorable alleles, one, or neither.'],
  ];

  /* ---- permalink routes (what the `links` in every answer use) ---- */
  const ROUTES = [
    ['#snpversity?ds=zmgrin2026_imp&chr=chr4&start=46640000&end=46660000', 'SNPVersity on a region of a dataset'],
    ['#snpfunction/Zm00001eb175150', 'SNPFunction on a gene'],
    ['#snpfold/Zm00001eb175150', 'SNPFold on a gene'],
    ['#snpgeo/Zm00001eb175150', 'SNPGeo on a gene'],
    ['#paneffect/Zm00001eb175150', 'PanEffect on a gene'],
    ['#snpcurate/SC0001', 'One SNPCurate record'],
    ['#snptree', 'SNPTree (it builds from a SNPVersity result; Load data from SNPVersity)'],
    ['#snpcompare', 'SNPCompare (genome-wide similarity, or a region from SNPVersity)'],
    ['#snpcurate/SC0002?lines=ZmG_Mo17', 'A SNPCurate record with chosen lines in its "Your lines" panel'],
    ['#snpgwas/<study id>', 'One GWAS study in GWAS Explorer'],
    ['#snpaccession', 'Accession Explorer'],
  ];

  /* ---- code snippets ---- */
  const SNIP = {
    curlList:
`curl -s -X POST -H 'Content-Type: application/json' ${API_URL} \\
     -d '{"jsonrpc":"2.0","id":1,"method":"tools/list"}'`,
    curlCall:
`curl -s -X POST -H 'Content-Type: application/json' ${API_URL} \\
     -d '{"jsonrpc":"2.0","id":2,"method":"tools/call",
          "params":{"name":"snpmaize_gene","arguments":{"gene":"tga1"}}}'`,
    python:
`import json, urllib.request

URL = "${API_URL}"

def snpmaize(method, **args):
    """Call one Maize SNPToolBox API method and return its JSON answer."""
    body = {"jsonrpc": "2.0", "id": 1, "method": "tools/call",
            "params": {"name": method, "arguments": args}}
    req = urllib.request.Request(URL, json.dumps(body).encode(),
                                 {"Content-Type": "application/json",
                                  "User-Agent": "my-analysis/1.0"})   # see the note below
    with urllib.request.urlopen(req, timeout=90) as r:
        result = json.load(r)["result"]
    answer = result["structuredContent"]
    if result.get("isError"):
        raise RuntimeError(answer["error"]["code"] + ": " + answer["error"]["message"])
    return answer

# the NAM founders' genotypes at two curated carotenoid alleles
a = snpmaize("snpmaize_alleles", founders=True, sites=["SC0002", "SC0004"])
for site in a["sites"]:
    print(site["curated"]["id"], site["curated"]["label"])
    for line, gt in site["genotypes"].items():
        print("   ", line, gt, "favorable:", (site["favorable_carry"] or {}).get(line))`,
    r:
`library(httr2)

snpmaize <- function(method, ...) {
  res <- request("${API_URL}") |>
    req_body_json(list(jsonrpc = "2.0", id = 1, method = "tools/call",
                       params = list(name = method, arguments = list(...)))) |>
    req_timeout(90) |>
    req_perform() |>
    resp_body_json()
  out <- res$result
  if (isTRUE(out$isError)) stop(out$structuredContent$error$message)
  out$structuredContent
}

# lines with red pericarp in GRIN
red <- snpmaize("snpmaize_lines", trait = "PERICARP-COLOR", trait_value = "Red")

# array arguments: use list(), so that a single item is still sent as an array
a <- snpmaize("snpmaize_alleles", founders = TRUE, sites = list("SC0002", "SC0004"))`,
    answer:
`{
  "ok": true,
  "tool": "snpmaize_gene",
  ...                          the method's payload
  "links": {                   permalinks that open the same view on the site
    "snpfunction": "${SITE}#snpfunction/Zm00001eb175150", ...
  },
  "meta": { "release": ..., "seconds": ... }
}`,
    vcf:
`curl -s -X POST ${SITE}processForm.php \\
     --form-string chr=chr4 --form-string start=46647932 --form-string end=46652896 \\
     --form-string dataSet=zmgrin2026_imp \\
     --form-string 'genotypes=["ZmG_B73","ZmG_Mo17"]'
# -> {"status":"success","outFile":"./vcf/snpv_....vcf.gz","variants":88,...}

# download it: the site address plus outFile without the leading ./
curl -s -O ${SITE}vcf/snpv_....vcf.gz`,
    maizegdb:
`curl -s ${MAIZEGDB_API}/v1/records/gene/r1
# -> {"data":{"id":"Zm00001eb429330","attributes":{"symbol":"r1",...},...},...}`,
    claudeCode:
`claude mcp add --transport http snpmaize ${API_URL}
claude mcp add --transport http maizegdb ${MAIZEGDB_MCP}`,
    generic:
`{
  "mcpServers": {
    "snpmaize": { "type": "http", "url": "${API_URL}" },
    "maizegdb": { "type": "http", "url": "${MAIZEGDB_MCP}" }
  }
}`,
  };

  let CODES = [];
  function copyBtn(text, cls){ return `<button class="api-copy${cls?' '+cls:''}" data-copy="${CODES.push(text)-1}" type="button">Copy</button>`; }
  function code(text, label){
    return `<div class="api-code">
      ${label ? `<div class="api-code-h"><span>${esc(label)}</span>${copyBtn(text)}</div>` : copyBtn(text, 'api-copy-float')}
      <pre>${esc(text)}</pre></div>`;
  }
  function urlRow(label, url){
    return `<div class="api-url"><span class="hp-lbl">${esc(label)}</span><code>${esc(url)}</code>${copyBtn(url)}</div>`;
  }

  function injectCSS(){
    if (typeof SNPHelp!=='undefined' && SNPHelp.injectCSS) SNPHelp.injectCSS();
    if (document.getElementById('snpapi-css')) return;
    const s=document.createElement('style'); s.id='snpapi-css';
    s.textContent = `
      .api-code{position:relative;border:1px solid #1f2633;border-radius:10px;background:#141922;margin:10px 0 0;overflow:hidden;max-width:92ch}
      .api-code-h{display:flex;align-items:center;justify-content:space-between;padding:7px 10px 7px 14px;border-bottom:1px solid #263041;font-size:11px;letter-spacing:.06em;text-transform:uppercase;color:#9fb0c8;font-weight:600}
      .api-code pre{margin:0;padding:13px 14px;overflow-x:auto;font-family:var(--mono,'IBM Plex Mono',monospace);font-size:12.3px;line-height:1.6;color:#e6edf6;white-space:pre}
      .api-copy{font-family:inherit;font-size:11px;font-weight:600;color:#cfd9e8;background:#222b3a;border:1px solid #34405a;border-radius:6px;padding:3px 9px;cursor:pointer}
      .api-copy:hover{color:#fff;border-color:#5b6f94}
      .api-copy-float{position:absolute;top:8px;right:8px}
      .api-url{display:flex;align-items:center;gap:10px;flex-wrap:wrap;padding:14px 16px;border:1px solid #e4ecfb;background:var(--blue-50,#f2f6ff);border-radius:12px;margin:0 0 12px;max-width:92ch}
      .api-url code{font-family:var(--mono,'IBM Plex Mono',monospace);font-size:14px;font-weight:600;color:var(--ink,#141922);overflow-wrap:anywhere}
      .api-url .hp-lbl{margin:0;min-width:120px}
      .api-url .api-copy{color:var(--ink,#141922);background:#fff;border-color:#cdd6e6}
      .api-sub{font-family:var(--disp,'Space Grotesk',sans-serif);font-size:16px;color:var(--ink,#141922);margin:22px 0 4px}
      .api-p{max-width:78ch;font-size:13.5px;line-height:1.62;color:#3a465a;margin:6px 0 0}
      .api-p code,.hp-lead code,.hp-fine code,.hp-table code,.hp-faq code,.api-warn code{font-family:var(--mono,'IBM Plex Mono',monospace);font-size:.92em;background:#f1f4f9;border:1px solid #e4e9f1;border-radius:5px;padding:0 4px;color:var(--ink,#141922)}
      .api-ex .api-cat{margin-left:auto;font-size:10.5px;font-weight:700;letter-spacing:.04em;text-transform:uppercase;color:var(--muted,#5b6b83);white-space:nowrap}
      .api-ex summary .hp-chev{margin-left:10px}
      .api-tools td:first-child{white-space:nowrap}
      .api-tools td:last-child{font-family:var(--mono,'IBM Plex Mono',monospace);font-size:11.8px;color:var(--muted,#5b6b83)}
      .api-warn{max-width:78ch;padding:12px 15px;border:1px solid #f0dcbb;background:#fdf6ec;border-radius:10px;font-size:13px;line-height:1.55;color:#5c4415;margin:0 0 14px}
      .api-opt{display:inline-block;font-size:10.5px;font-weight:700;letter-spacing:.06em;text-transform:uppercase;color:#7c3aed;border:1px solid #ddd0fb;background:#f7f3ff;border-radius:999px;padding:3px 9px;align-self:center}
    `;
    document.head.appendChild(s);
  }

  function render(page){
    injectCSS();
    page = page || document.getElementById('page');
    page.className = 'page fade';
    CODES = [];

    const methodRows = METHODS.map(t=>`<tr><td class="hp-mono"><b>${esc(t[0])}</b></td><td>${esc(t[1])}</td><td>${esc(t[2])}</td></tr>`).join('');
    const examples = EXAMPLES.map(e=>`<details class="hp-faq api-ex">
        <summary>${esc(e[1])}<span class="api-cat">${esc(e[0])}</span><span class="hp-chev">${ico('caret')}</span></summary>
        <div><div class="hp-io">
          <div><span class="hp-lbl">API methods called</span>${esc(e[2])}</div>
          <div><span class="hp-lbl">What comes back</span>${esc(e[3])}</div>
        </div></div></details>`).join('');
    const routeRows = ROUTES.map(r=>`<tr><td class="hp-mono">${esc(r[0])}</td><td>${esc(r[1])}</td></tr>`).join('');

    page.innerHTML = `
      <section class="hp-hero">
        <div class="hp-eyebrow">Maize SNPToolBox · Programmatic access · B73 RefGen v5</div>
        <h1>API and MCP</h1>
        <p>The <b>Maize SNPToolBox API</b> answers the questions the pages answer (variants, lines, passport and
           trait data, curated alleles, identity-by-state and GWAS, genotype tables as VCF, trees, protein structure
           context and geographic distribution) as structured JSON over HTTP, for your own
           scripts and pipelines in any language. Answers agree with the pages and carry permalinks back to them.
           The same endpoint also speaks the <b>Model Context Protocol (MCP)</b>, so if you wish, an AI assistant
           such as Claude can call the API for you while you ask your questions in plain language.</p>
        <div class="hp-jump">
          <a href="#api-start">Quick start</a>
          <a href="#api-methods">Methods</a>
          <a href="#api-code">From Python &amp; R</a>
          <a href="#api-answers">Answers &amp; errors</a>
          <a href="#api-conv">Conventions &amp; limits</a>
          <a href="#api-links">Permalinks</a>
          <a href="#api-companion">MaizeGDB API</a>
          <a href="#api-other">Other endpoints</a>
          <a href="#api-mcp">Using it with AI (MCP)</a>
        </div>
      </section>

      <section id="api-start" class="hp-sec">
        <div class="hp-h"><span class="hp-n">01</span><h2>Quick start</h2></div>
        ${urlRow('API endpoint', API_URL)}
        <p class="hp-lead">Send a JSON-RPC 2.0 request in the body of an HTTP <code>POST</code>. Access is
          <b>read-only</b> and needs <b>no account, key or session</b>. There are two calls to know:
          <code>tools/list</code> returns every method with its full argument schema, and <code>tools/call</code>
          runs one method with its arguments. (The methods are called “tools” because the same messages serve
          AI assistants; see <a href="#api-mcp">Using it with AI</a>.)</p>
        <h3 class="api-sub">List the methods</h3>
        ${code(SNIP.curlList, 'shell')}
        <h3 class="api-sub">Call one</h3>
        ${code(SNIP.curlCall, 'shell')}
        <p class="hp-fine">The shell examples are for bash or zsh (macOS, Linux, Git Bash or WSL on Windows). Windows
          PowerShell changes the quoting and line continuations, so the requests arrive malformed there; on Windows, use
          Git Bash or WSL, or the Python and R wrappers below.</p>
        <p class="hp-fine">The API covers the MaizeGDB GRIN-linked 2026 release: 933 lines, each a USDA GRIN accession,
          called at about 46 million B73 v5 sites, with AI damage scores, site QC, GRIN passport and trait data, 372 published traits, the
          SNPCurate registry, identity-by-state and the published GWAS.</p>
      </section>

      <section id="api-methods" class="hp-sec">
        <div class="hp-h"><span class="hp-n">02</span><h2>Methods</h2></div>
        <p class="hp-lead">Fourteen read-only methods. Pass the name as <code>params.name</code> and the arguments as
          <code>params.arguments</code>. The types, allowed values and descriptions of every argument come back from
          <code>tools/list</code>.</p>
        <div class="hp-tablewrap"><table class="hp-table api-tools">
          <thead><tr><th>Method</th><th>What it answers</th><th>Main arguments</th></tr></thead>
          <tbody>${methodRows}</tbody></table></div>
      </section>

      <section id="api-code" class="hp-sec">
        <div class="hp-h"><span class="hp-n">03</span><h2>From Python &amp; R</h2></div>
        <p class="hp-lead">A small wrapper is all you need: build the request, POST it, and read
          <code>result.structuredContent</code>.</p>
        <h3 class="api-sub">Python (standard library only)</h3>
        ${code(SNIP.python, 'python')}
        <h3 class="api-sub">R (httr2)</h3>
        ${code(SNIP.r, 'r')}
        <p class="hp-fine">maizegdb.org refuses Python's default User-Agent (HTTP 403); set your own, as above. curl and
          R's httr2 send one already.</p>
        <p class="hp-fine">A few calls run at once on the server, so please send calls from a script one after another
          rather than in large parallel bursts.</p>
      </section>

      <section id="api-answers" class="hp-sec">
        <div class="hp-h"><span class="hp-n">04</span><h2>Answers &amp; errors</h2></div>
        <p class="hp-lead">The JSON-RPC <code>result</code> holds the answer twice: as JSON in
          <code>structuredContent</code>, and as the same text in <code>content[0].text</code>. Every answer has
          <code>ok</code>, <code>tool</code> (the method), the payload, <code>links</code> and <code>meta</code>
          (release, seconds).</p>
        ${code(SNIP.answer, 'result.structuredContent')}
        <p class="api-p">An expected failure comes back with <code>isError: true</code> and
          <code>error.code</code> set to one of <code>invalid_params</code>, <code>not_found</code>,
          <code>too_large</code>, <code>unavailable</code>, <code>timeout</code> or <code>busy</code>, with a message that
          says what to change. <code>busy</code> carries <code>retry_after_s</code>; wait that long and try again.
          A malformed request (bad JSON, an unknown method) gets a standard JSON-RPC <code>error</code> instead of a
          <code>result</code>.</p>
        <h3 class="api-sub">Protocol details</h3>
        <p class="api-p">Batches of up to 20 requests in one JSON array are answered as a batch. Request bodies are capped
          at 256 KB. A request with no <code>id</code> is a notification and gets HTTP 202 with no body. A
          <code>GET</code> on the endpoint returns a short plain-text description. CORS is open, so a web page can call
          the API directly.</p>
      </section>

      <section id="api-conv" class="hp-sec">
        <div class="hp-h"><span class="hp-n">05</span><h2>Conventions &amp; limits</h2></div>
        <dl class="hp-gloss">
          <div class="hp-gl"><dt>Coordinates</dt><dd>1-based and inclusive on B73 v5 (Zm-B73-REFERENCE-NAM-5.0), chromosomes chr1 to chr10. A region is written chr4:46640000-46660000 (commas allowed); a site is chr:pos or chr:pos:ref:alt.</dd></div>
          <div class="hp-gl"><dt>Genes</dt><dd>B73 v5 gene model IDs (Zm00001eb175150). A transcript ID, or a symbol in the SNPCurate registry such as tga1 or su1, is also accepted. Resolve other gene names with the MaizeGDB API first (see below).</dd></div>
          <div class="hp-gl"><dt>Lines</dt><dd>By ID (ZmG_B73), name (B73, Mo17, CML 103), GRIN accession (PI 550473) or genotype ID (ZmG:B73).</dd></div>
          <div class="hp-gl"><dt>Variant sets</dt><dd>dataset = zmgrin2026_imp (Imputed, the default: every line called at every site) or zmgrin2026_hq (the High Quality subset of the same sites).</dd></div>
          <div class="hp-gl"><dt>Genotypes</dt><dd>Reported as ref, het, alt or missing.</dd></div>
          <div class="hp-gl"><dt>Site QC</dt><dd>By default variant lists use usable sites (PASS or HET_ELEVATED); qc = pass or all narrows or widens that. Similarity and trees use usable sites by default, as SNPCompare and SNPTree do (qc = all for every site). The VCF from snpmaize_genotypes keeps every site with SITEQC in INFO. snpmaize_geo counts every site, as SNPGeo does. snpmaize_datasets returns the codes and the rule.</dd></div>
          <div class="hp-gl"><dt>Caps per call</dt><dd>Regions up to 250,000 bp (genes up to 1 Mb for the gene summary, 10 Mb for a tree), flank up to 50,000 bp, 500 rows, 100 lines (a tree takes any number), 50 sites, 200 carrier names, 100 similar lines. Genotypes: any region length, up to 200 million genotypes (sites × lines) per call; inline tables up to 20,000.</dd></div>
          <div class="hp-gl"><dt>Downloads</dt><dd>snpmaize_genotypes and large snpmaize_tree matrices return download links, not inline data. A file lasts up to 24 hours and may be removed sooner when the server needs room, so download it soon. When the server is short of room, the answer says so in place of the link; a tree is still returned.</dd></div>
          <div class="hp-gl"><dt>Truncated answers</dt><dd>Counts in an answer always cover the whole window, even when the rows are cut; truncated: true says rows were left out. Narrow the window or filter to see them.</dd></div>
          <div class="hp-gl"><dt>Time</dt><dd>A call stops after about a minute and answers timeout. Smaller regions and fewer lines answer faster.</dd></div>
        </dl>
        <div class="api-warn" style="margin-top:16px"><b>Interpreting results.</b> Damage scores and tiers are predictions
          about protein and sequence conservation, not phenotypes; a known causal change need not score as damaging.
          Trait means by genotype describe this panel and are not association tests. The published GWAS results come from their
          own panels (NAM RILs, for example), not from the lines here; the GRIN-trait GWAS were run on this release’s
          MAP and WiDiv lines, and report a saddlepoint-corrected p (p_spa) rather than p.</div>
      </section>

      <section id="api-links" class="hp-sec">
        <div class="hp-h"><span class="hp-n">06</span><h2>Permalinks</h2></div>
        <p class="hp-lead">Each tool opens on one thing from the part of the URL after <code>#</code>. These are the
          links the API puts in <code>links</code>, and you can build them yourself: append one to
          <code>${esc(SITE)}</code>.</p>
        <div class="hp-tablewrap"><table class="hp-table">
          <thead><tr><th>Link</th><th>Opens</th></tr></thead>
          <tbody>${routeRows}</tbody></table></div>
        <p>Accession Explorer's link is under <code>snpaccession</code>. Until the next release it is also under its
          former key, <code>snptrait</code>; read <code>snpaccession</code>.</p>
      </section>

      <section id="api-companion" class="hp-sec">
        <div class="hp-h"><span class="hp-n">07</span><h2>The companion MaizeGDB API</h2></div>
        <p class="hp-lead">The SNPToolBox API holds variants, lines and traits. Gene records, gene names, sequences,
          expression, GO terms, QTL and literature live at MaizeGDB, which has its own API and MCP server. Use it to
          turn a gene name such as “r1” or “wus2” into a B73 v5 gene model ID, then ask for that gene’s
          variants here.</p>
        ${urlRow('MaizeGDB API', MAIZEGDB_API)}
        ${urlRow('MaizeGDB MCP', MAIZEGDB_MCP)}
        <p class="api-p">A gene record accepts a gene model ID, a classical symbol (r1, cct1), a full gene name or a
          synonym, and its <code>data.id</code> is the B73 v5 gene model ID to use here:</p>
        ${code(SNIP.maizegdb, 'shell')}
        <p class="hp-fine">maizegdb.org refuses Python's default User-Agent (HTTP 403); from Python, set your own, as in the
          <a href="#api-code">Python example</a>. curl and R's httr2 send one already.</p>
        <p class="api-p">Gene names and synonyms are curated from the literature, so they are not always one-to-one: a
          name can be used for more than one gene. Check the <code>symbol</code> and <code>full_name</code> that come back before you use the ID,
          and once you know the gene you mean, use its gene model ID. A name that matches no symbol or synonym returns
          404; search for it on the MaizeGDB site (or with <code>maizegdb_search</code> on the MaizeGDB MCP) and choose
          among the genes it finds.</p>
      </section>

      <section id="api-other" class="hp-sec">
        <div class="hp-h"><span class="hp-n">08</span><h2>Other endpoints</h2></div>
        <div class="api-warn">These are the endpoints the pages themselves call. They are not versioned and may change
          with the pages; for anything you rely on, use the API above.</div>
        <div class="hp-tablewrap"><table class="hp-table">
          <thead><tr><th>Endpoint</th><th>Request</th><th>Returns</th></tr></thead>
          <tbody>
            <tr><td class="hp-mono"><b>processForm.php</b></td>
              <td>POST form fields <code>chr</code>, <code>start</code>, <code>end</code>, <code>dataSet</code> (zmgrin2026_imp or zmgrin2026_hq) and <code>genotypes</code> (a JSON array of line IDs such as ZmG_B73)</td>
              <td>JSON with <code>status</code>, <code>outFile</code> (the path of a gzip-compressed VCF relative to the site; download it from <code>${esc(SITE)}</code> plus that path without the leading <code>./</code>) and <code>variants</code>. This is how SNPVersity builds its VCF. The file is kept for 24 hours, or less when the server needs room. When the server's download folder is full, it answers <code>status: error</code> with <code>busy: true</code>; try again in a few minutes. For scripts, <code>snpmaize_genotypes</code> returns the same VCF and is the stable route.</td></tr>
            <tr><td class="hp-mono"><b>lookupGeneModel.php</b></td>
              <td>GET <code>?geneModelId=Zm00001eb175150</code></td>
              <td>JSON with <code>chromosome</code>, <code>start</code>, <code>end</code> and <code>ID</code>; an unknown ID returns <code>"id":"empty"</code>.</td></tr>
            <tr><td class="hp-mono"><b>ibsCompare.php</b></td>
              <td>GET <code>?focal=ZmG_B73&amp;dataset=zmgrin2026</code>, optionally <code>&amp;sites=snp</code>; <code>?tree=nj</code> or <code>upgma</code> for a tree</td>
              <td>The focal line’s genome-wide identity-by-state with every other line (<code>similarity</code> 0 to 1, <code>missing</code> in percent), or the precomputed genome-wide Newick tree.</td></tr>
          </tbody></table></div>
        ${code(SNIP.vcf, 'shell: build a VCF for two lines over tga1')}
      </section>

      <section id="api-mcp" class="hp-sec">
        <div class="hp-h"><span class="hp-n">09</span><h2>Using it with AI (MCP)</h2><span class="api-opt">Optional</span></div>
        <p class="hp-lead">If you would rather ask questions in plain language than write calls, connect an AI assistant
          to the API. The API endpoint is also a Model Context Protocol server (Streamable HTTP, stateless, no
          authentication; server name <code>snpmaize</code>), so the assistant can see the methods, choose which to
          call, read the answers and cite the permalinks. Nothing changes on the API side: the assistant makes the
          same calls you would. Add the MaizeGDB MCP server as well so the assistant can resolve gene names.</p>
        ${urlRow('MCP server', API_URL)}

        <h3 class="api-sub">Claude (claude.ai or the desktop app)</h3>
        <p class="api-p">Open <b>Settings → Connectors</b>, choose <b>Add custom connector</b>, name it
          <code>snpmaize</code> and paste the URL above. Add <code>${esc(MAIZEGDB_MCP)}</code> the same way. Then ask
          questions in any chat with the connectors turned on; starting with “Using the SNPToolBox MCP, …” makes the
          assistant reach for it.</p>
        <h3 class="api-sub">Claude Code</h3>
        ${code(SNIP.claudeCode, 'terminal')}
        <h3 class="api-sub">Other MCP clients</h3>
        <p class="api-p">Any client that supports remote (HTTP) MCP servers, such as Cursor, VS Code or your own agent,
          needs only the URL. Many read a configuration like this:</p>
        ${code(SNIP.generic, 'mcp.json')}

        <h3 class="api-sub">Example questions</h3>
        <p class="api-p" style="margin-bottom:12px">Questions typed in plain language into Claude with both servers
          connected, with the API methods the assistant called and what its answer contained. Answers are built only from
          what the servers return and end with the permalinks, so you can check them on the site.</p>
        <div class="hp-faqs">${examples}</div>
        <p class="hp-fine">An assistant can misread an answer, just as a person can. Treat its reply as a summary of the
          API results, and follow the permalinks to confirm anything you rely on.</p>
      </section>

      <section class="hp-foot">
        <div>
          <b>Full reference</b>
          <p>Every argument and its allowed values: send <code>tools/list</code>, or read the technical notes.</p>
        </div>
        <div class="hp-foot-btns">
          <a class="hp-open" href="${esc(SITE)}MCP.md" target="_blank" rel="noopener">Technical notes ${ico('caret')}</a>
          <a class="hp-open ghost" href="${esc(MAIZEGDB_API)}" target="_blank" rel="noopener">MaizeGDB API ${ico('caret')}</a>
          <button class="hp-open ghost" onclick="go('snpversity')">Open SNPVersity ${ico('caret')}</button>
        </div>
      </section>`;

    page.querySelectorAll('.hp-jump a, .hp-lead a[href="#api-mcp"], .hp-fine a[href="#api-code"]').forEach(a=>{
      a.addEventListener('click', e=>{
        const t=document.querySelector(a.getAttribute('href')); if(!t) return;
        e.preventDefault(); t.scrollIntoView({behavior:'smooth', block:'start'});
      });
    });
    page.querySelectorAll('.api-copy').forEach(b=>{
      b.addEventListener('click', ()=>{
        const text = CODES[+b.getAttribute('data-copy')];
        const done = ok=>{ const t=b.textContent; b.textContent = ok ? 'Copied' : 'Select and copy'; setTimeout(()=>{ b.textContent=t; }, 1400); };
        if (navigator.clipboard && navigator.clipboard.writeText) navigator.clipboard.writeText(text).then(()=>done(true), ()=>done(false));
        else done(false);
      });
    });
  }

  if (typeof SNPToolBox!=='undefined') SNPToolBox.register('snpapi', { render });
  return { render };
})();
if (typeof window!=='undefined') window.SNPApi = SNPApi;
