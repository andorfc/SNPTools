/* run_scenarios.js <siteRoot> <outDir> -- end-to-end checks of Accession Explorer and SNPGeo
 * on the zmgrin2026_imp dataset (the only set offered in the initial release); writes results.json, map PNG/SVG renders
 * (the app's own geoBuildExportSVG() output, rasterised with resvg) and static
 * HTML snapshots of the rendered pages. */
const fs = require('fs'), path = require('path');
const {Resvg} = require('@resvg/resvg-js');
const {openSite} = require('./ui_harness');
const [,, ROOT, OUT] = process.argv;
fs.mkdirSync(OUT, {recursive: true});
const R = {};

function snapshot(site, name, title){
  const w = site.window, d = w.document;
  const css = ['css/main.css', 'css/paneffect-native.css'].map(f => fs.readFileSync(path.join(ROOT, f), 'utf8')).join('\n');
  const inj = [...d.querySelectorAll('style')].map(s => s.textContent).join('\n');
  const body = d.body.cloneNode(true);
  body.querySelectorAll('script').forEach(s => s.remove());
  const html = `<!DOCTYPE html><html><head><meta charset="utf-8"><title>${title}</title>
<!-- Static DOM snapshot produced by harness/run_scenarios.js (jsdom); scripts removed. -->
<style>${css}\n${inj}</style></head>${body.outerHTML}</html>`;
  fs.writeFileSync(path.join(OUT, name + '.html'), html);
}
function mapPNG(site, name){
  const built = site.$eval('geoBuildExportSVG()');
  if (!built) return null;
  const str = new site.window.XMLSerializer().serializeToString(built.svg);
  fs.writeFileSync(path.join(OUT, name + '.svg'), str);
  const png = new Resvg(str, {fitTo: {mode: 'zoom', value: 2}, font: {loadSystemFonts: true}, background: '#ffffff'}).render().asPng();
  fs.writeFileSync(path.join(OUT, name + '.png'), png);
  return {w: built.W, h: built.H, bytes: png.length};
}
/* SNPVersity annotation columns as rendered: header labels + status, and per column the
   number of body cells with a value (every page of the current filter, via rowHTML). */
function annotStats(site){
  return site.$eval(`(()=>{
    const th=[...document.querySelectorAll('#rtBody table.vcf thead th')].map(t=>t.textContent.trim());
    const cols=[...document.querySelectorAll('#rtBody table.vcf thead th[data-col]')].map(t=>({key:t.dataset.col, label:t.textContent.trim(), status:t.dataset.status}));
    const first=th.indexOf('Gene model');
    const host=document.createElement('tbody');
    host.innerHTML=tableView(S.results.rows).fr.map(r=>rowHTML(r)).join('');
    const filled={}, decimals={}, sample={};
    cols.forEach((c,j)=>{ let n=0, d=0; const ex=[]; host.querySelectorAll('tr').forEach(tr=>{ const td=tr.children[first+j];
      const v=td?td.textContent.trim():''; if(v && !/^(—|N\\/A|NA|\\.|intergenic)$/.test(v)){ n++;
        if(/^-?[0-9.]+$/.test(v)){ d=Math.max(d,(v.split('.')[1]||'').length); if(ex.length<5) ex.push(v); } } });
      filled[c.key]=n; decimals[c.key]=d; sample[c.key]=ex; });
    return {dataset:S.dataset, headers:th.slice(0, first+cols.length), cols, rows:S.results.rows.length, filled, decimals, sample,
            fields:Data.annotationFields(S.dataset).map(f=>({key:f.key, label:f.label, status:f.status})),
            cellsPerRow:host.querySelector('tr') ? host.querySelector('tr').children.length : 0, headerCells:document.querySelectorAll('#rtBody table.vcf thead th').length,
            note:(document.getElementById('annotNote')||{}).textContent||''};
  })()`);
}
/* A temporary site root of symlinks to everything in ROOT but one file of js/ (to test a page
   without an optional data file). Cleaned up by unlinking each link, never a recursive delete. */
function rootWithout(root, jsFile){
  const os = require('os'), abs = path.resolve(root);
  const tmp = fs.mkdtempSync(path.join(os.tmpdir(), 'snpt-without-'));
  for (const e of fs.readdirSync(abs)) if (e !== 'js') fs.symlinkSync(path.join(abs, e), path.join(tmp, e));
  fs.mkdirSync(path.join(tmp, 'js'));
  for (const e of fs.readdirSync(path.join(abs, 'js'))) if (e !== jsFile) fs.symlinkSync(path.join(abs, 'js', e), path.join(tmp, 'js', e));
  return {dir: tmp, cleanup(){
    const js = path.join(tmp, 'js');
    if (fs.existsSync(js)){ for (const e of fs.readdirSync(js)) fs.unlinkSync(path.join(js, e)); fs.rmdirSync(js); }
    for (const e of fs.readdirSync(tmp)) fs.unlinkSync(path.join(tmp, e));
    fs.rmdirSync(tmp);
  }};
}
async function until(site, expr, ms = 8000){
  const t0 = Date.now();
  while (Date.now() - t0 < ms){ if (site.$eval(expr)) return true; await site.wait(50); }
  return false;
}

(async () => {
  const site = await openSite(ROOT);
  const $ = site.$eval;
  /* which zmgrin2026 stores are installed: the 3,495-site demo store or a full chromosome */
  try {
    R.store = JSON.parse(require('child_process').execFileSync(process.env.PYTHON_PATH || 'python3', ['-c',
      'import h5py,json,glob,os,sys\nr={}\nfor f in sorted(glob.glob(sys.argv[1]+"/hdf5/grin2026/zmgrin2026_chr*_impute.h5")):\n  h=h5py.File(f,"r"); r[os.path.basename(f).split("_")[1]]=int(h["POS"].shape[0]); h.close()\nprint(json.dumps(r))', ROOT]).toString());
  } catch (e) { R.store = {error: String(e.message || e).slice(0, 200)}; }
  R.load = {registry: $('Object.keys(SNPToolBox.registry)'), nav: $('[...document.querySelectorAll("#nav .navitem")].map(b=>b.textContent.trim().replace(/\\s+/g," "))'),
            datasets: $('Data.datasets().map(d=>d.id)'), zmgrinN: $('Data.accessionsFor("zmgrin2026_imp").length'),
            otherFamilies: $('Object.keys(window.SNP_CATALOG.families)'),
            defaultDataset: $('S.dataset')};   // initial release: zmgrin2026_imp only (MaizeGDB 2026 commented out)

  /* ---------- Accession Explorer ---------- */
  $('S.dataset="zmgrin2026_imp"; go("snpaccession")');
  const T = R.snptrait = {};
  T.header = $('document.querySelector("#page h2").textContent');
  T.schemaGroupBy = $('TRAIT.schema.groupBy'); T.hasMeta = $('TRAIT.hasMeta'); T.rows = $('TRAIT.rows.length');
  T.facetKeys = $('TRAIT.schema.facets.map(f=>f[0])');
  T.facetCounts = $('JSON.parse(JSON.stringify(facetCounts(traitVisible())))');
  T.domGroups = $('[...document.querySelectorAll("#traitGrid .tg-head b")].map(b=>b.textContent)');
  T.domFacetBlocks = $('document.querySelectorAll("#traitFacets .facet-block").length');
  T.statusInitial = $('document.getElementById("traitStatus").textContent');
  snapshot(site, 'snptrait_initial', 'Accession Explorer - zmgrin2026_imp (initial)');
  $('traitToggleFacet("subpop","SS",true); traitToggleFacet("inAmes282","yes",true); traitToggleFacet("kernelType","Dent",true)');
  T.filterSS_Ames_Dent = $('traitVisible().map(r=>r.id).sort()');
  T.domRowsFiltered = $('document.querySelectorAll("#traitGrid tbody tr").length');
  T.statusFiltered = $('document.getElementById("traitStatus").textContent');
  /* OR within a section, AND between sections: each section is counted under the OTHER
     sections' filters, so ticking SS leaves the other subpopulations listed (+n) */
  T.facetsWhileFiltered = $('JSON.parse(JSON.stringify(traitFacetCounts()))');
  T.subpopListed = $('[...document.querySelectorAll(\'[data-facet="subpop"] .facet-row .fv\')].map(e=>e.textContent)');
  $('traitToggleFacet("subpop","NSS",true)');
  T.filterSSorNSS_Ames_Dent = $('traitVisible().map(r=>r.id).sort()');
  $('traitToggleFacet("subpop","NSS",false)');
  $('TRAIT.q="iowa"; traitRenderTable(); traitRenderFacets(); traitStatus()');
  T.filterPlusIowa = $('traitVisible().map(r=>r.id).sort()');
  T.statusIowa = $('document.getElementById("traitStatus").textContent');
  // numeric range facet from data/traits/zmgrin2026.traits.json (lazy-loaded)
  $('TRAIT.q=""; traitClearFacets()');
  await until(site, 'traitSideFile() && traitSideFile()!=="loading"');
  T.rangeTraits = $('traitNumericTraits().length');
  $('traitAddRange("KERNEL-WEIGHT-1000", 250, 300)');
  T.rangeKW = $('traitVisible().map(r=>r.id).sort()');
  T.rangeKWHeader = $('[...document.querySelectorAll("#traitGrid thead th")].map(t=>t.textContent).filter(t=>/mean/.test(t))[0]||null');
  T.rangeKWStatus = $('document.getElementById("traitStatus").textContent');
  $('traitToggleFacet("panel","Ames282",true)');
  T.rangeKW_Ames = $('traitVisible().length');
  snapshot(site, 'snptrait_range', 'Accession Explorer - 1000-kernel weight 250-300 g x MAP');
  $('traitClearFacets(); traitToggleFacet("subpop","SS",true); traitToggleFacet("inAmes282","yes",true); traitToggleFacet("kernelType","Dent",true)');
  $('TRAIT.q=""; traitSelectVisible(true)');
  T.selectedAfterSelectVisible = $('TRAIT.selected.size');
  T.runbar = $('document.getElementById("traitRunbar").textContent.replace(/\\s+/g," ").trim()');
  snapshot(site, 'snptrait_filtered', 'Accession Explorer - SS x MAP x Dent');
  $('traitSendToVersity()'); await site.wait(300);
  T.handoff = {tool: $('S.tool'), selected: $('S.selected.size'), dataset: $('S.dataset')};
  /* the Send dialog, as in GWAS Explorer: replace pre-ticked; "add" keeps SNPVersity's
     selection (here 5 lines Accession Explorer has not selected, so add and replace differ) and adds
     the Accession Explorer lines to it */
  $('go("snpaccession"); S.selected=new Set(Data.accessionsFor("zmgrin2026_imp").map(a=>a.id).filter(id=>!TRAIT.selected.has(id)).slice(0,5)); traitRenderRunbar()');
  T.dialogBefore = {versity: $('[...S.selected].sort()'), trait: $('[...TRAIT.selected].sort()'),
                    button: $('[...document.querySelectorAll("#traitRunbar button")].map(b=>b.textContent.trim()).find(t=>/SNPVersity/.test(t))')};
  $('[...document.querySelectorAll("#traitRunbar button")].find(b=>/SNPVersity/.test(b.textContent)).click()');
  T.dialog = {open: $('!!document.querySelector("#traitSendDlg .trait-send")'), text: $('document.querySelector(".trait-send").textContent.replace(/\\s+/g," ").trim()'),
              replace: $('document.getElementById("traitSendReplace").checked'), add: $('document.getElementById("traitSendAdd").checked')};
  $('document.getElementById("traitSendAdd").click()');
  T.dialog.afterAdd = {replace: $('document.getElementById("traitSendReplace").checked'), add: $('document.getElementById("traitSendAdd").checked'),
                       sendDisabled: $('document.getElementById("traitSendGo").disabled')};
  snapshot(site, 'snptrait_send_dialog', 'Accession Explorer - Send to SNPVersity (add to the current selection)');
  $('document.getElementById("traitSendGo").click()'); await site.wait(300);
  T.handoffAdd = {tool: $('S.tool'), dialogClosed: $('!document.getElementById("traitSendDlg")'), selected: $('[...S.selected].sort()'),
                  banner: $('(document.getElementById("inboundBanner")||{}).textContent||""').replace(/\s+/g, ' ').trim().slice(0, 300)};
  /* A family without a generated schema falls back to the neutral schema: no listed dataset
     lacks one while only the GRIN-linked set is offered, so the MaizeGDB 2026 case is off.
  $('S.dataset="mgdb2026_hq"; go("snpaccession")');
  T.mgdb2026 = {groupBy: $('TRAIT.schema.groupBy'), facets: $('TRAIT.schema.facets.map(f=>f[0])'), rows: $('TRAIT.rows.length'), header: $('document.querySelector("#page h2").textContent')};
  */

  /* ---------- SNPVersity step 3: quick picks, the Accession Explorer drawer, a pasted list ----------
     Step 3 shows the selection (count, panel mix, chips) with one-click picks and a pasted or
     uploaded list; "Browse & filter lines…" opens Accession Explorer over the page on a draft of the
     selection (TraitDrawer). check_snptrait.py recomputes every expected set from the catalogue. */
  {
    const Q = R.step3 = {};
    // the Accession Explorer page's own selection, which the drawer must leave alone
    $('go("snpaccession"); traitClearFacets(); TRAIT.q=""; TRAIT.onlySel=false; TRAIT.selected=new Set(["ZmG_B73"]); traitRenderTable()');
    Q.pageSel = $('[...TRAIT.selected]');
    $('S.selected=new Set(Data.defaultSelectionFor("zmgrin2026_imp")); go("snpversity")'); await site.wait(100);
    Q.before = $('[...S.selected].sort()');
    Q.initial = {count: $('document.getElementById("selCount").textContent'), oldPicker: $('!!document.getElementById("accList")'),
                 picks: $('[...document.querySelectorAll("#accPicks .qbtn")].map(b=>[b.textContent.replace(/\\s+/g," ").trim(), b.classList.contains("on")])'),
                 mix: $('(document.querySelector(".acc2-legend")||{}).textContent||""').replace(/\s+/g, ' ').trim()};
    snapshot(site, 'snpversity_step3', 'SNPVersity - step 3: selection summary and quick picks');
    // a quick pick replaces the selection and offers Undo
    $('applyPick("inAmes282")');
    Q.pick = {selected: $('[...S.selected].sort()'), on: $('[...document.querySelectorAll("#accPicks .qbtn.on")].map(b=>b.textContent.replace(/\\s+/g," ").trim())'),
              say: $('document.getElementById("accSay").textContent').replace(/\s+/g, ' ').trim()};
    $('document.querySelector("#accSay .ho-undo").click()');
    Q.undo = $('[...S.selected].sort()');
    // the drawer: Accession Explorer on a draft of the selection; Apply writes it back
    $('openLineSelector()');
    Q.drawer = {open: $('!!document.querySelector("#traitDrawer .tdr")'), mode: $('TRAIT.mode'), draft: $('[...TRAIT.selected].sort()'),
                facetBlocks: $('document.querySelectorAll("#traitDrawer .facet-block").length')};
    $('traitToggleFacet("subpop","SS",true); traitToggleFacet("inAmes282","yes",true); traitToggleFacet("kernelType","Dent",true); traitSelectVisible(true)');
    Q.drawer.visible = $('traitVisible().map(r=>r.id).sort()');
    Q.drawer.foot = $('document.getElementById("tdrFoot").textContent').replace(/\s+/g, ' ').trim();
    snapshot(site, 'snpversity_drawer', 'SNPVersity - Browse & filter lines (Accession Explorer drawer)');
    $('document.getElementById("tdrApply").click()');
    Q.applied = {selected: $('[...S.selected].sort()'), closed: $('!document.getElementById("traitDrawer")'), mode: $('TRAIT.mode'),
                 say: $('document.getElementById("accSay").textContent').replace(/\s+/g, ' ').trim()};
    // Escape cancels; the drawer keeps its own filters for the next opening
    $('openLineSelector()');
    Q.reopenFilters = $('[...(TRAIT.facets.subpop||[])]');
    $('traitSelectGroup("WiDiv",true); document.dispatchEvent(new window.KeyboardEvent("keydown",{key:"Escape"}))');
    Q.afterCancel = {selected: $('[...S.selected].sort()'), closed: $('!document.getElementById("traitDrawer")')};
    $('go("snpaccession")');
    Q.pageAfter = {selected: $('[...TRAIT.selected]'), filtered: $('Object.values(TRAIT.facets).some(x=>x.size)')};
    // a pasted list: GRIN accession numbers and line names resolve
    $('go("snpversity")'); await site.wait(100);
    $('Handoff.setMode("replace"); applyAccList("PI 550473\\nMo17\\nnot-a-line", "pasted list")');
    Q.paste = {selected: $('[...S.selected].sort()'), unmatched: $('[...document.querySelectorAll("#uplReport li .mono")].map(e=>e.textContent)')};
    $('Handoff.setMode("add")');
  }

  /* ---------- the top bar's selection chip ----------
     SNPVersity's selection in every tool; it opens the same drawer. Outside SNPVersity, Apply
     sets the selection and a toast offers Undo. On the Accession Explorer page the page's nodes wait
     outside the document while the drawer (same element ids) is open. */
  {
    const C = R.chip = {};
    $('S.selected=new Set(Data.defaultSelectionFor("zmgrin2026_imp")); go("snpgeo")');
    C.onGeo = $('document.getElementById("selChipN").textContent');
    $('document.getElementById("selChip").click()');
    C.open = {drawer: $('!!document.querySelector("#traitDrawer .tdr")'), title: $('document.getElementById("tdrTitle").textContent'), draft: $('TRAIT.selected.size')};
    $('traitClearFacets(); TRAIT.onlySel=false; traitSelectGroup("Other GRIN", true); document.getElementById("tdrApply").click()');
    C.applied = {n: $('S.selected.size'), chip: $('document.getElementById("selChipN").textContent'), tool: $('S.tool'),
                 toast: $('document.getElementById("snpToast").textContent').replace(/\s+/g, ' ').trim()};
    $('[...document.querySelectorAll("#snpToast button.act")].find(b=>b.textContent==="Undo").click()');
    C.undone = {n: $('S.selected.size'), chip: $('document.getElementById("selChipN").textContent')};
    $('go("snpaccession")');
    $('document.getElementById("selChip").click()');
    C.onTrait = {grids: $('document.querySelectorAll("#traitGrid").length'), pageSetAside: $('!document.querySelector("#page #traitGrid")')};
    $('TraitDrawer.close(false)');
    C.traitBack = $('!!document.querySelector("#page #traitGrid")');
  }

  /* ---------- Help page ---------- */
  $('openHelp()'); await site.wait(150);
  R.help = {hasSNPGeo: $('/SNPGeo/.test(document.getElementById("page").textContent)'),
            traitLive: $('(()=>{const t=document.getElementById("page").textContent; return /Select lines by passport and trait metadata/.test(t);})()')};

  /* ---------- SNPGeo: gene search ---------- */
  $('S.dataset="zmgrin2026_imp"; S.geoInput=null; go("snpgeo")');
  const G = R.snpgeo_gene = {};
  G.emptyState = $('document.getElementById("geoGeneInput").value');
  $('document.getElementById("geoGeneInput").value="Zm00001eb374090"');
  await $('geoLookupGene()');
  G.status = $('(document.getElementById("geoLookupStatus")||{}).textContent');
  await until(site, 'GEO.rows && GEO.rows.length && document.querySelector("#geoMap svg")');
  await site.wait(300);
  G.header = $('document.querySelector(".page .card .n").textContent');
  G.coverage = $('[...document.querySelectorAll(".page .card")].map(c=>c.textContent).find(t=>/genotyped/.test(t)).replace(/\\s+/g," ").trim()');
  G.nRows = $('GEO.rows.length'); G.nAccs = $('GEO.accs.length'); G.gtsType = $('Object.prototype.toString.call(GEO.rows[0].gts)');
  G.view = $('geoView()'); G.admin1Paths = $('document.querySelectorAll("#geoMap path.admin1").length');
  G.tableRows = $('document.querySelectorAll("#geoTable tbody tr").length');
  G.tableHead = $('[...document.querySelectorAll("#geoTable thead th")].map(t=>t.textContent.trim())');
  // pick the site with the most carriers below half of the called samples for display
  G.pick = $(`(()=>{let best=-1,bi=0; GEO.rows.forEach((r,i)=>{let c=0,n=0; for(const g of r.gts){ if(g!==3){n++; if(g>0)c++;} } const f=c/n; if(f<0.5 && c>best){best=c;bi=i;} }); return {idx:bi, pos:GEO.rows[bi].pos, carriers:best};})()`);
  $(`geoSelectSnp(${G.pick.idx})`); await site.wait(100);
  G.overview = $('[...document.querySelectorAll("#geoDetail tbody tr")].slice(0,8).map(tr=>[...tr.children].map(td=>td.textContent.trim()))');
  // the default view is Reference <-> Alternative (carriers among called)
  G.defaultMode = $('GEO.colorMode');
  G.modeSelects = $('[...document.querySelectorAll(".geo-mode-sel")].map(s=>[...s.options].map(o=>o.value))');
  G.pngNA_refalt = mapPNG(site, 'snpgeo_gene_Zm00001eb374090_NA_refalt');
  $('geoSetColorMode("freq")'); G.pngNA_freq = mapPNG(site, 'snpgeo_gene_Zm00001eb374090_NA_freq');
  $('geoSetColorMode("af")'); G.pngNA_af = mapPNG(site, 'snpgeo_gene_Zm00001eb374090_NA_af');
  G.fillsNA_af = $('[...document.querySelectorAll("#geoMap path.admin1")].filter(p=>p.style.fill && p.style.fill!=="rgb(228, 232, 238)" && p.style.fill!=="#e4e8ee").length');
  $('geoSetMapView("world"); geoSetColorMode("freq")'); await site.wait(50);
  G.worldPaths = $('document.querySelectorAll("#geoMap path.country").length');
  G.pngWorld_freq = mapPNG(site, 'snpgeo_gene_Zm00001eb374090_world_freq');
  $('geoShowDetail("USA")');
  G.usaDetail = $('document.getElementById("geoDetail").textContent.replace(/\\s+/g," ").trim().slice(0,600)');
  G.usaStates = $('[...document.querySelectorAll("#geoDetail .geo-region-table tbody tr")].slice(0,6).map(tr=>[...tr.children].map(td=>td.textContent.trim()))');
  snapshot(site, 'snpgeo_gene_Zm00001eb374090', 'SNPGeo - Zm00001eb374090');
  // full per-site statistics for the independent recomputation
  G.allStats = $(`JSON.parse(JSON.stringify(GEO.rows.map((r,i)=>{GEO.snpStats={}; const st=aggregateGeoData(i); const o={pos:r.pos, c:{}}; for(const [k,v] of Object.entries(st)) o.c[k]={total:v.total,called:v.called,count:v.count,ref:v.ref,missing:v.missing,het:v.het,altAlleles:v.altAlleles,calledAlleles:v.calledAlleles, states:Object.fromEntries(Object.entries(v.states).map(([s,x])=>[s,{total:x.total,called:x.called,count:x.count,het:x.het,altAlleles:x.altAlleles,calledAlleles:x.calledAlleles,code:x.code}]))}; return o;})))`);
  G.accOrder = $('GEO.accs.map(a=>a.id)');

  /* ---------- SNPGeo: gene with no store (chr3) -> graceful error ---------- */
  $('S.geoInput=null; go("snpgeo"); document.getElementById("geoGeneInput").value="Zm00001eb118470"');
  await $('geoLookupGene()');
  R.snpgeo_nostore = $('document.getElementById("geoLookupStatus").textContent');

  /* ---------- SNPVersity region (26 NAM lines, B73 + 25 founders) -> Send to SNPGeo ---------- */
  const V = R.versity_to_geo = {};
  $('S.dataset="zmgrin2026_imp"; S.chr="chr10"; S.start=9788000; S.end=9826500; S.selected=new Set(Data.defaultSelectionFor("zmgrin2026_imp")); go("snpversity")');
  await site.wait(100);
  await $('runQuery()');
  V.versityRows = $('S.results && S.results.rows.length'); V.versityAccs = $('S.results && S.results.accs.length');
  V.versityTableRows = $('document.querySelectorAll("#rtBody tbody tr").length');
  V.sendButton = $('[...document.querySelectorAll("button")].some(b=>/Send to SNPGeo/.test(b.textContent))');
  snapshot(site, 'snpversity_chr10_region', 'SNPVersity - chr10:9,788,000-9,826,500, 26 NAM lines');
  await $('sendToGeo()');
  await until(site, 'S.tool==="snpgeo" && document.querySelector("#geoMap svg")'); await site.wait(300);
  V.geo = {requeried: $('S.geoInput.requeried'), accs: $('S.geoInput.accs.length'), rows: $('GEO.rows.length'),
           header: $('document.querySelector(".page .card .n").textContent'), partialBanner: $('!!document.querySelector(".geo-partial")')};
  V.png = mapPNG(site, 'snpgeo_from_snpversity_chr10_NA_freq');
  snapshot(site, 'snpgeo_from_snpversity_chr10', 'SNPGeo - hand-off from SNPVersity');
  // partial hand-off (no re-query) must show the warning banner
  $('S.geoInput = Object.assign({}, S.geoInput, {accs: S.results.accs, rows: S.results.rows, requeried:false}); renderGeo(document.getElementById("page"))');
  await site.wait(300);
  V.partialBannerWhenPartial = $('!!document.querySelector(".geo-partial")');
  V.partialBannerText = $('(document.querySelector(".geo-partial")||{}).textContent||""').replace(/\s+/g, ' ').trim();

  /* ---------- GWAS Explorer -> SNPVersity (VCF-set dropdown) ---------- */
  const W = R.gwas = {};
  $('go("snpgwas")');
  await until(site, 'document.querySelector(".gwx-trait-dd-opt")', 15000);
  $('[...document.querySelectorAll(".gwx-trait-dd-opt")].find(b=>b.getAttribute("data-value")==="Tassel Branch Number").click()');
  await site.wait(100);
  await until(site, 'document.querySelector(\'button.gwx-chip[data-entry="tibbscortes2024_nam_tpbn_intcp"]\')');
  $('document.querySelector(\'button.gwx-chip[data-entry="tibbscortes2024_nam_tpbn_intcp"]\').click()');
  await until(site, 'SNPToolBox.registry.snpgwas.activeEntryId()==="tibbscortes2024_nam_tpbn_intcp" && document.getElementById("gwxOpenSendBtn")', 20000);
  W.entry = $('SNPToolBox.registry.snpgwas.activeEntryId()');
  const openPopup = async () => {
    $('SNPToolBox.registry.snpgwas.selectRegion(2, 4491424, 4499434)'); await site.wait(50);
    $('document.getElementById("gwxOpenSendBtn").click()'); await site.wait(50);
  };
  await openPopup();
  W.region = $('document.getElementById("gwxRegionCoord").textContent');
  W.regionStats = {total: $('document.getElementById("gwxStatTotal").textContent'), sig: $('document.getElementById("gwxStatSig").textContent')};
  W.options = $('[...document.querySelectorAll("#gwxSendDataset option")].map(o=>[o.value,o.textContent,o.selected])');
  W.defaultMapText = $('document.getElementById("gwxSendMap").textContent');
  W.replacePreticked = $('document.getElementById("gwxSendAccReplaceChk").checked');
  W.perSet = {};
  for (const ds of $('[...document.querySelectorAll("#gwxSendDataset option")].map(o=>o.value)')){   // the sets offered
    $(`(()=>{const s=document.getElementById("gwxSendDataset"); s.value="${ds}"; s.dispatchEvent(new Event("change"));})()`);
    W.perSet[ds] = {map: $('document.getElementById("gwxSendMap").textContent'),
                    missing: $('(document.querySelector("#gwxSendMap .gwx-ho-miss")||{}).textContent||""'),
                    replaceChecked: $('document.getElementById("gwxSendAccReplaceChk").checked')};
  }
  $('(()=>{const s=document.getElementById("gwxSendDataset"); s.value=s.options[0].value; s.dispatchEvent(new Event("change"));})()');
  // (a) default VCF set: the first one offered (the GRIN-linked set in this release; MaizeGDB 2026 HQ before)
  $('(()=>{const c=document.getElementById("gwxSendAccReplaceChk"); c.checked=true; c.dispatchEvent(new Event("change")); document.getElementById("gwxSendConfirmBtn").click();})()');
  await site.wait(300);
  W.defaultSend = {tool: $('S.tool'), dataset: $('S.dataset'), selected: $('S.selected.size'), ids: $('[...S.selected].sort()'), chr: $('S.chr'), start: $('S.start'), end: $('S.end'),
                   banner: $('(document.getElementById("inboundBanner")||{}).textContent||""').replace(/\s+/g, ' ').trim().slice(0, 400),
                   founders: $('[...new Set([...S.selected].map(id=>(Data.accessionById(id)||{}).founder))].sort()')};
  // (b) GRIN-linked release: NAM names translated to ZmG_* sample ids
  $('go("snpgwas")'); await until(site, 'document.getElementById("gwxOpenSendBtn")', 10000);
  await openPopup();
  $('(()=>{const s=document.getElementById("gwxSendDataset"); s.value="zmgrin2026_imp"; s.dispatchEvent(new Event("change"));})()');
  W.grinMapText = $('document.getElementById("gwxSendMap").textContent');
  W.grinMissing = $('(document.querySelector("#gwxSendMap .gwx-ho-miss")||{}).textContent||""');
  $('(()=>{const c=document.getElementById("gwxSendAccReplaceChk"); c.checked=true; c.dispatchEvent(new Event("change"));})()');
  snapshot(site, 'gwas_send_popup_grin', 'GWAS Explorer - Send to SNPVersity (GRIN-linked VCF set)');
  $('document.getElementById("gwxSendConfirmBtn").click()'); await site.wait(300);
  W.grinSend = {tool: $('S.tool'), dataset: $('S.dataset'), selected: $('[...S.selected].sort()'), chr: $('S.chr'), start: $('S.start'), end: $('S.end'),
                banner: $('(document.getElementById("inboundBanner")||{}).textContent||""').replace(/\s+/g, ' ').trim().slice(0, 400)};
  W.pageHasNotAvailable = $('/not available in this set/i.test(document.getElementById("page").textContent)');
  await $('runQuery()');
  W.versity = {rows: $('S.results && S.results.rows.length'), accs: $('S.results && S.results.accs.length')};
  R.annot = {zmgrin2026_imp: annotStats(site)};
  snapshot(site, 'snpversity_from_gwas_grin', 'SNPVersity - GWAS region chr2:4,491,424-4,499,434, 26 NAM lines (GRIN-linked, release v1.4)');
  await $('sendToGeo()');
  await until(site, 'S.tool==="snpgeo" && document.querySelector("#geoMap svg")'); await site.wait(300);
  const idx = $('GEO.rows.findIndex(r=>r.pos===4494625)');
  W.geo = {requeried: $('S.geoInput.requeried'), accs: $('S.geoInput.accs.length'), rows: $('GEO.rows.length'), idx494625: idx};
  if (idx >= 0){ $(`geoSelectSnp(${idx})`); await site.wait(50);
    W.geo.usa = $('(()=>{const s=aggregateGeoData(GEO.snpIndex).USA; return s && {count:s.count,total:s.total,het:s.het,af:s.alleleFreq};})()');
    W.geo.nam = $('(()=>{const ids=new Set(Data.accessionsFor("zmgrin2026_imp").filter(a=>a.namFounder).map(a=>a.id)); const r=GEO.rows[GEO.snpIndex]; let c=0,n=0; GEO.accs.forEach((a,i)=>{ if(ids.has(a.id)&&r.gts[i]!==3){n++; if(r.gts[i]>0)c++;} }); return {carriers:c, called:n};})()');
    W.geo.png = mapPNG(site, 'snpgeo_from_gwas_tpbn_chr2_4494625_NA_freq'); }

  /* ---------- fresh page: GWAS -> SNPVersity on the default set (the path a user takes first) ---------- */
  {
    const f = await openSite(ROOT); const $f = f.$eval;
    const F = R.gwas_fresh = {selectedBefore: $f('S.selected.size'), datasetBefore: $f('S.dataset'),
      b73InDefault: $f('[...S.selected].some(id=>/^(B73_|ZmG_B73$)/.test(id))')};
    $f('go("snpgwas")');
    const u = async (e, ms = 20000) => { const t0 = Date.now(); while (Date.now() - t0 < ms){ if ($f(e)) return; await f.wait(50); } };
    await u('document.querySelector(".gwx-trait-dd-opt")');
    $f('[...document.querySelectorAll(".gwx-trait-dd-opt")].find(b=>b.getAttribute("data-value")==="Tassel Branch Number").click()');
    await u('document.querySelector(\'button.gwx-chip[data-entry="tibbscortes2024_nam_tpbn_intcp"]\')');
    $f('document.querySelector(\'button.gwx-chip[data-entry="tibbscortes2024_nam_tpbn_intcp"]\').click()');
    await u('SNPToolBox.registry.snpgwas.activeEntryId()==="tibbscortes2024_nam_tpbn_intcp" && document.getElementById("gwxOpenSendBtn")');
    $f('SNPToolBox.registry.snpgwas.selectRegion(2, 4491424, 4499434)'); await f.wait(50);
    $f('document.getElementById("gwxOpenSendBtn").click()'); await f.wait(50);
    F.popupDefault = {value: $f('document.getElementById("gwxSendDataset").value'), replace: $f('document.getElementById("gwxSendAccReplaceChk").checked'),
                      map: $f('document.getElementById("gwxSendMap").textContent'),
                      options: $f('[...document.querySelectorAll("#gwxSendDataset option")].map(o=>o.textContent)')};
    $f('document.getElementById("gwxSendConfirmBtn").click()'); await f.wait(300);
    F.after = {tool: $f('S.tool'), dataset: $f('S.dataset'), selected: $f('S.selected.size'),
               b73: $f('[...S.selected].filter(id=>/^(B73_|ZmG_B73$)/.test(id)).length'),
               lines: $f('new Set([...S.selected].map(id=>(Data.accessionById(id)||{}).founder)).size')};
    f.window.close();
  }

  /* ---------- SNPVersity annotation columns for MaizeGDB 2026 HQ / HC ----------
     No MaizeGDB 2026 HDF5 store exists locally, so the table is rendered from the real INFO
     of the MaizeGDB 2026 VCFs at the same chr2 window (sites only; fixtures/mgdb2026_*). The
     rows go through the same Data.parseVcf() + renderResults() path as a store query.
     Off while the initial release offers the GRIN-linked set only (uncomment with the sets). */
  if (false) for (const [ds, fx] of [['mgdb2026_hq', 'mgdb2026_hq_chr2_4491424_4499434.sites.vcf.gz'],
                          ['mgdb2026_hc', 'mgdb2026_hc_chr2_4491424_4499434.sites.vcf.gz']]){
    const text = require('zlib').gunzipSync(fs.readFileSync(path.join(ROOT, 'localdev/fixtures', fx))).toString('utf8');
    site.window.__fixtureVcf = text;
    $(`go("snpversity"); S.dataset=${JSON.stringify(ds)}; S.chr="chr2"; S.start=4491424; S.end=4499434;
       (()=>{ const ids=Data.defaultSelectionFor(S.dataset).slice(0,5);
              const acc=new Map(Data.accessionsFor(S.dataset).map(a=>[a.id,a]));
              S.results={rows:Data.parseVcf(window.__fixtureVcf, ids).rows, accs:ids.map(id=>acc.get(id)||{id}), vcfUrl:'fixture:${ds}'};
              S.page=1; renderResults(); })()`);
    R.annot[ds] = annotStats(site);
    snapshot(site, 'snpversity_annotation_' + ds, 'SNPVersity - annotation columns, ' + ds + ' (MaizeGDB 2026 INFO, chr2 window)');
  }

  /* ---------- SNPCompare genome-wide scope + SNPTree genome-wide Newick ----------
     Synthetic distance files (make_synthetic_distance.py) in a temp dir, served by the real
     ibsCompare.php through SNPTOOLS_DISTANCE_DIR: zmgrin2026 (933 ids, all + SNP-only
     matrices, 2 trees) and the unchanged MaizeGDB 2026 layout (60 ids). Then the same page
     with an empty distance dir (genome-wide scope must be disabled for zmgrin2026). */
  {
    const os = require('os'), {execFileSync} = require('child_process');
    const dd = fs.mkdtempSync(path.join(os.tmpdir(), 'snpt-dist-')), empty = fs.mkdtempSync(path.join(os.tmpdir(), 'snpt-nodist-'));
    const gen = JSON.parse(execFileSync(process.env.PYTHON_PATH || 'python3', [path.join(__dirname, 'make_synthetic_distance.py'), dd, ROOT]).toString());
    const prevDD = process.env.SNPTOOLS_DISTANCE_DIR;
    const C = R.compare = {gen, distanceDir: dd};
    const cmpRun = async (s, ds, focal, sites) => {
      const $s = s.$eval;
      $s(`S.dataset=${JSON.stringify(ds)}; S.compareInput=null; go("snpcompare")`);
      await until(s, 'document.getElementById("cmpFocal")', 20000);
      const out = {gAvail: $s('SNPCompare.globalAvailable()'),
        scopeDisabled: $s('[...document.querySelectorAll("button")].filter(b=>b.textContent.trim()==="Genome-wide").map(b=>b.disabled)[0]'),
        sitesSelect: $s('!!document.getElementById("cmpGSites")'),
        note: $s('[...document.querySelectorAll(".mtx-note")].map(n=>n.textContent.replace(/\\s+/g," ").trim()).join(" | ")')};
      if (out.gAvail && focal){
        if (sites) $s(`SNPCompare.setGSites(${JSON.stringify(sites)})`);
        $s(`SNPCompare.pickFocal(${JSON.stringify(focal)}); SNPCompare.setMode("global"); SNPCompare.setView("table")`);
        await until(s, 'SNPCompare._ST.ran', 20000);
        out.focal = focal;
        out.rows = $s('SNPCompare._ST.allRows.map(r=>[r.id, r.gsim, r.gmiss])');
        out.tableRows = $s('document.querySelectorAll("#cmpViewWrap tbody tr").length');
        out.count = $s('(document.getElementById("cmpCount")||{}).textContent||""');
      }
      return out;
    };
    process.env.SNPTOOLS_DISTANCE_DIR = dd;
    const s2 = await openSite(ROOT);
    C.zmgrin_all = await cmpRun(s2, 'zmgrin2026_imp', 'ZmG_B73');
    C.zmgrin_snp = await cmpRun(s2, 'zmgrin2026_imp', 'ZmG_CML103', 'snp');
    snapshot(s2, 'snpcompare_zmgrin2026_global', 'SNPCompare - zmgrin2026_imp genome-wide (synthetic matrices)');
    /* MaizeGDB 2026's legacy layout (./distance/maizegdb_allchr_final_*): off while that set
       is not offered; an unknown dataset id now resolves to the GRIN-linked family.
    const mFocal = fs.readFileSync(path.join(dd, 'ids.txt'), 'utf8').split('\n')[3];
    C.mgdb = await cmpRun(s2, 'mgdb2026_hq', mFocal);
    */
    s2.$eval('S.dataset="zmgrin2026_imp"; S.treeInput=null; go("snptree")');
    await until(s2, 'document.querySelector("#treeGW a")', 20000);
    C.tree = {links: s2.$eval('[...document.querySelectorAll("#treeGW a")].map(a=>[a.textContent.trim(), a.getAttribute("href"), a.getAttribute("download")])'),
              nj: await s2.$eval('fetch(document.getElementById("treeGW_nj").getAttribute("href")).then(r=>r.text())'),
              upgma: await s2.$eval('fetch(document.getElementById("treeGW_upgma").getAttribute("href")).then(r=>r.text())')};
    C.requests = s2.log.filter(x => x.url === 'ibsCompare.php').map(x => x.query);
    s2.window.close();
    process.env.SNPTOOLS_DISTANCE_DIR = empty;
    const s3 = await openSite(ROOT);
    C.zmgrin_nofiles = await cmpRun(s3, 'zmgrin2026_imp', null);
    s3.$eval('S.dataset="zmgrin2026_imp"; S.treeInput=null; go("snptree")'); await s3.wait(300);
    C.tree_nofiles = s3.$eval('(document.getElementById("treeGW")||{}).innerHTML||""');
    s3.window.close();
    if (prevDD === undefined) delete process.env.SNPTOOLS_DISTANCE_DIR; else process.env.SNPTOOLS_DISTANCE_DIR = prevDD;
    // the installed files, when present (./distance/zmgrin2026/, not part of the tree)
    if (fs.existsSync(path.join(ROOT, 'distance/zmgrin2026/similarity.csv'))){
      const s4 = await openSite(ROOT);
      C.real = await cmpRun(s4, 'zmgrin2026_imp', 'ZmG_B73');
      C.real_mo17 = await cmpRun(s4, 'zmgrin2026_imp', 'ZmG_MO17');
      C.real_snp = await cmpRun(s4, 'zmgrin2026_imp', 'ZmG_B73', 'snp');
      snapshot(s4, 'snpcompare_zmgrin2026_global_real', 'SNPCompare - zmgrin2026_imp genome-wide, ZmG_B73 (installed matrices, SNPs only)');
      s4.$eval('S.dataset="zmgrin2026_imp"; S.treeInput=null; go("snptree")');
      await until(s4, 'document.querySelector("#treeGW a")', 20000);
      C.real_tree = {links: s4.$eval('[...document.querySelectorAll("#treeGW a")].map(a=>a.getAttribute("href"))'),
                     njBytes: (await s4.$eval('fetch("ibsCompare.php?tree=nj&dataset=zmgrin2026").then(r=>r.text())')).length};
      s4.window.close();
    }
  }

  /* ---------- query timing on a full-chromosome store (chr2), when installed ---------- */
  if ((R.store || {}).chr2 > 100000){
    const s5 = await openSite(ROOT); const $t = s5.$eval;
    const Tm = R.timing = {};
    const nam = $t('Data.accessionsFor("zmgrin2026_imp").filter(a=>a.namFounder).map(a=>a.id)');
    for (const [name, lo, hi] of [['gene_Zm00001eb067740', 4493424, 4497434], ['region_1Mb', 4000000, 5000000]]){
      for (const [sel, ids] of [['26_NAM', nam], ['all_933', null]]){
        const t0 = Date.now();
        const r = await $t(`Data.queryVariants("zmgrin2026_imp","chr2",${lo},${hi},${ids ? JSON.stringify(ids) : 'Data.accessionsFor("zmgrin2026_imp").map(a=>a.id)'})
          .then(r=>({rows:r.rows?r.rows.length:0, accs:r.accs?r.accs.length:0, wide:!!r.wide, variants:r.variants||null,
                     pc1:r.rows?r.rows.filter(x=>x.pc1!=null).length:0}))`);
        const t1 = Date.now();
        const php = s5.log.filter(x => x.url === 'processForm.php').slice(-1)[0] || {};
        Tm[name + '_' + sel] = Object.assign(r, {total_ms: t1 - t0, php_ms: php.ms, vcf_bytes: php.bytes});
      }
    }
    // table render for the 1-Mb x 26 NAM result (what SNPVersity draws)
    $t(`S.dataset="zmgrin2026_imp"; go("snpversity")`);
    const t2 = Date.now();
    await $t(`Data.queryVariants("zmgrin2026_imp","chr2",4000000,5000000,${JSON.stringify(nam)}).then(r=>{S.chr="chr2";S.start=4000000;S.end=5000000;S.results=r;S.page=1;renderResults();})`);
    Tm.region_1Mb_26_NAM_with_table_ms = Date.now() - t2;
    s5.window.close();
  }

  /* ---------- one gene's consequences at multi-gene sites (GRIN-linked) ----------
     SnpEff lists one consequence per gene; 1,464 of the 3,744 fixture sites list several. SNPFunction
     (Data.geneFunction), SNPFold (Data.queryFoldVariants) and SNPGeo's gene search must read the
     gene's own entry, with ESM only where it was computed for that entry; SNPVersity marks the
     other entries (+N) and lists every gene. check_gene_consequences.py recomputes all of it
     from the fixture VCFs and the ESM table. */
  {
    const P = R.pergene = {genes: {}};
    // + a chr2 gene when the full chr2 store (with Evo2 and ESM-C) is installed
    for (const gene of ['Zm00001eb374230', 'Zm00001eb404750', 'Zm00001eb374090', 'Zm00001eb056510'].concat((R.store || {}).chr2 > 100000 ? ['Zm00001eb067740'] : [])){
      const g = JSON.stringify(gene);
      P.genes[gene] = {
        interval: await $(`Data.lookupGene(${g})`),
        fn: await $(`Data.geneFunction(${g}, "zmgrin2026_imp").then(d=>({n:d.nVariants, nAcc:d.nAccessions, byClass:d.burden.byClass, damaging:d.damaging.length,
              damagingFlagged:d.damagingFlagged.length, damagingNoCarrier:d.damagingNoCarrier.length, nUsed:d.burden.nUsed,
              v:d.variants.map(v=>({pos:v.pos, ref:v.ref, alt:v.alt, cls:v.consClass, sub:v.resi!=null?(v.aaRef||'')+v.resi+(v.aaAlt||''):null, esm:v.esm, esm2:v.esm2, esm3:v.esm3, evo2:v.evo2, esmc:v.esmc, hom:v.hom, het:v.het, qc:v.qc})),
              means:{evo2:d.burden.meanEvo2, esmc:d.burden.meanEsmc}}))`),
        fold: await $(`Data.queryFoldVariants(${g}, "zmgrin2026_imp").then(a=>a.map(v=>({pos:v.pos, resi:v.resi, variant:v.variant, cls:v.consClass, esm:v.esm, evo2:v.evo2, esmc:v.esmc})))`)};
    }
    $('S.dataset="zmgrin2026_imp"; S.geoInput=null; go("snpgeo"); document.getElementById("geoGeneInput").value="Zm00001eb374230"');
    await $('geoLookupGene()');
    // geoLookupGene() re-renders the page 200 ms later; let that land before leaving SNPGeo
    await until(site, 'GEO.rows && GEO.rows.length && document.querySelector("#geoMap svg")'); await site.wait(300);
    P.geo = $('JSON.parse(JSON.stringify(GEO.rows.map(r=>({pos:r.pos, gene:r.gene, effect:r.effect, sub:r.sub, esm1:r.esm1}))))');
    $('S.dataset="zmgrin2026_imp"; S.chr="chr9"; S.start=13118306; S.end=13124164; S.selected=new Set(Data.defaultSelectionFor("zmgrin2026_imp")); go("snpversity")');
    await site.wait(100);
    await $('runQuery()');
    P.versity = $(`(()=>{ const host=document.createElement('tbody'); host.innerHTML=S.results.rows.map(r=>rowHTML(r)).join('');
      return {window:[S.chr,S.start,S.end], rows:S.results.rows.length,
              markers:[...host.querySelectorAll('tr')].map(tr=>{ const m=tr.querySelector('.gene-more'); return m ? m.textContent : ''; }),
              genes:[...document.querySelectorAll('details .c-mono')].map(e=>e.textContent.trim())}; })()`);
    snapshot(site, 'snpversity_chr9_multigene', 'SNPVersity - chr9:13,118,306-13,124,164, sites with several consequences (+N)');
  }

  /* ---------- review fixes (patch 0038) ----------
     Late answers are simulated with stubbed data calls resolved in a chosen order (the
     harness runs PHP synchronously, so real requests cannot overtake each other).
     check_review_fixes.py reads R.fixes. */
  {
    const s6 = await openSite(ROOT); const $r = s6.$eval;
    const F = R.fixes = {};
    const php = name => s6.log.filter(x => x.url === name).length;
    // (a) Accession Explorer "Random %" with no line visible: no error, selection untouched
    $r('S.dataset="zmgrin2026_imp"; go("snpaccession"); TRAIT.selected=new Set(["ZmG_B73"]); TRAIT.q="no-line-matches-this"; traitRenderTable()');
    F.traitRandomEmpty = $r(`(()=>{ let threw=null; try{ traitRandom(.05); }catch(e){ threw=String(e.message||e); }
      return {visible:traitVisible().length, threw, selected:[...TRAIT.selected]}; })()`);
    $r('TRAIT.q=""; TRAIT.selected=new Set(); traitRenderTable()');
    F.traitRandom10 = $r('(()=>{ traitRandom(.10); return {visible:traitVisible().length, selected:TRAIT.selected.size}; })()');
    // (b) randomSample (Random % in Accession Explorer and SNPVersity): k distinct ids, flat over catalogue order
    F.sample = $r(`(()=>{ const ids=Data.accessionsFor("zmgrin2026_imp").map(a=>a.id), N=ids.length, k=Math.ceil(N*.05), T=3000;
      const pos=new Map(ids.map((id,i)=>[id,i])), c=new Array(N).fill(0); let distinct=true;
      for(let t=0;t<T;t++){ const x=randomSample(ids,k); if(new Set(x).size!==k) distinct=false; x.forEach(id=>c[pos.get(id)]++); }
      const m=(a,b)=>c.slice(a,b).reduce((u,v)=>u+v,0)/(b-a);
      return {N, k, T, distinct, first100:m(0,100), last100:m(N-100,N), expected:T*k/N,
              zero:randomSample(ids,0).length, over:randomSample(ids.slice(0,3),10).length}; })()`);
    $r('go("snpversity"); applyPick("r0.05")');
    F.quickPick5 = $r('({selected:S.selected.size, of:ACCESSIONS.length})');
    // (c) a result keeps its own region after the form moves on
    $r('S.chr="chr9"; S.start=13118306; S.end=13124164; S.selected=new Set(Data.defaultSelectionFor("zmgrin2026_imp")); go("snpversity")');
    await s6.wait(50);
    await $r('runQuery()');
    F.queried = $r('S.results.q');
    $r('document.getElementById("chrInput").value="chr2"; document.getElementById("startInput").value="4000000"; document.getElementById("endInput").value="4100000"; onRegion(); setPage(1)');
    F.afterFormChange = $r(`(()=>{ const tr=document.querySelector('#rtBody table.vcf tbody tr');
      return {form:[S.chr,S.start,S.end], chrCell:tr.children[0].textContent.trim(), jbrowse:tr.querySelector('a.gene-link').getAttribute('href'),
              heading:document.querySelector('#resultsAnchor h2').textContent.replace(/\\s+/g,' ').trim()}; })()`);
    $r('sendToTree()');
    F.treeInput = $r('({chr:S.treeInput.chr, start:S.treeInput.start, end:S.treeInput.end, dataset:S.treeInput.dataset, rows:S.treeInput.rows.length})');
    $r('go("snpversity")');
    F.backHeading = $r('document.querySelector("#resultsAnchor h2").textContent.replace(/\\s+/g," ").trim()');
    // (d) two Builds: the second one's answer stands even when the first answers last
    F.runRace = await $r(`(async()=>{ const real=Data.queryVariants, calls=[];
      Data.queryVariants=(ds,chr,lo,hi)=>new Promise(res=>calls.push({res, chr}));
      const mk=c=>({rows:[], accs:[], chr:c.chr, vcfUrl:null, span:0, wide:false, empty:true});
      try{ S.chr="chr9"; S.start=13118306; S.end=13124164; const p1=runQuery();
           S.chr="chr10"; S.start=1000; S.end=2000; const p2=runQuery();
           calls[1].res(mk(calls[1])); await p2; calls[0].res(mk(calls[0])); await p1;
           return {calls:calls.length, resultChr:S.results.q.chr}; }
      finally { Data.queryVariants=real; } })()`);
    // (e) SNPFunction: gene B searched after gene A; A's slower answer must not replace B's
    $r('go("snpfunction")');
    F.functionRace = await $r(`(async()=>{ const real=Data.geneFunction, calls=[];
      Data.geneFunction=(g)=>new Promise(res=>calls.push({res, g}));
      try{ const inp=()=>document.getElementById('fnGeneInput');
           inp().value='Zm00001eb374230'; FUNCTION.load(); inp().value='Zm00001eb374090'; FUNCTION.load();
           calls[1].res({gene:calls[1].g, error:'answer for '+calls[1].g}); await new Promise(r=>setTimeout(r,20));
           calls[0].res({gene:calls[0].g, error:'answer for '+calls[0].g}); await new Promise(r=>setTimeout(r,20));
           const t=document.getElementById('page').textContent;
           return {calls:calls.map(c=>c.g), showsB:t.includes('answer for Zm00001eb374090'), showsA:t.includes('answer for Zm00001eb374230')}; }
      finally { Data.geneFunction=real; } })()`);
    // (f) SNPGeo: a gene search answered after the user left SNPGeo must not draw over SNPVersity;
    //     and of two searches, the newer one's answer stands
    const geoReal = {
      A: await $r('Data.queryVariantsByGene("zmgrin2026_imp","Zm00001eb374230",Data.accessionsFor("zmgrin2026_imp").map(a=>a.id))'),
      B: await $r('Data.queryVariantsByGene("zmgrin2026_imp","Zm00001eb374090",Data.accessionsFor("zmgrin2026_imp").map(a=>a.id))')};
    s6.window.__geoReal = geoReal;
    F.geoLeft = await $r(`(async()=>{ const real=Data.queryVariantsByGene, calls=[];
      Data.queryVariantsByGene=()=>new Promise(res=>calls.push(res));
      try{ S.geoInput=null; go('snpgeo'); document.getElementById('geoGeneInput').value='Zm00001eb374230';
           const p=geoLookupGene(); go('snpversity'); calls[0](window.__geoReal.A); await p;
           await new Promise(r=>setTimeout(r,400));
           return {tool:S.tool, geoMap:!!document.getElementById('geoMap'), runbar:!!document.getElementById('runbar'), geoInput:!!S.geoInput}; }
      finally { Data.queryVariantsByGene=real; } })()`);
    F.geoTwo = await $r(`(async()=>{ const real=Data.queryVariantsByGene, calls=[];
      Data.queryVariantsByGene=()=>new Promise(res=>calls.push(res));
      try{ S.geoInput=null; go('snpgeo'); const inp=()=>document.getElementById('geoGeneInput');
           inp().value='Zm00001eb374230'; const pA=geoLookupGene();
           inp().value='Zm00001eb374090'; const pB=geoLookupGene();
           calls[1](window.__geoReal.B); await pB; calls[0](window.__geoReal.A); await pA;
           await new Promise(r=>setTimeout(r,400));
           return {gene:S.geoInput&&S.geoInput.gene, rows:S.geoInput&&S.geoInput.rows.length, tool:S.tool}; }
      finally { Data.queryVariantsByGene=real; } })()`);
    await until(s6, 'S.tool!=="snpgeo" || !document.getElementById("geoMap") || document.querySelector("#geoMap svg")'); await s6.wait(300);
    // (g) SNPFold: one variant query and one gene lookup per gene
    const pf0 = php('processForm.php'), lk0 = php('lookupGeneModel.php');
    $r('goFold("Zm00001eb406050")');
    await until(s6, 'S.tool==="snpfold" && !document.querySelector("#page .spinner")', 20000); await s6.wait(200);
    F.foldRequests = {processForm: php('processForm.php') - pf0, lookupGeneModel: php('lookupGeneModel.php') - lk0,
                      shown: $r('(document.querySelector(".fold-context .g")||{}).textContent||null'),
                      variants: $r('(document.querySelector(".fold-context")||{textContent:""}).textContent.match(/(\\d+) coding variants/)?.[1]||null')};
    // (h) SNPFold: gene B loaded after gene A; A's slower answer must not replace B's
    F.foldRace = await $r(`(async()=>{ const real=Data.geneFunction, calls=[];
      Data.geneFunction=(g)=>new Promise(res=>calls.push({res, g}));
      try{ const load=g=>{ document.getElementById('foldGeneInput').value=g; FOLD.loadGene(); };
           const until=async n=>{ for (let i=0;i<250 && calls.length<n;i++) await new Promise(r=>setTimeout(r,20)); };
           load('Zm00001eb378140'); await until(1);          // A is waiting on its variants
           load('Zm00001eb406050'); await until(2);          // then B is too
           const stub=c=>({gene:c.g, dataset:'zmgrin2026_imp', variants:[], foldVariants:[], chr:null});
           const b=calls.find(c=>c.g==='Zm00001eb406050'), a=calls.find(c=>c.g==='Zm00001eb378140');
           if (b) b.res(stub(b)); await new Promise(r=>setTimeout(r,200));
           if (a) a.res(stub(a)); await new Promise(r=>setTimeout(r,200));
           return {calls:calls.map(c=>c.g), shown:(document.querySelector('.fold-context .g')||{}).textContent||null}; }
      finally { Data.geneFunction=real; } })()`);
    /* patch 0040 */
    // (i) tooltips: no per-element listeners however often a page is shown; one delegated set
    F.ttListeners = await $r(`(async()=>{ const orig=EventTarget.prototype.addEventListener; let n=0;
      EventTarget.prototype.addEventListener=function(t,...a){ if(/^mouse(enter|leave|move)$/.test(t) && this.nodeType===1 && this.hasAttribute && this.hasAttribute('data-tt')) n++; return orig.call(this,t,...a); };
      try{ for (let i=0;i<3;i++){ go('snpfunction'); go('snpfold'); go('snpversity'); await new Promise(r=>setTimeout(r,30)); } return n; }
      finally{ EventTarget.prototype.addEventListener=orig; } })()`);
    F.ttBehaviour = $r(`(()=>{ const host=document.createElement('div');
      host.innerHTML='<span id="ttA" data-tt="outer <b>A</b>">a<i id="ttB" data-tt="inner B">b</i></span><span id="ttC">c</span>';
      document.body.appendChild(host); const tt=document.getElementById('tt'), out=[];
      const over=el=>el.dispatchEvent(new MouseEvent('mouseover',{bubbles:true}));
      over(document.getElementById('ttA')); out.push(tt.classList.contains('show')&&tt.textContent);
      over(document.getElementById('ttB')); out.push(tt.textContent);
      over(document.getElementById('ttC')); out.push(tt.classList.contains('show'));
      over(document.getElementById('ttA')); host.remove(); document.dispatchEvent(new MouseEvent('mousemove',{clientX:5,clientY:5})); out.push(tt.classList.contains('show'));
      return out; })()`);
    // (j) SNPFold's confidence legend names the model shown
    F.foldLegend = {};
    for (const pref of ['alphafold', 'esmfold']){
      $r(`go("snpfold"); FOLD.setModelPref ? FOLD.setModelPref(${JSON.stringify(pref)}) : null; document.getElementById('foldGeneInput').value='Zm00001eb406050'; FOLD.loadGene();`);
      await until(s6, 'S.tool==="snpfold" && !document.querySelector("#page .spinner") && document.querySelector(".fold-context")', 30000); await s6.wait(200);
      F.foldLegend[pref] = $r(`({badge:(document.querySelector('.fold-src-badge')||{}).textContent||null,
        legend:[...document.querySelectorAll('.lg-title')].map(e=>e.textContent.trim()).find(t=>/pLDDT/.test(t))||null})`);
    }
    // (k) score columns of the GRIN-linked set, now that every chromosome's store carries them
    F.fieldStatus = $r('Object.fromEntries(Data.annotationFields("zmgrin2026_imp").map(f=>[f.key,f.status]))');
    // (l) SNPFunction's default gene has variants in the local stores (a fresh page: the race
    //     tests above typed other genes into this one)
    { const s7 = await openSite(ROOT);
      s7.$eval('go("snpfunction")');
      F.functionDefault = await s7.$eval(`(async()=>{ const g=(document.getElementById('fnGeneInput')||{}).value;
        const d=await Data.geneFunction(g, "zmgrin2026_imp"); return {gene:g, n:d.nVariants, missense:(d.burden.byClass||{}).missense||0, error:d.error||null}; })()`);
      s7.window.close(); }
    F.consoleErrors = s6.errors.filter(e => !/favicon/.test(e));
    s6.window.close();
  }

  /* ---------- site QC counts in every VCF (NHET, NHOM, SITEQC: the store's own INFO in the release
     v1.4.2 and later stores, else the .siteqc.h5 sidecar) ----------
     The page's own query path (Data.queryVariants -> processForm.php -> h5_to_vcf.py) for three
     intervals, once as is and once with SNPTOOLS_SITEQC=0 for the PHP process. With the full stores:
     y1 for five lines and for all 933, su1 and chr10:96.08-96.28 Mb for all 933; with only the test
     stores, two fixture windows. check_site_qc.py reads the VCFs back and recomputes the counts. */
  {
    const s8 = await openSite(ROOT); const $q = s8.$eval;
    const full = ['chr4', 'chr6', 'chr10'].every(c => (R.store || {})[c] > 100000);
    const five = ['ZmG_B73', 'ZmG_MO17', 'ZmG_OH43', 'ZmG_CML103', 'ZmG_TZI8'];
    const all = 'Data.accessionsFor("zmgrin2026_imp").map(a=>a.id)';
    const runs = full
      ? [['five', 'chr6', 91643082, 91646759, JSON.stringify(five)], ['five_all', 'chr6', 91643082, 91646759, all],
         ['gene_all', 'chr4', 43430007, 43438753, all], ['region_all', 'chr10', 96075873, 96278559, all]]
      : [['five', 'chr9', 13118306, 13124164, JSON.stringify(five)], ['five_all', 'chr9', 13118306, 13124164, all],
         ['gene_all', 'chr9', 12836008, 12846000, all], ['region_all', 'chr10', 9788000, 9826500, all]];
    const Q = R.siteqc = {full, queries: {}};
    for (const off of [false, true]){
      if (off) process.env.SNPTOOLS_SITEQC = '0';
      try {
        for (const [name, chr, lo, hi, ids] of runs){
          Q.queries[name + (off ? '_off' : '')] = Object.assign({chr, start: lo, end: hi}, await $q(`Data.queryVariants("zmgrin2026_imp",${JSON.stringify(chr)},${lo},${hi},${ids},{forceTable:true})
            .then(r=>({vcf:r.vcfUrl, rows:r.rows.length, accs:r.accs.length, error:r.error||null}))`));
        }
      } finally { delete process.env.SNPTOOLS_SITEQC; }
    }
    Q.consoleErrors = s8.errors.filter(e => !/favicon/.test(e));
    s8.window.close();
  }

  /* ---------- Site QC in the pages (check_site_qc_ui.py) ----------
     With the full stores: SNPVersity on eight gene intervals with the 26 NAM lines (classes, the
     three filter choices, the note); SNPFunction on the same genes as drawn (sites that vary, the
     allele list and its two hidden groups, knockout lines, the banner) with the VCF its query
     wrote; SNPImpact on su1 under each choice; SNPFold's usable filter on Zm00001eb406050 (the gene
     with a local structure); SNPGeo's pills; SNPTree, SNPMatrix and SNPCompare on
     chr6:91,593,082-91,793,082 under both site settings; the JS rule on every (het, hom) pair
     0-60; then all of it again with SNPTOOLS_SITEQC=0 for the PHP process. */
  if (['chr2', 'chr4', 'chr6', 'chr8', 'chr10'].every(c => (R.store || {})[c] > 100000)){
    const U = R.siteqcui = {};
    const GENES = {y1: 'Zm00001eb271860', su1: 'Zm00001eb174590', ZmWAK: 'Zm00001eb116160', Bx13: 'Zm00001eb116010',
                   'DGAT1-2': 'Zm00001eb277490', Htn1: 'Zm00001eb360640', tga1: 'Zm00001eb175150', crtRB1: 'Zm00001eb428470'};
    const lastVcf = s => { const e = s.log.filter(x => x.url === 'processForm.php').slice(-1)[0];
                           try { return JSON.parse(e.reply).outFile || null; } catch (err) { return null; } };
    const pass = async (s, off) => {
      const $u = s.$eval, O = {};
      const nam = $u('JSON.stringify(Data.accessionsFor("zmgrin2026_imp").filter(a=>a.namFounder).map(a=>a.id))');
      // SNPVersity: each gene interval, 26 NAM lines
      O.versity = {};
      for (const [sym, gene] of Object.entries(GENES)){
        O.versity[sym] = await $u(`(async()=>{ const g=await Data.lookupGene(${JSON.stringify(gene)}); go('snpversity');
          const r=await Data.queryVariants('zmgrin2026_imp', g.chr, g.start, g.end, ${nam});
          r.q={dataset:'zmgrin2026_imp', chr:g.chr, lo:g.start, hi:g.end}; S.chr=g.chr; S.start=g.start; S.end=g.end;
          S.results=r; S.page=1; S.fQc=null; renderResults();
          const out={interval:g, vcf:r.vcfUrl, rows:r.rows.length, qcRows:r.rows.map(x=>x.qc),
            select:!!document.getElementById('versityQc'), selected:(document.getElementById('versityQc')||{}).value||null,
            note:(document.getElementById('versityQcNote')||{}).textContent||null,
            headers:[...document.querySelectorAll('#rtBody table.vcf thead th[data-col]')].map(t=>t.textContent.trim()), filter:{}};
          for (const v of ['all','usable','pass']){ S.fQc=v; S.page=1; renderTable(); out.filter[v]=tableView(S.results.rows).fr.length; }
          S.fQc=null; renderTable();
          const host=document.createElement('tbody'); host.innerHTML=S.results.rows.slice(0,400).map(x=>rowHTML(x)).join('');
          out.cellText=[...host.querySelectorAll('td.qc-cell')].map(td=>td.textContent.trim());
          return out; })()`);
      }
      // SNPFunction, as drawn
      O.func = {};
      for (const [sym, gene] of Object.entries(GENES)){
        $u(`S.functionGene=${JSON.stringify(gene)}; S.functionDataset='zmgrin2026_imp'; go('snpfunction')`);
        await until(s, `!!document.getElementById('fnAlleles') || /alleles/.test((document.querySelector('#page .card.pad:last-child .fn-h')||{}).textContent||'')`, 60000);
        await s.wait(150);
        O.func[sym] = $u(`(()=>{ const txt=id=>(document.getElementById(id)||{}).textContent||null;
          const rows=sel=>[...document.querySelectorAll(sel+' tbody tr.imp-row')].map(tr=>({variant:tr.children[0].getAttribute('data-tt')||tr.children[0].textContent.trim(),
            qc:(tr.querySelector('td.fn-qc')||{}).textContent||null}));
          const stat=[...document.querySelectorAll('.fn-stat')].find(e=>/Candidate KO lines/.test(e.textContent));
          return {variable:txt('fnVariable'), burden:txt('fnBurdenSites'), banner:!!document.getElementById('fnQcBanner'),
            koLines:stat?stat.querySelector('.fn-statv').textContent:null, koFlagged:txt('fnKoFlagged'),
            list:rows('#fnAlleles'), flagged:rows('#fnQc_flagged'), nocarrier:rows('#fnQc_nocarrier')}; })()`);
        O.func[sym].vcf = lastVcf(s);
        O.func[sym].data = await $u(`Data.geneFunction(${JSON.stringify(gene)}, 'zmgrin2026_imp').then(d=>({gene:d.gene, chr:d.chr, start:d.start, end:d.end,
          nVariants:d.nVariants, nVariable:d.nVariable, qcCounts:d.qcCounts, share:d.codingFlaggedShare, koLines:d.koLines, koLinesFlagged:d.koLinesFlagged,
          koGenotypes:d.koGenotypes, burden:{nUsed:d.burden.nUsed, nSites:d.burden.nSites, byClass:d.burden.byClass},
          damaging:d.damaging.map(v=>[v.pos,v.ref,v.alt,v.variant,v.het,v.hom,v.qc]), damagingFlagged:d.damagingFlagged.map(v=>[v.pos,v.ref,v.alt,v.variant,v.het,v.hom,v.qc]),
          damagingNoCarrier:d.damagingNoCarrier.map(v=>[v.pos,v.ref,v.alt,v.variant,v.het,v.hom,v.qc])}))`);
      }
      // SNPImpact on su1 (26 NAM lines)
      O.impact = await $u(`(async()=>{ const g=await Data.lookupGene('${GENES.su1}'); go('snpversity');
        const r=await Data.queryVariants('zmgrin2026_imp', g.chr, g.start, g.end, ${nam});
        r.q={dataset:'zmgrin2026_imp', chr:g.chr, lo:g.start, hi:g.end}; S.results=r; S.impactInput=resultHandoff(r); go('snpimpact');
        const shown=()=>document.querySelectorAll('table.imp tbody tr').length, out={vcf:r.vcfUrl, select:[...document.querySelectorAll('.imp-filters select')].length,
          header:[...document.querySelectorAll('table.imp thead th')].map(t=>t.textContent.replace(/[⇅▲▼]/g,'').trim())};
        for (const v of ['usable','pass','all']){ IMPACT.setFilter('fQc', v); out[v]={rows:shown(), note:(document.getElementById('impQcNote')||{}).textContent||null}; }
        IMPACT.setFilter('fQc','usable'); return out; })()`);
      // SNPFold: the gene with a local structure
      $u(`goFold('Zm00001eb406050')`);
      await until(s, `S.tool==='snpfold' && !document.querySelector('#page .spinner') && !!document.querySelector('.fold-context')`, 60000);
      await s.wait(200);
      O.fold = $u(`(()=>{ const rows=()=>document.querySelectorAll('#foldTableBody tr.fold-row').length, cb=document.getElementById('foldUsableOnly');
        const out={checkbox:!!cb, checked:cb?cb.checked:null, count:(document.getElementById('foldNVar')||{}).textContent||null, rows:rows(),
          header:[...document.querySelectorAll('#foldTableHead th')].map(t=>t.textContent.replace(/[↕▲▼]/g,'').trim()).filter(Boolean)};
        if (cb){ FOLD.setUsableOnly(false); out.rowsAll=rows(); out.countAll=document.getElementById('foldNVar').textContent; FOLD.setUsableOnly(true); }
        return out; })()`);
      O.fold.data = await $u(`Data.geneFunction('Zm00001eb406050','zmgrin2026_imp').then(d=>({vcf:null, fold:d.foldVariants.map(f=>[f.pos,f.refNt,f.altNt,f.qc])}))`);
      O.fold.vcf = lastVcf(s);
      O.fold.sitesFetch = s.log.filter(x => x.url && /sites/.test(x.url)).map(x => x.url);   // check_performance: the per-gene sites file
      // SNPGeo: the pill in the variant table and beside the label (su1 interval, all lines)
      O.geo = await $u(`(async()=>{ go('snpgeo'); document.getElementById('geoGeneInput').value='${GENES.su1}'; await geoLookupGene();
        await new Promise(r=>setTimeout(r,400));
        return {rows:GEO.rows.length, pills:document.querySelectorAll('#geoTable .qcp').length, withQc:GEO.rows.filter(r=>r.qc).length,
                label:!!document.querySelector('.geo-pane-sub .qcp')}; })()`);
      await s.wait(300);
      // SNPTree / SNPMatrix / SNPCompare on chr6:91,593,082-91,793,082, 26 NAM lines
      O.distance = await $u(`(async()=>{ go('snpversity'); const r=await Data.queryVariants('zmgrin2026_imp','chr6',91593082,91793082,${nam});
        r.q={dataset:'zmgrin2026_imp', chr:'chr6', lo:91593082, hi:91793082}; S.results=r; const h=resultHandoff(r);
        const out={vcf:r.vcfUrl, rows:r.rows.length};
        S.treeInput=h; go('snptree'); out.treeDefault=SNPTree.siteMode(); out.treeControl=!!document.getElementById('treeSites');
        SNPTree._ST.force=true; for (const v of ['usable','all']){ SNPTree.setOpt('sites', v); await new Promise(res=>setTimeout(res,120));
          out['tree_'+v]={sites:SNPTree._ST.built.sites, total:SNPTree._ST.built.total, text:(document.getElementById('treeSitesUsed')||{}).textContent||null}; }
        SNPTree.setOpt('sites','usable');
        S.matrixInput=h; go('snpmatrix'); SNPMatrix.force(); out.mtxControl=!!document.getElementById('mtxSites');
        for (const v of ['usable','all']){ SNPMatrix.set('sites', v); SNPMatrix.force(); out['mtx_'+v]=(document.getElementById('mtxSitesUsed')||{}).textContent||null; }
        SNPMatrix.set('sites','usable');
        S.compareInput=h; S.compareRequest={view:'table', mode:'local', autorun:false}; go('snpcompare'); out.cmpControl=!!document.getElementById('cmpSites');
        for (const v of ['usable','all']){ SNPCompare.setSites(v); out['cmp_'+v]=SNPCompare.regionInput().rows.length; }
        SNPCompare.setSites('usable');
        return out; })()`);
      O.consoleErrors = s.errors.filter(e => !/favicon/.test(e));
      return O;
    };
    const s9 = await openSite(ROOT);
    U.jsRule = s9.$eval(`(()=>{ const o=[]; for (let a=0;a<=60;a++) for (let b=0;b<=60;b++) o.push([a,b,Data.siteQc(a,b)]); return o; })()`);
    U.defaults = s9.$eval('Data.SITE_QC_DEFAULTS');
    U.on = await pass(s9, false);
    s9.window.close();
    process.env.SNPTOOLS_SITEQC = '0';
    try { const s10 = await openSite(ROOT); U.off = await pass(s10, true); s10.window.close(); }
    finally { delete process.env.SNPTOOLS_SITEQC; }
  }

  /* ---------- line QC (js/zmgrin.lineqc.js): Accession Explorer's Sample heterozygosity facet, its exports,
     the hand-off of the heterozygous samples, and the "het" marker in SNPVersity's header cells and
     selected-line chips and in SNPFunction's carrier chips; then the same page without the file
     (a temporary root of symlinks that leaves it out): no facet, no marker, no error. ---------- */
  {
    const lineqc = async (root) => {
      const s = await openSite(root); const $l = s.$eval, L = {};
      $l('S.dataset="zmgrin2026_imp"; go("snpaccession")');
      L.facetKeys = $l('TRAIT.schema.facets.map(f=>f[0])');
      L.counts = $l('JSON.parse(JSON.stringify(facetCounts(traitVisible()))).sampleQC||null');
      L.facetBlock = $l(`!!document.querySelector('[data-facet="sampleQC"]')`);
      L.hasLineQc = $l('!!(window.SNP_LINE_QC && window.SNP_LINE_QC.zmgrin2026)');
      if (L.facetBlock) $l('traitToggleFacet("sampleQC","Heterozygous sample",true)');
      else $l('["ZmG_CH9","ZmG_B73","ZmG_MO17"].forEach(id=>TRAIT.selected.add(id))');
      $l('traitSelectVisible(true)');
      if (!L.facetBlock) $l('TRAIT.selected=new Set(["ZmG_CH9","ZmG_B73","ZmG_MO17"])');
      L.selectedTrait = $l('[...TRAIT.selected].sort()');
      L.exports = await $l(`(async()=>{ const o={}, orig=URL.createObjectURL; let last=null; URL.createObjectURL=b=>{ last=b; return 'blob:harness'; };
        try{ traitExport('csv'); o.csv=(await last.text()).split('\\n'); traitExport('json'); o.json=JSON.parse(await last.text()); }
        finally{ URL.createObjectURL=orig; } return o; })()`);
      // the panel column shows the group's name (never the catalog code "Ames282") in the table cell and the table/all downloads
      L.panelNames = await $l(`(async()=>{ const o={}, orig=URL.createObjectURL; let last=null; URL.createObjectURL=b=>{ last=b; return 'blob:harness'; };
        const r=TRAIT.rows.find(x=>x.panel==='Ames282'); o.cell=r?traitCellText(r, traitColSpec('panel')):null; o.name=TRAIT.schema.groupNames.Ames282;
        try{ traitExport('csv',{rows:'all',cols:'table'}); o.table=await last.text(); traitExport('tsv',{rows:'all',cols:'all'}); o.all=await last.text(); }
        finally{ URL.createObjectURL=orig; }
        o.tableHasCode=o.table.includes('Ames282'); o.allHasCode=o.all.includes('Ames282'); o.tableHasName=o.table.includes(o.name); o.allHasName=o.all.includes(o.name);
        delete o.table; delete o.all; return o; })()`);
      $l('traitSendToVersity()'); await s.wait(300);
      L.versity = {tool: $l('S.tool'), selected: $l('[...S.selected].sort()')};
      L.header = await $l(`(async()=>{ const ids=[...S.selected]; const r=await Data.queryVariants('zmgrin2026_imp','chr4',43430007,43438753,ids);
        r.q={dataset:'zmgrin2026_imp', chr:'chr4', lo:43430007, hi:43438753}; S.results=r; S.page=1; renderResults();
        const ths=[...document.querySelectorAll('#rtBody th.acc-th')], idOf=t=>t.querySelector('.v').firstChild.textContent;
        const ch9=ths.find(t=>idOf(t)==='ZmG_CH9');
        return {n:ths.length, marked:ths.filter(t=>t.querySelector('.het-mark')).map(idOf).sort(),
                ch9:ch9&&ch9.querySelector('.het-mark')?{text:ch9.querySelector('.het-mark').textContent, tt:ch9.querySelector('.het-mark').getAttribute('data-tt')}:null}; })()`);
      $l('go("snpversity")');
      L.chips = $l('[...document.querySelectorAll("#selChips .sel-chip")].map(c=>({run:c.textContent.replace(/het|×/g,"").trim(), het:!!c.querySelector(".het-mark")}))');
      // SNPFunction: the first allele of ZmWAK's list with a heterozygous-sample carrier, opened
      $l(`S.functionGene='Zm00001eb116160'; S.functionDataset='zmgrin2026_imp'; go('snpfunction')`);
      await until(s, `!!document.getElementById('fnAlleles')`, 60000); await s.wait(150);
      L.carriers = await $l(`(async()=>{ const d=await Data.geneFunction('Zm00001eb116160','zmgrin2026_imp');
        const H=new Set(Data.accessionsFor('zmgrin2026_imp').filter(a=>a.sampleQC==='Heterozygous sample').map(a=>a.id));
        const v=d.damaging.find(x=>x.carriersHom.slice(0,60).concat(x.carriersHet.slice(0,60)).some(id=>H.has(id))) || d.damaging[0];
        FUNCTION.toggle(v.id);
        const chips=[...document.querySelectorAll('.fn-carriers .carrier')];
        return {allele:v.variant, shown:chips.length, marked:chips.filter(c=>c.querySelector('.het-mark')).map(c=>c.textContent.replace(/het$/,'')).sort(),
                hom:v.carriersHom.slice(0,60), het:v.carriersHet.slice(0,60)}; })()`);
      // the exports click a download link, which jsdom reports as a navigation it cannot do
      L.consoleErrors = s.errors.filter(e => !/favicon|Not implemented: navigation/.test(e));
      s.window.close();
      return L;
    };
    R.lineqc = {with: await lineqc(ROOT)};
    // the same pages without js/zmgrin.lineqc.js
    const w = rootWithout(ROOT, 'zmgrin.lineqc.js');
    try { R.lineqc.without = await lineqc(w.dir); } finally { w.cleanup(); }
  }

  /* ---------- SNPCurate (js/snpcurate.data.js from data/curate/snpcurate.source.json) ----------
     The table, the filters and sorts, every record as drawn, and the three buttons of SC0001
     (Carriers in SNPVersity, Gene in SNPFunction, Send to SNPGeo).
     check_snpcurate.py recomputes each number from the stores, the catalogue, the trait file and
     the source. Needs the full stores of the chromosomes the entries are on. */
  if (['chr1', 'chr2', 'chr4', 'chr5', 'chr6', 'chr8', 'chr9', 'chr10'].every(c => (R.store || {})[c] > 100000)){
    const s12 = await openSite(ROOT); const $c = s12.$eval; const K = R.curate = {};
    $c('S.curateId=null; go("snpcurate")');
    K.nav = $c('[...document.querySelectorAll("#nav .navitem")].map(b=>b.textContent.trim().replace(/\\s+/g," ")).filter(t=>/SNPCurate/.test(t))');
    K.legend = $c('[...document.querySelectorAll("#curLegend .cur-lg")].map(d=>({badge:d.querySelector(".cur-badge").className, glyph:d.querySelector(".cur-badge").textContent, text:d.textContent.replace(/\\s+/g," ").trim()}))');
    const tableRows = `[...document.querySelectorAll('#curTable tbody tr')].map(tr=>({id:tr.dataset.id, badge:tr.querySelector('.cur-badge').className,
      glyph:tr.querySelector('.cur-badge').textContent, cells:[...tr.children].slice(1).map(td=>td.textContent.replace(/\\s+/g,' ').trim())}))`;
    K.table = $c(tableRows);
    const ids = sel => $c(`(()=>{ ${sel}; return [...document.querySelectorAll('#curTable tbody tr')].map(tr=>tr.dataset.id); })()`);
    K.filters = {gold: ids(`CURATE.setFilter('fMark','gold')`), white: ids(`CURATE.setFilter('fMark','white')`),
                 site: ids(`CURATE.setFilter('fMark','all'); CURATE.setFilter('fStatus','site')`),
                 kernel: ids(`CURATE.setFilter('fStatus','all'); CURATE.setFilter('fText','kernel')`),
                 byCarriers: ids(`CURATE.setFilter('fText',''); CURATE.sort('carriers')`), byGene: ids(`CURATE.sort('gene')`)};
    K.records = {};
    for (const id of $c('window.SNP_CURATE.entries.map(e=>e.id)')){
      $c(`S.curateId=null; CURATE.open(${JSON.stringify(id)})`);
      K.records[id] = $c(`(()=>{ const r=document.querySelector('.cur-record'); if(!r) return null; const T=e=>e?e.textContent.replace(/\\s+/g,' ').trim():null;
        const minis=[...r.querySelectorAll('.cur-two .cur-mini')];
        return {badge:r.querySelector('.cur-rh .cur-badge').className, head:T(r.querySelector('.cur-rh > div')),
          facts:[...r.querySelectorAll('.cur-facts > div')].map(T), scores:[...r.querySelectorAll('.cur-score')].map(d=>[...d.children].map(c=>c.textContent.trim())),
          subpop:minis[0]?[...minis[0].querySelectorAll('tr')].map(T):null, country:minis[1]?[...minis[1].querySelectorAll('tr')].map(T):null,
          trait:[...r.querySelectorAll('.cur-trait tbody tr')].map(T), traitHead:T([...r.querySelectorAll('.cur-k')].find(k=>/by genotype/.test(k.textContent))),
          why:T(r.querySelector('.cur-why')), review:T(r.querySelector('.cur-review')), refs:[...r.querySelectorAll('.cur-refs li')].map(T),
          dois:[...r.querySelectorAll('.cur-refs a')].map(a=>a.getAttribute('href')), note:[...r.querySelectorAll('p')].map(T),
          buttons:[...r.querySelectorAll('.cur-actions button')].map(b=>b.textContent.trim())}; })()`);
    }
    // the three buttons on SC0001
    $c(`openCurate('SC0001')`);
    await $c(`CURATE.toVersity('SC0001')`); await s12.wait(300);
    K.toVersity = {tool: $c('S.tool'), selected: $c('[...S.selected].sort()'), chr: $c('S.chr'), start: $c('S.start'), end: $c('S.end')};
    $c(`openCurate('SC0001'); CURATE.toFunction('SC0001')`); await s12.wait(200);
    K.toFunction = {tool: $c('S.tool'), gene: $c('(document.getElementById("fnGeneInput")||{}).value||null')};
    await until(s12, `!!document.getElementById('fnAlleles') || !!document.querySelector('#page .fn-h')`, 60000); await s12.wait(200);
    $c(`openCurate('SC0001')`);
    await $c(`CURATE.toMap('SC0001')`); await s12.wait(400);
    K.toMap = {tool: $c('S.tool'), rows: $c('GEO.rows.map(r=>[r.pos,r.ref,r.alt])'), accs: $c('(S.geoInput&&S.geoInput.accs||[]).length')};
    await s12.wait(300);
    K.data = $c('JSON.parse(JSON.stringify(window.SNP_CURATE))');
    K.consoleErrors = s12.errors.filter(e => !/favicon/.test(e));
    s12.window.close();
  }

  /* ---------- SNPCurate marks in the other tools ----------
     SNPVersity (the tga1 interval, the 7 Z.parviglumis lines + the 26 NAM lines: badge beside the
     position, the line above the table, the badge opening the record), SNPFunction's "Curated
     alleles" block (su1, Bx13, DGAT1-2), SNPImpact on tga1 under the default filter, SNPGeo's table
     and label. Then test-only entries added to the loaded copy (never to the source): su1 G627W
     (HET_ONLY, 31 het / 0 hom) must stay in SNPImpact's default view with its pill and badge and be
     listed by SNPFunction; a coding variant of Zm00001eb406050 must get SNPFold's ring and badge.
     Then the same pages without js/snpcurate.data.js: no badge, no block, no error. */
  if ((R.curate || null) !== null){
    const marks = async (root, withData) => {
      const s = await openSite(root); const $m = s.$eval, M = {};
      const lines = `Data.accessionsFor('zmgrin2026_imp').filter(a=>a.subpop==='Z.parviglumis').map(a=>a.id).concat(Data.accessionsFor('zmgrin2026_imp').filter(a=>a.namFounder).map(a=>a.id))`;
      M.versity = await $m(`(async()=>{ go('snpversity'); const ids=${lines};
        const r=await Data.queryVariants('zmgrin2026_imp','chr4',46647932,46652896,ids); r.q={dataset:'zmgrin2026_imp',chr:'chr4',lo:46647932,hi:46652896};
        S.results=r; S.page=1; renderResults();
        const b=[...document.querySelectorAll('#rtBody td.c-pos .cur-badge')].map(x=>({pos:x.closest('td').querySelector('a').textContent, cls:x.className, id:x.dataset.curate, glyph:x.textContent}));
        const line=(document.getElementById('versityCurated')||{}).textContent||null;
        const first=document.querySelector('#rtBody td.c-pos .cur-badge'); if (first) first.click();
        return {lines:ids.length, rows:r.rows.length, badges:b, line, opened:{tool:S.tool, id:S.curateId}}; })()`);
      M.func = {};
      for (const [k, g] of [['su1', 'Zm00001eb174590'], ['Bx13', 'Zm00001eb116010'], ['DGAT1-2', 'Zm00001eb277490']]){
        $m(`S.functionGene='${g}'; S.functionDataset='zmgrin2026_imp'; go('snpfunction')`);
        await until(s, `!!document.getElementById('fnAlleles') || /Damaging/.test((document.querySelector('#page .card.pad:last-child .fn-h')||{}).textContent||'')`, 60000); await s.wait(150);
        M.func[k] = $m(`({block:[...document.querySelectorAll('#fnCurated .fn-cur-item')].map(d=>({id:d.dataset.curate, cls:d.querySelector('.cur-badge').className, text:d.textContent.replace(/\\s+/g,' ').trim()})),
          listPos:[...document.querySelectorAll('#fnAlleles tbody tr.imp-row')].map(tr=>tr.getAttribute('data-allele'))})`);
        M.func[k].list = await $m(`Data.geneFunction('${g}','zmgrin2026_imp').then(d=>d.damaging.map(v=>[v.pos,v.ref,v.alt]))`);
      }
      const impact = async (lo, hi) => $m(`(async()=>{ go('snpversity'); const ids=Data.accessionsFor('zmgrin2026_imp').filter(a=>a.namFounder).map(a=>a.id);
        const r=await Data.queryVariants('zmgrin2026_imp','chr4',${lo},${hi},ids); r.q={dataset:'zmgrin2026_imp',chr:'chr4',lo:${lo},hi:${hi}};
        S.results=r; S.impactInput=resultHandoff(r); go('snpimpact');
        const rows=[...document.querySelectorAll('table.imp tbody tr')];
        return {filter:[...document.querySelectorAll('.imp-filters select')].map(x=>x.value).pop()||null, rows:rows.length,
          curated:rows.filter(tr=>tr.querySelector('.cur-badge')).map(tr=>({variant:tr.children[1].textContent.replace(/[★☆○]/g,''), cls:tr.querySelector('.cur-badge').className,
            id:tr.querySelector('.cur-badge').dataset.curate, qc:(tr.querySelector('.qcp')||{}).textContent||null}))}; })()`);
      M.impactTga1 = await impact(46647932, 46652896);
      M.geo = await $m(`(async()=>{ go('snpgeo'); document.getElementById('geoGeneInput').value='Zm00001eb175150'; await geoLookupGene();
        await new Promise(r=>setTimeout(r,400)); const i=GEO.rows.findIndex(r=>r.pos===46648374); if (i>=0) geoSelectSnp(i);
        return {rows:GEO.rows.length, badges:[...document.querySelectorAll('#geoTable .cur-badge')].map(b=>b.dataset.curate), label:!!document.querySelector('.geo-pane-sub .cur-badge')}; })()`);
      await s.wait(300);
      if (withData){
        // test-only entries, added to the loaded copy only
        M.testEntry = $m(`(()=>{ const e={id:'SC9901', gene:'Zm00001eb174590', symbol:'su1', label:'G627W (test only)', role:'associated', status:'site',
          chr:'chr4', pos:43437627, ref:'G', alt:'T', trait:'test', refs:[], mark:'silver', site:{nHet:31, nHom:0, nMiss:0, qc:'HET_ONLY', priority:'TOP'}};
          window.SNP_CURATE.entries.push(e); return Data.curatedAt('chr4',43437627,'G','T')===e; })()`);
        M.impactSu1 = await impact(43430007, 43438753);
        $m(`S.functionGene='Zm00001eb174590'; go('snpfunction')`);
        await until(s, `!!document.getElementById('fnAlleles')`, 60000); await s.wait(150);
        M.funcSu1Test = $m(`[...document.querySelectorAll('#fnCurated .fn-cur-item')].map(d=>d.dataset.curate)`);
        M.foldTest = await $m(`(async()=>{ const d=await Data.geneFunction('Zm00001eb406050','zmgrin2026_imp'); const f=d.foldVariants.find(v=>Data.qcUsable(v.qc));
          window.SNP_CURATE.entries.push({id:'SC9902', gene:'Zm00001eb406050', symbol:'test', label:f.variant+' (test only)', role:'causal', status:'site',
            chr:d.chr, pos:f.pos, ref:f.refNt, alt:f.altNt, trait:'test', refs:[], mark:'gold', site:{nHet:f.nHet, nHom:f.nHom, nMiss:0, qc:f.qc, priority:f.priority}});
          return {pos:f.pos, variant:f.variant}; })()`);
        $m(`goFold('Zm00001eb406050')`);
        await until(s, `S.tool==='snpfold' && !document.querySelector('#page .spinner') && !!document.querySelector('.fold-context')`, 60000); await s.wait(200);
        M.foldTest.ring = $m(`[...document.querySelectorAll('#foldTrack .cur-ring')].map(c=>c.dataset.curate)`);
        M.foldTest.table = $m(`[...document.querySelectorAll('#foldTableBody .cur-badge')].map(b=>b.dataset.curate)`);
        M.sourceUntouched = $m(`window.SNP_CURATE.entries.filter(e=>/^SC99/.test(e.id)).length`);
      } else {
        $m(`S.curateId=null; go('snpcurate')`);
        M.curatePage = $m(`({empty:!!document.querySelector('#page .empty-state'), text:document.querySelector('#page .empty-state h3')?.textContent||null})`);
      }
      M.consoleErrors = s.errors.filter(e => !/favicon/.test(e));
      s.window.close();
      return M;
    };
    R.curateMarks = {with: await marks(ROOT, true)};
    const w = rootWithout(ROOT, 'snpcurate.data.js');
    try { R.curateMarks.without = await marks(w.dir, false); } finally { w.cleanup(); }
  }

  /* ---------- the change list of 3 October 2026 (check_ui_changes.py) ----------
     Name and tagline; SNPVersity's maxR² to hundredths, two-line PlantCAD headers, MaizeGDB gene
     links, a curated row on gold; "Load data from SNPVersity" in SNPTree, SNPImpact and SNPCompare;
     SNPCompare's GRIN accession column; the reference lines hand-off of SNPFunction. (Widths at 375 px
     are checked in a browser: jsdom does no layout.) */
  if (['chr2', 'chr4'].every(c => (R.store || {})[c] > 100000)){
    const s13 = await openSite(ROOT); const $u = s13.$eval; const L = R.uiList = {};
    L.brand = $u(`({title:document.title, rail:document.querySelector('.brand .name').textContent, railTag:document.querySelector('.brand .tag').textContent,
      mast:document.querySelector('.mg-kicker').textContent, mastTag:document.querySelector('.mg-sub').textContent, crumb:document.querySelector('.crumb > b').textContent})`);
    // empty tools before SNPVersity has a result
    L.emptyBefore = {};
    for (const t of ['snptree', 'snpimpact', 'snpcompare']){ $u(`go('${t}')`); await s13.wait(t === 'snpcompare' ? 400 : 100); L.emptyBefore[t] = $u(`!!document.getElementById('loadVersity')`); }
    const nam = 'Data.accessionsFor("zmgrin2026_imp").filter(a=>a.namFounder).map(a=>a.id)';
    L.versity = await $u(`(async()=>{ go('snpversity'); const r=await Data.queryVariants('zmgrin2026_imp','chr4',46647932,46652896,${nam});
      r.q={dataset:'zmgrin2026_imp',chr:'chr4',lo:46647932,hi:46652896}; S.results=r; S.page=1; S.fQc=null; renderResults();
      const hdr=[...document.querySelectorAll('#rtBody table.vcf thead th[data-col]')]; const col=k=>hdr.findIndex(t=>t.dataset.col===k);
      const rows=[...document.querySelectorAll('#rtBody table.vcf tbody tr')];
      const r2i=4+col('r2');
      const cur=rows.filter(tr=>tr.classList.contains('cur-row'));
      return {vcf:r.vcfUrl, r2:rows.map(tr=>[tr.children[1].querySelector('a').textContent, tr.children[r2i].textContent.trim()]),
        pcHead:hdr.filter(t=>/^pc/.test(t.dataset.col)).map(t=>t.innerHTML), otherHead:hdr.filter(t=>/^(evo2|esm)/.test(t.dataset.col)).map(t=>t.innerHTML),
        curRows:cur.map(tr=>({cls:tr.className, id:tr.dataset.curate, pos:tr.children[1].querySelector('a').textContent,
          plain:[...tr.children].filter(td=>!td.classList.contains('score')&&!td.classList.contains('gt')).length,
          score:[...tr.children].filter(td=>td.classList.contains('score')).length, gt:[...tr.children].filter(td=>td.classList.contains('gt')).length})),
        genes:(()=>{ const d=document.querySelector('#rtBody details'); return d?[...d.querySelectorAll('div > a.c-mono')].map(a=>({gene:a.textContent, href:a.getAttribute('href'),
          maizegdb:[...a.parentElement.querySelectorAll('a')].filter(x=>/MaizeGDB/.test(x.textContent)).map(x=>x.getAttribute('href'))})):[]; })()}; })()`);
    // the empty tools offer the result, and the button loads it
    L.load = {};
    for (const [t, check] of [['snptree', `!!(SNPTree._ST.input && SNPTree._ST.input.rows && SNPTree._ST.input.rows.length===S.results.rows.length)`],
                              ['snpimpact', `document.querySelectorAll('table.imp tbody tr').length>0`],
                              ['snpcompare', `[...document.querySelectorAll('#page .qbtn')].some(b=>/This region/.test(b.textContent)&&!b.disabled)`]]){
      $u(`S.${t === 'snptree' ? 'treeInput' : t === 'snpimpact' ? 'impactInput' : 'compareInput'}=null; go('${t}')`); await s13.wait(t === 'snpcompare' ? 400 : 100);
      const offer = $u(`(document.getElementById('loadVersity')||{}).textContent||null`);
      $u(`(document.querySelector('#loadVersity button')||{click(){}}).click()`); await s13.wait(t === 'snptree' ? 600 : 300);
      L.load[t] = {offer: offer && offer.replace(/\s+/g, ' ').trim(), tool: $u('S.tool'), loaded: $u(check), block: $u(`!!document.getElementById('loadVersity')`)};
    }
    // SNPCompare: GRIN accession column (genome-wide table)
    $u(`S.compareInput=null; go('snpcompare')`); await s13.wait(400);
    $u(`SNPCompare.setMode('global'); SNPCompare.setView('table')`);
    await until(s13, `document.querySelectorAll('.cmp-table tbody tr').length>0`, 20000);
    L.compare = $u(`(()=>{ const h=[...document.querySelectorAll('.cmp-table thead th')].map(t=>t.textContent.replace(/[▾▴]/g,'').trim()); const i=h.indexOf('GRIN accession'), j=h.indexOf('Accession ID');
      return {head:h, rows:[...document.querySelectorAll('.cmp-table tbody tr')].map(tr=>[tr.children[j].textContent, tr.children[i]?tr.children[i].textContent:null])}; })()`);
    // SNPFunction: the reference lines of ZmWAK T102A to SNPVersity (replace)
    $u(`S.functionGene='Zm00001eb116160'; S.functionDataset='zmgrin2026_imp'; go('snpfunction')`);
    await until(s13, `!!document.getElementById('fnAlleles')`, 60000); await s13.wait(150);
    L.reference = await $u(`(async()=>{ const d=await Data.geneFunction('Zm00001eb116160','zmgrin2026_imp'); const v=d.damaging.find(x=>x.variant==='p.T102A');
      FUNCTION.toggle(v.id); const btn=[...document.querySelectorAll('.fn-carriers .fn-sendrow button')].map(b=>b.textContent.trim());
      Handoff.setMode && Handoff.setMode('replace'); FUNCTION.toVersity(v.id,'ref'); await new Promise(r=>setTimeout(r,300));
      return {buttons:btn, nRef:v.nRef, het:v.carriersHet, hom:v.carriersHom, miss:v.carriersMiss, selected:[...S.selected].sort(), tool:S.tool, vcf:null}; })()`);
    L.consoleErrors = s13.errors.filter(e => !/favicon/.test(e));
    s13.window.close();
  }

  /* ---------- the High Quality set (check_hq_dataset.py) ----------
     zmgrin2026_hq beside zmgrin2026_imp: the chr2 GWAS window on both sets (the checker derives
     the HQ rows from the Imputed VCF by the set's rule), labels in each tool, a selection kept
     across the two sets, SNPVersity's Min. maxR² filter, per-set line QC, the genome-wide notes and
     SNPCurate's "not in this set" path. Needs a chr2 HQ store (full or the local test windows). */
  try {
    R.hqStore = JSON.parse(require('child_process').execFileSync(process.env.PYTHON_PATH || 'python3', ['-c',
      'import h5py,json,glob,os,sys\nr={}\nfor f in sorted(glob.glob(sys.argv[1]+"/hdf5/grin2026/zmgrin2026_chr*_HQ.h5")):\n  h=h5py.File(f,"r"); r[os.path.basename(f).split("_")[1]]=int(h["POS"].shape[0]); h.close()\nprint(json.dumps(r))', ROOT]).toString());
  } catch (e) { R.hqStore = {error: String(e.message || e).slice(0, 200)}; }
  if ((R.hqStore || {}).chr2 > 0){
    const s14 = await openSite(ROOT); const $h = s14.$eval; const H = R.hq = {};
    const LO = 4491424, HI = 4499434;
    H.datasets = $h(`Data.datasets().map(d=>({id:d.id, family:d.family, label:Data.datasetLabel(d.id), sub:d.sub, lineQc:d.lineQc||null}))`);
    H.cards = $h(`[...document.querySelectorAll('#dsGrid .ds')].map(e=>e.querySelector('.t').textContent+' | '+e.querySelector('.ref').textContent)`);
    // a curated selection survives a switch to the other set of the family, and back
    H.keep = $h(`(()=>{ const nam=Data.accessionsFor('zmgrin2026_imp').filter(a=>a.namFounder).map(a=>a.id);
      S.selected.clear(); nam.forEach(i=>S.selected.add(i)); S.selected.add('ZmG_Mo17'); S.selected.add('ZmG_PHG39');
      const before=[...S.selected].sort(); selectDataset('zmgrin2026_hq'); const hq=[...S.selected].sort(), ds1=S.dataset;
      selectDataset('zmgrin2026_imp'); const back=[...S.selected].sort();
      return {before, hq, back, ds1, ds2:S.dataset}; })()`);
    // a hand-off into the other set of the family keeps 'add'
    H.handoff = $h(`(()=>{ S.pendingVersity={from:'harness', dataset:'zmgrin2026_hq', chr:'chr2', start:${LO}, end:${HI}, accessions:['ZmG_B73','ZmG_W22'], merge:'add'};
      const n0=S.selected.size; const i=applyPendingRequest(); const html=inboundBanner(i);
      return {n0, merge:i.merge, crossDataset:i.crossDataset, crossFamily:i.crossFamily, dataset:S.dataset, n:S.selected.size,
              hint:(html.match(/Dataset changed[^<]*/)||[''])[0]}; })()`);
    // the shared hand-off control: a set of the same family is not "a different dataset"
    H.control = $h(`(()=>{ const h=Handoff.controlHTML({dataset:'zmgrin2026_imp'}); return {dataset:S.dataset, disabled:/ disabled/.test(h), reset:/reset either way/.test(h)}; })()`);
    // the window on both sets, all 26 NAM lines
    const nam = `Data.accessionsFor('zmgrin2026_imp').filter(a=>a.namFounder).map(a=>a.id)`;
    H.query = {};
    for (const ds of ['zmgrin2026_imp', 'zmgrin2026_hq']){
      H.query[ds] = await $h(`(async()=>{ go('snpversity'); selectDataset('${ds}'); const r=await Data.queryVariants('${ds}','chr2',${LO},${HI},${nam});
        r.q={dataset:'${ds}',chr:'chr2',lo:${LO},hi:${HI}}; S.results=r; S.page=1; S.fQc=null; S.fR2=0; S.fMaf=0; S.fImpact='all'; S.fEffect='all'; renderResults();
        const out={vcf:r.vcfUrl, rows:r.rows.length, r2Field:!!document.getElementById('versityR2'), runbar:(document.querySelector('#runbar b')||{}).textContent||''};
        const set=v=>{ const el=document.getElementById('versityR2'); el.value=v; el.dispatchEvent(new Event('change')); };
        out.filter={};
        for (const v of ['0.5','0.2','2','-1','abc']){ set(v); out.filter[v]={fR2:S.fR2, shown:tableView(S.results.rows).fr.length,
          note:(document.getElementById('versityR2Note')||{}).textContent||'', input:document.getElementById('versityR2').value}; }
        set('0.5'); const el=document.getElementById('versityMaf')||[...document.querySelectorAll('.filterbar input')].find(x=>x.id!=='versityR2');
        el.value='0.1'; el.dispatchEvent(new Event('change')); out.filter.withMaf={shown:tableView(S.results.rows).fr.length};
        S.fMaf=0; S.fR2=0; renderTable();
        out.handoff=resultHandoff(); out.handoff={dataset:out.handoff.dataset, datasetName:out.handoff.datasetName};
        return out; })()`);
    }
    // the filter is left out for a set without maxR²
    H.noR2 = $h(`(()=>{ const f=Data.annotationFields; Data.annotationFields=ds=>f(ds).map(x=>x.key==='r2'?Object.assign({},x,{status:'na'}):x);
      S.fR2=0.5; _annotCache={}; renderTable(); const r={field:!!document.getElementById('versityR2'), shown:tableView(S.results.rows).fr.length};
      Data.annotationFields=f; S.fR2=0; _annotCache={}; renderTable(); return r; })()`);
    // the tools name the set of what they show
    $h(`S.impactInput=resultHandoff(); go('snpimpact')`); await s14.wait(300);
    H.impact = $h(`document.getElementById('page').textContent.includes('MaizeGDB GRIN-linked 2026 · High Quality')`);
    $h(`S.treeInput=resultHandoff(); go('snptree')`); await s14.wait(800);
    H.tree = $h(`(()=>{ const t=document.getElementById('page').textContent; return {label:t.includes('MaizeGDB GRIN-linked 2026 · High Quality'),
      gw:(document.getElementById('treeGW')||{}).textContent||''}; })()`);
    $h(`S.compareInput=null; go('snpcompare')`); await s14.wait(600);
    H.compare = $h(`(document.getElementById('cmpGNote')||{}).textContent||''`);
    H.compareImp = $h(`(()=>{ SNPCompare.setDataset('zmgrin2026_imp'); return (document.getElementById('cmpGNote')||{}).textContent||''; })()`);
    H.fn = await $h(`(async()=>{ const a=await Data.geneFunction('Zm00001eb067740','zmgrin2026_imp'), b=await Data.geneFunction('Zm00001eb067740','zmgrin2026_hq');
      return {imp:{name:a.datasetName, n:a.nVariants}, hq:{name:b.datasetName, n:b.nVariants}}; })()`);
    // per-set line QC
    H.lineqc = $h(`(()=>{ const c=ds=>{ const m={}; Data.accessionsFor(ds).forEach(a=>{ m[a.id]=a.sampleQC; }); return m; }; return {imp:c('zmgrin2026_imp'), hq:c('zmgrin2026_hq')}; })()`);
    // SNPCurate: the set chooser, and a site the HQ rule drops (an entry's maxR² lowered in memory)
    H.curate = await $h(`(async()=>{ S.dataset='zmgrin2026_hq'; S.curateId=null; go('snpcurate');
      const sel=document.getElementById('curDataset'); const o={select:sel?sel.value:null, options:sel?[...sel.options].map(x=>x.textContent):[],
        outRows:document.querySelectorAll('.cur-out').length};
      const e=window.SNP_CURATE.entries.find(x=>x.site && x.site.nHet+x.site.nHom>=10); const keep=e.site.maxr2; e.site.maxr2=0.05;
      CURATE.open(e.id); o.id=e.id; o.carriers=e.site.nHet+e.site.nHom; o.note=(document.getElementById('curOut')||{}).textContent||'';
      o.row=(document.querySelector('.cur-out')||{}).textContent||''; o.map=[...document.querySelectorAll('.cur-actions button')].map(b=>[b.textContent.trim(), b.disabled]);
      CURATE.setDataset('zmgrin2026_imp'); o.imp={note:!!document.getElementById('curOut'), rows:document.querySelectorAll('.cur-out').length};
      e.site.maxr2=keep; CURATE.close(); return o; })()`);
    H.consoleErrors = s14.errors.filter(e => !/favicon/.test(e));
    s14.window.close();
  }

  /* ---------- Contact us and GWAS Explorer's "Add your results" (check_feedback.py) ----------
     The Jira collector script is external, so the Loader serves it empty: its triggerFunction is
     called here with a stand-in for showCollectorDialog. */
  { const s15 = await openSite(ROOT); const $f = s15.$eval; const F = R.feedback = {};
    F.header = $f(`[...document.querySelectorAll('.mg-nav a.mg-help')].map(a=>({href:a.getAttribute('href'), cls:a.className,
      aria:a.getAttribute('aria-label'), label:(a.querySelector('.mg-lbl')||{}).textContent||'', svg:!!a.querySelector('svg')}))`);
    F.props = $f(`(()=>{ const p=(window.ATL_JQ_PAGE_PROPS||{})['883299e6']; return p ? {trigger:typeof p.triggerFunction, fields:p.fieldValues} : null; })()`);
    // the trigger hooks every .feedback-form link, also ones drawn later
    $f(`window.__shown=0; window.ATL_JQ_PAGE_PROPS['883299e6'].triggerFunction(()=>{ window.__shown++; })`);
    F.headerClick = $f(`(()=>{ const ev=new MouseEvent('click',{bubbles:true,cancelable:true}); document.querySelector('.mg-nav a.feedback-form').dispatchEvent(ev);
      return {shown:window.__shown, prevented:ev.defaultPrevented, hash:location.hash}; })()`);
    // Help: only the Help button is marked, and leaving Help clears it
    $f(`openHelp()`); await s15.wait(200);
    F.helpOn = $f(`[...document.querySelectorAll('.mg-nav a.mg-help')].map(a=>a.classList.contains('on'))`);
    $f(`go('snpversity')`); await s15.wait(100);
    F.afterGo = $f(`[...document.querySelectorAll('.mg-nav a.mg-help')].map(a=>a.classList.contains('on'))`);
    // GWAS Explorer: the dialog, its table, and its contact link
    $f(`go('snpgwas')`); await until(s15, `!!document.getElementById('gwxOpenContributeBtn')`, 20000);
    F.gwas = $f(`(()=>{ const o={btn:document.getElementById('gwxOpenContributeBtn').textContent, exportBtn:!!document.getElementById('gwxOpenExportBtn')};
      const pop=()=>document.getElementById('gwxContributePopup').classList.contains('open');
      o.closedAtFirst=!pop(); document.getElementById('gwxOpenContributeBtn').click(); o.opened=pop();
      o.rows=[...document.querySelectorAll('.gwx-contribute-table tbody tr')].map(tr=>[...tr.children].slice(0,2).map(td=>td.textContent));
      document.getElementById('gwxContributeDoneBtn').click(); o.doneCloses=!pop();
      document.getElementById('gwxOpenContributeBtn').click(); const n0=window.__shown;
      const ev=new MouseEvent('click',{bubbles:true,cancelable:true}); document.getElementById('gwxContributeContactLink').dispatchEvent(ev);
      o.contact={closes:!pop(), shown:window.__shown-n0, prevented:ev.defaultPrevented, cls:document.getElementById('gwxContributeContactLink').className};
      return o; })()`);
    F.consoleErrors = s15.errors.filter(e => !/favicon/.test(e));
    s15.window.close();
  }

  /* ---------- permalinks: the hash router of core.js (check_permalinks.py) ----------
     A hash the app did not write (a pasted link, Back) is applied on hashchange; a tool writes its
     thing into the hash once it is on screen. jsdom fires hashchange on a location.hash assignment. */
  { const s16 = await openSite(ROOT); const $p = s16.$eval; const P = R.permalinks = {};
    const php = () => s16.log.filter(x => x.url && x.url.endsWith('processForm.php')).length;
    P.boot = $p(`({hash:location.hash, title:document.title, tool:S.tool})`);
    $p(`go('snpcurate'); CURATE.open('SC0003')`); await s16.wait(100);
    P.curate = $p(`({hash:location.hash, title:document.title})`);
    $p(`location.hash='#snpfunction/Zm00001eb277490'`); await s16.wait(400);
    P.func = $p(`({hash:location.hash, tool:S.tool, title:document.title, gene:(document.getElementById('fnGeneInput')||{}).value})`);
    $p(`location.hash='#snpcurate'`); await s16.wait(300);
    P.back = $p(`({tool:S.tool, record:!!document.querySelector('.cur-record'), hash:location.hash})`);
    $p(`location.hash='#snpversity?ds=zmgrin2026_imp&chr=chr4&start=46648300&end=46648450'`);
    for (let i = 0; i < 150; i++){ await s16.wait(200); if ($p(`!!(S.results&&S.results.q&&S.results.q.chr==='chr4')`)) break; }
    await s16.wait(300);
    P.versity = $p(`({tool:S.tool, hash:location.hash, q:S.results&&S.results.q, n:S.results&&S.results.rows&&S.results.rows.length, title:document.title})`);
    P.versity.requests = php();
    $p(`location.hash='#snpcurate'`); await s16.wait(200);
    $p(`location.hash='#snpversity?ds=zmgrin2026_imp&chr=chr4&start=46648300&end=46648450'`); await s16.wait(600);
    P.rerun = {tool: $p(`S.tool`), requests: php()};
    $p(`location.hash='#nosuchtool'`); await s16.wait(200);
    P.unknown = $p(`({tool:S.tool, hash:location.hash})`);
    $p(`location.hash='#snpgwas/tibbscortes2024_nam_asi_intcp'`);
    for (let i = 0; i < 50; i++){ await s16.wait(200); if ($p(`SNPToolBox.registry.snpgwas.activeEntryId()==='tibbscortes2024_nam_asi_intcp' && location.hash.indexOf('/')>0`)) break; }
    P.gwas = $p(`({tool:S.tool, active:SNPToolBox.registry.snpgwas.activeEntryId(), hash:location.hash, title:document.title})`);
    // the former id: an old #snptrait link opens Accession Explorer and the hash becomes #snpaccession
    $p(`location.hash='#snptrait'`); await s16.wait(400);
    P.legacyTrait = $p(`({tool:S.tool, hash:location.hash, title:document.title, grid:!!document.getElementById('traitGrid')})`);
    P.errors = s16.errors.filter(e => !/favicon/.test(e));
    s16.window.close(); }

  /* ---------- PlantCAD2 fallback to the 512-bp score (check_pc2_fallback.py) ----------
     Data.parseVcf on a two-sample VCF text with and without plantcad2_onepass_score; the note in the
     pages is checked by rendering SNPVersity's results and SNPImpact over a parsed result. */
  { const s17 = await openSite(ROOT); const $q = s17.$eval; const F = R.pc2fallback = {};
    const vcf = (onePass) => ['##fileformat=VCFv4.2', '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tZmG_B73\tZmG_B97',
      'chr2\t4491500\t.\tC\tT\t.\t.\tTYPE=missense_variant;EFFECT=MODERATE;GENEMODEL=Zm00001eb067740;SUB=A10V;plantcad1_score=-1.2;plantcad2_score=-2.4'
        + (onePass ? ';plantcad2_onepass_score=-4.6' : '') + ';evo2_score=-0.5;ESM1_score=-5.1;ESM2_score=-4.9;MAF=0.1;NHET=1;NHOM=5;SITEQC=PASS\tGT\t0/0\t1/1'].join('\n');
    const probe = (onePass) => $q(`(()=>{ const r=Data.parseVcf(${JSON.stringify(vcf(onePass))}, ['ZmG_B73','ZmG_B97']).rows[0];
      const c=Data.compositeScore(r,'zmgrin2026_imp');
      return {pc2op:r.pc2op, pc2:r.pc2, is512:!!r.pc2opIs512, flag:Data.pc2Fallback(), compN:c.n, compN4:(c.n===4?4:null), color:scoreColorValue('pc2op', r.pc2op), note:Data.pc2FallbackNote()}; })()`);
    F.without = probe(false);
    // the pages: SNPVersity's result, SNPImpact over it, SNPFunction's burden card, with the fallback on
    $q(`(()=>{ const p=Data.parseVcf(${JSON.stringify(vcf(false))}, ['ZmG_B73','ZmG_B97']);
      S.results={rows:p.rows, accs:[{id:'ZmG_B73'},{id:'ZmG_B97'}], chr:'chr2', q:{dataset:'zmgrin2026_imp', chr:'chr2', lo:4491400, hi:4491600}, sampleCols:p.sampleCols};
      S.selected=new Set(['ZmG_B73','ZmG_B97']); go('snpversity'); renderResults(); })()`);
    const notes = {versity: $q(`!!document.getElementById('versityPc2Note')`)};
    $q(`sendToImpact()`); await s17.wait(300); notes.impact = $q(`!!document.getElementById('impPc2Note')`);
    F.pageNotes = notes;   // SNPFunction queries the store itself (one-pass present locally), so its note is not exercised here
    F.with = probe(true);
    $q(`(()=>{ const p=Data.parseVcf(${JSON.stringify(vcf(true))}, ['ZmG_B73','ZmG_B97']);
      S.results={rows:p.rows, accs:[{id:'ZmG_B73'},{id:'ZmG_B97'}], chr:'chr2', q:{dataset:'zmgrin2026_imp', chr:'chr2', lo:4491400, hi:4491600}, sampleCols:p.sampleCols};
      go('snpversity'); renderResults(); })()`);
    F.pageNotesOff = {versity: $q(`!!document.getElementById('versityPc2Note')`)};
    $q(`sendToImpact()`); await s17.wait(300); F.pageNotesOff.impact = $q(`!!document.getElementById('impPc2Note')`);
    F.errors = s17.errors.filter(e => !/favicon/.test(e));
    s17.window.close(); }

  /* ---------- SNPCurate's Your lines panel (check_curate_lines.py) ---------- */
  if (fs.existsSync(path.join(ROOT, 'js/snpcurate.data.js'))){
    const s18 = await openSite(ROOT); const $l = s18.$eval; const L = R.curateLines = {};
    $l(`go('snpcurate'); CURATE.loadLines('B73\\nIl14H\\nPI 550473\\nP39\\nnotaline')`); await s18.wait(100);
    const read = () => $l(`(()=>{ const t=document.getElementById('curLinesTbl'); if(!t) return null;
      return {cols:[...t.querySelectorAll('thead th.cur-lcol')].map(h=>h.dataset.id),
        rows:[...t.querySelectorAll('tbody tr')].map(tr=>{ const tds=[...tr.querySelectorAll('td')]; const cells=tds.filter(td=>td.classList.contains('cur-lc'));
          const fc={}; cells.forEach((td,i)=>{ fc[t.querySelectorAll('thead th.cur-lcol')[i].dataset.id] = td.classList.contains('cur-lc-favhom')?'hom':td.classList.contains('cur-lc-favhet')?'het':''; });
          return {id:tr.querySelector('.cur-sub').textContent.split(' · ')[0].trim(), cells:cells.map(td=>td.textContent.trim()), favClasses:fc,
                  fav:tds[tds.length-2].textContent.replace(/\s+/g,' ').trim(), alt:tds[tds.length-1].textContent.trim()}; })}; })()`);
    const m = read();
    L.state = $l(`CURATE.linesState()`); L.cols = m ? m.cols : null; L.rows = m ? m.rows : [];
    L.tsv = $l(`CURATE.linesTSV()`); L.hash = $l(`location.hash`);
    $l(`CURATE.selectCarriers('SC0003')`); L.selectCarriers = {selected: $l(`[...S.selected]`), n: $l(`S.selected.size`)};
    $l(`location.hash='#snpversity'`); await s18.wait(200);
    $l(`location.hash='#snpcurate?lines=ZmG_B73,ZmG_IL14H,ZmG_P39'`); await s18.wait(300);
    const m2 = read(); L.route = {ids: $l(`CURATE.linesState().ids`), rows: m2 ? m2.rows.length : 0, tool: $l(`S.tool`)};
    $l(`CURATE.useFounders()`); L.founders = $l(`CURATE.linesState().ids.length`);
    L.errors = s18.errors.filter(e => !/favicon/.test(e));
    s18.window.close(); }

  /* ---------- correctness fixes of 2026-10-21 (check_correctness.py) ----------
     Synthetic three-line hand-offs built from a parsed VCF text: SNPCompare's allele-sharing similarity
     (= 1 - SNPTree's distance), its both-scope race (a slower earlier genome-wide fetch answering
     last), SNPMatrix's cache on a second set of the same size, SNPTree's text box after a new
     hand-off, SNPVersity's hand-off during a running query and its effect filter after a new result. */
  { const s19 = await openSite(ROOT); const $k = s19.$eval; const K = R.correctness = {};
    const mk = (ids, gts, lo) => `(()=>{ const ids=${JSON.stringify(ids)}; const lines=['##fileformat=VCFv4.2','#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\t'+ids.join('\\t')];
      ${JSON.stringify(gts)}.forEach((g,i)=>lines.push('chr2\\t'+(${lo}+i)+'\\t.\\tA\\tG\\t.\\t.\\tTYPE=intron_variant;EFFECT=MODIFIER;GENEMODEL=Zm00001eb067740;MAF=0.2;NHET=1;NHOM=1;SITEQC=PASS\\tGT\\t'+g.join('\\t')));
      const p=Data.parseVcf(lines.join('\\n'), ids); const r={rows:p.rows, accs:ids.map(id=>({id})), chr:'chr2', vcfUrl:'blob:x'+${lo}, q:{dataset:'zmgrin2026_imp', chr:'chr2', lo:${lo}, hi:${lo}+${gts.length}}, sampleCols:p.sampleCols};
      S.results=r; return resultHandoff(r); })()`;
    const G4 = [['0/0','0/1','1/1'],['0/0','0/1','1/1'],['0/0','0/1','1/1'],['0/0','0/1','1/1']];
    const h1 = mk(['ZmG_B73','ZmG_B97','ZmG_MO17'], G4, 4491400);
    const h2 = mk(['ZmG_B73','ZmG_B97','ZmG_OH43'], [['0/0','0/0','1/1'],['0/0','0/0','1/1'],['0/0','0/0','1/1'],['0/0','0/0','1/1']], 4491400);
    // 1. the metric: A ref, B het, C alt at four sites -> AB 0.5, AC 0, BC 0.5; = 1 - SNPTree's distance
    $k(`S.compareInput=${h1}; S.compareRequest={view:'table', mode:'local', autorun:false}; go('snpcompare')`);
    await until(s19, `!!(SNPCompare._ST.input && document.getElementById('cmpFocal'))`, 15000);   // the render checks the genome-wide matrices first
    K.metric = $k(`(()=>{ SNPCompare.setSites('all'); const h=SNPCompare._ST.input;
      const P=SNPCompare.allPairs(SNPCompare.regionInput()); const T=SNPTree.ibsMatrix(h.rows, 3).M;
      return {AB:P.sim[1], AC:P.sim[2], BC:P.sim[5], treeAB:1-T[0][1], treeAC:1-T[0][2], treeBC:1-T[1][2]}; })()`);
    // 2. the both-scope race: focal A's genome-wide fetch answers after focal B's
    K.gAvail = $k(`SNPCompare.globalAvailable()`);
    if (K.gAvail){
      $k(`window.__realFetch=window.fetch; window.__pending={}; window.fetch=function(u,o){ const m=/ibsCompare\\.php.*focal=([^&]+)/.exec(String(u)); if(!m) return window.__realFetch(u,o);
        const f=decodeURIComponent(m[1]); return new Promise(res=>{ window.__pending[f]=()=>res(new Response(JSON.stringify({ids:['ZmG_B73','ZmG_B97','ZmG_MO17'], sim:[f==='ZmG_B73'?0.11:0.99, 0.5, 0.5], miss:[0,0,0]}),{status:200,headers:{'Content-Type':'application/json'}})); }); }`);
      $k(`SNPCompare._ST.globalCache={}; SNPCompare.setMode('both'); SNPCompare.pickFocal('ZmG_B73'); SNPCompare.setView('table')`); await s19.wait(50);
      $k(`SNPCompare.pickFocal('ZmG_B97'); SNPCompare.setView('table')`); await s19.wait(50);
      K.pendingKeys = $k(`Object.keys(window.__pending)`);
      $k(`window.__pending['ZmG_B97'] && window.__pending['ZmG_B97']()`); await s19.wait(150);
      $k(`window.__pending['ZmG_B73'] && window.__pending['ZmG_B73']()`); await s19.wait(150);
      K.race = $k(`({ranFocal:SNPCompare._ST.ranFocal, b73:(SNPCompare._ST.allRows.find(r=>r.id==='ZmG_B73')||{}).gsim, ran:SNPCompare._ST.ran})`);
      $k(`window.fetch=window.__realFetch`);
    }
    // 3. SNPMatrix: a second hand-off of the same size and region is a new build
    K.matrix = $k(`(()=>{ S.matrixInput=${h1}; go('snpmatrix'); SNPMatrix.force(); const a=SNPMatrix._ST.built.labels.slice(), ma=SNPMatrix._ST.built.M[0][2];
      S.matrixInput=${h2}; go('snpmatrix'); SNPMatrix.force(); const b=SNPMatrix._ST.built.labels.slice(), mb=SNPMatrix._ST.built.M[0][1];
      return {first:a, second:b, firstAC:ma, secondAB:mb}; })()`);
    // 4. SNPTree: the text box follows the hand-off
    $k(`S.treeInput=${h1}; go('snptree')`); await s19.wait(400);
    K.tree = {text1: $k(`document.getElementById('fmtOut').value`)};
    K.tree.builtAfterNew = $k(`(()=>{ S.treeInput=${h2}; go('snptree'); return {built:SNPTree._ST.built, text:document.getElementById('fmtOut').value}; })()`);
    await s19.wait(400);
    K.tree.text2 = $k(`document.getElementById('fmtOut').value`);
    // 5. SNPVersity: a hand-off during a running query drops that query's answer
    $k(`window.__q=Data.queryVariants; window.__def=null; Data.queryVariants=function(){ return new Promise(res=>{ window.__def=res; }); }; S.results=null; go('snpversity'); runQuery();`);
    await s19.wait(50);
    $k(`versityRequest({from:'test', dataset:'zmgrin2026_imp', chr:'chr4', start:1000, end:2000, accessions:['ZmG_B73'], merge:'replace'})`); await s19.wait(50);
    $k(`window.__def({rows:[{pos:1,ref:'A',alt:'G',gts:[0]}], accs:[{id:'ZmG_B73'}], chr:'chr10', vcfUrl:'blob:stale'})`); await s19.wait(100);
    K.stale = $k(`({results:S.results===null?null:(S.results.vcfUrl||'set'), chr:S.chr, start:S.start, end:S.end})`);
    $k(`Data.queryVariants=window.__q`);
    // 6. the effect filter after a result without that effect
    K.effect = $k(`(()=>{ S.results={vcfUrl:'blob:e1', rows:[]}; S.fEffect='intron variant'; S.fImpact='all'; S.fMaf=0;
      const v=tableView([{effect:'downstream gene variant', impact:'MODIFIER', maf:0.3, r2:null, qc:'PASS'}]);
      return {fEffect:S.fEffect, shown:v.fr.length, effects:v.effects}; })()`);
    K.errors = s19.errors.filter(e => !/favicon/.test(e));
    s19.window.close(); }

  /* ---------- escaping (check_escaping.py): data strings are text, never markup ----------
     A parsed VCF whose INFO and alleles carry markers (<img id=...>) is rendered in SNPVersity and
     SNPImpact; the shared tooltip shows its attribute as text; PanEffect's not-found message with a
     typed id; the ontology view's outLink keeps a javascript: href out. */
  { const s20 = await openSite(ROOT); const $x = s20.$eval; const X = R.escaping = {};
    const vcf = ['##fileformat=VCFv4.2', '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tZmG_B73\tZmG_B97',
      'chr2\t4491500\t.\tC\tT<img id="xss1">\t.\t.\tTYPE=missense_variant<img id="xss2">;EFFECT=MODERATE;GENEMODEL=Zm00001eb067740<img id="xss3">;SUB=A10V<img id="xss4">;plantcad1_score=-1.2;MAF=0.1;NHET=1;NHOM=5;SITEQC=PASS\tGT\t0/0\t1/1',
      'chr2\t4491600\t.\tA\tG\t.\t.\tTYPE=intron_variant;EFFECT=MODIFIER;GENEMODEL=Zm00001eb067740,Zm00001eb067750<img id="xss5">;SUB=.,.;MAF=0.1;NHET=1;NHOM=5;SITEQC=PASS\tGT\t0/0\t1/1'].join('\n');
    X.versity = $x(`(()=>{ const p=Data.parseVcf(${JSON.stringify(vcf)}, ['ZmG_B73','ZmG_B97']);
      S.results={rows:p.rows, accs:[{id:'ZmG_B73'},{id:'ZmG_B97'}], chr:'chr2', vcfUrl:'blob:esc', q:{dataset:'zmgrin2026_imp', chr:'chr2', lo:4491400, hi:4491700}, sampleCols:p.sampleCols};
      S.fEffect='all'; S.fImpact='all'; S.fMaf=0; go('snpversity'); renderResults();
      const injected=[1,2,3,4,5].filter(i=>document.getElementById('xss'+i)).map(i=>'xss'+i);
      const txt=document.getElementById('rtBody').textContent;
      const opt=[...document.querySelectorAll('#rtBody option')].map(o=>o.textContent).filter(t=>/img/.test(t));
      return {injected, altShown:/T<img id="xss1">/.test(txt), effectShown:/missense variant<img/.test(txt), geneShown:/Zm00001eb067740<img/.test(txt), subShown:/A10V<img/.test(txt), effectOption:opt.length}; })()`);
    // the shared tooltip: hover the ALT cell (its data-tt carries the allele) and the +1 gene marker
    X.tooltip = $x(`(()=>{ const alt=document.querySelector('#rtBody td.c-alt'); alt.dispatchEvent(new MouseEvent('mouseover',{bubbles:true}));
      const t1=document.getElementById('tt').textContent, i1=!!document.getElementById('tt').querySelector('img');
      const more=document.querySelector('#rtBody .gene-more'); let t2=null, i2=null; if(more){ more.dispatchEvent(new MouseEvent('mouseover',{bubbles:true})); t2=document.getElementById('tt').textContent; i2=!!document.getElementById('tt').querySelector('img'); }
      return {altTip:t1, altImg:i1, moreTip:t2, moreImg:i2}; })()`);
    X.impact = $x(`(()=>{ sendToImpact(); const injected=[1,2,3,4,5].filter(i=>document.getElementById('xss'+i)).map(i=>'xss'+i);
      const txt=document.querySelector('table.imp').textContent; return {injected, geneShown:/Zm00001eb067740<img/.test(txt), consShown:/<img/.test(txt)}; })()`);
    $x(`IMPACT.open(document.querySelector('table.imp tbody tr').getAttribute('onclick').match(/'([^']+)'/)[1])`); await s20.wait(300);
    Object.assign(X.impact, $x(`({injectedDetail:[1,2,3,4,5].filter(i=>document.getElementById('xss'+i)).map(i=>'xss'+i),
      detailText:/Gene: ?Zm00001eb067740<img id="xss3">/.test(document.getElementById('page').textContent.replace(/\\s+/g,' '))})`));
    // PanEffect: a typed id that is not found. A plain unknown id first, as the control: the not-found
    // path logs the same errors for any unknown id in jsdom (no pan-genome files locally), and only
    // errors the hostile id adds count.
    $x(`S.pe={gene:'Zm0nothing'}; go('paneffect')`);
    for (let i = 0; i < 40; i++){ await s20.wait(200); if ($x(`!!document.querySelector('#page .text-content, #page .pe-err, #page [style*="color: red"]')`)) break; }
    await s20.wait(500); const controlErrors = new Set(s20.errors.map(e => e.replace(/Zm0nothing/g, 'ID')));
    $x(`S.pe={gene:'Zm0<img id="xss6">'}; go('paneffect')`);
    for (let i = 0; i < 40; i++){ await s20.wait(200); if ($x(`!!document.querySelector('#page .text-content, #page .pe-err, #page [style*="color: red"]')`)) break; }
    await s20.wait(500);
    X.paneffect = $x(`({injected: !!document.getElementById('xss6'), shown: /Zm0<img id="xss6">/.test(document.getElementById('page').textContent),
      hosts: ['search_error','gene-summary','protein-summary','b73','pan-genome','summary'].filter(id=>document.getElementById(id))})`);
    X.errors = s20.errors.filter(e => !/favicon|404|uniprot|paneffect|Element with id/.test(e) && !controlErrors.has(e.replace(/Zm0<img id="xss6">/g, 'ID')));
    s20.window.close(); }

  /* ---------- performance batch (check_performance.py) ---------- */
  { const s21 = await openSite(ROOT); const $v = s21.$eval; const Q = R.performance = {};
    // scripts on demand: d3 with SNPGeo's map, the engine with PanEffect
    const sc = {d3Before: $v(`typeof d3`), peBefore: $v(`typeof runPanEffect`)};
    $v(`go('snpgeo'); document.getElementById('geoGeneInput').value='Zm00001eb174590'; geoLookupGene()`);
    await until(s21, `typeof d3==='object' && !!document.getElementById('geoTable') && GEO.rows.length>100`, 60000); await s21.wait(600);
    sc.d3AfterGeo = $v(`typeof d3`);
    // SNPGeo: a 50-row page, a selection on another page, a selection in place, the arrow key
    Q.geo = $v(`(()=>{ GEO.pageRows=50; GEO.page=null; geoRenderTable();
      const rows=()=>document.querySelectorAll('#geoTable tbody tr').length, pager=()=>(document.querySelector('#geoTable .geo-pager .info')||{}).textContent||'';
      const out={rowsOnPage:rows(), pager:pager(), pages:Math.ceil(GEO.rows.length/50)};
      geoSelectSnp(60); out.sel60={page:GEO.page, active:+(document.querySelector('#geoTable tr.active')||{}).dataset.idx};
      const tb=document.querySelector('#geoTable tbody'); geoSelectSnp(61);
      out.sel61={sameTbody: tb===document.querySelector('#geoTable tbody'), active:+(document.querySelector('#geoTable tr.active')||{}).dataset.idx, nActive:document.querySelectorAll('#geoTable tr.active').length};
      document.dispatchEvent(new KeyboardEvent('keydown',{key:'ArrowDown',bubbles:true}));
      out.key={active:+(document.querySelector('#geoTable tr.active')||{}).dataset.idx, sameTbody: tb===document.querySelector('#geoTable tbody')};
      GEO.pageRows=null; return out; })()`);
    $v(`S.pe={gene:'Zm00001eb406050'}; go('paneffect')`);
    await until(s21, `typeof runPanEffect==='function'`, 60000); await s21.wait(300);
    sc.peAfter = $v(`typeof runPanEffect`); Q.scripts = sc;
    // SNPCompare: clustering against a reference UPGMA, PCoA on known configurations, the matrix gate
    Q.cluster = $v(`(()=>{ const n=12; let seed=7; const rnd=()=>{ seed=(seed*1103515245+12345)%2147483648; return seed/2147483648; };
      const sim=new Float64Array(n*n), both=new Int32Array(n*n), miss=new Float64Array(n*n);
      for(let a=0;a<n;a++){ sim[a*n+a]=1; both[a*n+a]=1000; for(let b=a+1;b<n;b++){ const v=0.5+0.5*rnd(); sim[a*n+b]=sim[b*n+a]=v; both[a*n+b]=both[b*n+a]=1000; } }
      const P={n, total:1000, ids:[...Array(n)].map((_,i)=>'L'+i), sim, both, miss}; const idx=[...Array(n).keys()];
      const c=SNPCompare.cluster(P, idx); const got=[]; (function w(nd){ if(!nd) return; if(nd.leaf===undefined){ got.push(nd.height); w(nd.left); w(nd.right); } })(c.root);
      // reference UPGMA (dense, naive)
      const D=[]; for(let a=0;a<n;a++){ D.push([]); for(let b=0;b<n;b++) D[a].push(a===b?0:1-sim[a*n+b]); }
      let cl=idx.map(i=>({m:[i],s:1})); const ref=[];
      while(cl.length>1){ let bi=0,bj=1,bd=Infinity; for(let a=0;a<cl.length;a++) for(let b=a+1;b<cl.length;b++) if(D[a][b]<bd){ bd=D[a][b]; bi=a; bj=b; }
        ref.push(bd); const A=cl[bi],B=cl[bj]; const nd=[]; for(let c2=0;c2<cl.length;c2++){ if(c2===bi||c2===bj) continue; nd.push((D[bi][c2]*A.s+D[bj][c2]*B.s)/(A.s+B.s)); }
        const keep=cl.filter((_,i)=>i!==bi&&i!==bj); const ND=keep.map((_,i)=>keep.map((_,j)=>D[idx2(i)][idx2(j)])); function idx2(i){ let k=-1; for(let q=0;q<cl.length;q++){ if(q===bi||q===bj) continue; k++; if(k===i) return q; } }
        ND.forEach((row,i)=>row.push(nd[i])); ND.push(nd.concat([0])); cl=keep.concat([{m:A.m.concat(B.m), s:A.s+B.s}]); D.length=0; ND.forEach(r=>D.push(r)); }
      const a1=got.map(x=>+x.toFixed(10)).sort(), a2=ref.map(x=>+x.toFixed(10)).sort();
      return {heightsMatch: JSON.stringify(a1)===JSON.stringify(a2), nMerges:got.length, orderIsPermutation: c.order.slice().sort((x,y)=>x-y).join()===idx.join()}; })()`);
    Q.pcoa = $v(`(()=>{ const mk=(dist)=>{ const n=dist.length, sim=new Float64Array(n*n), both=new Int32Array(n*n), miss=new Float64Array(n*n);
        for(let a=0;a<n;a++) for(let b=0;b<n;b++){ sim[a*n+b]=1-dist[a][b]; both[a*n+b]=1000; } return {n,total:1000,ids:[...Array(n)].map((_,i)=>'L'+i),sim,both,miss}; };
      const line=[[0,1/3,2/3,1],[1/3,0,1/3,2/3],[2/3,1/3,0,1/3],[1,2/3,1/3,0]];
      const r1=SNPCompare.pcoa(mk(line),[0,1,2,3]); const xs=r1.pts.map(p=>p.x); const gaps=[xs[1]-xs[0],xs[2]-xs[1],xs[3]-xs[2]];
      const spaced=gaps.every(g=>Math.abs(Math.abs(g)-Math.abs(gaps[0]))<1e-6);
      const sq=[[0,1,1,1],[1,0,2,2],[1,2,0,2],[1,2,2,0]];   // three points 2 apart, all 1 from a fourth: not embeddable
      const r2=SNPCompare.pcoa(mk(sq),[0,1,2,3]);
      return {line:{v1:r1.v1, v2:r1.v2, spaced, nonEuclid:r1.nonEuclid}, square:{v1:r2.v1, v2:r2.v2, nonEuclid:r2.nonEuclid, finite:r2.pts.every(p=>isFinite(p.x)&&isFinite(p.y))}}; })()`);
    const ids = [...Array(460)].map((_, i) => 'ZmG_X' + i);
    Q.matrixGate = $v(`(()=>{ const ids=${JSON.stringify(ids)}; const lines=['##fileformat=VCFv4.2','#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\t'+ids.join('\\t')];
      for(let i=0;i<40;i++) lines.push('chr2\\t'+(4491400+i)+'\\t.\\tA\\tG\\t.\\t.\\tTYPE=intron_variant;EFFECT=MODIFIER;GENEMODEL=Zm00001eb067740;MAF=0.2;NHET=1;NHOM=1;SITEQC=PASS\\tGT\\t'+ids.map((_,j)=>((i+j)%3===0?'1/1':'0/0')).join('\\t'));
      const p=Data.parseVcf(lines.join('\\n'), ids); const r={rows:p.rows, accs:ids.map(id=>({id})), chr:'chr2', vcfUrl:'blob:m', q:{dataset:'zmgrin2026_imp', chr:'chr2', lo:4491400, hi:4491440}, sampleCols:p.sampleCols}; S.results=r;
      S.compareInput=resultHandoff(r); S.compareRequest={view:'table', mode:'local', autorun:false}; go('snpcompare'); return null; })()`);
    await until(s21, `!!(SNPCompare._ST.input && document.getElementById('cmpFocal'))`, 15000);
    $v(`SNPCompare.setSites('all'); SNPCompare.pickFocal('ZmG_X0'); SNPCompare.setMode('local'); SNPCompare.setView('matrix')`);
    await until(s21, `SNPCompare._ST.ran && /Draw anyway/.test(document.getElementById('cmpViewWrap').textContent)`, 20000);
    Q.matrixGate = $v(`(()=>{ const w=document.getElementById('cmpViewWrap'); const out={n:SNPCompare._ST.input.accs.length, notice:!w.querySelector('canvas'), noticeText:w.textContent.replace(/\\s+/g,' ').trim()};
      SNPCompare.forceMatrix(); out.afterForce=!!document.getElementById('cmpMatrixCv'); return out; })()`);
    Q.errors = s21.errors.filter(e => !/favicon|404|Element with id/.test(e));   // dom.js logs the legacy shell's missing elements
    s21.window.close(); }

  R.requests = site.log.filter(x => x.url && x.url.endsWith('.php')).map(x => ({url: x.url, ms: x.ms, n_genotypes: x.n_genotypes, reply: x.reply && x.reply.slice(0, 160)}));
  R.missingStatic = site.log.filter(x => x.status === 404).map(x => x.url);
  R.consoleErrors = site.errors;
  fs.writeFileSync(path.join(OUT, 'results.json'), JSON.stringify(R));
  const brief = JSON.parse(JSON.stringify(R)); delete brief.snpgeo_gene.allStats; delete brief.snpgeo_gene.accOrder;
  brief.gwas.grinSend.selected = brief.gwas.grinSend.selected.length; delete brief.gwas.defaultSend.ids;
  if (brief.pergene){ delete brief.pergene.geo; Object.values(brief.pergene.genes).forEach(g => { g.fn.v = g.fn.v.length; g.fold = g.fold.length; });
    brief.pergene.versity.markers = brief.pergene.versity.markers.filter(Boolean).length; }
  brief.snptrait.filterSS_Ames_Dent = brief.snptrait.filterSS_Ames_Dent.length; brief.snptrait.rangeKW = brief.snptrait.rangeKW.length; delete brief.snptrait.facetCounts; brief.snptrait.filterPlusIowa = brief.snptrait.filterPlusIowa.length;
  if (brief.siteqcui){ delete brief.siteqcui.jsRule;
    ['on', 'off'].forEach(p => { const u = brief.siteqcui[p]; if (!u) return;
      Object.values(u.versity || {}).forEach(v => { delete v.qcRows; delete v.cellText; }); }); }
  if (brief.lineqc) Object.values(brief.lineqc).forEach(L => { if (L && L.exports){ L.exports.csv = L.exports.csv.length; L.exports.json = L.exports.json.length; } });
  if (brief.curate){ delete brief.curate.data; brief.curate.records = Object.keys(brief.curate.records).length; }
  if (brief.compare) Object.values(brief.compare).forEach(v => { if (v && Array.isArray(v.rows)) { v.top3 = v.rows.slice().sort((x, y) => y[1] - x[1]).slice(0, 3); v.rows = v.rows.length; } });
  fs.writeFileSync(path.join(OUT, 'results_brief.json'), JSON.stringify(brief, null, 1));
  site.window.close();
  console.log('done');
})().catch(e => { console.error('HARNESS FAILURE', e); process.exit(1); });
