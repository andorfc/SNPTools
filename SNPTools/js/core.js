/* =====================================================================
 *  core.js — suite shell: icons, tool registry, shared state, router,
 *  nav, placeholder pages, tooltips, menus. Loaded FIRST.
 *  Tool files (snpversity.js, snpimpact.js, …) register themselves with
 *  SNPToolBox.register(id, { render(page){…} }).  data.js owns all data.
 * ===================================================================== */

/* ================= ICONS ================= */
const ICONS = {
  dna:'<svg viewBox="0 0 24 24" fill="none"><path d="M6 3c3 4 9 4 12 9M6 12c3 4 9 4 12 9" stroke="currentColor" stroke-width="1.7" stroke-linecap="round"/><path d="M7 6h6M9 9h6M9 15h6M11 18h6" stroke="currentColor" stroke-width="1.4" stroke-linecap="round" opacity=".6"/></svg>',
  leaf:'<svg viewBox="0 0 24 24" fill="none"><path d="M5 19c0-8 6-14 14-14 0 8-6 14-14 14z" stroke="currentColor" stroke-width="1.7" stroke-linejoin="round"/><path d="M5 19C9 14 13 11 17 9" stroke="currentColor" stroke-width="1.5" stroke-linecap="round"/></svg>',
  star:'<svg viewBox="0 0 24 24" fill="none"><circle cx="12" cy="12" r="9" stroke="currentColor" stroke-width="1.7"/><path d="M12 7.5l1.3 2.7 3 .4-2.2 2.1.5 3-2.6-1.4-2.6 1.4.5-3-2.2-2.1 3-.4z" fill="currentColor"/></svg>',
  func:'<svg viewBox="0 0 24 24" fill="none"><rect x="3" y="4" width="18" height="14" rx="2" stroke="currentColor" stroke-width="1.7"/><path d="M7 9h6M7 13h10" stroke="currentColor" stroke-width="1.6" stroke-linecap="round"/><circle cx="17" cy="9" r="1.4" fill="currentColor"/></svg>',
  compare:'<svg viewBox="0 0 24 24" fill="none"><rect x="3" y="5" width="7" height="14" rx="1.5" stroke="currentColor" stroke-width="1.7"/><rect x="14" y="5" width="7" height="14" rx="1.5" stroke="currentColor" stroke-width="1.7"/></svg>',
  tree:'<svg viewBox="0 0 24 24" fill="none"><path d="M5 12h5m4 0h5M10 6v12M19 6v12" stroke="currentColor" stroke-width="1.7" stroke-linecap="round"/><circle cx="5" cy="12" r="2" stroke="currentColor" stroke-width="1.6"/><circle cx="19" cy="6" r="2" stroke="currentColor" stroke-width="1.6"/><circle cx="19" cy="18" r="2" stroke="currentColor" stroke-width="1.6"/></svg>',
  grid:'<svg viewBox="0 0 24 24" fill="none"><rect x="4" y="4" width="6" height="6" rx="1" stroke="currentColor" stroke-width="1.7"/><rect x="14" y="4" width="6" height="6" rx="1" stroke="currentColor" stroke-width="1.7"/><rect x="4" y="14" width="6" height="6" rx="1" stroke="currentColor" stroke-width="1.7"/><rect x="14" y="14" width="6" height="6" rx="1" stroke="currentColor" stroke-width="1.7"/></svg>',
  fold:'<svg viewBox="0 0 24 24" fill="none"><path d="M7 4c4 2 4 6 0 8s-4 6 0 8M17 4c-4 2-4 6 0 8s4 6 0 8" stroke="currentColor" stroke-width="1.7" stroke-linecap="round"/></svg>',
  density:'<svg viewBox="0 0 24 24" fill="none"><path d="M4 18V9M9 18V5M14 18v-7M19 18v-4" stroke="currentColor" stroke-width="2" stroke-linecap="round"/></svg>',
  germ:'<svg viewBox="0 0 24 24" fill="none"><path d="M12 21v-7" stroke="currentColor" stroke-width="1.7" stroke-linecap="round"/><path d="M12 14c0-3-2-5-5-5 0 3 2 5 5 5zM12 12c0-3 2-5 5-5 0 3-2 5-5 5z" stroke="currentColor" stroke-width="1.6" stroke-linejoin="round"/></svg>',
  impute:'<svg viewBox="0 0 24 24" fill="none"><path d="M20 12a8 8 0 10-2.3 5.6" stroke="currentColor" stroke-width="1.7" stroke-linecap="round"/><path d="M20 7v5h-5" stroke="currentColor" stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round"/></svg>',
  search:'<svg viewBox="0 0 24 24" fill="none"><circle cx="11" cy="11" r="6" stroke="currentColor" stroke-width="2"/><path d="M16 16l4 4" stroke="currentColor" stroke-width="2" stroke-linecap="round"/></svg>',
  check:'<svg viewBox="0 0 24 24" fill="none"><path d="M5 12l4 4 10-10" stroke="currentColor" stroke-width="3" stroke-linecap="round" stroke-linejoin="round"/></svg>',
  caret:'<svg viewBox="0 0 24 24" fill="none"><path d="M9 6l6 6-6 6" stroke="currentColor" stroke-width="2.2" stroke-linecap="round" stroke-linejoin="round"/></svg>',
  download:'<svg viewBox="0 0 24 24" fill="none"><path d="M12 4v10m0 0l-4-4m4 4l4-4M5 19h14" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"/></svg>',
  table:'<svg viewBox="0 0 24 24" fill="none"><rect x="3" y="4" width="18" height="16" rx="2" stroke="currentColor" stroke-width="1.8"/><path d="M3 9h18M9 9v11" stroke="currentColor" stroke-width="1.6"/></svg>',
  effect:'<svg viewBox="0 0 24 24" fill="none"><rect x="3" y="4" width="18" height="16" rx="2" stroke="currentColor" stroke-width="1.7"/><path d="M8 4v16M13 4v16M3 9h18M3 14h18" stroke="currentColor" stroke-width="1.2" opacity=".6"/></svg>',
  map:'<svg viewBox="0 0 24 24" fill="none"><path d="M6 4l6 4 6-4 6 4v14l-6-4-6 4-6-4V4z" stroke="currentColor" stroke-width="1.7" stroke-linejoin="round"/><path d="M12 8v11M6 8v10M18 8v10" stroke="currentColor" stroke-width="1.3" stroke-linecap="round" opacity=".5"/></svg>',
  gwas:'<svg viewBox="0 0 24 24" fill="none"><path d="M3 20h18" stroke="currentColor" stroke-width="1.7" stroke-linecap="round"/><path d="M3 9h18" stroke="currentColor" stroke-width="1.2" stroke-dasharray="2 2" opacity=".55"/><circle cx="6" cy="16" r="1.3" fill="currentColor"/><circle cx="9" cy="13" r="1.3" fill="currentColor"/><circle cx="12" cy="6" r="1.6" fill="currentColor"/><circle cx="15" cy="14" r="1.3" fill="currentColor"/><circle cx="18" cy="10" r="1.3" fill="currentColor"/></svg>',
  code:'<svg viewBox="0 0 24 24" fill="none"><path d="M8 7l-5 5 5 5M16 7l5 5-5 5" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round"/><path d="M13.5 5l-3 14" stroke="currentColor" stroke-width="1.6" stroke-linecap="round" opacity=".7"/></svg>',
};

/* ================= TOOL REGISTRY ================= */
const GROUPS = [
  {label:'Visualization & Search', tools:['snpversity','snpgwas','snpaccession']},
  {label:'Explore & Analyze', tools:['snpimpact','snpfunction','snpcurate', 'snpfold', 'snpgeo']},
  {label:'Compare & Relate', tools:['snpcompare','snptree']},
  {label:'External plugin', tools:['paneffect','snpapi']},
  //{label:'Impute & Predict', tools:['snpimpute','snpfold']},
  //{label:'Collection', tools:['snpgermplasm']},
];
const TOOLS = {
  snpgwas:{name:'GWAS Explorer', icon:'gwas', color:'#cf8a12', cat:'Visualization & Search',
    tag:'Scan the genome for trait-associated SNPs',
    desc:'Genome-wide Manhattan plot for NAM GWAS results — pan and zoom across all 10 chromosomes, search by SNP ID, and drag-select a peak to inspect its variants. Hand a selected region straight off to SNPVersity to keep exploring.',
    feats:[['gwas','Genome-wide scan','Canvas Manhattan plot across all NAM chromosomes.'],['search','Select a region','Drag a peak to list and filter its SNPs.'],['compare','Hand off region','Send the selected interval to SNPVersity.']]},
  snpversity:{name:'SNPVersity', icon:'dna', color:'#2563eb', cat:'Visualization & Search',
    tag:'Explore variation across lines and populations',
    desc:'Explore extensive variant datasets across maize accessions. Enter a genomic interval, choose accessions, and get a color-coded table plus a downloadable VCF — with allele states, effect annotations, and DNA/protein language-model scores.'},
  snpaccession:{name:'Accession Explorer', icon:'leaf', color:'#1f8a4c', cat:'Visualization & Search',
    tag:'Explore and select maize lines by passport and trait data',
    desc:'Explore the 933 accessions of the GRIN-linked 2026 release by their metadata and phenotypes from GRIN and published literature. Here, you can filter accessions with checkboxes for categorical traits and ranges for continuous, sort and filter the table like a spreadsheet, choose its columns, download it, and send your selection to SNPVersity. <em>Note</em>: GRIN phenotype scoring was conducted across multiple environments and, in many cases, a given accession was measured only once; these values should be treated only as a general overview.',
    feats:[['search','Search & filter','Filter by panel, subpopulation, origin and/or GRIN or published phenotypes, by category or by range.'],['leaf','GRIN & published traits','Passport and evaluation records from the U.S. National Plant Germplasm System (GRIN), plus phenotypes curated from published papers.'],['compare','Download or hand off','Download the table as CSV, TSV or JSON, or send the selected accessions to SNPVersity.']]},
  snpgeo:{name:'SNPGeo', icon:'map', color:'#059669', cat:'Explore & Analyze',
    tag:'Map where each allele is found',
    desc:'Map the geographic distribution of variants: for a gene or a region handed off from SNPVersity, colour countries (and U.S. states, Canadian provinces, Mexican states) by carrier fraction, reference/alternative composition, or alternative-allele frequency over the lines with known origin.',
    feats:[['search','Gene or region','Search a B73 v5 gene model or receive a SNPVersity region.'],['dna','Diploid-aware','Carrier fraction and allele frequency from 0/0, 0/1, 1/1 calls.'],['table','Per-region tables','Per-country and per-state counts with the carrier lines listed.']]},
  snpimpact:{name:'SNPImpact', icon:'star', color:'#7c3aed', cat:'Explore & Analyze',
    tag:'Prioritize candidate variants using AI',
    desc:'Rank variants using AI-based allele scores together with functional annotations. Combine PlantCAD and ESM predictions with predicted effects to prioritize candidate causal variation at scale.',
    feats:[['star','Rank by impact','Order variants by the composite AI score and consequence.'],['func','Score + effect','PlantCAD / ESM scores beside predicted protein effects.'],['compare','Shortlist alleles','Flag alleles for comparison and validation.']]},
  snpfunction:{name:'SNPFunction', icon:'func', color:'#2563eb', cat:'Explore & Analyze',
    tag:'Give variants biological and genomic context',
    desc:'Add biological context by integrating gene models, regulatory features, conservation, and nearby genomic evidence — interpreting variants within their local genomic region.',
    feats:[['func','Gene & domain view','Place variants on gene models and protein domains.'],['dna','Conservation layers','Overlay conservation and functional evidence tracks.'],['search','Local context','Read variants against nearby genomic features.']]},
  snpcurate:{name:'SNPCurate', icon:'check', color:'#a16207', cat:'Explore & Analyze',
    tag:'Published alleles and what this release shows of them',
    desc:'A registry of published maize alleles: validated causal changes, published markers and tagging sites, each with its carriers, Site QC class, scores and trait means in this release, or the reason the release cannot show it.',
    feats:[['check','Curated alleles','Gold, outline and grey marks for what the release can show.'],['dna','Carriers','Hand the carriers to SNPVersity or the allele to SNPGeo.'],['func','Benchmark','The published alleles the paper benchmarks against.']]},
  snpcompare:{name:'SNPCompare', icon:'compare', color:'#0e7490', cat:'Compare & Relate',
    tag:'Compare accessions, loci, and haplotypes',
    desc:'Support side-by-side comparison of selected accessions, loci, or haplotypes to reveal shared and distinguishing variants.',
    feats:[['compare','Side by side','Line up accessions or loci in one view.'],['grid','Shared vs unique','Highlight variants that agree or differ.'],['tree','Haplotype blocks','Compare haplotype structure across sets.']]},
  snptree:{name:'SNPTree', icon:'tree', color:'#15803d', cat:'Compare & Relate',
    tag:'Build local phylogenetic trees',
    desc:'Build local phylogenetic trees from regional variation data to examine evolutionary relationships, introgression, and haplotype structure.',
    feats:[['tree','Regional trees','Neighbor-joining trees from the active region.'],['dna','Introgression','Spot shared ancestry and introgressed blocks.'],['compare','Cluster lines','Group accessions by sequence similarity.']]},
  snpmatrix:{name:'SNPMatrix', icon:'grid', color:'#b45309', cat:'Compare & Relate',
    tag:'Pairwise identity and nearest neighbors',
    desc:'Calculate pairwise identity across all accessions and instantly rank the nearest genetic neighbors to a selected accession.',
    feats:[['grid','Identity matrix','Pairwise identity-by-state across the set.'],['search','Nearest neighbors','Rank closest lines to any accession.'],['density','Similarity heatmap','Read structure at a glance.']]},
  paneffect:{name:'PanEffect', icon:'effect', color:'#b45309', cat:'Explore & Analyze',
    tag:'Predict missense variant effects on proteins',
    desc:'Visualize the predicted effect of every amino-acid substitution across a protein — in B73 and across the maize pan-genome — using ESM protein language-model scores, with Pfam domains and secondary structure for context.',
    feats:[['star','Every substitution','ESM scores for all 20 substitutions at each residue.'],['grid','B73 + pan-genome','Reference view plus natural variation across the pan-genome.'],['func','Domain context','Pfam domains and predicted secondary structure overlaid.']]},
  snpapi:{name:'API and MCP', icon:'code', color:'#475569', cat:'External plugin',
    tag:'Query the toolbox from your own code, or through an AI assistant',
    desc:'Call the Maize SNPToolBox API, structured JSON over HTTP, from your own scripts and pipelines. The same endpoint is also an MCP server, so an AI assistant such as Claude can call it for you. Answers agree with the pages and carry permalinks back to them.'},
  snpimpute:{name:'SNPImpute', icon:'impute', color:'#0891b2', cat:'Impute & Predict',
    tag:'Impute sequence and function',
    desc:'Pan-genome–guided imputation that fills missing genotypes and predicts function across varying depths of sequencing.',
    feats:[['impute','Fill genotypes','Impute missing calls from the pan-genome.'],['dna','Depth aware','Works across light and deep sequencing.'],['func','Predict function','Carry functional predictions through imputation.']]},
  snpfold:{name:'SNPFold', icon:'fold', color:'#be185d', cat:'Impute & Predict',
    tag:'Link variants to protein structure',
    desc:'Link coding variants to protein structure, domain architecture, and AI-based folding or effect predictions.',
    feats:[['fold','Structure view','Map variants onto folded protein models.'],['func','Domain architecture','See which domains a change disrupts.'],['star','Effect prediction','AI predictions of structural impact.']]},
  snpdensity:{name:'SNPDensity', icon:'density', color:'#9333ea', cat:'Collection',
    tag:'SNP and INDEL density and burden',
    desc:'Measure SNP and INDEL density, burden, and distribution across genes and genomic regions to highlight mutational load, constraint, and diversification.',
    feats:[['density','Density tracks','Variant density across genes and regions.'],['star','Mutational load','Surface burden and constraint.'],['search','Diversification','Find rapidly diversifying regions.']]},
  snpgermplasm:{name:'SNPGermplasm', icon:'germ', color:'#16a34a', cat:'Collection',
    tag:'Genotype-driven collection management',
    desc:'Apply genotype-driven analytics to germplasm management — identifying redundancy, uniqueness, and priority materials for curation and deployment.',
    feats:[['germ','Curate collections','Manage accessions with genotype evidence.'],['grid','Redundancy','Find duplicate and unique materials.'],['star','Priority lines','Flag materials for deployment.']]},
};


/* ================= SHARED HELPERS ================= */
function rnd(a,b){return a+Math.random()*(b-a)}
function pick(a){return a[Math.floor(Math.random()*a.length)]}
/* n items drawn uniformly at random, without replacement (a partial Fisher-Yates shuffle).
   arr.sort(()=>Math.random()-.5) is not a uniform shuffle: it leans toward the input order. */
function randomSample(arr, n){
  const a=arr.slice(), k=Math.max(0, Math.min(n, a.length));
  for(let i=0;i<k;i++){ const j=i+Math.floor(Math.random()*(a.length-i)); const t=a[i]; a[i]=a[j]; a[j]=t; }
  return a.slice(0, k);
}

/* ---- scripts loaded on demand: one <script> per URL, once, in order ----
   d3 and the PanEffect engine (about 1 MB together) used to load on every page view; a tool that
   needs them calls this when it opens (SNPGeo, PanEffect). A failed load rejects. */
const D3_URL='https://d3js.org/d3.v5.min.js';
const _scriptLoads={};
function loadScriptOnce(src){
  if(_scriptLoads[src]) return _scriptLoads[src];
  _scriptLoads[src]=new Promise((resolve,reject)=>{
    const el=document.createElement('script'); el.src=src; el.async=false;
    el.onload=()=>resolve(src); el.onerror=()=>{ delete _scriptLoads[src]; reject(new Error('could not load '+src)); };
    document.head.appendChild(el);
  });
  return _scriptLoads[src];
}
async function loadScriptsOnce(srcs){ for(const s of srcs) await loadScriptOnce(s); }

/* ---- MaizeGDB gene model links — shared across tools ---- */
const MAIZEGDB_GENE_BASE = 'https://www.maizegdb.org/gene_center/gene/';
function maizegdbGeneURL(g){ return MAIZEGDB_GENE_BASE + encodeURIComponent(g); }
/* True only for a bare single gene model id — intergenic / boundary loci are
   encoded as ranges (contain "..") and are not single gene models. */
function isSingleGeneModel(g){ return !!g && g!=='—' && !String(g).includes('..') && !/\s/.test(g); }

/* ================= SHARED STATE =================
   Cross-tool query context lives here (region + selected accessions) so a
   selection made in one tool can flow into another. Tool-only view-state
   should live inside that tool\u2019s own file (see IMP in snpimpact.js). */
const S = {
  tool:'snpversity',
  dataset:'zmgrin2026_imp',        // initial release: the GRIN-linked 2026 set (was mgdb2026_hq)
  chr:'chr6', start:115182677, end:115191578, perPage:100,   // DGAT1-2 (Zm00001eb277490) ± 1 kb; snpversity.js sets the same
  selected:new Set(),
  results:null, page:1,
  fImpact:'all', fEffect:'all', fMaf:0, fR2:0,
  fQc:null,                        // Site QC filter; null = Data.SITE_QC_DEFAULTS.versity (data.js loads later)
};

/* ================= TOOL REGISTRY ================= */
const SNPToolBox = { registry:{}, register(id,def){ this.registry[id]=def; } };

/* ================= RENDER NAV ================= */
function renderNav(){
  const nav=document.getElementById('nav');
  nav.innerHTML = GROUPS.map(g=>`
    <div class="navgroup">
      <div class="gl">${g.label}</div>
      ${g.tools.map(id=>{
        const t=TOOLS[id]; const active=id===S.tool?'active':'';
        const _bl={snpgwas:'new',snpversity:'updated',snpaccession:'new',snpgeo:'new',snptree:'new',snpcompare:'new',snpimpact:'new',snpfold:'new',snpfunction:'new',snpcurate:'new',snpmatrix:'new',paneffect:'new'}[id]||'soon';
        const _bc={new:'#1f8a4c',updated:'#2563eb',demo:'#2563eb',soon:'#c0362c'}[_bl];
        const soon=`<span class="soon" style="color:${_bc};border-color:${_bc}">${_bl}</span>`;
        return `<button class="navitem ${active}" onclick="go('${id}')">
          <span class="ico">${ICONS[t.icon]}</span><span>${t.name}</span>${soon}</button>`;
      }).join('')}
    </div>`).join('');
  // hydrate send-menu icons
  document.querySelectorAll('[data-ico]').forEach(e=>{e.innerHTML=ICONS[e.dataset.ico]||'';e.style.display='inline-flex';e.style.width='16px';e.style.color='var(--blue-600)';});
}


/* ================= ROUTER + PERMALINKS =================
   The URL hash names the tool and, for a tool that opens on one thing, that thing, so a link
   can open a record, a gene or a region:
     #snpcurate/SC0003            #snpfunction/Zm00001eb277490     #snpfold/Zm00001eb277490
     #snpgeo/Zm00001eb277490      #paneffect/Zm00001eb277490       #snpgwas/<dataset id>
     #snpversity?ds=zmgrin2026_imp&chr=chr6&start=115183121&end=115185121   (runs the query)
     #<tool>                      any other tool, or a tool without its thing
   go() writes "#<tool>"; a tool writes its thing with setRoute() once it is on screen. Each write
   is a history entry, so Back returns to the previous tool or thing. A hash the app did not write
   (Back, Forward, a pasted link, the first load) is applied by applyRoute(). The tab title follows:
   "Maize SNPToolBox · SNPCurate · DGAT1-2 F469 insertion". */
const ROUTE = {current:''};
function routeHash(id, thing, query){ return '#'+id+(thing?'/'+encodeURIComponent(thing):'')+(query?'?'+query:''); }
/* the tool's thing on screen: thing = a gene, a record id, a dataset id (encoded in the hash),
   label = what the tab title says for it, query = SNPVersity's region */
function setRoute(id, thing, label, query){
  const h=routeHash(id, thing, query);
  ROUTE.current=h;
  if(location.hash!==h){ try{ location.hash=h; }catch(e){} }
  document.title='Maize SNPToolBox · '+((TOOLS[id]&&TOOLS[id].name)||id)+(label?' · '+label:'');
}
/* former tool ids, kept so old links and bookmarks still open their tool (permanent):
   #snptrait opens Accession Explorer, now #snpaccession */
const ROUTE_ALIAS = {snptrait:'snpaccession'};
function parseRoute(h){
  const m=/^#([a-z]+)(?:\/([^?]*))?(?:\?(.*))?$/.exec(h||'');
  const alias=m&&ROUTE_ALIAS[m[1]]?m[1]:'';
  if(alias) m[1]=ROUTE_ALIAS[alias];
  if(!m||!TOOLS[m[1]]) return null;
  let thing=''; try{ thing=decodeURIComponent(m[2]||''); }catch(e){ thing=m[2]||''; }
  return {id:m[1], thing, q:new URLSearchParams(m[3]||''), alias};
}
/* set the tool's state from a hash and open the tool; false when the hash names no tool */
function applyRoute(h){
  const r=parseRoute(h); if(!r) return false;
  const t=r.thing.trim();
  switch(r.id){
    case 'snpcurate':   S.curateId=t||null; S.curateLines = r.q.has('lines') ? r.q.get('lines').split(',').filter(Boolean) : null; break;
    case 'snpfunction': if(t) S.functionGene=t; break;
    case 'snpfold':     if(t) S.foldGene=t; break;
    case 'snpgeo':      if(t) S.geoGene=t; break;
    case 'paneffect':   if(t) S.pe={gene:t}; break;
    case 'snpgwas':     S.gwasEntry=t||null; break;
    case 'snpversity':  if(r.q.has('chr')) S.versityRoute={dataset:r.q.get('ds'), chr:r.q.get('chr'), start:r.q.get('start'), end:r.q.get('end')}; break;
  }
  ROUTE.current=h;
  go(r.id);
  return true;
}
window.addEventListener('hashchange',()=>{ if(location.hash!==ROUTE.current) applyRoute(location.hash); });

function go(id){
  id=ROUTE_ALIAS[id]||id;
  S.tool=id; closeMenu(); toggleRail(false);
  ROUTE.current='';                 // the tool's render may write its thing (setRoute); else "#<tool>" below
  document.querySelectorAll('.mg-help.on').forEach(el=>el.classList.remove('on'));   // left the Help page (SNPHelp.open sets it)
  document.getElementById('crumbTool').innerHTML='<b>'+TOOLS[id].name+'</b>';
  document.getElementById('sendBtn').style.display = id==='snpversity'?'inline-flex':'none';
  renderNav();
  window.scrollTo(0,0);
  hideToast();
  const page=document.getElementById('page');
  page.className='page fade';
  const tool=SNPToolBox.registry[id];
  try{
    if(tool && typeof tool.render==='function') tool.render(page);
    else renderToolPage(id);
  }catch(err){
    console.error('['+id+'] render error:',err);
    page.innerHTML='<div class="card pad" style="border-color:#f3c2bd;background:#fff6f5;margin-top:14px">'
      +'<h3 style="font-family:var(--disp);color:#b42318;margin:0 0 8px">'+(TOOLS[id]?TOOLS[id].name:id)+' hit an error</h3>'
      +'<pre style="white-space:pre-wrap;background:#fff;border:1px solid #f0cfca;border-radius:8px;padding:12px;font-family:var(--mono);font-size:12px;color:#8a2a20">'+String(err&&err.stack||err)+'</pre></div>';
  }
  if(!ROUTE.current){
    // a pasted link to this tool whose thing is still loading (e.g. a SNPVersity region) keeps its hash
    const r=parseRoute(location.hash);
    if(r&&r.id===id){
      // a former id (ROUTE_ALIAS): show the current one in place, so Back does not land on the old hash again
      if(r.alias){ try{ history.replaceState(null,'','#'+id+location.hash.slice(1+r.alias.length)); }catch(e){} }
      ROUTE.current=location.hash; document.title='Maize SNPToolBox · '+TOOLS[id].name;
    }
    else setRoute(id,'');
  }
  refreshSelChip();
}

/* ================= TOOL PLACEHOLDER PAGES ================= */
function renderToolPage(id){
  const t=TOOLS[id]; const p=document.getElementById('page'); p.className='page fade';
  const feats=t.feats||[['star','In development','This module is part of the Maize SNPToolBox roadmap.'],['compare','Connected','It will share selections with the rest of the suite.'],['dna','Same data','Built on the unified variant database.']];
  p.innerHTML=`
    <div class="tool-hero">
      <div class="ti" style="background:${t.color}">${ICONS[t.icon]}</div>
      <div>
        <div class="cat">${t.cat}</div>
        <h1>${t.name}</h1>
        <p>${t.desc}</p>
      </div>
      <span class="soon-badge">IN DEVELOPMENT</span>
    </div>
    <div class="feat-grid">
      ${feats.map(f=>`<div class="feat"><div class="fi">${ICONS[f[0]]}</div><h4>${f[1]}</h4><p>${f[2]}</p></div>`).join('')}
    </div>
    <div class="mock-strip">
      <div class="ms-h">Part of the integrated Maize SNPToolBox platform</div>
      <p style="margin:0;color:var(--muted);font-size:13px">Selections flow between tools — pick accessions in <a href="#" onclick="go('snpversity');return false">SNPVersity</a>, then send them here for ${t.tag.toLowerCase()}. Built on the same unified variant database, annotations, and B73 v5 coordinates.</p>
    </div>`;
}


/* ================= IBS COST MODEL =================
   Work is measured in (variants × accessions²). Two per-unit rates, calibrated
   2026-09 against real parsed results:
     SNPTree / SNPMatrix distance matrix : ~4.5 ns/unit
     SNPCompare (region) all-pairs       : ~1.2 ns/unit  (~3.8x cheaper)
   Used to (a) warn in each tool before a long synchronous compute and (b) grey
   out the SNPVersity send buttons when a query would essentially kill the tab.
   SNPImpact never touches genotypes, so it scales on variant count alone. */
const IBS_COST = {
  // SNPTree / SNPMatrix (≈4.5 ns/unit)
  workWarn:    2e9,      // ≈ 9 s  -> tool shows a "build anyway" notice
  workBlock:   1.5e10,   // ≈ 65 s -> SNPVersity greys the send button
  // SNPCompare region all-pairs (≈1.2 ns/unit)
  cmpWorkWarn: 7.5e9,    // ≈ 9 s
  cmpWorkBlock: 5e10,    // ≈ 60 s
  cmpMemWarn:  1.5e8,    // variants × accessions bytes ≈ 150 MB genotype matrix
  cmpMemBlock: 3e8,      //                             ≈ 300 MB
  // SNPMatrix render
  mtxAccWarn:  450,      // an A×A SVG heatmap past here is slow to draw and hard to read
  // SNPImpact (variant count only)
  impactSoft:  600000,   // ranking starts to lag
  impactBlock: 2000000,  // too many to rank in the browser
};
function ibsWork(v, a){ return v * a * a; }
function ibsSeconds(v, a){ return Math.round(4.5e-9 * v * a * a); }   // SNPTree / SNPMatrix
function cmpSeconds(v, a){ return Math.round(1.2e-9 * v * a * a); }   // SNPCompare region


/* ================= TOOLTIPS ================= */
/* One set of listeners on the document serves every [data-tt] element, present or added
   later. attachTT() used to add three listeners to each element on every call, and pages that
   keep their DOM between visits (SNPFunction, SNPFold) called it on each one, so an element
   could carry dozens of copies. It is kept, as a no-op, for the tools that still call it.
   The innermost [data-tt] under the pointer wins, and an element re-rendered away from under
   the pointer takes its tooltip with it. */
const tt=document.getElementById('tt');
let ttEl=null;
function ttHide(){ if(ttEl){ ttEl=null; tt.classList.remove('show'); } }
document.addEventListener('mouseover',e=>{
  const el=(e.target && e.target.closest) ? e.target.closest('[data-tt]') : null;
  if(el===ttEl) return;
  if(!el){ ttHide(); return; }
  // the attribute's text as text: the browser already decoded the escaping once, so innerHTML
  // would read a "<" in a VCF field or a gene name as markup. data-tt-html is for a static tooltip
  // that needs markup (none today).
  ttEl=el; if(el.dataset.ttHtml) tt.innerHTML=el.dataset.ttHtml; else tt.textContent=el.dataset.tt; tt.classList.add('show');
});
document.addEventListener('mousemove',e=>{
  if(!ttEl) return;
  if(!ttEl.isConnected){ ttHide(); return; }
  // kept inside the viewport: near the right or bottom edge it flips to the other side of the pointer
  const w=tt.offsetWidth||280, h=tt.offsetHeight||40, vw=window.innerWidth||1024, vh=window.innerHeight||768;
  tt.style.left=((e.clientX+12+w>vw-8)? Math.max(8, e.clientX-12-w) : e.clientX+12)+'px';
  tt.style.top =((e.clientY+14+h>vh-8)? Math.max(8, e.clientY-14-h) : e.clientY+14)+'px';
});
document.addEventListener('mouseout',e=>{ if(!e.relatedTarget) ttHide(); });   // left the window
function attachTT(){}


/* ================= MENUS / RAIL ================= */
/* ================= SELECTION CHIP =================
   The top bar shows SNPVersity's selection (S.selected) in every tool and opens the line
   selector (Accession Explorer as a drawer, TraitDrawer in snpaccession.js) on a draft of it. In SNPVersity
   it is step 3's "Browse & filter lines…"; elsewhere Apply sets the selection SNPVersity will
   query next and a toast offers Undo and a way back to SNPVersity. */
function refreshSelChip(bump){
  const b=document.getElementById('selChip'); if(!b) return;
  const n=(S.selected&&S.selected.size)||0, many=n===1?'accession':'accessions';
  const d=(typeof Data!=='undefined'&&Data.datasets)?Data.datasets().find(x=>x.id===S.dataset):null;
  document.getElementById('selChipN').textContent=n.toLocaleString();
  document.getElementById('selChipLbl').textContent=many;
  b.title=`${n.toLocaleString()} ${many} selected for SNPVersity${d?' ('+Data.datasetLabel(d.id)+')':''}. Click to browse, filter and edit the selection.`;
  b.setAttribute('aria-label',`Selection: ${n.toLocaleString()} ${many}. Browse, filter and edit`);
  if(bump){ b.classList.remove('bump'); void b.offsetWidth; b.classList.add('bump'); }
}
function openSelectionDrawer(){
  if(S.tool==='snpversity' && typeof openLineSelector==='function'){ openLineSelector(); return; }
  if(typeof TraitDrawer==='undefined'){ go('snpversity'); return; }
  const before=[...S.selected];
  TraitDrawer.open({dataset:S.dataset, selected:before, title:'Edit the SNPVersity selection', onApply:ids=>{
    const was=new Set(before), now=new Set(ids);
    if(now.size===was.size && ids.every(id=>was.has(id))){ toast('No change to the selection.'); return; }
    let add=0, rem=0;
    now.forEach(id=>{ if(!was.has(id)) add++; }); was.forEach(id=>{ if(!now.has(id)) rem++; });
    S.selected=now; refreshSelChip(true);
    toast(`Selection is now <b>${now.size.toLocaleString()}</b> accession${now.size===1?'':'s'} (${[add?'+'+add:'',rem?'−'+rem:''].filter(Boolean).join(' · ')}). SNPVersity uses it for its next query.`,
      [{label:'Undo', run:()=>{ S.selected=new Set(before); refreshSelChip(true); toast(`Selection restored to <b>${before.length.toLocaleString()}</b> accessions.`); }},
       {label:'Open SNPVersity', run:()=>go('snpversity')}]);
  }});
}
/* a short note at the bottom of the screen; actions = [{label, run}] */
function toast(html, actions){
  let el=document.getElementById('snpToast');
  if(!el){ el=document.createElement('div'); el.id='snpToast'; el.className='snp-toast';
    el.setAttribute('role','status'); el.setAttribute('aria-live','polite'); document.body.appendChild(el); }
  clearTimeout(toast._t);
  el.innerHTML=`<span>${html}</span>`+(actions||[]).map((a,i)=>`<button type="button" class="act" data-i="${i}">${a.label}</button>`).join('')+
    `<button type="button" class="snp-toast-x" aria-label="Dismiss">×</button>`;
  el.querySelectorAll('button.act').forEach(b=>{ b.onclick=()=>{ hideToast(); actions[+b.dataset.i].run(); }; });
  el.querySelector('.snp-toast-x').onclick=hideToast;
  el.classList.add('show');
  toast._t=setTimeout(hideToast, 12000);
}
function hideToast(){ const el=document.getElementById('snpToast'); if(el) el.classList.remove('show'); clearTimeout(toast._t); }

function toggleMenu(){document.getElementById('sendMenu').classList.toggle('open');}
function closeMenu(){document.getElementById('sendMenu').classList.remove('open');}
document.addEventListener('click',e=>{if(!e.target.closest('.send-wrap'))closeMenu();});
function toggleRail(show){document.getElementById('rail').classList.toggle('show',show);document.getElementById('scrim').classList.toggle('show',show);}


/* ================= INIT (runs after every tool file has registered) ================= */
function init(){
  try{ renderNav(); if(!applyRoute(location.hash)) go('snpversity'); }
  catch(err){
    console.error('SNPToolBox init error:',err);
    var p=document.getElementById('page');
    if(p) p.innerHTML='<pre style="white-space:pre-wrap;color:#b42318;padding:20px;font-family:monospace">'+String(err&&err.stack||err)+'</pre>';
  }
}
// tool <script>s are synchronous and sit before this point in the body,
// so by the time DOMContentLoaded fires they have all called SNPToolBox.register().
if(document.readyState==='complete') setTimeout(init,0);
else document.addEventListener('DOMContentLoaded',init);
