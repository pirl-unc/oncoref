const fs=require('node:fs'),os=require('node:os'),path=require('node:path'),cp=require('node:child_process'),vm=require('node:vm'),assert=require('node:assert/strict');
function readAuditText(rel){
 if(fs.existsSync(rel))return fs.readFileSync(rel,'utf8');
 const manifest=JSON.parse(fs.readFileSync('docs/audits/archive-manifest.json','utf8'));
 const rev=manifest.revision;
 const base=process.env.ONCOREF_AUDIT_ARCHIVE_CACHE||path.join(os.homedir(),'.cache','oncoref','audit-archive');
 const cached=path.join(base,rev,rel);
 if(fs.existsSync(cached))return fs.readFileSync(cached,'utf8');
 return cp.execFileSync('git',['cat-file','-p',`${rev}:${rel}`],{encoding:'utf8',maxBuffer:64*1024*1024});
}
class Element{constructor(id){this.id=id;this.value='';this.innerHTML='';this.textContent='';this.children=[];this.listeners={};}add(x){this.children.push(x)}addEventListener(t,fn){this.listeners[t]=fn}replaceChildren(){this.children=[]}appendChild(x){this.children.push(x)}scrollIntoView(){}}
const nodes=new Map(),get=id=>{if(!nodes.has(id))nodes.set(id,new Element(id));return nodes.get(id)};
get('collection').value='core';get('coverage-filter').value='missing';
get('location-filter').value='extracellular';
const data=JSON.parse(readAuditText('docs/audits/cta-literature-20261107/review.json'));
const context=vm.createContext({document:{getElementById:get,createElement:()=>new Element()},Option:class{constructor(t,v){this.text=t;this.value=v}},fetch:async()=>({ok:true,json:async()=>data}),URLSearchParams,location:{search:''},console});
vm.runInContext(fs.readFileSync('scripts/cta_evidence_assets/literature/surface.js','utf8'),context);
vm.runInContext(fs.readFileSync('scripts/cta_evidence_assets/literature/review.js','utf8'),context);
setImmediate(()=>{
 assert.equal(get('review-count').textContent,'96 of 96 reviewed proteins');assert.equal(get('source-count').textContent,'83 of 150 paper and supporting-source records');assert.equal(get('coverage-count').textContent,'33 of 602 released CTA records');
 const set=(id,value)=>{get(id).value=value;get(id).listeners.input()};
 set('baseline','no_match');assert.equal(get('review-count').textContent,'41 of 96 reviewed proteins');set('baseline','broad_table_only');assert.equal(get('review-count').textContent,'55 of 96 reviewed proteins');set('baseline','');
 set('outcome','normal_review');assert.equal(get('review-count').textContent,'18 of 96 reviewed proteins');set('query','SRY');assert.equal(get('review-count').textContent,'1 of 96 reviewed proteins');assert(get('review-table').innerHTML.includes('22568433'));assert(get('review-table').innerHTML.includes('ensembl.org'));set('query','');set('outcome','');
 set('collection','supplementary');assert.equal(get('source-count').textContent,'67 of 150 paper and supporting-source records');set('role','normal_tissue');assert(!get('source-table').innerHTML.includes('No matching sources'));
 set('coverage-filter','all');assert.equal(get('coverage-count').textContent,'602 of 602 released CTA records');set('coverage-filter','unlisted');assert.equal(get('coverage-count').textContent,'122 of 602 released CTA records');
 get('review-pages').children[1].onclick();assert.equal(get('review-pages').children[2].textContent,'Page 2 of 7');
 assert.equal(get('gap-count').textContent,'33 of 33 proteins without qualifying paper coverage');
 set('gap-group','Maternal / oocyte-associated proteins');assert.equal(get('gap-count').textContent,'2 of 33 proteins without qualifying paper coverage');
 set('gap-group','');set('gap-query','TAF11');assert.equal(get('gap-count').textContent,'3 of 33 proteins without qualifying paper coverage');
 set('concern-kind','normal_review');assert.equal(get('concern-count').textContent,'18 of 29 flagged reviews');
 set('concern-kind','identity_review');assert.equal(get('concern-count').textContent,'11 of 29 flagged reviews');
 set('concern-query','FRG2B');assert.equal(get('concern-count').textContent,'2 of 29 flagged reviews');assert(get('concern-table').innerHTML.includes('40637237'));
 assert.equal(get('location-count').textContent,'93 of 602 released CTAs · location categories can overlap');
 set('location-scope','gaps');assert.equal(get('location-count').textContent,'3 of 602 released CTAs · location categories can overlap');
 set('location-filter','shared');set('location-query','OOSP4B');assert.equal(get('location-count').textContent,'1 of 602 released CTAs · location categories can overlap');assert(get('location-table').innerHTML.includes('Also maps outside this record'));
 set('location-scope','');set('location-filter','');set('location-query','CRIPTO3');assert(get('location-table').innerHTML.includes('39518018'));assert(get('location-table').innerHTML.includes('Physiological state or producing compartment'));
 assert(get('concern-summary').innerHTML.includes('Unnamed locus; little characterization'));
 assert(get('concern-table').innerHTML.includes('FLAG'));
 assert.equal(get('surface-count').textContent,'37 of 37 membrane candidates · RNA and IHC are separate cohorts');
 set('surface-query','CT83');assert(get('surface-table').innerHTML.includes('174/346'));
 set('surface-query','OR4M2');assert(get('surface-table').innerHTML.includes('0/'));assert(!get('surface-table').innerHTML.includes('No measurement for this cohort'));
 set('surface-query','TEX38');assert(get('surface-table').innerHTML.includes('Unknown'));
 set('surface-query','SLCO1B3-SLCO1B7');assert(get('surface-table').innerHTML.includes('Selected-sequence size: unknown'));
 set('surface-cohort','validation');set('surface-cancer','not-a-cancer');assert(get('surface-table').innerHTML.includes('No measurement for this cohort/cancer'));
 console.log('DOM rendering, baseline/outcome/source/coverage filters, gene/paper links and pagination passed.');
});
const explorerContext=vm.createContext({document:{getElementById:get},fetch:async()=>({ok:true,json:async()=>data})});
const explorerPrelude=fs.readFileSync('scripts/cta_evidence_assets/explorer.js','utf8').split('function renderComparison()')[0];
vm.runInContext(explorerPrelude,explorerContext);
setImmediate(()=>{
 const html=vm.runInContext(`findingsHTML([{url:'https://pmc.ncbi.nlm.nih.gov/articles/PMC280673/',proteins:['SP7'],finding:'outdated adult-positive claim',category:'Normal review',title:'SP7'}])`,explorerContext);
 assert(html.includes('adult femoral osteoblast RNA was not detected'));
 assert(!html.includes('outdated adult-positive claim'));
 const localization=vm.runInContext(`localizationHTML('ZP4')`,explorerContext);
 assert(localization.includes('39980195'));
 assert(localization.includes('protein=ZP4#localization'));
 console.log('Updated source findings replace earlier explorer text without altering frozen measurements.');
});
