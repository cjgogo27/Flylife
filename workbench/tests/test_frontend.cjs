/* DOM integration tests, not browser/rendering or screenshot verification.
 * Run: node --test tests/test_frontend.cjs
 * Dependency: npm install --prefix runtime/qa --no-save --ignore-scripts jsdom
 */
'use strict';
const {test} = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const ROOT = path.resolve(__dirname, '..');
let JSDOM, VirtualConsole;
try {
  ({JSDOM, VirtualConsole} = require(path.join(ROOT, 'runtime', 'qa', 'node_modules', 'jsdom')));
} catch (error) {
  throw new Error('Install the optional DOM test dependency first: npm install --prefix runtime/qa --no-save --ignore-scripts jsdom', {cause:error});
}
const html = fs.readFileSync(path.join(ROOT, 'web', 'index.html'), 'utf8');
const appJS = fs.readFileSync(path.join(ROOT, 'web', 'app.js'), 'utf8');
const seed = JSON.parse(fs.readFileSync(path.join(ROOT, 'data', 'seed.json'), 'utf8').replace(/^\uFEFF/, ''));
const clone = value => JSON.parse(JSON.stringify(value));
const settle = async (count = 8) => { for (let i = 0; i < count; i++) await new Promise(resolve => setImmediate(resolve)); };

function runFixture(id, date, baseline, scores, holdout) {
  const history = scores.map((score, i) => ({iteration:i+1, accepted:i===0 || score>scores[i-1],
    champion_metrics:{score}, candidate_metrics:{score}, operator:'single_weight', mutation_scale:.25,
    reason:'dev improvement; no pairwise/train regression; fixed integrity checks passed'}));
  return {id, created_at:date, status:'completed', iterations:scores.length, completed:scores.length, history,
    result:{baseline:{metrics:{score:baseline}}, champion:{metrics:{score:scores.at(-1)}}, history,
      holdout:{champion:{score:holdout}}, summary:{iterations_requested:scores.length,iterations_completed:scores.length,
        accepted:history.filter(row=>row.accepted).length,stopped:false}}};
}

function fixture() {
  const candidates = clone(seed.candidates).map((candidate, i) => ({...candidate,score:80-i*2.3,rationale:['Fixture ranking is only a DOM test.']}));
  const oldRun = runFixture('111111111111','2026-10-23T15:00:00+00:00',.31,[.42],.41);
  const newRun = runFixture('222222222222','2026-10-23T16:00:00+00:00',.74,[.79,.79,.82],.80);
  const state = {candidates,sources:clone(seed.sources),projects:clone(seed.projects || []),runs:[oldRun,newRun],
    stats:{accepted:3,benchmark_score:.82},active_run:null};
  const source = state.sources.find(row => candidates[0].evidence_ids.includes(row.id));
  const dossier = {id:'dddddddddddd',candidate_id:candidates[0].id,question:'A testable research question',
    hypothesis:'A bounded research hypothesis',gaps:['Independent replication remains missing'],next_experiment:'Review independent data',
    evidence:[{...source,finding:{title:'Observed result represented as a structured object'}}],
    design:{stage:'Independent evidence review',unit:{title:'Independent cohort'},primary_endpoint:'Functional outcome'},
    human_lifespan_claim:'Current evidence does not demonstrate human life extension'};
  const drugage = {available:true,total_matches:2,summary:{records:1204},
    provenance:{source:'DrugAge / HAGR',source_page:'https://genomics.senescence.info/drugs/',
      license:'CC BY 4.0',license_url:'https://creativecommons.org/licenses/by/4.0/',
      fetched_at:'2026-10-23T16:00:00Z',version:'DOM fixture',attribution:'Fixture attribution'},
    compounds:[{name:'Rapamycin',species:['Mus musculus'],study_count:7,record_count:19,positive_count:12,null_count:5,negative_count:2,unknown_count:0,itp_records:4,pubmed_ids:['19587680','20122275']},
      {name:'Metformin',species:['Mus musculus'],study_count:3,record_count:8,positive_count:2,null_count:5,negative_count:1,unknown_count:0,pubmed_ids:['23900241']}]};
  return {state,oldRun,newRun,dossier,drugage};
}

async function harness(t, options={}) {
  const data = fixture();
  if (options.modify) options.modify(data);
  const errors = [], calls = [];
  const virtualConsole = new VirtualConsole();
  virtualConsole.on('jsdomError', error => errors.push(error));
  const dom = new JSDOM(html,{url:'http://127.0.0.1:8765/',runScripts:'outside-only',pretendToBeVisual:true,virtualConsole});
  const {window} = dom;
  // jsdom does not implement native dialog display. This shim is explicitly
  // restricted to DOM state and is not evidence that native focus/layout works.
  window.HTMLDialogElement.prototype.showModal = function(){this.setAttribute('open','');};
  window.HTMLDialogElement.prototype.close = function(){this.removeAttribute('open');};
  window.addEventListener('error',event=>errors.push(event.error || new Error(event.message)));
  window.fetch = async (input, init={}) => {
    const url = new URL(String(input),window.location.href);
    const method = init.method || 'GET';
    const request = {path:url.pathname,query:url.search,method,body:init.body ? JSON.parse(init.body) : null};
    calls.push(request);
    let result;
    if (options.respond) result = await options.respond(request,data);
    if (result === undefined) {
      if (url.pathname==='/api/state') result = data.state;
      else if (url.pathname===`/api/runs/${data.newRun.id}`) result = data.newRun;
      else if (url.pathname===`/api/runs/${data.oldRun.id}`) result = data.oldRun;
      else if (url.pathname==='/api/drugage') result = data.drugage;
      else if (url.pathname==='/api/dossiers' && method==='POST') result = data.dossier;
      else if (url.pathname==='/api/observations') result = {observations:[],summary:{counts:{total:0},evidence_gaps:[],next_action:'Add reviewed observations'}};
      else if (url.pathname==='/api/export') result = {...data.state,dossiers:[data.dossier]};
      else if (url.pathname==='/api/search') result = {source:'Europe PMC',results:[]};
      else throw new Error(`Unexpected mocked request: ${method} ${url.pathname}`);
    }
    const status = result?.__status || 200;
    return {ok:status>=200 && status<300,status,json:async()=>clone(result?.__payload ?? result)};
  };
  t.after(()=>window.close());
  window.eval(appJS);
  await settle();
  return {window,document:window.document,data,calls,errors};
}

test('initial app loads all sections without missing selectors or uncaught DOM errors',async t=>{
  const {document,data,errors} = await harness(t);
  assert.equal(document.querySelector('#global-error').hidden,true);
  assert.equal(document.querySelector('#connection-text').textContent,'本地引擎已连接');
  assert.equal(document.querySelectorAll('.candidate-card').length,data.state.candidates.length);
  assert.equal(document.querySelectorAll('.evidence-card').length,data.state.sources.length);
  assert.equal(document.querySelector('#stat-candidates').textContent,String(data.state.candidates.length));
  assert.equal(document.querySelector('#stat-sources').textContent,String(data.state.sources.length));
  assert.equal(document.querySelector('#view-overview').hidden,false);
  assert.deepEqual(errors,[]);
});

test('candidate category and search controls filter actual fixture candidates',async t=>{
  const {window,document,data,errors} = await harness(t);
  document.querySelector('[data-category="lifestyle"]').click();
  assert.equal(document.querySelectorAll('.candidate-card').length,data.state.candidates.filter(row=>row.category==='lifestyle').length);
  assert.equal(document.querySelector('[data-category="lifestyle"]').getAttribute('aria-pressed'),'true');
  document.querySelector('[data-category="all"]').click();
  const query = document.querySelector('#candidate-search');
  query.value = data.state.candidates[0].name;
  query.dispatchEvent(new window.Event('input',{bubbles:true}));
  assert.ok(document.querySelectorAll('.candidate-card').length>=1);
  assert.ok(document.querySelector('#candidate-grid').textContent.includes(data.state.candidates[0].name));
  query.value = 'definitely-no-candidate-matches-xyz';
  query.dispatchEvent(new window.Event('input',{bubbles:true}));
  assert.equal(document.querySelectorAll('.candidate-card').length,0);
  assert.match(document.querySelector('#candidate-grid').textContent,/没有找到匹配候选/);
  assert.deepEqual(errors,[]);
});

test('untrusted source titles are escaped and non-HTTP source links are omitted',async t=>{
  const {document,window,errors} = await harness(t,{modify:data=>{
    data.state.sources.push({id:'malicious',title:'<img id="injected-title" src=x onerror="window.injected=true">',url:'javascript:alert(1)',year:2026});
    data.state.projects.push({name:'unsafe project',url:'data:text/html,unsafe',description:'Reference test'});
  }});
  assert.equal(document.querySelector('#injected-title'),null);
  assert.equal(window.injected,undefined);
  assert.ok([...document.querySelectorAll('a[href]')].every(link=>! /^(?:javascript|data):/i.test(link.getAttribute('href'))));
  const external = [...document.querySelectorAll('a[target="_blank"]')];
  assert.ok(external.length>0);
  assert.ok(external.every(link=>link.rel.includes('noopener') && link.rel.includes('noreferrer')));
  assert.deepEqual(errors,[]);
});

test('dossier renders evidence object titles, findings and links without object stringification',async t=>{
  const {document,data,calls,errors} = await harness(t);
  document.querySelector('.candidate-card').click();
  assert.equal(document.querySelector('#candidate-dialog').open,true);
  document.querySelector('#create-dossier').click();
  await settle();
  const detail = document.querySelector('#candidate-detail');
  assert.match(detail.textContent,/研究计划/);
  assert.ok(detail.textContent.includes(data.dossier.evidence[0].title));
  assert.ok(detail.textContent.includes('Observed result represented as a structured object'));
  assert.ok(detail.textContent.includes('Independent cohort'));
  assert.ok(!detail.textContent.includes('[object Object]'));
  assert.ok(detail.querySelector('.detail-source a[href]'));
  const request = calls.find(row=>row.path==='/api/dossiers' && row.method==='POST');
  assert.equal(request.body.retrieve,false);
  assert.equal(request.body.candidate_id,data.state.candidates[0].id);
  assert.deepEqual(errors,[]);
});

test('chart and summary show the most recent actual run metrics',async t=>{
  const {document,data,errors} = await harness(t);
  assert.equal(document.querySelector('#run-baseline').textContent,'74.0%');
  assert.equal(document.querySelector('#run-best').textContent,'82.0%');
  assert.equal(document.querySelector('#run-holdout').textContent,'80.0%');
  assert.equal(document.querySelector('#run-accepted').textContent,'2');
  assert.ok(document.querySelector('#run-id').textContent.includes(data.newRun.id));
  const chart = document.querySelector('#evolution-chart svg');
  assert.match(chart.getAttribute('aria-label'),/74\.0%.*82\.0%/);
  assert.equal(chart.querySelector('polyline').getAttribute('points').split(' ').length,4);
  assert.equal(document.querySelector('#run-progress').style.width,'100%');
  assert.equal(document.querySelectorAll('.event-row').length,3);
  assert.deepEqual(errors,[]);
});

test('starting a new run clears the previous chart until new measurements arrive',async t=>{
  let release;
  const pending = new Promise(resolve=>{release=resolve;});
  const newId = '333333333333';
  const {window,document,errors} = await harness(t,{respond:async request=>{
    if(request.path==='/api/runs' && request.method==='POST') return {id:newId,status:'running',iterations:32,completed:0,history:[]};
    if(request.path===`/api/runs/${newId}`) return pending;
  }});
  document.querySelector('#run-form').dispatchEvent(new window.Event('submit',{bubbles:true,cancelable:true}));
  await settle();
  assert.equal(document.querySelector('#evolution-chart svg'),null);
  assert.match(document.querySelector('#evolution-chart').textContent,/正在启动新的评估/);
  assert.equal(document.querySelector('#run-best').textContent,'—');
  assert.equal(document.querySelector('#start-run').disabled,true);
  release(runFixture(newId,'2026-10-23T17:00:00+00:00',.82,[.87,.91],.89));
  await settle();
  assert.equal(document.querySelector('#run-best').textContent,'91.0%');
  assert.match(document.querySelector('#evolution-chart svg').getAttribute('aria-label'),/82\.0%.*91\.0%/);
  assert.equal(document.querySelector('#start-run').disabled,false);
  assert.deepEqual(errors,[]);
});

test('DrugAge counts distinguish unique PMID studies from records and show source provenance',async t=>{
  const {document,calls,errors} = await harness(t);
  assert.match(document.querySelector('#drugage-total').textContent,/1,204/);
  const rows = [...document.querySelectorAll('.drugage-table tbody tr')];
  assert.equal(rows.length,2);
  const cells = rows[0].querySelectorAll('td');
  assert.equal(cells[1].textContent.trim(),'7');
  assert.match(cells[2].textContent,/19/);
  assert.match(cells[3].textContent,/12\s*\/\s*5\s*\/\s*2/);
  assert.match(document.querySelector('#drugage-provenance').textContent,/CC BY 4\.0/);
  assert.ok(document.querySelector('#drugage-provenance a[href="https://genomics.senescence.info/drugs/"]'));
  assert.ok(calls.some(row=>row.path==='/api/drugage'));
  assert.deepEqual(errors,[]);
});

test('connection failure becomes an explicit error banner instead of fabricated data',async t=>{
  const {document,errors} = await harness(t,{respond:request=>request.path==='/api/state'?{__status:503,__payload:{error:'test engine unavailable'}}:undefined});
  assert.equal(document.querySelector('#global-error').hidden,false);
  assert.match(document.querySelector('#global-error').textContent,/test engine unavailable/);
  assert.equal(document.querySelectorAll('.candidate-card').length,0);
  assert.equal(document.querySelector('#connection-text').textContent,'本地连接中断');
  assert.deepEqual(errors,[]);
});

test('external observation form validates source, submits exact schema and refreshes reviewed feedback',async t=>{
  const recorded = [];
  const {window,document,data,calls,errors} = await harness(t,{respond:request=>{
    if(request.path==='/api/observations' && request.method==='POST') {
      const observation = {...request.body,id:'feedback-test',human_lifespan_demonstrated:false,affects_ranking:false};
      recorded.push(observation);
      return observation;
    }
    if(request.path==='/api/observations') return {observations:recorded,summary:{counts:{total:recorded.length},
      evidence_gaps:['Independent replication needs review'],next_action:'Review original evidence',notice:'Feedback does not automatically modify rankings'}};
  }});
  document.querySelector('.candidate-card').click();
  await settle();
  const form = document.querySelector('#observation-form');
  assert.ok(form,'candidate details should expose the feedback form');
  const values = {source_title:'Independent test observation',source_url:'javascript:alert(1)',source_doi:'10.1234/test',
    species:'mouse',endpoint_type:'lifespan',outcome:'mixed',summary:'Both positive and negative findings were reported.',
    limitations:'Small study with incomplete replication.',reviewer:'Test reviewer'};
  for(const [name,value] of Object.entries(values)) form.elements.namedItem(name).value=value;
  form.elements.namedItem('independent_replication').checked=true;
  form.dispatchEvent(new window.Event('submit',{bubbles:true,cancelable:true}));
  await settle();
  assert.equal(recorded.length,0,'unsafe source must not be posted');
  assert.match(document.querySelector('#toast').textContent,/有效的 HTTP 或 HTTPS/);
  form.elements.namedItem('source_url').value='https://example.org/independent-study';
  form.dispatchEvent(new window.Event('submit',{bubbles:true,cancelable:true}));
  await settle();
  assert.equal(recorded.length,1);
  const posted = calls.find(row=>row.path==='/api/observations' && row.method==='POST').body;
  assert.deepEqual(Object.keys(posted).sort(),['candidate_id','endpoint_type','independent_replication','limitations','outcome','reviewer','source','species','summary'].sort());
  assert.equal(posted.candidate_id,data.state.candidates[0].id);
  assert.equal(posted.independent_replication,true);
  assert.equal(posted.source.doi,'10.1234/test');
  assert.equal(posted.reviewer,'Test reviewer');
  assert.equal(document.querySelectorAll('.observation-record').length,1);
  assert.ok(document.querySelector('#observation-results').textContent.includes('Independent test observation'));
  assert.ok(!document.querySelector('#observation-results').textContent.includes('[object Object]'));
  assert.match(document.querySelector('#toast').textContent,/排序未自动改变/);
  assert.equal(document.querySelector('#observation-submit').disabled,false);
  assert.deepEqual(errors,[]);
});
