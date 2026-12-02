/* Longevity Lab: dependency-free client. All displayed research data comes from the local API. */
'use strict';

const $ = (selector, root = document) => root.querySelector(selector);
const $$ = (selector, root = document) => [...root.querySelectorAll(selector)];
const esc = value => String(value ?? '').replace(/[&<>"']/g, ch => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[ch]));
const text = value => Array.isArray(value) ? value.map(text).join(' · ') : value == null ? '' : typeof value === 'object' ? value.title || value.name || JSON.stringify(value) : String(value);
const finite = value => typeof value === 'number' && Number.isFinite(value);
const fmt = (value, digits = 1) => finite(value) ? value.toFixed(digits) : '—';
const pct = value => finite(value) ? `${(value * 100).toFixed(1)}%` : '—';
const safeURL = value => { try { const url = new URL(value); return ['https:', 'http:'].includes(url.protocol) ? url.href : ''; } catch { return ''; } };
const icon = name => `<svg aria-hidden="true"><use href="#i-${name}"/></svg>`;
const labels = {overview:'研究总览',candidates:'干预候选库',evolution:'策略进化',evidence:'证据与文献',roadmap:'研究路线'};
const categoryLabels = {drug:'药物',lifestyle:'生活方式',biologic:'生物干预',biological:'生物干预',other:'其他干预'};
const featureLabels = {human_evidence:'人体证据',lifespan_evidence:'寿命终点证据',replication:'重复性支持（启发式）',mechanism:'机制支持',feasibility:'研究可行性',risk:'风险关注（启发式）',uncertainty:'不确定性'};
const operatorLabels = {single_weight:'单项权重调整',paired_weights:'成对权重调整',all_weights:'多项权重调整',global:'整体参数调整'};
const reasonLabels = {'dev improvement; no pairwise/train regression; fixed integrity checks passed':'验证集得分提高，训练与成对排序无退步，完整性检查通过','rejected: dev pairwise accuracy regressed':'验证集成对排序表现下降，拒绝晋级','rejected: train score regressed':'训练集质量下降，拒绝晋级','rejected: no strict dev improvement':'验证集未出现严格改进，保留当前策略','integrity regression':'完整性检查未通过，拒绝晋级','all fixed integrity checks passed':'固定完整性检查全部通过'};
let state = {candidates:[], sources:[], projects:[], runs:[], stats:{}};
let category = 'all';
let currentRun = null;
let polling = false;
let toastTimer;
let selectedCandidate = null;
let searchController = null;

async function api(path, options = {}) {
  const response = await fetch(path, {cache:'no-store',...options,headers:{'Content-Type':'application/json',...options.headers}});
  const payload = await response.json().catch(() => ({}));
  if (!response.ok) throw new Error(text(payload.error || payload.message) || `请求失败 (${response.status})`);
  return payload;
}

function toast(message, isError = false) {
  clearTimeout(toastTimer);
  const el = $('#toast');
  el.textContent = message;
  el.classList.toggle('error', isError);
  el.hidden = false;
  toastTimer = setTimeout(() => { el.hidden = true; }, isError ? 7000 : 4200);
}

function showView() {
  let view = location.hash.slice(1) || 'overview';
  if (!labels[view]) view = 'overview';
  $$('.view').forEach(el => { el.hidden = el.id !== `view-${view}`; });
  $$('.nav-item').forEach(el => { const active = el.dataset.view === view; el.classList.toggle('active', active); if (active) el.setAttribute('aria-current','page'); else el.removeAttribute('aria-current'); });
  $('#page-label').textContent = labels[view];
  document.title = `${labels[view]} · LONGEVITY LAB`;
}

function sourceFor(id) { return state.sources.find(source => String(source.id) === String(id)); }
function runHistory(run) { return run?.history || run?.result?.history || run?.events?.filter(event => Number.isInteger(event.iteration)) || []; }
function runResult(run) { return run?.result || (run?.champion ? run : null); }
function isRunning(run) { return !!run && ['running','queued','pending','stopping'].includes(run.status); }
function completedRuns() { return state.runs.filter(run => ['completed','complete','stopped','finished'].includes(run.status)); }
function qualityScore() {
  if (finite(state.stats?.benchmark_score)) return state.stats.benchmark_score;
  if (finite(state.policy_info?.metrics?.score)) return state.policy_info.metrics.score;
  const latest = [...state.runs].reverse().find(run => finite(runResult(run)?.champion?.metrics?.score));
  return latest ? runResult(latest).champion.metrics.score : null;
}

function renderOverview() {
  $('#nav-count').textContent = state.candidates.length;
  $('#stat-candidates').textContent = state.candidates.length;
  $('#stat-sources').textContent = state.sources.length;
  $('#stat-runs').textContent = completedRuns().length;
  $('#stat-quality').innerHTML = finite(qualityScore()) ? `${fmt(qualityScore() * 100,1)}<span class="unit">%</span>` : '—';
  if (finite(state.stats?.accepted)) $('#stat-runs-note').textContent = `累计接受 ${state.stats.accepted} 次策略改进`;
  $('#top-candidates').innerHTML = state.candidates.length ? state.candidates.slice(0,3).map((candidate,index) => `<button class="priority-row" data-candidate="${esc(candidate.id)}" aria-label="查看 ${esc(candidate.name_zh || candidate.name)} 的研究证据"><span class="priority-order">${String(index+1).padStart(2,'0')}</span><span class="priority-icon">${icon(candidate.category === 'lifestyle' ? 'route' : 'flask')}</span><span class="priority-copy"><span class="priority-name">${esc(candidate.name_zh || candidate.name)}</span><span class="priority-meta">${esc(candidate.evidence_level || candidate.mechanism)}</span></span><span class="priority-score">${fmt(candidate.score)}<small>研究优先级</small></span>${icon('arrow')}</button>`).join('') : '<div class="empty-state">尚无候选证据。导入研究数据后将在这里呈现。</div>';
  $('#candidate-total').textContent = `${state.candidates.length} 个方向`;
}

function renderCandidates() {
  const query = $('#candidate-search').value.trim().toLocaleLowerCase();
  const filtered = state.candidates.filter(candidate => (category === 'all' || candidate.category === category || category === 'biologic' && candidate.category === 'biological') && [candidate.name,candidate.name_zh,candidate.summary,candidate.mechanism,...candidate.hallmarks || []].some(value => text(value).toLocaleLowerCase().includes(query)));
  $('#candidate-grid').innerHTML = filtered.length ? filtered.map(candidate => {
    const rank = state.candidates.findIndex(item => item.id === candidate.id) + 1;
    const tags = [candidate.evidence_level,...(candidate.species || []).slice(0,2)].filter(Boolean);
    return `<button class="candidate-card" data-candidate="${esc(candidate.id)}" aria-label="查看 ${esc(candidate.name_zh || candidate.name)}"><span class="candidate-card-top"><span class="badge ${['drug','lifestyle','biologic'].includes(candidate.category) ? candidate.category : 'biologic'}">${esc(categoryLabels[candidate.category] || '其他干预')}</span><span class="candidate-rank">PRIORITY ${String(rank).padStart(2,'0')}</span></span><h2>${esc(candidate.name_zh || candidate.name)}</h2><span class="candidate-english">${esc(candidate.name)}</span><p class="candidate-summary">${esc(candidate.summary)}</p><span class="candidate-tags">${tags.map(tag => `<span>${esc(tag)}</span>`).join('')}</span><span class="candidate-card-bottom"><span class="candidate-score">${fmt(candidate.score)}<small>研究优先级 / 100</small></span><span class="candidate-detail-link">证据与下一步 ${icon('arrow')}</span></span></button>`;
  }).join('') : '<div class="empty-state">没有找到匹配候选。可以换一个关键词或选择其他类别。</div>';
}

function renderEvidence() {
  $('#evidence-count').textContent = `${state.sources.length} 篇文献`;
  $('#evidence-list').innerHTML = state.sources.length ? state.sources.map(source => {
    const url = safeURL(source.url || (source.doi ? `https://doi.org/${source.doi}` : ''));
    return `<article class="evidence-card"><div class="evidence-year">${esc(source.year || '—')}</div><div><h3>${url ? `<a href="${esc(url)}" target="_blank" rel="noopener noreferrer">${esc(source.title)}</a>` : esc(source.title)}</h3><p class="evidence-meta">${esc([text(source.species),text(source.endpoint)].filter(Boolean).join(' / '))}${source.doi ? `<br>DOI: ${esc(source.doi)}` : ''}</p><p class="evidence-finding">${esc(text(source.finding))}</p>${source.limitations ? `<p class="evidence-limit"><strong>研究边界</strong> · ${esc(text(source.limitations))}</p>` : ''}</div>${url ? `<a class="source-open" href="${esc(url)}" target="_blank" rel="noopener noreferrer" aria-label="打开原始文献：${esc(source.title)}">${icon('external')}</a>` : ''}</article>`;
  }).join('') : '<div class="empty-state">尚无文献记录。</div>';
}

function renderProjects() {
  $('#projects-list').innerHTML = state.projects.length ? state.projects.map(project => {
    const url = safeURL(project.url || project.repository || project.repo_url);
    return `<article class="project-card"><div class="project-title"><h3>${esc(project.name || project.title)}</h3>${url ? `<a href="${esc(url)}" target="_blank" rel="noopener noreferrer" aria-label="查看 ${esc(project.name || project.title)} 项目">${icon('external')}</a>` : ''}</div><p>${esc(text(project.description || project.summary || project.purpose || project.relevance || project.role))}</p>${project.integration || project.integration_plan ? `<p>${esc(text(project.integration || project.integration_plan))}</p>` : ''}<div class="project-license">${esc(project.license ? `LICENSE / ${project.license}` : '请查阅项目原始文档与许可')}${project.limitations || project.limitation ? ` · ${esc(text(project.limitations || project.limitation))}` : ''}</div></article>`;
  }).join('') : '<div class="empty-state">项目比较记录将在数据载入后显示。</div>';
}

async function loadDrugAge(query = '') {
  $('#drugage-submit').disabled = true;
  try {
    const data = await api(`/api/drugage?q=${encodeURIComponent(query)}`);
    if (!data.available) {
      $('#drugage-total').textContent = '暂未导入';
      $('#drugage-results').innerHTML = '<div class="empty-state">本地 DrugAge 快照尚未就绪。其他已核验的候选证据仍可浏览。</div>';
      $('#drugage-provenance').textContent = '';
      return;
    }
    const compounds = Array.isArray(data.compounds) ? data.compounds : [];
    const records = data.summary?.records ?? data.summary?.record_count ?? data.summary?.total_records ?? data.summary?.rows;
    $('#drugage-total').textContent = finite(records) ? `${records.toLocaleString()} 条记录` : '真实研究数据';
    const provenance = data.provenance || {};
    const sourceURL = safeURL(provenance.source_page || provenance.url);
    const licenseURL = safeURL(provenance.license_url);
    const fetchedDate = provenance.fetched_at ? new Date(provenance.fetched_at) : null;
    const fetchedLabel = fetchedDate && !Number.isNaN(fetchedDate.getTime()) ? fetchedDate.toLocaleDateString('zh-CN',{timeZone:'Asia/Shanghai'}) : null;
    $('#drugage-provenance').innerHTML = `来源：${sourceURL ? `<a href="${esc(sourceURL)}" target="_blank" rel="noopener noreferrer">${esc(provenance.source || 'DrugAge / HAGR')} ↗</a>` : esc(provenance.source || 'DrugAge / HAGR')}${provenance.license ? ` · ${licenseURL ? `<a href="${esc(licenseURL)}" target="_blank" rel="noopener noreferrer">${esc(provenance.license)}</a>` : esc(provenance.license)}` : ''}${fetchedLabel ? ` · 快照抓取：${esc(fetchedLabel)}` : ''}${provenance.attribution ? `<br>${esc(provenance.attribution)}` : ''}`;
    $('#drugage-results').innerHTML = `<p class="drugage-summary">${finite(data.total_matches) ? `匹配 ${data.total_matches.toLocaleString()} 个化合物` : `${compounds.length} 个化合物`}${compounds.length && data.total_matches > compounds.length ? ` · 展示前 ${compounds.length} 项` : ''}${data.provenance?.version ? ` · ${esc(data.provenance.version)}` : ''}</p>${compounds.length ? `<div class="drugage-table-wrap"><table class="drugage-table"><thead><tr><th scope="col">化合物 / 物种</th><th scope="col">去重文献（PMID）</th><th scope="col">研究记录</th><th scope="col">正向 / 未显著 / 负向</th><th scope="col">原始记录</th></tr></thead><tbody>${compounds.map(compound => {const pmids=(compound.pubmed_ids || []).filter(id => /^\d+$/.test(String(id)));const url=pmids.length ? `https://pubmed.ncbi.nlm.nih.gov/?term=${encodeURIComponent(pmids.map(id=>`${id}[uid]`).join(' OR '))}` : '';return `<tr><td><strong>${esc(compound.name)}</strong><small>${esc(text(compound.species))}</small></td><td>${finite(compound.study_count) ? compound.study_count : '—'}</td><td>${finite(compound.record_count) ? compound.record_count : '—'}${compound.itp_records ? `<span class="table-itp">ITP ${esc(compound.itp_records)}</span>` : ''}</td><td><span class="outcome-positive">${compound.positive_count ?? '—'}</span><span class="outcome-separator"> / </span>${compound.null_count ?? '—'}<span class="outcome-separator"> / </span><span class="outcome-negative">${compound.negative_count ?? '—'}</span>${compound.unknown_count ? `<small>未分类 ${esc(compound.unknown_count)}</small>` : ''}</td><td>${url ? `<a href="${esc(url)}" target="_blank" rel="noopener noreferrer" aria-label="查看 ${esc(compound.name)} 的 PubMed 文献">PubMed ${icon('external')}</a>` : '<span class="muted">—</span>'}</td></tr>`;}).join('')}</tbody></table></div>` : '<div class="empty-state">没有找到匹配化合物。请尝试英文名称。</div>'}`;
  } catch(error) {
    $('#drugage-total').textContent = '暂不可用';
    $('#drugage-results').innerHTML = `<div class="empty-state">DrugAge 目录暂不可用：${esc(error.message)}</div>`;
  } finally { $('#drugage-submit').disabled = false; }
}

function openCandidate(id) {
  const candidate = state.candidates.find(item => String(item.id) === String(id));
  if (!candidate) return;
  selectedCandidate = candidate;
  const sources = (candidate.evidence_ids || []).map(sourceFor).filter(Boolean);
  $('#candidate-detail').innerHTML = `<header class="detail-header"><div><span class="badge ${esc(['drug','lifestyle','biologic'].includes(candidate.category) ? candidate.category : 'subtle')}">${esc(categoryLabels[candidate.category] || '研究干预')}</span><h2 id="dialog-title">${esc(candidate.name_zh || candidate.name)}</h2><p>${esc(candidate.name)} · ${esc(text(candidate.species))}</p></div><button class="close-dialog" aria-label="关闭候选详情">${icon('close')}</button></header><div class="detail-body"><p class="detail-summary">${esc(candidate.summary)}</p><div class="detail-score-row"><div class="detail-big-score">${fmt(candidate.score)}<small>研究优先级 / 100</small></div><p class="detail-score-note">${esc(candidate.evidence_level)}<br>这个分数用于选择后续研究方向，不表示延寿幅度或人体疗效。${candidate.human_lifespan_demonstrated ? '人体寿命结论须回到原始研究核验。' : '未在本系统中证实人类寿命延长。'}</p></div><section class="detail-section"><h3>机制与研究背景</h3><p>${esc(text(candidate.mechanism))}</p></section><section class="detail-section"><h3>启发式证据特征</h3><div class="feature-grid">${Object.entries(featureLabels).map(([key,label]) => { const value = candidate.features?.[key]; return `<div class="feature-row"><div><span>${label}</span><span>${finite(value) ? fmt(value,2) : '未标注'}</span></div><div class="feature-track ${['risk','uncertainty'].includes(key) ? 'risk' : ''}"><i style="width:${finite(value) ? Math.max(0,Math.min(100,value*100)) : 0}%"></i></div></div>`; }).join('')}</div><p class="detail-note">0–1 特征是用于原型研究排序的人工启发式标注；风险与不确定性越高，越需要审慎评估。</p></section>${candidate.rationale?.length ? `<section class="detail-section"><h3>本次排序依据</h3><ul>${candidate.rationale.map(reason => `<li>${esc(text(reason))}</li>`).join('')}</ul></section>` : ''}<section class="detail-section"><h3>尚待回答的问题</h3><ul>${(candidate.uncertainties || ['需要更多独立证据。']).map(item => `<li>${esc(text(item))}</li>`).join('')}</ul></section><section class="detail-section"><h3>下一项关键研究</h3><p class="detail-study">${esc(text(candidate.next_experiment))}</p><button class="button button-secondary" id="create-dossier" style="margin-top:15px">生成研究计划 ${icon('arrow')}</button></section><section class="detail-section"><h3>原始证据 · ${sources.length} 篇</h3>${sources.length ? sources.map(source => { const url = safeURL(source.url || `https://doi.org/${source.doi}`); return `<a class="detail-source" ${url ? `href="${esc(url)}" target="_blank" rel="noopener noreferrer"` : ''}><strong>${esc(source.title)} ${url ? '↗' : ''}</strong><small>${esc(source.year)} · ${esc(text(source.endpoint))}</small></a>`; }).join('') : '<p>没有匹配的来源记录，需补充证据。</p>'}</section><p class="detail-note">研究计划用于科研审阅，不构成个人治疗、剂量或自我实验方案。</p></div>`;
  $('.detail-body',$('#candidate-detail')).insertAdjacentHTML('beforeend',observationSection());
  loadObservations(candidate.id);
  const dialog = $('#candidate-dialog');
  if (!dialog.open) dialog.showModal();
  $('.close-dialog',dialog).focus();
  dialog.scrollTop = 0;
}

function observationSection() {
  return `<section class="detail-section observation-section"><h3>外部研究反馈</h3><p>记录可追溯的科学研究结果，更新证据缺口。记录经过审阅前不会自动改变候选排序，也不用于存储个人健康资料。</p><div id="observation-results"><p class="observation-loading">正在读取已记录的结果…</p></div><details class="observation-details"><summary>记录外部研究结果 <span>＋</span></summary><form id="observation-form"><div class="observation-form-grid"><label class="observation-full">来源标题<input name="source_title" required maxlength="500" placeholder="原始论文或公开研究报告标题"></label><label class="observation-full">来源链接<input name="source_url" type="url" required maxlength="2000" placeholder="https://…"></label><label>DOI <span class="optional">选填</span><input name="source_doi" maxlength="200" placeholder="10.…"></label><label>研究物种<input name="species" required maxlength="120" placeholder="例如 mouse / human"></label><label>研究终点<select name="endpoint_type"><option value="lifespan">寿命</option><option value="healthspan">健康寿命 / 功能</option><option value="biomarker">生物标志物</option><option value="safety">安全性</option></select></label><label>结果方向<select name="outcome"><option value="positive">正向结果</option><option value="negative">负向结果</option><option value="mixed">结果混合</option><option value="inconclusive" selected>尚无定论</option></select></label><label class="observation-full">结果摘要<textarea name="summary" required rows="3" maxlength="4000" placeholder="记录实际观测、研究对象与终点，区分结果和解释。"></textarea></label><label class="observation-full">局限与不确定性<textarea name="limitations" required rows="2" maxlength="3000" placeholder="设计局限、混杂、转化边界或尚未核验的信息。"></textarea></label><label class="observation-full">审阅者标识<input name="reviewer" required maxlength="120" placeholder="负责这条科学记录的审阅者或团队标识"></label><label class="observation-checkbox observation-full"><input name="independent_replication" type="checkbox"><span>该记录代表独立重复研究（勾选需有来源支持）</span></label></div><button class="button button-secondary full-width" id="observation-submit" type="submit">保存研究反馈 ${icon('arrow')}</button><p class="observation-disclaimer">系统保存的是带来源的人工审阅记录；录入不等于证据已获验证。</p></form></details></section>`;
}

async function loadObservations(candidateId) {
  try {
    const response = await api(`/api/observations?candidate_id=${encodeURIComponent(candidateId)}`);
    if (selectedCandidate?.id !== candidateId || !$('#observation-results')) return;
    const observations = Array.isArray(response.observations) ? response.observations : [];
    const summary = response.summary || {};
    const outcomeLabels = {positive:'正向',negative:'负向',mixed:'混合',inconclusive:'尚无定论'};
    const endpointLabels = {lifespan:'寿命',healthspan:'健康寿命 / 功能',biomarker:'生物标志物',safety:'安全性'};
    const gaps = Array.isArray(summary.evidence_gaps) ? summary.evidence_gaps : summary.evidence_gaps ? [summary.evidence_gaps] : [];
    $('#observation-results').innerHTML = `<div class="observation-summary"><span class="badge subtle">${observations.length} 条反馈</span>${summary.next_action ? `<p>${esc(text(summary.next_action))}</p>` : ''}${gaps.length ? `<ul>${gaps.map(gap=>`<li>${esc(text(gap))}</li>`).join('')}</ul>` : ''}${summary.notice ? `<small>${esc(text(summary.notice))}</small>` : ''}</div>${observations.length ? `<div class="observation-records">${observations.map(observation => {const source=observation.source || {};const url=safeURL(source.url);return `<article class="observation-record"><div><strong>${url ? `<a href="${esc(url)}" target="_blank" rel="noopener noreferrer">${esc(source.title || '研究来源')} ↗</a>` : esc(source.title || '研究来源')}</strong><span class="badge subtle">${esc(outcomeLabels[observation.outcome] || observation.outcome)}</span></div><small>${esc(text(observation.species))} · ${esc(endpointLabels[observation.endpoint_type] || observation.endpoint_type)} · 审阅：${esc(observation.reviewer || '未标注')}</small><p>${esc(observation.summary)}</p><p class="observation-limit">局限：${esc(observation.limitations)}</p></article>`;}).join('')}</div>` : '<p class="observation-empty">还没有外部研究反馈。可以从有明确来源的研究记录开始。</p>'}`;
  } catch(error) {
    if (selectedCandidate?.id === candidateId && $('#observation-results')) $('#observation-results').innerHTML = `<p class="observation-empty">暂时无法读取反馈：${esc(error.message)}</p>`;
  }
}

async function saveObservation(form) {
  if (!selectedCandidate) return;
  const candidateId = selectedCandidate.id;
  const values = new FormData(form);
  const value = name => String(values.get(name) || '').trim();
  const sourceURL = safeURL(value('source_url'));
  if (!sourceURL) { toast('请填写有效的 HTTP 或 HTTPS 原始来源链接。',true); return; }
  const source = {title:value('source_title'),url:sourceURL};
  if (value('source_doi')) source.doi = value('source_doi');
  const payload = {candidate_id:candidateId,source,species:value('species'),endpoint_type:value('endpoint_type'),outcome:value('outcome'),independent_replication:values.has('independent_replication'),summary:value('summary'),limitations:value('limitations'),reviewer:value('reviewer')};
  if (![source.title,payload.species,payload.summary,payload.limitations,payload.reviewer].every(Boolean)) { toast('请完整填写来源、物种、摘要、局限与审阅者。',true); return; }
  const button = $('#observation-submit',form);
  button.disabled = true;
  button.textContent = '正在保存…';
  try {
    await api('/api/observations',{method:'POST',body:JSON.stringify(payload)});
    form.reset();
    await loadObservations(candidateId);
    toast('外部研究结果已记录。证据缺口已刷新，候选排序未自动改变。');
  } catch(error) { toast(`保存失败：${error.message}`,true); }
  finally { if(button.isConnected) {button.disabled=false;button.innerHTML=`保存研究反馈 ${icon('arrow')}`;} }
}

async function createDossier() {
  if (!selectedCandidate) return;
  const candidate = selectedCandidate;
  const button = $('#create-dossier');
  button.disabled = true;
  button.textContent = '正在整理研究计划…';
  try {
    const dossier = await api('/api/dossiers', {method:'POST',body:JSON.stringify({candidate_id:candidate.id,retrieve:false})});
    const designLabels = {stage:'研究阶段',unit:'独立研究单位',controls:'对照',allocation:'分配与偏倚控制',primary_endpoint:'主要终点',analysis:'分析原则',sample_size:'样本量',falsification:'证伪条件'};
    const paragraphs = [['研究问题',dossier.question],['可检验假设',dossier.hypothesis],['关键知识缺口',dossier.gaps],['下一步研究',dossier.next_experiment]];
    const evidenceMarkup = (dossier.evidence || []).map(source => { const url = safeURL(source.url || (source.doi ? `https://doi.org/${source.doi}` : '')); return `<div class="detail-source"><strong>${url ? `<a href="${esc(url)}" target="_blank" rel="noopener noreferrer">${esc(source.title)} ↗</a>` : esc(source.title)}</strong><small>${esc(source.year)} · ${esc(text(source.endpoint))}</small><p>${esc(text(source.finding))}</p>${source.limitations ? `<small>局限：${esc(text(source.limitations))}</small>` : ''}</div>`; }).join('');
    $('#candidate-detail').innerHTML = `<header class="detail-header"><div><span class="badge lime">RESEARCH DOSSIER</span><h2 id="dialog-title">${esc(candidate.name_zh || candidate.name)} · 研究计划</h2><p>已保存至本地 · ${esc(dossier.id || '')}</p></div><button class="close-dialog" aria-label="关闭研究计划">${icon('close')}</button></header><div class="detail-body">${paragraphs.filter(([,value]) => value).map(([label,value]) => `<section class="detail-section"><h3>${label}</h3><p>${esc(text(value))}</p></section>`).join('')}${evidenceMarkup ? `<section class="detail-section"><h3>证据依据</h3>${evidenceMarkup}</section>` : ''}${Object.entries(dossier.design || {}).map(([key,value]) => `<section class="detail-section"><h3>${esc(designLabels[key] || key)}</h3><p>${esc(text(value))}</p></section>`).join('')}<div class="boundary-note"><span class="boundary-symbol">i</span><p>这是待专家审查的研究提纲，尚未形成经过验证的实验方案。执行前需要适用的伦理、统计与专业审查。</p></div><button class="button button-secondary" id="back-candidate" style="margin-top:20px">返回候选证据 ${icon('arrow')}</button></div>`;
    $('#candidate-dialog').scrollTop = 0;
    $('.close-dialog',$('#candidate-dialog')).focus();
    toast('研究计划已保存，可随研究报告导出。');
  } catch(error) {
    toast(`研究计划生成失败：${error.message}`,true);
    if ($('#create-dossier')) { $('#create-dossier').disabled = false; $('#create-dossier').textContent = '生成研究计划'; }
  }
}

function eventScore(event) { return event?.champion_metrics?.score ?? event?.best_score ?? event?.champion_score ?? event?.score; }

function renderChart(history, baseline) {
  const data = history.filter(event => finite(eventScore(event))).map(event => ({x:event.iteration ?? event.step,y:eventScore(event),accepted:event.accepted}));
  if (finite(baseline)) data.unshift({x:0,y:baseline,accepted:false});
  if (!data.length) return;
  const width = 660, height = 205, left = 37, right = 15, top = 12, bottom = 29;
  const minValue = Math.min(...data.map(point => point.y));
  const minimum = Math.max(0,Math.floor((minValue-.035)*10)/10);
  const maximum = Math.min(1,Math.max(minimum+.1,Math.ceil((Math.max(...data.map(point=>point.y))+.015)*10)/10));
  const maxX = Math.max(1,...data.map(point => finite(point.x) ? point.x : 0));
  const px = x => left + (finite(x) ? x : 0)/maxX*(width-left-right);
  const py = y => top+(1-(y-minimum)/(maximum-minimum))*(height-top-bottom);
  const points = data.map(point => `${px(point.x).toFixed(1)},${py(point.y).toFixed(1)}`).join(' ');
  const area = `${left},${height-bottom} ${points} ${px(data.at(-1).x)},${height-bottom}`;
  const lines = Array.from({length:4},(_,index) => {const value=minimum+(maximum-minimum)*index/3;const y=py(value);return `<line x1="${left}" x2="${width-right}" y1="${y}" y2="${y}" stroke="#304135" stroke-width=".7" stroke-dasharray="3 5"/><text x="${left-9}" y="${y+3}" fill="#789780" font-size="9" text-anchor="end">${(value*100).toFixed(0)}</text>`;}).join('');
  $('#evolution-chart').innerHTML = `<svg viewBox="0 0 ${width} ${height}" role="img" aria-label="策略质量轨迹，从 ${pct(data[0].y)} 到 ${pct(data.at(-1).y)}。横轴迭代次数，纵轴基准百分比分数。"><defs><linearGradient id="chart-fill" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="#b5e49f" stop-opacity=".16"/><stop offset="1" stop-color="#b5e49f" stop-opacity="0"/></linearGradient></defs>${lines}<polygon points="${area}" fill="url(#chart-fill)"/><polyline points="${points}" fill="none" stroke="#c6f2ae" stroke-width="2.1" stroke-linecap="round" stroke-linejoin="round"/>${data.filter(point=>point.accepted).map(point=>`<circle cx="${px(point.x)}" cy="${py(point.y)}" r="2.4" fill="#c6f2ae"/>`).join('')}<circle cx="${px(data.at(-1).x)}" cy="${py(data.at(-1).y)}" r="4" fill="#c6f2ae" stroke="#213322" stroke-width="2"/><text x="${left}" y="${height-8}" fill="#789780" font-size="9">0</text><text x="${width-right}" y="${height-8}" fill="#789780" font-size="9" text-anchor="end">${maxX} 次迭代</text></svg>`;
}

function renderRun(run) {
  if (!run) return;
  currentRun = run;
  const result = runResult(run);
  const history = runHistory(run);
  const last = history.at(-1);
  const baseline = result?.baseline?.metrics?.score ?? run.baseline?.metrics?.score ?? run.baseline_score;
  const best = result?.champion?.metrics?.score ?? eventScore(last);
  const accepted = result?.summary?.accepted ?? history.filter(event => event.accepted).length;
  const completed = result?.summary?.iterations_completed ?? run.completed ?? last?.iteration ?? 0;
  const requested = result?.summary?.iterations_requested ?? run.iterations ?? 0;
  const active = isRunning(run);
  const statusNames = {running:'运行中',queued:'等待启动',pending:'等待启动',stopping:'正在停止',completed:'运行完成',complete:'运行完成',finished:'运行完成',stopped:'已停止',failed:'运行失败',error:'运行失败'};
  $('#evolution-status').textContent = statusNames[run.status] || run.status || '评估记录';
  $('#evolution-status').className = `badge ${active ? 'lime' : 'subtle'}`;
  $('#run-baseline').textContent = pct(baseline);
  $('#run-best').textContent = pct(best);
  $('#run-accepted').textContent = accepted;
  $('#run-holdout').textContent = pct(result?.holdout?.champion?.score ?? result?.holdout?.score);
  const progress = requested ? Math.min(100,completed/requested*100) : 0;
  $('#run-progress').style.width = `${progress}%`;
  $('#run-progress').parentElement.setAttribute('aria-valuenow',String(Math.round(progress)));
  $('#run-progress-text').textContent = `${completed} / ${requested || '—'} 次迭代${active ? ' · 正在评估策略' : result?.summary?.stopped || run.status === 'stopped' ? ' · 已保存停止前结果' : ''}`;
  $('#run-id').textContent = run.id ? `RUN ${String(run.id).slice(-12)}` : 'LOCAL RUN';
  $('#event-count').textContent = `${history.length} 条评估`;
  $('#start-run').disabled = active;
  $('#start-run').innerHTML = active ? '策略进化进行中…' : `${icon('play')}启动策略进化`;
  $('#iterations').disabled = active;
  $('#seed').disabled = active;
  $('#stop-run').hidden = !active;
  $('#stop-run').disabled = run.status === 'stopping';
  $('#rollback-btn').disabled = active;
  $('#run-dot').classList.toggle('running',active);
  if (history.length || finite(baseline)) renderChart(history,baseline);
  $('#event-list').innerHTML = history.length ? [...history].reverse().map(event => `<div class="event-row"><span class="event-step">#${String(event.iteration ?? event.step ?? '—').padStart(3,'0')}</span><div class="event-body"><div class="event-title">${event.accepted ? '策略通过验证，保留为新版本' : '保留当前策略'} <span class="badge ${event.accepted ? 'lime' : 'subtle'}">${event.accepted ? '晋级' : '未晋级'}</span></div><p class="event-description">${esc(reasonLabels[event.reason] || event.reason || event.message || '')}${event.operator ? ` · ${esc(operatorLabels[event.operator] || event.operator)}` : ''}${finite(event.mutation_scale) ? ` · 变异尺度 ${fmt(event.mutation_scale,3)}` : ''}</p></div><span class="event-score">${pct(eventScore(event))}<small>当前最佳</small></span></div>`).join('') : `<div class="empty-state">${active ? '正在评估第一批策略，等待真实评估结果…' : run.error ? esc(text(run.error)) : '本次运行暂无评估记录。'}</div>`;
}

async function loadState({silent = false} = {}) {
  try {
    const next = await api('/api/state');
    state = {...next,candidates:Array.isArray(next.candidates) ? next.candidates : [],sources:Array.isArray(next.sources) ? next.sources : [],projects:Array.isArray(next.projects) ? next.projects : [],runs:Array.isArray(next.runs) ? next.runs : [],stats:next.stats || {}};
    $('#connection-dot').classList.remove('offline');
    $('#connection-text').textContent = '本地引擎已连接';
    $('#global-error').hidden = true;
    renderOverview();
    renderCandidates();
    renderEvidence();
    renderProjects();
    if (state.active_run && typeof state.active_run === 'object') { renderRun(state.active_run); if (isRunning(state.active_run)) pollRun(state.active_run.id); }
    else if (!currentRun && state.runs.length) {
      const latest = [...state.runs].sort((a,b) => String(b.created_at || b.started_at || '').localeCompare(String(a.created_at || a.started_at || '')))[0];
      if (latest.id) { const run = await api(`/api/runs/${encodeURIComponent(latest.id)}`); renderRun(run); if (isRunning(run)) pollRun(run.id); }
      else renderRun(latest);
    }
  } catch(error) {
    $('#connection-dot').classList.add('offline');
    $('#connection-text').textContent = '本地连接中断';
    if (!silent) { $('#global-error').textContent = `无法连接研究引擎：${error.message}。请确认本地服务正在运行，然后刷新页面。`; $('#global-error').hidden = false; }
    throw error;
  }
}

async function pollRun(id) {
  if (polling || !id) return;
  polling = true;
  let failures = 0;
  try {
    while (polling) {
      try {
        const run = await api(`/api/runs/${encodeURIComponent(id)}`);
        failures = 0;
        renderRun(run);
        if (!isRunning(run)) {
          polling = false;
          await loadState({silent:true});
          if (['failed','error'].includes(run.status)) toast(`运行失败：${text(run.error || '请检查本地日志')}`,true);
          else toast(run.status === 'stopped' ? '运行已停止，评估记录已保留。' : '策略进化已完成，候选排序与研究记录已更新。');
          break;
        }
      } catch(error) {
        failures += 1;
        if (failures >= 4) { toast(`暂时无法读取运行状态：${error.message}。刷新页面可重新连接。`,true); break; }
      }
      await new Promise(resolve => setTimeout(resolve,900));
    }
  } finally { polling = false; }
}

$('#run-form').addEventListener('submit',async event => {
  event.preventDefault();
  const iterations = Number($('#iterations').value);
  const seed = Number($('#seed').value);
  if (!Number.isInteger(seed) || seed < 0 || seed > 2147483647) { toast('请输入 0–2147483647 之间的整数种子。',true); return; }
  $('#start-run').disabled = true;
  try {
    const run = await api('/api/runs',{method:'POST',body:JSON.stringify({iterations,seed})});
    currentRun = {...run,iterations,completed:run.completed || 0,history:run.history || []};
    $('#evolution-chart').innerHTML = '<div class="chart-empty"><p>正在启动新的评估…</p><span>所有分数由本次实际运行产生</span></div>';
    renderRun(currentRun);
    pollRun(run.id);
  } catch(error) { $('#start-run').disabled = false; toast(`无法启动：${error.message}`,true); }
});

$('#stop-run').addEventListener('click',async () => {
  if (!currentRun?.id) return;
  $('#stop-run').disabled = true;
  try { await api(`/api/runs/${encodeURIComponent(currentRun.id)}/stop`,{method:'POST',body:'{}'}); toast('已请求停止，当前评估结束后保存记录。'); }
  catch(error) { $('#stop-run').disabled = false; toast(`停止失败：${error.message}`,true); }
});

$('#rollback-btn').addEventListener('click',async () => {
  $('#rollback-btn').disabled = true;
  try { await api('/api/rollback',{method:'POST',body:'{}'}); await loadState(); toast('已回滚上一策略版本，候选研究优先级已更新。'); }
  catch(error) { toast(`无法回滚：${error.message}`,true); }
  finally { $('#rollback-btn').disabled = isRunning(currentRun); }
});

$('#export-btn').addEventListener('click',async () => {
  $('#export-btn').disabled = true;
  try {
    const report = await api('/api/export');
    const blob = new Blob([JSON.stringify(report,null,2)],{type:'application/json;charset=utf-8'});
    const url = URL.createObjectURL(blob);
    const anchor = document.createElement('a');
    anchor.href = url;
    anchor.download = `longevity-research-${new Date().toISOString().slice(0,10)}.json`;
    anchor.click();
    setTimeout(() => URL.revokeObjectURL(url),2000);
    toast('研究报告已导出，包含证据、策略和运行记录。');
  } catch(error) { toast(`导出失败：${error.message}`,true); }
  finally { $('#export-btn').disabled = false; }
});

$('#literature-form').addEventListener('submit',async event => {
  event.preventDefault();
  const query = $('#literature-query').value.trim();
  if (!query) return;
  if (searchController) searchController.abort();
  searchController = new AbortController();
  $('#literature-submit').disabled = true;
  $('#literature-submit').textContent = '正在检索…';
  $('#literature-results').innerHTML = '<p class="search-summary">正在连接文献数据库，请稍候…</p>';
  try {
    const response = await api(`/api/search?q=${encodeURIComponent(query)}`,{signal:searchController.signal});
    const results = Array.isArray(response.results) ? response.results : [];
    $('#literature-results').innerHTML = `<p class="search-summary">${esc(response.source || '文献检索')} · 找到 ${results.length} 条结果${response.cached ? ' · 来自本地缓存' : ''}</p>${results.length ? results.map(result => {const url = safeURL(result.url || (result.doi ? `https://doi.org/${result.doi}` : ''));return `<article class="search-result">${url ? `<a href="${esc(url)}" target="_blank" rel="noopener noreferrer">${esc(result.title)} ${icon('external')}</a>` : `<span>${esc(result.title)}</span>`}<small>${esc([result.year,text(result.authors),result.doi].filter(Boolean).join(' · '))}</small><p>${esc(result.abstract || result.summary || '该结果暂无摘要，请打开原始记录核验研究内容。')}</p></article>`;}).join('') : '<div class="empty-state">没有检索到结果。尝试使用英文干预名称与研究终点。</div>'}`;
  } catch(error) { if (error.name !== 'AbortError') $('#literature-results').innerHTML = `<div class="error-banner" style="margin-top:20px">在线检索暂不可用：${esc(error.message)}。已核验的本地证据仍可浏览。</div>`; }
  finally { $('#literature-submit').disabled = false; $('#literature-submit').innerHTML = `检索文献 ${icon('arrow')}`; }
});

$('#candidate-search').addEventListener('input',renderCandidates);
$('#drugage-form').addEventListener('submit',event => {event.preventDefault();loadDrugAge($('#drugage-query').value.trim());});
$$('[data-category]').forEach(button => button.addEventListener('click',() => {
  category = button.dataset.category;
  $$('[data-category]').forEach(item => {const active=item===button;item.classList.toggle('active',active);item.setAttribute('aria-pressed',String(active));});
  renderCandidates();
}));
document.addEventListener('click',event => {
  const candidate = event.target.closest('[data-candidate]');
  if (candidate) openCandidate(candidate.dataset.candidate);
  if (event.target.closest('.close-dialog')) $('#candidate-dialog').close();
  if (event.target.closest('#create-dossier')) createDossier();
  if (event.target.closest('#back-candidate') && selectedCandidate) openCandidate(selectedCandidate.id);
});
document.addEventListener('submit',event => {if(event.target.id==='observation-form'){event.preventDefault();saveObservation(event.target);}});
$('#candidate-dialog').addEventListener('click',event => {if (event.target === $('#candidate-dialog')) { const rect=event.target.getBoundingClientRect(); if(event.clientX<rect.left||event.clientX>rect.right||event.clientY<rect.top||event.clientY>rect.bottom) event.target.close(); }});
window.addEventListener('hashchange',showView);
window.addEventListener('focus',() => {if(!polling) loadState({silent:true}).catch(()=>{});});
showView();
loadState().catch(()=>{});
loadDrugAge();
