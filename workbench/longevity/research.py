"""Read-only public literature retrieval and explicitly unvalidated research plans."""
from __future__ import annotations

import html
import json
import re
import urllib.parse
import urllib.request
import uuid
from .storage import utcnow

MAX_RESPONSE = 4 * 1024 * 1024


def text_only(value):
    return html.unescape(re.sub(r"<[^>]+>", " ", str(value or ""))).strip()


def fetch_json(url):
    # Callers construct URLs against a fixed public provider; no arbitrary URL input.
    request = urllib.request.Request(url, headers={"User-Agent": "LongevityLab/0.1 (research prototype)", "Accept": "application/json"})
    with urllib.request.urlopen(request, timeout=15) as response:
        raw = response.read(MAX_RESPONSE + 1)
        if len(raw) > MAX_RESPONSE:
            raise ValueError("上游响应超出大小限制。")
        return json.loads(raw)


def search_literature(query, store=None, limit=8):
    query = str(query).strip()
    if not query or len(query) > 240:
        raise ValueError("检索词长度须为 1–240 字符。")
    key = f"europepmc:{query}:{limit}"
    cached = store.cached(key) if store else None
    if cached:
        return {**cached, "cached": True}
    params = urllib.parse.urlencode({"query": query, "format": "json", "resultType": "core", "pageSize": limit})
    data = fetch_json("https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + params)
    results = []
    for item in data.get("resultList", {}).get("result", []):
        doi = item.get("doi")
        source, identifier = item.get("source", "MED"), item.get("id", "")
        url = "https://doi.org/" + urllib.parse.quote(doi, safe="/():.-") if doi else "https://europepmc.org/article/" + urllib.parse.quote(source, safe="") + "/" + urllib.parse.quote(identifier, safe="")
        results.append({"id": f"{source}:{identifier}", "title": text_only(item.get("title")), "year": item.get("pubYear"), "doi": doi, "url": url, "authors": text_only(item.get("authorString")), "journal": text_only(item.get("journalInfo", {}).get("journal", {}).get("title")), "abstract": text_only(item.get("abstractText")), "is_retracted": str(item.get("isRetracted", "N")).upper() == "Y", "review_status": "unreviewed", "retrieved_at": utcnow()})
    result = {"query": query, "source": "Europe PMC", "source_url": "https://europepmc.org/RestfulWebService", "count": data.get("hitCount", len(results)), "results": results, "cached": False, "retrieved_at": utcnow(), "notice": "实时检索结果未经人工核验，不会自动改变候选的证据等级或评分。"}
    if store:
        store.cache(key, result)
    return result


def build_dossier(candidate, sources, retrieved=None, retrieval_error=None):
    """A testable research brief, never a clinical protocol or prescribing plan."""
    features = candidate.get("features", {})
    gaps = list(candidate.get("uncertainties", []))
    name = candidate.get("name_zh") or candidate.get("name")
    question = f"{name} 的效应能否在独立研究中重复，并体现为功能或生存结局，而不只改变衰老标志物？"
    if features.get("human_evidence", 0) < .4:
        question = f"{name} 的模型生物证据在跨物种、不同性别及独立研究中是否一致，主要转化障碍是什么？"
    return {"id": uuid.uuid4().hex[:12], "created_at": utcnow(), "candidate_id": candidate["id"], "candidate_name": name, "status": "research_draft", "question": question, "hypothesis": f"现有证据提示 {candidate.get('mechanism', '相关机制')} 可能值得进一步研究；该假设仍可能被反证。", "rationale": candidate.get("summary", ""), "evidence": [s for s in sources if s["id"] in candidate.get("evidence_ids", [])], "gaps": gaps, "next_experiment": candidate.get("next_experiment", "开展独立证据复核与外部数据验证。"), "design": {"stage": "先做系统性证据复核与独立公开数据验证，再由研究团队决定是否开展实验", "unit": "以实际随机化和处理层级确定实验单位，可为个体、笼或群组；重复读数不是独立样本", "controls": "预先界定对照、纳入排除标准、混杂因素与失败标准", "allocation": "涉及前瞻性实验时预先规定随机化、盲法与按性别/批次分层；本系统不分配人体治疗", "primary_endpoint": "明确的生存或功能结局；衰老时钟仅为探索性代理指标", "analysis": "预注册主要终点和分析，报告效应量、区间、不良结果及多重比较处理", "sample_size": "尚未计算；需要目标效应、方差、设计及失访率，不能从当前评分推导", "falsification": "独立复现失败、功能/生存结局不改善或不良效应抵消获益时，降低研究优先级"}, "retrieved": retrieved or {"results": []}, "retrieval_error": retrieval_error, "human_lifespan_claim": "当前数据不证明延长人类寿命", "generated_by": "deterministic evidence-gap template v1; not an LLM-generated novel discovery"}
