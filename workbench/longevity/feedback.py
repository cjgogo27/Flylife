"""Reviewed empirical observations, kept separate from policy optimization.

Validation checks structure and declared provenance, not the truth of a study or
the identity of the named reviewer. Observations never modify ranking features,
the synthetic benchmark, or the human-lifespan claim automatically.
"""
from __future__ import annotations

from collections import Counter
from datetime import datetime, timezone
import re
from urllib.parse import urlsplit, urlunsplit
import uuid

ENDPOINT_TYPES = frozenset({"lifespan", "healthspan", "biomarker", "safety"})
OUTCOMES = frozenset({"positive", "negative", "mixed", "inconclusive"})
_FIELDS = frozenset({"candidate_id", "source", "species", "endpoint_type", "outcome",
                     "independent_replication", "summary", "limitations", "reviewer"})
_HUMAN_NAMES = frozenset({"human", "humans", "homo sapiens", "人类", "人体", "人"})


def _text(value, name, maximum):
    if not isinstance(value, str):
        raise ValueError(f"{name} 必须是文本。")
    value = value.strip()
    if not value or len(value) > maximum:
        raise ValueError(f"{name} 须为 1–{maximum} 个字符。")
    if any(ord(char) < 32 and char not in "\n\r\t" for char in value):
        raise ValueError(f"{name} 含无效控制字符。")
    return value


def _source(value):
    if not isinstance(value, dict):
        raise ValueError("source 必须包含文献标题和 URL。")
    if set(value) - {"title", "url", "doi"}:
        raise ValueError("source 含未知字段。")
    title = _text(value.get("title"), "source.title", 500)
    url = _text(value.get("url"), "source.url", 2000)
    try:
        parts = urlsplit(url)
        if (parts.scheme not in {"http", "https"} or not parts.hostname or
                parts.username is not None or parts.password is not None or
                any(char.isspace() for char in url)):
            raise ValueError()
        # Accessing port detects malformed and out-of-range port values.
        parts.port
        if "." not in parts.hostname and parts.hostname != "localhost":
            raise ValueError()
    except (ValueError, TypeError):
        raise ValueError("source.url 须为不含登录凭据的有效 HTTP(S) 文献链接。") from None
    result = {"title": title, "url": urlunsplit((parts.scheme.lower(), parts.netloc, parts.path, parts.query, parts.fragment))}
    if value.get("doi") is not None:
        doi = _text(value["doi"], "source.doi", 300)
        if not re.fullmatch(r"10\.[0-9]{4,9}/\S+", doi):
            raise ValueError("source.doi 须为 10.xxxx/后缀 格式的 DOI。")
        result["doi"] = doi.lower()
    return result


def validate_observation(payload, candidate_ids) -> dict:
    """Normalize a new observation; callers handle durable storage/deduplication."""
    if not isinstance(payload, dict):
        raise ValueError("外部观测必须是 JSON 对象。")
    if set(payload) - _FIELDS:
        raise ValueError("观测含未知字段；ID、时间和临床结论由系统控制。")
    candidate_id = _text(payload.get("candidate_id"), "candidate_id", 128)
    if candidate_id not in candidate_ids:
        raise ValueError("candidate_id 不对应已知候选。")
    endpoint = payload.get("endpoint_type")
    if not isinstance(endpoint, str) or endpoint not in ENDPOINT_TYPES:
        raise ValueError("endpoint_type 须为 lifespan、healthspan、biomarker 或 safety。")
    outcome = payload.get("outcome")
    if not isinstance(outcome, str) or outcome not in OUTCOMES:
        raise ValueError("outcome 须为 positive、negative、mixed 或 inconclusive。")
    if type(payload.get("independent_replication")) is not bool:
        raise ValueError("independent_replication 必须是布尔值。")
    return {
        "id": uuid.uuid4().hex[:12],
        "created_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "candidate_id": candidate_id,
        "source": _source(payload.get("source")),
        "species": _text(payload.get("species"), "species", 80),
        "endpoint_type": endpoint,
        "outcome": outcome,
        "independent_replication": payload["independent_replication"],
        "summary": _text(payload.get("summary"), "summary", 4000),
        "limitations": _text(payload.get("limitations"), "limitations", 2000),
        "reviewer": _text(payload.get("reviewer"), "reviewer", 120),
        "review_status": "reviewer_recorded",
        "verification_scope": "format_and_declared_review_only",
        "human_lifespan_demonstrated": False,
        "affects_ranking": False,
    }


def summarize_feedback(observations, candidate_id) -> dict:
    """Describe reviewed feedback and evidence gaps without inferring efficacy."""
    matching = [item for item in observations if isinstance(item, dict) and item.get("candidate_id") == candidate_id]
    outcomes = Counter(item.get("outcome") for item in matching)
    endpoints = Counter(item.get("endpoint_type") for item in matching)
    human = [item for item in matching if str(item.get("species", "")).strip().lower() in _HUMAN_NAMES]
    replications = sum(item.get("independent_replication") is True for item in matching)
    counts = {"total": len(matching), **{outcome: outcomes[outcome] for outcome in sorted(OUTCOMES)},
              "independent_replications": replications, "human": len(human),
              "other_species": len(matching) - len(human),
              "by_endpoint": {endpoint: endpoints[endpoint] for endpoint in sorted(ENDPOINT_TYPES)}}
    gaps = []
    if not matching:
        gaps.append("尚无记录了审阅者的外部观测，当前不能据此调整研究判断。")
    if not replications:
        gaps.append("缺少被标注为独立复现的观测，需核查研究独立性与重复数据。")
    if not endpoints["lifespan"]:
        gaps.append("尚无寿命终点观测；生物标志物或健康指标变化不能直接解释为延寿。")
    if not any(item.get("endpoint_type") == "lifespan" for item in human):
        gaps.append("缺少人体寿命终点观测；其他物种结果的外推仍需验证。")
    else:
        gaps.append("人体寿命终点记录仍需审查设计、混杂、效应量及独立复现，不能仅凭记录宣布人体延寿。")
    if not endpoints["safety"]:
        gaps.append("尚未单独记录安全性终点，缺少记录不能视为没有风险。")
    if outcomes["mixed"] or (outcomes["positive"] and outcomes["negative"]):
        gaps.append("观测方向不一致，需按研究设计、物种与终点解释异质性。")
    if outcomes["inconclusive"]:
        gaps.append("存在不确定结果，需核查样本量、区间和测量误差，不能等同于证明无效。")
    safety_concern = any(item.get("endpoint_type") == "safety" and item.get("outcome") in {"negative", "mixed"} for item in matching)
    if safety_concern:
        action = "先由研究负责人复核安全性负向或混合结果及原始文献，再决定是否继续研究；保留原有评分并记录复核结论。"
    elif outcomes["negative"] or outcomes["mixed"]:
        action = "优先复核负向及不一致结果，比较研究设计与独立性，更新证据缺口；人工确认前不改变排序特征。"
    elif matching:
        action = "核验原始文献、效应量与局限，寻找独立重复及负向证据，再由研究团队决定是否修订特征标注。"
    else:
        action = "先添加包含来源、物种、终点、局限和具名审阅者的外部观测。"
    return {"candidate_id": candidate_id, "counts": counts, "evidence_gaps": gaps,
            "next_action": action, "human_lifespan_demonstrated": False,
            "affects_ranking": False,
            "notice": "外部观测不自动更改排序、训练标签或人体延寿结论；记录审阅者不等于来源已被系统独立验证。"}
