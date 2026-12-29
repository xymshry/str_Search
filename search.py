"""一次查询的流程编排。无文件写入，可作为 Python API 调用。"""
from __future__ import annotations

from evaluation import evaluate
from frequencies import read_frequencies
from inputs import DATABASE, INDEX
from matching import exact_search
from storage import snapshot


def search(query, database=DATABASE, index=INDEX):
    summary = {
        "panel": list(query.panel), "L": len(query.panel),
        "max_missing": query.max_missing, "k": len(query.observed), "m": len(query.missing),
        "observed": query.observed, "missing": list(query.missing),
        "alpha": query.alpha,
    }
    if not query.eligible:
        return {
            "query": summary, "status": "INSUFFICIENT_QUERY", "method": None,
            "M": None, "H": None, "sample_ids": [], "versions": None,
            "statistics": {"status": "NOT_RUN", "risk_status": "NOT_EVALUATED"},
            "steps": [],
        }
    with snapshot(database, index) as (people, idx, meta):
        total = int(meta["N"])
        ids, trace, method = exact_search(people, idx, query, total)
        frequencies = read_frequencies(idx, total)
        stats, steps = evaluate(query.observed, frequencies, total, len(ids), query.alpha)
        for step in steps:
            step["remaining"] = trace[step["locus"]]
        return {
            "query": summary,
            "status": query.mode if ids else "NO_MATCH",
            "method": method, "M": total, "H": len(ids), "sample_ids": ids,
            "versions": {k: meta[k] for k in (
                "panel_version", "database_sha256", "index_version", "frequency_version",
                "source_frequency_check")},
            "reference": "随附的合成常染色体人员库，按同版实际拷贝数估频",
            "assumptions": [
                "单一来源，已提供分型准确，整个位点缺失的选择不依赖分型与命中结果。",
                "位点内 Hardy–Weinberg 平衡，位点间适用乘积规则，θ=0，替代来源人为随机无关个体。",
                "整库风险假设来源人在库外，库内人员与其无关，P_any 另假定各候选独立同分布。",
                "合成库模型估计。LR 是两种来源假设的相对支持度，不能解读为身份后验概率。",
            ],
            "statistics": stats, "steps": steps,
        }
