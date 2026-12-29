"""方案第 2 至 4 节。每条查询只计算一次概率，所有命中共享同一 LR。"""
from __future__ import annotations

import math


def genotype_probability(pair, distribution):
    a, b = pair.split("|")
    pa, pb = distribution.get(a), distribution.get(b)
    if pa is None or pb is None:
        return None
    return pa * pb * (1 if a == b else 2)


def search_risk(rmp, m, alpha):
    # 直接计算 1 - (1 - rmp)**m 可能因舍入变成 0。
    expected = m * rmp
    any_match = 1.0 if rmp == 1.0 else -math.expm1(m * math.log1p(-rmp))
    return {
        "lambda": expected,
        "P_any": any_match,
        "union_upper_bound": min(1.0, expected),
        "alpha": alpha,
        "risk_status": "PASS" if expected <= alpha else "ABOVE_TARGET",
    }


def evaluate(observed, frequencies, m, h, alpha):
    """仅使用事先确定的已观测位点。对未知等位基因不补频率。"""
    details = []
    unknown = []
    logs = []
    for locus, pair in observed.items():
        a, b = pair.split("|")
        dist = frequencies[locus]
        p = genotype_probability(pair, dist)
        if p is None:
            unknown.extend({"locus": locus, "allele": label}
                           for label in dict.fromkeys((a, b)) if label not in dist)
        else:
            logs.append(math.log10(p))
        cumulative = None if unknown else math.fsum(logs)
        details.append({
            "locus": locus, "genotype": pair, "p_a": dist.get(a), "p_b": dist.get(b),
            "f_i": p, "cumulative_log10_RMP": cumulative,
            "cumulative_RMP": 10 ** cumulative if cumulative is not None else None,
        })
    if unknown:
        return {
            "status": "UNKNOWN_ALLELE", "unknown_alleles": unknown,
            "RMP": None, "log10_RMP": None, "LR_per_hit": None, "log10_LR_per_hit": None,
            "risk_status": "NOT_EVALUATED", "alpha": alpha, "lambda": None,
            "P_any": None, "union_upper_bound": None,
        }, details
    log_rmp = math.fsum(logs)
    rmp = 10 ** log_rmp
    return {
        "status": "OK", "RMP": rmp, "log10_RMP": log_rmp,
        "LR_per_hit": 1 / rmp if h else None,
        "log10_LR_per_hit": -log_rmp if h else None,
        **search_risk(rmp, m, alpha),
    }, details
