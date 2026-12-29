"""独立复核一条查询。顺序扫描人员表，逐位点对比候选人数及最终编号。"""
from __future__ import annotations

import argparse
import math
import sqlite3
import time
from collections import Counter
from functools import lru_cache

from inputs import DATABASE, INDEX, LOCI, add_options, read_query
from search import search
from storage import ALL_ROWS, snapshot


@lru_cache(maxsize=8192)
def unordered(value):
    """独立解析原始库中的整数或一位小数，保留纯合子的两个拷贝。"""
    labels = []
    for item in value.split("|"):
        whole, _, tail = item.strip().partition(".")
        labels.append(f"{int(whole)}.{tail or '0'}")
    return tuple(sorted(labels))


def verify(query, database=DATABASE, index=INDEX):
    result = search(query, database, index)
    if not query.eligible:
        if result["H"] is not None or result["status"] != "INSUFFICIENT_QUERY":
            raise ValueError("未正确拦截缺失超限的查询。")
        return "已按阈值拦截，未检索。"
    positions = [(LOCI.index(name), unordered(pair)) for name, pair in query.observed.items()]
    counts = [Counter() for _ in LOCI]
    remaining = [0] * len(positions)
    hits = []
    with snapshot(database, index) as (people, idx, meta):
        if meta["database_sha256"] != result["versions"]["database_sha256"]:
            raise ValueError("复核期间数据版本变更，请重试。")
        scanned = 0
        for ident, *values in people.execute(ALL_ROWS):
            scanned += 1
            for i, pair in enumerate(values):
                counts[i][pair] += 1
            for step, (i, expected) in enumerate(positions):
                if unordered(values[i]) != expected:
                    break
                remaining[step] += 1
            else:
                hits.append(ident)
        if (scanned != result["M"] or hits != result["sample_ids"]
                or remaining != [x["remaining"] for x in result["steps"]]):
            raise ValueError("扫描人数、命中编号或逐步筛选人数不一致。")
        actual = Counter()
        for i, c in enumerate(counts):
            for pair, n in c.items():
                for allele in unordered(pair):
                    actual[LOCI[i], allele] += n
        saved = {(loc, label): n for loc, label, n in
                 idx.execute("SELECT locus, allele, copies FROM frequency")}
        if actual != saved:
            raise ValueError("索引频率与独立扫描拷贝数有差异。")
        terms = []
        for i, (a, b) in positions:
            ca = actual[LOCI[i], a]
            cb = actual[LOCI[i], b]
            terms.append((1 if a == b else 2) * ca * cb / (2 * scanned)**2)
        direct = math.prod(terms)
        stats = result["statistics"]
        if direct == 0:
            if stats["status"] != "UNKNOWN_ALLELE" or stats["RMP"] is not None:
                raise ValueError("未收录的等位基因应标记为不可计算。")
        elif not math.isclose(direct, stats["RMP"], rel_tol=1e-12):
            raise ValueError("逐项乘积与对数计算结果不一致。")
    return (f"复核通过。独立扫描 {scanned:,} 人，核对 {len(actual)} 项拷贝数和 "
            f"{len(positions)} 步候选人数，命中 {len(hits)} 人，编号及统计结果一致。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    add_options(parser)
    try:
        start = time.perf_counter()
        print(verify(read_query(parser.parse_args())))
        print(f"耗时 {time.perf_counter() - start:.2f} 秒。")
    except (ValueError, OSError, OverflowError, KeyError, sqlite3.Error) as exc:
        parser.exit(2, f"复核失败。{exc}\n")
