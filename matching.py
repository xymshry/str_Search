"""全谱查找、逐位点位图交集、原始人员记录核对。"""
from __future__ import annotations

from inputs import LOCI, canonical
from storage import ALL_FIELDS, decode_ids, signature


def intersect(idx, query, total):
    """保留面板顺序，使每一步的人数可与逐位点扫描直接比较。"""
    bits = (1 << total) - 1
    trace = {}
    for locus, pair in query.observed.items():
        row = idx.execute("SELECT bits FROM postings WHERE locus=? AND genotype=?",
                          (locus, pair)).fetchone()
        if row is None:
            bits = 0
        else:
            if len(row[0]) != (total + 7) // 8:
                raise ValueError("位图长度异常，请重新构建索引。")
            bits &= int.from_bytes(row[0], "little")
        trace[locus] = bits.bit_count()
    return bits, trace


def to_ids(idx, bits, total):
    if not bits:
        return []
    ids = decode_ids(idx.execute("SELECT ids FROM ordinal_ids").fetchone()[0])
    if len(ids) != total:
        raise ValueError("人员编号映射长度与快照人数不一致。")
    result = []
    for offset, byte in enumerate(bits.to_bytes((total + 7) // 8, "little")):
        while byte:
            low = byte & -byte
            result.append(ids[8 * offset + low.bit_length() - 1])
            byte ^= low
    return result


def recheck(people, query, candidates):
    """回查人员库，只比较本次实际提供的位点。"""
    positions = [(LOCI.index(name), pair) for name, pair in query.observed.items()]
    verified = []
    for start in range(0, len(candidates), 500):
        part = candidates[start:start + 500]
        placeholders = ",".join("?" for _ in part)
        sql = (f"SELECT sample_id, {ALL_FIELDS} FROM profiles "
               f"WHERE sample_id IN ({placeholders}) ORDER BY sample_id")
        for sample_id, *fields in people.execute(sql, part):
            if all(canonical(fields[i]) == pair for i, pair in positions):
                verified.append(sample_id)
    return verified


def exact_search(people, idx, query, total):
    if not query.eligible:
        raise ValueError("缺失超过阈值，不能执行检索。")
    bits, trace = intersect(idx, query, total)
    if len(query.observed) == len(LOCI):
        digest = signature(query.observed[name] for name in LOCI)
        candidates = [row[0] for row in idx.execute(
            "SELECT sample_id FROM full_keys WHERE digest=? ORDER BY sample_id", (digest,))]
        method = "FULL_KEY_AND_RECHECK"
    else:
        candidates = to_ids(idx, bits, total)
        method = "BITMAP_INTERSECTION_AND_RECHECK"
    hits = recheck(people, query, candidates)
    if len(hits) != bits.bit_count():
        raise ValueError("全谱检索或原始记录复核与位图的命中数冲突，请重建索引。")
    return hits, trace, method
