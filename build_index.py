"""离线任务。一次扫描同时生成全谱索引、逐位点位图和实测频率。"""
from __future__ import annotations

import json
import sqlite3
import time
from array import array
from collections import Counter
from contextlib import closing
from pathlib import Path

from frequencies import allele_counts, check_source_counts, save_frequencies, read_frequencies
from inputs import DATABASE, INDEX, LOCI, canonical
from storage import (ALL_ROWS, INDEX_VERSION, PANEL_VERSION, id_bytes,
                     readonly, sha256, signature, staged_file, validate_source)


def fill_index(people, idx, total, progress):
    width = (total + 7) // 8
    ids = array("q")
    bitmaps = {name: {} for name in LOCI}
    counts = {name: Counter() for name in LOCI}
    idx.executescript("""
        CREATE TABLE metadata(name TEXT PRIMARY KEY, value TEXT NOT NULL);
        CREATE TABLE full_keys(digest BLOB NOT NULL, sample_id INTEGER NOT NULL);
        CREATE TABLE postings(locus TEXT, genotype TEXT, n INTEGER, bits BLOB,
                              PRIMARY KEY(locus, genotype)) WITHOUT ROWID;
        CREATE TABLE ordinal_ids(ids BLOB NOT NULL);
    """)
    batch = []
    for pos, (sample_id, *raw) in enumerate(people.execute(ALL_ROWS)):
        ids.append(sample_id)
        byte, bit = divmod(pos, 8)
        mask = 1 << bit
        row = []
        for locus, value in zip(LOCI, raw):
            if not isinstance(value, str):
                raise ValueError(f"人员 {sample_id} 的 {locus} 缺少完整双拷贝分型。")
            try:
                pair = canonical(value)
            except ValueError as exc:
                raise ValueError(f"人员 {sample_id} 的 {locus} 无效：{exc}") from exc
            row.append(pair)
            table = bitmaps[locus]
            if pair not in table:
                table[pair] = bytearray(width)
            table[pair][byte] |= mask
            counts[locus][pair] += 1
        batch.append((signature(row), sample_id))
        if len(batch) == 10000:
            idx.executemany("INSERT INTO full_keys VALUES (?,?)", batch)
            batch.clear()
        if progress and (pos + 1) % 200000 == 0:
            print(f"已处理 {pos + 1:,} / {total:,} 条分型", flush=True)
    if batch:
        idx.executemany("INSERT INTO full_keys VALUES (?,?)", batch)
    if len(ids) != total:
        raise ValueError("扫描人数和数据库人数不一致。")
    idx.execute("INSERT INTO ordinal_ids VALUES (?)", (id_bytes(ids),))
    for locus in LOCI:
        for pair, bits in bitmaps.pop(locus).items():
            idx.execute("INSERT INTO postings VALUES (?,?,?,?)",
                        (locus, pair, counts[locus][pair], bits))
    idx.execute("CREATE INDEX ix_full ON full_keys(digest)")
    copies = allele_counts(counts, total)
    check = check_source_counts(people, copies)
    save_frequencies(idx, copies, total)
    read_frequencies(idx, total)
    return check


def build(database=DATABASE, index=INDEX, progress=True):
    database, index = Path(database).resolve(), Path(index).resolve()
    if index == database:
        raise ValueError("索引和人员库不能使用同一文件。")
    index.parent.mkdir(parents=True, exist_ok=True)
    with readonly(database) as people, staged_file(index) as target:
        total = validate_source(people)
        digest = sha256(database)
        with closing(sqlite3.connect(target)) as idx:
            idx.execute("PRAGMA cache_size=-32768")
            idx.execute("PRAGMA synchronous=OFF")  # 仅临时文件，检查全部通过后再替换
            idx.execute("PRAGMA journal_mode=OFF")
            check = fill_index(people, idx, total, progress)
            meta = {
                "index_version": INDEX_VERSION,
                "panel_version": PANEL_VERSION,
                "loci": json.dumps(LOCI),
                "database_sha256": digest,
                "frequency_version": "copies-2N-v1/" + digest,
                "source_frequency_check": check,
                "N": str(total),
            }
            idx.executemany("INSERT INTO metadata VALUES (?,?)", meta.items())
            idx.commit()
            if idx.execute("PRAGMA quick_check").fetchall() != [("ok",)]:
                raise ValueError("临时索引未通过 SQLite 结构检查。")
        if sha256(database) != digest:
            raise ValueError("建库期间人员库发生变化，未替换旧索引。")
        target.replace(index)
    return meta


if __name__ == "__main__":
    try:
        start = time.perf_counter()
        metadata = build()
        print(f"索引和频率构建完成，共 {int(metadata['N']):,} 人，耗时 "
              f"{time.perf_counter() - start:.2f} 秒。")
        print(f"源频率拷贝数核对 {metadata['source_frequency_check']}")
    except (ValueError, OSError, sqlite3.Error) as error:
        raise SystemExit(f"构建失败。{error}") from error
