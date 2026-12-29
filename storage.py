"""只读连接、人员库快照、索引格式及版本核对。"""
from __future__ import annotations

import hashlib
import json
import os
import sqlite3
import tempfile
from array import array
from contextlib import contextmanager, closing
from pathlib import Path
import sys

from inputs import LOCI

INDEX_VERSION = "STR17-bitmap-blake2b-v1"
PANEL_VERSION = "AUTO17-v1"
ALL_FIELDS = ", ".join(f'"{name}"' for name in LOCI)
ALL_ROWS = f"SELECT sample_id, {ALL_FIELDS} FROM profiles ORDER BY sample_id"


@contextmanager
def staged_file(destination):
    """在目标目录直接创建临时文件，避免跨目录移动时带入临时目录的私有权限。"""
    destination = Path(destination)
    fd, name = tempfile.mkstemp(dir=destination.parent, prefix=f".{destination.name}.",
                                suffix=".tmp")
    os.close(fd)
    temp = Path(name)
    try:
        yield temp
    finally:
        temp.unlink(missing_ok=True)


@contextmanager
def readonly(path):
    path = Path(path).resolve()
    if not path.is_file():
        raise ValueError(f"找不到数据文件 {path}。若缺少索引，请运行 python build_index.py。")
    if Path(str(path) + "-wal").exists():
        raise ValueError(f"{path.name} 存在 WAL 文件。请先在原库完成检查点并关闭写入连接。")
    try:
        with path.open("rb"):
            pass
    except PermissionError as exc:
        raise PermissionError(f"当前账户没有读取权限或文件被独占：{path}。{exc}") from exc
    try:
        db = sqlite3.connect(path.as_uri() + "?mode=ro", uri=True)
    except sqlite3.Error as exc:
        raise sqlite3.OperationalError(f"无法以只读方式打开 {path}。{exc}") from exc
    with closing(db) as con:
        try:
            con.execute("PRAGMA query_only=ON")
            con.execute("BEGIN")
            con.execute("SELECT count(*) FROM sqlite_master").fetchone()
        except sqlite3.Error as exc:
            raise sqlite3.OperationalError(f"无法读取数据库结构 {path}。{exc}") from exc
        yield con


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def signature(genotypes):
    # 散列仅用于缩小候选范围，所有命中都要复核原始分型。
    key = PANEL_VERSION + ":" + ",".join(genotypes)
    return hashlib.blake2b(key.encode("ascii"), digest_size=16).digest()


def id_bytes(ids):
    if sys.byteorder == "big":
        ids = array("q", ids)
        ids.byteswap()
    return ids.tobytes()


def decode_ids(blob):
    ids = array("q")
    ids.frombytes(blob)
    if sys.byteorder == "big":
        ids.byteswap()
    return ids


def validate_source(con):
    columns = con.execute("PRAGMA table_info(profiles)").fetchall()
    if {x[1] for x in columns} != {"sample_id", *LOCI}:
        raise ValueError("人员库必须含 sample_id 和指定的 17 个常染色体位点。")
    if [(x[1], x[2].upper()) for x in columns if x[5]] != [("sample_id", "INTEGER")]:
        raise ValueError("请先按人员去重并将 sample_id 设为 INTEGER PRIMARY KEY。")
    n = con.execute("SELECT count(*) FROM profiles").fetchone()[0]
    if not n:
        raise ValueError("人员库为空。")
    return n


@contextmanager
def snapshot(database, index):
    with readonly(database) as people, readonly(index) as idx:
        meta = dict(idx.execute("SELECT name, value FROM metadata"))
        if (meta.get("index_version") != INDEX_VERSION
                or meta.get("panel_version") != PANEL_VERSION
                or json.loads(meta["loci"]) != list(LOCI)):
            raise ValueError("索引版本不匹配，请运行 python build_index.py。")
        if sha256(database) != meta["database_sha256"]:
            raise ValueError("人员库已发生变化，请运行 python build_index.py 重建索引和频率。")
        yield people, idx, meta
