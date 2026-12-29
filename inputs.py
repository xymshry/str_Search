"""单条 STR 查询、面板配置和无损分型规范化。"""
from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass
from decimal import Decimal
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATABASE = ROOT / "data" / "profiles.sqlite"
INDEX = ROOT / "data" / "index.sqlite"
CONFIG = ROOT / "config.json"
QUERY = ROOT / "query.json"
RESULTS = ROOT / "results"
LOCI = (
    "TPOX", "D2S1338", "D3S1358", "FGA", "D5S818", "CSF1PO", "D6S1043",
    "D7S820", "D8S1179", "TH01", "vWA", "D12S391", "D13S317", "D16S539",
    "D18S51", "D19S433", "PentaD",
)


def unique_object(pairs):
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError(f"JSON 中的字段重复，无法确定唯一取值：{key}")
        obj[key] = value
    return obj


def load_object(path):
    # 用 Decimal 读取 JSON 小数，避免微变异标签经二进制浮点数转换。
    value = json.loads(Path(path).read_text(encoding="utf-8-sig"),
                       object_pairs_hook=unique_object, parse_float=Decimal)
    if not isinstance(value, dict):
        raise ValueError(f"{path} 只接受一个 JSON 对象。查询文件每次只能含一个样本。")
    return value


def allele(value):
    if type(value) not in (int, str, Decimal):
        raise ValueError("等位基因应为数字或数字字符串")
    label = str(value).strip()
    match = re.fullmatch(r"([0-9]{1,4})(?:\.([0-9]))?", label)
    if not match:
        raise ValueError(f"等位基因 {label!r} 格式错误，示例为 9、9.0、9.3")
    return int(match[1]), int(match[2] or 0)


@lru_cache(maxsize=8192)
def canonical(text):
    parts = text.split("|")
    if len(parts) != 2:
        raise ValueError("需要两个等位基因，纯合子也必须写两次")
    a, b = sorted(allele(item) for item in parts)
    return f"{a[0]}.{a[1]}|{b[0]}.{b[1]}"


def genotype(value):
    if isinstance(value, list) and len(value) == 2:
        parts = [allele(x) for x in value]
        value = "|".join(f"{a}.{b}" for a, b in parts)
    if not isinstance(value, str):
        raise ValueError('请用 "8.0|10.0" 或 [8, 10]，整个位点缺失用 null')
    return canonical(value)


@dataclass(frozen=True)
class Query:
    panel: tuple[str, ...]
    max_missing: int
    alpha: float
    observed: dict[str, str]
    missing: tuple[str, ...]

    @property
    def eligible(self):
        return len(self.missing) <= self.max_missing

    @property
    def mode(self):
        if not self.eligible:
            return "INSUFFICIENT_QUERY"
        return "PARTIAL_EXACT_MATCH" if self.missing else "FULL_EXACT_MATCH"


def config_values(config):
    if set(config) != {"panel", "max_missing", "alpha"}:
        raise ValueError("配置文件需且仅需包含 panel、max_missing 和 alpha。")
    panel = config["panel"]
    if (not isinstance(panel, list) or not panel
            or any(name not in LOCI for name in panel) or len(set(panel)) != len(panel)):
        raise ValueError("panel 应为不重复的已知常染色体位点名称列表。")
    n = config["max_missing"]
    if type(n) is not int or not 0 <= n < len(panel):
        raise ValueError(f"max_missing 必须为 0 至 {len(panel)-1} 的整数。")
    alpha = config["alpha"]
    if (type(alpha) not in (Decimal, float, int)
            or not math.isfinite(float(alpha)) or not 0 < float(alpha) <= 1):
        raise ValueError("alpha 应满足 0 < alpha ≤ 1。")
    return tuple(panel), n, float(alpha)


def parse_query(raw, config):
    panel, n, alpha = config_values(config)
    if not isinstance(raw, dict):
        raise ValueError("仅接受一条查询样本。")
    extra = set(raw) - set(panel)
    if extra:
        raise ValueError("查询含面板外字段，请检查名称及面板：" + ", ".join(sorted(extra)))
    observed = {}
    missing = []
    for locus in panel:
        value = raw.get(locus)
        if value is None:
            missing.append(locus)
            continue
        try:
            observed[locus] = genotype(value)
        except ValueError as exc:
            raise ValueError(f"{locus} 分型无效：{exc}") from exc
    return Query(panel, n, alpha, observed, tuple(missing))


def add_options(parser):
    parser.add_argument("--query", type=Path, default=QUERY, help="单条分型 JSON")
    parser.add_argument("--config", type=Path, default=CONFIG, help="面板与阈值 JSON")
    parser.add_argument("--max-missing", type=int, help="本次允许的整个位点缺失数")
    parser.add_argument("--alpha", type=float, help="本次整库风险目标")


def read_query(args):
    config = load_object(args.config)
    for key in ("max_missing", "alpha"):
        if getattr(args, key) is not None:
            config[key] = getattr(args, key)
    return parse_query(load_object(args.query), config)
