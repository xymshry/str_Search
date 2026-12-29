"""随机抽取一条库内样本，仅用分型检索全库并核对抽样编号。"""
from __future__ import annotations

import argparse
import json
import random
import secrets
import sqlite3

from inputs import CONFIG, DATABASE, LOCI, RESULTS, config_values, load_object, parse_query
from reporting import console_report, write_result
from search import search
from storage import ALL_ROWS, readonly, staged_file, validate_source

OUTPUT = RESULTS / "random_test"


def draw_sample(people, seed):
    """按行号等概率抽样，人员编号有空缺时也能抽到一条有效记录。"""
    total = validate_source(people)
    offset = random.Random(seed).randrange(total)
    row = people.execute(ALL_ROWS + " LIMIT 1 OFFSET ?", (offset,)).fetchone()
    if row is None:
        raise ValueError("未能读取抽中的人员记录。")
    return row[0], dict(zip(LOCI, row[1:], strict=True))


def run_test(seed):
    config = load_object(CONFIG)
    panel, _, _ = config_values(config)
    with readonly(DATABASE) as people:
        sample_id, profile = draw_sample(people, seed)
        query = parse_query({name: profile[name] for name in panel}, config)
        if query.missing:
            raise ValueError(f"抽中样本 {sample_id} 的库内分型不完整。")
        # 检索只使用分型。编号仅用于检索后的核对，允许同谱命中多人。
        result = search(query)
    result["random_test"] = {
        "seed": seed,
        "sample_id": sample_id,
        "sample_found": sample_id in result["sample_ids"],
    }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, help="指定随机种子，便于复现同一次抽样")
    args = parser.parse_args()
    seed = args.seed if args.seed is not None else secrets.randbits(53)
    try:
        result = run_test(seed)
        write_result(result, OUTPUT)
        # 单独保留可交给 main.py 或 verify.py 的查询，不改动原来的 query.json。
        target = OUTPUT / "query.json"
        with staged_file(target) as tmp:
            tmp.write_text(json.dumps(result["query"]["observed"], indent=2) + "\n",
                           encoding="utf-8")
            tmp.replace(target)
    except (ValueError, OSError, OverflowError, KeyError, sqlite3.Error) as exc:
        parser.exit(2, f"随机测试失败。{exc}\n请勿将上次输出当作本次结果。\n")

    check = result["random_test"]
    print(f"抽中样本编号  {check['sample_id']}    随机种子  {seed}")
    console_report(result)
    print(f"测试结果目录  {OUTPUT}")
    if not check["sample_found"]:
        print("核对失败，命中列表缺少抽中的样本。")
        return 1
    if result["statistics"]["status"] != "OK":
        print("已找回抽中样本，但统计计算未完成。")
        return 1
    print("核对通过，命中列表包含抽中的样本，统计计算已完成。")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
