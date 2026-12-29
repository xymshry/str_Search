"""落盘一份完整 JSON 和一张逐位点 CSV。每次只保留本次结果。"""
from __future__ import annotations

import csv
import json
from pathlib import Path

from storage import staged_file

STATES = {
    "FULL_EXACT_MATCH": "完整面板精确命中",
    "PARTIAL_EXACT_MATCH": "已提供位点全部命中",
    "NO_MATCH": "无匹配",
    "INSUFFICIENT_QUERY": "缺失超过阈值，未执行检索",
}
COLUMNS = ("locus", "genotype", "p_a", "p_b", "f_i", "cumulative_RMP",
           "cumulative_log10_RMP", "remaining")


def write_result(result, directory):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    steps = directory / "steps.csv"
    report = directory / "result.json"
    with staged_file(steps) as csv_tmp, staged_file(report) as json_tmp:
        with csv_tmp.open("w", encoding="utf-8-sig", newline="") as file:
            writer = csv.writer(file)
            writer.writerow(["序号", "位点", "查询分型", "p(a)", "p(b)", "基因型概率",
                             "累计RMP", "累计log10RMP", "实际剩余人数"])
            for i, row in enumerate(result["steps"], 1):
                writer.writerow([i] + [row[name] for name in COLUMNS])
        json_tmp.write_text(
            json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
            encoding="utf-8")
        csv_tmp.replace(steps)
        json_tmp.replace(report)


def console_report(result):
    q = result["query"]
    print(f"面板 {q['L']} 个位点，提供 {q['k']} 个，缺失 {q['m']} 个，允许缺失 {q['max_missing']} 个。")
    if q["missing"]:
        print("缺失位点  " + "、".join(q["missing"]))
    print(STATES[result["status"]])
    h = result["H"]
    if h is None:
        return
    print(f"检索人数 M = {result['M']:,}    命中人数 H = {h:,}")
    if h:
        print("命中编号  " + ", ".join(map(str, result["sample_ids"][:20]))
              + ("  … 其余编号见 result.json" if h > 20 else ""))
    if h > 1:
        print("现有位点无法区分这些候选，所有命中者的 LR 相同。")
    stats = result["statistics"]
    if stats["status"] == "UNKNOWN_ALLELE":
        print("以下等位基因未收录，统计量不可计算。")
        for item in stats["unknown_alleles"]:
            print(" ", item["locus"], item["allele"])
        return
    print(f"RMP = {stats['RMP']:.8g}    log10 RMP = {stats['log10_RMP']:.8f}")
    if h:
        print(f"每位命中者 LR = {stats['LR_per_hit']:.8g}    "
              f"log10 LR = {stats['log10_LR_per_hit']:.8f}")
    print(f"预期偶然匹配人数 = {stats['lambda']:.8g}    P_any = {stats['P_any']:.8g}")
    risk_text = "达到" if stats["risk_status"] == "PASS" else "未达到"
    print(f"{risk_text}技术风险目标（α = {stats['alpha']:.6g}）。命中状态独立保留。")
    print("以上为合成数据的模型估计。LR 不能直接解释为身份概率。")
