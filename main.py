"""单条查询入口。例：python main.py --max-missing 2"""
from __future__ import annotations

import argparse
from pathlib import Path
import sqlite3

from inputs import RESULTS, add_options, read_query
from reporting import console_report, write_result
from search import search


def main():
    parser = argparse.ArgumentParser(description="在 17 位点常染色体合成库中精确检索一条查询。")
    add_options(parser)
    parser.add_argument("--output", type=Path, default=RESULTS, help="结果保存目录")
    args = parser.parse_args()
    try:
        for name in ("result.json", "steps.csv"):
            target = (args.output / name).resolve()
            if target in (args.query.resolve(), args.config.resolve()):
                raise ValueError("输出文件和输入文件重名，请另选输出目录。")
        query = read_query(args)
        result = search(query)
        write_result(result, args.output)
    except (ValueError, OSError, OverflowError, KeyError, sqlite3.Error) as exc:
        parser.exit(2, f"检索失败。{exc}\n请勿将已有输出当作本次结果。\n")
    console_report(result)
    print(f"结果目录  {args.output.resolve()}")
    return 3 if not query.eligible else 0


if __name__ == "__main__":
    raise SystemExit(main())
