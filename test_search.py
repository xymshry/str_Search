"""小库和文档算例回归测试，不改动随附的百万库与查询文件。"""
from __future__ import annotations

import itertools
import math
from pathlib import Path
import sqlite3
import tempfile
import unittest
from contextlib import closing

from build_index import build
from evaluation import evaluate, search_risk
from inputs import LOCI, genotype, load_object, parse_query
from search import search
from verify import verify


def config(panel=LOCI, n=2, alpha=1e-5):
    return {"panel": list(panel), "max_missing": n, "alpha": alpha}


class InputTests(unittest.TestCase):
    def test_labels_and_homozygote(self):
        self.assertEqual(genotype(["15.2", 9]), "9.0|15.2")
        self.assertEqual(genotype("9.0|9"), "9.0|9.0")
        self.assertNotEqual(genotype("9.3|10"), genotype("9|10"))

    def test_invalid_is_never_missing(self):
        for bad in ("", "9", "9|", [9], [9, None], "8|9|10", False, "9.33|10"):
            with self.subTest(value=bad), self.assertRaises(ValueError):
                parse_query({"TPOX": bad}, config())
        with self.assertRaises(ValueError):
            parse_query({"TPOx": "8|9"}, config())

    def test_one_record_and_unique_keys(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "query.json"
            for invalid in ('[{"TPOX":"8|9"}]', '[{},{}]', '{"TPOX":"8|9","TPOX":null}'):
                path.write_text(invalid, encoding="utf-8")
                with self.assertRaises(ValueError):
                    load_object(path)
            path.write_text('{"D19S433":[15.2,14]}', encoding="utf-8")
            self.assertEqual(parse_query(load_object(path), config()).observed,
                             {"D19S433": "14.0|15.2"})

    def test_invalid_config(self):
        for bad in (config(n=17), config(n=-1), config(n=True), config(alpha=0),
                    config(alpha=1.1), config(panel=()), config(panel=("TPOX", "TPOX"))):
            with self.assertRaises(ValueError):
                parse_query({}, bad)


class DocumentTests(unittest.TestCase):
    def test_fifteen_loci_table_1_to_5(self):
        # 《STR十五位点数据库匹配计算示例》表 1，全部频率仅作算例。
        rows = [
            (13, 15, .10, .15), (8, 12, .20, .10), (15, 16, .25, .20),
            (9, 9, .20, .20), (11, 12, .15, .20), (14, 16, .10, .10),
            (10, 11, .20, .15), (12, 12, .10, .10), (8, 10, .20, .25),
            (16, 18, .10, .15), (17, 19, .10, .10), (21, 23, .15, .10),
            (11, 13, .20, .15), (29, 30, .10, .20), (14, 15, .10, .10),
        ]
        q, freq = {}, {}
        for i, (a, b, pa, pb) in enumerate(rows, 1):
            q[f"L{i}"] = genotype([a, b])
            freq[f"L{i}"] = {f"{a}.0": pa, f"{b}.0": pb}
        cumulative = [3e-2, 1.2e-3, 1.2e-4, 4.8e-6, 2.88e-7, 5.76e-9, 3.456e-10,
                      3.456e-12, 3.456e-13, 1.0368e-14, 2.0736e-16, 6.2208e-18,
                      3.73248e-19, 1.492992e-20, 2.985984e-22]
        stats, steps = evaluate(q, freq, 1_000_000, 1, 1e-5)
        for step, target in zip(steps, cumulative, strict=True):
            self.assertTrue(math.isclose(step["cumulative_RMP"], target, rel_tol=1e-13))
        self.assertAlmostEqual(stats["log10_RMP"], -21.524913, places=6)
        self.assertTrue(math.isclose(stats["RMP"], 2.985984e-22, rel_tol=1e-13))
        self.assertTrue(math.isclose(stats["LR_per_hit"], 3.34898e21, rel_tol=1e-7))
        self.assertTrue(math.isclose(stats["P_any"], 2.985984e-16, rel_tol=1e-13))
        self.assertEqual(stats["log10_LR_per_hit"], -stats["log10_RMP"])
        self.assertEqual(stats["risk_status"], "PASS")
        smaller, _ = evaluate(q, freq, 100, 1, 1e-5)
        self.assertEqual(smaller["RMP"], stats["RMP"])
        self.assertLess(smaller["P_any"], stats["P_any"])
        del q["L14"], q["L15"]
        partial, _ = evaluate(q, freq, 1_000_000, 1, 1e-5)
        self.assertTrue(math.isclose(partial["RMP"], 3.73248e-19, rel_tol=1e-13))

    def test_probability_extremes_and_boundary(self):
        self.assertEqual(search_risk(1, 3, .01)["P_any"], 1)
        self.assertEqual(search_risk(.125, 2, .25)["risk_status"], "PASS")
        self.assertEqual(search_risk(.75, 4, .01)["union_upper_bound"], 1)
        self.assertAlmostEqual(search_risk(1e-5, 1_000_000, .01)["P_any"], .9999546, places=7)


class DatabaseTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.db = Path(tmp.name) / "people.sqlite"
        self.idx = Path(tmp.name) / "index.sqlite"
        # 17 位点的小型对照库，含不连续编号、顺序交换、多人同谱。
        self.raw = dict.fromkeys(LOCI, "10|8")
        self.raw["D19S433"] = "15.2|15.2"
        self.records = {
            2: self.raw,
            19: {**self.raw, "TPOX": "8|10"},
            33: {**self.raw, "TPOX": "11|11"},
            50: {**self.raw, "FGA": "7|8"},
            60: {**self.raw, "PentaD": "9|12"},
            77: {**self.raw, "D2S1338": "9|12"},
            80: {**self.raw, "D5S818": "7|12"},
            81: {**self.raw, "TH01": "6|7"},
            120: {**self.raw, "D3S1358": "11|11"},
        }
        with closing(sqlite3.connect(self.db)) as con:
            con.execute("CREATE TABLE profiles(sample_id INTEGER PRIMARY KEY,"
                        + ",".join(f'"{x}" TEXT' for x in LOCI) + ")")
            con.executemany("INSERT INTO profiles VALUES (" + ",".join(["?"] * 18) + ")",
                            [(k, *v.values()) for k, v in self.records.items()])
            con.commit()
        build(self.db, self.idx, progress=False)

    def run_sample(self, raw, cfg=None):
        return search(parse_query(raw, cfg or config()), self.db, self.idx)

    def test_multiple_and_single(self):
        full = self.run_sample(self.raw)
        self.assertEqual(full["sample_ids"], [2, 19])
        self.assertEqual(full["H"], 2)
        self.assertEqual(full["status"], "FULL_EXACT_MATCH")
        self.assertEqual(full["steps"][0]["p_a"], 8 / 18)
        self.assertEqual(full["steps"][-2]["p_a"], 1)
        self.assertEqual(self.run_sample(self.records[33])["sample_ids"], [33])
        self.assertIn("复核通过", verify(parse_query(self.raw, config()), self.db, self.idx))

    def test_all_up_to_two_missing(self):
        for k in (0, 1, 2):
            for omitted in itertools.combinations(LOCI, k):
                partial = {x: v for x, v in self.raw.items() if x not in omitted}
                expected = [i for i, record in self.records.items()
                            if all(genotype(record[x]) == genotype(v) for x, v in partial.items())]
                with self.subTest(omitted=omitted):
                    self.assertEqual(self.run_sample(partial)["sample_ids"], expected)

    def test_15_panel_13_present_vs_13_equal(self):
        panel = LOCI[:15]
        q = {locus: self.raw[locus] for locus in panel}
        partial = {**q, "TPOX": None}
        del partial["FGA"]
        r = self.run_sample(partial, config(panel))
        self.assertEqual(r["query"]["k"], 13)
        self.assertEqual(r["status"], "PARTIAL_EXACT_MATCH")
        self.assertEqual(r["sample_ids"], [2, 19, 33, 50, 60])
        # 两个替换基因型分别在库中出现，但没有同一条记录同时满足二者。
        conflict = {**q, "TPOX": "11|11", "FGA": "7|8"}
        self.assertEqual(self.run_sample(conflict, config(panel))["status"], "NO_MATCH")
        mixed = {**q, "FGA": None, "TPOX": "8|11"}
        self.assertEqual(self.run_sample(mixed, config(panel))["H"], 0)

    def test_over_limit_and_zero_tolerance(self):
        for n in (0, 2):
            q = {**self.raw, **dict.fromkeys(LOCI[:n+1], None)}
            result = self.run_sample(q, config(n=n))
            self.assertEqual(result["status"], "INSUFFICIENT_QUERY")
            self.assertIsNone(result["H"])
            self.assertEqual(result["steps"], [])

    def test_unobserved_pair_vs_unknown_allele(self):
        pair = self.run_sample({**self.raw, "TPOX": "8|11"})
        self.assertEqual(pair["H"], 0)
        self.assertGreater(pair["statistics"]["RMP"], 0)
        self.assertIsNone(pair["statistics"]["LR_per_hit"])
        unknown = self.run_sample({**self.raw, "TPOX": "8|99"})
        self.assertEqual(unknown["H"], 0)
        self.assertEqual(unknown["statistics"]["status"], "UNKNOWN_ALLELE")
        self.assertIsNone(unknown["statistics"]["RMP"])
        self.assertIsNone(unknown["statistics"]["P_any"])

    def test_failed_risk_target_retains_hits(self):
        result = self.run_sample(self.raw, config(alpha=1e-30))
        self.assertEqual(result["statistics"]["risk_status"], "ABOVE_TARGET")
        self.assertEqual(result["H"], 2)

    def test_stale_index(self):
        with closing(sqlite3.connect(self.db)) as con:
            con.execute("UPDATE profiles SET TPOX='9|9' WHERE sample_id=2")
            con.commit()
        with self.assertRaisesRegex(ValueError, "人员库已发生变化"):
            self.run_sample(self.raw)


if __name__ == "__main__":
    unittest.main(verbosity=2)
