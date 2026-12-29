#!/usr/bin/env python3
"""Generate a reproducible random STR profile database from STRDistribution.txt."""
from __future__ import annotations

import argparse
import json
import math
import sqlite3
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np


def parse_distribution(path: Path, autosomal_only: bool = False):
    loci = []
    for line_no, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        line = raw.strip()
        if not line:
            continue
        parts = line.split("\t")
        locus = parts[0].strip()
        if autosomal_only and (locus.startswith("DYS") or locus == "YGATAH4"):
            continue
        entries = []
        for item in parts[1:]:
            label, value = item.split(":", 1)
            label = label.strip()
            entries.append((label, float(label), float(value)))
        # Keep deterministic numeric order. The original text order is retained in metadata.
        entries.sort(key=lambda x: (x[1], x[0]))
        labels = [e[0] for e in entries]
        numeric = [e[1] for e in entries]
        raw_freq = np.array([e[2] for e in entries], dtype=np.float64)
        total = float(raw_freq.sum())
        if total <= 0:
            raise ValueError(f"Non-positive frequency sum at line {line_no}: {locus}")
        norm_freq = raw_freq / total
        # DYS and YGATAH4 are treated as haploid Y-STR loci.
        ploidy = 1 if (locus.startswith("DYS") or locus == "YGATAH4") else 2
        loci.append({
            "name": locus,
            "labels": labels,
            "numeric": numeric,
            "raw_freq": raw_freq,
            "norm_freq": norm_freq,
            "source_sum": total,
            "ploidy": ploidy,
        })
    return loci


def quote_ident(name: str) -> str:
    return '"' + name.replace('"', '""') + '"'


def canonical_genotype(labels: List[str], choices: np.ndarray) -> List[str]:
    # labels are already in numeric order, and choices are sorted by code.
    label_arr = np.asarray(labels, dtype=object)
    mapped = label_arr[choices]
    return [f"{a}|{b}" for a, b in mapped.tolist()]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--distribution", required=True)
    ap.add_argument("--output-db", required=True)
    ap.add_argument("--output-report", required=True)
    ap.add_argument("--sample-count", type=int, default=1_000_000)
    ap.add_argument("--seed", type=int, default=20261215)
    ap.add_argument("--batch-size", type=int, default=20_000)
    ap.add_argument("--autosomal-only", action="store_true", help="Keep only the 17 non-DYS autosomal loci")
    args = ap.parse_args()

    distribution = Path(args.distribution)
    output_db = Path(args.output_db)
    output_report = Path(args.output_report)
    output_db.parent.mkdir(parents=True, exist_ok=True)
    output_report.parent.mkdir(parents=True, exist_ok=True)

    loci = parse_distribution(distribution, autosomal_only=args.autosomal_only)
    N = args.sample_count
    rng = np.random.default_rng(args.seed)

    if output_db.exists():
        output_db.unlink()

    conn = sqlite3.connect(output_db)
    try:
        conn.execute("PRAGMA journal_mode=OFF")
        conn.execute("PRAGMA synchronous=OFF")
        conn.execute("PRAGMA temp_store=MEMORY")
        conn.execute("PRAGMA cache_size=-262144")

        profile_columns = ["sample_id INTEGER PRIMARY KEY"]
        for locus in loci:
            if locus["ploidy"] == 2:
                profile_columns.append(f"{quote_ident(locus['name'])} TEXT NOT NULL")
            else:
                profile_columns.append(f"{quote_ident(locus['name'])} TEXT NOT NULL")
        conn.execute("CREATE TABLE profiles (" + ", ".join(profile_columns) + ")")

        conn.execute("""
            CREATE TABLE generation_metadata (
                key TEXT PRIMARY KEY,
                value TEXT NOT NULL
            )
        """)
        conn.execute("""
            CREATE TABLE locus_info (
                locus TEXT PRIMARY KEY,
                ploidy INTEGER NOT NULL,
                source_frequency_sum REAL NOT NULL,
                normalized INTEGER NOT NULL,
                allele_count INTEGER NOT NULL
            )
        """)
        conn.execute("""
            CREATE TABLE allele_frequency (
                locus TEXT NOT NULL,
                allele TEXT NOT NULL,
                expected_raw_frequency REAL NOT NULL,
                expected_frequency REAL NOT NULL,
                observed_copy_count INTEGER NOT NULL,
                observed_frequency REAL NOT NULL,
                absolute_error REAL NOT NULL,
                PRIMARY KEY (locus, allele)
            )
        """)

        metadata = {
            "source_distribution": str(distribution),
            "sample_count": str(N),
            "random_seed": str(args.seed),
            "batch_size": str(args.batch_size),
            "generation_method": "Two independent allele draws per sample at each retained locus under HWE-compatible sampling. Loci independent across loci.",
            "ploidy_rule": "All retained loci are diploid autosomal loci." if args.autosomal_only else "DYS* and YGATAH4 are haploid Y-STR loci. Other loci are treated as diploid autosomal loci.",
            "frequency_normalization": "Each locus was normalized by its text frequency sum because rounded source frequencies may sum slightly above or below 1.",
            "genotype_encoding": "Autosomal genotype stored as canonical numeric-order allele1|allele2. Y-STR stored as one allele label.",
        }
        conn.executemany("INSERT INTO generation_metadata(key,value) VALUES (?,?)", metadata.items())
        conn.executemany(
            "INSERT INTO locus_info(locus,ploidy,source_frequency_sum,normalized,allele_count) VALUES (?,?,?,?,?)",
            [(x["name"], x["ploidy"], x["source_sum"], int(abs(x["source_sum"] - 1.0) > 1e-12), len(x["labels"])) for x in loci],
        )

        observed_counts: Dict[str, np.ndarray] = {
            x["name"]: np.zeros(len(x["labels"]), dtype=np.int64) for x in loci
        }
        insert_sql = "INSERT INTO profiles VALUES (" + ",".join(["?"] * (1 + len(loci))) + ")"

        for start in range(0, N, args.batch_size):
            size = min(args.batch_size, N - start)
            columns: List[List[str]] = []
            for locus in loci:
                choices = rng.choice(
                    len(locus["labels"]),
                    size=(size, locus["ploidy"]),
                    p=locus["norm_freq"],
                )
                if locus["ploidy"] == 2:
                    choices.sort(axis=1)
                    observed_counts[locus["name"]] += np.bincount(
                        choices.reshape(-1), minlength=len(locus["labels"])
                    )
                    columns.append(canonical_genotype(locus["labels"], choices))
                else:
                    observed_counts[locus["name"]] += np.bincount(
                        choices[:, 0], minlength=len(locus["labels"])
                    )
                    label_arr = np.asarray(locus["labels"], dtype=object)
                    columns.append(label_arr[choices[:, 0]].tolist())

            rows = zip(range(start + 1, start + size + 1), *columns)
            conn.executemany(insert_sql, rows)
            if (start // args.batch_size) % 10 == 0:
                conn.commit()

        # Store empirical frequency checks.
        freq_rows = []
        for locus in loci:
            counts = observed_counts[locus["name"]]
            denom = N * locus["ploidy"]
            observed = counts / denom
            for label, raw_f, expected_f, count, obs_f in zip(
                locus["labels"], locus["raw_freq"], locus["norm_freq"], counts, observed
            ):
                freq_rows.append((
                    locus["name"], label, float(raw_f), float(expected_f), int(count),
                    float(obs_f), float(abs(obs_f - expected_f))
                ))
        conn.executemany(
            "INSERT INTO allele_frequency VALUES (?,?,?,?,?,?,?)",
            freq_rows,
        )
        conn.commit()
        conn.execute("VACUUM")
        conn.commit()

        report = {
            "source_distribution": str(distribution),
            "output_database": str(output_db),
            "sample_count": N,
            "random_seed": args.seed,
            "locus_count": len(loci),
            "autosomal_locus_count": sum(x["ploidy"] == 2 for x in loci),
            "y_str_locus_count": sum(x["ploidy"] == 1 for x in loci),
            "normalization_applied_loci": [x["name"] for x in loci if abs(x["source_sum"] - 1.0) > 1e-12],
            "loci": {},
        }
        for locus in loci:
            counts = observed_counts[locus["name"]]
            denom = N * locus["ploidy"]
            observed = counts / denom
            errors = np.abs(observed - locus["norm_freq"])
            report["loci"][locus["name"]] = {
                "ploidy": locus["ploidy"],
                "allele_count": len(locus["labels"]),
                "source_frequency_sum": locus["source_sum"],
                "normalized_frequency_sum": float(locus["norm_freq"].sum()),
                "observed_copy_total": int(counts.sum()),
                "expected_copy_total": int(denom),
                "max_absolute_frequency_error": float(errors.max()),
                "mean_absolute_frequency_error": float(errors.mean()),
            }
        output_report.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    finally:
        conn.close()


if __name__ == "__main__":
    main()
