"""根据人员库的基因型计数重算拷贝数，保留原始整数作为核验依据。"""
from collections import Counter
import math
from inputs import LOCI


def allele_counts(genotype_counts, total):
    result = {}
    for locus in LOCI:
        counts = Counter()
        for pair, n in genotype_counts[locus].items():
            a, b = pair.split("|")
            counts[a] += n
            counts[b] += n
        if sum(counts.values()) != 2 * total:
            raise ValueError(f"{locus} 的总拷贝数不等于 2N。")
        result[locus] = counts
    return result


def check_source_counts(people, counts):
    """如原数据库提供抽样后的实测拷贝数，逐项交叉检查。"""
    if not people.execute("SELECT 1 FROM sqlite_master WHERE type='table' "
                          "AND name='allele_frequency'").fetchone():
        return "NOT_PROVIDED"
    stored = {(locus, label): n for locus, label, n in people.execute(
        "SELECT locus, allele, observed_copy_count FROM allele_frequency")}
    actual = {(locus, label): n for locus, counter in counts.items()
              for label, n in counter.items()}
    for key in stored.keys() | actual.keys():
        if stored.get(key, 0) != actual.get(key, 0):
            raise ValueError(f"人员库和源频率表的实测拷贝数不一致：{key}。请核对数据版本。")
    return "PASSED"


def save_frequencies(idx, counts, total):
    idx.execute("""CREATE TABLE frequency(
        locus TEXT, allele TEXT, copies INTEGER, n_individuals INTEGER, p REAL,
        PRIMARY KEY(locus, allele)) WITHOUT ROWID""")
    idx.executemany("INSERT INTO frequency VALUES (?,?,?,?,?)", (
        (locus, label, n, total, n / (2 * total))
        for locus, counter in counts.items() for label, n in counter.items()))


def read_frequencies(idx, total):
    freq = {name: {} for name in LOCI}
    copies = Counter()
    for locus, allele, count, n, p in idx.execute("SELECT * FROM frequency"):
        if n != total or count <= 0 or p != count / (2 * total):
            raise ValueError(f"{locus} 频率与拷贝数不一致，请重建索引。")
        freq[locus][allele] = p
        copies[locus] += count
    for locus, dist in freq.items():
        if copies[locus] != 2 * total or abs(math.fsum(dist.values()) - 1) > 1e-12:
            raise ValueError(f"{locus} 的拷贝总数或频率和有误。")
    return freq
