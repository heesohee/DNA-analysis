"""유전자 변이의 동시 발생(co-occurrence)과 상호 배타성(mutual exclusivity) 검정."""

from __future__ import annotations

from collections.abc import Sequence
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, fisher_exact


def mutation_matrix(
    calls: pd.DataFrame, samples: Sequence[str] | None = None, min_samples: int = 1
) -> pd.DataFrame:
    """유전자 x 샘플 0/1 행렬. ``min_samples`` 개 미만 샘플에서만 변이가 있는 유전자는 뺀다."""
    samples = list(samples) if samples is not None else sorted(calls["Sample"].unique())
    d = calls.dropna(subset=["Gene"]).drop_duplicates(["Gene", "Sample"])
    m = (
        pd.crosstab(d["Gene"], d["Sample"])
        .reindex(columns=samples, fill_value=0)
        .clip(upper=1)
        .astype(int)
    )
    m = m[m.sum(axis=1) >= min_samples]
    return m.loc[m.sum(axis=1).sort_values(ascending=False, kind="stable").index]


def pairwise_cooccurrence(matrix: pd.DataFrame) -> pd.DataFrame:
    """모든 유전자 쌍에 Fisher 정확 검정(양측)을 하고 Benjamini-Hochberg q값을 붙인다.

    log2_OR는 0칸 문제를 피하려고 각 칸에 0.5를 더해(Haldane 보정) 계산한다.
    양수면 함께 나타나는 경향(co-occurrence), 음수면 서로 피하는 경향(exclusivity).
    """
    cols = ["gene_a", "gene_b", "both", "a_only", "b_only", "neither", "log2_OR", "p", "q", "tendency"]
    rows = []
    for a, b in combinations(matrix.index, 2):
        x, y = matrix.loc[a].to_numpy(bool), matrix.loc[b].to_numpy(bool)
        table = np.array([[np.sum(x & y), np.sum(x & ~y)], [np.sum(~x & y), np.sum(~x & ~y)]])
        _, p = fisher_exact(table)
        (n11, n10), (n01, n00) = table + 0.5
        log2_or = float(np.log2((n11 * n00) / (n10 * n01)))
        rows.append({
            "gene_a": a, "gene_b": b,
            "both": int(table[0, 0]), "a_only": int(table[0, 1]),
            "b_only": int(table[1, 0]), "neither": int(table[1, 1]),
            "log2_OR": round(log2_or, 3), "p": float(p),
            "tendency": "co-occurrence" if log2_or > 0 else "exclusivity",
        })
    out = pd.DataFrame(rows, columns=cols)
    if not out.empty:
        out["q"] = false_discovery_control(out["p"].to_numpy(), method="bh")
    return out.sort_values("p", kind="stable").reset_index(drop=True)
