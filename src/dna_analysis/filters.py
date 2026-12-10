"""변이 필터링과 샘플별 변이 수 요약."""

from __future__ import annotations

import pandas as pd

from .config import FilterConfig


def filter_calls(calls: pd.DataFrame, config: FilterConfig = FilterConfig()) -> pd.DataFrame:
    """샘플 단위 표(``VariantTables.calls``)에 필터를 적용한다.

    결과에는 ``is_hotspot`` 컬럼이 붙는다. 기준은 :class:`FilterConfig` 참고.
    """
    gene = calls["Gene"].astype("string").str.strip().str.upper()
    is_hotspot = gene.isin({g.upper() for g in config.hotspot_genes}).fillna(False)

    quality = (calls["DP"].fillna(0) >= config.min_dp) & (calls["GQ"].fillna(0) >= config.min_gq)
    if config.require_pass:
        quality &= calls["FILTER"] == "PASS"

    called = calls["GT"].isin(config.genotypes)

    consequence = calls["Consequence"].astype("string")
    functional = pd.Series(True, index=calls.index)
    for term in config.exclude_consequences:
        functional &= ~consequence.str.contains(term, regex=False).fillna(False)

    vaf_ok = calls["VAF"].fillna(0) >= config.min_vaf

    rare = pd.Series(True, index=calls.index)
    if config.max_af is not None:
        rare = ~(calls["AF"] > config.max_af).fillna(False)  # AF가 없으면 희귀로 본다

    clin = calls["CLIN_SIG"].astype("string").str.strip().isin(config.clin_sig).fillna(False)
    if config.rescue_hotspots:
        clin |= is_hotspot

    mask = quality & called & functional & vaf_ok & rare & clin
    return calls.loc[mask].assign(is_hotspot=is_hotspot[mask]).reset_index(drop=True)


def variant_burden(raw: pd.DataFrame, filtered: pd.DataFrame) -> pd.DataFrame:
    """샘플별로 보유 변이 수(0/0·./. 제외)와 필터 후 남은 변이 수를 비교한다."""
    carried = raw[~raw["GT"].isin(["0/0", "./."])]
    samples = pd.Index(sorted(raw["Sample"].unique()), name="Sample")
    out = pd.DataFrame({
        "carried": carried.groupby("Sample")["ID"].nunique(),
        "filtered": filtered.groupby("Sample")["ID"].nunique(),
    }).reindex(samples).fillna(0).astype(int)
    out["kept_ratio"] = (out["filtered"] / out["carried"].where(out["carried"] > 0)).round(3)
    return out.reset_index()
