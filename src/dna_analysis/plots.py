"""OncoPrint, VAF 분포, Lollipop 그림. 모두 matplotlib Figure를 돌려준다."""

from __future__ import annotations

from collections.abc import Sequence

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator

from .annotation import consequence_score, parse_hgvsp
from .config import HOTSPOT_GENES, PROTEIN_LENGTHS

_SCORE_LABELS = ["none", "low (synonymous/other)", "moderate (missense/inframe)", "high (LoF)"]
_SCORE_COLORS = ["#f2f2f2", "#fdd49e", "#fc8d59", "#b30000"]
_GT_LABELS = {"0/1": "Heterozygous", "1/1": "Homozygous"}


def oncoprint_matrix(
    calls: pd.DataFrame,
    genes: Sequence[str] = HOTSPOT_GENES,
    samples: Sequence[str] | None = None,
) -> pd.DataFrame:
    """유전자 x 샘플 행렬. 값은 그 칸에서 가장 높은 Consequence 점수(0~3)."""
    samples = list(samples) if samples is not None else sorted(calls["Sample"].unique())
    d = calls[calls["Gene"].isin(genes) & ~calls["GT"].isin(["0/0", "./."])]
    score = d["Consequence"].map(consequence_score)
    return (
        d.assign(Score=score)
        .pivot_table(index="Gene", columns="Sample", values="Score", aggfunc="max")
        .reindex(index=list(genes), columns=samples)
        .fillna(0)
        .astype(int)
    )


def plot_oncoprint(matrix: pd.DataFrame, title: str = "OncoPrint (filtered variants)") -> Figure:
    fig, ax = plt.subplots(figsize=(1.0 + 0.55 * matrix.shape[1], 0.6 + 0.5 * matrix.shape[0]))
    cmap = ListedColormap(_SCORE_COLORS)
    norm = BoundaryNorm(np.arange(-0.5, 4), cmap.N)
    sns.heatmap(
        matrix, ax=ax, cmap=cmap, norm=norm, linewidths=1.5, linecolor="white",
        cbar_kws={"ticks": range(4), "label": "Impact score"},
    )
    ax.collections[0].colorbar.set_ticklabels(_SCORE_LABELS)
    ax.set_title(title, loc="left")
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.tick_params(axis="y", rotation=0)
    fig.tight_layout()
    return fig


def plot_vaf(calls: pd.DataFrame, genes: Sequence[str] = HOTSPOT_GENES) -> Figure:
    """왼쪽: 샘플별 VAF, 오른쪽: 관심 유전자별 VAF. 이형(0.5)·동형(1.0) 접합을 색으로 구분."""
    d = calls[calls["GT"].isin(_GT_LABELS) & calls["VAF"].notna()]
    d = d.assign(Genotype=d["GT"].map(_GT_LABELS))
    palette = {"Heterozygous": "#4c72b0", "Homozygous": "#dd8452"}

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(12, 4.5), sharey=True, gridspec_kw={"width_ratios": [2, 1]}
    )
    sns.stripplot(
        data=d.sort_values("Sample"), x="Sample", y="VAF", hue="Genotype",
        palette=palette, alpha=0.7, jitter=0.2, ax=ax1,
    )
    sns.stripplot(
        data=d[d["Gene"].isin(genes)], x="Gene", y="VAF", hue="Genotype", order=list(genes),
        palette=palette, alpha=0.8, jitter=0.2, size=6, ax=ax2, legend=False,
    )
    for ax, title in ((ax1, "VAF by sample"), (ax2, "VAF by hotspot gene")):
        ax.axhline(0.5, ls="--", lw=0.8, color="grey")
        ax.set_ylim(-0.05, 1.05)
        ax.set_title(title, loc="left")
        ax.set_xlabel("")
    ax1.set_ylabel("Variant allele frequency")
    ax1.legend(title="", loc="lower right")
    fig.tight_layout()
    return fig


def lollipop_table(calls: pd.DataFrame, genes: Sequence[str] = HOTSPOT_GENES) -> pd.DataFrame:
    """유전자·아미노산 위치별 보유 샘플 수와 대표 라벨(예: V600E/V600K)."""
    d = calls[calls["Gene"].isin(genes) & ~calls["GT"].isin(["0/0", "./."])]
    changes = d["HGVSp"].map(parse_hgvsp)
    d = d.assign(
        AApos=[c.pos for c in changes],
        Change=[c.label for c in changes],
    ).dropna(subset=["AApos"])
    if d.empty:
        return pd.DataFrame(columns=["Gene", "AApos", "Carriers", "Label"])
    return (
        d.groupby(["Gene", "AApos"])
        .agg(Carriers=("Sample", "nunique"), Label=("Change", lambda s: "/".join(sorted(set(s)))))
        .reset_index()
        .astype({"AApos": int})
    )


def plot_lollipop(
    table: pd.DataFrame,
    genes: Sequence[str] = HOTSPOT_GENES,
    lengths: dict[str, int] = PROTEIN_LENGTHS,
) -> Figure:
    """유전자별 lollipop. 단백질 길이를 모르면 가장 뒤 변이 위치를 기준으로 그린다."""
    fig, axes = plt.subplots(len(genes), 1, figsize=(10, 1.9 * len(genes)), squeeze=False)
    ymax = table["Carriers"].max() if not table.empty else 1
    for ax, gene in zip(axes[:, 0], genes):
        d = table[table["Gene"] == gene].sort_values("AApos")
        length = lengths.get(gene) or int(d["AApos"].max() * 1.1 + 10 if not d.empty else 100)
        ax.set_title(f"{gene} ({length} aa)", loc="left", fontweight="bold")
        ax.spines[["top", "right"]].set_visible(False)
        ax.hlines(0, 0, length, color="#bbbbbb", lw=6)  # 단백질 막대
        ax.set_xlim(0, length * 1.02)
        ax.set_ylim(0, ymax + 2.5)
        ax.set_ylabel("# samples")
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
        if d.empty:
            ax.text(0.5, 0.5, "no variants after filtering", transform=ax.transAxes,
                    ha="center", va="center", color="grey")
            continue
        ax.vlines(d["AApos"], 0, d["Carriers"], color="#555555", lw=1.5)
        ax.scatter(d["AApos"], d["Carriers"], s=70, color="#c0392b", zorder=3)
        # 가까운 위치끼리는 라벨 높이를 한 단계씩 올려 겹치지 않게 한다
        level, last_x = 0, -np.inf
        for x, y, label in zip(d["AApos"], d["Carriers"], d["Label"]):
            level = level + 1 if x - last_x < 0.04 * length else 0
            last_x = x
            ax.annotate(label, (x, y), xytext=(0, 6 + 11 * level), textcoords="offset points",
                        ha="center", va="bottom", fontsize=9)
    axes[-1, 0].set_xlabel("Protein position (aa)")
    fig.tight_layout()
    return fig


_SNV_COLORS = {
    "C>A": "#1ebff0", "C>G": "#050708", "C>T": "#e62725",
    "T>A": "#cbcacb", "T>C": "#a1cf64", "T>G": "#edc8c5",
}


def plot_qc(qc: pd.DataFrame, expected_titv: tuple[float, float] | None = None) -> Figure:
    """샘플별 평균 깊이, 이형/동형 비율, Ti/Tv."""
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.6))
    x = qc["Sample"]
    axes[0].bar(x, qc["mean_DP"], color="#4c72b0")
    axes[0].axhline(30, ls="--", lw=0.8, color="grey")
    axes[0].set_title("Mean depth (DP)", loc="left")

    axes[1].bar(x, qc["het_hom_ratio"], color="#55a868")
    axes[1].set_title("Het / Hom-alt ratio", loc="left")

    axes[2].bar(x, qc["ti_tv"], color="#c44e52")
    if expected_titv:
        axes[2].axhspan(*expected_titv, color="grey", alpha=0.2, label="expected WES range")
        axes[2].legend(frameon=False, loc="upper right", fontsize=8)
    axes[2].set_title("Ti/Tv (carried SNVs)", loc="left")
    for ax in axes:
        ax.tick_params(axis="x", rotation=90)
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    return fig


def plot_spectrum(table: pd.DataFrame, title: str = "SNV spectrum") -> Figure:
    """샘플별 6가지 치환 유형 비율(누적 막대)."""
    frac = table.div(table.sum(axis=1).where(lambda s: s > 0), axis=0).fillna(0)
    fig, ax = plt.subplots(figsize=(1.2 + 0.6 * len(frac), 3.8))
    bottom = np.zeros(len(frac))
    for cls in frac.columns:
        ax.bar(frac.index, frac[cls], bottom=bottom, color=_SNV_COLORS.get(cls), label=cls,
               edgecolor="white", linewidth=0.5)
        bottom += frac[cls].to_numpy()
    ax.set_ylim(0, 1)
    ax.set_ylabel("Fraction of SNVs")
    ax.set_title(title, loc="left")
    ax.legend(bbox_to_anchor=(1.01, 1), loc="upper left", frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    return fig


def plot_cooccurrence(pairs: pd.DataFrame, genes: Sequence[str]) -> Figure:
    """유전자 쌍별 경향을 하삼각 히트맵으로. 색 = 방향(+ 동시 발생, - 배타) x -log10(p)."""
    genes = list(genes)
    score = pd.DataFrame(0.0, index=genes, columns=genes)
    stars = pd.DataFrame("", index=genes, columns=genes)
    for r in pairs.itertuples(index=False):
        if r.gene_a in score.index and r.gene_b in score.index:
            v = np.sign(r.log2_OR) * -np.log10(r.p)
            score.loc[r.gene_b, r.gene_a] = score.loc[r.gene_a, r.gene_b] = v
            mark = "*" if r.p < 0.05 else ""
            stars.loc[r.gene_b, r.gene_a] = stars.loc[r.gene_a, r.gene_b] = mark
    # 대각선과 위쪽은 비우고, 비게 되는 첫 행·마지막 열은 잘라낸다
    score, stars = score.iloc[1:, :-1], stars.iloc[1:, :-1]
    mask = np.triu(np.ones_like(score, dtype=bool), k=1)
    lim = max(1.3, float(np.abs(score.to_numpy()).max()))
    fig, ax = plt.subplots(figsize=(0.45 * len(genes) + 2.5, 0.45 * len(genes) + 1.2))
    sns.heatmap(score, mask=mask, cmap="RdBu_r", center=0, vmin=-lim, vmax=lim, square=True,
                annot=stars, fmt="", linewidths=0.5, linecolor="white", ax=ax,
                cbar_kws={"label": "sign(log OR) x -log10(p)", "shrink": 0.6})
    ax.set_title("Gene co-occurrence / exclusivity (* p < 0.05)", loc="left")
    ax.set_xlabel("")
    ax.set_ylabel("")
    fig.tight_layout()
    return fig
