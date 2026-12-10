"""단일 염기 치환(SNV)을 6가지 치환 유형으로 나누고 샘플별 스펙트럼을 만든다."""

from __future__ import annotations

import pandas as pd

_COMPLEMENT = str.maketrans("ACGT", "TGCA")

# 피리미딘(C, T) 기준 6가지 유형. 반대 가닥의 G>A는 C>T로 센다.
SNV_CLASSES: tuple[str, ...] = ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
TRANSITIONS: frozenset[str] = frozenset({"C>T", "T>C"})
CARRIER_GENOTYPES = ("0/1", "1/1")


def snv_class(ref: str | None, alt: str | None) -> str | None:
    """``("G", "A")`` -> ``"C>T"``. SNV가 아니면 None."""
    if not isinstance(ref, str) or not isinstance(alt, str):
        return None
    ref, alt = ref.upper(), alt.upper()
    if len(ref) != 1 or len(alt) != 1 or ref == alt or not {ref, alt} <= set("ACGT"):
        return None
    if ref in "GA":
        ref, alt = ref.translate(_COMPLEMENT), alt.translate(_COMPLEMENT)
    return f"{ref}>{alt}"


def is_transition(cls: str | None) -> bool | None:
    return None if cls is None else cls in TRANSITIONS


def variant_type(ref: str | None, alt: str | None) -> str:
    """REF/ALT 길이로 SNV, MNV, INS, DEL 을 나눈다."""
    if not isinstance(ref, str) or not isinstance(alt, str):
        return "unknown"
    if len(ref) == len(alt):
        return "SNV" if len(ref) == 1 else "MNV"
    return "INS" if len(alt) > len(ref) else "DEL"


def spectrum_table(calls: pd.DataFrame, normalize: bool = False) -> pd.DataFrame:
    """샘플 x 치환 유형 개수 표. ``normalize=True`` 면 샘플별 비율."""
    d = calls[calls["GT"].isin(CARRIER_GENOTYPES)]
    cls = [snv_class(r, a) for r, a in zip(d["REF"], d["ALT"])]
    d = d.assign(SNV_class=cls).dropna(subset=["SNV_class"])
    table = (
        pd.crosstab(d["Sample"], d["SNV_class"])
        .reindex(index=sorted(calls["Sample"].unique()), columns=list(SNV_CLASSES))
        .fillna(0)
        .astype(int)
    )
    if normalize:
        table = table.div(table.sum(axis=1).where(lambda s: s > 0), axis=0).fillna(0.0)
    return table
