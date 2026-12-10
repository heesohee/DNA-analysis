"""샘플·변이 품질 점검(QC)과 주석 일관성 검사."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .annotation import parse_hgvsp
from .spectrum import CARRIER_GENOTYPES, is_transition, snv_class, variant_type

# 사람 엑솜(WES)에서 흔히 보는 Ti/Tv 범위. 크게 벗어나면 위양성 변이를 의심한다.
EXPECTED_WES_TITV = (2.6, 3.3)


def titv_ratio(ref: pd.Series, alt: pd.Series) -> tuple[int, int, float]:
    """(전이 수, 전환 수, Ti/Tv). SNV만 센다. 전환이 0이면 비율은 NaN."""
    flags = [is_transition(snv_class(r, a)) for r, a in zip(ref, alt)]
    ti = sum(f is True for f in flags)
    tv = sum(f is False for f in flags)
    return ti, tv, (ti / tv if tv else np.nan)


def sample_qc(calls: pd.DataFrame) -> pd.DataFrame:
    """샘플별 QC 지표.

    - call_rate: 결측(./.)이 아닌 유전형 비율
    - het, hom_alt, het_hom_ratio: 보유 변이의 이형/동형 접합 수와 비율
    - mean_DP, median_GQ: 판정된(./. 아닌) 자리 기준
    - ti, tv, ti_tv: 보유 SNV 기준 전이/전환
    """
    rows = []
    for sample, d in calls.groupby("Sample", sort=True):
        called = d[d["GT"] != "./."]
        carried = d[d["GT"].isin(CARRIER_GENOTYPES)]
        het = int((d["GT"] == "0/1").sum())
        hom = int((d["GT"] == "1/1").sum())
        ti, tv, ratio = titv_ratio(carried["REF"], carried["ALT"])
        rows.append({
            "Sample": sample,
            "sites": len(d),
            "call_rate": round(len(called) / len(d), 3) if len(d) else np.nan,
            "carried": len(carried),
            "het": het,
            "hom_alt": hom,
            "het_hom_ratio": round(het / hom, 2) if hom else np.nan,
            "mean_DP": round(float(called["DP"].astype(float).mean()), 1),
            "median_GQ": float(called["GQ"].astype(float).median()),
            "ti": ti,
            "tv": tv,
            "ti_tv": round(ratio, 2) if not np.isnan(ratio) else np.nan,
        })
    return pd.DataFrame(rows)


_INDEL_ONLY = {
    "frameshift_variant": "frameshift는 indel에서만 생긴다",
    "inframe_deletion": "inframe_deletion은 결실에서만 생긴다",
    "inframe_insertion": "inframe_insertion은 삽입에서만 생긴다",
}


def annotation_issues(variants: pd.DataFrame) -> pd.DataFrame:
    """변이 유형·Consequence·HGVSp 사이의 모순을 찾는다.

    - SNV인데 frameshift/inframe indel로 주석된 경우
    - indel 길이와 frameshift/inframe 주석이 맞지 않는 경우
    - synonymous인데 아미노산이 바뀌는 경우, missense인데 바뀌지 않는 경우
    - stop_gained인데 HGVSp에 종결 코돈(*)이 없는 경우
    """
    rows = []
    for v in variants.itertuples(index=False):
        vtype = variant_type(v.REF, v.ALT)
        csq = v.Consequence or ""
        change = parse_hgvsp(v.HGVSp)
        problems = []

        if vtype == "SNV":
            problems += [msg for term, msg in _INDEL_ONLY.items() if term in csq]
        elif vtype in ("INS", "DEL"):
            frame = abs(len(v.ALT) - len(v.REF)) % 3 == 0
            if "frameshift_variant" in csq and frame:
                problems.append("길이가 3의 배수인 indel이 frameshift로 주석됨")
            if "inframe" in csq and not frame:
                problems.append("길이가 3의 배수가 아닌 indel이 inframe으로 주석됨")

        if change.ref and change.alt:
            if "synonymous_variant" in csq and change.ref != change.alt:
                problems.append(f"synonymous인데 아미노산이 바뀜 ({change.label})")
            if "missense_variant" in csq and change.ref == change.alt:
                problems.append(f"missense인데 아미노산이 그대로임 ({change.label})")
        if "stop_gained" in csq and change.pos is not None and change.alt != "*":
            problems.append(f"stop_gained인데 종결 코돈이 없음 ({change.label})")

        for problem in problems:
            rows.append({
                "ID": v.ID, "Gene": v.Gene, "REF": v.REF, "ALT": v.ALT, "type": vtype,
                "Consequence": csq, "HGVSp": v.HGVSp, "issue": problem,
            })
    return pd.DataFrame(rows, columns=["ID", "Gene", "REF", "ALT", "type", "Consequence", "HGVSp", "issue"])
