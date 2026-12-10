"""VCF를 읽어 변이 단위 표와 샘플 단위(long format) 표로 만든다."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from cyvcf2 import VCF, Variant

_CSQ_FORMAT_RE = re.compile(r"Format:\s*([A-Za-z0-9_|]+)")

# CSQ 필드 이름 -> 결과 표의 컬럼 이름
_CSQ_FIELDS = {
    "Gene": "Gene",
    "Feature": "Feature",
    "Consequence": "Consequence",
    "HGVSp": "HGVSp",
    "BIOTYPE": "Biotype",
    "CLIN_SIG": "CLIN_SIG",
    "AF": "AF",
}

VARIANT_COLUMNS = [
    "CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER",
    "Gene", "Feature", "Consequence", "HGVSp", "Biotype", "CLIN_SIG", "AF",
]
SAMPLE_COLUMNS = [
    "Sample", "CHROM", "POS", "ID", "FILTER", "Gene", "Consequence", "HGVSp",
    "Biotype", "CLIN_SIG", "GT", "AD_ref", "AD_alt", "DP", "GQ", "VAF",
]


@dataclass
class VariantTables:
    """VCF 한 개를 파싱한 결과."""

    samples: list[str]
    csq_fields: list[str]
    variants: pd.DataFrame  # 변이 1개 = 1행
    calls: pd.DataFrame  # 변이 x 샘플 = 1행 (long format)


def parse_csq_header(raw_header: str) -> list[str]:
    """``##INFO=<ID=CSQ ...Format: A|B|C">`` 에서 필드 이름 목록을 뽑는다."""
    for line in raw_header.splitlines():
        if line.startswith("##INFO=<ID=CSQ"):
            m = _CSQ_FORMAT_RE.search(line)
            return m.group(1).split("|") if m else []
    return []


def parse_csq(csq: str | None, fields: list[str]) -> dict[str, str | None]:
    """CSQ 값의 첫 번째 transcript 블록을 ``{필드: 값}`` 으로 바꾼다. 빈 값은 None."""
    if not csq:
        return {}
    parts = str(csq).split(",")[0].split("|")
    return {name: (parts[i] or None) for i, name in enumerate(fields) if i < len(parts)}


def genotype_str(gt: list | None) -> str:
    """cyvcf2 genotype ``[a, b, phased]`` 을 ``"0/1"`` 형태로. 결측이면 ``"./."``."""
    if gt is None or len(gt) < 2 or gt[0] < 0 or gt[1] < 0:
        return "./."
    return f"{gt[0]}/{gt[1]}"


def compute_vaf(ad_ref: float, ad_alt: float) -> float:
    """VAF = alt / (ref + alt). 깊이가 0이거나 결측이면 NaN."""
    if np.isnan(ad_ref) or np.isnan(ad_alt):
        return np.nan
    depth = ad_ref + ad_alt
    return ad_alt / depth if depth > 0 else np.nan


def _format_field(variant: Variant, tag: str, n_samples: int, width: int) -> np.ndarray:
    """FORMAT 필드를 (샘플 수, width) float 배열로. 없거나 결측(음수)은 NaN."""
    out = np.full((n_samples, width), np.nan)
    arr = variant.format(tag)
    if arr is None:
        return out
    arr = np.asarray(arr, dtype=float)[:, :width]
    arr[arr < 0] = np.nan  # cyvcf2는 결측 정수를 큰 음수로 준다
    out[:, : arr.shape[1]] = arr
    return out


def _to_float(value) -> float | None:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def load_vcf(path: str | Path) -> VariantTables:
    """VCF를 읽어 :class:`VariantTables` 로 돌려준다.

    다중 대립유전자(multi-allelic) 자리는 첫 번째 ALT만 쓴다.
    """
    vcf = VCF(str(path))
    try:
        samples = list(vcf.samples)
        csq_fields = parse_csq_header(vcf.raw_header)
        n = len(samples)
        variant_rows: list[dict] = []
        call_rows: list[dict] = []

        for var in vcf:
            csq = parse_csq(var.INFO.get("CSQ"), csq_fields)
            ann = {col: csq.get(field) for field, col in _CSQ_FIELDS.items()}
            ann["CLIN_SIG"] = ann["CLIN_SIG"] or var.INFO.get("CLNSIG")
            af = _to_float(ann.pop("AF"))
            if af is None:
                af = _to_float(var.INFO.get("AF"))

            site = {
                "CHROM": var.CHROM,
                "POS": var.POS,
                "ID": var.ID,
                "FILTER": var.FILTER or "PASS",  # cyvcf2: PASS면 None
            }
            variant_rows.append({
                **site,
                "REF": var.REF,
                "ALT": var.ALT[0] if var.ALT else None,
                "QUAL": var.QUAL,
                **ann,
                "AF": af,
            })

            ad = _format_field(var, "AD", n, 2)
            dp = _format_field(var, "DP", n, 1)[:, 0]
            gq = _format_field(var, "GQ", n, 1)[:, 0]
            gts = var.genotypes or [None] * n
            for i, sample in enumerate(samples):
                call_rows.append({
                    "Sample": sample,
                    **site,
                    "Gene": ann["Gene"],
                    "Consequence": ann["Consequence"],
                    "HGVSp": ann["HGVSp"],
                    "Biotype": ann["Biotype"],
                    "CLIN_SIG": ann["CLIN_SIG"],
                    "GT": genotype_str(gts[i]),
                    "AD_ref": ad[i, 0],
                    "AD_alt": ad[i, 1],
                    "DP": dp[i],
                    "GQ": gq[i],
                    "VAF": compute_vaf(ad[i, 0], ad[i, 1]),
                })
    finally:
        vcf.close()

    variants = pd.DataFrame(variant_rows, columns=VARIANT_COLUMNS)
    calls = pd.DataFrame(call_rows, columns=SAMPLE_COLUMNS)
    for col in ("AD_ref", "AD_alt", "DP", "GQ"):
        calls[col] = calls[col].astype("Int64")
    return VariantTables(samples=samples, csq_fields=csq_fields, variants=variants, calls=calls)
