"""VCF 한 개를 읽어 QC·필터링·요약·그림 저장까지 한 번에 실행한다.

    python -m dna_analysis data/synthetic_wes_annotated.vcf -o results
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path

import matplotlib
import pandas as pd

from .config import FilterConfig
from .cooccurrence import mutation_matrix, pairwise_cooccurrence
from .filters import filter_calls, variant_burden
from .qc import annotation_issues, sample_qc
from .spectrum import spectrum_table
from .vcf_io import VariantTables, load_vcf

# 동시 발생 검정에 넣을 유전자의 최소 변이 보유 샘플 수
COOCCURRENCE_MIN_SAMPLES = 3


@dataclass
class AnalysisResult:
    tables: VariantTables
    qc: pd.DataFrame  # 샘플별 QC 지표
    annotation_issues: pd.DataFrame  # 주석 모순 목록
    filtered: pd.DataFrame
    burden: pd.DataFrame
    spectrum: pd.DataFrame  # 샘플 x SNV 치환 유형 (보유 변이 전체)
    mutation_matrix: pd.DataFrame  # 유전자 x 샘플 0/1 (필터 후)
    cooccurrence: pd.DataFrame  # 유전자 쌍별 Fisher 검정


def analyze(vcf_path: str | Path, config: FilterConfig = FilterConfig()) -> AnalysisResult:
    tables = load_vcf(vcf_path)
    filtered = filter_calls(tables.calls, config)
    matrix = mutation_matrix(filtered, tables.samples, min_samples=COOCCURRENCE_MIN_SAMPLES)
    return AnalysisResult(
        tables=tables,
        qc=sample_qc(tables.calls),
        annotation_issues=annotation_issues(tables.variants),
        filtered=filtered,
        burden=variant_burden(tables.calls, filtered),
        spectrum=spectrum_table(tables.calls),
        mutation_matrix=matrix,
        cooccurrence=pairwise_cooccurrence(matrix),
    )


def save_outputs(result: AnalysisResult, out_dir: str | Path, config: FilterConfig) -> list[Path]:
    import matplotlib.pyplot as plt

    from . import plots
    from .qc import EXPECTED_WES_TITV

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    genes = config.hotspot_genes
    written: list[Path] = []

    for name, df in {
        "variants.csv": result.tables.variants,
        "calls_long.csv": result.tables.calls,
        "sample_qc.csv": result.qc,
        "annotation_issues.csv": result.annotation_issues,
        "calls_filtered.csv": result.filtered,
        "burden.csv": result.burden,
        "cooccurrence.csv": result.cooccurrence,
    }.items():
        df.to_csv(out / name, index=False)
        written.append(out / name)
    result.spectrum.to_csv(out / "snv_spectrum.csv")
    written.append(out / "snv_spectrum.csv")

    figures = {
        "sample_qc.png": plots.plot_qc(result.qc, EXPECTED_WES_TITV),
        "snv_spectrum.png": plots.plot_spectrum(result.spectrum),
        "oncoprint.png": plots.plot_oncoprint(
            plots.oncoprint_matrix(result.filtered, genes, result.tables.samples)
        ),
        "vaf_distribution.png": plots.plot_vaf(result.tables.calls, genes),
        "lollipop.png": plots.plot_lollipop(plots.lollipop_table(result.filtered, genes), genes),
    }
    if len(result.mutation_matrix) >= 2:
        figures["cooccurrence.png"] = plots.plot_cooccurrence(
            result.cooccurrence, result.mutation_matrix.index
        )
    for name, fig in figures.items():
        fig.savefig(out / name, dpi=150, bbox_inches="tight")
        plt.close(fig)
        written.append(out / name)
    return written


def main(argv: list[str] | None = None) -> None:
    p = argparse.ArgumentParser(prog="dna_analysis", description=__doc__.splitlines()[0])
    p.add_argument("vcf", type=Path, help="입력 VCF (CSQ 주석 포함)")
    p.add_argument("-o", "--out-dir", type=Path, default=Path("results"))
    p.add_argument("--min-dp", type=int, default=FilterConfig.min_dp)
    p.add_argument("--min-gq", type=int, default=FilterConfig.min_gq)
    p.add_argument("--min-vaf", type=float, default=FilterConfig.min_vaf)
    p.add_argument("--max-af", type=float, default=FilterConfig.max_af,
                   help="집단 빈도 상한 (희귀 변이 필터)")
    p.add_argument("--no-af-filter", action="store_true", help="희귀 변이 필터를 끈다")
    p.add_argument("--no-hotspot-rescue", action="store_true",
                   help="핫스팟 유전자에도 임상적 의의(CLIN_SIG) 조건을 적용")
    args = p.parse_args(argv)

    matplotlib.use("Agg")
    config = FilterConfig(
        min_dp=args.min_dp, min_gq=args.min_gq, min_vaf=args.min_vaf,
        max_af=None if args.no_af_filter else args.max_af,
        rescue_hotspots=not args.no_hotspot_rescue,
    )
    r = analyze(args.vcf, config)
    print(f"{len(r.tables.samples)} samples, {len(r.tables.variants)} variants, "
          f"{len(r.filtered)} calls after filtering")
    print(f"annotation issues: {r.annotation_issues['ID'].nunique()} variants")
    print(r.qc.to_string(index=False))
    for path in save_outputs(r, args.out_dir, config):
        print("wrote", path)
