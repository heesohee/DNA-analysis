"""VCF 한 개를 읽어 필터링·요약·그림 저장까지 한 번에 실행한다.

    python -m dna_analysis data/synthetic_wes_annotated.vcf -o results
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path

import matplotlib
import pandas as pd

from .config import FilterConfig
from .filters import filter_calls, variant_burden
from .vcf_io import VariantTables, load_vcf


@dataclass
class AnalysisResult:
    tables: VariantTables
    filtered: pd.DataFrame
    burden: pd.DataFrame


def analyze(vcf_path: str | Path, config: FilterConfig = FilterConfig()) -> AnalysisResult:
    tables = load_vcf(vcf_path)
    filtered = filter_calls(tables.calls, config)
    return AnalysisResult(tables, filtered, variant_burden(tables.calls, filtered))


def save_outputs(result: AnalysisResult, out_dir: str | Path, config: FilterConfig) -> list[Path]:
    import matplotlib.pyplot as plt

    from . import plots

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    genes = config.hotspot_genes
    written: list[Path] = []

    for name, df in {
        "variants.csv": result.tables.variants,
        "calls_long.csv": result.tables.calls,
        "calls_filtered.csv": result.filtered,
        "burden.csv": result.burden,
    }.items():
        df.to_csv(out / name, index=False)
        written.append(out / name)

    figures = {
        "oncoprint.png": plots.plot_oncoprint(
            plots.oncoprint_matrix(result.filtered, genes, result.tables.samples)
        ),
        "vaf_distribution.png": plots.plot_vaf(result.tables.calls, genes),
        "lollipop.png": plots.plot_lollipop(plots.lollipop_table(result.filtered, genes), genes),
    }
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
    p.add_argument("--no-hotspot-rescue", action="store_true",
                   help="핫스팟 유전자에도 임상적 의의(CLIN_SIG) 조건을 적용")
    args = p.parse_args(argv)

    matplotlib.use("Agg")
    config = FilterConfig(
        min_dp=args.min_dp, min_gq=args.min_gq, min_vaf=args.min_vaf,
        rescue_hotspots=not args.no_hotspot_rescue,
    )
    result = analyze(args.vcf, config)
    print(f"{len(result.tables.samples)} samples, {len(result.tables.variants)} variants, "
          f"{len(result.filtered)} calls after filtering")
    print(result.burden.to_string(index=False))
    for path in save_outputs(result, args.out_dir, config):
        print("wrote", path)
