"""분석 전반에서 쓰는 설정값을 한 곳에 모은다."""

from __future__ import annotations

from dataclasses import dataclass, field

# 관심 유전자(핫스팟). 필터링, OncoPrint, VAF, Lollipop에서 함께 쓴다.
HOTSPOT_GENES: tuple[str, ...] = ("KRAS", "BRAF", "EGFR", "TP53", "MET")

# 정규 isoform 단백질 길이(aa, UniProt). Lollipop 그림의 x축 범위에 쓴다.
PROTEIN_LENGTHS: dict[str, int] = {
    "KRAS": 189,  # P01116
    "BRAF": 766,  # P15056
    "EGFR": 1210,  # P00533
    "TP53": 393,  # P04637
    "MET": 1390,  # P08581
}

# 변이 결과(Consequence)별 영향도 점수. 위에서부터 먼저 일치하는 항목을 쓴다.
CONSEQUENCE_SCORES: dict[str, int] = {
    "stop_gained": 3,
    "frameshift_variant": 3,
    "splice_acceptor_variant": 3,
    "splice_donor_variant": 3,
    "missense_variant": 2,
    "inframe_deletion": 2,
    "inframe_insertion": 2,
    "synonymous_variant": 1,
}
DEFAULT_CONSEQUENCE_SCORE = 1

CALLED_GENOTYPES: frozenset[str] = frozenset({"0/1", "1/1"})


@dataclass(frozen=True)
class FilterConfig:
    """변이 필터링 기준.

    - 품질: FILTER == PASS, DP >= min_dp, GQ >= min_gq
    - 유전형: 0/1 또는 1/1
    - 기능: Consequence에 exclude_consequences가 들어가면 제외
    - VAF: VAF >= min_vaf
    - 희귀 변이: 집단 빈도 AF <= max_af (None이면 적용 안 함, AF가 없는 변이는 통과)
    - 임상적 의의: CLIN_SIG가 clin_sig에 포함
    - 핫스팟: rescue_hotspots가 True면 핫스팟 유전자는 임상적 의의 조건을 건너뛴다
      (품질·유전형·기능·VAF 조건은 그대로 적용)
    """

    min_dp: int = 30
    min_gq: int = 20
    min_vaf: float = 0.05
    max_af: float | None = 0.01
    require_pass: bool = True
    exclude_consequences: tuple[str, ...] = ("synonymous",)
    clin_sig: frozenset[str] = frozenset({"Pathogenic", "Likely_pathogenic"})
    hotspot_genes: tuple[str, ...] = HOTSPOT_GENES
    rescue_hotspots: bool = True
    genotypes: frozenset[str] = field(default=CALLED_GENOTYPES)
