# DNA-analysis: WES 변이 분석 파이프라인

[![tests](https://github.com/heesohee/DNA-analysis/actions/workflows/tests.yml/badge.svg)](https://github.com/heesohee/DNA-analysis/actions/workflows/tests.yml)

전장 엑솜(WES) VCF에서 임상적으로 의미 있는 변이 후보를 골라내고, 샘플·유전자·단백질 위치 관점에서 시각화하는 Python 패키지입니다.
VEP 형식 `CSQ` 주석과 샘플별 `GT:AD:DP:GQ` 값을 표로 바꾸고, 설정 가능한 기준으로 필터링한 뒤 OncoPrint, VAF 분포, Lollipop 그림을 만듭니다.

> `data/` 의 VCF는 교육용 **합성 데이터**(10샘플 × 100변이)입니다. 결과를 실제 임상·연구 해석에 쓰면 안 됩니다.

## 결과 예시

| OncoPrint | VAF 분포 |
|---|---|
| ![OncoPrint](figures/oncoprint.png) | ![VAF](figures/vaf_distribution.png) |

![Lollipop](figures/lollipop.png)

전체 분석 흐름과 해석은 [notebooks/wes_variant_analysis.ipynb](notebooks/wes_variant_analysis.ipynb) 에 있습니다.

## 빠른 시작

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"

# 표(CSV)와 그림(PNG)을 results/ 에 저장
python -m dna_analysis data/synthetic_wes_annotated.vcf -o results

# 필터 기준 바꾸기
python -m dna_analysis data/synthetic_wes_annotated.vcf --min-dp 50 --min-vaf 0.1 --no-hotspot-rescue
```

Python에서 직접 쓰기:

```python
from dna_analysis import FilterConfig, filter_calls, load_vcf
from dna_analysis import plots

tables = load_vcf("data/synthetic_wes_annotated.vcf")   # variants(변이 단위), calls(변이×샘플)
kept = filter_calls(tables.calls, FilterConfig(min_vaf=0.1))
plots.plot_oncoprint(plots.oncoprint_matrix(kept, samples=tables.samples))
```

## 필터 기준

`FilterConfig` 한 곳에서 관리하며 모두 바꿀 수 있습니다.

| 구분 | 기본값 |
|---|---|
| 품질 | `FILTER == PASS`, `DP ≥ 30`, `GQ ≥ 20` |
| 유전형 | `0/1`, `1/1` |
| 기능 | Consequence에 `synonymous` 포함 시 제외 |
| VAF | `≥ 0.05` |
| 임상적 의의 | `Pathogenic`, `Likely_pathogenic` |
| 핫스팟 | KRAS, BRAF, EGFR, TP53, MET은 임상적 의의 조건을 건너뜀 (`is_hotspot` 컬럼으로 표시) |

합성 데이터 기준으로 1,000개 call 중 120개가 남고, 그중 34개가 핫스팟 유전자입니다.

## 구조

```
src/dna_analysis/
├── vcf_io.py      # VCF 로드: CSQ 헤더·값 파싱, GT/AD/DP/GQ → long format, VAF 계산
├── filters.py     # 필터링, 샘플별 변이 수 비교
├── annotation.py  # HGVSp 파싱(1·3글자 표기), Consequence 영향도 점수
├── plots.py       # OncoPrint, VAF 분포, Lollipop
├── config.py      # 핫스팟 유전자, 단백질 길이, 점수표, FilterConfig
└── pipeline.py    # analyze() + CLI
tests/             # pytest: 경계값을 담은 작은 VCF로 각 필터 조건 검증
notebooks/         # 분석 과정과 해석
data/              # 합성 WES VCF
figures/           # README용 그림
```

## 테스트

```bash
pytest -q
```

## 한계와 다음 단계

- 종양-정상 쌍이 없어 체성·생식세포 변이를 구분하지 않습니다. 실제 분석이라면 Mutect2 등 somatic caller 결과와 gnomAD 빈도 필터를 함께 씁니다.
- 영향도 점수는 Consequence 기반 단순 규칙입니다. ClinVar·OncoKB 등급이나 CADD·AlphaMissense 점수를 더할 수 있습니다.
- 다중 대립유전자 자리는 첫 번째 ALT만, 여러 transcript 주석은 첫 번째 블록만 씁니다.

## License

MIT
