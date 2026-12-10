# DNA-analysis: WES 변이 분석 파이프라인

[![tests](https://github.com/heesohee/DNA-analysis/actions/workflows/tests.yml/badge.svg)](https://github.com/heesohee/DNA-analysis/actions/workflows/tests.yml)

**분석 보고서: [Bioinfo Courses › DNA 변이 분석](https://heesohee.github.io/bioinfo-courses/dna/01-wes/analysis.html)**

전장 엑솜(WES) VCF의 품질을 점검하고, 임상적으로 의미 있는 변이 후보를 골라내고, 샘플·유전자·단백질 위치 관점에서 해석하는 Python 패키지입니다.

- **파싱**: VEP 형식 `CSQ` 주석과 샘플별 `GT:AD:DP:GQ` 값을 표로 바꾸고 VAF를 계산
- **QC**: 샘플별 판정률·깊이·이형/동형 비율·Ti/Tv, 변이 유형과 주석(Consequence·HGVSp) 사이의 모순 검사
- **필터링**: 품질, 유전형, 기능, VAF, 집단 빈도(희귀 변이), 임상적 의의, 핫스팟 유전자
- **해석**: OncoPrint, VAF 분포, Lollipop, SNV 6유형 스펙트럼, 유전자 동시 발생·상호 배타성(Fisher 검정 + BH 보정)

> `data/` 의 VCF는 교육용 **합성 데이터**(10샘플 × 100변이)입니다. 결과를 실제 임상·연구 해석에 쓰면 안 됩니다.

## 결과 예시

**QC**: 깊이와 판정률은 충분하지만 Ti/Tv가 0.59로 사람 엑솜의 기대 범위(2.6~3.3)보다 훨씬 낮고, 변이 100개 중 72개에서 주석 모순(예: SNV인데 frameshift)이 나옵니다. 합성 데이터의 주석이 무작위라는 점을 QC 단계에서 잡아낸 것입니다.

![Sample QC](figures/sample_qc.png)

| OncoPrint | SNV 스펙트럼 |
|---|---|
| ![OncoPrint](figures/oncoprint.png) | ![SNV spectrum](figures/snv_spectrum.png) |

| VAF 분포 | 유전자 동시 발생·배타성 |
|---|---|
| ![VAF](figures/vaf_distribution.png) | ![Co-occurrence](figures/cooccurrence.png) |

![Lollipop](figures/lollipop.png)

전체 분석 흐름과 해석은 [분석 보고서](https://heesohee.github.io/bioinfo-courses/dna/01-wes/analysis.html)에 있습니다. 원본은 이 저장소의 [analysis.qmd](analysis.qmd)이고, [Bioinfo Courses](https://heesohee.github.io/bioinfo-courses/) 강의 사이트가 이 파일을 가져와 코드를 다시 실행해 페이지를 만듭니다.

## 빠른 시작

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"

# 표(CSV)와 그림(PNG)을 results/ 에 저장
python -m dna_analysis data/synthetic_wes_annotated.vcf -o results

# 필터 기준 바꾸기
python -m dna_analysis data/synthetic_wes_annotated.vcf --min-dp 50 --min-vaf 0.1 --max-af 0.001
python -m dna_analysis data/synthetic_wes_annotated.vcf --no-af-filter --no-hotspot-rescue
```

Python에서 직접 쓰기:

```python
from dna_analysis import FilterConfig, analyze, filter_calls, load_vcf
from dna_analysis import plots

# 한 번에: QC, 필터링, 스펙트럼, 동시 발생 결과를 모두 담은 AnalysisResult
result = analyze("data/synthetic_wes_annotated.vcf")
result.qc, result.annotation_issues, result.cooccurrence

# 단계별로
tables = load_vcf("data/synthetic_wes_annotated.vcf")   # variants(변이 단위), calls(변이×샘플)
kept = filter_calls(tables.calls, FilterConfig(min_vaf=0.1, max_af=None))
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
| 희귀 변이 | 집단 빈도 `AF ≤ 0.01` (AF가 없으면 통과, `max_af=None` 으로 끔) |
| 임상적 의의 | `Pathogenic`, `Likely_pathogenic` |
| 핫스팟 | KRAS, BRAF, EGFR, TP53, MET은 임상적 의의 조건을 건너뜀 (`is_hotspot` 컬럼으로 표시) |

합성 데이터 기준으로 1,000개 call 중 104개가 남고(샘플당 6~15개), 그중 30개가 핫스팟 유전자입니다. 희귀 변이 필터가 16개를 추가로 뺍니다.

## 구조

```
src/dna_analysis/
├── vcf_io.py      # VCF 로드: CSQ 헤더·값 파싱, GT/AD/DP/GQ → long format, VAF 계산
├── qc.py          # 샘플 QC 지표, Ti/Tv, 주석 일관성 검사
├── filters.py     # 필터링(희귀 변이 포함), 샘플별 변이 수 비교
├── annotation.py  # HGVSp 파싱(1·3글자 표기), Consequence 영향도 점수
├── spectrum.py    # SNV 6유형 분류(피리미딘 기준), 샘플별 스펙트럼
├── cooccurrence.py # 유전자 x 샘플 행렬, 쌍별 Fisher 검정 + BH q값
├── plots.py       # QC, OncoPrint, VAF 분포, Lollipop, 스펙트럼, 동시 발생 히트맵
├── config.py      # 핫스팟 유전자, 단백질 길이, 점수표, FilterConfig
└── pipeline.py    # analyze() + CLI
tests/             # pytest: 경계값을 담은 작은 VCF와 손으로 계산한 기대값으로 검증
analysis.qmd       # 분석 보고서 (Quarto, Bioinfo Courses에 실림)
_quarto.yml        # 로컬 미리보기 설정
data/              # 합성 WES VCF
figures/           # README용 그림
```

## 테스트

```bash
pytest -q
```

## 보고서 미리보기

[Quarto](https://quarto.org)가 필요합니다.

```bash
pip install -e ".[docs]"
quarto preview analysis.qmd   # 로컬에서 미리보기
```

공개 페이지는 [heesohee/bioinfo-courses](https://github.com/heesohee/bioinfo-courses)가 만듭니다. 이 저장소의 `main`을 바꾼 뒤에는 bioinfo-courses 저장소의 Actions 탭에서 **사이트 배포 → Run workflow**를 누르면 반영됩니다.

README 그림(`figures/`)은 CLI 결과에서 복사해 갱신합니다.

```bash
python -m dna_analysis data/synthetic_wes_annotated.vcf -o results && cp results/*.png figures/
```

## 한계와 다음 단계

- 종양-정상 쌍이 없어 체성·생식세포 변이를 구분하지 않습니다. 실제 분석이라면 Mutect2 등 somatic caller 결과를 함께 씁니다.
- 참조 유전체(FASTA)가 없어 SNV는 6유형까지만 나눕니다. 앞뒤 염기를 보는 96유형 시그니처(SBS) 분석은 FASTA가 있으면 추가할 수 있습니다.
- 동시 발생 검정은 10샘플로는 검정력이 거의 없습니다(보정 후 유의한 쌍 없음). 방법을 보여 주는 예시입니다.
- CNV·구조 변이·정렬·변이 검출은 BAM/FASTQ가 필요해 범위 밖입니다.
- 영향도 점수는 Consequence 기반 단순 규칙입니다. ClinVar·OncoKB 등급이나 CADD·AlphaMissense 점수를 더할 수 있습니다.
- 다중 대립유전자 자리는 첫 번째 ALT만, 여러 transcript 주석은 첫 번째 블록만 씁니다.

## License

MIT
