import math

import pandas as pd
import pytest

from dna_analysis import load_vcf
from dna_analysis.cooccurrence import mutation_matrix, pairwise_cooccurrence
from dna_analysis.qc import annotation_issues, sample_qc, titv_ratio
from dna_analysis.spectrum import SNV_CLASSES, snv_class, spectrum_table, variant_type


@pytest.mark.parametrize(
    ("ref", "alt", "expected"),
    [
        ("C", "T", "C>T"),
        ("G", "A", "C>T"),  # 반대 가닥
        ("A", "G", "T>C"),
        ("T", "G", "T>G"),
        ("A", "C", "T>G"),
        ("G", "T", "C>A"),
        ("CA", "C", None),
        ("C", "N", None),
        (None, "A", None),
    ],
)
def test_snv_class(ref, alt, expected):
    assert snv_class(ref, alt) == expected


def test_variant_type():
    assert variant_type("A", "G") == "SNV"
    assert variant_type("AT", "GC") == "MNV"
    assert variant_type("A", "AT") == "INS"
    assert variant_type("ATG", "A") == "DEL"


def test_titv_ratio():
    ref = pd.Series(["C", "G", "A", "C", "AT"])
    alt = pd.Series(["T", "A", "C", "G", "A"])
    assert titv_ratio(ref, alt) == (2, 2, 1.0)
    assert math.isnan(titv_ratio(pd.Series(["C"]), pd.Series(["T"]))[2])


def test_sample_qc(mini_vcf):
    qc = sample_qc(load_vcf(mini_vcf).calls).set_index("Sample")
    # S1: 6자리 모두 판정, 0/1 x5 + 1/1 x1, 보유 SNV는 C>T x5 + A>G x1 로 모두 전이
    assert qc.loc["S1", "call_rate"] == 1.0
    assert (qc.loc["S1", "het"], qc.loc["S1", "hom_alt"]) == (5, 1)
    assert qc.loc["S1", "het_hom_ratio"] == 5.0
    assert (qc.loc["S1", "ti"], qc.loc["S1", "tv"]) == (6, 0)
    # S2: v_lowq가 ./. 라서 판정률 5/6
    assert qc.loc["S2", "call_rate"] == round(5 / 6, 3)
    assert math.isnan(qc.loc["S2", "het_hom_ratio"])


def test_annotation_issues():
    variants = pd.DataFrame([
        # SNV인데 frameshift -> 모순
        dict(ID="a", Gene="G", REF="C", ALT="T", Consequence="frameshift_variant", HGVSp="p.K7fs"),
        # 3bp 결실인데 frameshift -> 모순
        dict(ID="b", Gene="G", REF="CATG", ALT="C", Consequence="frameshift_variant", HGVSp=None),
        # 1bp 결실 + frameshift -> 정상
        dict(ID="c", Gene="G", REF="CA", ALT="C", Consequence="frameshift_variant", HGVSp="p.K7fs"),
        # synonymous인데 아미노산 변화 -> 모순
        dict(ID="d", Gene="G", REF="C", ALT="T", Consequence="synonymous_variant", HGVSp="p.W494N"),
        # stop_gained인데 * 없음 -> 모순 / 있으면 정상
        dict(ID="e", Gene="G", REF="C", ALT="T", Consequence="stop_gained", HGVSp="p.K104C"),
        dict(ID="f", Gene="G", REF="C", ALT="T", Consequence="stop_gained", HGVSp="p.Gln37Ter"),
        # 정상 missense
        dict(ID="g", Gene="G", REF="C", ALT="T", Consequence="missense_variant", HGVSp="p.V600E"),
    ])
    assert sorted(annotation_issues(variants)["ID"]) == ["a", "b", "d", "e"]


def test_spectrum_table(mini_vcf):
    calls = load_vcf(mini_vcf).calls
    table = spectrum_table(calls)
    assert list(table.columns) == list(SNV_CLASSES)
    # S1 보유: C>T x5, A>G(T>C) x1 / S2 보유: v_kras, v_path, v_syn = C>T x3
    assert table.loc["S1", "C>T"] == 5 and table.loc["S1", "T>C"] == 1
    assert table.loc["S2"].sum() == 3
    assert spectrum_table(calls, normalize=True).loc["S1"].sum() == pytest.approx(1.0)


def test_mutation_matrix_and_cooccurrence():
    samples = [f"S{i}" for i in range(8)]
    calls = pd.DataFrame(
        [("A", s) for s in samples[:4]]  # A: S0~S3
        + [("B", s) for s in samples[:4]]  # B: A와 완전히 겹침
        + [("C", s) for s in samples[4:]]  # C: A와 완전히 배타
        + [("D", "S0")],  # D: 1샘플뿐 -> min_samples=2에서 제외
        columns=["Gene", "Sample"],
    )
    m = mutation_matrix(calls, samples, min_samples=2)
    assert set(m.index) == {"A", "B", "C"}
    assert m.loc["A"].tolist() == [1, 1, 1, 1, 0, 0, 0, 0]

    pairs = pairwise_cooccurrence(m).set_index(["gene_a", "gene_b"])
    ab = pairs.loc[("A", "B")]
    assert ab["tendency"] == "co-occurrence" and ab["both"] == 4
    assert ab["p"] == pytest.approx(1 / 35)  # 4/4 분할의 양측 Fisher p (= 2 / C(8,4))
    assert pairs.loc[("A", "C"), "tendency"] == "exclusivity"
    assert (pairs["q"] >= pairs["p"]).all()
