import math

import pandas as pd

from dna_analysis.vcf_io import compute_vaf, genotype_str, load_vcf, parse_csq, parse_csq_header


def test_parse_csq_header_reads_field_order():
    header = '##INFO=<ID=CSQ,Number=.,Type=String,Description="x. Format: Allele|Gene|HGVSp">'
    assert parse_csq_header(header) == ["Allele", "Gene", "HGVSp"]
    assert parse_csq_header("##fileformat=VCFv4.2") == []


def test_parse_csq_uses_first_transcript_and_blanks_to_none():
    fields = ["Allele", "Gene", "CLIN_SIG"]
    assert parse_csq("T|KRAS||,T|OTHER|Pathogenic", fields) == {
        "Allele": "T", "Gene": "KRAS", "CLIN_SIG": None,
    }
    assert parse_csq(None, fields) == {}


def test_genotype_str():
    assert genotype_str([0, 1, False]) == "0/1"
    assert genotype_str([1, 1, True]) == "1/1"
    assert genotype_str([-1, -1, False]) == "./."
    assert genotype_str(None) == "./."


def test_compute_vaf():
    assert compute_vaf(30, 10) == 0.25
    assert math.isnan(compute_vaf(0, 0))
    assert math.isnan(compute_vaf(float("nan"), 3))


def test_load_vcf_shapes_and_values(mini_vcf):
    t = load_vcf(mini_vcf)
    assert t.samples == ["S1", "S2"]
    assert len(t.variants) == 6
    assert len(t.calls) == 12

    v = t.variants.set_index("ID")
    assert v.loc["v_kras", "Gene"] == "KRAS"
    assert v.loc["v_lowq", "FILTER"] == "LowQual"
    assert v.loc["v_kras", "FILTER"] == "PASS"
    # CSQ의 CLIN_SIG가 비어 있으면 INFO/CLNSIG를 쓴다
    assert v.loc["v_syn", "CLIN_SIG"] == "Pathogenic"

    c = t.calls.set_index(["ID", "Sample"])
    assert c.loc[("v_path", "S1"), "GT"] == "1/1"
    assert c.loc[("v_path", "S2"), "VAF"] == 2 / 50
    assert c.loc[("v_common", "S1"), "AF"] == 0.2
    assert c.loc[("v_common", "S1"), "REF"] == "A"
    missing = c.loc[("v_lowq", "S2")]
    assert missing["GT"] == "./."
    assert pd.isna(missing["DP"]) and pd.isna(missing["VAF"])


def test_load_real_dataset(data_vcf):
    t = load_vcf(data_vcf)
    assert len(t.samples) == 10
    assert len(t.variants) == 100
    assert len(t.calls) == 1000
    assert t.calls["VAF"].dropna().between(0, 1).all()
