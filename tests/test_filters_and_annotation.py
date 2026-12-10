import pytest

from dna_analysis import FilterConfig, filter_calls, load_vcf, variant_burden
from dna_analysis.annotation import ProteinChange, consequence_score, parse_hgvsp
from dna_analysis.plots import lollipop_table, oncoprint_matrix


def _kept(calls, config=FilterConfig()):
    out = filter_calls(calls, config)
    return set(zip(out["ID"], out["Sample"]))


def test_default_filter(mini_vcf):
    calls = load_vcf(mini_vcf).calls
    kept = _kept(calls)
    # v_kras/S1: VUS지만 핫스팟 유전자라 유지 / S2는 DP 10이라 제외
    # v_path/S1: 통과 / S2는 VAF 0.04라 제외
    # v_vus: 핫스팟이 아닌 VUS라 제외, v_syn: synonymous라 제외, v_lowq: FILTER가 PASS가 아님
    # v_common: 집단 빈도 AF 0.2라 제외
    assert kept == {("v_kras", "S1"), ("v_path", "S1")}


def test_hotspot_rescue_can_be_disabled(mini_vcf):
    calls = load_vcf(mini_vcf).calls
    assert _kept(calls, FilterConfig(rescue_hotspots=False)) == {("v_path", "S1")}


def test_rare_variant_filter(mini_vcf):
    calls = load_vcf(mini_vcf).calls
    assert ("v_common", "S1") not in _kept(calls)
    assert ("v_common", "S1") in _kept(calls, FilterConfig(max_af=None))
    assert ("v_common", "S1") in _kept(calls, FilterConfig(max_af=0.5))


def test_filter_thresholds_are_configurable(mini_vcf):
    calls = load_vcf(mini_vcf).calls
    loose = FilterConfig(min_vaf=0.0, require_pass=False)
    assert {("v_path", "S2"), ("v_lowq", "S1")} <= _kept(calls, loose)


def test_is_hotspot_flag(mini_vcf):
    out = filter_calls(load_vcf(mini_vcf).calls).set_index("ID")
    assert out.loc["v_kras", "is_hotspot"]
    assert not out.loc["v_path", "is_hotspot"]


def test_variant_burden(mini_vcf):
    calls = load_vcf(mini_vcf).calls
    b = variant_burden(calls, filter_calls(calls)).set_index("Sample")
    assert b.loc["S1", "carried"] == 6 and b.loc["S1", "filtered"] == 2
    assert b.loc["S2", "carried"] == 3 and b.loc["S2", "filtered"] == 0


@pytest.mark.parametrize(
    ("hgvsp", "expected"),
    [
        ("p.V600E", ProteinChange("V", 600, "E")),
        ("p.Val600Glu", ProteinChange("V", 600, "E")),
        ("p.(Gly12Asp)", ProteinChange("G", 12, "D")),
        ("p.Gln37Ter", ProteinChange("Q", 37, "*")),
        ("p.R213*", ProteinChange("R", 213, "*")),
        ("p.K12_G13del", ProteinChange("K", 12, None)),
        ("p.Lys1234fs", ProteinChange("K", 1234, None)),
        ("c.35G>A", ProteinChange(None, None, None)),
        (None, ProteinChange(None, None, None)),
    ],
)
def test_parse_hgvsp(hgvsp, expected):
    assert parse_hgvsp(hgvsp) == expected


def test_consequence_score():
    assert consequence_score("stop_gained") == 3
    assert consequence_score("missense_variant&splice_region_variant") == 2
    assert consequence_score("synonymous_variant") == 1
    assert consequence_score("intron_variant") == 1
    assert consequence_score(None) == 0


def test_oncoprint_and_lollipop_tables(mini_vcf):
    t = load_vcf(mini_vcf)
    kept = filter_calls(t.calls)
    m = oncoprint_matrix(kept, genes=["KRAS", "STK11"], samples=t.samples)
    assert m.loc["KRAS"].tolist() == [2, 0]
    assert m.loc["STK11"].tolist() == [3, 0]

    lp = lollipop_table(kept, genes=["KRAS", "STK11"]).set_index("Gene")
    assert lp.loc["KRAS", "AApos"] == 12 and lp.loc["KRAS", "Label"] == "G12D"
    assert lp.loc["STK11", "Label"] == "Q37*"
