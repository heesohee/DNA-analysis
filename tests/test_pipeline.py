from dna_analysis.pipeline import main


def test_cli_writes_tables_and_figures(data_vcf, tmp_path, capsys):
    main([str(data_vcf), "-o", str(tmp_path)])
    names = {p.name for p in tmp_path.iterdir()}
    assert {
        "variants.csv", "calls_long.csv", "calls_filtered.csv", "burden.csv",
        "oncoprint.png", "vaf_distribution.png", "lollipop.png",
        "sample_qc.csv", "annotation_issues.csv", "snv_spectrum.csv", "cooccurrence.csv",
        "sample_qc.png", "snv_spectrum.png", "cooccurrence.png",
    } <= names
    assert "10 samples, 100 variants" in capsys.readouterr().out
