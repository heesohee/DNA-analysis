from pathlib import Path

import matplotlib
import pytest

matplotlib.use("Agg")

DATA_VCF = Path(__file__).resolve().parents[1] / "data" / "synthetic_wes_annotated.vcf"

# 필터 조건을 하나씩 건드리는 작은 VCF. 변이마다 한 가지 조건에서 걸리도록 만들었다.
MINI_VCF = """\
##fileformat=VCFv4.2
##contig=<ID=chr12>
##FILTER=<ID=LowQual,Description="low quality">
##INFO=<ID=AF,Number=A,Type=Float,Description="AF">
##INFO=<ID=CLNSIG,Number=.,Type=String,Description="clinsig">
##INFO=<ID=CSQ,Number=.,Type=String,Description="VEP. Format: Allele|Gene|Feature|Consequence|HGVSp|CLIN_SIG|AF|BIOTYPE">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
chr12\t100\tv_kras\tC\tT\t50\tPASS\tAF=0.01;CSQ=T|KRAS|ENST1|missense_variant|p.G12D|VUS|0.01|protein_coding\tGT:AD:DP:GQ\t0/1:20,20:40:99\t0/1:5,5:10:99
chr12\t200\tv_path\tC\tT\t50\tPASS\tAF=0.002;CSQ=T|STK11|ENST2|stop_gained|p.Gln37Ter|Pathogenic|0.002|protein_coding\tGT:AD:DP:GQ\t1/1:0,50:50:99\t0/1:48,2:50:99
chr12\t300\tv_vus\tC\tT\t50\tPASS\tAF=0.03;CSQ=T|STK11|ENST2|missense_variant|p.R10W|VUS|0.03|protein_coding\tGT:AD:DP:GQ\t0/1:20,20:40:99\t0/0:40,0:40:99
chr12\t400\tv_syn\tC\tT\t50\tPASS\tCLNSIG=Pathogenic;CSQ=T|STK11|ENST2|synonymous_variant|p.L5L||.|protein_coding\tGT:AD:DP:GQ\t0/1:20,20:40:99\t0/1:20,20:40:10
chr12\t500\tv_lowq\tC\tT\t50\tLowQual\tCSQ=T|STK11|ENST2|frameshift_variant|p.K7fs|Pathogenic|0.01|protein_coding\tGT:AD:DP:GQ\t0/1:20,20:40:99\t./.:.:.:.
chr12\t600\tv_common\tA\tG\t50\tPASS\tAF=0.2;CSQ=G|STK11|ENST2|missense_variant|p.T50A|Pathogenic|0.2|protein_coding\tGT:AD:DP:GQ\t0/1:20,20:40:99\t0/0:40,0:40:99
"""


@pytest.fixture
def mini_vcf(tmp_path: Path) -> Path:
    path = tmp_path / "mini.vcf"
    path.write_text(MINI_VCF)
    return path


@pytest.fixture
def data_vcf() -> Path:
    return DATA_VCF
