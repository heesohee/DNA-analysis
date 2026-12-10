"""변이 주석(Consequence, HGVSp)을 해석하는 함수."""

from __future__ import annotations

import re
from typing import NamedTuple

import pandas as pd

from .config import CONSEQUENCE_SCORES, DEFAULT_CONSEQUENCE_SCORE

_THREE_TO_ONE = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
    "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
    "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Ter": "*",
    "Sec": "U", "Pyl": "O",
}
_AA = r"[A-Z][a-z]{2}|[A-Z*]"
# p.V600E, p.Val600Glu, p.(Val600Glu), p.R213*, p.K12_G13del, p.G12fs ...
_HGVSP_RE = re.compile(rf"p\.\(?(?P<ref>{_AA})(?P<pos>\d+)(?P<alt>{_AA})?")


class ProteinChange(NamedTuple):
    ref: str | None
    pos: int | None
    alt: str | None

    @property
    def label(self) -> str:
        if self.pos is None:
            return ""
        return f"{self.ref or ''}{self.pos}{self.alt or ''}"


def _one_letter(aa: str | None) -> str | None:
    if aa is None:
        return None
    return _THREE_TO_ONE.get(aa, aa)


def parse_hgvsp(hgvsp: str | None) -> ProteinChange:
    """HGVSp 문자열에서 (참조 아미노산, 위치, 변이 아미노산)을 뽑는다.

    1글자/3글자 표기를 모두 받고, 결과는 1글자 표기로 돌려준다.
    indel·frameshift처럼 변이 아미노산이 없으면 ``alt`` 는 None.
    """
    if hgvsp is None or pd.isna(hgvsp):
        return ProteinChange(None, None, None)
    m = _HGVSP_RE.search(str(hgvsp))
    if not m:
        return ProteinChange(None, None, None)
    return ProteinChange(_one_letter(m["ref"]), int(m["pos"]), _one_letter(m["alt"]))


def consequence_score(consequence: str | None) -> int:
    """Consequence를 영향도 점수(0~3)로 바꾼다. 값이 없으면 0."""
    if consequence is None or pd.isna(consequence):
        return 0
    for term, score in CONSEQUENCE_SCORES.items():
        if term in consequence:
            return score
    return DEFAULT_CONSEQUENCE_SCORE
