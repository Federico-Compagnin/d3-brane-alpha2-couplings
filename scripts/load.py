"""Minimal loader for the couplings (standard library only).

    from scripts.load import string_frame, einstein_frame
    S = string_frame()                      # list of dicts, exact Fraction coefficients
    wz4 = [t for t in S if t["sector"] == "wz_4"]
"""
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def string_frame(sector=None):
    """Terms c_j e^{m_j phi} O_j of the string-frame action; 'coef' is a Fraction."""
    doc = json.loads((ROOT / "string_frame/action.json").read_text())
    terms = [dict(t, coef=Fraction(t["coef"])) for t in doc["terms"]]
    return [t for t in terms if sector is None or t["sector"] == sector]


def einstein_frame(Q=None):
    """Terms c M of the charge classes Lambda_Q; 'coef' is a pair (re, im) of Fractions."""
    doc = json.loads((ROOT / "einstein_frame/lambda.json").read_text())
    terms = [dict(t, coef=(Fraction(t["coef_re"]), Fraction(t["coef_im"]))) for t in doc["terms"]]
    return [t for t in terms if Q is None or t["Q"] == Q]


if __name__ == "__main__":
    import collections
    S = string_frame()
    print(len(S), "string-frame terms:", dict(collections.Counter(t["sector"] for t in S)))
    E = einstein_frame()
    print(len(E), "Einstein-frame terms:", dict(collections.Counter((t["n_fields"], t["Q"]) for t in E)))
