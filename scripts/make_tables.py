"""Generate the TSV files and the LaTeX tables from string_frame/action.json and einstein_frame/lambda.json.

usage: python3 scripts/make_tables.py            (run from the repository root; standard library only)
"""
import collections
import json
import re
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# index alphabet: a-h tangent (Greek), i-q normal (Latin), r-z ten-dimensional
INDEX = dict(zip("abcdefghijklmnopqrstuvwxyz",
                 (r"\alpha", r"\beta", r"\gamma", r"\delta", r"\epsilon", r"\zeta", r"\eta", r"\theta",
                  "a", "b", "c", "d", "e", "f", "g", "h", "i",
                  r"\mu", r"\nu", r"\rho", r"\sigma", r"\lambda", r"\kappa", r"\xi", r"\chi", r"\psi")))

# string frame letters
S_SYMBOL = {"F1": "F^{(1)}", "F3": "F^{(3)}", "F5": "F^{(5)}", "R": "R", "H": "H", "phi": r"\phi",
            "F": r"\mathcal F", "Om": r"\Omega", "epsT": r"(\varepsilon_T)", "epsN": r"(\varepsilon_N)",
            "C0": "C_0"}
# Einstein frame letters
E_SYMBOL = {"R": "R", "Om": r"\Omega", "F5": "F^{(5)}", "G": "G", "Gb": r"\overline{G}", "P": r"\mathcal{P}",
            "Pb": r"\overline{\mathcal{P}}", "Gw": r"\mathcal{W}", "Gwb": r"\overline{\mathcal{W}}",
            "epsT": r"(\varepsilon_T)", "epsN": r"(\varepsilon_N)"}


def sub(s):
    return "_{" + " ".join(INDEX[c] for c in s) + "}" if s else ""


def split_letter(letter):
    base = letter.lstrip("D")
    return len(letter) - len(base), base


def s_factor(letter, ix):
    n, base = split_letter(letter)
    conn = r"\widehat\nabla" if base in ("F", "Om") else r"\nabla"
    return "".join(conn + sub(c) for c in ix[:n]) + S_SYMBOL[base] + sub(ix[n:])


def e_factor(letter, ix):
    n, base = split_letter(letter)
    if base in ("Gw", "Gwb"):
        conn = r"\widehat{\mathcal D}"
    elif base == "Om":
        conn = r"\widehat\nabla"
    elif base in ("G", "Gb", "P", "Pb"):
        conn = r"\mathcal D"
    else:
        conn = r"\nabla"
    return "".join(conn + sub(c) for c in ix[:n]) + E_SYMBOL[base] + sub(ix[n:])


def operator(t, factor):
    return r"\,".join(factor(l, ix) for l, ix in zip(t["letters"], t["indices"]))


def frac(v):
    v = Fraction(v)
    return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"


def complex_coef(re_, im_):
    a, b = Fraction(re_), Fraction(im_)
    if b == 0:
        return frac(a)
    if a == 0:
        return frac(b) + r"\,\mathrm{i}"
    return frac(a) + ("+" if b > 0 else "-") + frac(abs(b)) + r"\,\mathrm{i}"


def width(o):
    return len(re.sub(r"\\[a-zA-Z]+|[{}_^\\, ()]", "", o))


HEAD = (r"{\small\setlength{\tabcolsep}{0pt}\setlength{\LTleft}{0pt}\setlength{\LTright}{0pt}" "\n"
        r"\begin{longtable}{@{}r@{\hspace{5pt}}r@{\hspace{4pt}}l@{\extracolsep{\fill}}r@{\extracolsep{0pt}\hspace{5pt}}r@{\hspace{4pt}}l@{}}" "\n")


def longtable(label, caption, blocks, wide=19):
    """blocks: list of (heading, [(number, coefficient, operator)])"""
    out = [HEAD, rf"\caption{{{caption}}}\label{{{label}}}\\" "\n", r"\toprule" "\n" r"\endfirsthead" "\n",
           rf"\multicolumn{{6}}{{@{{}}l}}{{\small Table~\ref{{{label}}} (continued)}}\\" "\n" r"\toprule" "\n" r"\endhead" "\n",
           r"\bottomrule" "\n" r"\endlastfoot" "\n"]
    for heading, rows in blocks:
        if heading:
            out.append(rf"\addlinespace[3pt]\multicolumn{{6}}{{@{{}}l}}{{{heading}\enspace\textit{{{len(rows)} term{'s' if len(rows) > 1 else ''}}}}}\\*" "\n")
        i = 0
        while i < len(rows):
            a = rows[i]
            b = rows[i + 1] if i + 1 < len(rows) else None
            cell = lambda r: rf"{{\scriptsize {r[0]}}} & ${r[1]}$ & ${r[2]}$"
            if width(a[2]) > wide:
                out.append(rf"{{\scriptsize {a[0]}}} & ${a[1]}$ & \multicolumn{{4}}{{@{{}}l@{{}}}}{{${a[2]}$}} \\" "\n")
                i += 1
            elif b is None or width(b[2]) > wide:
                out.append(cell(a) + r" & && \\" "\n")
                i += 1
            else:
                out.append(cell(a) + " & " + cell(b) + r" \\" "\n")
                i += 2
    out.append(r"\end{longtable}}" "\n")
    return "".join(out)


def m_heading(m):
    w = {0: "1", 1: r"\mathrm{e}^{\phi}", -1: r"\mathrm{e}^{-\phi}"}.get(m, rf"\mathrm{{e}}^{{{m}\phi}}")
    return rf"$\boldsymbol{{{w}}}$"


def tex_escape(s):
    return s.replace("_", r"\_") if "$" not in s and "\\" not in s else s


def string_frame():
    doc = json.loads((ROOT / "string_frame/action.json").read_text())
    by_sector = collections.OrderedDict((k, []) for k in doc["sectors"])
    for t in doc["terms"]:
        by_sector[t["sector"]].append(t)
    for key, info in doc["sectors"].items():
        rows = by_sector[key]
        stem = ROOT / "string_frame" / info["file"]
        with open(stem.with_suffix(".tsv"), "w") as f:
            f.write("id\tgroup\tn_fields\tn_RR\taction\tcoef\tm\tletters\tindices\tlatex\n")
            for t in rows:
                f.write("\t".join([t["id"], t["group"], str(t["n_fields"]), str(t["n_RR"]), t["action"], t["coef"],
                                   str(t["m"]), " ".join(t["letters"]), " ".join(t["indices"]),
                                   operator(t, s_factor)]) + "\n")
        groups = collections.OrderedDict()
        for t in rows:
            groups.setdefault(t["group"], []).append(t)
        parts = [f"% generated by scripts/make_tables.py from string_frame/action.json; do not edit by hand\n"]
        for g, (group, ts) in enumerate(groups.items(), 1):
            label = f"tab:{info['file']}-{g}" if len(groups) > 1 else f"tab:{info['file']}"
            caption = info["title"].replace("Delta_3", r"$\Delta_3$").replace("Delta_4", r"$\Delta_4$").replace(
                "C_0", "$C_0$").replace("R-R", "R--R").replace("NS-NS", "NS--NS")
            if group:
                caption += ". " + (group if group.endswith(".") else group + ".")
            numbered = {id(t): t["id"].split(":")[1] for t in ts}
            by_m = collections.OrderedDict()
            for t in sorted(ts, key=lambda t: t["m"]):
                by_m.setdefault(t["m"], []).append((numbered[id(t)], frac(t["coef"]), operator(t, s_factor)))
            parts.append(longtable(label, caption, [(m_heading(m), r) for m, r in by_m.items()]))
        stem.with_suffix(".tex").write_text("\n".join(parts))
        print(f"string_frame/{info['file']}: {len(rows)} terms")


def einstein_frame():
    doc = json.loads((ROOT / "einstein_frame/lambda.json").read_text())
    names = {2: "two", 3: "three", 4: "four"}
    groups = collections.OrderedDict()
    for t in doc["terms"]:
        groups.setdefault((t["Q"], t["n_fields"], t["action"]), []).append(t)
    for (Q, n, action), rows in sorted(groups.items()):
        stem = ROOT / "einstein_frame" / f"lambda{Q}_{names[n]}_fields_{action.lower()}"
        with open(stem.with_suffix(".tsv"), "w") as f:
            f.write("id\tQ\tn_fields\taction\tcontains_W\tcoef_re\tcoef_im\tletters\tindices\tlatex\n")
            for t in rows:
                f.write("\t".join([t["id"], str(Q), str(n), action, str(t["contains_W"]).lower(), t["coef_re"],
                                   t["coef_im"], " ".join(t["letters"]), " ".join(t["indices"]),
                                   operator(t, e_factor)]) + "\n")
        caption = (rf"$\Lambda_{{{Q}}}$, {names[n]} fields, {action} (" +
                   ("odd" if action == "WZ" else "even") + r" number of R--R fields in the real expansion). "
                   r"Each entry $c\,M$ stands for $c\,M+\bar c\,\overline{M}$.")
        body = [(r[0], complex_coef(r[1], r[2]), r[3]) for r in
                [(t["id"].split(":")[1], t["coef_re"], t["coef_im"], operator(t, e_factor)) for t in rows]]
        stem.with_suffix(".tex").write_text(
            "% generated by scripts/make_tables.py from einstein_frame/lambda.json; do not edit by hand\n" +
            longtable(f"tab:lambda{Q}-{names[n]}-{action.lower()}", caption, [("", body)]))
        print(f"einstein_frame/{stem.name}: {len(rows)} terms")
    ax = doc["axion_curvature"]["terms"]
    stem = ROOT / "einstein_frame" / "axion_curvature"
    with open(stem.with_suffix(".tsv"), "w") as f:
        f.write("id\tcoef\tm\tletters\tindices\tlatex\n")
        for t in ax:
            f.write("\t".join([t["id"], t["coef"], str(t["m"]), " ".join(t["letters"]), " ".join(t["indices"]),
                               operator(t, s_factor)]) + "\n")
    stem.with_suffix(".tex").write_text(
        "% generated by scripts/make_tables.py from einstein_frame/lambda.json; do not edit by hand\n" +
        longtable("tab:axion-curvature", r"The coupling of $C_0$ to the curvature, expanded with the Gauss and Ricci "
                  r"equations for $R_T$ and $R_N$ (string-frame components).",
                  [("", [(t["id"].split(":")[1], frac(t["coef"]), operator(t, s_factor)) for t in ax])]))
    print(f"einstein_frame/axion_curvature: {len(ax)} terms")


if __name__ == "__main__":
    string_frame()
    einstein_frame()
