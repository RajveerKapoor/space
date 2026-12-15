"""Parse Riess et al. 2021 (ApJL 908, L6) Table 1 from the arXiv LaTeX source into CSV.

Columns: name, logP, F555W, F814W, F160W (+sigmas), mHW (Wesenheit, CRNL included), sigma_mHW,
FeH, plx_phot_R16, plx_EDR3 (L21-corrected, errors already inflated by 10%), flags.
'*'  = unreliable EDR3 parallax (GOF>12.5), '**' = possible outlier (S Vul, SV Vul).
"""
import re, sys, pandas as pd

src = sys.argv[1] if len(sys.argv) > 1 else "rk-4/data/cepheids/riess2021_table1.tex"
out = sys.argv[2] if len(sys.argv) > 2 else "rk-4/data/cepheids/riess2021_mw_cepheids.csv"
rows = []
for line in open(src):
    if "&" not in line or "colhead" in line or "multicolumn" in line:
        continue
    cells = [c.strip() for c in line.replace("\\\\", "").split("&")]
    if len(cells) != 15:
        continue
    name = cells[0]
    flag = "**" if "$^*$$^*$" in name else ("*" if "$^*$" in name else "")
    name = re.sub(r"\$\^[*e]\$", "", name).strip()
    def f(x):
        x = x.strip()
        return float("nan") if x in ("\\nd", "") else float(x)
    v = [f(c) for c in cells[1:]]
    rows.append(dict(name=name, flag=flag, logP=v[0], F555W=v[1], e555=v[2], F814W=v[3], e814=v[4],
                     F160W=v[5], e160=v[6], mHW=v[7], e_mHW=v[8], FeH=v[9], plx_phot_R16=v[10],
                     e_plx_phot_R16=v[11], plx_EDR3=v[12], e_plx_EDR3=v[13]))
df = pd.DataFrame(rows)
df.to_csv(out, index=False)
print(len(df), "Cepheids;", (df.flag == "*").sum(), "unreliable EDR3;", (df.flag == "**").sum(), "possible outliers")
