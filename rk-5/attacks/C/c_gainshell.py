"""Attack C, post hoc: the grey photon-gain epoch/shell (C1-iii). Data: T1 (PLAN.md) and the alpha3 host EPM ratio (BREAKTHROUGH.md 1.3)."""
import math
from math import sqrt, log
def z_from_p(p):
    lo, hi = 0.0, 40.0
    for _ in range(200):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if math.erfc(m / sqrt(2)) > p else (lo, m)
    return lo
p_epm = math.erfc(((1 - 0.918) / 0.042) / sqrt(2))      # SN II tailored EPM / ladder in ladder hosts; shell predicts 1.00
for lab, d in (('nominalPV', 6.8), ('doubledPV', 3.7)):
    pT = math.erfc(sqrt(d / 2))
    X = -2 * (log(pT) + log(p_epm))
    pc = math.exp(-X / 2) * (1 + X / 2)
    print(f"{lab}: T1 alone {z_from_p(pT):.2f} sigma; EPM-host pull {(1-0.918)/0.042:.2f}; T1+EPM (Fisher) {z_from_p(pc):.2f} sigma")
# FIRAS: an achromatic factor A on the CMB; residual of A*B(T) vs best B(T') is O(A-1)*shape. Required A-1 = 0.172 mag -> 0.172
print("required grey gain:", 10**(0.4*0.172) - 1)
