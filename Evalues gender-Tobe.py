"""E-values for the Gender logistic regression (Tobechukwu Kingsley Abor).
Odds ratios are converted to approximate risk ratios with RR ~ sqrt(OR), valid because
the outcome (male) is common (~55%).  E-value (VanderWeele & Ding, 2017):
  E = RR* + sqrt(RR* (RR* - 1)),  RR* = max(RR, 1/RR);
for the confidence limit closest to the null, E = 1 if the interval contains 1."""
import numpy as np, pandas as pd, sys
src = sys.argv[1] if len(sys.argv) > 1 else "tab_47_gender_odds_ratios.csv"
t = pd.read_csv(src)
def ev(rr):
    r = np.where(rr < 1, 1 / rr, rr)
    return r + np.sqrt(r * (r - 1))
t["RR"] = np.sqrt(t.odds_ratio); t["RR_low"] = np.sqrt(t.ci_low); t["RR_high"] = np.sqrt(t.ci_high)
t["E_point"] = ev(t.RR.values)
lim = np.where(t.RR < 1, t.RR_high, t.RR_low)           # limit closest to the null
cross = (t.RR_low <= 1) & (t.RR_high >= 1)
t["E_ci"] = np.where(cross, 1.0, ev(lim))
out = t[["predictor","odds_ratio","RR","RR_low","RR_high","E_point","E_ci","p_value"]]
out.to_csv("tab_47_gender_evalues.csv", index=False)
pd.set_option("display.width", 200); print(out.round(3).to_string(index=False))
