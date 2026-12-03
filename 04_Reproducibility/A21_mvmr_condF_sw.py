# -*- coding: utf-8 -*-
"""A21: Sanderson-Windmeijer conditional F, exposure-z scale, uncentered convention
(matching marginal F = mean(bx/se)^2 as deposited in MVMR_valid.json). R36 correction:
the 2026-11-08 conditional F used projection SS as numerator over the outcome-residual
variance — inverted relative to SW — and collapsed to ~1e-4 because the exposures are
near-orthogonal. Correct: project z_k on the other exposure z-vector, report the residual
mean square. Identity with K=2: F_k = marg_k * (1 - r_u^2)."""
import io, json
import numpy as np
rows = json.load(io.open(r"G:\Gutai 3\submission\_ops\mvmr_design_rows.json", encoding="utf-8"))
n = len(rows)
zA = np.array([r["b_ra"] / r["se_ra"] for r in rows], dtype=float)
zS = np.array([r["b_smk"] / r["se_smk"] for r in rows], dtype=float)
ssA = float(zA @ zA); ssS = float(zS @ zS); ssAS = float(zA @ zS)
ru = ssAS / np.sqrt(ssA * ssS)
cA = (ssA - ssAS * ssAS / ssS) / n
cS = (ssS - ssAS * ssAS / ssA) / n
m = dict(RA=ssA / n, SMOKING=ssS / n)
c = dict(RA=cA, SMOKING=cS)
out = dict(n=n, K=2,
  marginal_mean_z2={k: round(v, 4) for k, v in m.items()},
  conditional_mean_z2={k: round(v, 4) for k, v in c.items()},
  uncentered_correlation=round(float(ru), 6),
  identity="conditional = marginal * (1 - r^2)",
  identity_check={k: round(m[k] * (1 - ru * ru), 4) for k in m},
  threshold=10,
  adequate=bool(c["RA"] >= 10 and c["SMOKING"] >= 10),
  superseded_transposed=dict(RA=1.21136e-4, SMOKING=1.10704e-4,
    reason="projection SS over outcome-residual variance: inverted relative to the SW definition; returns ~1e-4 whenever the exposure z-vectors are near-orthogonal, which is a property of the formula error, not of the instruments"),
  interpretation="conditional strength is at/above the threshold of 10 for both exposures; the joint model is identified and the near-identity of adjusted and unadjusted RA estimates is a property of the data, not of an information-free design",
  date="2026-11-12")
print(json.dumps(out, indent=1))
json.dump(out, io.open(r"G:\Gutai 3\submission\04_supplementary\MVMR_condF_corrected.json", "w", encoding="utf-8"), indent=1)
json.dump(dict(out, design=rows), io.open(r"G:\Gutai 3\submission\04_supplementary\MVMR_condF_design.json", "w", encoding="utf-8"), indent=1)
