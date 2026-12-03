"""A15 — repair the one confirmed Methods defect.

`All IVW computations used w = 1/se_outcome^2` does not describe what the
deposited code does, and would not reproduce the reported estimates if applied
literally (A3: it inflates z by ~15x and destroys Cochran Q).  The code performs
standard IVW, i.e. weighted least squares of by on bx with weight 1/se_y^2,
which on the Wald-ratio scale is bx^2/se_y^2.  This rewrites the sentence to
describe the computation, gives the equivalence, and cites the routine.
"""
import sys
M = r'G:\Gutai 3\submission\01_manuscript\RR_MANUSCRIPT_v1.md'
t = open(M, encoding='utf-8').read()

old = ("All IVW computations used `w = 1/se_outcome²` (27); see the reproducibility archive "
       "for the derivation and verification of this weighting convention.")

new = ("All inverse-variance-weighted estimates were obtained by weighted least squares of "
       "the outcome effect on the exposure effect, with weight 1/se_outcome² at the level of "
       "the regression coefficients; on the Wald-ratio scale this is equivalent to weighting "
       "each ratio by bx²/se_outcome², the standard IVW estimator (27). Heterogeneity was "
       "assessed with Cochran's Q on the same weights, and the residual standard error was "
       "used to scale the standard error when Q exceeded its degrees of freedom. The routine "
       "that implements this is deposited as `mr_step1_robust.py` and `mr_step2_inflam.py`.")

if t.count(old) != 1:
    sys.exit('[FAIL] anchor count %d' % t.count(old))
t = t.replace(old, new, 1)

# the sentence is cited as (27) which is the Hu 2022 methods paper; keep the citation.
open(M, 'w', encoding='utf-8').write(t)
print('rewrote the IVW weighting sentence')
print()
print('new text:')
for line in new.split('. '):
    print('  ', line.strip() + '.')
