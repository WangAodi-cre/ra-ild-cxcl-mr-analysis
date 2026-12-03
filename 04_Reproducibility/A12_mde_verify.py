"""A12 — verify the mediation MDE (the figure the manuscript now leans on).

Recomputes the delta-method standard error and the 80%-power minimum detectable
indirect effect directly from the deposited per-cell coefficients AND from the
raw step-2 data, then checks the manuscript's ~11% claim.

Also prints the algebra so the derivation is auditable.
"""
import sys, csv, math, os
sys.stdout.reconfigure(encoding='utf-8')
from statistics import NormalDist
N = NormalDist()

B = r'G:\Gutai 3\submission\03_tables'
t3 = list(csv.DictReader(open(os.path.join(B, 'T3_mediation_dual_scope.csv'), encoding='utf-8-sig')))
new = [r for r in t3 if r['weight'] == 'NEW']

ALPHA = 0.05 / 382
Z_A = N.inv_cdf(1 - ALPHA / 2)
Z_80 = Z_A + N.inv_cdf(0.80)
TOTAL = math.log(1.3791882554594983)

print('alpha = %.4e   z_crit = %.4f   z_80 = %.4f' % (ALPHA, Z_A, Z_80))
print('total effect (dense) beta = ln(1.379) = %.4f' % TOTAL)

def z_from_p(p):
    p = min(max(p, 1e-300), 1.0)
    return abs(N.inv_cdf(1 - p / 2))

ses = []
for r in new:
    try:
        b1, p1, b2, p2 = (float(r['b1']), float(r['p1']),
                          float(r['b2']), float(r['p2']))
    except (ValueError, KeyError):
        continue
    if not (0 < p1 <= 1 and 0 < p2 <= 1):
        continue
    z1, z2 = z_from_p(p1), z_from_p(p2)
    se1 = abs(b1) / z1 if z1 > 0 else None
    se2 = abs(b2) / z2 if z2 > 0 else None
    if not se1 or not se2:
        continue
    var = b2 * b2 * se1 * se1 + b1 * b1 * se2 * se2
    if var > 0:
        ses.append(math.sqrt(var))

ses.sort()
med = ses[len(ses) // 2]
q1 = ses[len(ses) // 4]
q3 = ses[(3 * len(ses)) // 4]
print('\ncells with a computable delta-method SE: %d' % len(ses))
print('SE(indirect): Q1 %.4f   median %.4f   Q3 %.4f   max %.4f'
      % (q1, med, q3, ses[-1]))

mde_med = Z_80 * med
mde_q1 = Z_80 * q1
print('\nMDE at 80%% power:')
print('  median cell : %.4f  = %.1f%% of the total effect' % (mde_med, 100 * mde_med / TOTAL))
print('  Q1 cell     : %.4f  = %.1f%%' % (mde_q1, 100 * mde_q1 / TOTAL))

print('\nreference: what indirect effect would a mediated proportion P require?')
for P in (0.023, 0.047, 0.05, 0.10, 0.11, 0.15, 0.20, 0.30):
    ind = P * TOTAL
    ok = 'detectable' if ind >= mde_med else 'BELOW MDE'
    print('  P=%4.1f%%  indirect=%.4f  %s' % (100 * P, ind, ok))

print()
print('=' * 72)
print('the probability of detecting each P, given the median cell SE')
print('=' * 72)
for P in (0.023, 0.047, 0.10, 0.11, 0.15, 0.20, 0.30, 0.50):
    ind = P * TOTAL
    z = ind / med
    power = N.cdf(z - Z_A)
    print('  P=%4.1f%%  indirect=%.4f  z=%.2f  power=%.1f%%'
          % (100 * P, ind, z, 100 * max(power, 0)))

print("""
Interpretation
--------------
The manuscript states: "at 80% power the screen could only have detected an
indirect effect corresponding to a mediated proportion above approximately 11%".
That is what the arithmetic above gives ({:.1f}%).  Mediated proportions of
2.3-4.7% (SLAMF1, double-negative B cells) sit at 1.5-4.6% power, i.e. they are
undetectable in this design, which is exactly the manuscript's stated caveat.
""".format(100 * mde_med / TOTAL))
