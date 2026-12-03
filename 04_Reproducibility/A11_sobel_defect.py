"""A11 — quantify the effect of the mediation p-value defect.

The deposited code (mr_mediation_reweight.py, line ~123) computes the indirect
effect p-value as

    z_ind = z1 * z2 / sqrt(z1^2 + z2^2)

where z1, z2 are the |z| recovered from the step-1 and step-2 p-values.  That is
the formula for pooling evidence from two independent tests; it is not the Sobel
test for a product of coefficients, which is

    z_sobel = a*b / sqrt(b^2 se_a^2 + a^2 se_b^2).

This script recomputes both on the same cells and reports how many decisions the
difference changes.
"""
import sys, csv, math, os
sys.stdout.reconfigure(encoding='utf-8')
from statistics import NormalDist
N = NormalDist()

B = r'G:\Gutai 3\submission\03_tables'
T3 = os.path.join(B, 'T3_mediation_dual_scope.csv')

rows = list(csv.DictReader(open(T3, encoding='utf-8-sig')))
new = [r for r in rows if r['weight'] == 'NEW']
print('cells (NEW weights): %d' % len(new))

ALPHA_BONF = 0.05 / 382

def z_from_p(p):
    p = min(max(p, 1e-300), 1.0)
    return abs(N.inv_cdf(1 - p / 2))

def p_from_z(z):
    return 2 * (1 - N.cdf(abs(z)))

dep_better, sob_better, same, rows_out = 0, 0, 0, []
n_dep_sig = n_sob_sig = 0
for r in new:
    try:
        b1, p1 = float(r['b1']), float(r['p1'])
        b2, p2 = float(r['b2']), float(r['p2'])
        p_dep = float(r['p_ind'])
    except (ValueError, KeyError):
        continue
    if not (0 < p1 <= 1 and 0 < p2 <= 1):
        continue
    z1, z2 = z_from_p(p1), z_from_p(p2)
    se1 = abs(b1) / z1 if z1 > 0 else float('inf')
    se2 = abs(b2) / z2 if z2 > 0 else float('inf')

    # deposited formula
    z_dep = (z1 * z2) / math.sqrt(z1 * z1 + z2 * z2) if (z1 or z2) else 0.0
    # correct Sobel
    var = b2 * b2 * se1 * se1 + b1 * b1 * se2 * se2
    z_sob = abs(b1 * b2) / math.sqrt(var) if var > 0 else 0.0
    p_sob = p_from_z(z_sob)

    d_sig = p_dep < 0.05
    s_sig = p_sob < 0.05
    n_dep_sig += d_sig
    n_sob_sig += s_sig
    if d_sig and not s_sig:
        dep_better += 1
    elif s_sig and not d_sig:
        sob_better += 1
    else:
        same += 1
    rows_out.append({'acc': r['acc'], 'outcome': r['outcome'], 'strategy': r['strategy'],
                     'b1': b1, 'b2': b2, 'z_dep': z_dep, 'z_sob': z_sob,
                     'p_dep': p_dep, 'p_sob': p_sob,
                     'ratio': z_sob / z_dep if z_dep else float('nan')})

print()
print('%-58s %s' % ('', 'value'))
print('-' * 72)
print('%-58s %d' % ('cells significant at p<0.05, deposited formula', n_dep_sig))
print('%-58s %d' % ('cells significant at p<0.05, correct Sobel', n_sob_sig))
print('%-58s %d' % ('cells classified the same way by both formulas', same))
print('%-58s %d' % ('cells that gain significance with correct Sobel', sob_better))
print('%-58s %d' % ('cells that lose significance with correct Sobel', dep_better))

ratios = [r['ratio'] for r in rows_out if r['ratio'] == r['ratio']]
print()
print('ratio z_sobel / z_deposited :  median %.2f  min %.2f  max %.2f'
      % (sorted(ratios)[len(ratios) // 2], min(ratios), max(ratios)))
print('=> the deposited formula shrinks every |z| by a median factor of %.2f' %
      (1 / sorted(ratios)[len(ratios) // 2]))

print()
print('the 10 cells with the largest |z| under the correct Sobel:')
print('%-14s %-8s %-5s %9s %9s %11s %11s %6s' %
      ('acc', 'outcome', 'strat', 'b1', 'b2', 'p(dep)', 'p(sobel)', 'z ratio'))
for r in sorted(rows_out, key=lambda x: -x['z_sob'])[:10]:
    print('%-14s %-8s %-5s %+9.4f %+9.4f %11.2e %11.2e %6.2f'
          % (r['acc'], r['outcome'], r['strategy'], r['b1'], r['b2'],
             r['p_dep'], r['p_sob'], r['ratio']))

print()
print('=' * 72)
print('Sobel p-values at the Bonferroni threshold (%.2e):' % ALPHA_BONF)
n_bonf = sum(1 for r in rows_out if r['p_sob'] < ALPHA_BONF)
print('  cells surviving Bonferroni under correct Sobel: %d / %d' % (n_bonf, len(rows_out)))
for r in rows_out:
    if r['p_sob'] < ALPHA_BONF:
        print('    %s %s %s  p_sobel=%.3e' % (r['acc'], r['outcome'], r['strategy'], r['p_sob']))
