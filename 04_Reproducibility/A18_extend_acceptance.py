"""A18 — extend the acceptance harness with the audit-driven checks.

Appends checks for: instrument-set deposit, environment lock, dense-set
disclosure, the corrected IVW description, and the __pycache__ exclusion.
"""
import sys, os, re
sys.stdout.reconfigure(encoding='utf-8')

F = r'G:\Gutai 3\submission\05_methods_repro\L6_acceptance.py'
t = open(F, encoding='utf-8').read()

if 'AUDIT ROUND 2' in t:
    print('already extended')
else:
    anchor = "# ---------- summary ----------"
    if anchor not in t:
        sys.exit('[FAIL] anchor missing')
    extra = '''# ---------- AUDIT ROUND 2 : items raised by the rigor audit ----------
import glob as _glob
T0B = os.path.join(SUB, '03_tables', 'T0b_instrument_sets.tsv')
T0C = os.path.join(SUB, '03_tables', 'T0c_dense_reproduced.tsv')
ENV = os.path.join(SUB, '05_methods_repro', 'ENVIRONMENT.md')
REQ = os.path.join(SUB, '05_methods_repro', 'requirements.txt')

chk('instrument-set deposit exists (T0b)', os.path.exists(T0B))
if os.path.exists(T0B):
    _rows = [l for l in open(T0B, encoding='utf-8').read().split('\\n') if l.strip()][1:]
    chk('T0b covers all four thresholds', _rows and
        all(any(r.startswith(x) for r in _rows) for x in ('r2<0.001', 'r2<0.01', 'r2<0.1', 'r2<0.2')),
        '%d variant rows' % len(_rows))
chk('dense rebuild deposited (T0c)', os.path.exists(T0C))
chk('environment lock present', os.path.exists(ENV))
chk('requirements.txt present', os.path.exists(REQ))
if os.path.exists(REQ):
    _req = open(REQ, encoding='utf-8').read()
    chk('requirements pin the four core packages',
        all(p in _req for p in ('numpy==', 'pandas==', 'scipy==', 'matplotlib==')))

chk('manuscript cites the instrument-set deposit',
    'T0b_instrument_sets.tsv' in t)
chk('manuscript cites the dense rebuild', 'T0c_dense_reproduced.tsv' in t)
chk('manuscript states the software stack (§2.9)', '### 2.9 Software and environment' in t)
chk('manuscript discloses the dense-set reproducibility gap',
    'returns 53 and 67 variants' in t)
chk('IVW description matches the code (standard IVW)',
    'equivalent to weighting each ratio by' in t and 'w = 1/se_outcome' not in t)

_pyc = _glob.glob(os.path.join(SUB, '**', '__pycache__'), recursive=True)
chk('no __pycache__ in the submission', len(_pyc) == 0, '%d found' % len(_pyc))

'''
    t = t.replace(anchor, extra + anchor, 1)
    open(F, 'w', encoding='utf-8').write(t)
    print('extended L6_acceptance.py')

import subprocess
r = subprocess.run([sys.executable, F], capture_output=True, text=True)
print(r.stdout[-2500:])
if r.returncode:
    print(r.stderr[-1200:])
sys.exit(r.returncode)
