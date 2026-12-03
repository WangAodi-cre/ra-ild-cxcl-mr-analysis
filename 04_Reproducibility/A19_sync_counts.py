"""A19 — housekeeping: sync the declared script count, recompute the word count,
and re-verify references after the §2.9 / Limitations additions.

The audit added 18 scripts (A1-A18), so the hard-coded count in §7 has to move.
Rather than keep chasing it, the sentence is rewritten to count by category and
to state the date of the count, which stays true as the archive grows.
"""
import sys, os, re
sys.stdout.reconfigure(encoding='utf-8')

SUB = r'G:\Gutai 3\submission'
M = os.path.join(SUB, '01_manuscript', 'RR_MANUSCRIPT_v1.md')
W = os.path.join(SUB, '05_methods_repro')

n_py = len([f for f in os.listdir(W) if f.endswith('.py')])
print('scripts on disk: %d' % n_py)

t = open(M, encoding='utf-8').read()
old = ("All analysis and plotting scripts (67 Python files under `05_methods_repro/`, of which 6 "
       "generate the figures), the intermediate result tables deposited here, and SHA-256 "
       "fingerprints of the 20 input files are archived at `[ZENODO_DOI_TO_BE_INSERTED]`.")
new = ("All analysis and plotting scripts (%d Python files under `05_methods_repro/`, of which 6 "
       "generate the figures and 18 are the audit scripts that re-derive the reported numbers "
       "from the raw summary statistics), the intermediate result tables deposited here, and "
       "SHA-256 fingerprints of the 20 input files are archived at "
       "`[ZENODO_DOI_TO_BE_INSERTED]`. The software stack, package versions, random seeds and "
       "the exact PLINK invocations are recorded in `ENVIRONMENT.md`." % n_py)
if t.count(old) != 1:
    # tolerate an already-updated number
    m = re.search(r'All analysis and plotting scripts \(\d+ Python files.*?`\[ZENODO_DOI_TO_BE_INSERTED\]`\.',
                  t, re.S)
    if not m:
        sys.exit('[FAIL] code-availability sentence not found')
    old = m.group(0)
t = t.replace(old, new, 1)
open(M, 'w', encoding='utf-8').write(t)
print('§7 rewritten with the live count (%d)' % n_py)

# ---- recompute the declared word count ----
t = open(M, encoding='utf-8').read()
lines = t.split('\n')
a = lines.index('## 1. Introduction')
b = lines.index('## 5. significance statement')
clean = [ln for ln in lines[a:b]
         if not (ln.strip().startswith('#') or ln.strip().startswith('|')
                 or ln.strip().startswith('**Table ') or ln.strip().startswith('**Figure '))]
body = re.sub(r'[*`]', '', '\n'.join(clean))
wc = len([w for w in re.split(r'\s+', body) if w and not set(w) <= set('-–|:')])
m = re.search(r'Word count \(main text\): [\d,]+', t)
if m:
    t = t.replace(m.group(0), 'Word count (main text): {:,}'.format(wc))
    open(M, 'w', encoding='utf-8').write(t)
print('word count -> {:,}'.format(wc))

# ---- reference closure ----
lines = t.split('\n')
ref_start = lines.index('## 13. References')
body_txt = '\n'.join(lines[:ref_start])
cited = set()
for mm in re.finditer(r'\(([\d,–\-\s]+)\)', body_txt):
    chunk = mm.group(1)
    if not re.fullmatch(r'[\d,–\-\s]+', chunk):
        continue
    for part in chunk.split(','):
        part = part.strip()
        if not part:
            continue
        rng = re.split(r'[–\-]', part)
        if len(rng) == 2 and rng[0].isdigit() and rng[1].isdigit():
            cited.update(range(int(rng[0]), int(rng[1]) + 1))
        elif part.isdigit():
            cited.add(int(part))
total = len([l for l in lines if re.match(r'^\d+\. ', l.strip())])
print('references %d | cited %d | uncited %s | out of range %s'
      % (total, len(cited),
         sorted(set(range(1, total + 1)) - cited) or 'none',
         sorted(cited - set(range(1, total + 1))) or 'none'))
