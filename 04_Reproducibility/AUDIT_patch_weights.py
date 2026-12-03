# -*- coding: utf-8 -*-
"""Patch all remaining scripts that still use the wrong IVW weight w = 1/se_exposure^2.

Correct IVW (on the regression through origin  by = b*bx):
    w_i  = 1 / se(by_i)^2
    b    = sum(w bx by) / sum(w bx^2)
    se   = 1 / sqrt(sum(w bx^2))

Every replacement is logged with file, line number, before and after, so the
audit trail stays reproducible.
"""
import io
import os
import re
import sys

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
WD = r"G:\Gutai 3\coloc_work"

# explicit (file, exact_old_line, exact_new_line) triples -- no regex guessing
PATCHES = [
    ("mr_ra_ukb_ild_fixed.py",
     "w=1/sx**2",
     "w=1/sy**2"),

    ("mr_step1_inflam.py",
     "    w = 1.0 / sx ** 2",
     "    w = 1.0 / sy ** 2"),

    ("mr_step1_robust.py",
     '    w = 1.0 / np.array([r["sx"] for r in rows]) ** 2',
     '    w = 1.0 / np.array([r["sy"] for r in rows]) ** 2'),

    ("mr_step2_inflam.py",
     '    w = 1.0 / np.array([r["sx"] for r in rows]) ** 2',
     '    w = 1.0 / np.array([r["sy"] for r in rows]) ** 2'),

    ("mr_mediation_final.py",
     '    w = 1.0 / np.array([r["sx"] for r in rows]) ** 2',
     '    w = 1.0 / np.array([r["sy"] for r in rows]) ** 2'),

    ("mr_ild_to_ra.py",
     "w=1/sx**2",
     "w=1/sy**2"),

    ("mr_egtl_final.py",
     '    sx=np.array([r["sx"] for r in rr]); sy=np.array([r["sy"] for r in rr]); w=1/sx**2',
     '    sx=np.array([r["sx"] for r in rr]); sy=np.array([r["sy"] for r in rr]); w=1/sy**2'),

    ("mr_egtl_pruned.py",
     "    w=1/sx**2",
     "    w=1/sy**2"),

    ("mr_egtl_robust.py",
     '    sx=np.array([r["sx"] for r in rr]); ww=1/sx**2',
     '    sx=np.array([r["sx"] for r in rr]); ww=1/sy**2'),
]

def main():
    log = []
    print("=" * 100)
    print("PATCH: replace wrong IVW weight 1/sx^2 -> 1/sy^2")
    print("=" * 100)

    for fname, old, new in PATCHES:
        path = os.path.join(WD, fname)
        if not os.path.exists(path):
            print("  MISSING  %s" % fname)
            continue
        src = io.open(path, encoding="utf-8", errors="replace").read()
        cnt = src.count(old)
        if cnt == 0:
            # maybe already fixed -- confirm the correct version is present
            ok = src.count(new) > 0
            print("  %-28s old=%d  (already fixed? %s)" % (fname, cnt, ok))
            log.append(dict(file=fname, changed=0, already_fixed=ok))
            continue
        lines = src.splitlines()
        hit_lines = [i + 1 for i, L in enumerate(lines) if old in L]
        src2 = src.replace(old, new)
        io.open(path, "w", encoding="utf-8", newline="").write(src2)
        print("  %-28s replaced %d occurrence(s) at line(s) %s"
              % (fname, cnt, hit_lines))
        log.append(dict(file=fname, changed=cnt, lines=hit_lines,
                        old=old.strip(), new=new.strip()))

    # verification pass: no 1/sx^2 left in the *ivw* context
    print("\n" + "=" * 100)
    print("VERIFY: scan all .py for remaining exposure-SE weighting")
    print("=" * 100)
    leftovers = []
    for f in sorted(os.listdir(WD)):
        if not f.endswith(".py"):
            continue
        s = io.open(os.path.join(WD, f), encoding="utf-8", errors="replace").read()
        for i, L in enumerate(s.splitlines(), 1):
            stripped = L.strip()
            if stripped.startswith("#") or stripped.startswith('"""') or stripped.startswith("'"):
                continue
            if re.search(r'\bw{1,2}\s*=\s*1(?:\.0)?\s*/\s*(?:np\.array\(\[.*?[\'"]sx[\'"]|sx\s*\*\*\s*2)', L):
                leftovers.append((f, i, stripped[:100]))
    if leftovers:
        for f, i, code in leftovers:
            print("  !! %-28s L%-4d %s" % (f, i, code))
    else:
        print("  (none) no exposure-SE weighting remains")

    import json
    with open(os.path.join(WD, "AUDIT_weight_patch_log.json"), "w",
              encoding="utf-8") as fh:
        json.dump(dict(patches=log,
                       residual=leftovers), fh, ensure_ascii=False, indent=1)
    print("\n-> AUDIT_weight_patch_log.json")

if __name__ == "__main__":
    main()
