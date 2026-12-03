# -*- coding: utf-8 -*-
"""FIX 1: palindromic allele harmonisation is ambiguous with a flat AF tolerance.

The bug: with af_tol=0.30, a palindromic SNP where |af_exp - af_out| <= 0.30
is ALWAYS resolved as "same strand", even when the flipped hypothesis
(|af_exp - (1-af_out)| <= 0.30) is strictly closer. When both hypotheses fall
inside the tolerance the correct behaviour is to pick the NEARER one (and to
refuse when they are equally close, i.e. af_out ~ 0.5).

This affects 2 of the 17 usable RA->ILD instruments (rs2149083 A/G and
rs143365361 A/T), so the direction of those two SNPs must be re-checked.
"""
import io
import sys

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
PAL = {frozenset(("A", "T")), frozenset(("C", "G"))}


def harm_OLD(ex_ea, ex_oa, exp_af, o_ea, o_oa, o_beta, o_af, tol=0.30):
    """Previous behaviour: first matching hypothesis wins."""
    if frozenset((ex_ea, ex_oa)) in PAL and frozenset((o_ea, o_oa)) in PAL:
        if abs(exp_af - o_af) <= tol:
            return ("pal_same", o_beta)
        if abs(exp_af - (1 - o_af)) <= tol:
            return ("pal_flip", -o_beta)
        return (None, None)
    if ex_ea == o_ea and ex_oa == o_oa:
        sign, tag = 1, "match"
    elif ex_ea == o_oa and ex_oa == o_ea:
        sign, tag = -1, "swap"
    else:
        return (None, None)
    aligned = o_af if sign == 1 else (1 - o_af)
    if abs(exp_af - aligned) > tol:
        return (None, None)
    return (tag, sign * o_beta)


def harm_NEW(ex_ea, ex_oa, exp_af, o_ea, o_oa, o_beta, o_af, tol=0.30, min_gap=0.02):
    """Corrected: for palindromic pairs pick the NEARER strand hypothesis."""
    if frozenset((ex_ea, ex_oa)) in PAL and frozenset((o_ea, o_oa)) in PAL:
        d_same = abs(exp_af - o_af)          # same strand  -> beta unchanged
        d_flip = abs(exp_af - (1 - o_af))    # opposite     -> beta negated
        within_same = d_same <= tol
        within_flip = d_flip <= tol
        if within_same and within_flip:
            # both plausible -> decide by which is nearer; refuse if too close
            if abs(d_same - d_flip) < min_gap:
                return (None, None)          # unresolvable (AF ~ 0.5)
            return ("pal_same" if d_same < d_flip else "pal_flip",
                    o_beta if d_same < d_flip else -o_beta)
        if within_same:
            return ("pal_same", o_beta)
        if within_flip:
            return ("pal_flip", -o_beta)
        return (None, None)
    if ex_ea == o_ea and ex_oa == o_oa:
        sign, tag = 1, "match"
    elif ex_ea == o_oa and ex_oa == o_ea:
        sign, tag = -1, "swap"
    else:
        return (None, None)
    aligned = o_af if sign == 1 else (1 - o_af)
    if abs(exp_af - aligned) > tol:
        return (None, None)
    return (tag, sign * o_beta)


CASES = [
    ("identical",               "A", "G", 0.30, "A", "G", +0.5, 0.30, "match",    +0.5),
    ("swapped",                 "A", "G", 0.30, "G", "A", +0.5, 0.70, "swap",     -0.5),
    ("swap + AF inconsistent",  "A", "G", 0.30, "G", "A", +0.5, 0.30, None,       None),
    ("alt absent",              "A", "G", 0.30, "C", "T", +0.5, 0.30, None,       None),
    ("palindromic, clearly same","A", "T", 0.20, "A", "T", +0.5, 0.20, "pal_same", +0.5),
    ("palindromic, clearly flip","A", "T", 0.62, "A", "T", +0.5, 0.40, "pal_flip", -0.5),
    ("palindromic at 0.5 -> refuse", "A", "T", 0.50, "A", "T", +0.5, 0.50, None,   None),
    ("indel CT/C",              "CT", "C", 0.20, "CT", "C", +0.3, 0.20, "match",   +0.3),
]

print("=" * 100)
print("PALINDROMIC HARMONISATION: OLD vs NEW")
print("=" * 100)
print("%-32s %-14s %-14s %-10s" % ("case", "OLD", "NEW", "expected"))
print("-" * 100)
bad_old = bad_new = 0
for name, ea1, oa1, af1, ea2, oa2, b2, af2, etag, eb in CASES:
    t_old, b_old = harm_OLD(ea1, oa1, af1, ea2, oa2, b2, af2)
    t_new, b_new = harm_NEW(ea1, oa1, af1, ea2, oa2, b2, af2)
    ok_old = (t_old == etag)
    ok_new = (t_new == etag)
    if not ok_old:
        bad_old += 1
    if not ok_new:
        bad_new += 1
    print("%-32s %-14s %-14s %-10s   old=%s new=%s"
          % (name, "%s/%s" % (t_old, b_old), "%s/%s" % (t_new, b_new), etag,
             "OK" if ok_old else ">>>WRONG", "OK" if ok_new else ">>>WRONG"))

print()
print("OLD implementation failures: %d / %d" % (bad_old, len(CASES)))
print("NEW implementation failures: %d / %d" % (bad_new, len(CASES)))
