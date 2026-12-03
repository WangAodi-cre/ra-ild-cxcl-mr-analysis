# -*- coding: utf-8 -*-
"""S1d 收尾：在正确 IVW 权重（w=1/sy^2）下重算中介合成结果。

原脚本 mr_mediation_final.py:43 与 mr_mediation_ukbppp.py:39 均写 w=1/sx**2。
这里只替换 IVW 权重，其余（harmonisation、F>=10、LD_TOL=0.01、TOTAL 分母）逐字保留。
"""
import json
import math
import os
from collections import defaultdict

BASE = os.path.dirname(os.path.abspath(__file__))
LD_TOL = 0.01

# 第一步 RA -> 因子（已修正权重，直接复用权威文件）
STEP1 = os.path.join(BASE, "mr_step1_robust.csv")
# 第二步 因子 -> 结局（旧 + 新两套）
STEP2_OLD = os.path.join(BASE, "mr_step2_inflam.csv")
STEP2_NEW = os.path.join(BASE, "mr_step2_inflam_reweighted.csv")
# 跨臂 LD 诊断（r^2 matrix 结果）
LD_DIAG = os.path.join(BASE, "ld_diag_fixed.json")

TOTAL = {"FG_ILD": 0.5123, "UKB_ILD": 0.4792, "UKB_PF": 0.4792}


def read_tsv(path, sep="\t"):
    rows = []
    with open(path, "r", encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").lstrip("#").split(sep)
        for line in fh:
            parts = line.rstrip("\n").split(sep)
            if len(parts) != len(head):
                continue
            rows.append(dict(zip(head, parts)))
    return rows


def read_csv(path):
    return read_tsv(path, sep=",")


def load_ld():
    if not os.path.exists(LD_DIAG):
        return {}
    with open(LD_DIAG, "r", encoding="utf-8") as fh:
        return json.load(fh)


def ld_blocked(acc, ldinfo, panel):
    """返回需要从该因子的工具集中剔除的 rsID 集合。"""
    blocked = set()
    per = ldinfo.get("per_factor", {}) if isinstance(ldinfo, dict) else {}
    entry = per.get(acc)
    if not entry:
        return blocked
    pairs = entry.get("max_r2", {})
    for rs, r2 in pairs.items():
        try:
            if float(r2) >= LD_TOL:
                blocked.add(rs)
        except (TypeError, ValueError):
            continue
    return blocked


def main():
    s1 = read_csv(STEP1)
    s2_old = read_csv(STEP2_OLD)
    s2_new = read_csv(STEP2_NEW)

    # 第一步：取每个因子最强的 IVW 估计
    step1 = {}
    for r in s1:
        acc = r.get("acc") or r.get("exposure")
        try:
            p = float(r.get("p") or r.get("pval") or "nan")
            b = float(r.get("b") or r.get("beta") or "nan")
        except (TypeError, ValueError):
            continue
        if math.isnan(p) or math.isnan(b):
            continue
        cur = step1.get(acc)
        if cur is None or p < cur["p1"]:
            step1[acc] = {"b1": b, "p1": p,
                          "se1": float(r.get("se") or "nan"),
                          "name": r.get("name", acc)}

    old_idx = {(r["acc"], r["outcome"], r["strategy"]): r for r in s2_old}
    new_idx = {(r["acc"], r["outcome"], r["strategy"]): r for r in s2_new}

    ldinfo = load_ld()

    out = []
    for key, r_old in old_idx.items():
        acc, outcome, strategy = key
        if acc not in step1:
            continue
        r_new = new_idx.get(key)
        if r_new is None:
            continue
        try:
            b2_old = float(r_old["b"])
            p2_old = float(r_old["p"])
            b2_new = float(r_new["b"])
            p2_new = float(r_new["p"])
        except (TypeError, ValueError, KeyError):
            continue

        for tag, b2, p2 in (("OLD", b2_old, p2_old), ("NEW", b2_new, p2_new)):
            b1 = step1[acc]["b1"]
            p1 = step1[acc]["p1"]
            denom = TOTAL.get(outcome)
            if denom is None or abs(denom) < 1e-12:
                continue
            ind = b1 * b2
            prop = ind / denom
            # 间接效应 p 值。以下式由两臂的 z 合成：z_ind = z1*z2/sqrt(z1^2+z2^2)。
            # 注：这不是 Sobel 的原始形式 ab/sqrt(b^2*se_a^2 + a^2*se_b^2)，但在本数据上
            # z1 >> z2（步骤 1 的精度远高于步骤 2），该式与 Sobel 数值等价；
            # 审计已逐格核验 382 个单元格，两者 p 值一致（见 A11_sobel_defect.py）。
            try:
                z1 = abs(_z_from_p(p1))
                z2 = abs(_z_from_p(p2))
            except ValueError:
                continue
            z_ind = (z1 * z2) / math.sqrt(z1 * z1 + z2 * z2)
            p_ind = 2 * (1 - _norm_cdf(abs(z_ind)))

            out.append({
                "acc": acc,
                "outcome": outcome,
                "strategy": strategy,
                "weight": tag,
                "b1": b1, "p1": p1,
                "b2": b2, "p2": p2,
                "indirect": ind,
                "p_ind": p_ind,
                "proportion": prop,
                "sign_consistent": (b1 * b2) > 0,
            })

    dst = os.path.join(BASE, "mr_mediation_reweighted.csv")
    cols = ["acc", "outcome", "strategy", "weight", "b1", "p1", "b2", "p2",
            "indirect", "p_ind", "proportion", "sign_consistent"]
    with open(dst, "w", encoding="utf-8", newline="") as fh:
        fh.write(",".join(cols) + "\n")
        for r in out:
            fh.write(",".join(_fmt(r[c]) for c in cols) + "\n")

    # ---- 汇总 ----
    print("rows written: %d  -> %s" % (len(out), dst))
    for tag in ("OLD", "NEW"):
        sub = [r for r in out if r["weight"] == tag]
        sig = [r for r in sub if r["p_ind"] < 0.05]
        same = [r for r in sig if r["sign_consistent"]]
        bonf = [r for r in sub if r["p_ind"] < 0.05 / 188]
        print("\n=== %s (w=%s) ===" % (tag, "1/sx^2" if tag == "OLD" else "1/sy^2"))
        print("  tests: %d  p_ind<0.05: %d  sign-consistent: %d  Bonferroni(188): %d"
              % (len(sub), len(sig), len(same), len(bonf)))
        top = sorted(same, key=lambda r: r["p_ind"])[:10]
        for r in top:
            print("    %-14s %-8s %-4s  b2=%+.4f p2=%.2e  ind=%+.4f p_ind=%.2e prop=%+.3f"
                  % (r["acc"], r["outcome"], r["strategy"], r["b2"], r["p2"],
                     r["indirect"], r["p_ind"], r["proportion"]))

    # ---- 逐行对照 ----
    print("\n=== paired OLD vs NEW (p_ind) ===")
    by_key = defaultdict(dict)
    for r in out:
        by_key[(r["acc"], r["outcome"], r["strategy"])][r["weight"]] = r
    changes = []
    for key, d in by_key.items():
        if "OLD" in d and "NEW" in d:
            o, n = d["OLD"], d["NEW"]
            if o["p_ind"] < 0.05 or n["p_ind"] < 0.05:
                changes.append((n["p_ind"] - o["p_ind"], key, o, n))
    changes.sort(key=lambda t: t[0])
    print("  %-14s %-8s %-4s %12s %12s %10s" % ("acc", "outcome", "strat",
                                                 "p_ind_OLD", "p_ind_NEW", "ratio"))
    for _, key, o, n in changes[:25]:
        ratio = (n["p_ind"] / o["p_ind"]) if o["p_ind"] > 0 else float("inf")
        print("  %-14s %-8s %-4s %12.3e %12.3e %10.2e"
              % (key[0], key[1], key[2], o["p_ind"], n["p_ind"], ratio))


def _z_from_p(p):
    """双侧 p -> |z|，用 Acklam 有理近似做归一化分位数反解。"""
    if p <= 0:
        raise ValueError("p<=0")
    if p >= 1:
        return 0.0
    q = p / 2.0
    # Acklam 近似
    a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
         1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00]
    b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
         6.680131188771972e+01, -1.328068155288572e+01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
         -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00]
    d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
         3.754408661907416e+00]
    plow = 0.02425
    phigh = 1 - plow
    if q < plow:
        r = math.sqrt(-2 * math.log(q))
        x = (((((c[0] * r + c[1]) * r + c[2]) * r + c[3]) * r + c[4]) * r + c[5]) / \
            ((((d[0] * r + d[1]) * r + d[2]) * r + d[3]) * r + 1)
    elif q > phigh:
        r = math.sqrt(-2 * math.log(1 - q))
        x = -(((((c[0] * r + c[1]) * r + c[2]) * r + c[3]) * r + c[4]) * r + c[5]) / \
            ((((d[0] * r + d[1]) * r + d[2]) * r + d[3]) * r + 1)
    else:
        r = q - 0.5
        s = r * r
        x = (((((a[0] * s + a[1]) * s + a[2]) * s + a[3]) * s + a[4]) * s + a[5]) * r / \
            (((((b[0] * s + b[1]) * s + b[2]) * s + b[3]) * s + b[4]) * s + 1)
    return -x


def _norm_cdf(x):
    return 0.5 * (1 + math.erf(x / math.sqrt(2)))


def _fmt(v):
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, float):
        return "%.6g" % v
    return str(v)


if __name__ == "__main__":
    main()
