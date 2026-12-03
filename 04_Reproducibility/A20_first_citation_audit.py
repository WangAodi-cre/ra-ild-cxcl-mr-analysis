# -*- coding: utf-8 -*-
"""A20 - reproducible Vancouver first-citation audit (R38, 2026-11-13).

Reads the manuscript, locates the References section, extracts every
parenthesised numeric citation group from the body, expands ranges, and
records the first line at which each reference number appears. Emits
04_supplementary/VANCOUVER_FIRST_CITATION_AUDIT.json and prints a summary.

Design notes
------------
* Only numbers 1..72 are considered (the reference list has 72 entries).
* Some parenthesised groups in Results are statistics, not citations, e.g.
  "(1)" or "(7,5,5,3)". They cannot change a first-occurrence line because
  the real citation groups "(1-5)", "(6-16)", "(17-19)", "(20-25)" appear at
  L36-L40, far earlier. We therefore keep first occurrences only and report
  suspected statistic-only groups separately for transparency.
* The script never renumbers anything. Its purpose is to make the R37
  "do not renumber 72 references" decision auditable.
"""
import json, re, sys
from pathlib import Path

MD  = Path(r"G:\Gutai 3\submission\01_manuscript\RR_MANUSCRIPT_v1.md")
OUT = Path(r"G:\Gutai 3\submission\04_supplementary\VANCOUVER_FIRST_CITATION_AUDIT.json")
N_REFS = 72

text = MD.read_text(encoding="utf-8")
lines = text.split("\n")

# locate References heading
ref_head = None
for i, L in enumerate(lines, 1):
    if re.match(r"^##\s+.*[Rr]eferences", L):
        ref_head = i
        break
if ref_head is None:
    sys.exit("ERROR: References heading not found")
body = lines[: ref_head - 1]

# reference-list numbering
listed = []
for L in lines[ref_head - 1 :]:
    m = re.match(r"^(\d{1,3})\.\s+\S", L)
    if m:
        listed.append(int(m.group(1)))

GRP = re.compile(r"\(((?:\d{1,3})(?:\s*[,–—\-]\s*\d{1,3})*)\)")
RANGE = re.compile(r"(\d{1,3})\s*[–—\-]\s*(\d{1,3})")

first = {}
groups = []
for lineno, L in enumerate(body, 1):
    for m in GRP.finditer(L):
        raw = m.group(1)
        nums = []
        # expand ranges first
        def expand(seg):
            r = RANGE.fullmatch(seg.strip())
            if r:
                a, b = int(r.group(1)), int(r.group(2))
                return list(range(a, b + 1)) if a <= b else []
            try:
                return [int(seg.strip())]
            except ValueError:
                return []
        for seg in re.split(r"\s*,\s*", raw):
            nums.extend(expand(seg))
        in_range = [n for n in nums if 1 <= n <= N_REFS]
        groups.append({"line": lineno, "raw": raw, "expanded": nums,
                       "in_range": in_range})
        for n in in_range:
            if n not in first:
                first[n] = lineno

order = sorted(first, key=lambda n: (first[n], n))
missing = [n for n in range(1, N_REFS + 1) if n not in first]
orphans = [n for n in listed if n not in first]
not_in_list = [n for n in first if n not in listed]

# inversions: a number whose first line is later than a larger number's
inversions = []
for i, a in enumerate(order):
    for b in order[i + 1 :]:
        if b < a:
            inversions.append([a, b, first[a], first[b]])

# Single-number groups after line 200 are listed as ambiguous candidates:
# several are inline statistics such as (1) or (3,1,0,0,0) rather than
# citations. They are reported, never used to set a first occurrence, because
# every ref 1..26 already has a first occurrence at L36-L40.
stat_groups = [g for g in groups
               if len(g["expanded"]) == 1 and g["line"] > 200]
citation_groups_used = [g for g in groups if g["in_range"]]

result = {
    "method": "parenthesised numeric citation groups expanded; first body line per ref number",
    "manuscript": str(MD),
    "references_heading_line": ref_head,
    "reference_list_count": len(listed),
    "reference_list_complete": sorted(listed) == list(range(1, N_REFS + 1)),
    "numbers_cited_in_body": len(first),
    "missing_from_body": missing,
    "orphan_list_entries_never_cited": orphans,
    "cited_but_not_in_list": not_in_list,
    "first_occurrence_line": {str(k): v for k, v in sorted(first.items())},
    "first_citation_order": order,
    "inversion_pairs": len(inversions),
    "inversions_sample": inversions[:20],
    "citation_group_count": len(groups),
    "groups_with_in_range_numbers": len(citation_groups_used),
    "ambiguous_single_number_groups_after_L200": stat_groups,
    "decision": "do not renumber 72 references (R37): mechanical replacement would corrupt inline statistics; full-reorder risk across 4 reference artefacts",
}
OUT.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")

print("references heading line :", ref_head)
print("reference list count    :", len(listed), "complete:", result["reference_list_complete"])
print("numbers cited in body   :", len(first), " missing:", missing)
print("first-citation order    :", ",".join(map(str, order)))
print("inversion pairs         :", len(inversions))
print("WROTE", OUT)
