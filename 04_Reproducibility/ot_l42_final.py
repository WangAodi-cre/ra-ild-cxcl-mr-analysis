#!/usr/bin/env python
"""L4.2  Open Targets drug-target scan, corrected Ensembl IDs.

The first attempt used four wrong Ensembl IDs (only CXCL10 was right; the
second slot returned OR6C4, an olfactory receptor). Correct IDs are resolved
here from the Open Targets `search` field itself, so the mapping is derived
rather than remembered.
"""
import io
import json
import os
import sys
import time
import urllib.request

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
W = os.path.dirname(os.path.abspath(__file__))
URL = "https://api.platform.opentargets.org/api/v4/graphql"
OUT = os.path.join(W, "locus_crossval")
os.makedirs(OUT, exist_ok=True)

MAXWAIT = 20


def gql(query, variables=None, tries=4):
    body = json.dumps({"query": query, "variables": variables or {}}).encode()
    last = None
    for k in range(tries):
        try:
            req = urllib.request.Request(
                URL, data=body,
                headers={"Content-Type": "application/json",
                         "Accept": "application/json",
                         "User-Agent": "Mozilla/5.0 (compatible; ra-ild-l42/1.0)"})
            with urllib.request.urlopen(req, timeout=90) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception as e:
            last = e
            time.sleep(2 + 3 * k)
    return {"error": str(last)}


# ---------------------------------------------------------------- 1. resolve
SEARCH = """
query($q: String!) {
  search(queryString: $q, entityNames: ["target"], page: {index: 0, size: 3}) {
    hits { id name entity }
  }
}
"""

GENES = ["CXCL9", "CXCL10", "CXCL11", "DSP", "MUC5B", "CXCL1", "CXCL5"]
resolved = {}
print("=" * 80)
print("1.  Ensembl ID resolution (from Open Targets search, not from memory)")
print("=" * 80)
for g in GENES:
    r = gql(SEARCH, {"q": g})
    hits = (((r.get("data") or {}).get("search") or {}).get("hits")) or []
    print(f"\n{g}:")
    for h in hits:
        print(f"   {h['id']:20s} {h['name'][:60]:60s} [{h.get('entity')}]")
    if hits:
        resolved[g] = hits[0]["id"]
print("\nresolved:", resolved)

# ---------------------------------------------------------------- 2. diseases
QS = """
query($ids: [String!]!) {
  targets(ensemblIds: $ids) {
    approvedSymbol
    associatedDiseases(page: {index: 0, size: 30}) {
      count
      rows { disease { id name } score }
    }
  }
}
"""

ids = [resolved[g] for g in ["CXCL9", "CXCL10", "CXCL11", "DSP", "MUC5B"] if g in resolved]
print("\n" + "=" * 80)
print("2.  Associated diseases")
print("=" * 80)
r = gql(QS, {"ids": ids})
if "error" in r:
    print("ERROR:", r["error"])
    sys.exit(1)
if r.get("errors"):
    print("GraphQL errors:", json.dumps(r["errors"], indent=1)[:2000])

FIBRO = ("fibros", "interstitial lung", "pulmonary fibrosis", "idiopathic",
         "scleroderma", "systemic sclerosis", "rheumatoid", "pneumon")
for t in (r.get("data") or {}).get("targets") or []:
    sym = t["approvedSymbol"]
    ad = t["associatedDiseases"]
    print(f"\n### {sym}   associatedDiseases.count = {ad['count']}")
    print(f"   {'rank':>4s}  {'disease':52s} {'score':>8s}")
    for i, row in enumerate(ad["rows"], 1):
        nm = row["disease"]["name"]
        mark = "  <-- fibrotic/immune" if any(k in nm.lower() for k in FIBRO) else ""
        print(f"   {i:4d}  {nm[:52]:52s} {row['score']:.4f}{mark}")

    hits = [row for row in ad["rows"]
            if any(k in row["disease"]["name"].lower()
                   for k in ("fibros", "interstitial lung", "pulmonary fibrosis",
                             "idiopathic", "systemic sclerosis", "scleroderma",
                             "rheumatoid", "pneumonia"))]
    print(f"   -> fibrotic/immune hits in top 30: {len(hits)}")

# ---------------------------------------------------------------- 3. tractability
QT = """
query($ids: [String!]!) {
  targets(ensemblIds: $ids) {
    approvedSymbol
    tractability { label value modality }
    chemicalProbes { id }
  }
}
"""
print("\n" + "=" * 80)
print("3.  Tractability and chemical probes")
print("=" * 80)
rt = gql(QT, {"ids": ids})
for t in (rt.get("data") or {}).get("targets") or []:
    print(f"\n### {t['approvedSymbol']}")
    for tr in t.get("tractability") or []:
        if tr["value"]:
            print(f"   {tr['modality']:12s} {tr['label']:34s} {tr['value']}")
    cp = t.get("chemicalProbes") or []
    print(f"   chemical probes: {len(cp)}")

# ---------------------------------------------------------------- 4. drugs
QDOI = """
query($efo: String!) {
  disease(efoId: $efo) {
    id name
    drugAndClinicalCandidates(page: {index: 0, size: 25}) {
      count
      rows { id drug { id name drugType maximumClinicalStage } }
    }
  }
}
"""
print("\n" + "=" * 80)
print("4.  Clinical candidates for RA (as a frame of reference)")
print("=" * 80)
rd = gql(QDOI, {"efo": "MONDO_0008383"})
dis = (rd.get("data") or {}).get("disease")
if dis:
    cand = dis.get("drugAndClinicalCandidates") or {}
    print(f"\n{dis['name']}: {cand.get('count')} candidates in Open Targets")
    for row in (cand.get("rows") or [])[:12]:
        d = row["drug"]
        print(f"   {row['id'][:26]:26s} {d['name'][:40]:40s} {str(d.get('drugType'))[:16]:16s} "
              f"{str(d.get('maximumClinicalStage'))[:14]}")

json.dump({"resolved": resolved}, open(os.path.join(OUT, "ot_resolution.json"), "w",
                                       encoding="utf-8"), indent=1, ensure_ascii=False)
print("\nwritten:", os.path.join(OUT, "ot_resolution.json"))
