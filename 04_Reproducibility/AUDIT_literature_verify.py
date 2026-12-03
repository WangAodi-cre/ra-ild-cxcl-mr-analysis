import urllib.request
import urllib.parse
import json
import io
import sys
import time
import xml.etree.ElementTree as ET

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def esearch(q, retmax=40):
    url = BASE + "esearch.fcgi?db=pubmed&term=" + urllib.parse.quote(q) + \
          "&retmax=%d&retmode=json&sort=relevance" % retmax
    with urllib.request.urlopen(url, timeout=60) as fh:
        return json.load(fh)["esearchresult"]


def efetch(ids):
    recs = {}
    for s in range(0, len(ids), 10):
        chunk = ids[s:s + 10]
        url = BASE + "efetch.fcgi?db=pubmed&retmode=xml&id=" + ",".join(chunk)
        try:
            with urllib.request.urlopen(url, timeout=90) as fh:
                root = ET.fromstring(fh.read().decode("utf-8", "replace"))
        except Exception as e:
            print("  fetch fail: %s" % e)
            continue
        for art in root.findall(".//PubmedArticle"):
            pmid = art.findtext(".//PMID") or ""
            node = art.find(".//ArticleTitle")
            title = "".join(node.itertext()) if node is not None else ""
            jt = art.findtext(".//Journal/Title") or ""
            yr = (art.findtext(".//JournalIssue/PubDate/Year")
                  or art.findtext(".//JournalIssue/PubDate/MedlineDate") or "")
            doi = ""
            for aid in art.findall(".//ArticleId"):
                if aid.get("IdType") == "doi":
                    doi = (aid.text or "").strip()
            parts = []
            for ab in art.findall(".//Abstract/AbstractText"):
                parts.append("".join(ab.itertext()))
            recs[pmid] = dict(title=title, journal=jt, year=yr, doi=doi,
                              abstract=" ".join(parts))
        time.sleep(0.35)
    return recs


QUERIES = {
    "RA_ILD_MR": '("rheumatoid arthritis") AND ("interstitial lung disease" OR "pulmonary fibrosis" OR IPF) '
                 'AND ("Mendelian randomization" OR "Mendelian randomisation")',
    "RA_IPF_shared_genetics": '("rheumatoid arthritis") AND ("idiopathic pulmonary fibrosis" OR IPF) '
                              'AND ("shared genetic" OR "genetic correlation" OR LDSC OR PLACO OR heritability)',
    "CXCL_RA_ILD": '(CXCL9 OR CXCL10 OR CXCL11 OR "IP-10") AND ("rheumatoid arthritis") '
                   'AND ("interstitial lung disease" OR "pulmonary fibrosis")',
    "CXCL10_fibrosis_direction": '(CXCL10 OR "IP-10") AND ("pulmonary fibrosis" OR "lung fibrosis") '
                                 'AND (protective OR attenuat OR antifibrotic OR inhibit OR suppress)',
    "RA_ILD_mediation_MR": '("rheumatoid arthritis") AND ("interstitial lung disease") '
                           'AND ("mediation" OR "two-step" OR "mediating") AND "Mendelian"',
    "DSP_RA_ILD": '(DSP OR desmoplakin OR rs2076295) AND ("rheumatoid arthritis")',
    "RA_IPF_PRS": '("polygenic risk score") AND ("rheumatoid arthritis") AND '
                  '("interstitial lung" OR ILA OR "pulmonary fibrosis")',
}

print("=" * 100)
print("LITERATURE CROSS-VERIFICATION")
print("=" * 100)

allrecs = {}
counts = {}
for tag, q in QUERIES.items():
    try:
        r = esearch(q)
        counts[tag] = int(r["count"])
        ids = r["idlist"]
        print("\n%-30s count=%-4s  fetching %d..." % (tag, r["count"], len(ids)))
        allrecs.update(efetch(ids))
    except Exception as e:
        print("%-30s FAIL %s" % (tag, e))
        counts[tag] = -1
    time.sleep(0.35)

print()
print("=" * 100)
print("CLAIM-BY-CLAIM VERIFICATION")
print("=" * 100)

# ---- claim 1: how many RA x ILD MR papers exist?
mr_papers = []
for pid, r in allrecs.items():
    blob = (r["title"] + " " + r["abstract"]).lower()
    if "rheumatoid" in blob and ("interstitial lung" in blob or "pulmonary fibrosis" in blob or "ipf" in blob):
        if "mendelian" in blob or "randomisation" in blob or "randomization" in blob:
            mr_papers.append((pid, r))
print("\n[CLAIM 1] 'RA->ILD two-sample MR not found in literature'")
print("          Search produced %d candidate MR papers." % len(mr_papers))
for pid, r in sorted(mr_papers, key=lambda x: x[1]["year"], reverse=True)[:20]:
    print("   %s  %s (%s)  %s" % (pid, r["title"][:78], r["year"], r["doi"]))
print("   -> CLAIM IS FALSE. RA->ILD MR literature exists (see list above)." if mr_papers
      else "   -> no candidates found in this pass")

# ---- claim 2: shared / additive genetics studied?
shared = []
for pid, r in allrecs.items():
    blob = (r["title"] + " " + r["abstract"]).lower()
    if ("rheumatoid" in blob and ("idiopathic pulmonary fibrosis" in blob or "ipf" in blob)
            and ("ldsc" in blob or "placo" in blob or "genetic correlation" in blob
                 or "shared genetic" in blob or "genetic architecture" in blob
                 or "polygenic risk" in blob or "heritability" in blob)):
        shared.append((pid, r))
print("\n[CLAIM 2] 'RA-ILD additive dual-axis model not previously established'")
print("          Search produced %d candidate papers on shared genetics:" % len(shared))
for pid, r in shared:
    print("   %s  %s (%s)  %s" % (pid, r["title"][:78], r["year"], r["doi"]))
if shared:
    print("   -> CLAIM IS FALSE. Shared genetic architecture has been investigated.")

# ---- claim 3: CXCL direction in fibrosis
dir_papers = []
for pid, r in allrecs.items():
    blob = (r["title"] + " " + r["abstract"]).lower()
    if ("cxcl10" in blob or "ip-10" in blob) and ("fibrosis" in blob):
        if any(k in blob for k in ["protective", "attenuat", "antifibrotic",
                                   "inhibit", "suppress", "delay", "reduce"]):
            dir_papers.append((pid, r))
print("\n[CLAIM 3] 'CXCL10 not driving lung fibrosis is a novel proposal'")
print("          Search produced %d papers already discussing CXCL10 as inhibitory:" % len(dir_papers))
for pid, r in dir_papers[:12]:
    print("   %s  %s (%s)  %s" % (pid, r["title"][:78], r["year"], r["doi"]))
if dir_papers:
    print("   -> CLAIM IS FALSE / at least PRIOR ART. Direction already proposed.")

# ---- claim 4: mediation MR in RA-ILD
med = []
for pid, r in allrecs.items():
    blob = (r["title"] + " " + r["abstract"]).lower()
    if ("rheumatoid" in blob and "interstitial lung" in blob
            and ("mediat" in blob or "two-step" in blob)):
        med.append((pid, r))
print("\n[CLAIM 4] 'RA->ILD mediation MR not previously performed'")
print("          Search produced %d candidate mediation papers:" % len(med))
for pid, r in med:
    print("   %s  %s (%s)  %s" % (pid, r["title"][:78], r["year"], r["doi"]))
if med:
    print("   -> CLAIM IS FALSE. Mediation MR already published for RA-ILD.")

# ---- claim 5: DSP x RA
dsp = []
for pid, r in allrecs.items():
    blob = (r["title"] + " " + r["abstract"]).lower()
    if ("desmoplakin" in blob or "rs2076295" in blob or " dsp" in blob):
        if "rheumatoid" in blob:
            dsp.append((pid, r))
print("\n[CLAIM 5] 'DSP has no published link to RA-ILD (gap we fill)'")
print("          Search produced %d papers mentioning DSP with rheumatoid:" % len(dsp))
for pid, r in dsp:
    print("   %s  %s (%s)  %s" % (pid, r["title"][:78], r["year"], r["doi"]))
if not dsp:
    print("   -> NOT REFUTED in this pass (consistent with prior finding).")

out = dict(counts=counts,
           n_mr=len(mr_papers),
           mr_papers=[dict(pmid=p, title=r["title"], year=r["year"], doi=r["doi"])
                      for p, r in mr_papers],
           n_shared=len(shared),
           shared=[dict(pmid=p, title=r["title"], year=r["year"], doi=r["doi"])
                   for p, r in shared],
           n_cxcl_dir=len(dir_papers),
           cxcl_dir=[dict(pmid=p, title=r["title"], year=r["year"], doi=r["doi"])
                     for p, r in dir_papers],
           n_mediation=len(med),
           mediation=[dict(pmid=p, title=r["title"], year=r["year"], doi=r["doi"])
                      for p, r in med],
           n_dsp_ra=len(dsp),
           dsp_ra=[dict(pmid=p, title=r["title"], year=r["year"], doi=r["doi"])
                   for p, r in dsp])

with open(r"G:\Gutai 3\coloc_work\AUDIT_literature_verify.json", "w",
          encoding="utf-8") as fh:
    json.dump(out, fh, ensure_ascii=False, indent=1)
print("\n-> AUDIT_literature_verify.json")
