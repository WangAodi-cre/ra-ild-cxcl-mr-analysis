import urllib.request
import os
import sys
import io

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

DST = r"G:\Gutai 3\geo_validation"
os.makedirs(DST, exist_ok=True)

# www.ncbi.nlm.nih.gov resolves; the classic /geo/download/ endpoint serves suppl files
TARGETS = [
    ("GSE199152_GeneCount.tsv.gz",
     "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE199152&format=file&file=GSE199152%5FGeneCount%2Etsv%2Egz"),
    ("GSE244596_PROBE.tsv.gz",
     "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE244596&format=file&file=GSE244596%5Fgene%2Dname%2Etxt%2Egz"),
    ("GSE171896_counts.tsv.gz",
     "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE171896&format=file&file=GSE171896%5FSample%5Fnormalized%5Fcounts%5Fmatrix%2Etxt%2Egz"),
]

for name, url in TARGETS:
    dst = os.path.join(DST, name)
    if os.path.exists(dst) and os.path.getsize(dst) > 1000:
        print("  SKIP %-34s %d B" % (name, os.path.getsize(dst)))
        continue
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=180) as fh:
            data = fh.read()
        with open(dst, "wb") as fh:
            fh.write(data)
        print("  OK   %-34s %d B" % (name, len(data)))
    except Exception as e:
        print("  FAIL %-34s %s" % (name, str(e)[:80]))

print()
for f in sorted(os.listdir(DST)):
    p = os.path.join(DST, f)
    print("  %-38s %10d B" % (f, os.path.getsize(p)))
