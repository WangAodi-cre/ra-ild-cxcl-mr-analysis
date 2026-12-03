import gzip
import io
import sys

import numpy as np

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

P = r"G:\Gutai 3\geo_validation\GSE244596_gene-name.txt.gz"
lines = []

with gzip.open(P, "rt", encoding="utf-8", errors="replace") as fh:
    head = fh.readline().rstrip("\n").split("\t")
    data = []
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) != len(head):
            continue
        try:
            data.append([float(x) for x in p[1:]])
        except ValueError:
            pass

d = np.array(data)
allint = bool(np.all(d == np.round(d)))
nint = float((d != np.round(d)).mean()) * 100.0

lines.append("=" * 100)
lines.append("GSE244596 numeric properties")
lines.append("=" * 100)
lines.append("matrix shape       : " + str(d.shape))
lines.append("min / median / max : %.2f / %.2f / %.2f" % (d.min(), float(np.median(d)), d.max()))
lines.append("all integers       : " + str(allint))
lines.append("non-integer share  : %.2f pct" % nint)
lines.append("")
lines.append("per-sample column sums (first 10):")
for j in range(min(10, d.shape[1])):
    lines.append("  " + head[j + 1] + "  sum = %.0f" % float(d[:, j].sum()))

sums = d.sum(axis=0)
lines.append("")
lines.append("library-size range : min=%.0f max=%.0f ratio=%.2f"
             % (float(sums.min()), float(sums.max()), float(sums.max() / sums.min())))
lines.append("")
if allint:
    lines.append("-> raw integer counts, NOT normalised. Need CPM/size-factor before DE.")
else:
    lines.append("-> already normalised. Direct comparison acceptable.")

print("\n".join(lines))
