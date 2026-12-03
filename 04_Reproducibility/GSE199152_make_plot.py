import json,os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
SUP=r"G:\Gutai 3\RR_Submission_20261117\RR_Submission_Package_ Revised_20261118\03_Supplementary"; FIG=r"G:\Gutai 3\RR_Submission_20261117\RR_Submission_Package_ Revised_20261118\01_Figures"
d=json.load(open(os.path.join(SUP,"SupplementaryTableS12_GSE199152_lung_tissue_validation.json"),encoding="utf-8"))
genes=["CXCL9","CXCL10","CXCL11"]; contrasts=list(d["contrasts"].keys())
fig,axs=plt.subplots(1,3,figsize=(12,4),constrained_layout=True)
for ax,cn in zip(axs,contrasts):
 c=d["contrasts"][cn]; vals=[c["results"][g]["log2diff"] for g in genes]
 cols=["#2F5597" if v>0 else "#C0504D" for v in vals]
 ax.bar(range(3),vals,color=cols); ax.axhline(0,color="black",lw=0.8)
 ax.set_xticks(range(3),genes)
 ax.set_title(cn.replace("_vs_"," vs "))
 ax.set_ylabel("log2 difference (group A - group B)"); ax.grid(axis="y",alpha=0.25)
 for i,g in enumerate(genes):
  q=c["results"][g]["fdr_bh"]; mark="*" if q<0.05 else "ns"
  ax.text(i,vals[i]+(0.08 if vals[i]>=0 else -0.18),mark,ha="center",fontsize=8)
fig.suptitle("GSE199152 exploratory lung-tissue CXCL panel (prespecified; BH-FDR within contrast)",fontsize=11)
for ext in ["pdf","png"]:
 out=os.path.join(FIG,"GSE199152_lung_tissue_validation_plot."+ext)
 fig.savefig(out,dpi=300,bbox_inches="tight")
 print(out,os.path.getsize(out))
