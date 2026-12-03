import gzip, os, json, hashlib
W=r"G:\Gutai 3\.review_work\rr_integrated_analysis"
PKG=r"G:\Gutai 3\RR_Submission_20261117\RR_Submission_Package_ Revised_20261118"
p=os.path.join(W,"raw","GCST90984755.h.tsv.gz")
h=hashlib.md5()
with open(p,"rb") as f:
    while True:
        c=f.read(8*1024*1024)
        if not c: break
        h.update(c)
md5=h.hexdigest(); expected="2533105e8c5f151f0097f1b79b86f5e3"
assert md5==expected, (md5,expected)
RS={"rs143799975","rs35170645","rs35705950"}; LO=75_500_000; HI=76_300_000
targets=[]; region=[]; header=None; n=0
with gzip.open(p,"rt",encoding="utf8",errors="replace") as txt:
    for line in txt:
        n+=1
        if line.startswith("chromosome\t"):
            header=line.rstrip("\n").split("\t"); continue
        if header is None: continue
        parts=line.rstrip("\n").split("\t")
        if len(parts)!=len(header): continue
        d=dict(zip(header,parts))
        try:
            c=str(d.get("chromosome","")).replace("chr","")
            pos=int(d.get("base_pair_location",""))
        except:
            continue
        if c!="4" or not (LO<=pos<=HI): continue
        region.append(d)
        if d.get("rsid") in RS: targets.append(d)
ps=[float(d["p_value"]) for d in region if d.get("p_value")]
best=sorted(region,key=lambda d:float(d["p_value"]))[:10]
RES=os.path.join(W,"results")
with open(os.path.join(RES,"IPF_GWAS_chr4_CXCL_region.tsv"),"w",encoding="utf8") as f:
    f.write("\t".join(header)+"\n")
    for d in region:
        f.write("\t".join(d.get(hh,"") for hh in header)+"\n")
res={"dataset":"GWAS Catalog GCST90984755 harmonised IPF GWAS","assembly":"GRCh38","sample_size":32618,"region":"chr4:75500000-76300000","n_variants_region":len(region),"min_region_p":min(ps) if ps else None,"target_variants":[{"rsid":d["rsid"],"pos":d["base_pair_location"],"beta":d["beta"],"se":d["standard_error"],"p":d["p_value"],"ea":d["effect_allele"],"oa":d["other_allele"],"eaf":d["effect_allele_frequency"]} for d in targets],"top_region":[{"rsid":d["rsid"],"pos":d["base_pair_location"],"p":d["p_value"],"beta":d["beta"]} for d in best],"scanned_lines":n,"file_md5":md5,"file_bytes":os.path.getsize(p),"extraction":"full verified gzip file; complete-file regional extraction","claim_boundary":"Regional cis comparison only; no genome-wide or mediation claim."}
with open(os.path.join(RES,"IPF_GWAS_chr4_CXCL_region.json"),"w",encoding="utf8") as f: json.dump(res,f,indent=1,ensure_ascii=False)
DST=os.path.join(PKG,"03_Supplementary","Public_Data_Integration_20261118")
for fn in ["IPF_GWAS_chr4_CXCL_region.json","IPF_GWAS_chr4_CXCL_region.tsv"]:
    src=os.path.join(RES,fn); dst=os.path.join(DST,"SupplementaryTableS17_"+fn if not fn.startswith("Supplementary") else fn)
    if fn=="IPF_GWAS_chr4_CXCL_region.json": dst=os.path.join(DST,"SupplementaryTableS17_IPF_GWAS_chr4_CXCL_region.json")
    else: dst=os.path.join(DST,"SupplementaryTableS17_IPF_GWAS_chr4_CXCL_region_variants.tsv")
    with open(src,"rb") as a, open(dst,"wb") as b: b.write(a.read())
print("OK md5",md5,"lines",n,"region",len(region),"minp",res["min_region_p"],"targets",[(t["rsid"],t["p"]) for t in targets])