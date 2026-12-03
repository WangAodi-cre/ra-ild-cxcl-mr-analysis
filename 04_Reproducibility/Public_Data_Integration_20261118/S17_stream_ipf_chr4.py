import gzip, os, json, time
p=r"G:\Gutai 3\.review_work\rr_integrated_analysis\raw\GCST90984755.h.tsv.gz"
W=r"G:\Gutai 3\.review_work\rr_integrated_analysis"; RES=os.path.join(W,'results')
print('file bytes',os.path.getsize(p))
REGION_CHR='4'; LO=75_500_000; HI=76_300_000
hits=[]; n=0; last_chr=None; last_pos=0; header=None; trunc=False; t0=time.time()
try:
    with gzip.open(p,'rt',encoding='utf8',errors='replace') as f:
        for line in f:
            n+=1
            if line.startswith('#') or line.startswith('CHROM') or line.startswith('chrom') or line.startswith('chr'):
                if header is None and ('p' in line.lower() or 'beta' in line.lower()): header=line.rstrip()[:500]
                continue
            parts=line.rstrip('\n').split('\t')
            if len(parts)<4: continue
            c=parts[0].replace('chr','')
            try: pos=int(parts[1])
            except: continue
            last_chr=c; last_pos=pos
            if c==REGION_CHR and LO<=pos<=HI:
                hits.append(line.rstrip()[:300])
                if len(hits)>=50: break
except EOFError as e:
    trunc=True
except Exception as e:
    print('ERR',type(e).__name__,str(e)[:200]); trunc=True
print('scanned lines',n,'header',header)
print('last at chr',last_chr,last_pos,'truncated',trunc,'hits',len(hits),'sec',round(time.time()-t0,1))
for h in hits[:10]: print(h)
if hits:
    with open(os.path.join(RES,'IPF_GWAS_chr4_CXCL_region_streamed.tsv'),'w',encoding='utf8') as f:
        f.write('CHR4:75500000-76300000 streamed from partially downloaded GWAS (subject to final MD5/full-file verification)\n')
        for h in hits: f.write(h+'\n')
