import gzip, io
p=r"G:\Gutai 3\.review_work\rr_integrated_analysis\raw\GCST90984755.h.tsv.gz"
class PartialRaw(gzip.GzipFile):
    def _read_gzip_header(self):
        try: return super()._read_gzip_header()
        except EOFError: return False
    def read(self,size=-1):
        try: return super().read(size)
        except EOFError: return b''
    def read1(self,size=-1):
        try: return super().read1(size)
        except EOFError: return b''
raw=PartialRaw(p,'rb'); txt=io.TextIOWrapper(raw,encoding='utf8',errors='replace',newline='')
RS={'rs143799975','rs35170645','rs35705950'}; LO=75_500_000; HI=76_300_000
targets=[]; region=[]; header=None; n=0
try:
    for line in txt:
        n+=1
        if line.startswith('chromosome\t'):
            header=line.rstrip('\n').split('\t'); continue
        if header is None: continue
        parts=line.rstrip('\n').split('\t')
        if len(parts)!=len(header): continue
        d=dict(zip(header,parts))
        c=str(d.get('chromosome','')).replace('chr','')
        try: pos=int(d.get('base_pair_location',''))
        except: continue
        if c!='4': continue
        if d.get('rsid') in RS: targets.append(d)
        if LO<=pos<=HI: region.append(d)
except Exception as e: print('ERR',type(e).__name__,str(e)[:200])
print('scanned',n,'region variants',len(region),'targets',len(targets))
for d in targets: print('TARGET',d.get('rsid'),d.get('base_pair_location'),'beta',d.get('beta'),'se',d.get('standard_error'),'p',d.get('p_value'),'EA',d.get('effect_allele'),'OA',d.get('other_allele'),'EAF',d.get('effect_allele_frequency'))
ps=[float(d['p_value']) for d in region if d.get('p_value')]
print('min_region_p',min(ps) if ps else None)
if ps:
    best=sorted(region,key=lambda d:float(d['p_value']))[:5]
    for d in best: print('BEST',d.get('rsid'),d.get('base_pair_location'),'p',d.get('p_value'),'beta',d.get('beta'))
