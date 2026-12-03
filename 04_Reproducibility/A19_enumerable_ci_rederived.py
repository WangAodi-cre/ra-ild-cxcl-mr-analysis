"""A19 - re-derive the four missing 95% CIs of the enumerable primary table.

Inputs: the deposited enumerable variant lists (03_tables/T0b_instrument_sets.tsv)
plus the original GWAS files that produced the study.  Both IVW weightings are
computed so the weighting convention is auditable rather than assumed.

Anchor rule: the five T0c rows that already carry confidence intervals must be
reproduced to three decimals by the SAME procedure before the four missing
intervals are written out.  If no weighting reproduces the anchors, the script
reports the mismatch and refuses to emit interval values.
"""
import sys, gzip, csv, math, os, json
sys.stdout.reconfigure(encoding='utf-8')

SUB = r'G:\Gutai 3\submission'
RA   = r'E:\DATA\FinnGen_R13\GWAS\finngen_R13_M13_RHEUMA.gz'
FG   = r'E:\DATA\FinnGen_R13\GWAS\finngen_R13_ILD_ENDPOINTS.gz'
IPF  = r'E:\DATA\FinnGen_R13\GWAS\finngen_R13_IPF.gz'
UKBI = r'G:\Gutai 3\coloc_work\gwas_catalog\GCST90018863.h.tsv.gz'
UKBP = r'G:\Gutai 3\coloc_work\gwas_catalog\GCST90018908.h.tsv.gz'

groups = {}; allrs = set()
with open(os.path.join(SUB,'03_tables','T0b_instrument_sets.tsv')) as f:
    for row in csv.DictReader(f, delimiter='\t'):
        groups.setdefault(row['threshold'], set()).add(row['rsid'])
        allrs.add(row['rsid'])
print('variant groups:', {k:len(v) for k,v in groups.items()}, 'union', len(allrs), flush=True)

def scan_fg(path):
    out = {}
    with gzip.open(path,'rt',encoding='utf-8',errors='replace') as fh:
        for line in fh:
            if line.startswith('#'): continue
            p = line.rstrip('\n').split('\t', 11)
            if len(p) > 9 and p[4] in allrs:
                try: out[p[4]] = {'ref':p[2].upper(),'alt':p[3].upper(),'beta':float(p[8]),'se':float(p[9])}
                except ValueError: pass
    print('  scanned', os.path.basename(path), len(out), flush=True)
    return out

def scan_ukb(path):
    out = {}
    with gzip.open(path,'rt',encoding='utf-8',errors='replace') as fh:
        H = fh.readline().rstrip('\n').split('\t')
        i_rs,i_b,i_se,i_ea,i_oa = (H.index(x) for x in ('rsid','beta','standard_error','effect_allele','other_allele'))
        mx = max(i_rs,i_b,i_se,i_ea,i_oa)
        for line in fh:
            p = line.rstrip('\n').split('\t', mx+1)
            if len(p) <= i_rs or p[i_rs] not in allrs: continue
            try: out[p[i_rs]] = {'ea':p[i_ea].upper(),'oa':p[i_oa].upper(),'beta':float(p[i_b]),'se':float(p[i_se])}
            except (ValueError,IndexError): pass
    print('  scanned', os.path.basename(path), len(out), flush=True)
    return out

print('scanning GWAS (this is the slow step) ...', flush=True)
ra   = scan_fg(RA)
fg   = scan_fg(FG)
ipf  = scan_fg(IPF)
uki  = scan_ukb(UKBI)
ukp  = scan_ukb(UKBP)
OUT = {'FG_ILD':(fg,True),'UKB_ILD':(uki,False),'UKB_PF':(ukp,False)}

def ivw(ids, out, fgflag, weighting):
    rows = []
    for rs in ids:
        if rs not in ra or rs not in out: continue
        e, o = ra[rs], out[rs]
        o_ea, o_oa = (o['alt'],o['ref']) if fgflag else (o['ea'],o['oa'])
        if o_ea == e['alt']: by = o['beta']
        elif o_oa == e['alt']: by = -o['beta']
        else: continue
        if e['beta'] == 0: continue
        bx, sy = e['beta'], o['se']
        rows.append((bx, sy, by/bx))
    if not rows: return None
    w = [r[0]**2/r[1]**2 for r in rows] if weighting=='standard' else [1.0/r[1]**2 for r in rows]
    sw = sum(w); b = sum(wi*r[2] for wi,r in zip(w,rows))/sw; se = math.sqrt(1.0/sw)
    return dict(n=len(rows), OR=math.exp(b), lo=math.exp(b-1.96*se), hi=math.exp(b+1.96*se))

ANCHOR = {
 ('r2<0.01','FG_ILD'):(36,1.3931,1.300,1.493),
 ('r2<0.1','FG_ILD'):(53,1.4052,1.328,1.487),
 ('r2<0.1','UKB_ILD'):(49,1.2533,1.140,1.378),
 ('r2<0.1','UKB_PF'):(52,1.3094,1.160,1.478),
 ('r2<0.2','FG_ILD'):(67,1.4148,1.347,1.486),
}
MISSING = [('r2<0.01','UKB_ILD'),('r2<0.01','UKB_PF'),('r2<0.2','UKB_ILD'),('r2<0.2','UKB_PF')]

print('\n=== anchor reproduction (both weightings) ===', flush=True)
res = {}
for th in ('r2<0.01','r2<0.1','r2<0.2'):
    ids = groups[th]
    for oc,(o,fgflag) in OUT.items():
        for wt in ('standard','inverse_variance'):
            res[(th,oc,wt)] = ivw(ids,o,fgflag,wt)
for wt in ('standard','inverse_variance'):
    errs = []
    for k,(n,OR,lo,hi) in ANCHOR.items():
        r = res[(k[0],k[1],wt)]
        if not r: errs.append((k,None)); continue
        errs.append((k, (abs(r['OR']-OR),abs(r['lo']-lo),abs(r['hi']-hi)), r))
    maxerr = max((e[1][0],e[1][1],e[1][2]) for e in errs if e[1])
    print(' weighting =',wt,' max |dOR|,|dlo|,|dhi| =', tuple(round(x,4) for x in maxerr), flush=True)
    for k,e,r in errs:
        print('   ',k,'->', 'n=%d OR=%.4f (%.3f-%.3f)'%(r['n'],r['OR'],r['lo'],r['hi']) if r else 'MISSING', flush=True)

def agree(wt):
    for k,(n,OR,lo,hi) in ANCHOR.items():
        r = res[(k[0],k[1],wt)]
        if not r or abs(r['OR']-OR)>0.002 or abs(r['lo']-lo)>0.003 or abs(r['hi']-hi)>0.003: return False
    return True
chosen = [w for w in ('standard','inverse_variance') if agree(w)]
print('\nweightings that reproduce ALL five anchors:', chosen, flush=True)

final = {}
if len(chosen)==1:
    wt = chosen[0]
    print('\n=== four re-derived intervals (weighting = %s) ==='%wt, flush=True)
    for th,oc in MISSING:
        r = res[(th,oc,wt)]
        print('  %-9s %-8s n=%d OR=%.4f (%.3f-%.3f)'%(th,oc,r['n'],r['OR'],r['lo'],r['hi']), flush=True)
        final[th+'|'+oc] = dict(n=r['n'],OR=round(r['OR'],4),CI_lo=round(r['lo'],3),CI_hi=round(r['hi'],3),weighting=wt)
    with open(os.path.join(SUB,'05_methods_repro','A19_enumerable_ci_rederived.json'),'w',encoding='utf-8') as f:
        json.dump({'method':'IVW on the deposited T0b enumerable variant sets; '+wt+' weights; CI = exp(beta +/- 1.96*se)',
                   'anchor_rows_reproduced':list(ANCHOR.keys()),'weighting':wt,'rows':final}, f, indent=1)
    print('\nWROTE A19_enumerable_ci_rederived.json', flush=True)
else:
    print('\nANCHOR CHECK DID NOT UNIQUELY RESOLVE - no interval values emitted', flush=True)
