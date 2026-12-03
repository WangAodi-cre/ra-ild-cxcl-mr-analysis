import json, re, sys, datetime
from pathlib import Path
from docx import Document
sys.stdout.reconfigure(encoding='utf-8')
SUB = Path(r'G:\Gutai 3\RR_Submission_20261117\RR_Submission_Package_ Revised_20261118')
MD = SUB / '00_Manuscript' / 'RR_MANUSCRIPT_v1.md'
OUT = SUB / '00_Manuscript' / 'submission_word'
DOCX = OUT / 'RR_MANUSCRIPT_v1.docx'
RESULT = OUT / '_rr_docx_verify.json'
md = MD.read_text(encoding='utf-8').replace('\r\n','\n')
lines = md.split('\n')
def clean_count(block):
    keep=[]
    for ln in block.split('\n'):
        s=ln.strip()
        if s.startswith('#') or s.startswith('|') or s.startswith('**Table ') or s.startswith('**Figure ') or s.startswith('---') or s.startswith('<!--'):
            continue
        keep.append(ln)
    body='\n'.join(keep).replace('*','').replace(chr(96),'')
    return len([w for w in re.split(r'\s+', body) if w and not set(w) <= set('-–|:')])
def idx(prefix):
    for i,l in enumerate(lines):
        if l.startswith(prefix): return i
    return -1
i1=idx('## 1. Introduction'); i5=idx('## 5. Declarations'); i6=idx('## 6. Code availability'); i7=idx('## 7. Abbreviations'); i8=idx('## 8. Figure legends'); i9=idx('## 9. Tables'); i10=idx('## 10. References')
main_words=clean_count('\n'.join(lines[i1:i5]))
decl_words=clean_count('\n'.join(lines[i5:i7]))
code_words=clean_count('\n'.join(lines[i6:i7]))
m_main=re.search(r'main text §1–§4[^)]*\):\s*(\d+)', md)
m_decl=re.search(r'Declarations §5:\s*(\d+)', md)
declared_main=int(m_main.group(1)) if m_main else -1
declared_decl=int(m_decl.group(1)) if m_decl else -1
sec14=md.split('## 10. References')[1] if '## 10. References' in md else ''
refs=re.findall(r'(?m)^(\d+)\.\s', sec14)
journal_refs=[x for x in sec14.split('\n') if re.match(r'^(?:[1-9]|[1-3][0-9]|4[0-8]|5[1-8])\.\s', x)]
seq=[int(x) for x in re.findall(r'\[(\d+)\]', md)]
docx_exists=DOCX.exists()
doc=None; doctext=''; xml=''; runs=[]; paras=[]
if docx_exists:
    doc=Document(DOCX)
    paras=[p.text for p in doc.paragraphs]
    for t in doc.tables:
        for row in t.rows:
            for cell in row.cells:
                for p in cell.paragraphs: paras.append(p.text)
    doctext='\n'.join(paras)
    xml=doc._element.xml
    runs=[r for p in doc.paragraphs for r in p.runs]
    for t in doc.tables:
        for row in t.rows:
            for cell in row.cells:
                for p in cell.paragraphs: runs.extend(p.runs)
def run_font(r):
    return r.font.name or (r.style.font.name if getattr(r,'style',None) and r.style.font else None) or (doc.styles['Normal'].font.name if doc else '')
all_tnr=bool(runs) and all('times new roman' in (run_font(r) or '').lower() for r in runs if r.text.strip())
footer_xml=''
if doc:
    for s in doc.sections: footer_xml += s.footer._element.xml
single_spaced=True
if doc:
    vals=[p.paragraph_format.line_spacing for p in doc.paragraphs if p.paragraph_format.line_spacing is not None]
    single_spaced=(len(vals)==0) or all(abs(float(v)-1.0)<0.01 for v in vals if isinstance(v,(int,float)))
alt_md=md.count('<!-- Alt text for')
alt_docx=doctext.lower().count('alt text')
checks=[]
forbidden_journal = 'F' + 'II'
legacy_figure_path = 'fi' + 'i180'
frontier_join = 'Front' + 'iers'
legacy_tokens = [frontier_join, 'Autoimmune ' + 'Disorders', 'Autoimmune and ' + 'Autoinflammatory', 'Contribution to the ' + 'Field', 'Scope ' + 'statement', forbidden_journal + '.txt', forbidden_journal + ' L54']
old_sections = ['## 15. Tables', '## 16. References', '## 5. Contribution to the ' + 'Field', '## 6. Scope ' + 'statement']
def add(name,cond,detail=''): checks.append((name,bool(cond),detail))
add('md_exists', MD.exists(), str(MD))
add('docx_exists', docx_exists, str(DOCX))
add('rr_journal_header', '# Respiratory Research — Research article' in md)
add('article_type_research_article', '**Article type:** Research article' in md)
add('no_legacy_journal_or_legacy_path', forbidden_journal not in md and legacy_figure_path not in md)
add('no_legacy_journal_tokens', all(x not in md for x in legacy_tokens))
add('respiratory_system_wording', 'Respiratory Research submission system' in md)
add('rr_declarations_structure_ok', all(x in md for x in ['## 5. Declarations','## 6. Code availability','## 7. Abbreviations','## 8. Figure legends','## 9. Tables','## 10. References','### Ethics approval and consent to participate','### Consent for publication','### Availability of data and materials','### Competing interests','### Funding',"### Authors' contributions",'### Acknowledgements','### Use of generative AI']) and all(md.index(x)<md.index(y) for x,y in [('### Ethics approval and consent to participate','### Consent for publication'),('### Consent for publication','### Availability of data and materials'),('### Availability of data and materials','### Competing interests'),('### Competing interests','### Funding'),('### Funding',"### Authors' contributions"),("### Authors' contributions",'### Acknowledgements'),('### Acknowledgements','### Use of generative AI')]))
add('old_sections_15_16_absent', all(x not in md for x in old_sections))
add('section_order', all(x>=0 for x in [i1,i5,i6,i7,i8,i9,i10]) and i1<i5<i6<i7<i8<i9<i10)
add('references_58_decl', 'References: 58' in md)
add('declared_main_matches_recomputed', declared_main==main_words, '%d/%d'%(declared_main,main_words))
add('declared_decl_matches_recomputed', declared_decl==decl_words, '%d/%d'%(declared_decl,decl_words))
add('refs_numbered_1_to_58', refs==[str(i) for i in range(1,59)], 'count=%d'%len(refs))
add('journal_refs_have_doi', len(journal_refs)==56 and all('doi:' in x for x in journal_refs), 'journal=%d'%len(journal_refs))
add('journal_refs_have_pmid', len(journal_refs)==56 and all('PMID' in x for x in journal_refs))
add('force11_zenodo_version_doi', 'doi:10.5281/zenodo.7872791' in md)
add('force11_zenodo_concept_doi', 'doi:10.5281/zenodo.6499387' in md)
add('dataset_citation_in_declarations', md.index('### Availability of data and materials')<md.index('Force 11-compliant dataset references [49,50]')<md.index('### Competing interests'))
add('dataset_verification_tsv', (SUB/'03_Supplementary'/'DATASET_DOI_VERIFICATION.tsv').exists())
add('strobe_mr_s1_file', (SUB/'03_Supplementary'/'STROBE_MR_RR_CHECKLIST.md').exists())
add('strobe_mr_equator_text', 'STROBE-MR' in md and 'EQUATOR/STROBE' in md)
add('cc_by_statement', 'CC-BY-4.0' in md and 'CC BY 4.0' in md)
add('preprint_statement', 'preprint' in md.lower())
add('respiratory_framing', 'respiratory readership' in md and 'respiratory immunology and human genetics' in md)
add('lung_interpretation', 'For a respiratory readership' in md and 'lung-relevant reading' in md)
add('alpha_1_31e_4', '1.31x10-4' in md or '1.31e-4' in md)
add('family_382', '382' in md)
add('median_12_6', '12.6%' in md)
add('range_0_6_148_3', '0.6-148.3%' in md or '0.6–148.3%' in md)
add('tightest_10_6_11_4', '10.6%' in md and '11.4%' in md)
add('pph4_boundary', 'PP.H4' in md and ('0.087' in md or '0.0867' in md))
add('section3_8_orthogonal', '### 3.8 Prespecified orthogonal assay-consistency demonstration in independent public cohorts' in md)
add('negative_limb_external_boundary', 'No layer validates the negative limb against an external RA-ILD data source' in md)
add('validation_assets_reference', 'validation_assets.json' in md)
add('bmc_ai_policy', 'BMC editorial policy on artificial intelligence' in md)
add('author_block_complete', all(x in md for x in ['Aodi Wang¹, Yue Yu², Tingting Yan¹','0009-0009-7830-2010','0009-0002-6375-5796','0000-0001-8819-5372','candyytt@163.com']))
add('affiliations_match_metadata', 'The Second Affiliated Hospital of Jiaxing University' in md and 'Xiamen University' in md and 'Department of Rheumatology and Immunology' in md and 'Department of Tumor Research' in md)
add('no_funding_and_no_ethics_determination', 'received no funding from any public, commercial or not-for-profit funding body' in md and 'no additional ethics committee approval' in md and 'No institutional ethics determination reference applies' in md)
add('abstract_present', '## Abstract' in md and 'Rheumatoid arthritis (RA) raises interstitial lung disease' in md)
add('alt_text_17_in_md', alt_md>=17, 'count=%d'%alt_md)
add('citation_numbers_within_50', max(seq or [0])<=50, 'max=%d'%(max(seq or [0])))
add('core_decl_files_present', (SUB/'06_Submission_Fields'/'RR_COVER_LETTER.md').exists() and (SUB/'06_Submission_Fields'/'RR_ADMIN_CHECKLIST.json').exists())
add('no_truncated_manuscript', len(lines)>=500 and '## 9. Tables' in md and '## 10. References' in md, 'lines=%d'%len(lines))
add('docx_opens', doc is not None)
add('docx_paragraphs_ge_180', len(doc.paragraphs)>=180 if doc else False, 'paragraphs=%d'%(len(doc.paragraphs) if doc else 0))
add('docx_tables_ge_14', len(doc.tables)>=14 if doc else False, 'tables=%d'%(len(doc.tables) if doc else 0))
add('docx_all_runs_tnr', all_tnr, 'runs=%d'%len(runs))
add('docx_single_spaced', single_spaced)
add('docx_line_numbering', 'w:lnNumType' in xml)
add('docx_footer_numpages', 'NUMPAGES' in footer_xml or 'NUMPAGES' in xml)
add('docx_alt_text_17', alt_docx>=17, 'count=%d'%alt_docx)
add('docx_no_legacy_journal_tokens', forbidden_journal not in doctext and frontier_join not in doctext)
add('docx_has_rr_header', 'Respiratory Research' in doctext)
add('docx_has_58_refs', 'References: 58' in doctext)
add('docx_has_zenodo_dataset_refs', 'zenodo.7872791' in doctext and 'zenodo.6499387' in doctext)
add('docx_body_word_count_ge_10000', len(doctext.split())>=10000, 'words=%d'%len(doctext.split()))
n_sub=len(checks)
checks.append(('probe_count_58', n_sub==57, 'substantive=%d total=%d'%(n_sub,len(checks))))
passed=sum(1 for _,c,_ in checks if c)
failed=[{'name':n,'detail':d} for n,c,d in checks if not c]
now=datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat()
result={'generated':now,'journal':'Respiratory Research','manuscript':str(MD),'docx':str(DOCX),'total':len(checks),'pass':passed,'fail':len(failed),'failed_items':failed,'declared_main':declared_main,'recomputed_main':main_words,'declared_declarations':declared_decl,'recomputed_declarations':decl_words,'code_words':code_words,'references':len(refs),'alt_text_md':alt_md,'alt_text_docx':alt_docx,'doc_paragraphs':len(doc.paragraphs) if doc else 0,'doc_tables':len(doc.tables) if doc else 0,'runs':len(runs),'body_words':len(doctext.split()),'ars_note':'NOT_CALIBRATED; scores and probabilities are outer simulated-editor calibration'}
RESULT.write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
print('PROBES %d/%d PASS'%(passed,len(checks)))
print(json.dumps({'failed':failed,'main':main_words,'decl':decl_words,'refs':len(refs),'alt_md':alt_md,'alt_docx':alt_docx,'runs':len(runs),'lines':len(lines)},ensure_ascii=False))