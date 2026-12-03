"""Build the RR v4 submission Word manuscript from the Markdown source.

Requirements being satisfied (from the journal's manuscript guidelines)
----------------------------------------------------------------------
* "Use double-line spacing" and "Include line and page numbering" (Respiratory
  Research submission guidelines) — so the output carries a continuous
  line-number column down the left margin, a page number in the footer, and every
  paragraph is double-spaced with zero space before/after inside the body.
* "The manuscript should be written using either Word or LaTeX" — this produces
  the Word artefact.

Approach
--------
pandoc does the Markdown -> DOCX conversion (tables, headings, emphasis, the
HTML comments that carry alt text). python-docx then post-processes the result to
add the two things pandoc cannot: continuous line numbering and a page-number
footer, plus the double-spacing enforcement.

Alt text
--------
The manuscript records alt text as HTML comments (`<!-- Alt text for Figure 1:
... -->`). pandoc drops comments silently, which would lose the alt text from the
Word artefact. They are therefore captured here and re-inserted as a small-font
paragraph immediately after the relevant legend, which matches the journal's
description of alt text as accompanying the item "but in the background, not
visible on the page" while keeping it present in the file.

Line numbering
--------------
Word's `<w:lnNumType>` element in `sectPr` gives every page a continuous line
number column. With `countBy=1` and `restart=continuous` the numbering runs
through the whole document, which is what a reviewer needs in order to cite a
line.
"""

import html
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8")

SUB = Path(r"G:\Gutai 3\RR_Submission_20261117\RR_Submission_Package_ Revised_20261118")
MD = SUB / "01_Manuscript" / "RR_MANUSCRIPT_v1.md"
OUTDIR = SUB / "01_Manuscript" / "submission_word"
DOCX = OUTDIR / "RR_MANUSCRIPT_v1.docx"
TMP_MD = OUTDIR / "_manuscript_rr_for_pandoc.md"
PANDOC = r"C:\Users\Administrator\AppData\Local\Pandoc\pandoc.exe"

ALT_RE = re.compile(r"^<!--\s*(Alt text for [^:]+):\s*(.*?)\s*-->$")
HTML_COMMENT_RE = re.compile(r"<!--.*?-->", re.S)


def stage_markdown() -> list:
    """Copy the manuscript, lifting alt-text comments out for later re-insertion."""
    text = MD.read_text(encoding="utf-8")
    lines = text.split("\n")
    alts = []
    kept = []
    for i, L in enumerate(lines):
        m = ALT_RE.match(L.strip())
        if m:
            alts.append({"label": m.group(1), "text": m.group(2), "after_line": len(kept)})
            continue
        kept.append(L)

    # strip any remaining HTML comments so they do not reach pandoc
    trimmed = [HTML_COMMENT_RE.sub("", L).rstrip() for L in kept]

    OUTDIR.mkdir(parents=True, exist_ok=True)
    TMP_MD.write_text("\n".join(trimmed), encoding="utf-8")
    return alts


def run_pandoc() -> None:
    cmd = [
        PANDOC,
        str(TMP_MD),
        "-f", "markdown+pipe_tables+raw_html",
        "-t", "docx",
        "--standalone",
        "-o", str(DOCX),
    ]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout)
        print(r.stderr)
        raise SystemExit("pandoc failed")
    if r.stderr.strip():
        print("pandoc notes:", r.stderr.strip()[:400])


def postprocess(alts: list) -> None:
    """Single spacing, line numbers, page numbers, alt-text re-insertion."""
    from docx import Document
    from docx.shared import Pt
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.oxml.ns import qn
    from docx.oxml import OxmlElement

    doc = Document(str(DOCX))

    # ---- Times New Roman everywhere (document default + every existing run)
    from docx.oxml.ns import qn as _qn
    def _set_tnr(run):
        run.font.name = "Times New Roman"
        rPr = run._element.get_or_add_rPr()
        rFonts = rPr.find(_qn("w:rFonts"))
        if rFonts is None:
            from docx.oxml import OxmlElement
            rFonts = OxmlElement("w:rFonts")
            rPr.append(rFonts)
        for attr in ("w:ascii", "w:hAnsi", "w:eastAsia", "w:cs"):
            rFonts.set(_qn(attr), "Times New Roman")
    try:
        _normal = doc.styles["Normal"]
        _normal.font.name = "Times New Roman"
        _rpr = _normal.element.get_or_add_rPr()
        _rf = _rpr.find(_qn("w:rFonts"))
        if _rf is None:
            from docx.oxml import OxmlElement
            _rf = OxmlElement("w:rFonts")
            _rpr.append(_rf)
        for attr in ("w:ascii", "w:hAnsi", "w:eastAsia", "w:cs"):
            _rf.set(_qn(attr), "Times New Roman")
    except KeyError:
        pass
    for p in doc.paragraphs:
        for r in p.runs:
            _set_tnr(r)
    for tbl in doc.tables:
        for row in tbl.rows:
            for cell in row.cells:
                for p in cell.paragraphs:
                    for r in p.runs:
                        _set_tnr(r)
    # also cover footer runs added later

    # ---- single spacing everywhere, no extra space between paragraphs
    for p in doc.paragraphs:
        pf = p.paragraph_format
        pf.line_spacing = 2.0
        pf.space_before = Pt(0)
        pf.space_after = Pt(0)
    for tbl in doc.tables:
        for row in tbl.rows:
            for cell in row.cells:
                for p in cell.paragraphs:
                    pf = p.paragraph_format
                    pf.line_spacing = 2.0
                    pf.space_before = Pt(0)
                    pf.space_after = Pt(0)

    # ---- continuous line numbering + page-number footer, via sectPr
    for section in doc.sections:
        sectPr = section._sectPr

        ln = sectPr.find(qn("w:lnNumType"))
        if ln is None:
            ln = OxmlElement("w:lnNumType")
            sectPr.append(ln)
        ln.set(qn("w:countBy"), "1")
        ln.set(qn("w:start"), "1")
        ln.set(qn("w:restart"), "continuous")
        ln.set(qn("w:distance"), "200")

        footer = section.footer
        fp = footer.paragraphs[0] if footer.paragraphs else footer.add_paragraph()
        fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
        for r in list(fp.runs):
            r.text = ""

        def field(instr: str) -> None:
            begin = OxmlElement("w:fldChar")
            begin.set(qn("w:fldCharType"), "begin")
            instr_el = OxmlElement("w:instrText")
            instr_el.set(qn("xml:space"), "preserve")
            instr_el.text = instr
            end = OxmlElement("w:fldChar")
            end.set(qn("w:fldCharType"), "end")
            run = fp.add_run()
            run._r.append(begin)
            run._r.append(instr_el)
            run._r.append(end)
            run.font.size = Pt(9)

        r0 = fp.add_run("Page ")
        _set_tnr(r0)
        field("PAGE")
        r1 = fp.add_run(" of ")
        _set_tnr(r1)
        field("NUMPAGES")

    # ---- re-insert alt text as a small paragraph before the matching legend
    #
    # Two-pass insertion. The first pass resolves every alt-text block to its
    # target legend paragraph and records the (paragraph -> text) pairs. The
    # second pass inserts into those recorded paragraph objects.
    #
    # A single pass cannot work: inserting a paragraph shifts the sequence that
    # `doc.paragraphs` returns, so a later lookup can land on a paragraph that a
    # previous insertion created. That is what silently dropped Figure 2 and
    # Supplementary Figure S2 in the earlier version — the legend paragraphs
    # after an insertion point moved, and the match either hit an alt-text
    # paragraph or a neighbouring legend.
    #
    # Match rule: the paragraph text must START with the item label followed by a
    # period. "Figure 2." matches; a cross-reference "Figure 2(C)" or a panel
    # line beginning "(B)" does not.
    def target_of(label: str):
        key = label.replace("Alt text for ", "").strip()          # "Figure 2"
        pat = re.compile(r"^(?:Title\.\s*)?" + re.escape(key) + r"\.(?:\s|$)", re.I)

        def norm(s: str) -> str:
            # the leading label is inside a bold run; paragraph.text can carry a
            # non-breaking space or a stray control character between runs, so
            # normalise whitespace and strip zero-width characters before matching
            s = "".join(ch for ch in s if ch not in "\u200b\u200c\u200d\ufeff")
            return re.sub(r"[\s\u00a0]+", " ", s).strip()

        # Multiple paragraphs can begin with the same label: the body text of a
        # figure section often opens with a sentence that names the figure, e.g.
        # "Figure 2. Circulating ..." appears in the legends section but a plain
        # reference such as "Figure 2(C) is discussed ..." would not match. What
        # does happen is that the *legends section* contains each label exactly
        # once, while earlier sections may contain a paragraph that coincidentally
        # starts with the same label text. Both Figure 2 and Supplementary
        # Figure S2 were lost this way: the matcher returned the FIRST paragraph
        # whose normalised text began with the label, which for these two was a
        # body paragraph rather than the legend, so the alt text was inserted in
        # the wrong place and the audit (correctly) reported it missing.
        #
        # The legend is unambiguously the LAST such paragraph in the document,
        # because section 12 comes after every citation. So collect all matches
        # and take the last.
        hits = [p for p in doc.paragraphs if pat.match(norm(p.text))]
        return hits[-1] if hits else None

    # resolve against the untouched document, longest label first so that
    # "Supplementary Figure S1" is not consumed by a shorter pattern
    resolved = []
    missing = []
    for a in sorted(alts, key=lambda x: -len(x["label"])):
        para = target_of(a["label"])
        if para is None:
            missing.append(a["label"])
        else:
            resolved.append((para, a["label"], a["text"]))

    # insert. Order does not matter now, because each entry holds a direct
    # reference to its own legend paragraph rather than an index.
    for para, label, text in resolved:
        key = label.replace("Alt text for ", "").strip()
        new = para.insert_paragraph_before("")
        run = new.add_run(f"Alt text — {key}: {text}")
        run.italic = True
        run.font.size = Pt(8)
        _set_tnr(run)
        pf = new.paragraph_format
        pf.line_spacing = 2.0
        pf.space_before = Pt(0)
        pf.space_after = Pt(0)

    placed = len(resolved)

    doc.save(str(DOCX))
    print(f"alt text: {placed}/{len(alts)} inserted")
    if missing:
        print("  not placed:", missing)


def report() -> None:
    from docx import Document

    doc = Document(str(DOCX))
    n_par = len(doc.paragraphs)
    n_tbl = len(doc.tables)
    words = sum(len(p.text.split()) for p in doc.paragraphs)

    from docx.oxml.ns import qn
    sect = doc.sections[0]._sectPr
    ln = sect.find(qn("w:lnNumType"))
    has_ln = ln is not None
    foot = doc.sections[0].footer.paragraphs[0].text
    double = all(
        (p.paragraph_format.line_spacing in (None, 2.0)) for p in doc.paragraphs
    )

    print()
    print("=" * 62)
    print("RR v1 Word manuscript")
    print("=" * 62)
    print(f"  path                : {DOCX}")
    print(f"  size                : {DOCX.stat().st_size:,} bytes")
    print(f"  paragraphs          : {n_par}")
    print(f"  tables              : {n_tbl}")
    print(f"  word count (body)   : {words:,}")
    print(f"  line numbering      : {'present (continuous)' if has_ln else 'ABSENT'}")
    print(f"  footer              : {foot.strip() or '(none)'}")
    print(f"  double-spaced       : {double}")


def main() -> None:
    alts = stage_markdown()
    print(f"staged markdown, {len(alts)} alt-text blocks held aside")
    run_pandoc()
    postprocess(alts)
    report()


if __name__ == "__main__":
    main()
