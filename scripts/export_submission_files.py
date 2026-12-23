from __future__ import annotations

import pathlib
import re
from xml.sax.saxutils import escape

from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor
from reportlab.lib import colors
from reportlab.lib.pagesizes import landscape, letter
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import inch
from reportlab.platypus import PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

ROOT = pathlib.Path(__file__).resolve().parents[1]
PUB = ROOT / "publication"
SUB = PUB / "submission"


def _set_cell_borders(cell, top: bool = False, bottom: bool = False) -> None:
    tcPr = cell._tc.get_or_add_tcPr()
    tcBorders = OxmlElement("w:tcBorders")
    for side, active in [("top", top), ("bottom", bottom), ("left", False), ("right", False)]:
        el = OxmlElement(f"w:{side}")
        if active:
            el.set(qn("w:val"), "single")
            el.set(qn("w:sz"), "6")
            el.set(qn("w:space"), "0")
            el.set(qn("w:color"), "000000")
        else:
            el.set(qn("w:val"), "none")
        tcBorders.append(el)
    tcPr.append(tcBorders)


def _add_formatted_runs(p, text: str) -> None:
    parts = re.split(r"(\*\*[^*]+\*\*|\*[^*]+\*|`[^`]+`)", text)
    for part in parts:
        if not part:
            continue
        if part.startswith("**") and part.endswith("**"):
            run = p.add_run(part[2:-2].replace("`", ""))
            run.bold = True
        elif part.startswith("*") and part.endswith("*"):
            run = p.add_run(part[1:-1].replace("`", ""))
            run.italic = True
        elif part.startswith("`") and part.endswith("`"):
            run = p.add_run(part[1:-1])
            run.font.name = "Consolas"
            run.font.size = Pt(10)
        else:
            p.add_run(part.replace("`", ""))


def _parse_md_blocks(text: str) -> list[dict]:
    text = re.sub(r"<!--.*?-->", "", text, flags=re.S)
    lines = text.splitlines()
    blocks: list[dict] = []
    i = 0
    while i < len(lines):
        line = lines[i].rstrip()
        if not line.strip():
            i += 1
            continue
        if line.strip() == "---":
            i += 1
            continue
        if line.startswith("#"):
            lvl = len(line) - len(line.lstrip("#"))
            blocks.append({"type": "heading", "level": min(lvl, 4), "text": line[lvl:].strip()})
            i += 1
            continue
        if "|" in line and i + 1 < len(lines) and re.match(r"^\s*\|?[\s:-]+\|", lines[i + 1]):
            tbl_lines = [line]
            i += 2
            while i < len(lines) and "|" in lines[i] and lines[i].strip():
                tbl_lines.append(lines[i].rstrip())
                i += 1
            rows = []
            for tl in tbl_lines:
                cells = [c.strip() for c in tl.strip().strip("|").split("|")]
                rows.append(cells)
            blocks.append({"type": "table", "rows": rows})
            continue
        if re.match(r"^\s*[-*]\s+", line) or re.match(r"^\s*\d+\.\s+", line):
            blocks.append({"type": "bullet", "text": re.sub(r"^\s*(?:[-*]|\d+\.)\s+", "", line)})
            i += 1
            continue
        para = [line]
        i += 1
        while i < len(lines) and lines[i].strip() and not lines[i].startswith("#") and lines[i].strip() != "---":
            if "|" in lines[i] and i + 1 < len(lines) and re.match(r"^\s*\|?[\s:-]+\|", lines[i + 1]):
                break
            para.append(lines[i].rstrip())
            i += 1
        blocks.append({"type": "para", "text": " ".join(para)})
    return blocks


def _clean_pdf_text(text: str) -> str:
    s = escape(text.replace("`", ""))
    s = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", s)
    s = re.sub(r"\*([^*]+)\*", r"<i>\1</i>", s)
    return s


def md_to_docx(md_path: pathlib.Path, out_path: pathlib.Path, double_space: bool = True, append_tables: list[pathlib.Path] | None = None) -> None:
    doc = Document()
    for sec in doc.sections:
        sec.top_margin = Inches(1.0)
        sec.bottom_margin = Inches(1.0)
        sec.left_margin = Inches(1.0)
        sec.right_margin = Inches(1.0)

    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(11)
    normal.font.color.rgb = RGBColor(0, 0, 0)
    if double_space:
        normal.paragraph_format.line_spacing = 2.0

    blocks = _parse_md_blocks(md_path.read_text(encoding="utf-8"))
    if append_tables:
        for tp in append_tables:
            if tp.is_file():
                blocks.extend(_parse_md_blocks(tp.read_text(encoding="utf-8")))
    for blk in blocks:
        if blk["type"] == "heading":
            lvl = blk["level"]
            h = doc.add_heading("", level=lvl)
            run = h.add_run(blk["text"].replace("`", ""))
            run.font.name = "Times New Roman"
            run.font.color.rgb = RGBColor(0, 0, 0)
            run.bold = True
            run.font.size = Pt(14 if lvl == 1 else 12 if lvl == 2 else 11)
        elif blk["type"] == "para":
            p = doc.add_paragraph()
            _add_formatted_runs(p, blk["text"])
        elif blk["type"] == "bullet":
            p = doc.add_paragraph(style="List Bullet")
            _add_formatted_runs(p, blk["text"])
        elif blk["type"] == "table":
            rows = blk["rows"]
            ncols = max(len(r) for r in rows)
            tbl = doc.add_table(rows=len(rows), cols=ncols)
            for r_idx, r_data in enumerate(rows):
                for c_idx in range(ncols):
                    cell = tbl.cell(r_idx, c_idx)
                    cell.text = ""
                    p = cell.paragraphs[0]
                    p.paragraph_format.line_spacing = 1.0
                    val = (r_data[c_idx] if c_idx < len(r_data) else "").replace("`", "")
                    run = p.add_run(val)
                    run.font.name = "Times New Roman"
                    run.font.size = Pt(9.5)
                    run.font.color.rgb = RGBColor(0, 0, 0)
                    if r_idx == 0:
                        run.bold = True
                        _set_cell_borders(cell, top=True, bottom=True)
                    elif r_idx == len(rows) - 1:
                        _set_cell_borders(cell, bottom=True)
                    else:
                        _set_cell_borders(cell)
            doc.add_paragraph()

    out_path.parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(out_path))


def _draw_page_num(canvas, doc) -> None:
    canvas.saveState()
    canvas.setFont("Times-Roman", 9)
    canvas.setFillColor(colors.black)
    canvas.drawRightString(doc.pagesize[0] - 0.75 * inch, 0.5 * inch, f"Page {doc.page}")
    canvas.restoreState()


def md_to_bw_pdf(md_path: pathlib.Path, out_path: pathlib.Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    pagesize = landscape(letter)
    doc = SimpleDocTemplate(
        str(out_path),
        pagesize=pagesize,
        leftMargin=0.75 * inch,
        rightMargin=0.75 * inch,
        topMargin=0.75 * inch,
        bottomMargin=0.75 * inch,
    )
    styles = getSampleStyleSheet()
    body_style = ParagraphStyle(
        "BWBody",
        parent=styles["Normal"],
        fontName="Times-Roman",
        fontSize=10,
        leading=13,
        textColor=colors.black,
        spaceAfter=6,
    )
    h1_style = ParagraphStyle(
        "BWH1",
        parent=styles["Heading1"],
        fontName="Times-Bold",
        fontSize=13,
        leading=16,
        textColor=colors.black,
        spaceBefore=10,
        spaceAfter=6,
    )
    h2_style = ParagraphStyle(
        "BWH2",
        parent=styles["Heading2"],
        fontName="Times-Bold",
        fontSize=11,
        leading=14,
        textColor=colors.black,
        spaceBefore=8,
        spaceAfter=4,
    )
    cell_style = ParagraphStyle(
        "BWCell",
        parent=styles["Normal"],
        fontName="Times-Roman",
        fontSize=7.5,
        leading=9.5,
        textColor=colors.black,
    )

    story = []
    avail_w = pagesize[0] - 1.5 * inch
    blocks = _parse_md_blocks(md_path.read_text(encoding="utf-8"))
    for blk in blocks:
        if blk["type"] == "heading":
            st = h1_style if blk["level"] <= 1 else h2_style
            story.append(Paragraph(_clean_pdf_text(blk["text"]), st))
        elif blk["type"] == "para":
            story.append(Paragraph(_clean_pdf_text(blk["text"]), body_style))
        elif blk["type"] == "bullet":
            story.append(Paragraph(f"- {_clean_pdf_text(blk['text'])}", body_style))
        elif blk["type"] == "table":
            rows = blk["rows"]
            ncols = max(len(r) for r in rows)
            col_w = avail_w / max(ncols, 1)
            table_data = [
                [Paragraph(_clean_pdf_text(r[c] if c < len(r) else ""), cell_style) for c in range(ncols)]
                for r in rows
            ]
            t = Table(table_data, colWidths=[col_w] * ncols, repeatRows=1)
            t.setStyle(
                TableStyle(
                    [
                        ("TEXTCOLOR", (0, 0), (-1, -1), colors.black),
                        ("FONTNAME", (0, 0), (-1, 0), "Times-Bold"),
                        ("LINEABOVE", (0, 0), (-1, 0), 1.0, colors.black),
                        ("LINEBELOW", (0, 0), (-1, 0), 0.75, colors.black),
                        ("LINEBELOW", (0, -1), (-1, -1), 1.0, colors.black),
                        ("VALIGN", (0, 0), (-1, -1), "TOP"),
                        ("LEFTPADDING", (0, 0), (-1, -1), 3),
                        ("RIGHTPADDING", (0, 0), (-1, -1), 3),
                        ("TOPPADDING", (0, 0), (-1, -1), 3),
                        ("BOTTOMPADDING", (0, 0), (-1, -1), 3),
                    ]
                )
            )
            story.append(t)
            story.append(Spacer(1, 8))

    doc.build(story, onFirstPage=_draw_page_num, onLaterPages=_draw_page_num)


def _verify_no_markup_leaks() -> None:
    from pypdf import PdfReader

    bad_tokens = ("`", "**", "*Mus", " | ", "$d_", "../docs/", "<!--", "-->")
    for name in ("manuscript.docx", "cover_letter.docx", "title_page.docx"):
        d = Document(str(SUB / name))
        texts = [p.text for p in d.paragraphs]
        for t in d.tables:
            for row in t.rows:
                for cell in row.cells:
                    texts.append(cell.text)
        joined = "\n".join(texts)
        for tok in bad_tokens:
            if tok in joined:
                raise RuntimeError(f"Markup leak '{tok}' found in {name}")

    r = PdfReader(str(SUB / "supplementary_material.pdf"))
    pdf_txt = "\n".join(pg.extract_text() or "" for pg in r.pages)
    for tok in bad_tokens:
        if tok in pdf_txt:
            raise RuntimeError(f"Markup leak '{tok}' found in supplementary_material.pdf")


def _export_title_page(out_path: pathlib.Path) -> None:
    doc = Document()
    for sec in doc.sections:
        sec.top_margin = Inches(1.0)
        sec.bottom_margin = Inches(1.0)
        sec.left_margin = Inches(1.0)
        sec.right_margin = Inches(1.0)
    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(11)
    normal.font.color.rgb = RGBColor(0, 0, 0)
    normal.paragraph_format.line_spacing = 1.5

    lines = [
        ("Title: ", "Structural Substitution of AlphaFold DB v6 Models in Tyrosine Kinase Inhibitor Cardiotoxicity Pharmacovigilance: A 12-Quarter FDA AEMS/FAERS Disproportionality and Audit Study"),
        ("Running Head: ", "AlphaFold DB v6 Structural Substitution in TKI Cardiotoxicity Pharmacovigilance"),
        ("Article Type: ", "Original Research Article (Drug Safety — Traditional Subscription Track)"),
        ("Author: ", "Kaled Bouchagraoui"),
        ("Affiliation: ", "Independent Researcher"),
        ("ORCID: ", "https://orcid.org/0009-0002-0808-5929"),
        ("Corresponding Author Email: ", "kaledbouchagraoui7@gmail.com"),
        ("Funding: ", "This research received no specific grant from any public, commercial, or not-for-profit funding agency."),
        ("Conflicts of Interest: ", "The author declares no known competing financial interests or personal relationships that could have appeared to influence the work reported in this paper."),
        ("Ethics Approval: ", "Not applicable (exclusively public, de-identified FDA AEMS/FAERS and public structural/bioactivity data)."),
        ("Data & Code Archive: ", "https://github.com/Kaled-Bouchagraoui/tki-cardiotoxicity-pv; Zenodo DOI: https://doi.org/10.5281/zenodo.25560578 (concept DOI: https://doi.org/10.5281/zenodo.25560577)"),
        ("AI-Assistance Disclosure: ", "An automated coding assistant drafted code, audit scripts, and manuscript prose under human-authored study instructions. All numerical values were audited programmatically against executed v2.1 artifacts."),
    ]
    for label, val in lines:
        p = doc.add_paragraph()
        r1 = p.add_run(label)
        r1.bold = True
        p.add_run(val)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(out_path))


def _export_standalone_figures() -> None:
    import shutil

    import numpy as np
    from PIL import Image

    fig_src = PUB / "figures"
    fig_out = SUB / "figures"
    if fig_out.exists():
        shutil.rmtree(fig_out)
    fig_out.mkdir(parents=True, exist_ok=True)

    for pdf_path in sorted(fig_src.glob("*.pdf")):
        shutil.copy2(pdf_path, fig_out / pdf_path.name)

    for png_path in sorted(fig_src.glob("*.png")):
        im = Image.open(png_path).convert("L")
        arr = np.asarray(im)
        assert arr.ndim == 2, f"Expected grayscale array for {png_path.name}"
        dpi = im.info.get("dpi", (300.0, 300.0))
        tif_path = fig_out / f"{png_path.stem}.tif"
        im.save(tif_path, format="TIFF", compression="tiff_lzw", dpi=(max(300, round(dpi[0])), max(300, round(dpi[1]))))


def main() -> None:
    SUB.mkdir(parents=True, exist_ok=True)
    main_tables = [
        PUB / "tables" / "table1_cohort_characteristics.md",
        PUB / "tables" / "table2_primary_disproportionality.md",
        PUB / "tables" / "table3_structural_comparability.md",
        PUB / "tables" / "table4_fault_injection.md",
    ]
    md_to_docx(PUB / "manuscript.md", SUB / "manuscript.docx", double_space=True, append_tables=main_tables)
    md_to_docx(PUB / "cover_letter_draft.md", SUB / "cover_letter.docx", double_space=False)
    _export_title_page(SUB / "title_page.docx")
    md_to_bw_pdf(PUB / "supplementary_material.md", SUB / "supplementary_material.pdf")
    _export_standalone_figures()
    _verify_no_markup_leaks()
    print("EXPORTED_SUBMISSION_FILES_VERIFIED")


if __name__ == "__main__":
    main()
