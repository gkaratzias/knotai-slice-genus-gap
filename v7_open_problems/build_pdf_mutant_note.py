"""Builds a crisp, publication-style 2-3 page PDF note (KnotAI_Mutant_HFK_Note.pdf) for Zenodo."""
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import cm
from reportlab.platypus import (
    HRFlowable,
    KeepTogether,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)

BASE = Path(__file__).resolve().parent
OUT_PDF = BASE / "KnotAI_Mutant_HFK_Note.pdf"


def add_page_number(canvas, doc):
    canvas.saveState()
    canvas.setFont("Times-Roman", 9)
    canvas.setFillColor(colors.HexColor("#555555"))
    canvas.drawCentredString(A4[0] / 2.0, 1.2 * cm, f"{doc.page}")
    canvas.restoreState()


def build_styles():
    styles = getSampleStyleSheet()
    styles.add(ParagraphStyle("PaperTitle", fontName="Times-Bold", fontSize=14.6, leading=21.5,
                              alignment=TA_CENTER, spaceAfter=7, textColor=colors.HexColor("#111111")))
    styles.add(ParagraphStyle("PaperAuthor", fontName="Times-Roman", fontSize=9.6, leading=13,
                              alignment=TA_CENTER, spaceAfter=2, textColor=colors.HexColor("#333333")))
    styles.add(ParagraphStyle("AbsHeading", fontName="Times-Bold", fontSize=9.8, leading=12.5,
                              alignment=TA_CENTER, spaceBefore=5, spaceAfter=2))
    styles.add(ParagraphStyle("AbsBody", fontName="Times-Roman", fontSize=9.0, leading=14.2,
                              alignment=TA_JUSTIFY, leftIndent=16, rightIndent=16, spaceAfter=6))
    styles.add(ParagraphStyle("H1", fontName="Times-Bold", fontSize=11.4, leading=15.0,
                              spaceBefore=12, spaceAfter=6, textColor=colors.HexColor("#111111")))
    styles.add(ParagraphStyle("H2", fontName="Times-Bold", fontSize=9.9, leading=13.5,
                              spaceBefore=8, spaceAfter=4, textColor=colors.HexColor("#222222")))
    styles.add(ParagraphStyle("Body", fontName="Times-Roman", fontSize=9.4, leading=14.4,
                              alignment=TA_JUSTIFY, spaceAfter=6))
    styles.add(ParagraphStyle("BulletP", fontName="Times-Roman", fontSize=9.2, leading=12.4,
                              leftIndent=14, firstLineIndent=-8, spaceAfter=2.5, alignment=TA_JUSTIFY))
    styles.add(ParagraphStyle("Caption", fontName="Times-Italic", fontSize=8.2, leading=10.5,
                              alignment=TA_CENTER, spaceBefore=2, spaceAfter=7, textColor=colors.HexColor("#444444")))
    styles.add(ParagraphStyle("CodeBox", fontName="Courier", fontSize=8.1, leading=10.5,
                              leftIndent=12, spaceBefore=3, spaceAfter=4, textColor=colors.HexColor("#222222")))
    return styles


def make_table(data, col_widths):
    cs = ParagraphStyle("TC", fontName="Times-Roman", fontSize=7.7, leading=9.8, alignment=TA_CENTER)
    cl = ParagraphStyle("TL", fontName="Times-Roman", fontSize=7.7, leading=9.8)
    hs = ParagraphStyle("TH", fontName="Times-Bold", fontSize=7.7, leading=9.8, alignment=TA_CENTER)
    hl = ParagraphStyle("THL", fontName="Times-Bold", fontSize=7.7, leading=9.8)
    rows = []
    for ri, row in enumerate(data):
        rows.append([
            Paragraph(v, (hl if ci == 0 else hs) if ri == 0 else (cl if ci == 0 else cs))
            for ci, v in enumerate(row)
        ])
    t = Table(rows, colWidths=col_widths, repeatRows=1)
    t.setStyle(TableStyle([
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("LINEABOVE", (0, 0), (-1, 0), 1.0, colors.black),
        ("LINEBELOW", (0, 0), (-1, 0), 0.6, colors.black),
        ("LINEBELOW", (0, -1), (-1, -1), 1.0, colors.black),
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#F2F4F8")),
        ("TOPPADDING", (0, 0), (-1, -1), 3.6),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 3.6),
        ("LEFTPADDING", (0, 0), (-1, -1), 3.0),
        ("RIGHTPADDING", (0, 0), (-1, -1), 3.0),
    ]))
    return t


def build_pdf():
    doc = SimpleDocTemplate(
        str(OUT_PDF), pagesize=A4,
        leftMargin=1.8 * cm, rightMargin=1.8 * cm,
        topMargin=1.7 * cm, bottomMargin=1.7 * cm,
        title="Empirical Monotonicity and HFK A=0 Collapse Across 106 Mutant Knot Pairs",
        author="George Karatzias",
    )
    st = build_styles()
    story = []

    story.append(Paragraph(
        "An Empirical Monotonicity and HFK<sub>A=0</sub>-Collapse Pattern Across "
        "106 Mutant Knot Pairs (≤ 13 Crossings)", st["PaperTitle"]))
    story.append(Paragraph("<b>George Karatzias</b> — KnotAI Visuals (Independent Research Note)", st["PaperAuthor"]))
    story.append(Paragraph("Data: database_knotinfo (2026.12.16), SnapPy 3.3.2, knot_floer_homology 1.2.3  |  December 2026", st["PaperAuthor"]))
    story.append(Paragraph("Code &amp; Reproduction: https://github.com/gkaratzias/knotai-slice-genus-gap/tree/main/v7_open_problems", st["PaperAuthor"]))
    story.append(Spacer(1, 5))
    story.append(HRFlowable(width="100%", thickness=0.6, color=colors.HexColor("#CCCCCC")))

    story.append(Paragraph("Abstract", st["AbsHeading"]))
    story.append(Paragraph(
        "We systematically enumerate all <b>106 prime knot pairs</b> (≤ 13 crossings) in database_knotinfo (2026.12.16) "
        "with exact known smooth slice genus g<sub>4</sub>(K), identical hyperbolic volume (tol. 10<sup>−5</sup>), identical "
        "determinant, identical total rank of knot Floer homology HFK(K), and strictly different Seifert genera "
        "g<sub>3</sub>(K<sub>1</sub>) &gt; g<sub>3</sub>(K<sub>2</sub>). Two striking empirical laws emerge: "
        "(1) <b>Slice-genus monotonicity (0/106 violations):</b> g<sub>4</sub>(K<sub>1</sub>) ≥ g<sub>4</sub>(K<sub>2</sub>) "
        "holds in every pair (19 with Δg<sub>4</sub> &gt; 0, 87 with Δg<sub>4</sub> = 0, and <b>0 with Δg<sub>4</sub> &lt; 0</b>); "
        "(2) <b>HFK<sub>A=0</sub> collapse (19/19, p = 8.17 × 10<sup>−5</sup>):</b> defining a<sub>0</sub>(K) = "
        "rk HFK(K, A = 0), every pair with Δg<sub>4</sub> &gt; 0 satisfies Δa<sub>0</sub> &lt; 0 (19/19, 100.0%), "
        "with nearly <b>twice the mean drop</b> (<b>−9.47</b> vs. <b>−4.82</b>; Mann–Whitney U = 352.0, p = 8.169 × 10<sup>−5</sup>). "
        "Both the Conway knot (11n<sub>34</sub> vs. 11n<sub>42</sub>) and 11n<sub>45</sub> (vs. 11n<sub>39</sub>) appear as the "
        "#1 and #2 entries in the Δg<sub>4</sub> &gt; 0 table (Δa<sub>0</sub> = −5, ΔMsp = +2). Among unsolved 13-crossing "
        "mutant families, 13n<sub>3871</sub>/13n<sub>3872</sub>/13n<sub>3897</sub> (Δa<sub>0</sub> = −9) and 13n<sub>65</sub> "
        "(Δa<sub>0</sub> = −5) mirror the Conway signature, whereas 13n<sub>3936</sub> (Δa<sub>0</sub> = 0, identical HFK to two "
        "proven-slice twins) stands out as a prime slice candidate.", st["AbsBody"]))
    story.append(HRFlowable(width="100%", thickness=0.6, color=colors.HexColor("#CCCCCC")))

    t1 = [
        ["Category", "Pairs (n)", "Fraction", "Δa<sub>0</sub> &lt; 0", "Mean Δa<sub>0</sub>", "Δ#gradings &gt; 0"],
        ["Δg<sub>4</sub> &gt; 0 (Conway/KT type)", "<b>19</b>", "17.9%", "<b>19/19 (100.0%)</b>", "<b>−9.47</b>", "<b>19/19 (100.0%)</b>"],
        ["Δg<sub>4</sub> = 0 (same slice genus)", "87", "82.1%", "74/87 (85.1%)", "−4.82", "87/87 (100.0%)"],
        ["Δg<sub>4</sub> &lt; 0 (counterexamples)", "<b>0</b>", "<b>0.0%</b>", "—", "—", "—"],
    ]
    story.append(KeepTogether([
        Paragraph("1. Exact Empirical Findings (106 Mutant Pairs, ≤ 13 Crossings)", st["H1"]),
        Paragraph("Evaluated via <i>test_mutant_hfk_law.py</i> across 183 unique knots with exact knot_floer_homology(). "
                  "Mann–Whitney U test on Δa<sub>0</sub> (Δg<sub>4</sub> &gt; 0 vs. Δg<sub>4</sub> = 0): "
                  "<b>U = 352.0, p = 8.169 × 10<sup>−5</sup></b>.", st["Body"]),
        make_table(t1, [4.6*cm, 2.0*cm, 1.9*cm, 2.9*cm, 2.3*cm, 3.0*cm]),
        Paragraph("Table 1: Summary of all 106 same-volume, same-determinant, same-HFK-rank pairs with Δg<sub>3</sub> &gt; 0.", st["Caption"]),
    ]))

    t2 = [
        ["Higher-g<sub>3</sub> Knot (K<sub>1</sub>)", "Lower-g<sub>3</sub> Twin (K<sub>2</sub>)", "Δg<sub>3</sub>", "Δg<sub>4</sub>", "Δa<sub>0</sub>", "Δ#gradings", "ΔMsp"],
        ["11n<sub>34</sub> (Conway)", "11n<sub>42</sub> (KT)", "+1", "+1", "−5", "+4", "+2"],
        ["11n<sub>45</sub>", "11n<sub>39</sub>", "+1", "+1", "−5", "+5", "+2"],
        ["12n<sub>31</sub>", "12n<sub>23</sub>", "+1", "+1", "−5", "+4", "+2"],
        ["12n<sub>221</sub>", "12n<sub>57</sub>", "+1", "+1", "−5", "+4", "+2"],
        ["13n<sub>176</sub>", "13n<sub>164</sub>", "+1", "+1", "−5", "+4", "+2"],
        ["13n<sub>866</sub>", "13n<sub>1019</sub>", "+1", "+1", "−10", "+4", "+2"],
        ["13n<sub>871</sub>", "13n<sub>886</sub>", "+1", "+1", "−9", "+4", "+2"],
        ["13n<sub>1096</sub>", "13n<sub>917</sub>", "+1", "+1", "−9", "+6", "+2"],
        ["13n<sub>1090</sub>", "13n<sub>939</sub>", "+1", "+1", "−10", "+5", "+2"],
        ["13n<sub>1071</sub>", "13n<sub>1027</sub>", "+1", "+1", "−5", "+4", "+2"],
        ["13n<sub>1287</sub>", "13n<sub>1313</sub>", "+1", "+1", "−10", "+4", "+2"],
        ["13n<sub>3723</sub>", "13n<sub>3726</sub>", "+1", "+1", "−14", "+6", "+2"],
    ]
    story.append(KeepTogether([
        Paragraph("2. Representative Δg<sub>4</sub> &gt; 0 Pairs (Including 11n<sub>34</sub> and 11n<sub>45</sub>)", st["H1"]),
        make_table(t2, [3.6*cm, 3.6*cm, 1.5*cm, 1.5*cm, 1.6*cm, 2.3*cm, 1.6*cm]),
        Paragraph("Table 2: First 12 of the 19 exact pairs with Δg<sub>4</sub> &gt; 0. Note Conway (11n<sub>34</sub>) and 11n<sub>45</sub> at ranks #1 and #2.", st["Caption"]),
    ]))

    t3 = [
        ["Family", "Unsolved Knot(s)", "Solved Twin(s)", "Δg<sub>3</sub>", "Δa<sub>0</sub>", "Δ#gr", "ΔMsp"],
        ["13n<sub>65</sub> ([0,1])", "13n<sub>65</sub>", "13n<sub>71</sub> (g<sub>4</sub>=0)", "+1", "<b>−5</b>", "+4", "+2"],
        ["13n<sub>3871</sub> ([0,1])", "13n<sub>3871</sub>, 13n<sub>3872</sub>, 13n<sub>3897</sub>", "13n<sub>3934</sub>, 13n<sub>3938</sub> (g<sub>4</sub>=0)", "+1", "<b>−9</b>", "+4", "+2"],
        ["13n<sub>3871</sub> ([0,1])", "13n<sub>3936</sub>", "13n<sub>3934</sub>, 13n<sub>3938</sub> (g<sub>4</sub>=0)", "<b>0</b>", "<b>0</b>", "<b>0</b>", "<b>0</b>"],
        ["13n<sub>459</sub> ([1,2])", "13n<sub>459</sub>", "13n<sub>487</sub> (g<sub>4</sub>=1)", "+1", "−2", "+3", "+2"],
        ["13n<sub>863</sub> ([1,2])", "13n<sub>863</sub>", "13n<sub>1016</sub> (g<sub>4</sub>=1)", "+1", "−2", "+4", "+2"],
        ["13n<sub>3842</sub> ([1,2])", "13n<sub>3842</sub>", "13n<sub>3856</sub> (g<sub>4</sub>=1)", "+1", "−1", "+4", "+2"],
    ]
    story.append(KeepTogether([
        Paragraph("3. Unsolved 13-Crossing Mutant Families in KnotInfo 2026.12.16", st["H1"]),
        make_table(t3, [2.7*cm, 4.3*cm, 4.0*cm, 1.3*cm, 1.4*cm, 1.3*cm, 1.4*cm]),
        Paragraph("Table 3: All 5 unsolved 13-crossing same-volume mutant families. The Δa<sub>0</sub> = −9 drop of 13n<sub>3871/3872/3897</sub> "
                  "matches the Δg<sub>4</sub> &gt; 0 mean (−9.47) and aligns with independent Khovanov/Steenrod-square non-sliceness obstructions.", st["Caption"]),
    ]))

    story.append(Paragraph("4. Formal Conjecture, Mechanism, and Limitations", st["H1"]))
    story.append(Paragraph(
        "<b>Conjecture (Empirical, ≤ 13 crossings):</b> For prime hyperbolic knots K<sub>1</sub>, K<sub>2</sub> sharing identical "
        "hyperbolic volume, determinant, and total HFK rank with g<sub>3</sub>(K<sub>1</sub>) &gt; g<sub>3</sub>(K<sub>2</sub>): "
        "(a) g<sub>4</sub>(K<sub>1</sub>) ≥ g<sub>4</sub>(K<sub>2</sub>); and (b) strict jumps g<sub>4</sub>(K<sub>1</sub>) &gt; g<sub>4</sub>(K<sub>2</sub>) "
        "are associated with significantly larger drops in a<sub>0</sub>(K) = rk HFK(K, A = 0) than Δg<sub>4</sub> = 0 pairs.", st["Body"]))
    story.append(Paragraph(
        "<b>Limitations:</b> This note reports an empirical computational finding—not a formal proof. All statistics are "
        "derived from ≤ 13-crossing KnotInfo entries; extending the counterexample search to 14–16 crossings and analyzing the "
        "underlying CFK<sup>∞</sup> mechanism under mutation remain open problems.", st["Body"]))

    story.append(Paragraph("5. Reproducibility", st["H1"]))
    story.append(Paragraph(
        "cd v7_open_problems<br/>python find_mutant_twins.py<br/>python mutant_families_hfk.py<br/>python test_mutant_hfk_law.py",
        st["CodeBox"]))

    doc.build(story, onFirstPage=add_page_number, onLaterPages=add_page_number)
    print(f"Built PDF: {OUT_PDF} ({OUT_PDF.stat().st_size} bytes)")


if __name__ == "__main__":
    build_pdf()
