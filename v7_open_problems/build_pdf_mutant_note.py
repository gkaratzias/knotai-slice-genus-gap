"""Builds a crisp, publication-style PDF research note (v2) for Zenodo:
KnotAI_Mutant_HFK_Note.pdf

Includes:
  - Honest erratum correcting (A, M) tuple ordering from v1
  - Exact corrected <=13c table (106 mutant pairs, both TRUE a0 and m0)
  - Exhaustive 14-crossing verified census (91,616 knots -> 4,516 mutant pairs)
  - Unsolved 13c mutant families (corrected a0, m0)
  - Prof. Charles Livingston's pretzel family P(3,-3,7,5,-5) vs P(3,5,-3,-5,7)
"""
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
    canvas.drawCentredString(A4[0] / 2.0, 1.15 * cm, f"{doc.page}")
    canvas.restoreState()


def build_styles():
    styles = getSampleStyleSheet()
    styles.add(ParagraphStyle("PaperTitle", fontName="Times-Bold", fontSize=13.8, leading=19.8,
                              alignment=TA_CENTER, spaceAfter=6, textColor=colors.HexColor("#111111")))
    styles.add(ParagraphStyle("PaperAuthor", fontName="Times-Roman", fontSize=9.2, leading=12.6,
                              alignment=TA_CENTER, spaceAfter=2, textColor=colors.HexColor("#333333")))
    styles.add(ParagraphStyle("ErratumBox", fontName="Times-Roman", fontSize=8.3, leading=12.0,
                              alignment=TA_JUSTIFY, leftIndent=12, rightIndent=12, spaceBefore=4, spaceAfter=6,
                              backColor=colors.HexColor("#F7F9FC"), borderPadding=5))
    styles.add(ParagraphStyle("AbsHeading", fontName="Times-Bold", fontSize=9.6, leading=12.0,
                              alignment=TA_CENTER, spaceBefore=5, spaceAfter=2))
    styles.add(ParagraphStyle("AbsBody", fontName="Times-Roman", fontSize=8.8, leading=13.4,
                              alignment=TA_JUSTIFY, leftIndent=14, rightIndent=14, spaceAfter=5))
    styles.add(ParagraphStyle("H1", fontName="Times-Bold", fontSize=10.8, leading=14.2,
                              spaceBefore=10, spaceAfter=4.5, textColor=colors.HexColor("#111111")))
    styles.add(ParagraphStyle("Body", fontName="Times-Roman", fontSize=9.0, leading=13.5,
                              alignment=TA_JUSTIFY, spaceAfter=5))
    styles.add(ParagraphStyle("Caption", fontName="Times-Italic", fontSize=7.9, leading=10.2,
                              alignment=TA_CENTER, spaceBefore=2, spaceAfter=6, textColor=colors.HexColor("#444444")))
    styles.add(ParagraphStyle("CodeBox", fontName="Courier", fontSize=7.9, leading=10.4,
                              leftIndent=12, spaceBefore=2, spaceAfter=4, textColor=colors.HexColor("#222222")))
    return styles


def make_table(data, col_widths):
    cs = ParagraphStyle("TC", fontName="Times-Roman", fontSize=7.5, leading=9.6, alignment=TA_CENTER)
    cl = ParagraphStyle("TL", fontName="Times-Roman", fontSize=7.5, leading=9.6)
    hs = ParagraphStyle("TH", fontName="Times-Bold", fontSize=7.5, leading=9.6, alignment=TA_CENTER)
    hl = ParagraphStyle("THL", fontName="Times-Bold", fontSize=7.5, leading=9.6)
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
        ("TOPPADDING", (0, 0), (-1, -1), 3.2),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 3.2),
        ("LEFTPADDING", (0, 0), (-1, -1), 2.8),
        ("RIGHTPADDING", (0, 0), (-1, -1), 2.8),
    ]))
    return t


def build_pdf():
    doc = SimpleDocTemplate(
        str(OUT_PDF), pagesize=A4,
        leftMargin=1.7 * cm, rightMargin=1.7 * cm,
        topMargin=1.55 * cm, bottomMargin=1.55 * cm,
        title="Empirical Monotonicity and Middle-Grading HFK Collapse Across 4,622 Mutant Knot Pairs (v2)",
        author="George Karatzias",
    )
    st = build_styles()
    story = []

    story.append(Paragraph(
        "Empirical Monotonicity and Middle-Grading (HFK<sub>A=0</sub>, HFK<sub>M=0</sub>) Collapse "
        "Across 4,622 Mutant Knot Pairs (≤ 14 Crossings) — v2", st["PaperTitle"]))
    story.append(Paragraph("<b>George Karatzias</b> — KnotAI Visuals (Independent Research Note, Version 2)", st["PaperAuthor"]))
    story.append(Paragraph("Data: database_knotinfo (2026.12.16), SnapPy 3.3.2, knot_floer_homology 1.2.3  |  December 2026", st["PaperAuthor"]))
    story.append(Paragraph("Zenodo (v1): https://zenodo.org/records/25653975 (DOI: 10.5281/zenodo.25653975)  |  GitHub: gkaratzias/knotai-slice-genus-gap", st["PaperAuthor"]))
    story.append(Spacer(1, 4))
    story.append(HRFlowable(width="100%", thickness=0.6, color=colors.HexColor("#CCCCCC")))

    story.append(Paragraph(
        "<b>Erratum (v1 → v2):</b> In v1, our parser unpacked <i>knot_floer_homology()[\"ranks\"]</i> keys as (m, a) "
        "instead of the true (a, m) ordering. Thus v1 values labeled HFK<sub>A=0</sub> were actually HFK<sub>M=0</sub> "
        "(Maslov grading M = 0). Version 2 reports <b>both</b> true a<sub>0</sub> = rk HFK(A = 0) and true m<sub>0</sub> = rk HFK(M = 0), "
        "adds an exhaustive 91,616-knot 14-crossing scan, and reports Prof. Charles Livingston's pretzel check.",
        st["ErratumBox"]))

    story.append(Paragraph("Abstract", st["AbsHeading"]))
    story.append(Paragraph(
        "Using database_knotinfo (2026.12.16), SnapPy 3.3.2, and knot_floer_homology 1.2.3, we analyze: "
        "(i) all <b>106 prime knot pairs</b> (≤ 13 crossings) with exact known smooth slice genus g<sub>4</sub>(K), matching hyperbolic volume "
        "(tol. 10<sup>−5</sup>), determinant, total HFK rank, and g<sub>3</sub>(K<sub>1</sub>) &gt; g<sub>3</sub>(K<sub>2</sub>); and "
        "(ii) all <b>4,516 verified mutant-candidate pairs</b> from an exhaustive scan of all <b>91,616 non-alternating 14-crossing prime knots</b> "
        "in HTLinkExteriors (exact Alexander polynomial, |Δvol| ≤ 10<sup>−6</sup>, 0-surgery vol match ≤ 10<sup>−5</sup>, exact total HFK rank, non-isometric). "
        "At ≤ 13c, g<sub>4</sub>(K<sub>1</sub>) ≥ g<sub>4</sub>(K<sub>2</sub>) holds with <b>0/106 violations</b> (19 Δg<sub>4</sub> &gt; 0, 87 Δg<sub>4</sub> = 0). "
        "At 14c, |τ| never differed once across all <b>4,516</b> verified pairs (0 diffs in 4,080 Δg<sub>3</sub> = 0 and 436 Δg<sub>3</sub> &gt; 0 pairs). "
        "Across all <b>542</b> pairs with Δg<sub>3</sub> &gt; 0 (106 at ≤ 13c + 436 at 14c), true Δa<sub>0</sub> &lt; 0 holds in <b>542/542 (100.0%)</b>; "
        "at ≤ 13c, true m<sub>0</sub> provides the sharper separation between Δg<sub>4</sub> &gt; 0 and Δg<sub>4</sub> = 0 "
        "(19/19 vs. 74/87, mean −9.47 vs. −4.82, Mann–Whitney U = 352.0, <b>p = 8.17 × 10<sup>−5</sup></b>).",
        st["AbsBody"]))
    story.append(HRFlowable(width="100%", thickness=0.6, color=colors.HexColor("#CCCCCC")))

    t1 = [
        ["Category", "Pairs (n)", "TRUE Δa<sub>0</sub> &lt; 0", "Mean Δa<sub>0</sub>", "TRUE Δm<sub>0</sub> &lt; 0", "Mean Δm<sub>0</sub>", "Δ#gr &gt; 0"],
        ["Δg<sub>4</sub> &gt; 0 (Conway/KT type)", "<b>19</b>", "<b>19/19 (100%)</b>", "<b>−13.89</b>", "<b>19/19 (100%)</b>", "<b>−9.47</b>", "19/19"],
        ["Δg<sub>4</sub> = 0 (same slice genus)", "87", "87/87 (100%)", "−10.07", "74/87 (85.1%)", "−4.82", "87/87"],
        ["Δg<sub>4</sub> &lt; 0 (counterexamples)", "<b>0</b>", "—", "—", "—", "—", "—"],
    ]
    story.append(KeepTogether([
        Paragraph("1. Corrected Findings at ≤ 13 Crossings (106 Pairs)", st["H1"]),
        Paragraph("Mann–Whitney U (Δg<sub>4</sub> &gt; 0 vs. Δg<sub>4</sub> = 0): "
                  "<b>true Δa<sub>0</sub>:</b> U = 503.5, p = 0.00630 &nbsp;|&nbsp; "
                  "<b>true Δm<sub>0</sub>:</b> U = 352.0, <b>p = 8.169 × 10<sup>−5</sup></b>.", st["Body"]),
        make_table(t1, [4.2*cm, 1.6*cm, 2.5*cm, 2.0*cm, 2.5*cm, 2.0*cm, 1.8*cm]),
        Paragraph("Table 1: Corrected summary of all 106 same-volume, same-determinant, same-HFK-rank pairs with Δg<sub>3</sub> &gt; 0 (mutant_hfk_law_corrected.json).", st["Caption"]),
    ]))

    t2 = [
        ["K<sub>1</sub> (higher g<sub>3</sub>)", "K<sub>2</sub> (lower g<sub>3</sub>)", "Δg<sub>3</sub>", "Δg<sub>4</sub>", "Δa<sub>0</sub>", "Δm<sub>0</sub>", "Δ#gr", "ΔMsp"],
        ["11n<sub>34</sub> (Conway)", "11n<sub>42</sub> (KT)", "+1", "+1", "−8", "−5", "+4", "+2"],
        ["11n<sub>45</sub>", "11n<sub>39</sub>", "+1", "+1", "−8", "−5", "+5", "+3"],
        ["12n<sub>31</sub>", "12n<sub>23</sub>", "+1", "+1", "−8", "−5", "+4", "+2"],
        ["12n<sub>221</sub>", "12n<sub>57</sub>", "+1", "+1", "−8", "−5", "+4", "+2"],
        ["13n<sub>176</sub>", "13n<sub>164</sub>", "+1", "+1", "−8", "−5", "+4", "+2"],
        ["13n<sub>866</sub>", "13n<sub>1019</sub>", "+1", "+1", "−16", "−10", "+4", "+2"],
        ["13n<sub>871</sub>", "13n<sub>886</sub>", "+1", "+1", "−12", "−9", "+4", "+2"],
        ["13n<sub>1096</sub>", "13n<sub>917</sub>", "+1", "+1", "−12", "−9", "+6", "+3"],
        ["13n<sub>1090</sub>", "13n<sub>939</sub>", "+1", "+1", "−16", "−10", "+5", "+3"],
        ["13n<sub>1071</sub>", "13n<sub>1027</sub>", "+1", "+1", "−8", "−5", "+4", "+2"],
        ["13n<sub>1287</sub>", "13n<sub>1313</sub>", "+1", "+1", "−16", "−10", "+4", "+2"],
        ["13n<sub>3723</sub>", "13n<sub>3726</sub>", "+1", "+1", "−20", "−14", "+6", "+3"],
    ]
    story.append(KeepTogether([
        Paragraph("2. Representative Δg<sub>4</sub> &gt; 0 Pairs (Corrected Grading Values)", st["H1"]),
        make_table(t2, [3.3*cm, 3.3*cm, 1.3*cm, 1.3*cm, 1.6*cm, 1.6*cm, 1.6*cm, 1.6*cm]),
        Paragraph("Table 2: First 12 of the 19 exact Δg<sub>4</sub> &gt; 0 pairs with true Δa<sub>0</sub> (A=0), true Δm<sub>0</sub> (M=0), and Maslov span ΔMsp.", st["Caption"]),
    ]))

    t3 = [
        ["Metric (14-Crossing Exhaustive Non-Alternating Census)", "Count / Value"],
        ["Non-alternating 14c prime knots scanned (SnapPy HTLinkExteriors)", "<b>91,616</b>"],
        ["Unique knots with exact knot_floer_homology() computed", "9,018"],
        ["Raw same-volume (&lt; 10<sup>−5</sup>) + same total-rank pairs", "4,526"],
        ["<b>Verified mutant-candidate pairs</b> (exact Δ<sub>K</sub>(t), |Δvol| ≤ 10<sup>−6</sup>, 0-surg ≤ 10<sup>−5</sup>, non-isometric)", "<b>4,516</b>"],
        ["Pairs with Δg<sub>3</sub> = 0  (differences in |τ|)", "4,080  (<b>0</b> diffs)"],
        ["Pairs with Δg<sub>3</sub> &gt; 0  (differences in |τ|)", "<b>436</b>  (<b>0</b> diffs)"],
        ["True Δa<sub>0</sub> &lt; 0 (A = 0) among Δg<sub>3</sub> &gt; 0 pairs", "<b>436 / 436 (100.0%)</b>, mean <b>−15.13</b>"],
        ["True Δm<sub>0</sub> &lt; 0 (M = 0) among Δg<sub>3</sub> &gt; 0 pairs", "366 / 436 (83.9%), mean −7.84"],
    ]
    story.append(KeepTogether([
        Paragraph("3. Exhaustive 14-Crossing Verified Mutant Census (91,616 Knots)", st["H1"]),
        make_table(t3, [11.6*cm, 5.2*cm]),
        Paragraph("Table 3: Output of hunt_14c_verified_mutants.py (493.7s, exit code 0). Only 10 raw near-volume collisions failed exact Alexander polynomial matching.", st["Caption"]),
    ]))

    t4 = [
        ["Family", "Unsolved Knot(s)", "Solved Twin(s)", "Δg<sub>3</sub>", "Δa<sub>0</sub>", "Δm<sub>0</sub>", "Δ#gr", "ΔMsp"],
        ["13n<sub>65</sub> ([0,1])", "13n<sub>65</sub>", "13n<sub>71</sub> (g<sub>4</sub>=0)", "+1", "<b>−8</b>", "<b>−5</b>", "+4", "+2"],
        ["13n<sub>3871</sub> ([0,1])", "13n<sub>3871</sub>, 13n<sub>3872</sub>, 13n<sub>3897</sub>", "13n<sub>3934</sub>, 13n<sub>3938</sub> (g<sub>4</sub>=0)", "+1", "<b>−12</b>", "<b>−9</b>", "+4", "+2"],
        ["13n<sub>3871</sub> ([0,1])", "13n<sub>3936</sub>", "13n<sub>3934</sub>, 13n<sub>3938</sub> (g<sub>4</sub>=0)", "<b>0</b>", "<b>0</b>", "<b>0</b>", "<b>0</b>", "<b>0</b>"],
        ["13n<sub>459</sub> ([1,2])", "13n<sub>459</sub>", "13n<sub>487</sub> (g<sub>4</sub>=1)", "+1", "−4", "−2", "+3", "+2"],
        ["13n<sub>863</sub> ([1,2])", "13n<sub>863</sub>", "13n<sub>1016</sub> (g<sub>4</sub>=1)", "+1", "−4", "−2", "+4", "+2"],
        ["13n<sub>3842</sub> ([1,2])", "13n<sub>3842</sub>", "13n<sub>3856</sub> (g<sub>4</sub>=1)", "+1", "−12", "−1", "+4", "+2"],
    ]
    story.append(KeepTogether([
        Paragraph("4. Unsolved 13-Crossing Mutant Families (Corrected Values)", st["H1"]),
        make_table(t4, [2.5*cm, 3.8*cm, 3.6*cm, 1.1*cm, 1.2*cm, 1.2*cm, 1.2*cm, 1.2*cm]),
        Paragraph("Table 4: All 5 unsolved 13-crossing same-volume mutant families in database_knotinfo (2026.12.16).", st["Caption"]),
    ]))

    story.append(Paragraph("5. Check of Livingston's Pretzel Family: P(3,−3,7,5,−5) vs. P(3,5,−3,−5,7)", st["H1"]))
    story.append(Paragraph(
        "Following correspondence with Prof. Charles Livingston, we evaluated all 12 distinct cyclic/reversal permutations "
        "of (3, −3, 7, 5, −5) in SnapPy (<i>check_livingston_pretzel.py</i>). All 12 are pairwise non-isometric yet share "
        "identical volume (25.26596393), 0-surgery volume (24.17966534), det = 225, Alexander polynomial "
        "12t<sup>2</sup> − 56t + 89 − 56t<sup>−1</sup> + 12t<sup>−2</sup>, and full HFK (g<sub>3</sub> = 2, τ = ν = ε = 0, "
        "total rank = 609, a<sub>0</sub> = 233, m<sub>0</sub> = 209). Thus HFK cannot distinguish P(3,5,−3,−5,7) from "
        "slice P(3,−3,7,5,−5); deeper obstructions (e.g., Casson–Gordon or Khovanov s) are required.", st["Body"]))

    story.append(Paragraph("6. Limitations, Open Problems, and Acknowledgments", st["H1"]))
    story.append(Paragraph(
        "<b>Limitations:</b> This is an empirical computational study, not a formal proof. At 14 crossings, τ is only a lower bound "
        "on g<sub>4</sub>, so 0 differences in |τ| do not rule out a g<sub>4</sub> counterexample. Because total HFK rank is fixed "
        "while Alexander support expands when Δg<sub>3</sub> &gt; 0, interior rank redistribution is expected; explaining why true "
        "a<sub>0</sub> drops in 542/542 (100%) pairs and why m<sub>0</sub> sharply separates Δg<sub>4</sub> &gt; 0 from Δg<sub>4</sub> = 0 "
        "(p = 8.17 × 10<sup>−5</sup>) remains open. <b>Acknowledgments:</b> We thank Prof. Charles Livingston (Indiana University) "
        "for suggesting the pretzel family and the >13-crossing search.", st["Body"]))

    story.append(Paragraph("7. Reproducibility", st["H1"]))
    story.append(Paragraph(
        "python v7_open_problems/mutant_families_hfk.py<br/>"
        "python v7_open_problems/test_mutant_hfk_law.py<br/>"
        "python v8_livingston_hunt/check_livingston_pretzel.py<br/>"
        "python v8_livingston_hunt/hunt_14c_verified_mutants.py",
        st["CodeBox"]))

    doc.build(story, onFirstPage=add_page_number, onLaterPages=add_page_number)
    print(f"Built PDF: {OUT_PDF} ({OUT_PDF.stat().st_size} bytes)")


if __name__ == "__main__":
    build_pdf()
