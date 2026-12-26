"""Builds the final, peer-review-hardened Version 3.2 PDF research note for Zenodo:
KnotAI_Mutant_HFK_Note.pdf

Clean 3-tier reporting of (t+1)^4 | D(t):
  - Tier 1: 541/541 constructively verified <=14c 4-strand Conway mutants (dg3 > 0)
  - Tier 2: 11/11 newly constructed algebraic-tangle Conway mutants (15-21c diagrams
            after simplification, out of 675 pairs; non-isometric verified) -> mult(t+1) = 4
  - Tier 3: 537/537 additional <=14c dg3 = 0 candidate pairs with D(t) != 0 matching
            vol/Alex/rank/g3 (66 <=13c mult=4; 471 14c: 447 mult=4, 24 mult=6),
            explicitly flagged as NOT constructively verified as mutants
  - Contrast: known genus-2 mutant pair 14n22185/14n22589 -> mult(t+1) = 2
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
    PageBreak,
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
    canvas.drawCentredString(A4[0] / 2.0, 1.05 * cm, f"{doc.page}")
    canvas.restoreState()


def build_styles():
    styles = getSampleStyleSheet()
    styles.add(ParagraphStyle("PaperTitle", fontName="Times-Bold", fontSize=12.8, leading=18.0,
                              alignment=TA_CENTER, spaceAfter=4.0, textColor=colors.HexColor("#111111")))
    styles.add(ParagraphStyle("PaperAuthor", fontName="Times-Roman", fontSize=8.7, leading=11.6,
                              alignment=TA_CENTER, spaceAfter=1.4, textColor=colors.HexColor("#333333")))
    styles.add(ParagraphStyle("ErratumBox", fontName="Times-Roman", fontSize=7.7, leading=10.6,
                              alignment=TA_JUSTIFY, leftIndent=8, rightIndent=8, spaceBefore=3.0, spaceAfter=4.0,
                              backColor=colors.HexColor("#F5F7FA"), borderPadding=4.0))
    styles.add(ParagraphStyle("AbsHeading", fontName="Times-Bold", fontSize=9.1, leading=11.2,
                              alignment=TA_CENTER, spaceBefore=3.0, spaceAfter=1.5))
    styles.add(ParagraphStyle("AbsBody", fontName="Times-Roman", fontSize=8.25, leading=12.0,
                              alignment=TA_JUSTIFY, leftIndent=10, rightIndent=10, spaceAfter=3.2))
    styles.add(ParagraphStyle("H1", fontName="Times-Bold", fontSize=9.9, leading=12.8,
                              spaceBefore=7.0, spaceAfter=3.0, textColor=colors.HexColor("#111111")))
    styles.add(ParagraphStyle("Body", fontName="Times-Roman", fontSize=8.45, leading=12.1,
                              alignment=TA_JUSTIFY, spaceAfter=3.5))
    styles.add(ParagraphStyle("Caption", fontName="Times-Italic", fontSize=7.4, leading=9.3,
                              alignment=TA_CENTER, spaceBefore=1.6, spaceAfter=4.2, textColor=colors.HexColor("#444444")))
    styles.add(ParagraphStyle("RefText", fontName="Times-Roman", fontSize=7.65, leading=10.2,
                              leftIndent=12, firstLineIndent=-12, spaceAfter=1.8, alignment=TA_JUSTIFY))
    styles.add(ParagraphStyle("CodeBox", fontName="Courier", fontSize=7.35, leading=9.5,
                              leftIndent=10, spaceBefore=1.8, spaceAfter=2.5, textColor=colors.HexColor("#222222")))
    return styles


def make_table(data, col_widths):
    cs = ParagraphStyle("TC", fontName="Times-Roman", fontSize=7.1, leading=8.9, alignment=TA_CENTER)
    cl = ParagraphStyle("TL", fontName="Times-Roman", fontSize=7.1, leading=8.9)
    hs = ParagraphStyle("TH", fontName="Times-Bold", fontSize=7.1, leading=8.9, alignment=TA_CENTER)
    hl = ParagraphStyle("THL", fontName="Times-Bold", fontSize=7.1, leading=8.9)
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
        ("TOPPADDING", (0, 0), (-1, -1), 2.3),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 2.3),
        ("LEFTPADDING", (0, 0), (-1, -1), 2.3),
        ("RIGHTPADDING", (0, 0), (-1, -1), 2.3),
    ]))
    return t


def build_pdf():
    doc = SimpleDocTemplate(
        str(OUT_PDF), pagesize=A4,
        leftMargin=1.5 * cm, rightMargin=1.5 * cm,
        topMargin=1.35 * cm, bottomMargin=1.35 * cm,
        title="Empirical (t+1)^4 Divisibility of Delta-HFK(A) Under Conway Mutation - v3.2",
        author="George Karatzias",
    )
    st = build_styles()
    story = []

    story.append(Paragraph(
        "Empirical (t+1)<sup>4</sup> Divisibility of ΔHFK(A) Under 4-Strand Conway Mutation "
        "vs. a Known Genus-2 Mutant Pair — v3.2",
        st["PaperTitle"]))
    story.append(Paragraph("<b>George Karatzias</b> — KnotAI Visuals (Independent Research Note, Version 3.2)", st["PaperAuthor"]))
    story.append(Paragraph("Data: database_knotinfo (2026.12.16), SnapPy 3.3.2, knot_floer_homology 1.2.3  |  December 2026", st["PaperAuthor"]))
    story.append(Paragraph("Concept DOI: 10.5281/zenodo.25653974  |  GitHub: gkaratzias/knotai-slice-genus-gap/tree/main/v9_deep_structure", st["PaperAuthor"]))
    story.append(Spacer(1, 2.2))
    story.append(HRFlowable(width="100%", thickness=0.6, color=colors.HexColor("#CCCCCC")))

    story.append(Paragraph(
        "<b>Version History:</b> <b>v1 → v2</b> fixed an (m,a)→(a,m) swap in <i>knot_floer_homology()[\"ranks\"]</i>. "
        "<b>v2 → v3</b> added constructive mutation verification for all 542/542 Δg<sub>3</sub>&gt;0 pairs. "
        "<b>v3 → v3.1</b> corrected the 14c knot count (27,436 knots + 64,180 links = 91,616; <b>40,401 total knots</b>), "
        "restored two omitted zeros in Table 2 row 3, isolated (t+1)<sup>4</sup>, and cited [1–3]. "
        "<b>v3.1 → v3.2</b> adds the <b>537 Δg<sub>3</sub>=0</b> candidate pairs (clearly marked as unverified for mutation) "
        "and <b>11</b> newly constructed algebraic-tangle Conway mutants (diagrams of 15–21 crossings after simplification).",
        st["ErratumBox"]))

    story.append(Paragraph("Abstract", st["AbsHeading"]))
    story.append(Paragraph(
        "Let D(t) = Σ<sub>m</sub>(rk HFK(K<sub>1</sub>,A,m) − rk HFK(K<sub>2</sub>,A,m)) t<sup>A</sup> be the difference "
        "of Alexander-collapsed Poincaré polynomials of knot Floer homology. <b>Lemma (elementary):</b> whenever K<sub>1</sub>, K<sub>2</sub> "
        "share the same Alexander polynomial and total HFK rank, symmetry t ↔ t<sup>−1</sup> automatically forces "
        "<b>D(t) = 2(t−1)<sup>2</sup> R(t)</b> in Z[t<sup>±1</sup>] (and a<sub>0</sub> ≡ 0 mod 4). "
        "<b>Empirical observation:</b> across <b>40,401 prime knots</b> (12,965 ≤ 13c + 27,436 non-alternating 14c; 0 links in any pair), "
        "all <b>541/541</b> constructively verified 4-strand Conway mutant pairs with Δg<sub>3</sub> &gt; 0 satisfy "
        "<b>(t+1)<sup>4</sup> | D(t)</b> in Z[t]. In addition, among <b>675</b> newly constructed algebraic-tangle Conway mutant pairs "
        "(diagrams of 15–21 crossings after simplification; non-isometric complements checked), all <b>11/11</b> pairs with D(t) ≠ 0 "
        "(7 with Δg<sub>3</sub>=0, 4 with |Δg<sub>3</sub>|=1) have (t+1)-multiplicity <b>exactly 4</b>. "
        "A further <b>537</b> ≤14c Δg<sub>3</sub>=0 candidate pairs with D(t) ≠ 0 matching volume, Alexander polynomial, total rank, "
        "and Seifert genus also satisfy (t+1)<sup>4</sup> | D(t) (513 with mult. 4, 24 with mult. 6), though we have not yet "
        "constructively verified that these 537 pairs are mutants. By contrast, the known genus-2 mutant pair "
        "<b>14n<sub>22185</sub>/14n<sub>22589</sub></b> [2,3] yields D(t) = 2(t<sup>2</sup>−1)<sup>2</sup> (multiplicity <b>2</b>).",
        st["AbsBody"]))
    story.append(HRFlowable(width="100%", thickness=0.6, color=colors.HexColor("#CCCCCC")))

    t0 = [
        ["Dataset / Pair Class", "D(t) ≠ 0", "Mutation Verified?", "(t+1)-multiplicity", "(t+1)<sup>4</sup> | D(t)"],
        ["<b>≤ 14c, Δg<sub>3</sub> &gt; 0</b> (4-strand Conway)", "<b>541</b>", "<b>Yes</b> (is_isometric_to)", "≥ 4 (all 541)", "<b>541 / 541 (100%)</b>"],
        ["<b>Algebraic tangles</b> (15–21c diagrams*)", "<b>11</b>", "<b>Yes</b> (by construction)", "<b>{4: 11}</b>", "<b>11 / 11 (100%)</b>"],
        ["≤ 13c, Δg<sub>3</sub> = 0 (vol/Alex/rank/g<sub>3</sub> match)", "66", "No (candidate only)", "{4: 66}", "66 / 66 (100%)"],
        ["14c, Δg<sub>3</sub> = 0 (vol/Alex/rank/g<sub>3</sub> match)", "471", "No (candidate only)", "{4: 447, 6: 24}", "471 / 471 (100%)"],
        ["<b>Known genus-2 mutant</b> (14n<sub>22185</sub>/14n<sub>22589</sub> [2,3])", "<b>1</b>", "<b>Yes</b> (6-strand Flip<sub>1</sub>)", "<b>{2: 1}</b>", "<b>0 / 1 (mult. 2)</b>"],
    ]
    story.append(KeepTogether([
        Paragraph("1. Summary of (t+1)<sup>4</sup> Divisibility Tests", st["H1"]),
        Paragraph("<i>*Crossing counts for the 11 algebraic-tangle pairs are diagram crossings after basic simplification; "
                  "minimal crossing numbers may be smaller. Only algebraic tangles (sums and products of rational tangles) "
                  "were tested in that batch; non-isometric complements were verified for all 11 pairs.</i>", st["Body"]),
        make_table(t0, [6.2*cm, 1.5*cm, 3.3*cm, 3.0*cm, 3.9*cm]),
        Paragraph("Table 1: Strict separation between constructively verified 4-strand Conway mutants (rows 1–2), "
                  "unverified Δg<sub>3</sub>=0 candidate pairs (rows 3–4), and the known genus-2 mutant pair (row 5).", st["Caption"]),
    ]))

    t_prof = [
        ["Count (14c + ≤13c)", "Range A", "Exact D(t) Coefficient Vector (with internal 0s)", "(t+1)<sup>4</sup> | D(t)", "Notes"],
        ["159 (+32 ≤13c)", "[−4, 4]", "+2  +6  +4  −6  −12  −6  +4  +6  +2", "Yes", "Most common 14c profile"],
        ["116 (+12 ≤13c)", "[−4, 4]", "+2  +8  +8  −8  −20  −8  +8  +8  +2", "Yes", "50% (6/12) of ≤13c are Δg<sub>4</sub>&gt;0"],
        ["57 (+23 ≤13c)", "[−4, 4]", "<b>+2  +4  0  −4  −4  −4  0  +4  +2</b>", "Yes", "0% (0/23) of ≤13c are Δg<sub>4</sub>&gt;0"],
        ["54", "[−4, 4]", "+2  +10  +12  −10  −28  −10  +12  +10  +2", "Yes", "14c only"],
        ["25 (+14 ≤13c)", "[−3, 3]", "+4  +8  −4  −16  −4  +8  +4", "Yes", "Exact 2× Conway/KT"],
        ["22 (+25 ≤13c)", "[−3, 3]", "+2  +4  −2  −8  −2  +4  +2", "Yes", "Conway/KT, 11n<sub>45</sub>/11n<sub>39</sub>"],
        ["2", "[−3, 3]", "+6  +12  −6  −24  −6  +12  +6", "Yes", "Exact 3× Conway/KT"],
        ["<b>1</b>", "[−2, 2]", "<b>+2  0  −4  0  +2</b>", "<b>No</b>", "<b>14n<sub>22185</sub>/14n<sub>22589</sub> [2,3]</b>"],
    ]
    story.append(KeepTogether([
        Paragraph("2. Complete Catalogue of ΔHFK(A) Vectors (542 Verified Δg<sub>3</sub> &gt; 0 Pairs)", st["H1"]),
        make_table(t_prof, [2.7*cm, 1.4*cm, 6.2*cm, 1.9*cm, 5.7*cm]),
        Paragraph("Table 2: All 8 D(t) vectors observed across 436 verified 14c Δg<sub>3</sub>&gt;0 pairs (with ≤13c counts in parentheses). "
                  "Row 3 includes its two internal zeros at A = ±2. For 4 ≤13c Δg<sub>3</sub>=0, Δg<sub>4</sub>=+1 pairs with D(t)≠0 "
                  "(incl. 13n<sub>743</sub>/13n<sub>955</sub>), D(t) equals the Conway/KT row.", st["Caption"]),
    ]))

    t1 = [
        ["Category (≤ 13c, n = 106)", "Pairs", "True Δa<sub>0</sub> &lt; 0", "Mean Δa<sub>0</sub>", "True Δm<sub>0</sub> &lt; 0", "Mean Δm<sub>0</sub>", "Δ#gr &gt; 0"],
        ["Δg<sub>4</sub> &gt; 0 (all g<sub>4</sub>=1/0, τ=0/0)", "<b>19</b>", "19/19 (100%)", "−13.89", "<b>19/19 (100%)</b>", "<b>−9.47</b>", "19/19"],
        ["Δg<sub>4</sub> = 0 (same slice genus)", "87", "87/87 (100%)", "−10.07", "74/87 (85.1%)", "−4.82", "87/87"],
        ["Δg<sub>4</sub> &lt; 0 (counterexamples)", "<b>0</b>", "—", "—", "—", "—", "—"],
    ]
    story.append(KeepTogether([
        Paragraph("3. Slice-Genus Monotonicity &amp; Middle-Grading Summary (≤ 13c &amp; 14c)", st["H1"]),
        Paragraph("At ≤ 13c, Mann–Whitney U (Δg<sub>4</sub>&gt;0 vs. Δg<sub>4</sub>=0): true Δa<sub>0</sub>: U=503.5, p=0.00630 | "
                  "true Δm<sub>0</sub>: U=352.0, <b>p=8.169×10<sup>−5</sup></b>. Across all 4,516 ≤14c Δg<sub>3</sub>≥0 candidate pairs, "
                  "|τ| never differed (0 diffs). For the 5 unsolved 13c mutant families: 13n<sub>65</sub> (Δa<sub>0</sub>=−8, Δm<sub>0</sub>=−5), "
                  "13n<sub>3871/3872/3897</sub> (−12, −9), 13n<sub>3936</sub> (0, 0), 13n<sub>459</sub> (−4, −2), "
                  "13n<sub>863</sub> (−4, −2), and 13n<sub>3842</sub> (−12, −1).", st["Body"]),
        make_table(t1, [4.8*cm, 1.3*cm, 2.5*cm, 2.0*cm, 2.5*cm, 2.0*cm, 2.0*cm]),
        Paragraph("Table 3: Corrected ≤ 13c monotonicity and middle-grading summary (mutant_hfk_law_corrected.json).", st["Caption"]),
    ]))

    story.append(PageBreak())
    story.append(Paragraph("4. Conjecture, Resolution Breakdown &amp; Livingston Pretzel Check", st["H1"]))
    story.append(Paragraph(
        "<b>Conjecture ((t+1)<sup>4</sup> Divisibility):</b> For any two prime knots K<sub>1</sub>, K<sub>2</sub> related by "
        "4-strand Conway mutation with D(t) ≠ 0, we have <b>(t+1)<sup>4</sup> | D(t)</b> in Z[t]. By symmetry t ↔ t<sup>−1</sup>, "
        "this is equivalent to two vanishing identities: <b>Σ<sub>A</sub>(−1)<sup>A</sup> D<sub>A</sub> = 0</b> and "
        "<b>Σ<sub>A</sub>(−1)<sup>A</sup> A<sup>2</sup> D<sub>A</sub> = 0</b>. Whether this follows from Zibrowius's peculiar modules [1] "
        "remains an open question.<br/>"
        "<b>Constructive Resolution (542/542 Δg<sub>3</sub>&gt;0):</b> 439 1-step default R<sub>z</sub> (377 NEG, 62 POS), "
        "55 1-step backtrack POS, 5 1-step 3D turnovers R<sub>x</sub>/R<sub>y</sub> ([a,b,c,d]→[b,a,d,c]), 32 2-step chains, "
        "10 3-step chains, and 1 6-strand Ruberman Flip<sub>1</sub> (14n<sub>22589</sub>→14n<sub>22185</sub>; hyperbolic Σ<sub>2</sub> vol = 5.218362).<br/>"
        "<b>Livingston Pretzel Check:</b> All 12 distinct cyclic/reversal permutations of P(3,−3,7,5,−5) (incl. P(3,5,−3,−5,7)) "
        "are non-isometric yet share vol = 25.26596393, det = 225, and identical HFK (g<sub>3</sub>=2, τ=ν=ε=0, rank 609, "
        "a<sub>0</sub>=233, m<sub>0</sub>=209); distinguishing them requires Casson–Gordon / twisted Alexander invariants [4].",
        st["Body"]))

    story.append(Paragraph("5. References, Acknowledgments &amp; Reproducibility", st["H1"]))
    story.append(Paragraph("[1] C. Zibrowius, <i>On symmetries of peculiar modules; or, δ-graded link Floer homology is mutation invariant</i>, arXiv:1909.04267 (2019).", st["RefText"]))
    story.append(Paragraph("[2] N. M. Dunfield, S. Garoufalidis, A. Shumakovitch, and M. Thistlethwaite, <i>Behavior of knot invariants under genus 2 mutation</i>, arXiv:math/0607258 (2006).", st["RefText"]))
    story.append(Paragraph("[3] A. H. Moore and L. Starkston, <i>Genus two mutant knots with the same dimension in knot Floer and Khovanov homologies</i>, Algebr. Geom. Topol. 15 (2015), arXiv:1204.2524.", st["RefText"]))
    story.append(Paragraph("[4] C. Herald, P. Kirk, and C. Livingston, <i>Metabelian representations, twisted Alexander polynomials, knot slicing, and mutation</i>, Math. Z. 265 (2010).", st["RefText"]))
    story.append(Paragraph("<b>Acknowledgments:</b> We thank Prof. Charles Livingston (Indiana University) for insightful correspondence and pointing out P(3,−3,7,5,−5), &gt;13 crossings, and positive vs. negative mutation.", st["Body"]))
    story.append(Paragraph(
        "python v9_deep_structure/test_14c_hfk_templates.py<br/>"
        "python v9_deep_structure/verify_542_of_542_audit.py<br/>"
        "python v9_deep_structure/stress_test_t_plus_1_pow4.py<br/>"
        "python v9_deep_structure/stress_test_15_22c_tangles.py",
        st["CodeBox"]))

    doc.build(story, onFirstPage=add_page_number, onLaterPages=add_page_number)
    print(f"Built PDF: {OUT_PDF} ({OUT_PDF.stat().st_size} bytes)")


if __name__ == "__main__":
    build_pdf()
