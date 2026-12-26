"""Builds a peer-review-hardened, publication-style PDF research note (v3.1) for Zenodo:
KnotAI_Mutant_HFK_Note.pdf

Fixes from v3.0 -> v3.1:
  - Corrected 14c prime knot count: 27,436 non-alternating 14c knots (not 91,616;
    SnapPy HTLinkExteriors(knots=True) returns 27,436 knots + 64,180 links; 0 links in our 436 pairs).
    Total knots scanned: 12,965 + 27,436 = 40,401.
  - Restored the two omitted internal zeros in Table 2, row 3: +2 +4 0 -4 -4 -4 0 +4 +2.
  - Explicitly separated automatic algebraic consequences (even coeffs, D(1)=0, (t-1)^2, a0=0 mod 4)
    from the non-trivial empirical factor (t+1)^4 on 541/541 4-strand Conway mutants.
  - Added citations: Zibrowius (arXiv:1909.04267), Dunfield-Garoufalidis-Shumakovitch-Thistlethwaite
    (arXiv:math/0607258), Moore-Starkston (arXiv:1204.2524), and Herald-Kirk-Livingston (2010).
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
    canvas.drawCentredString(A4[0] / 2.0, 1.05 * cm, f"{doc.page}")
    canvas.restoreState()


def build_styles():
    styles = getSampleStyleSheet()
    styles.add(ParagraphStyle("PaperTitle", fontName="Times-Bold", fontSize=13.0, leading=18.2,
                              alignment=TA_CENTER, spaceAfter=4.5, textColor=colors.HexColor("#111111")))
    styles.add(ParagraphStyle("PaperAuthor", fontName="Times-Roman", fontSize=8.8, leading=11.8,
                              alignment=TA_CENTER, spaceAfter=1.5, textColor=colors.HexColor("#333333")))
    styles.add(ParagraphStyle("ErratumBox", fontName="Times-Roman", fontSize=7.9, leading=11.0,
                              alignment=TA_JUSTIFY, leftIndent=9, rightIndent=9, spaceBefore=3.5, spaceAfter=4.5,
                              backColor=colors.HexColor("#F5F7FA"), borderPadding=4.5))
    styles.add(ParagraphStyle("AbsHeading", fontName="Times-Bold", fontSize=9.2, leading=11.4,
                              alignment=TA_CENTER, spaceBefore=3.5, spaceAfter=1.8))
    styles.add(ParagraphStyle("AbsBody", fontName="Times-Roman", fontSize=8.4, leading=12.4,
                              alignment=TA_JUSTIFY, leftIndent=11, rightIndent=11, spaceAfter=3.5))
    styles.add(ParagraphStyle("H1", fontName="Times-Bold", fontSize=10.1, leading=13.2,
                              spaceBefore=7.5, spaceAfter=3.2, textColor=colors.HexColor("#111111")))
    styles.add(ParagraphStyle("Body", fontName="Times-Roman", fontSize=8.6, leading=12.4,
                              alignment=TA_JUSTIFY, spaceAfter=3.8))
    styles.add(ParagraphStyle("Caption", fontName="Times-Italic", fontSize=7.5, leading=9.5,
                              alignment=TA_CENTER, spaceBefore=1.8, spaceAfter=4.8, textColor=colors.HexColor("#444444")))
    styles.add(ParagraphStyle("RefText", fontName="Times-Roman", fontSize=7.8, leading=10.6,
                              leftIndent=12, firstLineIndent=-12, spaceAfter=2.0, alignment=TA_JUSTIFY))
    styles.add(ParagraphStyle("CodeBox", fontName="Courier", fontSize=7.5, leading=9.8,
                              leftIndent=10, spaceBefore=2, spaceAfter=3, textColor=colors.HexColor("#222222")))
    return styles


def make_table(data, col_widths):
    cs = ParagraphStyle("TC", fontName="Times-Roman", fontSize=7.2, leading=9.1, alignment=TA_CENTER)
    cl = ParagraphStyle("TL", fontName="Times-Roman", fontSize=7.2, leading=9.1)
    hs = ParagraphStyle("TH", fontName="Times-Bold", fontSize=7.2, leading=9.1, alignment=TA_CENTER)
    hl = ParagraphStyle("THL", fontName="Times-Bold", fontSize=7.2, leading=9.1)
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
        ("TOPPADDING", (0, 0), (-1, -1), 2.5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5),
        ("LEFTPADDING", (0, 0), (-1, -1), 2.4),
        ("RIGHTPADDING", (0, 0), (-1, -1), 2.4),
    ]))
    return t


def build_pdf():
    doc = SimpleDocTemplate(
        str(OUT_PDF), pagesize=A4,
        leftMargin=1.55 * cm, rightMargin=1.55 * cm,
        topMargin=1.4 * cm, bottomMargin=1.4 * cm,
        title="Empirical (t+1)^4 Divisibility of Delta-HFK Across 541 4-Strand Conway Mutants (<=14 Crossings) - v3.1",
        author="George Karatzias",
    )
    st = build_styles()
    story = []

    story.append(Paragraph(
        "Empirical (t+1)<sup>4</sup> Divisibility of ΔHFK(A) Across 541 4-Strand Conway Mutants "
        "vs. a Known Genus-2 Mutant Pair (≤ 14 Crossings) — v3.1",
        st["PaperTitle"]))
    story.append(Paragraph("<b>George Karatzias</b> — KnotAI Visuals (Independent Research Note, Version 3.1)", st["PaperAuthor"]))
    story.append(Paragraph("Data: database_knotinfo (2026.12.16), SnapPy 3.3.2, knot_floer_homology 1.2.3  |  December 2026", st["PaperAuthor"]))
    story.append(Paragraph("Concept DOI: 10.5281/zenodo.25653974 (v1: 25653975, v2: 25662723)  |  GitHub: gkaratzias/knotai-slice-genus-gap", st["PaperAuthor"]))
    story.append(Spacer(1, 2.5))
    story.append(HRFlowable(width="100%", thickness=0.6, color=colors.HexColor("#CCCCCC")))

    story.append(Paragraph(
        "<b>Errata &amp; Version History:</b> <b>v1 → v2</b> corrected an (m,a)→(a,m) tuple swap in "
        "<i>knot_floer_homology()[\"ranks\"]</i>. <b>v2 → v3</b> added constructive mutation verification for all 542/542 "
        "Δg<sub>3</sub>&gt;0 pairs. <b>v3 → v3.1</b> corrects two reporting errors: (1) SnapPy's "
        "<i>HTLinkExteriors(knots=True, crossings=14, alternating=False)</i> returns <b>91,616</b> manifolds = "
        "<b>27,436 knots</b> + 64,180 links (0 links entered our 436 pairs), so total prime knots scanned is "
        "<b>40,401</b> (12,965 + 27,436); (2) Table 2, row 3 now includes its two internal zeros at A = ±2 "
        "(<b>+2 +4 0 −4 −4 −4 0 +4 +2</b>). We also isolate the non-trivial <b>(t+1)<sup>4</sup></b> factor and add "
        "citations to Zibrowius (2019), Dunfield et al. (2006), and Moore–Starkston (2015).",
        st["ErratumBox"]))

    story.append(Paragraph("Abstract", st["AbsHeading"]))
    story.append(Paragraph(
        "Across <b>40,401 prime knots</b> (12,965 ≤ 13c knots in database_knotinfo 2026.12.16 plus 27,436 non-alternating 14c knots in "
        "SnapPy's HTLinkExteriors; 0 links in any pair), we examine all <b>542 verified mutant pairs with Δg<sub>3</sub> &gt; 0</b> "
        "(106 at ≤ 13c, 436 at 14c). Constructive planar mutation search with the full Klein-4 group verifies <b>542/542 (100.0%)</b> "
        "pairs via <i>Manifold.is_isometric_to()</i>: <b>541</b> are 4-strand Conway mutants (1-, 2-, or 3-step) and <b>1</b> "
        "(14n<sub>22185</sub> vs. 14n<sub>22589</sub>, a known genus-2 mutant pair from Dunfield et al., 2006) is a 6-strand Ruberman "
        "mutation. For any difference polynomial D(t) = ΔHFK(A), matching Alexander polynomials, matching total rank (our filter), "
        "and symmetry t ↔ t<sup>−1</sup> <i>automatically</i> force even coefficients, D(1) = 0, (t−1)<sup>2</sup> | D(t), and "
        "a<sub>0</sub> ≡ 0 (mod 4). The <b>non-trivial empirical observation</b> is that <b>(t+1)<sup>4</sup> | D(t)</b> in Z[t] "
        "holds for all <b>541/541 (100.00%)</b> 4-strand Conway mutants with Δg<sub>3</sub> &gt; 0, whereas the known genus-2 mutant "
        "14n<sub>22185</sub>/14n<sub>22589</sub> gives 2(t<sup>2</sup>−1)<sup>2</sup> (not divisible by (t+1)<sup>4</sup>). "
        "At ≤ 13c, g<sub>4</sub>(K<sub>1</sub>) ≥ g<sub>4</sub>(K<sub>2</sub>) holds in 106/106 pairs, and all 4/4 "
        "Δg<sub>3</sub> = 0, Δg<sub>4</sub> = +1 pairs with nonzero D(t) share the Conway/KT matrix 2(t<sup>2</sup>−1)<sup>2</sup>(t+1)<sup>2</sup>.",
        st["AbsBody"]))
    story.append(HRFlowable(width="100%", thickness=0.6, color=colors.HexColor("#CCCCCC")))

    t0 = [
        ["Constructive Mutation Class (≤ 14c, Δg<sub>3</sub> &gt; 0)", "Pairs", "Δa<sub>0</sub> &lt; 0", "Non-trivial: (t+1)<sup>4</sup> | D(t)"],
        ["<b>4-strand Conway mutants</b> (1-, 2-, or 3-step Klein-4)", "<b>541 / 541</b>", "541 / 541 (100%)", "<b>541 / 541 (100.00%)</b>"],
        ["<b>Known genus-2 mutant</b> (14n<sub>22185</sub> vs. 14n<sub>22589</sub>, [2,3])", "<b>1 / 1</b>", "1 / 1 (Δa<sub>0</sub> = −4)", "<b>0 / 1</b> (gives 2(t<sup>2</sup>−1)<sup>2</sup>)"],
        ["Unresolved pairs (<i>audit_542_of_542_VERIFIED.json</i>)", "<b>0 / 542</b>", "—", "—"],
    ]
    story.append(KeepTogether([
        Paragraph("1. Main Observation: Non-Trivial (t+1)<sup>4</sup> Divisibility &amp; 542/542 Resolution", st["H1"]),
        Paragraph("<b>What is automatic vs. non-trivial:</b> Identical Alexander polynomial implies every coefficient of "
                  "D(t) = Σ<sub>m</sub>(rk HFK(K<sub>1</sub>,A,m) − rk HFK(K<sub>2</sub>,A,m)) t<sup>A</sup> is even. "
                  "Identical total rank (enforced by our filter) gives D(1) = 0; combined with symmetry t ↔ t<sup>−1</sup>, "
                  "this automatically implies <b>(t−1)<sup>2</sup> | D(t)</b> and <b>a<sub>0</sub> ≡ 0 (mod 4)</b>. "
                  "In contrast, the factor <b>(t+1)<sup>4</sup></b> (so C(t) = (t−1)<sup>2</sup>(t+1)<sup>4</sup> = (t<sup>2</sup>−1)<sup>2</sup>(t+1)<sup>2</sup>) "
                  "is <i>not</i> forced by those conditions alone (as shown by 14n<sub>22185</sub>/14n<sub>22589</sub>, which gives 2(t<sup>2</sup>−1)<sup>2</sup>). "
                  "Note that Zibrowius [1] proved δ-graded link Floer homology is invariant under Conway mutation; "
                  "checking whether (t+1)<sup>4</sup> | D(t) follows from [1] remains open.", st["Body"]),
        make_table(t0, [7.9*cm, 2.1*cm, 2.9*cm, 4.9*cm]),
        Paragraph("Table 1: Constructive classification of all 542 Δg<sub>3</sub> &gt; 0 mutant pairs across 40,401 prime knots (≤ 14c).", st["Caption"]),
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
        Paragraph("2. Corrected Catalogue of All 8 ΔHFK(A) Vectors (≤ 14 Crossings)", st["H1"]),
        make_table(t_prof, [2.7*cm, 1.4*cm, 6.2*cm, 1.9*cm, 5.6*cm]),
        Paragraph("Table 2: Corrected vectors (row 3 internal zeros restored at A = ±2). For 4 Δg<sub>3</sub>=0, Δg<sub>4</sub>=+1 pairs at ≤13c with nonzero D(t) "
                  "(incl. 13n<sub>743</sub>/13n<sub>955</sub>), D(t) equals the Conway/KT row (+2 +4 −2 −8 −2 +4 +2).", st["Caption"]),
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
                  "true Δm<sub>0</sub>: U=352.0, <b>p=8.169×10<sup>−5</sup></b>. Across all 4,516 verified 14c pairs (4,080 Δg<sub>3</sub>=0, "
                  "436 Δg<sub>3</sub>&gt;0), |τ| never differed (0 diffs). Among the 436 Δg<sub>3</sub>&gt;0 pairs, mean Δa<sub>0</sub> = −15.13 "
                  "and Δm<sub>0</sub> &lt; 0 in 366/436 (83.9%, mean −7.84). For 5 unsolved 13c mutant families: 13n<sub>65</sub> "
                  "(Δa<sub>0</sub>=−8, Δm<sub>0</sub>=−5), 13n<sub>3871/3872/3897</sub> (−12, −9), 13n<sub>3936</sub> (0, 0), "
                  "13n<sub>459</sub> (−4, −2), 13n<sub>863</sub> (−4, −2), and 13n<sub>3842</sub> (−12, −1).", st["Body"]),
        make_table(t1, [4.8*cm, 1.3*cm, 2.5*cm, 2.0*cm, 2.5*cm, 2.0*cm, 2.0*cm]),
        Paragraph("Table 3: Corrected ≤ 13c monotonicity and middle-grading summary (mutant_hfk_law_corrected.json).", st["Caption"]),
    ]))

    story.append(Paragraph("4. Conjecture, Resolution Summary &amp; Livingston Pretzel Check", st["H1"]))
    story.append(Paragraph(
        "<b>Conjecture ((t+1)<sup>4</sup> Divisibility):</b> For any two prime knots K<sub>1</sub>, K<sub>2</sub> related by "
        "4-strand Conway mutation with ΔHFK(A) ≠ 0, the difference polynomial D(t) = Σ<sub>m</sub>(rk HFK(K<sub>1</sub>,A,m) − "
        "rk HFK(K<sub>2</sub>,A,m)) t<sup>A</sup> is divisible in Z[t] by <b>(t+1)<sup>4</sup></b> (and hence by (t−1)<sup>2</sup>(t+1)<sup>4</sup>).<br/>"
        "<b>Constructive Resolution (542/542):</b> 439 1-step default R<sub>z</sub> (377 NEGATIVE, 62 POSITIVE), "
        "55 1-step backtrack POSITIVE, 5 1-step 3D turnovers R<sub>x</sub>/R<sub>y</sub> ([a,b,c,d]→[b,a,d,c]), "
        "32 2-step chains, 10 3-step chains, and 1 6-strand Ruberman Flip<sub>1</sub> (14n<sub>22589</sub>→14n<sub>22185</sub>; "
        "hyperbolic Σ<sub>2</sub> vol = 5.218362).<br/>"
        "<b>Livingston Pretzel Check:</b> All 12 distinct cyclic/reversal permutations of P(3,−3,7,5,−5) (incl. P(3,5,−3,−5,7)) "
        "are non-isometric yet share vol = 25.26596393, det = 225, and identical HFK (g<sub>3</sub>=2, τ=ν=ε=0, rank 609, "
        "a<sub>0</sub>=233, m<sub>0</sub>=209); distinguishing them requires Casson–Gordon / twisted Alexander invariants [4].",
        st["Body"]))

    story.append(Paragraph("5. References, Acknowledgments &amp; Reproducibility", st["H1"]))
    story.append(Paragraph("[1] C. Zibrowius, <i>On symmetries of peculiar modules; or, δ-graded link Floer homology is mutation invariant</i>, arXiv:1909.04267 (2019).", st["RefText"]))
    story.append(Paragraph("[2] N. M. Dunfield, S. Garoufalidis, A. Shumakovitch, and M. Thistlethwaite, <i>Behavior of knot invariants under genus 2 mutation</i>, arXiv:math/0607258 (2006).", st["RefText"]))
    story.append(Paragraph("[3] A. H. Moore and L. Starkston, <i>Genus two mutant knots with the same dimension in knot Floer and Khovanov homologies</i>, Algebr. Geom. Topol. 15 (2015), arXiv:1204.2524.", st["RefText"]))
    story.append(Paragraph("[4] C. Herald, P. Kirk, and C. Livingston, <i>Metabelian representations, twisted Alexander polynomials, knot slicing, and mutation</i>, Math. Z. 265 (2010).", st["RefText"]))
    story.append(Paragraph("<b>Acknowledgments:</b> We thank Prof. Charles Livingston (Indiana University) for insightful correspondence and pointing out P(3,−3,7,5,−5), >13 crossings, and positive vs. negative mutation.", st["Body"]))
    story.append(Paragraph(
        "python v7_open_problems/test_mutant_hfk_law.py &nbsp;|&nbsp; python v8_livingston_hunt/hunt_14c_verified_mutants.py<br/>"
        "python v9_deep_structure/test_14c_hfk_templates.py &nbsp;|&nbsp; python v9_deep_structure/verify_542_of_542_audit.py",
        st["CodeBox"]))

    doc.build(story, onFirstPage=add_page_number, onLaterPages=add_page_number)
    print(f"Built PDF: {OUT_PDF} ({OUT_PDF.stat().st_size} bytes)")


if __name__ == "__main__":
    build_pdf()
