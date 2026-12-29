"""Build publication-grade PDF preprint for Version 4.0 (Dec 28, 2026):
paper_mutation_divisibility/KnotAI_Mutant_HFK_Preprint_v4.pdf
"""
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY, TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import cm
from reportlab.platypus import (
    HRFlowable,
    PageBreak,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)

BASE = Path(__file__).resolve().parent
OUT_PDF = BASE / "KnotAI_Mutant_HFK_Preprint_v4.pdf"


def add_page_number(canvas, doc):
    canvas.saveState()
    canvas.setFont("Times-Roman", 9)
    canvas.setFillColor(colors.HexColor("#555555"))
    canvas.drawCentredString(A4[0] / 2.0, 1.05 * cm, f"{doc.page}")
    if doc.page > 1:
        canvas.setFont("Times-Italic", 7.8)
        canvas.drawString(2.0 * cm, A4[1] - 1.15 * cm,
                          "Karatzias — (t+1)^4-Divisibility of Mutant HFK Differences (Preprint v4.1)")
        canvas.drawRightString(A4[0] - 2.0 * cm, A4[1] - 1.15 * cm, "Dec 29, 2026")
    canvas.restoreState()


def build_styles():
    s = getSampleStyleSheet()
    s.add(ParagraphStyle("TitleMain", fontName="Times-Bold", fontSize=14.2, leading=18.2,
                         alignment=TA_CENTER, spaceAfter=5, textColor=colors.HexColor("#111111")))
    s.add(ParagraphStyle("Authors", fontName="Times-Roman", fontSize=9.4, leading=12.8,
                         alignment=TA_CENTER, spaceAfter=2, textColor=colors.HexColor("#222222")))
    s.add(ParagraphStyle("Meta", fontName="Times-Italic", fontSize=8.3, leading=11.2,
                         alignment=TA_CENTER, spaceAfter=6, textColor=colors.HexColor("#444444")))
    s.add(ParagraphStyle("AbsTitle", fontName="Times-Bold", fontSize=9.6, leading=12,
                         alignment=TA_CENTER, spaceBefore=4, spaceAfter=2))
    s.add(ParagraphStyle("AbsBody", fontName="Times-Roman", fontSize=8.7, leading=12.2,
                         alignment=TA_JUSTIFY, leftIndent=14, rightIndent=14, spaceAfter=6))
    s.add(ParagraphStyle("H1", fontName="Times-Bold", fontSize=10.8, leading=13.5,
                         spaceBefore=7, spaceAfter=3, textColor=colors.HexColor("#111111")))
    s.add(ParagraphStyle("H2", fontName="Times-Bold", fontSize=9.6, leading=12.4,
                         spaceBefore=7, spaceAfter=2.5, textColor=colors.HexColor("#222222")))
    s.add(ParagraphStyle("Body", fontName="Times-Roman", fontSize=8.85, leading=11.9,
                         alignment=TA_JUSTIFY, spaceAfter=3.6))
    s.add(ParagraphStyle("BulletItem", fontName="Times-Roman", fontSize=8.85, leading=12.2,
                         alignment=TA_JUSTIFY, leftIndent=14, bulletIndent=5, spaceAfter=2.6))
    s.add(ParagraphStyle("Formula", fontName="Times-Roman", fontSize=9.1, leading=12.8,
                         alignment=TA_CENTER, spaceBefore=3, spaceAfter=4,
                         textColor=colors.HexColor("#111111")))
    s.add(ParagraphStyle("StatusBox", fontName="Times-Roman", fontSize=8.3, leading=11.4,
                         alignment=TA_JUSTIFY, leftIndent=8, rightIndent=8,
                         spaceBefore=4, spaceAfter=6,
                         backColor=colors.HexColor("#F3F6FA"), borderPadding=6))
    s.add(ParagraphStyle("TblHead", fontName="Times-Bold", fontSize=7.9, leading=10.0,
                         alignment=TA_LEFT, textColor=colors.white))
    s.add(ParagraphStyle("TblCell", fontName="Times-Roman", fontSize=7.7, leading=9.8,
                         alignment=TA_LEFT, textColor=colors.HexColor("#1A1A1A")))
    s.add(ParagraphStyle("Ref", fontName="Times-Roman", fontSize=8.2, leading=11.0,
                         alignment=TA_JUSTIFY, leftIndent=12, firstLineIndent=-12, spaceAfter=2.5))
    return s


def make_table(rows, col_widths, st):
    data = [[Paragraph(c, st["TblHead"]) for c in rows[0]]]
    for r in rows[1:]:
        data.append([Paragraph(c, st["TblCell"]) for c in r])
    t = Table(data, colWidths=col_widths, repeatRows=1)
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1F2937")),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#F8FAFC")]),
        ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#CBD5E1")),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("TOPPADDING", (0, 0), (-1, -1), 2.5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5),
        ("LEFTPADDING", (0, 0), (-1, -1), 4.5),
        ("RIGHTPADDING", (0, 0), (-1, -1), 4.5),
    ]))
    return t


def build_pdf():
    doc = SimpleDocTemplate(
        str(OUT_PDF),
        pagesize=A4,
        leftMargin=2.0 * cm,
        rightMargin=2.0 * cm,
        topMargin=1.65 * cm,
        bottomMargin=1.55 * cm,
        title="On (t+1)^4-Divisibility of Alexander-Collapsed Knot Floer Differences under Conway Mutation (v4.0)",
        author="George Karatzias",
    )
    st = build_styles()
    story = []

    story.append(Paragraph(
        "On (<i>t</i> + 1)<sup>4</sup>-Divisibility of Alexander-Collapsed Knot Floer Differences<br/>"
        "under Conway Mutation: Proven Reductions, Cross-Slope<br/>"
        "Grading Calibration, and Computational Evidence",
        st["TitleMain"],
    ))
    story.append(Paragraph(
        "<b>George Karatzias</b> &mdash; KnotAI Visuals, Katerini, Greece &nbsp;|&nbsp; "
        "georgekaragr@gmail.com",
        st["Authors"],
    ))
    story.append(Paragraph(
        "Preprint Version 4.1 &bull; December 29, 2026 &bull; "
        "Concept DOI: 10.5281/zenodo.25653974 (supersedes v4.0: 10.5281/zenodo.25730365)<br/>"
        "Repository: github.com/gkaratzias/knotai-slice-genus-gap (data commit cf21763)",
        st["Meta"],
    ))
    story.append(HRFlowable(width="100%", thickness=0.7, color=colors.HexColor("#94A3B8"), spaceAfter=6))

    story.append(Paragraph("Abstract", st["AbsTitle"]))
    story.append(Paragraph(
        "Let <i>K</i><sub>1</sub>, <i>K</i><sub>2</sub> &sub; <i>S</i><sup>3</sup> be a pair of Conway mutant "
        "knots with Alexander-collapsed knot Floer homology difference "
        "<i>D</i>(<i>t</i>) = &Sigma;<sub>&delta;</sub> <i>D</i><sub>&delta;</sub>(<i>t</i>) &isin; <b>Z</b>[<i>t</i><sup>&plusmn;1</sup>], "
        "where <i>D</i><sub>&delta;</sub>(<i>t</i>) = <i>P</i><sub>&delta;</sub>(HFK-hat(<i>K</i><sub>1</sub>)) &minus; "
        "<i>P</i><sub>&delta;</sub>(HFK-hat(<i>K</i><sub>2</sub>)). While &delta;-graded knot Floer homology is "
        "mutation invariant (Zibrowius, <i>J. Eur. Math. Soc.</i> 25 (2023), 2949&ndash;3006), the bigraded difference "
        "<i>D</i>(<i>t</i>) is frequently nonzero. Across all verified mutant cohorts tested here&mdash;including "
        "non-algebraic tangles such as Zibrowius&rsquo;s <i>T</i><sub>CKMC</sub>, "
        "<i>T</i><sub>16n197566</sub> | <i>T</i><sub>b</sub>, and high-rank pairings up to closure rank 453&mdash;"
        "we observe (<i>t</i> + 1)<sup>4</sup> | <i>D</i><sub>&delta;</sub>(<i>t</i>) on every mirror-aligned "
        "&delta;-slice whenever <i>D</i> &ne; 0, with zero counterexamples found. For single mutations, "
        "<i>Q</i>(<i>t</i>) = <i>D</i>(<i>t</i>)/((<i>t</i>&minus;1)<sup>2</sup>(<i>t</i>+1)<sup>4</sup>) has fixed sign "
        "in all tested examples (whereas fixed sign fails for composite two-mutation knots). This version upgrades "
        "v3.2 by strictly separating <b>PROVEN</b> theorems, primary-source arXiv audits, <b>REFUTED</b> intermediate "
        "claims, reproducible <b>VERIFIED</b> cohorts, and the exact remaining <b>OPEN</b> gaps.",
        st["AbsBody"],
    ))

    story.append(Paragraph(
        "<b>Epistemic Notice:</b> The full conjecture remains <b>OPEN</b>. Every theorem, proposition, "
        "refutation, and computational table in this preprint is audited against runnable scripts and "
        "primary LaTeX sources in <i>gkaratzias/knotai-slice-genus-gap</i> (data commit cf21763). "
        "Not all formal arguments have been independently checked by a human expert.",
        st["StatusBox"],
    ))

    # Section 1
    story.append(Paragraph("1. Introduction and Main Conjecture", st["H1"]))
    story.append(Paragraph(
        "Conway mutation preserves the Alexander polynomial &Delta;<sub><i>K</i></sub>(<i>t</i>), "
        "the Jones polynomial <i>J</i><sub><i>K</i></sub>(<i>q</i>), the signature &sigma;(<i>K</i>), and "
        "by Zibrowius [Zib23, Thm. 0.11] the &delta;-graded knot Floer homology HFK-hat<sup>&delta;</sup>(<i>K</i>). "
        "However, bigraded HFK-hat(<i>K</i>) can distinguish mutants.",
        st["Body"],
    ))
    story.append(Paragraph(
        "<b>Conjecture 1.1 (Slice-wise (<i>t</i>+1)<sup>4</sup>-divisibility &mdash; OPEN).</b> "
        "For every pair of Conway mutant knots (<i>K</i><sub>1</sub>, <i>K</i><sub>2</sub>) in <i>S</i><sup>3</sup> "
        "with mirror-aligned &delta;-gradings, (<i>t</i> + 1)<sup>4</sup> | <i>D</i><sub>&delta;</sub>(<i>t</i>) "
        "in <b>Z</b>[<i>t</i><sup>&plusmn;1</sup>] on every &delta;-slice. Whenever <i>D</i>(<i>t</i>) &ne; 0, "
        "the factor (<i>t</i>&minus;1)<sup>2</sup> on each &delta;-slice follows from &delta;-graded mutation invariance "
        "[Zib23, Thm. 0.11] (giving <i>D</i><sub>&delta;</sub>(1) = 0) together with palindromic symmetry "
        "<i>D</i><sub>&delta;</sub>(<i>t</i>) = <i>D</i><sub>&delta;</sub>(<i>t</i><sup>&minus;1</sup>) of each slice.",
        st["Body"],
    ))
    story.append(Paragraph(
        "<b>Remark 1.2 (Fixed-sign quotient <i>Q</i>(<i>t</i>)).</b> "
        "Let <i>Q</i>(<i>t</i>) = <i>D</i>(<i>t</i>)/((<i>t</i>&minus;1)<sup>2</sup>(<i>t</i>+1)<sup>4</sup>). "
        "For composite knots formed by <i>two</i> mutations, fixed sign is <b>REFUTED</b> by an explicit 27-crossing "
        "pair yielding <i>Q</i> = [2, 4, 2, &minus;4, &minus;4, &minus;4, 2, 4, 2] (<i>case3b_round2</i>). "
        "For a <i>single</i> mutation, fixed sign holds across all tested examples and remains <b>OPEN</b>.",
        st["Body"],
    ))

    # Section 2
    story.append(Paragraph("2. Primary-Source Literature Audit", st["H1"]))
    story.append(Paragraph(
        "&bull; <b>Zibrowius [Zib23] (arXiv:1909.04267v2):</b> Verified verbatim theorem numbers: Thm. 0.2 (MCG action), "
        "0.5 (linearity / rational&ndash;irrational curves), 0.6 (stabilization), 0.9/6.1 (bigraded conjugation symmetry "
        "at slope 0/1), 1.6 (<i>thm:PecMod</i>), and 1.13 (<i>thm:GlueingTheorem:HFT</i>, citing [Zib20, Thm. 5.9]). "
        "Immediately after Thm. 0.9 (<i>Intro.tex:160</i>), Zibrowius states that extending bigraded conjugation symmetry "
        "to arbitrary slopes is beyond the scope of the paper because it requires a better understanding of the Alexander "
        "grading on curves of arbitrary slope.",
        st["BulletItem"],
    ))
    story.append(Paragraph(
        "&bull; <b>Zibrowius [Zib20] (arXiv:1712.05050v3, [PQMod]):</b> Theorem 5.9 proves <i>relative</i> grading "
        "additivity <i>A</i><sub><i>r</i>(<i>T</i>1)</sub> + <i>A</i><sub><i>P</i></sub> + <i>A</i><sub><i>T</i>2</sub> "
        "with no <i>p/q</i>-dependent term, but explicitly notes (<i>Remark rmk:RelativeGradings, CFTd.tex:420&ndash;422</i>) "
        "that all gradings on CFT<sup>&part;</sup>, CFT<sup>&minus;</sup>, and glued CFL are regarded as relative only.",
        st["BulletItem"],
    ))
    story.append(Paragraph(
        "&bull; <b>Broader audit (<i>c0_lit_audit</i>):</b> No theorem promoting relative to absolute Alexander gradings "
        "for CFT<sup>&part;</sup>(<i>T</i>)/HFT(<i>T</i>) across arbitrary slopes <i>p/q</i> was found in Zibrowius&rsquo;s "
        "arXiv listing (through June 2026), KWZ (1910.14584v2, 2105.06308v3), LMZ (2006.03521v2), 2212.08501v2, or HRW "
        "(1604.03466). Ozsv&aacute;th&ndash;Szab&oacute; [OS08] proves absolute symmetry for closed links only, and "
        "Petkova&ndash;V&eacute;rtesi [PV16] gives absolute additive (<i>M, A</i>) gradings for horizontal-slice CT<sup>&minus;</sup>.",
        st["BulletItem"],
    ))

    # Section 3
    story.append(Paragraph("3. Proven Structural Theorems and Conditional Reductions", st["H1"]))

    story.append(Paragraph("3.1 Single-<i>d</i><sub>2</sub> Vanishing and Beatty/Euler Closed Forms (PROVEN)", st["H2"]))
    story.append(Paragraph(
        "<b>Theorem 3.1 (<i>proof_attack_final4/sub1_single_d2_vanishing</i>).</b> "
        "Over <b>F</b><sub>2</sub> with balanced weighting <i>w</i><sub><i>H</i></sub> = (1,&minus;1,&minus;1,1), "
        "standard curve <i>b</i><sub>1</sub> = <i>i</i><sub>1</sub>(0/1; 2, 3), and rational curve <i>r</i>(<i>p/q</i>) "
        "normalized by <i>d</i><sub>2</sub>(<i>b</i>) = <i>d</i><sub>2</sub>(<i>d</i>) = 0 and "
        "<i>d</i><sub>2</sub>(<i>a</i>) = <i>d</i><sub>2</sub>(<i>c</i>) = sgn(<i>p</i>), for every coprime pair "
        "(<i>p, q</i>) with <i>p</i> odd and <i>q</i> &ge; 0 (including <i>p</i> &lt; 0 and 1/0):",
        st["Body"],
    ))
    story.append(Paragraph(
        "<i>H</i><sub><i>k</i></sub>(Mor(<i>r</i>(<i>p/q</i>), <i>b</i><sub>1</sub>)) = 0 &nbsp;for all <i>k</i> &ne; 2, "
        "&nbsp;&nbsp;&nbsp; HF(<i>r</i>(<i>p/q</i>), <i>b</i><sub>1</sub>) = <i>V</i><sub><i>t</i></sub><sup>2</sup> "
        "<i>D</i><sub><i>p/q</i></sub>(<i>u</i>), &nbsp;&nbsp; HF(<i>r</i>(<i>p/q</i>), <i>d</i><sub>1</sub>) = "
        "<i>V</i><sub><i>t</i></sub><sup>2</sup> <i>B</i><sub><i>p/q</i></sub>(<i>u</i>).",
        st["Formula"],
    ))
    story.append(Paragraph(
        "The proof uses four elementary steps: (1) parity and non-negative word-length support; "
        "(2) <i>U</i> = <i>p</i><sub>4</sub> + <i>q</i><sub>4</sub> periodicity giving a bijection "
        "<i>C</i><sub><i>k</i></sub> &cong; <i>C</i><sub><i>k</i>+4</sub> of dimension 12(|<i>p</i>| + <i>q</i>) for "
        "<i>k</i> &ge; 4, forcing <i>H</i><sub><i>k</i></sub> = 0 for <i>k</i> &ge; 6; (3) a 7-step triangular pivot "
        "argument proving <i>H</i><sub>0</sub> = 0 (verified 86/86 slopes); and (4) an Euler/rank squeeze giving "
        "<i>H</i><sub>4</sub> = 0. Together with the proven <i>b</i>-palindrome, "
        "<i>C</i><sub>&minus;</sub> = <i>C</i><sub>+</sub> + 2, exact Piece 1 / Piece 2 split, and Beatty step identity "
        "(verified 249/249, all EXIT = 0), this closes both the &chi;<sub><i>n</i></sub>(<i>u</i>) cone and the "
        "<i>B</i><sub><i>t</i><sub><i>s</i></sub>/<i>r</i><sub><i>s</i></sub></sub>(<i>u</i>) closed form unconditionally.",
        st["Body"],
    ))

    story.append(Paragraph("3.2 Exact &Gamma;<sub>0</sub>(2)-Equivariant Rank and Half-Width Laws (PROVEN (1),(3); VERIFIED (2))", st["H2"]))
    story.append(Paragraph(
        "<b>Theorem 3.2 (<i>proof_attack_final6/h3b_halfwidth_proof</i>).</b> "
        "Under <i>w</i><sub><i>H</i></sub> (stabilizer &Gamma;<sub>0</sub>(2)), let hw<sub><i>r</i></sub>(<i>p/q</i>) = "
        "&frac12;(max <i>a</i><sub><i>H</i></sub>(<i>r</i>(<i>p/q</i>)) &minus; min <i>a</i><sub><i>H</i></sub>(<i>r</i>(<i>p/q</i>))). "
        "For coprime <i>p/q</i> &ne; <i>s</i> with <i>v</i><sub><i>p/q</i></sub> &ne; <i>v</i><sub><i>w</i></sub>: "
        "(1) <b>(PROVEN)</b> for any <i>r</i><sub><i>X</i></sub>(<i>s</i>) (<i>v</i><sub><i>s</i></sub> &ne; <i>v</i><sub><i>w</i></sub>, "
        "any <i>X</i> &isin; GL<sub><i>m</i></sub>(<b>F</b><sub>2</sub>)), rk = 2<i>m</i>|<i>pq</i><sub><i>s</i></sub> &minus; <i>qp</i><sub><i>s</i></sub>| "
        "and hw = hw<sub><i>r</i></sub>(<i>g</i>(<i>p/q</i>)) independent of Jordan structure; "
        "(2) <b>(VERIFIED, not proven for all <i>n</i>)</b> for irrational pairs <i>i</i><sub><i>n</i></sub>(<i>s; P</i>) &oplus; <i>i</i><sub><i>n</i></sub>(<i>s; Q</i>) "
        "with <i>v</i><sub><i>s</i></sub> &ne; <i>v</i><sub><i>w</i></sub>, rk = 8<i>n</i>|det| (proven) and "
        "2<i>n</i>(<i>u</i>+<i>u</i><sup>&minus;1</sup>)HF(<i>r</i>(<i>p/q</i>),<i>r</i>(<i>s</i>)) (giving hw = "
        "hw<sub><i>r</i></sub>(<i>g</i>(<i>p/q</i>)) + 1) is verified computationally at 110/110 for <i>n</i> &isin; {1,2,3,4}; "
        "a formal cocycle proof for arbitrary <i>n</i> remains open (Section 6, item 2); "
        "(3) <b>(PROVEN)</b> for <i>v</i><sub><i>s</i></sub> = <i>v</i><sub><i>w</i></sub>, rk = 8<i>n</i>|det| and hw = "
        "hw<sub><i>r</i></sub>(<i>g</i>(<i>p/q</i>)) + 2<i>n</i>. Verified across 530/530 exact checks (EXIT = 0).",
        st["Body"],
    ))

    story.append(Paragraph("3.3 <i>n</i>-by-<i>n</i> Parity Theorem &amp; Orthogonal 3-Weighting Basis (PROVEN)", st["H2"]))
    story.append(Paragraph(
        "&bull; <b>Theorem 3.3 (<i>exclude_odd_ab</i>):</b> For a <i>V</i>-tangle in <i>w</i><sub><i>H</i></sub>, "
        "setting <i>P</i><sub><i>n</i></sub> = <i>f</i><sub><i>s,n</i></sub> &minus; <i>f</i><sub>bar</sub><sub><i>s,n</i></sub> and "
        "<i>c</i><sub><i>n</i></sub> = [<i>P</i><sub><i>n</i></sub>/(<i>t</i>&minus;<i>t</i><sup>&minus;1</sup>)]|<sub><i>t</i>=&minus;1</sub>, "
        "&Sigma; &chi;<sub><i>n</i></sub> <i>P</i><sub><i>n</i></sub> = 0 forces &Sigma;<sub><i>n</i> odd</sub> <i>c</i><sub><i>n</i></sub> "
        "&equiv; 0 (mod 2), hence &Sigma;<sub>all <i>n</i></sub> <i>c</i><sub><i>n</i></sub> &equiv; "
        "&Sigma;<sub><i>n</i> even</sub> <i>c</i><sub><i>n</i></sub> (mod 2). Only an even-index curve (e.g. <i>i</i><sub>2</sub> "
        "cancelling <i>i</i><sub>1</sub>) can algebraically produce multiplicity 2 at <i>t</i> = &minus;1.",
        st["BulletItem"],
    ))
    story.append(Paragraph(
        "&bull; <b>Theorem 3.4 (<i>three_weightings_and_2comp</i>):</b> The weightings "
        "{<i>w</i><sub><i>H</i></sub>, <i>w</i><sub><i>V</i></sub>, <i>w</i><sub><i>D</i></sub>} form an orthogonal basis "
        "of <i>W</i><sub>bal</sub> = {<i>a</i> &isin; <b>Z</b><sup>4</sup> : &Sigma; <i>a</i><sub><i>i</i></sub> = 0} "
        "with <i>w</i><sub><i>i</i></sub> &middot; <i>w</i><sub><i>j</i></sub> = 4&delta;<sub><i>ij</i></sub>. For any tangle "
        "<i>T</i> of matching class <i>C</i><sub><i>T</i></sub> without closed components, the two knot-closure weightings "
        "<i>w</i><sub>1</sub>, <i>w</i><sub>2</sub> span the physical lattice <i>w</i><sub><i>CT</i></sub><sup>&perp;</sup> "
        "and independently determine a unique 2-variable shift <i>a</i><sub>0</sub> = "
        "(<i>a</i><sub>0</sub><sup>(<i>w</i>1)</sup>/4)<i>w</i><sub>1</sub> + (<i>a</i><sub>0</sub><sup>(<i>w</i>2)</sup>/4)<i>w</i><sub>2</sub>.",
        st["BulletItem"],
    ))

    story.append(Paragraph("3.4 Cross-Slope Calibration &amp; Per-Slope Symmetry Reduction (Conditional)", st["H2"]))
    story.append(Paragraph(
        "&bull; <b>Proposition 3.5 (<i>missing_lemma_a</i> &mdash; OPEN / conditional on Lemma A.1):</b> "
        "Assuming Lemma A.1, pulling back Zibrowius&rsquo;s Thm. 0.9/6.1 lift "
        "along &phi; &isin; SL<sub>2</sub>(<b>Z</b>) (sending <i>s</i> &rarr; 0/1, Thm. 0.2) and applying the single-variable "
        "collapse &Phi;<sub><i>w</i></sub> yields per-slope univariate symmetry (in Case 2, "
        "<i>t</i><sub><i>b</i></sub>+<i>t</i><sub><i>b</i></sub><sup>&minus;1</sup> cancels identically with "
        "<i>t</i><sub><i>d</i></sub>+<i>t</i><sub><i>d</i></sub><sup>&minus;1</sup>). Verified 144/144 exact Mor pairings "
        "(<i>01_check_mcg_pullback.py</i>, EXIT = 0).",
        st["BulletItem"],
    ))
    story.append(Paragraph(
        "&bull; <b>Theorem 3.6 (<i>c0_direct_proof</i>, conditional on H1&ndash;H3):</b> From relative gluing additivity "
        "(H1, [Zib20, Thm. 5.9]), closed-link conjugation symmetry (H2, [OS08]), and per-slope symmetry with linear rank "
        "and true &Gamma;<sub>0</sub>(2) half-width hw<sub><i>r</i></sub>(<i>g</i><sub><i>s</i></sub>(<i>p/q</i>)) (H3), "
        "connectedness of [0, &pi;) and the derivative jump at each &theta;<sub><i>s</i></sub> force "
        "<i>a</i><sub><i>s</i></sub> = <i>a</i><sub>0</sub> for all <i>s</i>, hence <i>c</i><sub>0</sub>(<i>p/q</i>) = &minus;<i>a</i><sub>0</sub> "
        "is strictly independent of <i>p/q</i>.",
        st["BulletItem"],
    ))

    # Section 4
    story.append(Paragraph("4. Refuted Intermediate Claims", st["H1"]))
    for txt in [
        "<b>1. Naive linear half-width formulas (<i>h3b_halfwidth_proof</i>):</b> "
        "The infinite family <i>r</i>(<i>p</i>/(<i>p</i>&plusmn;1)) vs. <i>r</i>(1/0) has det = <i>p</i>&plusmn;1 &rarr; &infin; "
        "yet exact polynomial (<i>q</i>/2)(<i>u</i><sup>&minus;2</sup> + 2 + <i>u</i><sup>2</sup>) and constant hw = 2. "
        "The H3 hypothesis of Theorem 3.6 must use hw<sub><i>r</i></sub>(<i>g</i><sub><i>s</i></sub>(<i>p/q</i>)).",
        "<b>2. Fixed-sign <i>Q</i>(<i>t</i>) for composite two-mutation knots (<i>case3b_round2</i>):</b> "
        "Explicit 27-crossing pair with <i>Q</i> = [2, 4, 2, &minus;4, &minus;4, &minus;4, 2, 4, 2].",
        "<b>3. Individual symmetry <i>f</i><sub><i>s,n</i></sub> = <i>f</i><sub>bar</sub><sub><i>s,n</i></sub> (<i>proof_attack_final/track_c</i>):</b> "
        "Refuted already by the pretzel tangle <i>P</i>(2, &minus;3).",
        "<b>4. Excluding odd (<i>a, b</i>) via <i>A</i><sub><i>w</i></sub> parity, &Delta;(1), det(&minus;1), or knot integrality "
        "(<i>lemma4, exclude_odd_ab</i>):</b> Explicit abstract modules <i>M</i><sub>odd,<i>V</i></sub> and <i>M</i><sub>odd,<i>D</i></sub> "
        "satisfy all tested algebraic and classical 1-component invariants while producing multiplicity 2 at <i>t</i> = &minus;1.",
    ]:
        story.append(Paragraph(f"&bull; {txt}", st["BulletItem"]))

    # Section 5
    story.append(Paragraph("5. Computational Evidence (Reported Separately, Not Summed)", st["H1"]))
    rows = [
        ["Cohort", "Type", "Pairs / Hits", "Slices (4 / 6 / <4)", "Status"],
        ["&le;14c Conway (mirror-aligned)", "algebraic/mixed", "541", "826 / 256 / 0", "Q fixed sign"],
        ["14c &Delta;g<sub>3</sub> = 0", "Conway mutants", "471", "894 / 48 / 0", "Q fixed sign"],
        ["<i>case3b_hunt</i> (re-verified)", "incl. D&ndash;H, D&ndash;V", "760", "1,484 / 84 / 0", "Q fixed sign"],
        ["Zibrowius kht++ (<i>T</i><sub>CKMC</sub>, <i>T</i><sub>16n197566</sub>|<i>T</i><sub>b</sub>)", "non-algebraic", "12", "all &isin; {4,6}, 0", "Q fixed sign"],
        ["Cap-trivial (4 doubled knots)", "1-1 doubled", "84", "all D = 0", "consistent"],
        ["Pure 3b (V &times; D, parallel H only)", "general", "3,342", "all D = 0", "consistent"],
        ["Pure-H non-rational probes", "incl. <i>P</i>(2,&minus;3)", "488 (442 pure-H)", "414 / 28 / 0", "Q fixed sign"],
        ["<i>v</i><sub><i>s</i></sub>=<i>v</i><sub><i>w</i></sub> (lemma4 + sub3, &le;30c, rk&le;453)", "non-algebraic", "22", "62 / 20 / 0", "Q fixed sign"],
        ["<i>generic_tangles</i>: T<sub>CKMC</sub> (786 pairs, 8 hits)", "non-algebraic", "3 distinct", "all = 4, 0", "8/8 non-isom., Q fixed"],
        ["<i>generic_tangles</i>: cap-trivial (35,067, 14 hits)", "heuristic", "7 distinct", "all = 4, 0", "12/14 non-isom., Q fixed"],
        ["<i>generic_tangles</i>: targeted T<sub>CKMC</sub> (1,545, 34 hits)", "non-algebraic", "14 distinct", "all = 4, 0", "34/34 non-isom., Q fixed"],
    ]
    story.append(make_table(rows, [5.9*cm, 2.2*cm, 2.2*cm, 2.7*cm, 4.0*cm], st))
    story.append(Spacer(1, 5))
    story.append(Paragraph(
        "The three <i>generic_tangles</i> searches are not deduplicated against each other; the 2 undecided cap-trivial "
        "isometry checks still satisfy <i>D</i> &ne; 0 and are therefore distinct knots. "
        "Additional exact checks: 102/102 real 1-component knot closures symmetric with fm = 0 (SnapPy); "
        "52/52 real 2-component link closures with antisymmetric 1-variable Seifert &Delta;<sub><i>L</i></sub>(<i>t</i>) "
        "(sign = &minus;1) and Torres-symmetric 2-variable Fox-calculus &Delta;<sub><i>L</i></sub>(<i>t</i><sub>1</sub>, <i>t</i><sub>2</sub>) "
        "(<i>three_weightings_and_2comp</i>; Euler-characteristic check only, not full HFL-hat).",
        st["Body"],
    ))

    # Section 6
    story.append(PageBreak())
    story.append(Paragraph("6. Open Gaps and 3D &rarr; 4D Outlook", st["H1"]))
    for txt in [
        "<b>1. Lemma A.1:</b> Inductive proof that for every half-twist word &rho; &isin; Mod(<i>S</i><sup>2</sup> \\ 4) and compatible "
        "<i>w</i>, pulled-back reference curves share the same &Phi;<sub><i>w</i></sub>-midpoint <i>c</i>(&rho;, <i>w</i>) "
        "independent of <i>X, n</i>. <i>Note:</i> <i>02_check_Dtau_midpoint_and_tangles.py</i> currently exits 1 on "
        "its &tau;(<i>b</i><sub>1</sub>)=&tau;(<i>d</i><sub>1</sub>) check (attributed in REPORT.md to incomplete cancellation "
        "beyond &ldquo;1&rdquo;-arrows; not yet resolved).",
        "<b>2. Closed-form hw<sub><i>r</i></sub>(<i>p/q</i>) &amp; arbitrary-<i>n</i> cocycle:</b> Elementary formula for "
        "hw<sub><i>r</i></sub>(<i>p/q</i>) without the Beatty walk, plus formal cocycle proof of "
        "2<i>n</i>(<i>u</i>+<i>u</i><sup>&minus;1</sup>)HF(<i>r</i>(<i>p/q</i>),<i>r</i>(<i>s</i>)) for all <i>n</i> &ge; 1 "
        "(<i>v</i><sub><i>s</i></sub> &ne; <i>v</i><sub><i>w</i></sub>).",
        "<b>3. Excluding odd (<i>a, b</i>) in real HFT(<i>T</i>):</b> Test whether real 4-ended tangles can realize an "
        "even-index curve (e.g. <i>i</i><sub>2</sub>) cancelling <i>i</i><sub>1</sub> inside <i>g</i><sub><i>s</i></sub> = 0 "
        "to yield multiplicity 2 at <i>t</i> = &minus;1 (candidates: 2-comp Torres constraints, CFK<sup>&minus;</sup>/<i>U</i>-action, "
        "<i>d</i>-invariants of &Sigma;<sub>2</sub>, direct kht++/PQM.m computation).",
        "<b>4. Full HFL-hat on 2-component closures:</b> Verify beyond &Delta;<sub><i>L</i></sub> using a multi-component "
        "HFL-hat solver (not installed in the local Python environment).",
    ]:
        story.append(Paragraph(f"&bull; {txt}", st["BulletItem"]))

    story.append(Paragraph(
        "<b>3D &rarr; 4D Outlook:</b> Conjecture 1.1 governs the 3-dimensional invariant HFK-hat. Since Conway mutation can "
        "change both <i>g</i><sub>3</sub> (|&Delta;<i>g</i><sub>3</sub>| &isin; {0,1,2,3} in <i>case3b_hunt</i>) and 4-dimensional "
        "concordance invariants (&tau;, <i>g</i><sub>4</sub>), a natural next stage is testing whether analogous divisibility or "
        "cross-slope grading constraints extend to CFK<sup>&minus;</sup>, &tau;(<i>K</i>), and Rasmussen&rsquo;s <i>s</i>-invariant.",
        st["Body"],
    ))

    # Acknowledgements
    story.append(Paragraph("Acknowledgements", st["H2"]))
    story.append(Paragraph(
        "The author thanks Prof. Claudius Zibrowius (Ruhr-Universit&auml;t Bochum) for helpful correspondence "
        "suggesting non-algebraic tangles (in particular <i>T</i><sub>CKMC</sub>) and cap-trivial tangles as test cases.",
        st["Body"],
    ))

    # References
    story.append(Paragraph("References", st["H1"]))
    for ref in [
        "[HRW16] J. Hanselman, J. Rasmussen, and L. Watson, <i>Bordered Floer homology for manifolds with torus boundary via immersed curves</i>, arXiv:1604.03466.",
        "[KWZ19] A. Kotelskiy, L. Watson, and C. B. Zibrowius, <i>Immersed curves in Khovanov homology</i>, arXiv:1910.14584v2.",
        "[KWZ21] A. Kotelskiy, L. Watson, and C. B. Zibrowius, <i>Thin links and Conway spheres</i>, arXiv:2105.06308v3.",
        "[LMZ22] T. Lidman, A. H. Moore, and C. B. Zibrowius, <i>L-space knots have no essential Conway spheres</i>, Geom. Topol. <b>26</b> (2022) (arXiv:2006.03521v2).",
        "[OS08] P. Ozsv&aacute;th and Z. Szab&oacute;, <i>Holomorphic disks, link invariants and the multi-variable Alexander polynomial</i>, Algebr. Geom. Topol. <b>8</b> (2008), 615&ndash;692 (arXiv:math/0512286).",
        "[PV16] I. Petkova and V. V&eacute;rtesi, <i>Combinatorial tangle Floer homology</i>, Geom. Topol. <b>20</b> (2016), 3219&ndash;3332 (arXiv:1410.2161).",
        "[Zib20] C. B. Zibrowius, <i>Peculiar modules for 4-ended tangles</i>, J. Topol. <b>13</b> (2020), 77&ndash;158 (arXiv:1712.05050v3).",
        "[Zib22] C. B. Zibrowius, <i>Heegaard Floer multicurves of double tangles</i>, arXiv:2212.08501v2.",
        "[Zib23] C. B. Zibrowius, <i>On symmetries of peculiar modules; or, &delta;-graded link Floer homology is mutation invariant</i>, J. Eur. Math. Soc. <b>25</b> (2023), 2949&ndash;3006 (arXiv:1909.04267v2).",
    ]:
        story.append(Paragraph(ref, st["Ref"]))

    doc.build(story, onFirstPage=add_page_number, onLaterPages=add_page_number)
    print(f"Built {OUT_PDF} ({OUT_PDF.stat().st_size} bytes)")


if __name__ == "__main__":
    build_pdf()
