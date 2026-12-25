"""Builds a publication-style PDF (KnotAI_Phase4_Paper.pdf) for Zenodo upload."""
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import cm
from reportlab.platypus import (
    HRFlowable,
    Image,
    KeepTogether,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)

BASE = Path(__file__).resolve().parent
RESULTS = BASE / "results"
OUT_PDF = BASE / "KnotAI_Phase4_Paper.pdf"


def add_page_number(canvas, doc):
    canvas.saveState()
    canvas.setFont("Times-Roman", 9)
    canvas.setFillColor(colors.HexColor("#555555"))
    canvas.drawCentredString(A4[0] / 2.0, 1.2 * cm, f"{doc.page}")
    canvas.restoreState()


def build_styles():
    styles = getSampleStyleSheet()
    styles.add(ParagraphStyle("PaperTitle", fontName="Times-Bold", fontSize=15.5, leading=19.5,
                              alignment=TA_CENTER, spaceAfter=8, textColor=colors.HexColor("#111111")))
    styles.add(ParagraphStyle("PaperAuthor", fontName="Times-Roman", fontSize=10, leading=13.5,
                              alignment=TA_CENTER, spaceAfter=3, textColor=colors.HexColor("#333333")))
    styles.add(ParagraphStyle("AbsHeading", fontName="Times-Bold", fontSize=10, leading=13,
                              alignment=TA_CENTER, spaceBefore=6, spaceAfter=3))
    styles.add(ParagraphStyle("AbsBody", fontName="Times-Roman", fontSize=9.2, leading=12.6,
                              alignment=TA_JUSTIFY, leftIndent=18, rightIndent=18, spaceAfter=6))
    styles.add(ParagraphStyle("H1", fontName="Times-Bold", fontSize=12, leading=15,
                              spaceBefore=12, spaceAfter=4, textColor=colors.HexColor("#111111")))
    styles.add(ParagraphStyle("H2", fontName="Times-Bold", fontSize=10.3, leading=13.2,
                              spaceBefore=8, spaceAfter=3, textColor=colors.HexColor("#222222")))
    styles.add(ParagraphStyle("Body", fontName="Times-Roman", fontSize=9.7, leading=13.2,
                              alignment=TA_JUSTIFY, spaceAfter=5))
    styles.add(ParagraphStyle("BulletP", fontName="Times-Roman", fontSize=9.5, leading=12.8,
                              leftIndent=14, firstLineIndent=-8, spaceAfter=3, alignment=TA_JUSTIFY))
    styles.add(ParagraphStyle("Caption", fontName="Times-Italic", fontSize=8.4, leading=11,
                              alignment=TA_CENTER, spaceBefore=3, spaceAfter=8, textColor=colors.HexColor("#444444")))
    styles.add(ParagraphStyle("Ref", fontName="Times-Roman", fontSize=8.6, leading=11.4,
                              leftIndent=14, firstLineIndent=-14, spaceAfter=2.5))
    return styles


def make_table(data, col_widths, st):
    cell_style = ParagraphStyle("TCell", fontName="Times-Roman", fontSize=7.7, leading=9.8, alignment=TA_CENTER)
    cell_left = ParagraphStyle("TCellL", fontName="Times-Roman", fontSize=7.7, leading=9.8)
    head_style = ParagraphStyle("THead", fontName="Times-Bold", fontSize=7.7, leading=9.8, alignment=TA_CENTER)
    head_left = ParagraphStyle("THeadL", fontName="Times-Bold", fontSize=7.7, leading=9.8)
    rows = []
    for r_idx, row in enumerate(data):
        out_r = []
        for c_idx, val in enumerate(row):
            if r_idx == 0:
                out_r.append(Paragraph(val, head_left if c_idx == 0 else head_style))
            else:
                out_r.append(Paragraph(val, cell_left if c_idx == 0 else cell_style))
        rows.append(out_r)
    t = Table(rows, colWidths=col_widths, repeatRows=1)
    t.setStyle(TableStyle([
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("LINEABOVE", (0, 0), (-1, 0), 1.0, colors.black),
        ("LINEBELOW", (0, 0), (-1, 0), 0.6, colors.black),
        ("LINEBELOW", (0, -1), (-1, -1), 1.0, colors.black),
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#F2F4F8")),
        ("TOPPADDING", (0, 0), (-1, -1), 3.0),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 3.0),
        ("LEFTPADDING", (0, 0), (-1, -1), 3.0),
        ("RIGHTPADDING", (0, 0), (-1, -1), 3.0),
    ]))
    return t


def build_pdf():
    doc = SimpleDocTemplate(
        str(OUT_PDF), pagesize=A4,
        leftMargin=1.9 * cm, rightMargin=1.9 * cm,
        topMargin=1.8 * cm, bottomMargin=1.8 * cm,
        title="Residual Learning of the Smooth Slice-Genus Gap",
        author="George Karatzias",
    )
    st = build_styles()
    story = []

    story.append(Paragraph(
        "Residual Learning of the Smooth Slice-Genus Gap: Rediscovering Classical Obstructions "
        "and Outperforming Concordance Bounds on 12,946 Prime Knots", st["PaperTitle"]))
    story.append(Paragraph("<b>George Karatzias</b>", st["PaperAuthor"]))
    story.append(Paragraph("KnotAI Visuals — Independent Research &amp; Mathematical Visualization", st["PaperAuthor"]))
    story.append(Paragraph("Code &amp; Data: https://github.com/gkaratzias/knotai-slice-genus-gap  |  December 2026", st["PaperAuthor"]))
    story.append(Spacer(1, 6))
    story.append(HRFlowable(width="100%", thickness=0.6, color=colors.HexColor("#CCCCCC")))

    story.append(Paragraph("Abstract", st["AbsHeading"]))
    story.append(Paragraph(
        "Direct classification of the smooth four-dimensional slice genus g<sub>4</sub>(K) fails to extrapolate "
        "out-of-distribution (OOD) to unseen genus values and wastes model capacity re-learning proven lower bounds. "
        "We reformulate the problem as <b>residual prediction</b> Δ(K) = g<sub>4</sub>(K) − LB(K) with "
        "<i>pred</i> g<sub>4</sub>(K) = LB(K) + Δ<sub>pred</sub>(K), evaluated across all <b>12,946 exact-g<sub>4</sub> prime knots "
        "(≤ 13 crossings)</b> from database_knotinfo (2026.12.16) and a rich <b>2,977-knot (≤ 12 crossings)</b> "
        "subset incorporating Alexander/Jones/Conway polynomial vectors, Chern–Simons invariants, maximum cusp "
        "volume, and Turaev genus. Compared against our earlier direct-classification Phase 3 baseline "
        "(OOD Macro-F1 = 0.7351, 0% on unseen g<sub>4</sub> = 5), residual modeling raises strict OOD performance "
        "to <b>97.27% accuracy / 0.9704 Macro-F1</b> on 13-crossing knots (train ≤ 11, n = 801 → test 12–13, "
        "n = 12,145) and <b>98.24% accuracy / 0.9790 Macro-F1</b> on rich 12-crossing knots (train ≤ 10 → "
        "test 11–12), decisively surpassing both the proven lower bound (0.8583 / 0.8450) and a majority-class "
        "dummy prior (0.8483 / 0.8234), while achieving <b>100% zero-shot accuracy</b> on unseen classes "
        "(g<sub>4</sub> = 5 in 12c, g<sub>4</sub> = 6 in 13c). On a slice-vs-nonslice probe over "
        "σ = s = τ = 0 knots (N = 3,379), adding cyclic branched-cover torsion, Tristram–Levine signature-function "
        "jumps, and square-determinant indicators raises ROC-AUC from 0.9838 to <b>0.9902</b> (<b>0.9912</b> on 12c) "
        "and PR-AUC from 0.8772 to <b>0.9296</b> (<b>0.9565</b> on 12c). TreeSHAP attribution autonomously "
        "rediscovers Fox–Milnor (det_is_square #1, det_odd_primes #2) and Tristram–Levine jump statistics as the "
        "primary classical drivers beyond σ(K), and recovers famous Lewark–McCoy hard benchmark knots "
        "(11n<sub>9</sub> using purely 3D features, plus 12n<sub>505</sub>, 12a<sub>908</sub>, and "
        "12a<sub>1185</sub> beating max(|σ|/2, |s|/2, |τ|)).", st["AbsBody"]))
    story.append(Paragraph(
        "<b>Keywords:</b> Smooth Slice Genus, Residual Learning, KnotInfo, Fox–Milnor Condition, "
        "Tristram–Levine Signature, Cyclic Branched Covers, TreeSHAP, OOD Generalization.",
        ParagraphStyle("KW", fontName="Times-Roman", fontSize=8.6, leading=11.5, leftIndent=18, rightIndent=18, spaceAfter=6)))
    story.append(HRFlowable(width="100%", thickness=0.6, color=colors.HexColor("#CCCCCC")))

    story.append(Paragraph("1. Motivation and Methodological Shift", st["H1"]))
    story.append(Paragraph(
        "In earlier work (Phase 2, DOI: 10.5281/zenodo.24989515; Phase 3 v1.0, N = 2,977), predicting g<sub>4</sub>(K) "
        "directly with tabular classifiers exposed two structural bottlenecks: (1) zero extrapolation to unseen "
        "g<sub>4</sub> classes (0/8 on g<sub>4</sub> = 5, lowering OOD Macro-F1 to 0.7351, below the combined lower "
        "bound’s 0.8446), and (2) exclusion of all 9,988 prime 13-crossing knots due to missing braid_index. "
        "Phase 4 (v4_discovery) resolves both cleanly without altering any v1.0 files:", st["Body"]))
    story.append(Paragraph("• <b>Residual Target:</b> Δ(K) = g<sub>4</sub>(K) − LB(K) ≥ 0, where "
                           "LB<sub>3D</sub>(K) = |σ(K)|/2 and LB<sub>4D</sub>(K) = max(|σ(K)|/2, |s(K)|/2, |τ(K)|). "
                           "Predictions <i>pred</i> g<sub>4</sub>(K) = LB(K) + Δ<sub>pred</sub>(K) never violate the proven lower bound and "
                           "generalize naturally to unseen g<sub>4</sub> values.", st["BulletP"]))
    story.append(Paragraph("• <b>Rich Non-4D Invariants:</b> Extracted from database_knotinfo (2026.12.16): "
                           "Tristram–Levine signature_function σ<sub>ω</sub>(K) (0 missing across 12,966 rows), "
                           "cyclic branched-cover homology torsion H<sub>1</sub>(Σ<sub>n</sub>(K); <b>Z</b>) for "
                           "n ∈ {2, 3, 4, 5} (1 missing), determinant arithmetic (det_is_square, det_odd_primes), and "
                           "on ≤ 12 crossings: Alexander/Jones/Conway polynomial vectors, Chern–Simons invariants, "
                           "maximum cusp volume, and Turaev genus.", st["BulletP"]))

    story.append(Paragraph("2. Dataset Summary", st["H1"]))
    story.append(Paragraph("• <b>knotinfo_rich_13c.csv:</b> 12,946 exact-g<sub>4</sub> prime knots "
                           "(≤ 13 crossings, 86 columns). Δ<sub>4D</sub> distribution: {0: 9,949, 1: 2,991, 2: 6}; "
                           "Δ<sub>3D</sub>: {0: 9,606, 1: 3,331, 2: 9}. Hardest subset LB<sub>4D</sub> = 0 "
                           "(σ = s = τ = 0): 3,379 knots (511 slice with g<sub>4</sub> = 0; 2,868 non-slice with "
                           "g<sub>4</sub> ≥ 1).", st["BulletP"]))
    story.append(Paragraph("• <b>knotinfo_rich_12c.csv:</b> 2,977 exact-g<sub>4</sub> prime knots "
                           "(≤ 12 crossings, complete polynomial and hyperbolic coverage).", st["BulletP"]))

    t1_data = [
        ["Experiment", "N", "CV Acc", "CV F1", "OOD Split", "OOD Acc", "OOD F1", "LB F1", "Unseen g<sub>4</sub>"],
        ["Phase 3 v1.0 (SetB, direct)", "2,977", "0.9787", "0.9740", "≤10→&gt;10", "0.9439", "0.7351", "0.8446", "0.00 (g<sub>4</sub>=5)"],
        ["13c_3D_base_delta3d", "12,946", "0.9565", "0.9102", "≤11→12–13", "0.9364", "0.8019", "0.7470", "<b>1.00</b> (g<sub>4</sub>=6)"],
        ["13c_3D_rich_delta3d", "12,946", "<b>0.9752</b>", "<b>0.9635</b>", "≤11→12–13", "<b>0.9573</b>", "<b>0.8675</b>", "0.7470", "<b>1.00</b> (g<sub>4</sub>=6)"],
        ["13c_4D_rich_delta4d", "12,946", "<b>0.9810</b>", "<b>0.9788</b>", "≤11→12–13", "<b>0.9727</b>", "<b>0.9704</b>", "0.8583", "<b>1.00</b> (g<sub>4</sub>=6)"],
        ["12c_poly_geom_4D_delta4d", "2,975", "<b>0.9839</b>", "<b>0.9809</b>", "≤10→11–12", "<b>0.9824</b>", "<b>0.9790</b>", "0.8450", "<b>1.00</b> (g<sub>4</sub>=5)"],
    ]
    story.append(KeepTogether([
        Paragraph("3. Experimental Results", st["H1"]),
        Paragraph("3.1 Residual Prediction vs. Direct Phase 3 and Baselines", st["H2"]),
        make_table(t1_data, [3.9*cm, 1.3*cm, 1.25*cm, 1.2*cm, 1.85*cm, 1.35*cm, 1.3*cm, 1.2*cm, 1.85*cm], st),
        Paragraph("Table 1: Direct g<sub>4</sub> classification (v1.0) vs. residual prediction Δ(K) = g<sub>4</sub>(K) − LB(K). "
                  "Dummy prior OOD Macro-F1: 0.7388 (13c_3D), 0.8483 (13c_4D), and 0.8234 (12c_4D).", st["Caption"]),
    ]))

    t2_data = [
        ["Feature Set", "N (LB<sub>4D</sub>=0)", "Slice (g<sub>4</sub>=0)", "ROC-AUC", "PR-AUC", "Bal. Acc"],
        ["13c_base_no_foxmilnor", "3,379", "511 (15.12%)", "0.9838", "0.8772", "0.9692"],
        ["13c_rich_with_foxmilnor_torsion_sigfn", "3,379", "511 (15.12%)", "<b>0.9902</b>", "<b>0.9296</b>", "<b>0.9745</b>"],
        ["12c_poly_geom_torsion_sigfn", "831", "158 (19.01%)", "<b>0.9912</b>", "<b>0.9565</b>", "0.9608"],
    ]
    story.append(KeepTogether([
        Paragraph("3.2 Slice vs. Non-Slice Discovery Probe (σ = s = τ = 0)", st["H2"]),
        make_table(t2_data, [6.2*cm, 2.0*cm, 2.3*cm, 1.8*cm, 1.8*cm, 1.8*cm], st),
        Paragraph("Table 2: Binary classification of slice (g<sub>4</sub> = 0) vs. non-slice (g<sub>4</sub> ≥ 1) "
                  "when σ, s, and τ all vanish.", st["Caption"]),
    ]))

    story.append(Paragraph("3.3 TreeSHAP Feature Attribution", st["H2"]))
    figs = [
        ("shap_slice_probe_13c_rich_with_foxmilnor_torsion_sigfn.png",
         "Figure 1: Top 15 TreeSHAP features for slice vs. non-slice classification when σ = s = τ = 0 (N = 3,379). "
         "The model autonomously ranks Fox–Milnor obstructions (det_is_square, det_odd_primes, determinant, tor2_is_square) at the top."),
        ("shap_residual_13c_3D_rich_delta3d.png",
         "Figure 2: Top 15 TreeSHAP features for the purely 3D residual Δ<sub>3D</sub>(K) across 12,946 prime knots. "
         "Tristram–Levine jump statistics and tor5_rank drive the +0.0656 OOD Macro-F1 lift over classical invariants alone."),
        ("shap_residual_12c_poly_geom_4D_delta4d.png",
         "Figure 3: Top 15 TreeSHAP features for Δ<sub>4D</sub>(K) on the rich 12-crossing dataset, highlighting "
         "sigfn_num_jumps, chern_simons, tor4_log_order, tor5_log_order, conway_l2, and vol_per_crossing."),
    ]
    for fname, cap in figs:
        img = Image(str(RESULTS / fname), width=13.2 * cm, height=8.8 * cm)
        story.append(KeepTogether([img, Paragraph(cap, st["Caption"])]))

    t3_data = [
        ["Knot", "Experiment", "True g<sub>4</sub>", "Lower Bound", "Pred g<sub>4</sub>", "Beats Bound?"],
        ["10<sub>139</sub>", "13c_3D_base / 13c_3D_rich", "4", "3 (|σ|/2)", "<b>4</b>", "<b>Yes</b>"],
        ["11n<sub>9</sub>", "13c_3D_rich (no s, τ)", "3", "2 (|σ|/2)", "<b>3</b>", "<b>Yes</b>"],
        ["12n<sub>505</sub>", "13c_4D_rich", "2", "1 (max)", "<b>2</b>", "<b>Yes</b>"],
        ["12a<sub>908</sub>", "12c_poly_geom_4D", "2", "1 (max)", "<b>2</b>", "<b>Yes</b>"],
        ["12a<sub>1185</sub>", "12c_poly_geom_4D", "2", "1 (max)", "<b>2</b>", "<b>Yes</b>"],
        ["11n<sub>34</sub> (Conway)", "all configs", "1", "0 (max)", "0", "No (open limit)"],
        ["11n<sub>45</sub>", "all configs", "1", "0 (max)", "0", "No (open limit)"],
    ]
    story.append(KeepTogether([
        Paragraph("3.4 Hard Benchmark Knots (Out-of-Fold Audit)", st["H2"]),
        make_table(t3_data, [3.0*cm, 4.4*cm, 1.8*cm, 2.3*cm, 1.8*cm, 2.6*cm], st),
        Paragraph("Table 3: Out-of-fold predictions on celebrated literature benchmark knots.", st["Caption"]),
    ]))

    story.append(Paragraph("4. Limitations and Future Work", st["H1"]))
    story.append(Paragraph(
        "The Conway knot 11n<sub>34</sub> and 11n<sub>45</sub> remain unsolved (predicted 0) because their Fox–Milnor "
        "and classical algebraic obstructions vanish (det_is_square = 1). Resolving them likely requires full polynomial "
        "factorization over <b>Z</b>[t, t<sup>−1</sup>], knot Floer complex invariants, or finite-field Rasmussen "
        "invariants. Future work will extract explicit decision-tree thresholds on Tristram–Levine jump locations, "
        "cyclic branched-cover torsion, and Chern–Simons invariants to propose formal, testable conjectures.", st["Body"]))

    story.append(Paragraph("References", st["H1"]))
    refs = [
        "[1] A. Davies et al., “Advancing mathematics by guiding human intuition with AI,” <i>Nature</i>, 600, 70–74, 2021.",
        "[2] R. H. Fox and J. W. Milnor, “Singularities of 2-spheres in 4-space and cobordism of knots,” <i>Osaka J. Math.</i>, 3, 257–267, 1966.",
        "[3] L. Lewark and D. McCoy, “On calculating the slice genera of 11- and 12-crossing knots,” arXiv:1508.01098v3, 2023.",
        "[4] C. Livingston and A. H. Moore, <i>KnotInfo: Table of Knot Invariants</i> (database_knotinfo 2026.12.16), https://knotinfo.org/.",
        "[5] G. Karatzias, “Knot Theory and Artificial Intelligence: A Conceptual and Bibliographic Survey (2019–2026),” Zenodo, DOI: 10.5281/zenodo.24989032, 2026.",
        "[6] G. Karatzias, “Predicting the Four-Dimensional Smooth Slice Genus from Classical Knot Invariants,” Zenodo, DOI: 10.5281/zenodo.24989515, 2026.",
    ]
    for r in refs:
        story.append(Paragraph(r, st["Ref"]))

    doc.build(story, onFirstPage=add_page_number, onLaterPages=add_page_number)
    print(f"Built PDF: {OUT_PDF} ({OUT_PDF.stat().st_size} bytes)")


if __name__ == "__main__":
    build_pdf()
