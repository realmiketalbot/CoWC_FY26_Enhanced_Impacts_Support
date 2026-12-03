#!/usr/bin/env python3
"""
AGU 2026 poster, version 2: fills the two-column template (Poster.pptx) with
the figures from _documentation/poster_figures.R (written to the AGU 2026
folder in Google Drive; set AGU2026_DIR to use another folder).

    python build_poster.py <template.pptx> <out.pptx>

Keeps the template's title, logos and box style (white box, grey border,
shadow; gradient header bar). Section headings state the takeaway; figure
titles (inside the PNGs) describe the figure. Figures are placed at exactly
their exported size, so their text prints at the AGU 2025 sizes.
"""
import copy
import glob
import os
import sys
from pathlib import Path

from lxml import etree
from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.oxml.ns import qn

TEMPLATE, OUT = sys.argv[1], sys.argv[2]
# The AGU 2026 poster folder in Google Drive, found by pattern so no account
# name is written into this (public) repo, as in poster_figures.R.
_hits = [os.environ["AGU2026_DIR"]] if os.environ.get("AGU2026_DIR") else glob.glob(os.path.expanduser(
    "~/Library/CloudStorage/GoogleDrive-*/My Drive/Documents/School/Colorado State University/Conferences/AGU 2026"))
if len(_hits) != 1:
    sys.exit(f"Found {len(_hits)} AGU 2026 folders in Google Drive; set AGU2026_DIR to the one to use.")
AGU_DIR = Path(_hits[0])
FIG = AGU_DIR / "figures"
QR_PNG = AGU_DIR / "QRCode.png"
APP_URL = "col.st/qnh4k"

BODY_FONT = "Helvetica"      # as in the template's text boxes
MATH_FONT = "Cambria Math"
BODY_PT, SUB_PT = 20, 24

prs = Presentation(TEMPLATE)
slide = prs.slides[0]
tree = slide.shapes._spTree

# ---- template parts to clone ------------------------------------------------
def find(shapes, name):
    for s in shapes:
        if s.name == name:
            return s
        if s.shape_type == 6:
            r = find(s.shapes, name)
            if r is not None:
                return r
    return None

BOX_XML = copy.deepcopy(find(slide.shapes, "Rectangle 1853")._element)   # white box, border, shadow
BAR_XML = copy.deepcopy(find(slide.shapes, "Rectangle 1852")._element)   # gradient header bar

# Keep title, logos; remove the empty section boxes and stray text box.
KEEP = {"TextBox 6", "Picture 1", "Picture 2"}
for s in list(slide.shapes):
    if s.name not in KEEP:
        tree.remove(s._element)

_next_id = [3000]
def _new_id():
    _next_id[0] += 1
    return _next_id[0]

def _place(el, x, y, w, h, name):
    xfrm = el.find(qn("p:spPr")).find(qn("a:xfrm"))
    xfrm.find(qn("a:off")).set("x", str(Inches(x)));  xfrm.find(qn("a:off")).set("y", str(Inches(y)))
    xfrm.find(qn("a:ext")).set("cx", str(Inches(w))); xfrm.find(qn("a:ext")).set("cy", str(Inches(h)))
    c = el.find(qn("p:nvSpPr")).find(qn("p:cNvPr"))
    c.set("id", str(_new_id())); c.set("name", name)
    for ext in c.findall(qn("a:extLst")):
        c.remove(ext)
    tree.append(el)
    return el

BAR_H = 0.88
def section(x, y, w, h, title, name):
    """White box with the template's header bar; returns the y below the bar."""
    _place(copy.deepcopy(BOX_XML), x, y, w, h, f"{name} box")
    bar = _place(copy.deepcopy(BAR_XML), x + 0.03, y + 0.03, w - 0.06, BAR_H, f"{name} header")
    ts = bar.findall(".//" + qn("a:t"))
    ts[0].text = title
    for t in ts[1:]:
        t.getparent().getparent().remove(t.getparent())
    return y + 0.03 + BAR_H

# ---- text ---------------------------------------------------------------------
def _run(p, text, size=BODY_PT, bold=False, italic=False, font=BODY_FONT, color=None, baseline=None):
    r = p.add_run()
    r.text = text
    f = r.font
    f.size = Pt(size); f.bold = bold; f.italic = italic; f.name = font
    if color:
        from pptx.dml.color import RGBColor
        f.color.rgb = RGBColor.from_string(color)
    if baseline:
        r._r.get_or_add_rPr().set("baseline", str(baseline))
    return r

def _bullet(p, level=0):
    pPr = p._p.get_or_add_pPr()
    mar = 285750 + level * 342900
    pPr.set("marL", str(mar)); pPr.set("indent", "-285750")
    for tag in ("a:buFont", "a:buChar", "a:buNone"):
        for e in pPr.findall(qn(tag)):
            pPr.remove(e)
    bf = etree.SubElement(pPr, qn("a:buFont")); bf.set("typeface", "Wingdings"); bf.set("pitchFamily", "2"); bf.set("charset", "2")
    bc = etree.SubElement(pPr, qn("a:buChar")); bc.set("char", "v" if level == 0 else "§")

def _space_after(p, pts):
    pPr = p._p.get_or_add_pPr()
    sa = pPr.find(qn("a:spcAft"))
    if sa is None:
        sa = etree.Element(qn("a:spcAft"))
        # spcAft must precede buFont/buChar in pPr
        pPr.insert(0, sa)
    for c in list(sa):
        sa.remove(c)
    etree.SubElement(sa, qn("a:spcPts")).set("val", str(int(pts * 100)))

def textbox(x, y, w, h, paras, name, anchor="t"):
    """paras: list of dicts {runs: [(text, opts)], kind: 'sub'|'bullet'|'plain'|'eq', size, after, level, align}"""
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tb.name = name
    tf = tb.text_frame
    tf.word_wrap = True
    bp = tf._txBody.find(qn("a:bodyPr"))
    for k in ("lIns", "rIns", "tIns", "bIns"):
        bp.set(k, "45720")
    bp.set("anchor", anchor)
    first = True
    for para in paras:
        p = tf.paragraphs[0] if first else tf.add_paragraph()
        first = False
        kind = para.get("kind", "bullet")
        size = para.get("size", SUB_PT if kind == "sub" else BODY_PT)
        runs = para["runs"] if "runs" in para else [(para["text"], {})]
        if kind == "bullet":
            _bullet(p, para.get("level", 0))
        if para.get("align") == "center":
            from pptx.enum.text import PP_ALIGN
            p.alignment = PP_ALIGN.CENTER
        for text, o in runs:
            _run(p, text, size=o.get("size", size), bold=o.get("bold", kind == "sub" and para.get("bold", True)),
                 italic=o.get("italic", False), font=o.get("font", MATH_FONT if kind == "eq" else BODY_FONT),
                 color=o.get("color"), baseline=o.get("baseline"))
        _space_after(p, para.get("after", 6 if kind != "sub" else 4))
    return tb

def B(text, level=0, **kw):            # bullet with **bold** and *italic* segments
    runs = []
    for i, t in enumerate(text.split("**")):
        for j, u in enumerate(t.split("*")):
            if u:
                runs.append((u, {"bold": i % 2 == 1, "italic": j % 2 == 1}))
    return dict(kind="bullet", runs=runs, level=level, **kw)

def S(text, **kw):                      # subheading
    return dict(kind="sub", text=text, **kw)

def fig(file, x, y, w, h, alt):
    pic = slide.shapes.add_picture(str(FIG / file), Inches(x), Inches(y), Inches(w), Inches(h))
    pic.name = file
    pic._element.find(qn("p:nvPicPr")).find(qn("p:cNvPr")).set("descr", alt)
    return y + h

# Math helpers: italic variable, superscript, subscript
def v(t):  return (t, {"italic": True, "font": MATH_FONT})
def m(t):  return (t, {"font": MATH_FONT})
def sup(t, it=True): return (t, {"italic": it, "font": MATH_FONT, "baseline": 30000})
def sub(t, it=False): return (t, {"italic": it, "font": MATH_FONT, "baseline": -25000})
def tx(t, **o): return (t, dict({"font": BODY_FONT}, **o))
EQ_PT = 24

# ---- geometry -------------------------------------------------------------------
LX, RX, CW = 0.55, 21.55, 19.9          # column x and width
PAD = 0.3                               # inset of content from the box edge
GAP = 0.3                               # between boxes
TOP, COL_BOT = 3.60, 29.0
BAND_Y, BAND_B = 29.30, 35.45

# =============================================================================
# LEFT COLUMN
# =============================================================================
# A  Motivation and key questions
y = section(LX, TOP, CW, 4.5, "Does mixed-population FFA change design-flood estimates?", "A")
half = (CW - 2 * PAD - 0.4) / 2
textbox(LX + PAD, y + 0.1, half, 3.4, [
    S("Background and Motivation"),
    B("Flood frequency analysis (FFA) usually treats all annual peaks as one population"),
    B("Colorado floods come from rainfall, snowmelt and rain-on-snow, which can follow different distributions"),
    B("A mixed-population FFA fits each flood type separately and combines them [1]"),
    B("It needs every peak labeled by flood type, and published classification methods differ"),
], "A background")
textbox(LX + PAD + half + 0.4, y + 0.1, half, 3.4, [
    S("Key Questions"),
    B("**Q1.** Does a mixed-population FFA change design-flood estimates? For which floods, and where?"),
    B("**Q2.** How much do methodological choices matter, above all how flood peaks are classified?"),
    B("We answer both with two classification methods, side by side: **depth threshold** and **rain fraction**"),
], "A questions")

# B  Study area and data
yB = TOP + 4.5 + GAP
y = section(LX, yB, CW, 6.3, "215 gages span Colorado's plains, foothills and high mountains", "B")
fig("station_map.png", LX + PAD - 0.1, y + 0.05, 9.3, 5.3, "Map of the 215 USGS streamgages, coloured by mean basin elevation band (below 2,500 m, 2,500 to 3,000 m, above 3,000 m)")
textbox(LX + 9.9, y + 0.15, CW - 9.9 - PAD + 0.05, 5.3, [
    S("Data"),
    B("USGS 15-minute streamflow, water years 1986–2023; gages with ≥ 20 years of ≥ 90% May–Sep coverage"),
    B("**Candidate peaks** (about 58,000): every flow peak above the gage's median daily maximum, counted as separate floods only if at least 5 + ln(A) days apart (A: drainage area, mi²) with flow dropping below ¾ of the smaller peak in between"),
    B("Daily basin-mean rainfall and snowmelt from WLDAS [3]"),
    B("Each gage is fitted with the peaks above its threshold u, about one per year (6,623 peaks in all)"),
], "B data")

# C  Classification methods (condensed rules above each figure; the coloured
#    class names double as the legend) and the seasonality of each type.
yC = yB + 6.3 + GAP
# Right-column geometry, needed here so the bottom boxes of both columns start
# at the same height (the classification box absorbs the difference).
D_FW, D_FH = 11.0, 5.6
hD = BAR_H + 0.03 + 0.05 + D_FH + 0.15
F_H1, F_SW, F_SH = 5.4, 9.4, 5.4
hF = BAR_H + 0.03 + 0.1 + F_H1 + 0.1 + F_SH + 0.15
yG = TOP + hD + GAP + hF + GAP
hC = yG - GAP - yC
y = section(LX, yC, CW, hC, "Snowmelt peaks in spring, rainfall in summer; rain-on-snow spans both", "C")
C_FW, C_FH = 10.75, 6.45
S_FW, S_FH = 8.2, 6.3
fig("classification_spaces.png", LX + PAD - 0.05, y + 0.05, C_FW, C_FH,
    "Depth threshold classes in 8-day rainfall vs snowmelt space (5 and 10 mm thresholds) and rain fraction classes on a histogram of rain fraction (0.31 and 0.99 cutoffs), peaks above the fitting threshold, with a shared legend")
fig("season_by_type.png", LX + CW - PAD - S_FW + 0.05, y + 0.05, S_FW, S_FH,
    "Monthly share of all candidate peaks by rain fraction flood type")

TXT_W = CW - 13.0 - 2 * PAD - 0.2       # text beside a 13-in figure
# Flood-type colours (as in the figures), for type names in text that stands in for a legend
TYPE_COL = {"Rainfall": "B2182B", "Rain-on-Snow": "9970AB", "Snowmelt": "2166AC", "Unclassified": "8C8C8C"}

# E  Classification vs rarity (bottom of the left column)
yE = yC + hC + GAP
hE = COL_BOT - yE
E_FH = 5.0
y = section(LX, yE, CW, hE, "Depth thresholds miss 1 in 5 large peaks, including 22 record floods", "E")
fig("type_by_rarity.png", LX + PAD, y + 0.05, 13.0, E_FH,
    "Share of peaks above the fitting threshold by flood type, binned by empirical annual return period, for each method")
textbox(LX + PAD + 13.2, y + 0.2, TXT_W, hE - BAR_H - 0.3, [
    B("Peaks above each gage's threshold u, ranked to an empirical return period"),
    dict(kind="bullet", runs=[("Depth threshold: ", {}), ("19%", {"bold": True}), (" ", {}),
                              ("unclassified", {"bold": True, "color": TYPE_COL["Unclassified"]}),
                              (" (vs 44% of all candidate peaks), still ", {}), ("10%", {"bold": True}),
                              (" of peaks rarer than 25 yr", {})]),
    dict(kind="bullet", runs=[("By rain fraction, these are ", {}),
                              ("rainfall", {"bold": True, "color": TYPE_COL["Rainfall"]}), (" (50%), ", {}),
                              ("rain\u2011on\u2011snow", {"bold": True, "color": TYPE_COL["Rain-on-Snow"]}), (" (36%) and ", {}),
                              ("snowmelt", {"bold": True, "color": TYPE_COL["Snowmelt"]}), (" (14%)", {})]),
    B("Mixture fitted at **136** gages (depth threshold) vs **200** (rain fraction)"),
], "E text", anchor="ctr")

# =============================================================================
# RIGHT COLUMN
# =============================================================================
# D  Poisson–GPD
y = section(RX, TOP, CW, hD, "The Poisson–GPD turns peaks over a threshold into annual flood quantiles", "D")
textbox(RX + PAD, y + 0.08, CW - 2 * PAD - D_FW - 0.15, hD - BAR_H - 0.15, [
    dict(kind="plain", runs=[tx("For each flood type ", ), v("k"), tx(", the peaks above a threshold "), v("u"), tx(":")], after=2),
    dict(kind="eq", size=EQ_PT, runs=[v("N"), m(" ~ Poisson("), v("λ"), m(")"), tx("   exceedances per year", size=18)], after=0),
    dict(kind="eq", size=EQ_PT, runs=[v("X"), m(" − "), v("u"), m(" ~ GPD("), v("σ"), m(", "), v("ξ"), m(")"), tx("   fitted by L-moments", size=18)], after=8),
    dict(kind="plain", runs=[tx("Annual-maximum distribution:")], after=0),
    dict(kind="eq", size=EQ_PT, runs=[v("F"), sub("k"), m("("), v("x"), m(") = exp{−"), v("λ"), m(" [1 + "), v("ξ"), m("("), v("x"),
                          m(" − "), v("u"), m(")/"), v("σ"), m("]"), sup("−1/ξ"), m("}")], after=8),
    dict(kind="plain", runs=[tx("Mixture of the flood types [1]:")], after=0),
    dict(kind="eq", size=EQ_PT, runs=[v("F"), sub("mix"), m("("), v("x"), m(") = ∏"), sub("k", True), m(" "), v("F"), sub("k", True), m("("), v("x"), m(")")], after=8),
    dict(kind="plain", runs=[tx("Single sample: one fit to all peaks. The "), v("T"), tx("-year flood solves")], after=0),
    dict(kind="eq", size=EQ_PT, runs=[v("F"), m("("), v("x"), sub("T", True), m(") = 1 − 1/"), v("T")], after=8),
    dict(kind="plain", runs=[tx("We compare "), v("x"), sub("T,mix", False), m(" / "), v("x"), sub("T,single", False),
                             tx(" at each gage, under each method")], after=8),
    dict(kind="plain", runs=[tx("Each type needs ≥ 20 exceedances; a mixture needs ≥ 2 fitted types")], after=0),
], "D equations")
fig("showcase_curves.png", RX + CW - PAD - D_FW + 0.05, y + 0.05, D_FW, D_FH,
    "Flood frequency curves at Tomichi Creek at Sargents (rain fraction classes): per-type, mixture and single-sample curves with observed peaks")

# F  Mixture vs single sample
yF = TOP + hD + GAP
y = section(RX, yF, CW, hF, "Mixtures raise the 100-year flood at most gages; depth thresholds raise it more", "F")
fig("ratio_by_rp.png", RX + PAD, y + 0.1, 9.5, F_H1, "Median and interquartile range of the mixture to single-sample discharge ratio by annual return period, for each method")
fig("ratio_by_elevation.png", RX + PAD + 9.7, y + 0.1, 9.6, F_H1, "100-year mixture to single-sample ratio by mean basin elevation band, for each method")
fig("q100_exceedance.png", RX + PAD, y + 0.2 + F_H1, F_SW, F_SH, "Share of gages where the mixture 100-year discharge exceeds the single-sample estimate by at least a given percentage, for each method")
textbox(RX + PAD + F_SW + 0.2, y + 0.3 + F_H1, CW - 2 * PAD - F_SW - 0.2, F_SH - 0.2, [
    B("Ratios stay near 1 to about 25 yr, then grow; 100-yr median **1.10** (rain fraction), **1.16** (depth threshold)"),
    B("Depth threshold falls below 1 for common floods (2-yr median 0.88): its type samples omit unclassified peaks"),
    B("The mixture raises the 100-yr flood at **85%** of gages (rain fraction) and **81%** (depth threshold); by 25% or more at **29%** and **40%**"),
    B("Only rain fraction shows a rise with elevation (**1.03 → 1.26**)"),
], "F text", anchor="ctr")

# G  Which flood type controls the tail
assert abs(yG - (yF + hF + GAP)) < 1e-9 and abs(yG - yE) < 1e-9
G_FH = 4.9
y = section(RX, yG, CW, COL_BOT - yG, "Whether rain-on-snow drives rare floods depends on the method", "G")
fig("dominant_type_by_rp.png", RX + PAD, y + 0.05, 13.0, G_FH,
    "Share of gages whose largest quantile comes from each flood type, by return period, for each method")
textbox(RX + PAD + 13.2, y + 0.1, TXT_W, COL_BOT - y - 0.2, [
    dict(kind="bullet", runs=[("Depth threshold: ", {}), ("rainfall", {"bold": True, "color": TYPE_COL["Rainfall"]}), (", ", {}),
                              ("rain\u2011on\u2011snow", {"bold": True, "color": TYPE_COL["Rain-on-Snow"]}), (" and ", {}),
                              ("snowmelt", {"bold": True, "color": TYPE_COL["Snowmelt"]}),
                              (" each control about a third of gages at both 2 and 100 yr", {})]),
    dict(kind="bullet", runs=[("Rain fraction: ", {}), ("rain\u2011on\u2011snow", {"bold": True, "color": TYPE_COL["Rain-on-Snow"]}),
                              (" rises from ", {}), ("16%", {"bold": True}), (" of gages at 2 yr to ", {}), ("38%", {"bold": True}),
                              (" at 100 yr, while ", {}), ("snowmelt", {"bold": True, "color": TYPE_COL["Snowmelt"]}),
                              (" falls from ", {}), ("47%", {"bold": True}), (" to ", {}), ("30%", {"bold": True})]),
    B("The methods name the same 100-yr flood type at only **43%** of gages"),
], "G text", anchor="ctr")
print(f"right column ends at {yG + (COL_BOT - yG):.2f}; G box height {COL_BOT - yG:.2f}; E box height {hE:.2f}")

# =============================================================================
# BOTTOM BAND
# =============================================================================
y = section(LX, BAND_Y, 41.0 - 0.07, BAND_B - BAND_Y,
            "Mixtures matter for rare floods, but the classification method changes where and why", "H")
y0 = y + 0.1
textbox(LX + PAD, y0, 9.6, BAND_B - y0 - 0.1, [
    S("Key Findings (Q1)"),
    B("Mixture and single-sample estimates agree for common floods and diverge for rare ones: 100-yr medians **1.10** (rain fraction) and **1.16** (depth threshold), 500-yr **1.30** and **1.60**"),
    B("The mixture raises the 100-yr flood at **85%** of gages (rain fraction) and **81%** (depth threshold)"),
    B("Rain fraction: the effect grows with basin elevation, and rain-on-snow controls more rare floods; depth threshold shows neither"),
], "H findings")
fig("split_hist.png", LX + 10.05, y0 - 0.05, 6.2, 5.0,
    "Histograms of the rain fraction 100-year mixture to single-sample ratio across gages with 2 classes (rainfall, snow-influenced) and 3 classes (rainfall, rain-on-snow, snowmelt); 17% vs 51% of gages exceed 1.1")
fig("gage_sensitivity.png", LX + 16.35, y0 - 0.05, 7.6, 5.0,
    "Share of gages whose 100-year mixture estimate changes by more than 10% under each alternative classification or fitting setting, changed one at a time")
textbox(LX + 24.2, y0, 9.65, BAND_B - y0 - 0.1, [
    S("How much do methodological choices matter? (Q2)"),
    B("**Rain-on-snow drives the rain-fraction result:** with 2 classes (rainfall, snow-influenced) the 100-yr ratio exceeds 1.1 at **17%** of gages; with rain-on-snow split from snowmelt, at **51%**"),
    B("Network medians barely move, but individual gages do: fitting 2 peaks per year instead of 1 shifts the 100-yr estimate by > 10% at **66%** of gages (rain fraction)"),
    B("Switching from rain fraction to depth threshold shifts it by > 10% at **71%** of gages"),
], "H choices")
qx = 41.5 - PAD - 2.3
textbox(LX + 34.05, y0, qx - (LX + 34.05) - 0.15, 2.9, [
    S("Future Directions"),
    B("Threshold selection by EQD [5]; joint sensitivity and bootstrap uncertainty", size=18),
    B("Are rain-on-snow and snowmelt distinct populations?", size=18),
], "H future")
slide.shapes.add_picture(str(QR_PNG), Inches(qx), Inches(y0 + 0.05), Inches(2.3), Inches(2.3)).name = "QR code"
slide.shapes[-1]._element.find(qn("p:nvPicPr")).find(qn("p:cNvPr")).set("descr", "QR code linking to the dashboard")
textbox(qx - 0.3, y0 + 2.35, 2.9, 0.5, [dict(kind="plain", runs=[tx("Dashboard: " + APP_URL, size=14)], align="center")], "QR label")
REFS = [
    "1. Yu G, Wright DB, Davenport FV. Diverse physical processes drive upper-tail flood quantiles in the US Mountain West. GRL. 2022;49:e2022GL098855.",
    "2. Davenport FV, Herrera-Estrada JE, Burke M, Diffenbaugh NS. Flood size increases nonlinearly across the western United States in response to lower snow-precipitation ratios. WRR. 2020;56:e2019WR025571.",
    "3. Erlingis JM et al. A high-resolution land data assimilation system optimized for the western United States. JAWRA. 2021;57:692–710.",
    "4. Kampf SK, Lefsky MA. Transition of dominant peak flow source from snowmelt to rainfall along the Colorado Front Range. WRR. 2016;52:407–422.",
    "5. Murphy C, Tawn JA, Varty Z. Automated threshold selection and associated inference uncertainty for univariate extremes. Technometrics. 2025;67:215–224.",
]
textbox(LX + 34.05, y0 + 2.9, 41.5 - PAD - (LX + 34.05), BAND_B - (y0 + 2.9) - 0.1,
        [dict(kind="plain", runs=[tx("References", bold=True, size=12)], after=1)] +
        [dict(kind="plain", runs=[tx(r, size=10.5)], after=1) for r in REFS], "H references")

prs.save(OUT)
print("saved", OUT)
