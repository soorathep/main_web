"""Build the palette style guide and reference sheet from files/labpalette.py.

    python tools/palette_docs.py                 # writes files/lab_palette_guide.pdf and files/lab_palette_sheet.pdf
    python tools/palette_docs.py --out /tmp/x    # write them somewhere else (to compare first)

Every number in both documents (colour values, contrast, CVD and greyscale checks) is
computed here from the values in labpalette.py, so the documents cannot drift from the
module. Needs reportlab, matplotlib, numpy, scikit-image; DejaVu fonts if available.
Not published (tools/ is excluded in _config.yml).
"""
import argparse
import importlib.util
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import palette_colour as pc  # noqa: E402

spec = importlib.util.spec_from_file_location("labpalette", ROOT / "files" / "labpalette.py")
lp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lp)

VERSION = lp.__version__
NAMES = lp.CAT_NAMES
CAT = lp.CATEGORICAL
NEUT = lp.NEUTRALS
DATA = list(range(6))                    # teal .. plum carry data as lines and markers

# Version 1.0 values, kept for the change table and the side-by-side validation.
V1 = dict(zip(NAMES, ["#0F6E6B", "#E29A2D", "#BE654C", "#5A91BE",
                      "#83A462", "#995A90", "#333F4A", "#DFC98F"]))

ROLES = {
    "teal": "control / baseline / reference",
    "amber": "the effect of interest",
    "rust": "third condition",
    "skyblue": "fourth condition",
    "sage": "fifth condition",
    "plum": "sixth condition",
    "graphite": "axes, ticks, reference lines",
    "sand": "fills, backgrounds, CI bands",
}
NEUT_ROLES = {
    "ink": "body text, titles, labels",
    "graphite": "axes, ticks, tick labels, reference lines",
    "slate": "secondary text, captions, annotations",
    "mist": "gridlines, minor rules",
    "paper": "panel backgrounds, table banding",
}
VISION_LABEL = {"normal": "Normal trichromatic", "deuteranopia": "Deuteranopia",
                "protanopia": "Protanopia", "tritanopia": "Tritanopia"}


def rgb(h):
    return pc.hex2rgb(h)


def fmt(x, nd=1):
    s = f"{x:.{nd}f}"
    return "0.0" if s in ("-0.0",) else s


def spec_row(name, h):
    c = rgb(h)
    L, a, b = pc.rgb2lab(c)
    _, C, hue = pc.lch(c)
    r, g, bb = (int(round(v * 255)) for v in c)
    cy = pc.cmyk(c)
    hs = pc.hsl(c)
    return dict(name=name, hex=h, rgb=f"{r} {g} {bb}", cmyk=" ".join(str(v) for v in cy),
                hsl=f"{hs[0]} {hs[1]}% {hs[2]}%", lab=f"{fmt(L)} {fmt(a)} {fmt(b)}",
                lch=f"{fmt(L)} {fmt(C)} {fmt(hue)}", contrast=f"{pc.contrast(c):.2f}:1", L=L)


def validation(hexes):
    """Rows of (label, n, vision, value, pair) for the first 4, first 6 and all 8 colours."""
    out = {}
    for n in (4, 6, 8):
        for v in pc.VISION:
            out[(n, v)] = pc.min_pair(hexes[:n], NAMES[:n], v)
        out[(n, "grey")] = pc.min_dL(hexes[:n], NAMES[:n])
    out["contrast"] = min((pc.contrast(rgb(hexes[i])), NAMES[i]) for i in DATA)
    return out


# ═══════════════════════════════════════════════════════════════════════════
#  Style guide (ReportLab)
# ═══════════════════════════════════════════════════════════════════════════
def build_guide(path):
    from reportlab.lib import colors
    from reportlab.lib.enums import TA_LEFT
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.lib.units import mm
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    from reportlab.platypus import (KeepTogether, Paragraph, Preformatted, SimpleDocTemplate,
                                    Spacer, Table, TableStyle)

    fdir = pathlib.Path("/usr/share/fonts/truetype/dejavu")
    try:
        pdfmetrics.registerFont(TTFont("Sans", str(fdir / "DejaVuSans.ttf")))
        pdfmetrics.registerFont(TTFont("Sans-Bold", str(fdir / "DejaVuSans-Bold.ttf")))
        pdfmetrics.registerFont(TTFont("Mono", str(fdir / "DejaVuSansMono.ttf")))
        from reportlab.pdfbase.pdfmetrics import registerFontFamily
        registerFontFamily("Sans", normal="Sans", bold="Sans-Bold", italic="Sans", boldItalic="Sans-Bold")
        SANS, BOLD, MONO = "Sans", "Sans-Bold", "Mono"
    except Exception:  # fall back to the PDF core fonts (no Δ or ≥ glyphs)
        SANS, BOLD, MONO = "Helvetica", "Helvetica-Bold", "Courier"

    INK = colors.HexColor(NEUT["ink"])
    SLATE = colors.HexColor(NEUT["slate"])
    MIST = colors.HexColor(NEUT["mist"])
    PAPER = colors.HexColor(NEUT["paper"])

    body = ParagraphStyle("body", fontName=SANS, fontSize=8.6, leading=12.2, textColor=INK, spaceAfter=5)
    small = ParagraphStyle("small", parent=body, fontSize=7.4, leading=10.2, textColor=SLATE)
    h1 = ParagraphStyle("h1", parent=body, fontName=BOLD, fontSize=12, leading=15, spaceBefore=12, spaceAfter=6)
    h2 = ParagraphStyle("h2", parent=body, fontName=BOLD, fontSize=9.6, leading=12.5, spaceBefore=8, spaceAfter=4)
    title = ParagraphStyle("title", parent=body, fontName=BOLD, fontSize=22, leading=26, spaceAfter=2)
    subtitle = ParagraphStyle("subtitle", parent=body, fontSize=10, leading=13, textColor=SLATE, spaceAfter=10)
    cell = ParagraphStyle("cell", parent=body, fontSize=7.2, leading=9.2, spaceAfter=0, alignment=TA_LEFT)
    cellb = ParagraphStyle("cellb", parent=cell, fontName=BOLD)
    code = ParagraphStyle("code", parent=body, fontName=MONO, fontSize=7.3, leading=9.6,
                          backColor=PAPER, borderPadding=(5, 6, 5, 6), spaceBefore=3, spaceAfter=8)

    W = A4[0] - 36 * mm

    def P(t, st=body):
        return Paragraph(t, st)

    def table(rows, widths, header=True, swatch_col=None, swatches=None, zebra=True):
        data = [[P(str(x), cellb if (header and r == 0) else cell) for x in row] for r, row in enumerate(rows)]
        t = Table(data, colWidths=widths, repeatRows=1 if header else 0)
        st = [("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
              ("TOPPADDING", (0, 0), (-1, -1), 2.6), ("BOTTOMPADDING", (0, 0), (-1, -1), 2.6),
              ("LEFTPADDING", (0, 0), (-1, -1), 3), ("RIGHTPADDING", (0, 0), (-1, -1), 3),
              ("LINEBELOW", (0, 0), (-1, 0), 0.6, INK), ("LINEBELOW", (0, -1), (-1, -1), 0.4, MIST)]
        if zebra:
            for r in range(1 if header else 0, len(rows)):
                if (r % 2 == 0):
                    st.append(("BACKGROUND", (0, r), (-1, r), PAPER))
        if swatch_col is not None:
            for r, h in enumerate(swatches, start=1 if header else 0):
                if h:
                    st.append(("BACKGROUND", (swatch_col, r), (swatch_col, r), colors.HexColor(h)))
        t.setStyle(TableStyle(st))
        return t

    def strip(hexes, labels=None, height=12 * mm, label_size=6.6):
        n = len(hexes)
        rows = [["" for _ in hexes]]
        if labels:
            rows.append([P(lab, ParagraphStyle("sl", parent=cell, fontSize=label_size, leading=label_size + 2,
                                                textColor=SLATE, fontName=MONO)) for lab in labels])
        t = Table(rows, colWidths=[W / n] * n, rowHeights=[height] + ([None] if labels else []))
        st = [("LEFTPADDING", (0, 0), (-1, -1), 0), ("RIGHTPADDING", (0, 0), (-1, -1), 0),
              ("TOPPADDING", (0, 0), (-1, -1), 0), ("BOTTOMPADDING", (0, 0), (-1, -1), 1)]
        for i, h in enumerate(hexes):
            st.append(("BACKGROUND", (i, 0), (i, 0), colors.HexColor(h)))
        t.setStyle(TableStyle(st))
        return t

    def footer(canvas, doc):
        canvas.saveState()
        canvas.setFont(SANS, 6.8)
        canvas.setFillColor(SLATE)
        canvas.drawString(18 * mm, 11 * mm, f"Teal–Amber Lab Palette · Figure Colour Specification and Style Guide · v{VERSION}")
        canvas.drawRightString(A4[0] - 18 * mm, 11 * mm, str(doc.page))
        if doc.page == 1:
            canvas.setFillColor(colors.HexColor(CAT[0]))
            canvas.rect(18 * mm, A4[1] - 14 * mm, 12 * mm, 2.2 * mm, stroke=0, fill=1)
            canvas.setFillColor(colors.HexColor(CAT[1]))
            canvas.rect(30 * mm, A4[1] - 14 * mm, 12 * mm, 2.2 * mm, stroke=0, fill=1)
        canvas.restoreState()

    v1 = [V1[n] for n in NAMES]
    val1, val2 = validation(v1), validation(CAT)
    changed = [n for n in NAMES if V1[n] != lp.C[n]]
    cw = {n: pc.contrast(rgb(lp.C[n])) for n in NAMES}

    s = []
    s += [P("Teal–Amber Lab Palette", title),
          P(f"Figure Colour Specification and Style Guide · Version {VERSION}", subtitle)]

    # 1 Purpose
    s += [P("1. Purpose", h1),
          P("This document specifies the colour system used in all figures produced by the laboratory. It serves two "
            "functions. First, it fixes the exact colour values so that every figure, in every manuscript, poster and slide "
            "deck, is drawn from the same set; this visual consistency is what makes the laboratory's output recognisable. "
            "Second, it keeps figures readable for colour-vision-deficient readers and in greyscale reproduction, which many "
            "journals ask for."),
          P("The system is built on two anchor colours, deep teal and amber, that carry the laboratory identity. Six further "
            "categorical colours, five neutrals and three continuous ramps extend the system. Section 5 documents the "
            "accessibility checks.")]

    s += [P(f"What changed in version {VERSION}", h2),
          P(f"In version 1.0, amber ({V1['amber']}) had a contrast ratio of {pc.contrast(rgb(V1['amber'])):.2f}:1 against a "
            f"white background, and sage {pc.contrast(rgb(V1['sage'])):.2f}:1. Both are below the 3:1 that WCAG 2.1 "
            "(success criterion 1.4.11, non-text contrast) asks for graphical objects such as lines and markers. Darkening "
            "amber alone would have given it the same lightness as skyblue and sage, so the data colours were re-tuned "
            f"together. In version {VERSION}, each of the six data colours (teal to plum) reaches at least 3:1 against white, "
            "the hues stay close to version 1.0, and the greyscale and colour-vision checks were recomputed (Section 5). "
            "Teal, graphite, sand, the neutrals and the three ramps are unchanged."),
          P("Figures already made with version 1.0 do not need to be redrawn (Section 9). Use this version for new figures, "
            "and do not mix the two versions within one figure.")]
    rows = [["Colour", "Version 1.0", f"Version {VERSION}", "Contrast on white, v1.0 → v" + VERSION]]
    for n in NAMES[:6]:
        rows.append([n, V1[n], lp.C[n] + ("" if n in changed else " (unchanged)"),
                     f"{pc.contrast(rgb(V1[n])):.2f}:1 → {cw[n]:.2f}:1"])
    s += [table(rows, [W * 0.18, W * 0.22, W * 0.3, W * 0.3]), Spacer(1, 4)]
    s += [strip(v1[:6], [f"v1.0 {h}" for h in v1[:6]], height=7 * mm),
          Spacer(1, 2),
          strip(CAT[:6], [f"v{VERSION} {h}" for h in CAT[:6]], height=7 * mm)]

    # 2 Overview
    s += [KeepTogether([P("2. Palette overview", h1), P("<b>Categorical</b>", body),
                        strip(CAT, [f"{n}<br/>{h}" for n, h in zip(NAMES, CAT)])]), Spacer(1, 6),
          KeepTogether([P("<b>Sequential — teal</b>", body), strip(lp.SEQ_TEAL, height=7 * mm)]), Spacer(1, 6),
          KeepTogether([P("<b>Sequential — amber</b>", body), strip(lp.SEQ_AMBER, height=7 * mm)]), Spacer(1, 6),
          KeepTogether([P("<b>Diverging — teal to amber</b>", body), strip(lp.DIVERGING, height=7 * mm)]),
          Spacer(1, 6),
          KeepTogether([P("<b>Neutrals</b>", body),
                        strip(list(NEUT.values()), [f"{k} {v}" for k, v in NEUT.items()], height=7 * mm)])]

    # 3 Derivation
    s += [P("3. Derivation", h1),
          P("<b>Version 1.0.</b> The two anchor colours were fixed at the outset. The remaining six categorical colours were "
            "selected by simulated annealing in CIELAB space, maximising the worst-case CIE76 colour difference across "
            "normal, deuteranopic, protanopic and tritanopic vision (Viénot–Brettel–Mollon transform), with chroma held "
            "within C* 12–52 and a minimum lightness separation between adjacent colours."),
          P(f"<b>Version {VERSION}.</b> Teal, graphite and sand were held fixed. Amber was allowed to move at most 6° in hue "
            "angle and the other four data colours at most 10°, with their chroma capped at C* 55. Each of the six data "
            "colours had to reach 3:1 contrast against white. Within these limits, lightness, chroma and hue were chosen by "
            "differential evolution to maximise the weakest of the following measures, each divided by its version 1.0 "
            "value: the smallest CIEDE2000 colour difference among the first four, the first six and all eight colours, "
            "under normal vision and under simulated deuteranopia, protanopia and tritanopia (Machado et al., 2009, full "
            "severity); and the smallest lightness difference ΔL* in the same sets. A small penalty kept each colour close "
            "to its version 1.0 value, so that the palette stays recognisable."),
          P("Both sequential ramps are linear in L*, so equal steps in the data correspond to equal perceptual steps in the "
            "figure. The diverging ramp is symmetric in L* about its neutral midpoint, so neither tail is visually weighted "
            "more heavily than the other.")]

    # 4 Specifications
    s += [P("4. Colour specifications", h1), P("4.1 Categorical colours", h2),
          P("Use these in the order listed. The order is part of the accessibility design: taking a subset from the middle "
            "of the list voids the checks in Section 5.", small)]
    hdr = ["Name", "HEX", "RGB", "CMYK*", "CIE L*a*b*", "L* C* h", "Contrast on white", "Assigned role"]
    widths = [W * x for x in (0.09, 0.09, 0.11, 0.11, 0.15, 0.15, 0.09, 0.21)]
    rows = [hdr]
    for n in NAMES:
        r = spec_row(n, lp.C[n])
        rows.append([f"<b>{n}</b>", r["hex"], r["rgb"], r["cmyk"], r["lab"], r["lch"], r["contrast"], ROLES[n]])
    s += [table(rows, widths)]
    s += [P("* CMYK values are a naive conversion, given for reference only. For print, keep figures in RGB and let the "
            "publisher's or printer's colour profile convert them. Sand (contrast below 3:1) is for fills and backgrounds, "
            "never for lines, markers or text.", small)]
    s += [P("4.2 Neutrals", h2),
          P("Neutrals carry all non-data ink. Pure black is deliberately excluded: it is heavier than necessary at print "
            "size and reduces the apparent salience of the data.", small)]
    rows = [hdr]
    for n, h in NEUT.items():
        r = spec_row(n, h)
        rows.append([f"<b>{n}</b>", r["hex"], r["rgb"], r["cmyk"], r["lab"], r["lch"], r["contrast"], NEUT_ROLES[n]])
    s += [table(rows, widths)]
    s += [P("4.3 Recommended subsets", h2)]
    rows = [["Groups", "Colours to use"]]
    for n in range(2, 7):
        rows.append([str(n), ", ".join(NAMES[:n])])
    rows.append(["7–8", "all eight, in listed order, and add a redundant channel (R6)"])
    s += [table(rows, [W * 0.15, W * 0.85])]

    def ramp_table(title_txt, blurb, stops):
        rows = [["Stop", "HEX", "RGB", "CMYK*", "CIE L*a*b*", "L*", ""]]
        for i, h in enumerate(stops, 1):
            r = spec_row("", h)
            rows.append([f"{i} / {len(stops)}", h, r["rgb"], r["cmyk"], r["lab"], fmt(r["L"]), ""])
        t = table(rows, [W * x for x in (0.1, 0.13, 0.15, 0.17, 0.2, 0.1, 0.15)], swatch_col=6, swatches=stops, zebra=False)
        return KeepTogether([P(title_txt, h2), P(blurb, small), t])

    Ls = [spec_row("", h)["L"] for h in lp.SEQ_TEAL]
    s += [ramp_table("4.4 Sequential ramp — teal",
                     "For unsigned magnitude: intensity, density, concentration, current density, probability. Low values "
                     f"light, high values dark. L* is linear from {Ls[0]:.0f} to {Ls[-1]:.0f}.", lp.SEQ_TEAL)]
    Ls = [spec_row("", h)["L"] for h in lp.SEQ_AMBER]
    s += [ramp_table("4.5 Sequential ramp — amber",
                     "A second, independent magnitude channel: use it when two sequential quantities must appear in one "
                     f"figure. L* is linear from {Ls[0]:.0f} to {Ls[-1]:.0f}.", lp.SEQ_AMBER)]
    s += [ramp_table("4.6 Diverging ramp — teal to amber",
                     "For signed quantities with a meaningful zero: difference from control, residuals of a fit, z-score, "
                     f"log ratio. Stop {len(lp.DIVERGING) // 2 + 1} is the neutral midpoint and must be mapped to zero.",
                     lp.DIVERGING)]

    # 5 Validation
    s += [P("5. Accessibility validation", h1),
          P("Each set of colours was transformed through each vision model (Machado et al., 2009, full severity), converted "
            "to CIE L*a*b*, and the smallest pairwise CIEDE2000 difference was taken (Sharma et al., 2005). Greyscale "
            "separation is the smallest difference in L* between any two colours of the set, which is what a greyscale "
            "copy keeps. Both versions are computed here with the same method, so the columns can be compared directly. "
            "CIEDE2000 gives smaller numbers than the CIE76 differences quoted in version 1.0 of this guide, so those "
            "older figures are not comparable with this table.")]
    rows = [["Set", "Vision model", "v1.0 min ΔE00", "v1.0 limiting pair", f"v{VERSION} min ΔE00", f"v{VERSION} limiting pair"]]
    for n, lab in ((4, "first 4"), (6, "first 6"), (8, "all 8")):
        for v in pc.VISION:
            a, b = val1[(n, v)], val2[(n, v)]
            rows.append([lab, VISION_LABEL[v], f"{a[0]:.1f}", a[1], f"{b[0]:.1f}", b[1]])
        a, b = val1[(n, "grey")], val2[(n, "grey")]
        rows.append([lab, "Greyscale, min ΔL* (criterion > 4)", f"{a[0]:.1f}", a[1], f"{b[0]:.1f}", b[1]])
    c1, c2 = val1["contrast"], val2["contrast"]
    rows.append(["data colours", "Lowest contrast on white (criterion ≥ 3:1)", f"{c1[0]:.2f}:1", c1[1], f"{c2[0]:.2f}:1", c2[1]])
    s += [table(rows, [W * x for x in (0.1, 0.28, 0.12, 0.18, 0.12, 0.2)])]
    worse = []
    for n in (4, 6, 8):
        for v in pc.VISION + ["grey"]:
            if val2[(n, v)][0] < val1[(n, v)][0] - 0.05:
                worse.append((n, v, val1[(n, v)][0], val2[(n, v)][0]))
    if worse:
        short = {"normal": "normal vision", "deuteranopia": "deuteranopia", "protanopia": "protanopia",
                 "tritanopia": "tritanopia", "grey": "greyscale ΔL*"}
        txt = "; ".join(f"{'all 8' if n == 8 else 'first ' + str(n)}, {short[v]} {a:.1f} → {b:.1f}"
                        for n, v, a, b in worse)
        s += [P(f"Where version {VERSION} is lower than version 1.0: {txt}. These are the costs of bringing every data "
                "colour to 3:1 contrast; all greyscale values remain above the criterion of 4.", small)]
    s += [P("With five or more groups in one panel, rule R6 requires a redundant channel (marker shape, line style or "
            "direct labels) in any case, so colour is never the only cue there.", small)]

    # 6 Usage
    s += [P("6. Usage manual", h1), P("6.1 Semantic assignment", h2),
          P("Consistency of meaning, not the colours themselves, is what makes a palette an identity. Fix the following "
            "assignments and apply them across every figure the laboratory produces. A reader who has seen one of your "
            "figures should be able to read the next one without consulting the legend.")]
    sem = [("teal", "Control, baseline, pristine or unmodified material, reference condition"),
           ("amber", "The effect of interest: the modified material, treatment or condition the figure is about"),
           ("rust", "Third condition"), ("skyblue", "Fourth condition"), ("sage", "Fifth condition"),
           ("plum", "Sixth condition"),
           ("graphite", "Axes, ticks, tick labels, reference and threshold lines. Never pure black."),
           ("sand", "Confidence bands, shaded fills, non-data background regions")]
    rows = [["Colour", "HEX", "", "Reserved for"]]
    for n, txt in sem:
        rows.append([n, lp.C[n], "", txt])
    rows += [["sequential teal", "ramp", "", "Unsigned magnitude: intensity, density, concentration"],
             ["diverging", "ramp", "", "Signed quantity centred on zero: difference, residual, z-score"]]
    s += [table(rows, [W * 0.16, W * 0.12, W * 0.06, W * 0.66], swatch_col=2,
                swatches=[lp.C[n] for n, _ in sem] + [None, None], zebra=False)]
    s += [P("6.2 Mandatory rules", h2)]
    rules = [
        ("R1", "Draw categorical colours in the listed order. Do not select colours by preference or by subject matter; the "
               "ordering encodes the accessibility optimisation."),
        ("R2", "Never encode a continuous variable with categorical colours, and never encode an unordered category with a ramp."),
        ("R3", "Centre the diverging ramp on a meaningful zero. In practice this means setting the colour limits symmetrically "
               "(vmin = −vmax) or supplying an explicit midpoint. An off-centre diverging ramp misrepresents the data."),
        ("R4", "Use graphite for all axis furniture and ink for text. Reserve saturated colour for data."),
        ("R5", "Minimum line width 1.5 pt and minimum marker size 4 pt in the final printed figure. Below these sizes hue is "
               "not resolvable and the palette provides no separation."),
        ("R6", "Add a redundant channel (marker shape, line style, direct labelling) whenever more than four groups appear "
               "in a single panel."),
        ("R7", "Export vector (PDF or EPS) wherever the journal permits it; otherwise raster at 600 dpi or above."),
        ("R8", "Do not apply transparency below alpha 0.6 to categorical colours. Blending toward the background collapses "
               "the lightness separation the palette depends on."),
        ("R9", "Sand, mist, paper and the light ends of the ramps are below 3:1 against white. Use them for fills and "
               "backgrounds, never for lines, markers or text."),
    ]
    s += [table([["#", "Rule"]] + [list(r) for r in rules], [W * 0.07, W * 0.93])]
    s += [P("6.3 Common errors", h2)]
    errs = [
        ("Rainbow or jet colormap inherited from an older script",
         "Replace with the teal sequential ramp; jet is not perceptually uniform and creates artefactual banding"),
        ("Diverging ramp with default auto-scaled limits", "Set symmetric limits so the neutral midpoint falls on zero"),
        ("Ten or more categories in one panel",
         "Facet, aggregate the tail into \"other\", or label directly. No eight-colour palette resolves ten categories"),
        ("Red / green pairing carried over from a previous figure",
         "Replace with teal / amber. Red–green is the most common colour-vision failure in published figures"),
        ("Colour used decoratively on bars that are already labelled",
         "Use a single colour; reserve hue for information the reader cannot otherwise recover"),
        ("Colours typed from an old figure or a version 1.0 file",
         f"Take the values from labpalette.py or Section 4.1 of this guide (version {VERSION})"),
    ]
    s += [table([["Problem", "Correction"]] + [list(e) for e in errs], [W * 0.38, W * 0.62])]

    # 7 Implementation
    cat_r = ", ".join(f'{n} = "{lp.C[n]}"' for n in NAMES)
    s += [P("7. Implementation", h1),
          P("Every tool below needs only the HEX values in Section 4. No other file is required.", small),
          P("7.1 Python — matplotlib and seaborn", h2),
          P("Place labpalette.py beside your analysis script or on the PYTHONPATH. Calling apply() sets the colour cycle, "
            "default colormap, fonts, axis styling and 600 dpi export in one step."),
          Preformatted(
              "import labpalette as lp\n"
              "lp.apply()                                  # house style\n\n"
              "ax.plot(x, y1, label=\"control\")             # cycles teal, amber, rust, ...\n"
              "ax.plot(x, y2, label=\"modified\")\n\n"
              f"lp.cat(4)     # {lp.cat(4)}\n"
              f"lp.C[\"amber\"]  # '{lp.C['amber']}'\n\n"
              "ax.imshow(Z, cmap=lp.cmap(\"teal\"))           # sequential\n"
              "ax.imshow(D, cmap=lp.cmap(\"diverging\"),      # diverging, centred on zero\n"
              "          vmin=-3, vmax=3)\n\n"
              "import seaborn as sns\n"
              "sns.set_palette(lp.cat(5))", code),
          P("7.2 R — ggplot2", h2),
          Preformatted(
              "lab_cat <- c(" + cat_r[:cat_r.index('skyblue')].rstrip(", ") + ",\n"
              "             " + cat_r[cat_r.index('skyblue'):] + ")\n"
              "lab_seq_teal <- c(" + ", ".join(f'"{h}"' for h in lp.SEQ_TEAL[:5]) + ",\n"
              "                  " + ", ".join(f'"{h}"' for h in lp.SEQ_TEAL[5:]) + ")\n"
              "lab_div <- c(" + ", ".join(f'"{h}"' for h in lp.DIVERGING[:6]) + ",\n"
              "             " + ", ".join(f'"{h}"' for h in lp.DIVERGING[6:]) + ")\n\n"
              "ggplot(df, aes(x, y, colour = group)) +\n"
              "  geom_line(linewidth = 0.6) +\n"
              "  scale_colour_manual(values = unname(lab_cat))   # used in the listed order\n\n"
              "# continuous fills\n"
              "+ scale_fill_gradientn(colours = lab_seq_teal)\n"
              "+ scale_fill_gradientn(colours = lab_div, limits = c(-3, 3))   # symmetric about zero", code),
          P("7.3 Adobe Illustrator, Photoshop, InDesign, Affinity", h2),
          P(f"In the Swatches panel, create a colour group named \"Lab palette v{VERSION}\" and add each colour of Sections "
            "4.1 and 4.2 as a global RGB swatch by its HEX value. Work in an RGB document and convert to CMYK only at the "
            "end, with the printer's profile, if the printer asks for it."),
          P("7.4 Inkscape and GIMP", h2),
          P("Save the text below as lab_palette.gpl in the palettes folder (Inkscape: Edit › Preferences › System › User "
            "palettes; GIMP: Preferences › Folders › Palettes), restart the application, and choose the palette."),
          Preformatted(
              f"GIMP Palette\nName: Lab palette v{VERSION}\nColumns: 8\n#\n" +
              "\n".join(f"{int(round(c[0] * 255)):3d} {int(round(c[1] * 255)):3d} {int(round(c[2] * 255)):3d}  {n}"
                        for n, c in [(n, rgb(lp.C[n])) for n in NAMES] + [(k, rgb(v)) for k, v in NEUT.items() if k != "graphite"]),
              code),
          P("7.5 LaTeX, TikZ and pgfplots", h2),
          Preformatted(
              "\\usepackage{xcolor}\n" +
              "\n".join(f"\\definecolor{{lab{n}}}{{HTML}}{{{lp.C[n][1:]}}}" for n in NAMES) + "\n\n"
              "\\draw[labteal, line width=1.5pt] plot coordinates {...};\n"
              "\\addplot[labamber, mark=*] table {data.dat};", code),
          P("7.6 Web, posters and HTML supplements", h2),
          Preformatted(
              ":root {\n" + "\n".join(f"  --lab-{n}: {lp.C[n]};" for n in NAMES) + "\n}\n"
              ".control  { stroke: var(--lab-teal); }\n"
              ".modified { stroke: var(--lab-amber); }", code)]

    # 8 Files
    s += [P("8. Files in this release", h1),
          table([["File", "Contents"],
                 ["lab_palette_guide.pdf", "This document: specification and style guide"],
                 ["lab_palette_sheet.pdf", "One-page reference sheet for printing and pinning up"],
                 ["labpalette.py", "Python module: colour cycle, colormaps and house style for matplotlib and seaborn"],
                 ["skh-figure-palette-ai-prompt.md", "Prompt that makes an AI tool use these colours and rules"]],
                [W * 0.34, W * 0.66]),
          P("All four files are on the Resources page of the laboratory website (www.skhgroup.net/resources/). "
            "Copyright (c) 2026 Soorathep Kheawhom (SKH Research Group). They are released under the MIT licence; "
            "the full text is at www.skhgroup.net/files/LICENSE-MIT.txt.", small)]

    # 9 Revising
    s += [P("9. Extending or revising the palette", h1),
          P("If a figure appears to need a ninth categorical colour, the problem is almost always the figure rather than the "
            "palette: consider faceting, aggregating minor categories, or labelling series directly. If a new colour is "
            "genuinely required, it must be selected by re-running the optimisation with the existing colours held fixed, "
            "and the validation in Section 5 must be recomputed. Colours chosen by eye will silently break the "
            "accessibility checks. Any revision increments the version number on the cover of this document, and figures "
            "already published under a previous version are not restyled. The scripts that produced this version and this "
            "document are kept in the tools folder of the laboratory website's repository."),
          P("References", h2),
          P("Machado, G. M., Oliveira, M. M., &amp; Fernandes, L. A. F. (2009). A physiologically-based model for simulation "
            "of color vision deficiency. <i>IEEE Transactions on Visualization and Computer Graphics, 15</i>(6), 1291–1298. "
            "https://doi.org/10.1109/TVCG.2009.113", small),
          P("Sharma, G., Wu, W., &amp; Dalal, E. N. (2005). The CIEDE2000 color-difference formula: Implementation notes, "
            "supplementary test data, and mathematical observations. <i>Color Research &amp; Application, 30</i>(1), 21–30. "
            "https://doi.org/10.1002/col.20070", small),
          P("W3C (2018). <i>Web Content Accessibility Guidelines (WCAG) 2.1</i>, success criterion 1.4.11 Non-text Contrast. "
            "https://www.w3.org/TR/WCAG21/", small)]

    # keep every heading on the same page as the block that follows it
    kept, i = [], 0
    while i < len(s):
        f_ = s[i]
        if isinstance(f_, Paragraph) and f_.style.name in ("h1", "h2") and i + 1 < len(s):
            grp = [f_]
            j = i + 1
            while j < len(s) and isinstance(s[j], Paragraph) and s[j].style.name in ("h2", "small", "body") \
                    and len(grp) < 3:
                grp.append(s[j])
                j += 1
            if j < len(s):
                grp.append(s[j])
                j += 1
            kept.append(KeepTogether(grp))
            i = j
        else:
            kept.append(f_)
            i += 1
    s = kept

    doc = SimpleDocTemplate(str(path), pagesize=A4, leftMargin=18 * mm, rightMargin=18 * mm, topMargin=18 * mm,
                            bottomMargin=18 * mm, title="Teal-Amber Lab Palette - Figure Colour Specification and Style Guide",
                            author="SKH Research Group", subject=f"Version {VERSION}")
    doc.build(s, onFirstPage=footer, onLaterPages=footer)


# ═══════════════════════════════════════════════════════════════════════════
#  Reference sheet (matplotlib, A3 portrait)
# ═══════════════════════════════════════════════════════════════════════════
def build_sheet(path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42})
    ink, slate, mist = NEUT["ink"], NEUT["slate"], NEUT["mist"]
    fig = plt.figure(figsize=(11.69, 16.54))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 141.5)
    ax.axis("off")
    X0, X1 = 7, 93

    def text(x, y, s, size=9, color=ink, weight="normal", ha="left", va="baseline", family=None):
        ax.text(x, y, s, fontsize=size, color=color, weight=weight, ha=ha, va=va,
                family=family or "DejaVu Sans")

    def heading(y, s, note=None):
        text(X0, y, s, size=10.5, weight="bold")
        if note:
            text(X1, y, note, size=7.2, color=slate, ha="right")

    y = 135.5
    text(X0, y, "TEAL–AMBER LAB PALETTE", size=24, weight="bold")
    text(X0, y - 3.2, f"Publication figure colour system  ·  v{VERSION}  ·  every data colour ≥ 3:1 on white, "
                      "checked for colour-vision deficiency and greyscale", size=9, color=slate)
    ax.plot([X0, X1], [y - 4.6, y - 4.6], color=ink, lw=1)

    # categorical swatches
    y = 126.5
    heading(y, "CATEGORICAL  ·  discrete groups, use in listed order")
    w = (X1 - X0) / 8
    for i, (n, h) in enumerate(zip(NAMES, CAT)):
        x = X0 + i * w
        ax.add_patch(Rectangle((x + 0.5, y - 14), w - 1, 12, color=h, lw=0))
        r = spec_row(n, h)
        text(x + w / 2, y - 16.2, n.upper(), size=8.6, weight="bold", ha="center")
        text(x + w / 2, y - 18.2, h, size=7.4, ha="center", family="DejaVu Sans Mono")
        text(x + w / 2, y - 19.9, "RGB " + r["rgb"], size=6.4, color=slate, ha="center")
        text(x + w / 2, y - 21.5, "CMYK " + r["cmyk"], size=6.4, color=slate, ha="center")
        text(x + w / 2, y - 23.1, f"L* {r['L']:.0f}  ·  {r['contrast']}", size=6.4, color=slate, ha="center")
        text(x + w / 2, y - 24.9, ROLES[n], size=6.2, color=ink, ha="center")

    def ramp(y, title_txt, note, stops):
        heading(y, title_txt, note)
        sw = (X1 - X0) / len(stops)
        for i, h in enumerate(stops):
            ax.add_patch(Rectangle((X0 + i * sw, y - 6.2), sw, 5, color=h, lw=0))

    ramp(96.5, "SEQUENTIAL — TEAL", "low → high · linear L* · intensity, density, concentration", lp.SEQ_TEAL)
    ramp(88.0, "SEQUENTIAL — AMBER", "low → high · linear L* · second magnitude channel", lp.SEQ_AMBER)
    ramp(79.5, "DIVERGING — TEAL ↔ AMBER", "negative ← 0 → positive · symmetric L* · difference, residual, z-score",
         lp.DIVERGING)

    y = 71.0
    heading(y, "NEUTRALS  ·  axes, text, gridlines, fills")
    nw = (X1 - X0) / 5
    for i, (k, h) in enumerate(NEUT.items()):
        ax.add_patch(Rectangle((X0 + i * nw + 0.5, y - 5.6), nw - 1, 4.2, color=h, lw=0.4 if k == "paper" else 0,
                               ec=mist))
        text(X0 + i * nw + nw / 2, y - 7.4, f"{k}  {h}", size=6.8, color=slate, ha="center")

    # CVD and greyscale simulation
    val = validation(CAT)
    y = 60.0
    heading(y, "COLOUR-VISION-DEFICIENCY SIMULATION",
            f"Machado et al. 2009, full severity · smallest CIEDE2000 among the first six: "
            f"deutan {val[(6, 'deuteranopia')][0]:.1f} · protan {val[(6, 'protanopia')][0]:.1f} · "
            f"tritan {val[(6, 'tritanopia')][0]:.1f}")
    rows = [("Normal", "normal"), ("Deuteranopia", "deuteranopia"), ("Protanopia", "protanopia"), ("Tritanopia", "tritanopia")]
    sx0 = X0 + 11
    sw = (X1 - sx0) / 8
    for r, (lab, v) in enumerate(rows):
        yy = y - 2.2 - (r + 1) * 3.4
        text(X0, yy + 1.1, lab, size=7.4, color=slate)
        for i, h in enumerate(CAT):
            c = pc.simulate(rgb(h), v)
            ax.add_patch(Rectangle((sx0 + i * sw, yy), sw, 3.0, color=np.clip(c, 0, 1), lw=0))
    y = 42.2
    heading(y, "GREYSCALE / PHOTOCOPY TEST",
            f"smallest ΔL* among the first six: {val[(6, 'grey')][0]:.1f} ({val[(6, 'grey')][1]}); all eight: "
            f"{val[(8, 'grey')][0]:.1f}")
    for i, h in enumerate(CAT):
        g = pc.grey(rgb(h))
        ax.add_patch(Rectangle((sx0 + i * sw, y - 5.0), sw, 3.6, color=g, lw=0))
        text(sx0 + i * sw + sw / 2, y - 6.6, f"L* {spec_row('', h)['L']:.0f}", size=6.4, color=slate, ha="center")

    # example plots in the house style
    rng = np.random.default_rng(7)
    axl = fig.add_axes([0.07, 0.1597, 0.27, 0.0707])
    x = np.linspace(0, 10, 200)
    for i in range(4):
        axl.plot(x, np.sin(x * 0.6 + i * 0.8) * (1 + 0.15 * i) + 0.25 * i, color=CAT[i], lw=1.6, label=NAMES[i])
    axb = fig.add_axes([0.40, 0.1597, 0.24, 0.0707])
    vals = [3.0, 4.9, 3.9, 5.9, 4.4, 3.4]
    axb.bar(range(6), vals, color=CAT[:6], width=0.72)
    axh = fig.add_axes([0.71, 0.1597, 0.22, 0.0707])
    z = rng.normal(0, 1.2, (10, 24))
    lim = float(np.abs(z).max())
    axh.imshow(z, cmap=lp.cmap("diverging"), vmin=-lim, vmax=lim, aspect="auto")
    for a_, t_ in ((axl, "line · first four colours"), (axb, "bar · first six colours"),
                   (axh, "heatmap · diverging, centred on 0")):
        a_.set_title(t_, fontsize=7.4, color=slate, loc="left")
        for sp in ("top", "right"):
            a_.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            a_.spines[sp].set_color(NEUT["graphite"])
            a_.spines[sp].set_linewidth(0.7)
        a_.tick_params(labelsize=6, colors=NEUT["graphite"], width=0.6, length=2.5)
    axh.set_xticks([])
    axh.set_yticks([])
    for sp in axh.spines.values():
        sp.set_visible(False)

    y = 19.6
    heading(y, "USAGE RULES")
    rules = [
        "1. Draw categorical colours in the listed order; the order is part of the accessibility design.",
        "2. Never encode a continuous variable with categorical colours; use the sequential or diverging ramp.",
        "3. Centre the diverging ramp on a meaningful zero (vmin = −vmax).",
        f"4. Graphite ({NEUT['graphite']}) for axes and ticks, ink ({NEUT['ink']}) for text, never pure black; "
        f"mist ({NEUT['mist']}) for gridlines.",
        "5. Teal is the control or baseline; amber is the effect of interest. Keep these meanings in every figure.",
        "6. Line width ≥ 1.5 pt and marker size ≥ 4 pt at print size; transparency no lower than alpha 0.6.",
        "7. Add a redundant channel (marker shape, line style, direct labels) whenever more than four groups are shown.",
        "8. Sand, mist, paper and the light ramp ends are below 3:1 on white: fills and backgrounds only, never lines or text.",
    ]
    for i, r_ in enumerate(rules):
        text(X0, y - 2.5 - i * 1.95, r_, size=7.6)
    text(X0, 1.4, f"Full specification: lab_palette_guide.pdf (v{VERSION})  ·  Python: labpalette.py  ·  "
                  "www.skhgroup.net/resources/  ·  © 2026 Soorathep Kheawhom (SKH Research Group), MIT licence",
         size=6.8, color=slate)
    fig.savefig(path, metadata={"Title": f"Teal-Amber Lab Palette - reference sheet v{VERSION}",
                                "Author": "SKH Research Group"})
    plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=str(ROOT / "files"), help="output folder (default: files/)")
    a = ap.parse_args()
    out = pathlib.Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    build_guide(out / "lab_palette_guide.pdf")
    build_sheet(out / "lab_palette_sheet.pdf")
    print("wrote", out / "lab_palette_guide.pdf", "and", out / "lab_palette_sheet.pdf")
