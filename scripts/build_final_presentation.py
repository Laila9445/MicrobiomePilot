#!/usr/bin/env python3
"""
Build a polished, widescreen (16:9), microbiome/bacteria-themed PowerPoint deck
for MicrobiomePilot (Microbiome Multiverse) presenting the full project story:
  - Title & Team (Nada Mohamed, Laila Mohamed, Hager Hashim, Yousef Eldeep)
  - Introduction, Objectives & 3-Stage Architecture
  - Datasets, QC Routing & Trimmomatic Audit
  - Area A: Cohort-70 Sequence Processing (bench_01)
  - Area B: Mock-12 3x2 Recovery (bench_02), Taxonomy Accuracy (bench_03), Confusion Matrix (bench_05)
  - Community Structure: CLR-PCA + PERMANOVA (bench_04), Alpha (bench_07), Beta (bench_08), Top-25 Heatmap (bench_06)
  - Area C: DA Multiverse 48/48 (da_01), Volcano (da_02), LEfSe (da_03), Concordance (da_04),
            DESeq2 Diagnostics (da_07), Adjusted/Subtype Sensitivity (da_05), ANCOM-BC2 Filter (da_08),
            Genus Consensus (da_06)
  - Master Scorecard (bench_09), Winner Per Stage
  - Stages 2 Dashboard GUI: 2 dedicated showcase slides with 4 real browser screenshots
  - Stage 3 Planned / Future Work: Autonomous AI Agent (not yet built)
  - Conclusions, Recommendations & Thank You

Includes smooth XML fade transitions on every slide, speaker notes, custom vector
bacterial/Petri-dish motifs, and aspect-ratio-safe placement of all 17 verified PNGs
plus 4 real interactive dashboard GUI screenshots (21 embedded images total).
"""
from __future__ import annotations

from pathlib import Path
from PIL import Image
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE
from pptx.oxml import parse_xml

REPO = Path(__file__).resolve().parents[1]
FIG_B = REPO / "results" / "figures" / "benchmark"
FIG_D = REPO / "results" / "figures" / "da"
FIG_GUI = REPO / "results" / "figures" / "gui_screenshots"
OUT_PPTX = REPO / "docs" / "MicrobiomePilot_Final_Presentation.pptx"

# Bio-luminescent Microbiome Palette
DARK_TEAL = RGBColor(0x06, 0x4E, 0x3B)     # Primary hero / dark slides
MID_TEAL = RGBColor(0x0F, 0x76, 0x6E)      # Secondary accent
CYAN = RGBColor(0x0E, 0x74, 0x90)          # Complementary cool accent
MINT_GLOW = RGBColor(0x2D, 0xD4, 0xBF)     # Highlight on dark bg
MINT_BG = RGBColor(0xF4, 0xFB, 0xF9)       # Soft light slide canvas
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
SLATE_DARK = RGBColor(0x0F, 0x17, 0x2A)
SLATE_MUTED = RGBColor(0x47, 0x55, 0x69)
BORDER = RGBColor(0xCB, 0xE2, 0xDC)
IBD_CORAL = RGBColor(0xC0, 0x39, 0x2B)
CTRL_BLUE = RGBColor(0x1F, 0x61, 0x8D)
AMBER = RGBColor(0xD9, 0x77, 0x06)
SOFT_GREEN = RGBColor(0xE6, 0xF7, 0xF1)
SOFT_AMBER = RGBColor(0xFE, 0xF3, 0xC7)

SLIDE_W = Inches(13.333)
SLIDE_H = Inches(7.5)

TEAM = [
    ("Nada Mohamed", "231001170"),
    ("Laila Mohamed", "231000678"),
    ("Hager Hashim", "231000899"),
    ("Yousef Eldeep", "231002054"),
]


def add_fade_transition(slide, speed: str = "med"):
    """Add a clean PowerPoint XML fade transition (safe in PowerPoint/Keynote/Slides)."""
    xml = f'<p:transition xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main" spd="{speed}"><p:fade/></p:transition>'
    slide._element.append(parse_xml(xml))


def set_bg(slide, color: RGBColor):
    fill = slide.background.fill
    fill.solid()
    fill.fore_color.rgb = color


def add_rect(slide, x, y, w, h, fill=None, line=None, line_pt=1.0, rounded=False):
    shape_type = MSO_SHAPE.ROUNDED_RECTANGLE if rounded else MSO_SHAPE.RECTANGLE
    sh = slide.shapes.add_shape(shape_type, x, y, w, h)
    if fill is not None:
        sh.fill.solid()
        sh.fill.fore_color.rgb = fill
    else:
        sh.fill.background()
    if line is not None:
        sh.line.color.rgb = line
        sh.line.width = Pt(line_pt)
    else:
        sh.line.fill.background()
    if rounded:
        sh.adjustments[0] = 0.06
    return sh


def add_text(slide, x, y, w, h, text, size=14, color=SLATE_DARK, bold=False, italic=False,
             align=PP_ALIGN.LEFT, font="Calibri", anchor=MSO_ANCHOR.TOP):
    tb = slide.shapes.add_textbox(x, y, w, h)
    tf = tb.text_frame
    tf.word_wrap = True
    tf.vertical_anchor = anchor
    tf.margin_left = Inches(0.04)
    tf.margin_right = Inches(0.04)
    tf.margin_top = Inches(0.02)
    tf.margin_bottom = Inches(0.02)
    p = tf.paragraphs[0]
    p.alignment = align
    r = p.add_run()
    r.text = text
    r.font.size = Pt(size)
    r.font.color.rgb = color
    r.font.bold = bold
    r.font.italic = italic
    r.font.name = font
    return tb


def add_bullets(slide, x, y, w, h, items: list[str], size=13, color=SLATE_DARK, space_after=6):
    tb = slide.shapes.add_textbox(x, y, w, h)
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = Inches(0.06)
    tf.margin_right = Inches(0.06)
    for i, item in enumerate(items):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.space_after = Pt(space_after)
        # Bold prefix before ':' if present
        if ":" in item and len(item.split(":")[0]) < 36:
            head, tail = item.split(":", 1)
            r0 = p.add_run()
            r0.text = f"▸ {head}:"
            r0.font.bold = True
            r0.font.size = Pt(size)
            r0.font.color.rgb = DARK_TEAL
            r0.font.name = "Calibri"
            r1 = p.add_run()
            r1.text = tail
            r1.font.size = Pt(size)
            r1.font.color.rgb = color
            r1.font.name = "Calibri"
        else:
            r = p.add_run()
            r.text = f"▸ {item}"
            r.font.size = Pt(size)
            r.font.color.rgb = color
            r.font.name = "Calibri"
    return tb


def draw_bacteria_motif(slide, cx: float, cy: float, scale: float = 1.0, light_on_dark: bool = True):
    """Draw decorative stylized Petri rings, bacilli, and diplococci using native shapes."""
    ring_c = MINT_GLOW if light_on_dark else MID_TEAL
    # Outer Petri ring
    r1 = slide.shapes.add_shape(MSO_SHAPE.OVAL, Inches(cx - 1.9 * scale), Inches(cy - 1.9 * scale),
                                Inches(3.8 * scale), Inches(3.8 * scale))
    r1.fill.background()
    r1.line.color.rgb = ring_c
    r1.line.width = Pt(1.8)
    # Inner ring
    r2 = slide.shapes.add_shape(MSO_SHAPE.OVAL, Inches(cx - 1.35 * scale), Inches(cy - 1.35 * scale),
                                Inches(2.7 * scale), Inches(2.7 * scale))
    r2.fill.background()
    r2.line.color.rgb = RGBColor(0x5E, 0xEA, 0xD4) if light_on_dark else BORDER
    r2.line.width = Pt(1.0)
    # Stylized bacillus rod
    rod = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(cx - 0.95 * scale), Inches(cy - 0.35 * scale),
                                 Inches(1.2 * scale), Inches(0.42 * scale))
    rod.rotation = -24
    rod.fill.solid()
    rod.fill.fore_color.rgb = MINT_GLOW if light_on_dark else MID_TEAL
    rod.line.fill.background()
    rod.adjustments[0] = 0.5
    # Diplococci cluster
    for dx, dy, sz, col in [
        (0.55, 0.35, 0.42, RGBColor(0x38, 0xBD, 0xF8)),
        (0.92, 0.55, 0.36, RGBColor(0x34, 0xD3, 0x99)),
        (0.42, -0.58, 0.28, RGBColor(0xFB, 0xBF, 0x24)),
        (-0.85, 0.72, 0.30, RGBColor(0xA7, 0xF3, 0xD0)),
    ]:
        c = slide.shapes.add_shape(MSO_SHAPE.OVAL, Inches(cx + dx * scale), Inches(cy + dy * scale),
                                   Inches(sz * scale), Inches(sz * scale))
        c.fill.solid()
        c.fill.fore_color.rgb = col
        c.line.fill.background()


def add_header(slide, section: str, title: str, page_num: int, total_pages: int):
    set_bg(slide, MINT_BG)
    # Top accent bar
    add_rect(slide, Inches(0), Inches(0), SLIDE_W, Inches(0.08), fill=MID_TEAL)
    add_rect(slide, Inches(0), Inches(0), Inches(3.2), Inches(0.08), fill=MINT_GLOW)
    # Section pill
    pill = add_rect(slide, Inches(0.55), Inches(0.24), Inches(2.5), Inches(0.3), fill=SOFT_GREEN, line=MID_TEAL, line_pt=0.75, rounded=True)
    add_text(slide, Inches(0.55), Inches(0.25), Inches(2.5), Inches(0.28), section.upper(),
             size=9.5, color=DARK_TEAL, bold=True, align=PP_ALIGN.CENTER, anchor=MSO_ANCHOR.MIDDLE)
    # Title
    add_text(slide, Inches(0.55), Inches(0.58), Inches(12.2), Inches(0.55), title,
             size=24, color=SLATE_DARK, bold=True)
    # Subtle divider
    add_rect(slide, Inches(0.55), Inches(1.16), Inches(12.2), Inches(0.02), fill=BORDER)
    # Footer
    add_rect(slide, Inches(0), Inches(7.14), SLIDE_W, Inches(0.36), fill=WHITE, line=BORDER, line_pt=0.5)
    add_text(slide, Inches(0.55), Inches(7.17), Inches(9.5), Inches(0.28),
             "MicrobiomePilot • 16S rRNA Multiverse Benchmarking & Interactive Dashboard  |  Laila9445/MicrobiomePilot",
             size=9, color=SLATE_MUTED)
    add_text(slide, Inches(11.6), Inches(7.17), Inches(1.2), Inches(0.28),
             f"Slide {page_num} / {total_pages}", size=9, color=DARK_TEAL, bold=True, align=PP_ALIGN.RIGHT)


def fit_image(slide, img_path: Path, x: float, y: float, max_w: float, max_h: float):
    """Place image centered inside (x, y, max_w, max_h) preserving exact aspect ratio."""
    with Image.open(img_path) as im:
        iw, ih = im.size
    ratio = min(max_w / iw, max_h / ih)
    w = iw * ratio
    h = ih * ratio
    ox = x + (max_w - w) / 2.0
    oy = y + (max_h - h) / 2.0
    return slide.shapes.add_picture(str(img_path), Inches(ox), Inches(oy), Inches(w), Inches(h))


def set_notes(slide, text: str):
    notes = slide.notes_slide
    notes.notes_text_frame.text = text


def add_table(slide, x, y, w, h, headers, rows, font_size=10.5):
    shape = slide.shapes.add_table(len(rows) + 1, len(headers), x, y, w, h)
    tbl = shape.table
    for c_idx, head in enumerate(headers):
        cell = tbl.cell(0, c_idx)
        cell.fill.solid()
        cell.fill.fore_color.rgb = DARK_TEAL
        p = cell.text_frame.paragraphs[0]
        p.alignment = PP_ALIGN.CENTER if c_idx > 0 else PP_ALIGN.LEFT
        r = p.add_run()
        r.text = str(head)
        r.font.size = Pt(font_size)
        r.font.bold = True
        r.font.color.rgb = WHITE
        r.font.name = "Calibri"
    for r_idx, row in enumerate(rows):
        bg = WHITE if r_idx % 2 == 0 else SOFT_GREEN
        for c_idx, val in enumerate(row):
            cell = tbl.cell(r_idx + 1, c_idx)
            cell.fill.solid()
            cell.fill.fore_color.rgb = bg
            p = cell.text_frame.paragraphs[0]
            p.alignment = PP_ALIGN.CENTER if c_idx > 0 else PP_ALIGN.LEFT
            r = p.add_run()
            r.text = str(val)
            r.font.size = Pt(font_size - 0.5)
            r.font.color.rgb = SLATE_DARK
            r.font.bold = (c_idx == 0)
            r.font.name = "Calibri"
    return shape


def make_figure_slide(prs, section, title, img_path: Path, bullets: list[str], callout: str, notes: str, page_num: int, total: int, side_panel: bool = True):
    s = prs.slides.add_slide(prs.slide_layouts[6])
    add_header(s, section, title, page_num, total)
    if side_panel:
        # Left card: image
        add_rect(s, Inches(0.5), Inches(1.32), Inches(8.65), Inches(5.6), fill=WHITE, line=BORDER, line_pt=1.0, rounded=True)
        fit_image(s, img_path, 0.62, 1.44, 8.41, 5.36)
        # Right card: interpretation
        add_rect(s, Inches(9.35), Inches(1.32), Inches(3.48), Inches(5.6), fill=WHITE, line=BORDER, line_pt=1.0, rounded=True)
        add_text(s, Inches(9.55), Inches(1.48), Inches(3.1), Inches(0.32), "KEY INTERPRETATION", size=10, color=MID_TEAL, bold=True)
        add_bullets(s, Inches(9.5), Inches(1.88), Inches(3.18), Inches(3.7), bullets, size=11.5, space_after=8)
        if callout:
            add_rect(s, Inches(9.52), Inches(5.65), Inches(3.12), Inches(1.05), fill=SOFT_GREEN, line=MID_TEAL, line_pt=0.8, rounded=True)
            add_text(s, Inches(9.64), Inches(5.73), Inches(2.88), Inches(0.88), callout, size=10.5, color=DARK_TEAL, bold=True, anchor=MSO_ANCHOR.MIDDLE)
    else:
        add_rect(s, Inches(0.5), Inches(1.3), Inches(12.33), Inches(4.55), fill=WHITE, line=BORDER, line_pt=1.0, rounded=True)
        fit_image(s, img_path, 0.62, 1.4, 12.09, 4.35)
        add_rect(s, Inches(0.5), Inches(6.0), Inches(12.33), Inches(0.95), fill=SOFT_GREEN, line=MID_TEAL, line_pt=0.9, rounded=True)
        add_bullets(s, Inches(0.68), Inches(6.08), Inches(11.95), Inches(0.8), bullets, size=11.5, space_after=2)
    set_notes(s, notes)
    add_fade_transition(s)
    return s


def make_section_divider(prs, num: str, title: str, subtitle: str, page_num: int, total: int):
    s = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(s, DARK_TEAL)
    draw_bacteria_motif(s, 10.6, 3.8, scale=1.15, light_on_dark=True)
    add_text(s, Inches(0.9), Inches(2.15), Inches(8.2), Inches(0.6), f"PART {num}", size=16, color=MINT_GLOW, bold=True)
    add_text(s, Inches(0.9), Inches(2.75), Inches(8.5), Inches(1.3), title, size=40, color=WHITE, bold=True)
    add_rect(s, Inches(0.9), Inches(4.15), Inches(2.4), Inches(0.06), fill=MINT_GLOW)
    add_text(s, Inches(0.9), Inches(4.4), Inches(7.8), Inches(1.0), subtitle, size=16, color=RGBColor(0xCC, 0xFB, 0xF1))
    add_text(s, Inches(11.6), Inches(6.95), Inches(1.2), Inches(0.3), f"{page_num} / {total}", size=10, color=MINT_GLOW, align=PP_ALIGN.RIGHT)
    add_fade_transition(s)
    return s


def build_deck():
    prs = Presentation()
    prs.slide_width = SLIDE_W
    prs.slide_height = SLIDE_H
    TOTAL = 27
    pn = 0

    # 1. TITLE SLIDE
    pn += 1
    s = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(s, DARK_TEAL)
    draw_bacteria_motif(s, 10.55, 3.65, scale=1.28, light_on_dark=True)
    add_rect(s, Inches(0.75), Inches(1.05), Inches(3.8), Inches(0.38), fill=MID_TEAL, line=MINT_GLOW, line_pt=1.0, rounded=True)
    add_text(s, Inches(0.75), Inches(1.07), Inches(3.8), Inches(0.34), "16S rRNA MULTIVERSE BENCHMARK", size=10.5, color=MINT_GLOW, bold=True, align=PP_ALIGN.CENTER, anchor=MSO_ANCHOR.MIDDLE)
    add_text(s, Inches(0.75), Inches(1.65), Inches(8.1), Inches(1.5), "MicrobiomePilot\n16S Multiverse & Dashboard", size=38, color=WHITE, bold=True)
    add_text(s, Inches(0.75), Inches(3.25), Inches(7.5), Inches(0.9),
             "End-to-End Benchmarking of Sequence Processing, Dual Taxonomy, Differential Abundance, Mock-12 Ground Truth & an Interactive Bacteria-Themed Dashboard GUI",
             size=15, color=RGBColor(0xCC, 0xFB, 0xF1))
    add_rect(s, Inches(0.75), Inches(4.35), Inches(7.2), Inches(0.04), fill=MINT_GLOW)
    add_text(s, Inches(0.75), Inches(4.55), Inches(7.2), Inches(0.3), "PROJECT TEAM", size=10.5, color=MINT_GLOW, bold=True)
    for i, (name, sid) in enumerate(TEAM):
        cx = 0.75 + (i % 2) * 3.65
        cy = 4.95 + (i // 2) * 0.72
        add_rect(s, Inches(cx), Inches(cy), Inches(3.45), Inches(0.58), fill=RGBColor(0x09, 0x62, 0x4A), line=MINT_GLOW, line_pt=0.75, rounded=True)
        add_text(s, Inches(cx + 0.14), Inches(cy + 0.06), Inches(3.2), Inches(0.28), name, size=13, color=WHITE, bold=True)
        add_text(s, Inches(cx + 0.14), Inches(cy + 0.30), Inches(3.2), Inches(0.22), f"ID: {sid}", size=10, color=MINT_GLOW)
    add_text(s, Inches(0.75), Inches(6.72), Inches(11.8), Inches(0.35),
             "Repository: github.com/Laila9445/MicrobiomePilot   •   December 2026   •   Stage 1 Benchmark & Stage 2 Dashboard  •  Stage 3 AI Agent (Future Work)",
             size=10, color=RGBColor(0x99, 0xF6, 0xE4))
    add_fade_transition(s)
    set_notes(s, "Welcome! Today we present MicrobiomePilot — a complete 16S rRNA multiverse benchmarking framework paired with an interactive bacteria-themed dashboard GUI (autonomous AI agent planned as Stage 3 future work).")

    # 2. INTRODUCTION & PROBLEM
    pn += 1
    s = prs.slides.add_slide(prs.slide_layouts[6])
    add_header(s, "Introduction", "Why 16S rRNA Microbiome Studies Need Multiverse Benchmarking", pn, TOTAL)
    cards = [
        ("THE REPRODUCIBILITY CRISIS", IBD_CORAL, [
            "Different tools yield different biological answers on the exact same FASTQ reads.",
            "Pipeline choices (ASV vs OTU vs ZOTU) alter feature richness by nearly 3×.",
            "Database updates (SILVA v138.2 vs GTDB r232) split genera and shift names.",
            "DA methods disagree sharply — from 0 hits (ALDEx2) to 46 raw hits (ANCOM-BC2)."
        ]),
        ("OUR SOLUTION: MICROBIOMEPILOT", MID_TEAL, [
            "Run ALL compatible combinations on identical QC-validated datasets (4×2×6 = 48).",
            "Anchor accuracy with a Mock-12 ground-truth community (27 known strains).",
            "Explicitly test confounding (Age, Sex, Study Center) & sparse-count artefacts.",
            "Present verified results in an interactive bacteria-themed benchmarking dashboard (AI agent planned as Stage 3 future work)."
        ]),
    ]
    for idx, (hdr, col, pts) in enumerate(cards):
        cx = 0.55 + idx * 6.2
        add_rect(s, Inches(cx), Inches(1.42), Inches(5.95), Inches(4.2), fill=WHITE, line=BORDER, line_pt=1.2, rounded=True)
        add_rect(s, Inches(cx), Inches(1.42), Inches(5.95), Inches(0.55), fill=col, rounded=False)
        add_text(s, Inches(cx + 0.2), Inches(1.5), Inches(5.5), Inches(0.38), hdr, size=12.5, color=WHITE, bold=True, anchor=MSO_ANCHOR.MIDDLE)
        add_bullets(s, Inches(cx + 0.2), Inches(2.2), Inches(5.55), Inches(3.2), pts, size=13.5, space_after=12)
    # KPI strip
    kpis = [("4", "Sequence Processors\nDADA2 • Mothur • Deblur • UNOISE3"), ("2", "Taxonomy Databases\nSILVA v138.2 • GTDB r232"),
            ("6", "DA Methods\nALDEx2 • ANCOM-BC2 • DESeq2\nLinDA • MaAsLin2 • LEfSe"), ("48", "Core Multiverse Combos\n+ 24 Sensitivity Runs")]
    for i, (num, lbl) in enumerate(kpis):
        kx = 0.55 + i * 3.1
        add_rect(s, Inches(kx), Inches(5.88), Inches(2.88), Inches(1.05), fill=SOFT_GREEN, line=MID_TEAL, line_pt=0.9, rounded=True)
        add_text(s, Inches(kx + 0.14), Inches(5.95), Inches(0.9), Inches(0.88), num, size=32, color=DARK_TEAL, bold=True, align=PP_ALIGN.CENTER, anchor=MSO_ANCHOR.MIDDLE)
        add_text(s, Inches(kx + 1.05), Inches(6.0), Inches(1.72), Inches(0.82), lbl, size=9.5, color=SLATE_DARK, anchor=MSO_ANCHOR.MIDDLE)
    add_fade_transition(s)

    # 3. 3-STAGE ARCHITECTURE
    pn += 1
    s = prs.slides.add_slide(prs.slide_layouts[6])
    add_header(s, "Architecture", "Three-Stage Roadmap — Benchmark, Dashboard GUI & Future Agent", pn, TOTAL)
    stages = [
        ("STAGE 1  •  DONE", "Automated Benchmark Engine", DARK_TEAL,
         ["12 modular Python scripts (workflow/*.py)", "Hash-based caching (.mm_cache.json)", "48-row compatibility registry", "Executed Jupyter notebook & 18-page PDF"]),
        ("STAGE 2  •  DONE", "Interactive Dashboard GUI", MID_TEAL,
         ["Bacteria-themed multi-page web dashboard", "Cohort-70 & Mock-12 visual labs", "Interactive 48-combo DA filtering", "Zero-install HTML & local Streamlit GUI"]),
        ("STAGE 3  •  PLANNED", "Autonomous AI Agent (Future)", SLATE_MUTED,
         ["LLM-driven natural-language planner", "Inspired by MicroBioAgent (HKBU, 2026)", "Automated mid-run hypothesis revision", "Not yet deployed — planned future work"]),
    ]
    for i, (st, ttl, col, pts) in enumerate(stages):
        sx = 0.55 + i * 4.18
        add_rect(s, Inches(sx), Inches(1.55), Inches(3.85), Inches(4.5), fill=WHITE, line=col, line_pt=1.8, rounded=True)
        add_rect(s, Inches(sx), Inches(1.55), Inches(3.85), Inches(0.85), fill=col)
        add_text(s, Inches(sx + 0.15), Inches(1.62), Inches(3.55), Inches(0.28), st, size=10.5, color=MINT_GLOW if i < 2 else RGBColor(0xE2, 0xE8, 0xF0), bold=True, align=PP_ALIGN.CENTER)
        add_text(s, Inches(sx + 0.15), Inches(1.90), Inches(3.55), Inches(0.42), ttl, size=15, color=WHITE, bold=True, align=PP_ALIGN.CENTER)
        add_bullets(s, Inches(sx + 0.2), Inches(2.65), Inches(3.45), Inches(2.9), pts, size=12.5, space_after=11)
        if i < 2:
            arr = s.shapes.add_shape(MSO_SHAPE.RIGHT_ARROW, Inches(sx + 3.89), Inches(3.55), Inches(0.26), Inches(0.38))
            arr.fill.solid(); arr.fill.fore_color.rgb = MINT_GLOW; arr.line.fill.background()
    add_rect(s, Inches(0.55), Inches(6.25), Inches(12.2), Inches(0.68), fill=SOFT_GREEN, line=MID_TEAL, line_pt=0.9, rounded=True)
    add_text(s, Inches(0.75), Inches(6.35), Inches(11.8), Inches(0.48),
             "Status Transparency:  Stages 1 & 2 (benchmark engine + interactive Dashboard GUI) are complete & verified locally. Stage 3 (autonomous AI agent) is planned future work — no patient FASTQ ever leaves disk.",
             size=11.5, color=DARK_TEAL, bold=True, anchor=MSO_ANCHOR.MIDDLE)
    add_fade_transition(s)

    # 4. DATASETS & GUARDRAILS
    pn += 1
    s = prs.slides.add_slide(prs.slide_layouts[6])
    add_header(s, "Datasets", "Study Cohorts, Ground-Truth Mock Community & Safety Guardrails", pn, TOTAL)
    add_table(s, Inches(0.55), Inches(1.48), Inches(12.2), Inches(2.65),
              ["Dataset", "Role", "Samples & Structure", "Key Details", "Status"],
              [
                  ["cohort_70", "Main biological discovery", "70 samples (140 paired FASTQs)", "50 IBD (32 CD + 18 UC) vs 20 Control; 4 centers", "DONE"],
                  ["pilot_24", "Development & debug subset", "24 samples (rows 1–24)", "Balanced: 8 CD / 8 UC / 8 Control (dedup verified)", "DONE"],
                  ["mock_12 (Extreme.1)", "Technical ground truth", "1 deep sample (2,040,485 pairs)", "27 known bacterial strains (11 genera); NO disease DA", "DONE (3×2)"],
                  ["unfiltered_176 / 178", "Negative guardrail checks", "Repeated subjects / mismatches", "Verified via 6/6 automated guardrail tests", "PASS (6/6)"],
              ], font_size=11)
    add_text(s, Inches(0.55), Inches(4.4), Inches(12.2), Inches(0.35), "AUTOMATED INPUT GUARDRAILS (tests/test_input_guardrails.py — 6 / 6 PASS)", size=11, color=DARK_TEAL, bold=True)
    guards = ["Valid Baseline", "Duplicate Sample IDs", "Repeated Subject IDs", "Missing FASTQ Paths", "Metadata ↔ Manifest Mismatch", "Mock Disease-DA Block"]
    for i, g in enumerate(guards):
        gx = 0.55 + (i % 3) * 4.14
        gy = 4.82 + (i // 3) * 0.92
        add_rect(s, Inches(gx), Inches(gy), Inches(3.92), Inches(0.72), fill=WHITE, line=MID_TEAL, line_pt=1.0, rounded=True)
        add_text(s, Inches(gx + 0.16), Inches(gy + 0.08), Inches(3.6), Inches(0.56), f"✅  {g}\n      Status: PASS", size=11.5, color=DARK_TEAL, bold=True, anchor=MSO_ANCHOR.MIDDLE)
    add_fade_transition(s)

    # 5. WORKFLOW & QC ROUTING
    pn += 1
    s = prs.slides.add_slide(prs.slide_layouts[6])
    add_header(s, "Workflow & QC", "End-to-End Benchmarking Workflow & Smart QC Routing", pn, TOTAL)
    steps_w = ["1. Input\nGuardrails", "2. QC\nRouting", "3. Sequence\nProcessing", "4. SILVA &\nGTDB Tax.", "5. Mock-12\nCalibration", "6. DA Grid\n(48 + Adj.)", "7. 17 Plots\n& Critic", "8. Dashboard\n& Reports"]
    for i, st in enumerate(steps_w):
        sx = 0.52 + i * 1.56
        col = DARK_TEAL if i % 2 == 0 else MID_TEAL
        add_rect(s, Inches(sx), Inches(1.48), Inches(1.38), Inches(0.95), fill=col, rounded=True)
        add_text(s, Inches(sx + 0.04), Inches(1.52), Inches(1.3), Inches(0.86), st, size=10.5, color=WHITE, bold=True, align=PP_ALIGN.CENTER, anchor=MSO_ANCHOR.MIDDLE)
        if i < len(steps_w) - 1:
            ar = s.shapes.add_shape(MSO_SHAPE.RIGHT_ARROW, Inches(sx + 1.4), Inches(1.83), Inches(0.14), Inches(0.24))
            ar.fill.solid(); ar.fill.fore_color.rgb = MINT_GLOW; ar.line.fill.background()
    add_table(s, Inches(0.55), Inches(2.75), Inches(7.1), Inches(2.6),
              ["Dataset", "Input Stage", "QC Routing Status", "Samples"],
              [
                  ["cohort_70", "raw", "PROCESS_REQUIRED", "70"],
                  ["cohort_70", "trimmed", "PASS_UNCHANGED", "70"],
                  ["mock_12", "raw", "PROCESS_REQUIRED", "1"],
                  ["mock_12", "trimmed", "PASS_UNCHANGED", "1"],
                  ["mock_12", "trimmomatic_paired", "PROCESS_REQUIRED", "1"],
              ], font_size=11)
    add_rect(s, Inches(7.92), Inches(2.75), Inches(4.85), Inches(2.6), fill=WHITE, line=BORDER, line_pt=1.0, rounded=True)
    add_text(s, Inches(8.15), Inches(2.92), Inches(4.4), Inches(0.32), "MOCK-12 TRIMMOMATIC & FASTQC AUDIT", size=10.5, color=MID_TEAL, bold=True)
    add_bullets(s, Inches(8.12), Inches(3.3), Inches(4.48), Inches(1.9), [
        "Pairs Retained: 2,012,642 (98.64% of raw)",
        "Ambiguous N Bases: 0 across sampled 50k reads",
        "V4 Overlap ≥20 bp: 86.41% of trimmed pairs",
        "Pipeline Trim: 1,340,061 pairs (65.67% retained)",
    ], size=11.5, space_after=8)
    add_rect(s, Inches(0.55), Inches(5.65), Inches(12.2), Inches(1.12), fill=SOFT_AMBER, line=AMBER, line_pt=1.0, rounded=True)
    add_text(s, Inches(0.75), Inches(5.78), Inches(11.8), Inches(0.86),
             "Key Engineering Fixes Applied:  (1) Stripped SRA .1/.2 read suffixes on @headers & repeated IDs on Trimmomatic +lines — eliminated mothur v1.48.5 SIGSEGV completely.   (2) Added split.abund(cutoff=1) for deep single-sample Mothur.   (3) Fixed ALDEx2/LEfSe IBD label mapping & single-sample DADA2 error-learning checkpoints.",
             size=11.5, color=SLATE_DARK, anchor=MSO_ANCHOR.MIDDLE)
    add_fade_transition(s)

    # SECTION DIVIDER: PART 1
    pn += 1
    make_section_divider(prs, "1", "Sequence Processing &\nMock-12 Ground Truth",
                         "Evaluating DADA2, Mothur, Deblur & UNOISE3 on Cohort-70 and Mock-12 (Both Trimming Strategies & Both Taxonomy Databases).", pn, TOTAL)

    # 6. AREA A: bench_01
    pn += 1
    make_figure_slide(prs, "Area A • Cohort-70", "Cohort-70 Sequence Processing Overview (n = 70 Samples)",
                      FIG_B / "bench_01_seq_processing_overview.png",
                      ["DADA2: Highest read retention (90.72%) and 3,605 ASVs (266 ≥10% prev.).",
                       "UNOISE3: Most compact raw set (1,361 ZOTUs), yet MOST tested DA features (607 ≥10% prev.).",
                       "Mothur: 2,772 OTUs, 86.09% retention, 362 features ≥10% prev.",
                       "Deblur: Fixed 230 bp ESVs (1,816), lowest retention (60.08%), 321 ≥10% prev."],
                      "Takeaway: DADA2 leads in retention; UNOISE3 yields the densest core feature table.",
                      "All 4 Cohort-70 feature tables share identical 70 matched sample IDs.", pn, TOTAL, side_panel=False)

    # 7. AREA B: bench_02 (3x2 Mock-12 Recovery)
    pn += 1
    make_figure_slide(prs, "Area B • Mock-12", "Complete 3×2 Full-Depth Mock-12 Sequence Recovery Benchmark",
                      FIG_B / "bench_02_mock12_recovery.png",
                      ["All 6 runs recover 99.91%–99.985% exact reads (vsearch --strand both).",
                       "Trimmomatic retains +20.6% to +30.8% MORE reads on every pipeline.",
                       "DADA2 (Trimmomatic): 19 ASVs, 17 exact, ONLY 1 unmatched (0.015% reads)!",
                       "Mothur (Trimmed): 99.985% exact reads (35 OTUs vs 528 un-filtered subsampled OTUs)."],
                      "Best precision: DADA2 (Trimmomatic) — 1.71M reads, 1 unmatched ASV.",
                      "Deblur fresh Mock-12 is documented as NOT_SUPPORTED (isolated Python 3.8 CLI).", pn, TOTAL, side_panel=False)

    # 8. AREA B: bench_03 (Taxonomy Accuracy)
    pn += 1
    make_figure_slide(prs, "Area B • Taxonomy", "Mock-12 Taxonomy Accuracy: SILVA v138.2 vs GTDB r232 (12/12 Runs)",
                      FIG_B / "bench_03_mock12_taxonomy_accuracy.png",
                      ["Synonym-aware read-weighted accuracy: 99.91%–99.98% across ALL 12 combos!",
                       "Best F1: DADA2 (Trimmed) + SILVA v138.2 = 0.818 (9/11 genera).",
                       "Highest Precision: DADA2 (Trimmomatic) + SILVA = 1.000 (0 false positives).",
                       "Strict GTDB (~57–59%) vs SILVA (~95–96%) reflects modern genus splits (Phocaeicola↔Bacteroides, Specibacter↔Paraprevotella, Segatella↔Prevotella)."],
                      "Always harmonize nomenclature when comparing SILVA and GTDB.",
                      "All 12 Mock-12 taxonomy tables are saved in results/taxonomy/mock_12/.", pn, TOTAL, side_panel=False)

    # 9. AREA B: bench_05 (Confusion Matrices)
    pn += 1
    make_figure_slide(prs, "Area B • Confusion Matrix", "Mock-12 Genus Confusion Matrices & Per-Genus Detection Matrix",
                      FIG_B / "bench_05_mock12_confusion_matrices.png",
                      ["DADA2 (Trimmed) SILVA: TP=9, FN=2, FP=2, TN=37 (balanced precision & recall).",
                       "DADA2 (Trimmomatic) SILVA: TP=5, FN=6, FP=0, TN=39 (zero false positives!).",
                       "Mothur (Trimmed) SILVA: TP=9, FN=2, FP=6, TN=33 (higher FP tail).",
                       "Core genera (Bacteroides, Clostridium, Coprococcus, Parabacteroides, Roseburia) hit 12/12."],
                      "Zero false positives with DADA2 (Trimmomatic) + SILVA v138.2.",
                      "Bottom heatmap maps all 11 expected Mock-12 genera across all 12 pipeline × trim × DB runs.", pn, TOTAL, side_panel=False)

    # SECTION DIVIDER: PART 2
    pn += 1
    make_section_divider(prs, "2", "Cohort-70 Community Structure\n& Diversity Stability",
                         "CLR-PCA, PERMANOVA Confounding Analysis, Alpha/Beta Diversity & Top 25 Genera Profile.", pn, TOTAL)

    # 10. bench_04 (CLR-PCA + PERMANOVA)
    pn += 1
    make_figure_slide(prs, "Cohort-70 • PCA", "CLR-PCA Across All 4 Pipelines — Study Center vs Disease Subtype",
                      FIG_B / "bench_04_pca_cohort70_all_pipelines.png",
                      ["Consistent finding across ALL 4 sequence processors independently!",
                       "PERMANOVA Subtype R² = 0.039–0.042 (p = 0.015–0.030).",
                       "PERMANOVA Center R² = 0.061–0.069 (p = 0.005).",
                       "Study Center explains 1.49×–1.65× MORE variance than Disease Subtype.",
                       "Visual proof that center-adjusted DA models are mandatory in this cohort."],
                      "Center Effect = 1.49× to 1.65× stronger than Subtype!",
                      "Aitchison distance (Euclidean on CLR) computed on ≥10% prevalence features.", pn, TOTAL, side_panel=True)

    # 11. bench_07 (Alpha Diversity)
    pn += 1
    make_figure_slide(prs, "Cohort-70 • Alpha", "Alpha Diversity Across All 4 Pipelines (Control vs CD vs UC)",
                      FIG_B / "bench_07_alpha_diversity.png",
                      ["Crohn's Disease (CD) consistently shows lower median richness across all 4 pipelines.",
                       "Observed richness Kruskal-Wallis: Deblur p=0.040, DADA2 p=0.050, Mothur p=0.100, UNOISE3 p=0.139.",
                       "Shannon & Simpson remain directionally consistent without extreme divergence."],
                      "Consistent IBD-associated richness dip (strongest in CD).",
                      "Computed on full unrarefied sample count matrices across all 70 matched samples.", pn, TOTAL, side_panel=False)

    # 12. bench_08 (Beta Diversity)
    pn += 1
    make_figure_slide(prs, "Cohort-70 • Beta", "Cross-Pipeline Beta-Diversity Stability (Bray-Curtis, 2,415 Pairs)",
                      FIG_B / "bench_08_beta_diversity_concordance.png",
                      ["DADA2 vs Deblur: Mantel-style Pearson r = 0.984 (near-identical geometry!).",
                       "Deblur vs UNOISE3: r = 0.968  |  DADA2 vs UNOISE3: r = 0.938.",
                       "DADA2 vs Mothur: r = 0.877  |  Mothur vs UNOISE3: r = 0.795."],
                      "Denoisers agree tightly (r = 0.94–0.98); OTU clustering diverges mildly.",
                      "All pairwise Bray-Curtis dissimilarities computed across 70×69/2 = 2,415 sample pairs.", pn, TOTAL, side_panel=False)

    # 13. bench_06 (Top 25 Genera Heatmap)
    pn += 1
    make_figure_slide(prs, "Cohort-70 • Heatmap", "Top 25 Genera Relative Abundance Heatmap (DADA2 + SILVA v138.2)",
                      FIG_B / "bench_06_top25_genera_heatmap.png",
                      ["Ward-clustered row Z-scores (log₁₀ % relative abundance) across all 70 samples.",
                       "Top annotation bars clearly separate Disease Subtype (top) and Study Center (bottom).",
                       "Highlights elevated pathobiont signals (Fusobacterium, Escherichia-Shigella, Haemophilus) and depleted Lachnospiraceae clusters across subjects."],
                      "Individual heterogeneity + center structure visible across all 70 samples.",
                      "Generated from standardized DADA2 count matrix and SILVA v138.2 taxonomy.", pn, TOTAL, side_panel=False)

    # SECTION DIVIDER: PART 3
    pn += 1
    make_section_divider(prs, "3", "Differential Abundance\nMultiverse (48 / 48 Complete)",
                         "Comparing 6 Statistical Methods × 4 Sequence Processors × 2 Taxonomies + Covariate & Subtype Sensitivity.", pn, TOTAL)

    # 14. da_01 (48-combo Heatmap)
    pn += 1
    make_figure_slide(prs, "Area C • 48 Combos", "All 48 Differential Abundance Combinations (IBD 50 vs Control 20)",
                      FIG_D / "da_01_48combo_heatmap.png",
                      ["ALDEx2 & sensitivity-filtered ANCOM-BC2: 0 robust unadjusted hits across all 4 pipelines.",
                       "DESeq2: 0–12 hits (Mothur 12, UNOISE3 6, DADA2 1, Deblur 0).",
                       "LinDA: 1 hit in Mothur, Deblur & UNOISE3; MaAsLin2: 1 hit in Mothur.",
                       "Raw ANCOM-BC2 drops from 15–46 hits down to 0 after sensitivity filtering!"],
                      "Sensitivity filtering removes virtually all unadjusted ANCOM-BC2 calls.",
                      "LEfSe reports exploratory LDA clades without FDR correction.", pn, TOTAL, side_panel=False)

    # 15. da_02 (Volcano Grid)
    pn += 1
    make_figure_slide(prs, "Area C • Volcanos", "Multi-Pipeline Volcano Grid (4 Sequence Processors × 5 q-Value Methods)",
                      FIG_D / "da_02_volcano_grid.png",
                      ["Visualizes effect size (+ higher in IBD) vs −log₁₀(q) across 20 method × pipeline cells.",
                       "Consistent depleted signal around −2 to −3 log₂FC (Anthropogastromicrobium) in LinDA & MaAsLin2.",
                       "Extreme DESeq2 hits (|eff| > 12 clipped) clearly annotated for sparse-count caution."],
                      "Always inspect raw effect distributions alongside q-value counts.",
                      "Red = higher in IBD (q<0.05); Blue = higher in Control (q<0.05).", pn, TOTAL, side_panel=False)

    # 16. da_03 (LEfSe)
    pn += 1
    make_figure_slide(prs, "Area C • LEfSe", "Exploratory LEfSe Biomarkers — SILVA v138.2 & GTDB r232",
                      FIG_D / "da_03_lefse_lda_silva_gtdb.png",
                      ["Top 12 clades by |LDA score| per sequence processor and taxonomy database.",
                       "Shows recurring Control-enriched Lachnospiraceae/Fusicatenibacter clades and IBD-enriched pathobiont lineages.",
                       "Because LEfSe applies NO multiple-testing correction, treat all clades as exploratory hypotheses."],
                      "Exploratory hypothesis generator — verify with FDR-aware methods.",
                      "Red bars = enriched in IBD; Blue bars = enriched in Control.", pn, TOTAL, side_panel=True)

    # 17. da_04 & da_07 (Side-by-side: Concordance + DESeq2 Sparse Diagnostics)
    pn += 1
    s = prs.slides.add_slide(prs.slide_layouts[6])
    add_header(s, "Area C • Diagnostics", "Effect-Size Concordance & DESeq2 Sparse-Count Diagnostics", pn, TOTAL)
    add_rect(s, Inches(0.5), Inches(1.32), Inches(6.05), Inches(4.8), fill=WHITE, line=BORDER, line_pt=1.0, rounded=True)
    fit_image(s, FIG_D / "da_04_method_concordance_matrix.png", 0.6, 1.42, 5.85, 4.6)
    add_rect(s, Inches(6.78), Inches(1.32), Inches(6.05), Inches(4.8), fill=WHITE, line=BORDER, line_pt=1.0, rounded=True)
    fit_image(s, FIG_D / "da_07_deseq2_fc_diagnostics.png", 6.88, 1.42, 5.85, 4.6)
    add_rect(s, Inches(0.5), Inches(6.25), Inches(12.33), Inches(0.68), fill=SOFT_AMBER, line=AMBER, line_pt=0.9, rounded=True)
    add_text(s, Inches(0.72), Inches(6.34), Inches(11.9), Inches(0.5),
             "Key Diagnostic Insight:  Effect-size rankings correlate across compositional methods (left), while DESeq2's largest |log₂FC| > 10 hits cluster at sparse sample prevalence (right) and must be flagged as artefact risks.",
             size=11.5, color=SLATE_DARK, bold=True, anchor=MSO_ANCHOR.MIDDLE)
    add_fade_transition(s)

    # 18. da_05 (Adjusted & Subtype Sensitivity)
    pn += 1
    make_figure_slide(prs, "Area C • Sensitivity", "Covariate Adjustment & CD/UC Subtype Sensitivity Heatmaps",
                      FIG_D / "da_05_adjusted_subtype_sensitivity.png",
                      ["Adding Study Center dramatically shifts raw ANCOM-BC2, DESeq2 & MaAsLin2 counts.",
                       "NEW (commit 2453750): UNOISE3 ANCOM-BC2 IBD_adjusted_center reveals 2 ROBUST hits (passed_ss=TRUE)!",
                       "  • Zotu_1272: Agathobacter / Roseburia (q=0.0129, lfc=-1.83)",
                       "  • Zotu_251: Blautia / Blautia_A acetigignens (q=0.0309, lfc=-4.79)"],
                      "Adjusting for Center unveils 2 robust IBD-depleted Lachnospiraceae hits!",
                      "Only 2 blank cells remain (UNOISE3 ANCOM-BC2 CD/UC center-adjusted, >10 min timeout).", pn, TOTAL, side_panel=True)

    # 19. da_06 (Genus Consensus) & da_08 (ANCOM-BC2 Filter)
    pn += 1
    s = prs.slides.add_slide(prs.slide_layouts[6])
    add_header(s, "Area C • Consensus", "Cross-Pipeline Genus Consensus & ANCOM-BC2 Filter Impact", pn, TOTAL)
    add_rect(s, Inches(0.5), Inches(1.32), Inches(6.45), Inches(4.8), fill=WHITE, line=BORDER, line_pt=1.0, rounded=True)
    fit_image(s, FIG_D / "da_06_genus_consensus_bubble.png", 0.6, 1.42, 6.25, 4.6)
    add_rect(s, Inches(7.12), Inches(1.32), Inches(5.71), Inches(4.8), fill=WHITE, line=BORDER, line_pt=1.0, rounded=True)
    fit_image(s, FIG_D / "da_08_ancombc2_sensitivity_filter.png", 7.22, 1.42, 5.51, 4.6)
    add_rect(s, Inches(0.5), Inches(6.25), Inches(12.33), Inches(0.68), fill=SOFT_GREEN, line=MID_TEAL, line_pt=0.9, rounded=True)
    add_text(s, Inches(0.72), Inches(6.34), Inches(11.9), Inches(0.5),
             "Strongest Cross-Pipeline Signal:  Anthropogastromicrobium (GTDB) / Lachnospiraceae ND3007 group (SILVA) is reproducibly depleted in IBD across Mothur, Deblur & UNOISE3.  ANCOM-BC2's sensitivity filter removes 95–100% of raw unadjusted hits.",
             size=11.5, color=DARK_TEAL, bold=True, anchor=MSO_ANCHOR.MIDDLE)
    add_fade_transition(s)

    # 20. MASTER SCORECARD (bench_09)
    pn += 1
    make_figure_slide(prs, "Synthesis", "Master Benchmarking Summary Scorecard (Cohort-70 & Mock-12)",
                      FIG_B / "bench_09_master_benchmark_scorecard.png",
                      ["Winner — Accuracy & Precision: DADA2 + SILVA v138.2 (90.72% retention, 82.1% exact Mock-12 ratio, F1=0.818).",
                       "Runner-Up: UNOISE3 (88.99% retention, 607 ≥10% prev. features, 2 robust center-adjusted ANCOM-BC2 hits).",
                       "Mothur: 99.985% exact Mock-12 reads after header fix + split.abund=1, more low-abundance unmatched OTUs.",
                       "Deblur: Tightest beta-diversity match to DADA2 (r=0.984); fresh Mock-12 = N/S (Py 3.8)."],
                      "Best Overall: DADA2 + SILVA v138.2 + Center-Adjusted ANCOM-BC2 / LinDA",
                      "Raw verified metrics shown inside every cell; colors scaled 0 (lowest) to 1 (highest) per row.", pn, TOTAL, side_panel=True)

    # 24. STAGE 2 DASHBOARD GUI — OVERVIEW & COHORT-70 LAB (Real Screenshots)
    pn += 1
    s = prs.slides.add_slide(prs.slide_layouts[6])
    add_header(s, "Stage 2 • Dashboard GUI", "Interactive Dashboard GUI — Overview & Cohort-70 Lab", pn, TOTAL)
    # Left screenshot card: Overview
    add_rect(s, Inches(0.48), Inches(1.32), Inches(6.05), Inches(4.55), fill=WHITE, line=MID_TEAL, line_pt=1.2, rounded=True)
    fit_image(s, FIG_GUI / "gui_01_overview.png", 0.56, 1.40, 5.89, 4.02)
    add_rect(s, Inches(0.48), Inches(5.48), Inches(6.05), Inches(0.42), fill=SOFT_GREEN)
    add_text(s, Inches(0.58), Inches(5.52), Inches(5.85), Inches(0.34),
             "Overview & 8-Stage Pipeline Map — Status badges, click-to-inspect scripts & KPI alerts",
             size=9.5, color=DARK_TEAL, bold=True, align=PP_ALIGN.CENTER, anchor=MSO_ANCHOR.MIDDLE)
    # Right screenshot card: Cohort-70 Lab
    add_rect(s, Inches(6.78), Inches(1.32), Inches(6.05), Inches(4.55), fill=WHITE, line=MID_TEAL, line_pt=1.2, rounded=True)
    fit_image(s, FIG_GUI / "gui_02_cohort70.png", 6.86, 1.40, 5.89, 4.02)
    add_rect(s, Inches(6.78), Inches(5.48), Inches(6.05), Inches(0.42), fill=SOFT_GREEN)
    add_text(s, Inches(6.88), Inches(5.52), Inches(5.85), Inches(0.34),
             "Cohort-70 Lab — PERMANOVA Center vs Subtype bars & Bray-Curtis concordance matrix",
             size=9.5, color=DARK_TEAL, bold=True, align=PP_ALIGN.CENTER, anchor=MSO_ANCHOR.MIDDLE)
    # Bottom explanatory bar
    add_rect(s, Inches(0.48), Inches(6.05), Inches(12.35), Inches(0.90), fill=SOFT_GREEN, line=DARK_TEAL, line_pt=0.9, rounded=True)
    add_text(s, Inches(0.68), Inches(6.14), Inches(11.95), Inches(0.72),
             "Real Browser Screenshots — Interactive Local Dashboard GUI:  Delivered as both a zero-install HTML dashboard (docs/MicrobiomePilot_Agent_GUI.html) and a local Streamlit web app (app/streamlit_app.py).  Note: We do NOT deploy an autonomous AI agent yet — the AI agent is planned as Stage 3 (Future Work).",
             size=11, color=DARK_TEAL, bold=True, anchor=MSO_ANCHOR.MIDDLE)
    set_notes(s, "These are actual browser screenshots of the MicrobiomePilot interactive dashboard GUI — Overview tab (left) and Cohort-70 Lab tab (right). The autonomous AI agent is planned as Stage 3 future work.")
    add_fade_transition(s)

    # 25. STAGE 2 DASHBOARD GUI — MOCK-12 & DA MULTIVERSE EXPLORER (Real Screenshots)
    pn += 1
    s = prs.slides.add_slide(prs.slide_layouts[6])
    add_header(s, "Stage 2 • Dashboard GUI", "Interactive Dashboard GUI — Mock-12 Lab & DA Multiverse Explorer", pn, TOTAL)
    # Left screenshot card: Mock-12
    add_rect(s, Inches(0.48), Inches(1.32), Inches(6.05), Inches(4.55), fill=WHITE, line=MID_TEAL, line_pt=1.2, rounded=True)
    fit_image(s, FIG_GUI / "gui_03_mock12.png", 0.56, 1.40, 5.89, 4.02)
    add_rect(s, Inches(0.48), Inches(5.48), Inches(6.05), Inches(0.42), fill=SOFT_GREEN)
    add_text(s, Inches(0.58), Inches(5.52), Inches(5.85), Inches(0.34),
             "Mock-12 Ground-Truth Lab — 3×2 recovery table & interactive genus confusion matrix",
             size=9.5, color=DARK_TEAL, bold=True, align=PP_ALIGN.CENTER, anchor=MSO_ANCHOR.MIDDLE)
    # Right screenshot card: DA Multiverse
    add_rect(s, Inches(6.78), Inches(1.32), Inches(6.05), Inches(4.55), fill=WHITE, line=MID_TEAL, line_pt=1.2, rounded=True)
    fit_image(s, FIG_GUI / "gui_04_da_multiverse.png", 6.86, 1.40, 5.89, 4.02)
    add_rect(s, Inches(6.78), Inches(5.48), Inches(6.05), Inches(0.42), fill=SOFT_GREEN)
    add_text(s, Inches(6.88), Inches(5.52), Inches(5.85), Inches(0.34),
             "DA Multiverse (48/48) — Live filtering by sequence processor & taxonomy database",
             size=9.5, color=DARK_TEAL, bold=True, align=PP_ALIGN.CENTER, anchor=MSO_ANCHOR.MIDDLE)
    # Bottom explanatory bar
    add_rect(s, Inches(0.48), Inches(6.05), Inches(12.35), Inches(0.90), fill=SOFT_GREEN, line=DARK_TEAL, line_pt=0.9, rounded=True)
    add_text(s, Inches(0.68), Inches(6.14), Inches(11.95), Inches(0.72),
             "Interactive Exploration & Reproducibility:  Users can filter all 48 DA combinations, switch Mock-12 confusion matrices (DADA2, Mothur, UNOISE3), and inspect Cohort-70 PERMANOVA & Bray-Curtis metrics locally with zero patient data leaving the machine.   Launch locally:  py -m streamlit run app/streamlit_app.py",
             size=11, color=DARK_TEAL, bold=True, anchor=MSO_ANCHOR.MIDDLE)
    set_notes(s, "Additional real screenshots from the Mock-12 Ground-Truth Lab (left) and DA Multiverse 48/48 Explorer (right). All metrics reflect verified pipeline outputs.")
    add_fade_transition(s)

    # 26. CONCLUSIONS & RECOMMENDATIONS
    pn += 1
    s = prs.slides.add_slide(prs.slide_layouts[6])
    add_header(s, "Conclusions", "Key Scientific Conclusions, Best Practices & Future Work", pn, TOTAL)
    concs = [
        ("1. Choose DADA2 + SILVA v138.2 for Precision", "Best Cohort-70 retention (90.72%), highest Mock-12 exact ratio (82.1%), F1=0.818 (trimmed) and 1.000 precision / 1 unmatched ASV (Trimmomatic). Always cross-check with GTDB r232 to account for modern genus splits."),
        ("2. Never Trust Unfiltered Single-Method DA", "Raw ANCOM-BC2 flags 15–46 hits per pipeline, yet 0 survive unadjusted sensitivity filtering. DESeq2 flags sparse extreme |log₂FC| > 10 hits. LEfSe lacks FDR correction."),
        ("3. Always Adjust for Study Center", "Center explains 1.49×–1.65× more variance than Disease Subtype across ALL 4 pipelines (p=0.005). Adjusting reveals 2 robust IBD-depleted Lachnospiraceae hits in UNOISE3 ANCOM-BC2."),
        ("4. Report Consensus Biomarkers", "Anthropogastromicrobium (GTDB) / Lachnospiraceae ND3007 group (SILVA) is our most reproducible IBD-depleted signal across pipelines and methods, alongside Agathobacter/Roseburia & Blautia_A acetigignens."),
    ]
    for i, (h, b) in enumerate(concs):
        cy = 1.40 + i * 1.18
        add_rect(s, Inches(0.55), Inches(cy), Inches(12.2), Inches(1.04), fill=WHITE, line=BORDER, line_pt=1.0, rounded=True)
        add_rect(s, Inches(0.55), Inches(cy), Inches(0.14), Inches(1.04), fill=DARK_TEAL if i % 2 == 0 else MID_TEAL)
        add_text(s, Inches(0.85), Inches(cy + 0.08), Inches(11.6), Inches(0.32), h, size=13.5, color=DARK_TEAL, bold=True)
        add_text(s, Inches(0.85), Inches(cy + 0.42), Inches(11.6), Inches(0.54), b, size=11.5, color=SLATE_DARK)
    add_rect(s, Inches(0.55), Inches(6.18), Inches(12.2), Inches(0.76), fill=SOFT_AMBER, line=AMBER, line_pt=1.0, rounded=True)
    add_text(s, Inches(0.78), Inches(6.28), Inches(11.75), Inches(0.56),
             "Future Work (Stage 3 — Planned):  Integrate an autonomous LLM-based AI agent (inspired by MicroBioAgent, HKBU 2026) on top of the current interactive Dashboard GUI for natural-language planning and automated mid-run revision.",
             size=11.5, color=SLATE_DARK, bold=True, anchor=MSO_ANCHOR.MIDDLE)
    add_fade_transition(s)

    # 27. THANK YOU / TEAM & Q&A
    pn += 1
    s = prs.slides.add_slide(prs.slide_layouts[6])
    set_bg(s, DARK_TEAL)
    draw_bacteria_motif(s, 10.6, 3.7, scale=1.22, light_on_dark=True)
    add_text(s, Inches(0.85), Inches(1.5), Inches(7.8), Inches(1.0), "Thank You!", size=48, color=WHITE, bold=True)
    add_text(s, Inches(0.85), Inches(2.5), Inches(8.2), Inches(0.7),
             "Questions & Discussion  •  Stage 1 Benchmark & Stage 2 Dashboard Complete  •  Stage 3 Agent Planned",
             size=15, color=MINT_GLOW)
    add_rect(s, Inches(0.85), Inches(3.38), Inches(7.0), Inches(0.04), fill=MINT_GLOW)
    for i, (name, sid) in enumerate(TEAM):
        cx = 0.85 + (i % 2) * 3.55
        cy = 3.72 + (i // 2) * 0.85
        add_rect(s, Inches(cx), Inches(cy), Inches(3.35), Inches(0.68), fill=RGBColor(0x09, 0x62, 0x4A), line=MINT_GLOW, line_pt=0.8, rounded=True)
        add_text(s, Inches(cx + 0.15), Inches(cy + 0.08), Inches(3.05), Inches(0.3), name, size=14, color=WHITE, bold=True)
        add_text(s, Inches(cx + 0.15), Inches(cy + 0.36), Inches(3.05), Inches(0.24), f"Student ID: {sid}", size=10.5, color=MINT_GLOW)
    add_text(s, Inches(0.85), Inches(5.85), Inches(8.0), Inches(0.95),
             "GitHub: https://github.com/Laila9445/MicrobiomePilot\nAll 17 figures, 8/8 Cohort-70 taxonomies, 12/12 Mock-12 evaluations, 48/48 DA combos,\n18-page PDF report, and interactive Dashboard GUI (with 4 live screenshots) verified & pushed.",
             size=11.5, color=RGBColor(0xCC, 0xFB, 0xF1))
    add_fade_transition(s)

    prs.save(str(OUT_PPTX))
    print(f"PPTX SAVED: {OUT_PPTX} | Slides: {len(prs.slides)} | Size: {OUT_PPTX.stat().st_size / 1024 / 1024:.2f} MB")


if __name__ == "__main__":
    build_deck()
