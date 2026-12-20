#!/usr/bin/env python3
"""Quick PDF summary for a 02_prelim module-run folder.

Usage:
  python3 make_run_summary_pdf.py run_minSize100_deepSplit1
  python3 make_run_summary_pdf.py /path/to/run_minSize100_deepSplit1_bicor

Writes <run_dir>/Run_Summary.pdf
"""

from __future__ import annotations

import argparse
import csv
import re
from datetime import date
from pathlib import Path

from reportlab.lib.colors import HexColor, black, white
from reportlab.lib.pagesizes import letter
from reportlab.lib.units import inch
from reportlab.pdfgen import canvas

try:
    from PIL import Image as PILImage
except ImportError:  # pragma: no cover
    PILImage = None

DEFAULT_ROOT = Path(
    "/home/yfzlin/prenatal_exposure_model-comethyl/work/02_prelim/results"
)

PAGE_W, PAGE_H = letter
MARGIN = 0.6 * inch
BLUE = HexColor("#4C78A8")
ORANGE = HexColor("#F58518")
GREEN = HexColor("#54A24B")
GRAY = HexColor("#666666")


def new_page(c: canvas.Canvas, title: str) -> float:
    c.showPage()
    c.setFont("Helvetica-Bold", 14)
    c.setFillColor(black)
    c.drawString(MARGIN, PAGE_H - 0.55 * inch, title)
    c.setStrokeColor(HexColor("#CCCCCC"))
    c.setLineWidth(0.8)
    c.line(MARGIN, PAGE_H - 0.65 * inch, PAGE_W - MARGIN, PAGE_H - 0.65 * inch)
    return PAGE_H - 0.9 * inch


def draw_wrapped(
    c: canvas.Canvas,
    text: str,
    x: float,
    y: float,
    max_w: float,
    font="Helvetica",
    size=9,
    leading=12,
    color=black,
) -> float:
    c.setFont(font, size)
    c.setFillColor(color)
    words = text.split()
    line = ""
    for w in words:
        trial = (line + " " + w).strip()
        if c.stringWidth(trial, font, size) <= max_w:
            line = trial
        else:
            c.drawString(x, y, line)
            y -= leading
            line = w
    if line:
        c.drawString(x, y, line)
        y -= leading
    return y


def _image_size(path: Path) -> tuple[int, int]:
    if PILImage is not None:
        with PILImage.open(path) as im:
            return im.size
    # Minimal PNG/JPEG size probe without Pillow
    data = path.read_bytes()
    if data[:8] == b"\x89PNG\r\n\x1a\n":
        # IHDR width/height at bytes 16..24
        w = int.from_bytes(data[16:20], "big")
        h = int.from_bytes(data[20:24], "big")
        return w, h
    if data[:2] == b"\xff\xd8":
        # scan SOF markers
        i = 2
        while i < len(data) - 8:
            if data[i] != 0xFF:
                i += 1
                continue
            marker = data[i + 1]
            if marker in (0xC0, 0xC1, 0xC2):
                h = int.from_bytes(data[i + 5 : i + 7], "big")
                w = int.from_bytes(data[i + 7 : i + 9], "big")
                return w, h
            length = int.from_bytes(data[i + 2 : i + 4], "big")
            i += 2 + length
    raise RuntimeError(
        f"Cannot read image size for {path.name}; install Pillow: "
        "python3 -m pip install --user Pillow"
    )


def fit_image(path: Path, max_w: float, max_h: float) -> tuple[float, float]:
    w, h = _image_size(path)
    scale = min(max_w / w, max_h / h)
    return w * scale, h * scale


def place_image(
    c: canvas.Canvas,
    path: Path,
    x: float,
    y_top: float,
    max_w: float,
    max_h: float,
    caption: str | None = None,
) -> float:
    if not path.exists():
        return draw_wrapped(
            c, f"[missing] {path.name}", x, y_top, max_w, size=8, color=GRAY
        )
    iw, ih = fit_image(path, max_w, max_h)
    y = y_top - ih
    c.drawImage(
        str(path), x, y, width=iw, height=ih, preserveAspectRatio=True, mask="auto"
    )
    y -= 4
    if caption:
        y = draw_wrapped(c, caption, x, y, max_w, size=8, color=GRAY, leading=10)
    return y - 8


def draw_workflow(c: canvas.Canvas, y: float) -> float:
    cols = [
        (
            "Prepare Methylation Data",
            BLUE,
            [
                "Load cytosine reports",
                "Filter CpGs",
                "Call regions",
                "Filter regions",
                "Adjust methylation for PCs",
            ],
        ),
        (
            "Construct Network",
            ORANGE,
            [
                "Estimate soft power",
                "Call comethylation modules",
                "Module / sample correlations",
            ],
        ),
        (
            "Explore Modules",
            GREEN,
            [
                "Test ME–trait correlations",
                "Explore module–trait associations",
                "Annotate modules (GREAT)",
                "Functional enrichment",
            ],
        ),
    ]
    col_w = (PAGE_W - 2 * MARGIN - 20) / 3
    box_h = 18
    gap = 6
    x0 = MARGIN
    top = y
    for i, (title, color, steps) in enumerate(cols):
        x = x0 + i * (col_w + 10)
        c.setFillColor(color)
        c.roundRect(x, top - 22, col_w, 22, 3, fill=1, stroke=0)
        c.setFillColor(white)
        c.setFont("Helvetica-Bold", 8)
        c.drawCentredString(x + col_w / 2, top - 15, title)
        yy = top - 22 - gap
        for s in steps:
            c.setStrokeColor(color)
            c.setFillColor(HexColor("#F7F7F7"))
            c.roundRect(x + 4, yy - box_h, col_w - 8, box_h, 2, fill=1, stroke=1)
            c.setFillColor(black)
            c.setFont("Helvetica", 7.5)
            c.drawCentredString(x + col_w / 2, yy - box_h + 6, s)
            c.setStrokeColor(HexColor("#BBBBBB"))
            c.setFillColor(HexColor("#BBBBBB"))
            ax = x + col_w / 2
            c.line(ax, yy - box_h - 1, ax, yy - box_h - gap + 2)
            yy -= box_h + gap
        if i < 2:
            c.setStrokeColor(HexColor("#AAAAAA"))
            c.setLineWidth(1)
            c.line(x + col_w + 2, top - 80, x + col_w + 8, top - 80)
    return top - 22 - 5 * (box_h + gap) - 10


def bullet_block(
    c: canvas.Canvas, lines: list[str], x: float, y: float, max_w: float
) -> float:
    for line in lines:
        y = draw_wrapped(c, "• " + line, x, y, max_w, size=9, leading=12)
    return y


def read_text(path: Path) -> str:
    return path.read_text(errors="replace") if path.exists() else ""


def parse_kv_lines(text: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for line in text.splitlines():
        if ":" in line and not line.strip().startswith("#"):
            k, v = line.split(":", 1)
            out[k.strip()] = v.strip()
    return out


def param_bullets(run: Path) -> list[str]:
    params = read_text(run / "PARAMS.txt")
    notes = read_text(run / "RUN_NOTES.txt")
    nk = parse_kv_lines(notes)
    n_filt = nk.get("filtered_regions") or "43530"
    bullets = [
        "Data: mouse EMSeq cytosine reports (mm10).",
        f"Samples: {nk.get('samples', 'see RUN_NOTES')}; filtered regions: {n_filt}.",
    ]
    # region filter from PARAMS shared upstream block
    m = re.search(r"region filter:\s*(.+)", params)
    if m:
        bullets.append(f"Region filter: {m.group(1).strip()}.")
    cor = "bicor" if "corType = bicor" in params else (
        "pearson" if "corType = pearson" in params else "see PARAMS"
    )
    sp_auto = nk.get("soft_power_auto") or re.search(
        r"soft_power_auto=([^,\s]+)", params
    )
    sp_used = nk.get("soft_power_used") or re.search(
        r"soft_power_used=([^,\s]+)", params
    )
    if hasattr(sp_auto, "group"):
        sp_auto = sp_auto.group(1)
    if hasattr(sp_used, "group"):
        sp_used = sp_used.group(1)
    bullets.append(
        f"Network: getSoftPower / getModules with corType = {cor}; "
        f"soft power used = {sp_used} (auto-estimate {sp_auto}, WGCNA cap 30)."
    )
    mp = nk.get("module_params")
    if not mp:
        ds = re.search(r"deepSplit\s*=\s*(\S+)", params)
        ms = re.search(r"minModuleSize\s*=\s*(\S+)", params)
        mh = re.search(r"mergeCutHeight\s*=\s*(\S+)", params)
        if ds and ms and mh:
            mp = f"deepSplit={ds.group(1)}, minModuleSize={ms.group(1)}, mergeCutHeight={mh.group(1)}"
    if mp:
        bullets.append(f"Modules: {mp}.")
    if "regions_assigned" in nk:
        bullets.append(
            f"Result: {nk['regions_assigned']}; "
            f"{nk.get('n_modules_assigned', '?')} assigned modules "
            f"({nk.get('modules', 'see RUN_NOTES')})."
        )
    elif "regions assigned" in params.lower() or "regions assigned:" in params:
        m2 = re.search(r"regions assigned:\s*(.+)", params)
        if m2:
            bullets.append(f"Result: {m2.group(1).strip()}.")
    bullets.append(
        "ME–trait: bicor; PBS reference; Treatment ordinal + WF/HDM/WFHDM indicators."
    )
    if (run / "ENRICHMENT_NOTES.txt").exists():
        bullets.append(
            "Annotation / enrichment: local rGREAT::great, basalPlusExt; "
            "background = all filtered regions; GO BP/MF/CC + Mouse Phenotype."
        )
    return bullets


def best_hit_bullets(run: Path) -> list[str]:
    path = run / "Best_Treatment_Hits.txt"
    if not path.exists():
        return ["Best treatment hits file not found."]
    rows = list(csv.DictReader(path.open(), delimiter="\t"))
    lines = []
    for r in rows:
        lines.append(
            f"{r['trait']} → {r['module']} "
            f"(bicor={float(r['bicor']):+.3f}, p={float(r['p']):.4g})"
        )
    out = ["Best non-grey hits (min bicor p): " + "; ".join(lines) + "."]
    # highlight any p<0.05
    sig = [r for r in rows if float(r["p"]) < 0.05]
    if sig:
        out.append(
            "Nominal p < 0.05: "
            + ", ".join(f"{r['trait']} ({r['module']})" for r in sig)
            + "."
        )
    else:
        out.append("No treatment contrast reaches p < 0.05 in this run.")
    # treatment module for follow-up plots
    tx = next((r for r in rows if r["trait"] == "Treatment"), None)
    if tx:
        out.append(
            f"Follow-up methylation / ME plots emphasize {tx['module']} "
            "(ordinal Treatment top module)."
        )
    return out


def treatment_module(run: Path) -> str:
    path = run / "Best_Treatment_Hits.txt"
    if path.exists():
        for r in csv.DictReader(path.open(), delimiter="\t"):
            if r["trait"] == "Treatment":
                return r["module"]
    # fallback
    for mod in ("turquoise", "blue", "yellow", "brown"):
        if (run / f"{mod}_ME_Treatment_Dotplot.png").exists():
            return mod
    return "turquoise"


def discover_enrich_modules(run: Path) -> list[str]:
    mods = []
    for p in sorted(run.glob("*_Module_Enrichment_nominal.txt")):
        mods.append(p.name.split("_Module_Enrichment_nominal.txt")[0])
    if not mods:
        for p in sorted(run.glob("*_Gene_List.txt")):
            mods.append(p.name.split("_Gene_List.txt")[0])
    return mods


def resolve_run(arg: str) -> Path:
    p = Path(arg)
    if p.is_dir():
        return p.resolve()
    cand = DEFAULT_ROOT / arg
    if cand.is_dir():
        return cand.resolve()
    raise SystemExit(f"Run folder not found: {arg}")


def build_pdf(run: Path) -> Path:
    root = run.parent if (run.parent / "Filtered_Regions.txt").exists() else DEFAULT_ROOT
    # shared upstream usually results root
    if not (root / "Sample_Dendrogram.png").exists():
        root = DEFAULT_ROOT
    out = run / "Run_Summary.pdf"
    run_name = run.name
    left_x, right_x = MARGIN, PAGE_W / 2 + 4
    col_w = PAGE_W / 2 - MARGIN - 8
    tx_mod = treatment_module(run)

    c = canvas.Canvas(str(out), pagesize=letter)

    # ---- 1. Workflow ----
    title = f"Comethyl prelim — {run_name}"
    c.setFont("Helvetica-Bold", 15)
    c.drawString(MARGIN, PAGE_H - 0.55 * inch, title[:90])
    c.setFont("Helvetica", 9)
    c.setFillColor(GRAY)
    c.drawString(
        MARGIN,
        PAGE_H - 0.75 * inch,
        f"{run_name}  |  quick summary  |  {date.today().isoformat()}",
    )
    y = PAGE_H - 1.0 * inch
    c.setFillColor(black)
    c.setFont("Helvetica-Bold", 11)
    c.drawString(MARGIN, y, "1. Workflow & parameters")
    y -= 14
    y = draw_workflow(c, y)
    y -= 6
    y = bullet_block(c, param_bullets(run), MARGIN, y, PAGE_W - 2 * MARGIN)

    # ---- 2. Preprocessing ----
    y = new_page(c, "2. Preprocessing (shared upstream)")
    y = draw_wrapped(
        c,
        "QC / filter figures live in results/ root (shared across module-run folders).",
        MARGIN,
        y,
        PAGE_W - 2 * MARGIN,
        size=9,
        color=GRAY,
    )
    y -= 4
    imgs = [
        (root / "Sample_Dendrogram.png", "Sample dendrogram (after PC adjustment)"),
        (
            root / "Filtered_Region_Plots_integer_n.png",
            "Filtered region coverage / n (integer bins)",
        ),
        (root / "Filtered_SD_Plots_integer_n.png", "Filtered methylation SD plots"),
        (root / "CpG_Totals.png", "CpG totals"),
    ]
    for i in range(0, len(imgs), 2):
        p1, cap1 = imgs[i]
        y_left = place_image(c, p1, left_x, y, col_w, 2.55 * inch, cap1)
        if i + 1 < len(imgs):
            p2, cap2 = imgs[i + 1]
            y_right = place_image(c, p2, right_x, y, col_w, 2.55 * inch, cap2)
            y = min(y_left, y_right) - 4
        else:
            y = y_left - 4
        if y < 1.5 * inch and i + 2 < len(imgs):
            y = new_page(c, "2. Preprocessing (continued)")

    # ---- 3. Network ----
    y = new_page(c, "3. Network building")
    y = bullet_block(
        c,
        [
            f"Soft-power / module figures from {run_name}.",
            f"See PARAMS.txt / RUN_NOTES.txt in that folder for assignment % and module sizes.",
        ],
        MARGIN,
        y,
        PAGE_W - 2 * MARGIN,
    )
    y -= 4
    y = place_image(
        c,
        run / "Soft_Power_Plots.png",
        MARGIN,
        y,
        PAGE_W - 2 * MARGIN,
        2.8 * inch,
        "Soft-power diagnostics",
    )
    y_left = place_image(
        c, run / "Module_ME_Dendrogram.png", MARGIN, y, col_w, 2.2 * inch, "Module ME dendrogram"
    )
    y_right = place_image(
        c, run / "Sample_ME_Heatmap.png", right_x, y, col_w, 2.2 * inch, "Sample × ME heatmap"
    )
    y = min(y_left, y_right)
    if y < 1.8 * inch:
        y = new_page(c, "3. Network building (continued)")
    # prefer treatment-ordered sample heatmap when present
    samp = run / "Sample_Correlation_Heatmap_by_Treatment.png"
    if not samp.exists():
        samp = run / "Sample_Correlation_Heatmap.png"
    y_left = place_image(
        c,
        run / "Module_Correlation_Heatmap.png",
        MARGIN,
        y,
        col_w,
        2.4 * inch,
        "Module correlation heatmap",
    )
    y_right = place_image(
        c, samp, right_x, y, col_w, 2.4 * inch, "Sample correlation heatmap"
    )

    # ---- 4. Trait ----
    y = new_page(c, "4. Trait-relevant associations")
    y = bullet_block(c, best_hit_bullets(run), MARGIN, y, PAGE_W - 2 * MARGIN)
    y -= 2
    y = place_image(
        c,
        run / "ME_Trait_Correlation_Heatmap.png",
        MARGIN,
        y,
        PAGE_W - 2 * MARGIN,
        2.4 * inch,
        "ME–trait correlation heatmap",
    )
    y_left = place_image(
        c,
        run / "Top_ME_Trait_Correlation_Heatmap.png",
        MARGIN,
        y,
        col_w,
        2.1 * inch,
        "Top ME–trait correlations",
    )
    y_right = place_image(
        c,
        run / f"{tx_mod}_ME_Treatment_Dotplot.png",
        right_x,
        y,
        col_w,
        2.1 * inch,
        f"{tx_mod} ME by Treatment",
    )
    y = min(y_left, y_right)
    if y < 2.2 * inch:
        y = new_page(c, "4. Trait-relevant associations (continued)")

    def meth_panel(mod: str) -> tuple[Path, str] | None:
        # Prefer treatment-ordered heatmap; fall back to Meth/ME panel.
        for name, cap in (
            (
                f"{mod}_Module_Methylation_Treatment_Heatmap.png",
                f"{mod} module relative methylation (%) by sample (row-mean centered)",
            ),
            (
                f"{mod}_Module_Meth_ME_Panel.png",
                f"{mod} relative-meth heatmap + ME bars (Treatment-ordered)",
            ),
        ):
            p = run / name
            if p.exists():
                return p, cap
        return None

    tx_panel = meth_panel(tx_mod)
    if tx_panel:
        y = place_image(
            c, tx_panel[0], MARGIN, y, PAGE_W - 2 * MARGIN, 2.6 * inch, tx_panel[1]
        )
    else:
        y = place_image(
            c,
            run / f"{tx_mod}_Module_Methylation_Treatment_Heatmap.png",
            MARGIN,
            y,
            PAGE_W - 2 * MARGIN,
            2.6 * inch,
            f"{tx_mod} module relative methylation (%) by sample (row-mean centered)",
        )
    # second module panel if present (e.g. blue / green)
    for alt in ("blue", "turquoise", "brown", "yellow", "green", "white"):
        if alt == tx_mod:
            continue
        alt_panel = meth_panel(alt)
        if alt_panel:
            if y < 2.3 * inch:
                y = new_page(c, "4. Trait-relevant associations (continued)")
            y = place_image(
                c,
                alt_panel[0],
                MARGIN,
                y,
                PAGE_W - 2 * MARGIN,
                2.5 * inch,
                alt_panel[1],
            )
            break

    # ---- 5. Enrichment ----
    y = new_page(c, "5. Annotation & enrichment")
    y = bullet_block(
        c,
        [
            "Region→gene: GREAT basalPlusExt (TxDb mm10); local rGREAT when present.",
            "Background: all filtered regions (incl. grey). FDR ≤ 0.01 often empty; "
            "nominal p ≤ 0.01 shown for exploration.",
        ],
        MARGIN,
        y,
        PAGE_W - 2 * MARGIN,
    )
    y -= 2
    enrich_mods = discover_enrich_modules(run)
    summary_bits = []
    for mod in enrich_mods:
        gpath = run / f"{mod}_Gene_List.txt"
        npath = run / f"{mod}_Module_Enrichment_nominal.txt"
        fdr_path = run / f"{mod}_Module_Enrichment.txt"
        gene_n = max(0, sum(1 for _ in gpath.open()) - 1) if gpath.exists() else 0
        nom_n = max(0, sum(1 for _ in npath.open()) - 1) if npath.exists() else 0
        fdr_n = 0
        if fdr_path.exists():
            fdr_n = max(0, sum(1 for _ in fdr_path.open()) - 1)
        summary_bits.append(
            f"{mod}: {gene_n} genes; {nom_n} nominal terms; {fdr_n} FDR≤0.01"
        )
    if summary_bits:
        y = bullet_block(c, summary_bits, MARGIN, y, PAGE_W - 2 * MARGIN)
    else:
        y = bullet_block(
            c, ["No enrichment outputs found in this folder."], MARGIN, y, PAGE_W - 2 * MARGIN
        )

    # Top nominal terms for every enriched module (incl. white / FDR-only cases)
    for mod in enrich_mods:
        npath = run / f"{mod}_Module_Enrichment_nominal.txt"
        if not npath.exists():
            continue
        with npath.open() as fh:
            top_terms = list(csv.DictReader(fh, delimiter="\t"))[:3]
        if not top_terms:
            continue
        if y < 1.4 * inch:
            y = new_page(c, "5. Enrichment (continued)")
        c.setFont("Helvetica-Bold", 9)
        c.setFillColor(black)
        c.drawString(MARGIN, y, f"Top nominal {mod} terms:")
        y -= 12
        for r in top_terms:
            term = (r.get("term") or r.get("ID") or "")[:70]
            line = (
                f"{r.get('ontology', '')}: {term}  "
                f"(p={float(r['p']):.2g}, padj={float(r['p_adj']):.2g})"
            )
            y = draw_wrapped(
                c, "• " + line, MARGIN, y, PAGE_W - 2 * MARGIN, size=8, leading=11
            )

    y -= 4
    for mod in enrich_mods:
        # Prefer nominal plot; fall back to FDR plot if that was the only one made
        plot = run / f"{mod}_Module_Enrichment_nominal_Plot.png"
        caption = f"{mod} nominal enrichment plot"
        if not plot.exists():
            plot = run / f"{mod}_Module_Enrichment_Plot.png"
            caption = f"{mod} enrichment plot (FDR)"
        if not plot.exists():
            continue
        if y < 2.5 * inch:
            y = new_page(c, "5. Enrichment (continued)")
        y = place_image(
            c,
            plot,
            MARGIN,
            y,
            PAGE_W - 2 * MARGIN,
            2.7 * inch,
            caption,
        )

    c.setFont("Helvetica", 7)
    c.setFillColor(GRAY)
    c.drawString(
        MARGIN,
        0.4 * inch,
        f"Source: {run}  |  Generated by 02_prelim/make_run_summary_pdf.py",
    )
    c.save()
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "run",
        nargs="?",
        default="run_minSize100_deepSplit1",
        help="Run folder name under results/ or absolute path",
    )
    args = ap.parse_args()
    run = resolve_run(args.run)
    out = build_pdf(run)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
