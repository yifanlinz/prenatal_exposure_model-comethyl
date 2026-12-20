#!/usr/bin/env python3
"""QC report PDF for a comethyl module-run folder.

Includes:
  - CpG / region filtering parameters
  - Soft-threshold plot
  - Fit (SFT.R.sq) and mean connectivity at the chosen power

Usage:
  python3 make_qc_report_pdf.py run_covMin15_methSD075_minSize100_deepSplit2

Writes <run_dir>/QC/QC_Report.pdf
"""

from __future__ import annotations

import argparse
import re
from datetime import date
from pathlib import Path

from reportlab.lib.colors import HexColor, black
from reportlab.lib.pagesizes import letter
from reportlab.lib.units import inch
from reportlab.pdfgen import canvas

try:
    from PIL import Image as PILImage
except ImportError:
    PILImage = None

DEFAULT_ROOT = Path(
    "/home/yfzlin/prenatal_exposure_model-comethyl/work/02_prelim/results"
)
PAGE_W, PAGE_H = letter
MARGIN = 0.6 * inch
GRAY = HexColor("#666666")


def resolve_run(arg: str) -> Path:
    p = Path(arg)
    if p.is_dir():
        return p.resolve()
    cand = DEFAULT_ROOT / arg
    if cand.is_dir():
        return cand.resolve()
    raise SystemExit(f"Run folder not found: {arg}")


def _image_size(path: Path) -> tuple[int, int]:
    if PILImage is not None:
        with PILImage.open(path) as im:
            return im.size
    data = path.read_bytes()
    if data[:8] == b"\x89PNG\r\n\x1a\n":
        return int.from_bytes(data[16:20], "big"), int.from_bytes(data[20:24], "big")
    raise RuntimeError(f"Cannot size {path}")


def place_image(c, path, x, y_top, max_w, max_h, caption=None):
    if not path.exists():
        c.setFont("Helvetica", 8)
        c.setFillColor(GRAY)
        c.drawString(x, y_top, f"[missing] {path.name}")
        return y_top - 14
    w, h = _image_size(path)
    scale = min(max_w / w, max_h / h)
    iw, ih = w * scale, h * scale
    y = y_top - ih
    c.drawImage(str(path), x, y, width=iw, height=ih, preserveAspectRatio=True, mask="auto")
    y -= 4
    if caption:
        c.setFont("Helvetica", 8)
        c.setFillColor(GRAY)
        c.drawString(x, y, caption[:110])
        y -= 12
    return y - 6


def wrap(c, text, x, y, max_w, size=9, leading=12, color=black):
    c.setFont("Helvetica", size)
    c.setFillColor(color)
    line = ""
    for w in text.split():
        trial = (line + " " + w).strip()
        if c.stringWidth(trial, "Helvetica", size) <= max_w:
            line = trial
        else:
            c.drawString(x, y, line)
            y -= leading
            line = w
    if line:
        c.drawString(x, y, line)
        y -= leading
    return y


def parse_kv_file(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    if not path.exists():
        return out
    for line in path.read_text().splitlines():
        if ":" in line:
            k, v = line.split(":", 1)
            out[k.strip()] = v.strip()
        elif "=" in line and not line.strip().startswith("run:"):
            k, v = line.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def build(run: Path) -> Path:
    qc = run / "QC"
    qc.mkdir(exist_ok=True)
    out = qc / "QC_Report.pdf"

    params = (run / "PARAMS.txt").read_text() if (run / "PARAMS.txt").exists() else ""
    notes = (run / "RUN_NOTES.txt").read_text() if (run / "RUN_NOTES.txt").exists() else ""
    fit_path = qc / "Soft_Power_fit.txt"
    fit_txt = fit_path.read_text() if fit_path.exists() else ""

    # Prefer Soft_Power in QC/, else run root
    soft_png = qc / "Soft_Power_Plots.png"
    if not soft_png.exists():
        soft_png = run / "Soft_Power_Plots.png"

    cov = re.search(r"covMin\s*=\s*([0-9.]+)", params) or re.search(
        r"covMin=([0-9.]+)", notes
    )
    msd = re.search(r"methSD\s*=\s*([0-9.]+)", params) or re.search(
        r"methSD=([0-9.]+)", notes
    )
    nreg = re.search(r"filtered_regions:\s*(\d+)", notes) or re.search(
        r"regions assigned:\s*\d+\s*/\s*(\d+)", notes
    )
    sp_used = re.search(r"soft_power_used[=:\s]+(\d+)", notes + "\n" + params)
    sp_auto = re.search(r"soft_power_auto[=:\s]+(\d+)", notes + "\n" + params)
    cor = re.search(r"corType\s*=\s*(\S+)", params)
    ds = re.search(r"deepSplit\s*=\s*(\S+)", params)
    ms = re.search(r"minModuleSize\s*=\s*(\S+)", params)
    mh = re.search(r"mergeCutHeight\s*=\s*(\S+)", params)

    c = canvas.Canvas(str(out), pagesize=letter)
    c.setFont("Helvetica-Bold", 15)
    c.drawString(MARGIN, PAGE_H - 0.55 * inch, f"QC report — {run.name}")
    c.setFont("Helvetica", 9)
    c.setFillColor(GRAY)
    c.drawString(MARGIN, PAGE_H - 0.72 * inch, date.today().isoformat())
    y = PAGE_H - 1.0 * inch

    c.setFillColor(black)
    c.setFont("Helvetica-Bold", 11)
    c.drawString(MARGIN, y, "1. Filtering parameters")
    y -= 16
    bullets = [
        "CpG filter (filterCpGs): coverage ≥ 2 in ≥ 75% of samples "
        "(~18.3M CpGs retained in Filtered_BSseq).",
        "Region calling: comethyl getRegions() CpG clusters (package defaults).",
        f"Region filter (filterRegions): covMin = {cov.group(1) if cov else '?'}, "
        f"methSD = {msd.group(1) if msd else '?'}"
        + (f" → {nreg.group(1)} regions." if nreg else "."),
        f"Modules: deepSplit={ds.group(1) if ds else '?'}, "
        f"minModuleSize={ms.group(1) if ms else '?'}, "
        f"mergeCutHeight={mh.group(1) if mh else '?'}, "
        f"corType={cor.group(1) if cor else '?'}.",
    ]
    for b in bullets:
        y = wrap(c, "• " + b, MARGIN, y, PAGE_W - 2 * MARGIN, size=9, leading=12)
        y -= 2

    y -= 8
    c.setFont("Helvetica-Bold", 11)
    c.setFillColor(black)
    c.drawString(MARGIN, y, "2. Soft-thresholding power")
    y -= 14
    y = wrap(
        c,
        f"Auto-estimate = {sp_auto.group(1) if sp_auto else '?'}; "
        f"power used for modules = {sp_used.group(1) if sp_used else '?'} "
        f"(WGCNA blockwiseModules cap = 30).",
        MARGIN,
        y,
        PAGE_W - 2 * MARGIN,
        size=9,
    )
    if fit_txt.strip():
        y -= 4
        for line in fit_txt.strip().splitlines()[:12]:
            y = wrap(c, line, MARGIN, y, PAGE_W - 2 * MARGIN, size=8, leading=10, color=GRAY)
    y -= 6
    y = place_image(
        c,
        soft_png,
        MARGIN,
        y,
        PAGE_W - 2 * MARGIN,
        4.2 * inch,
        "Soft-power diagnostics (scale-free fit and mean connectivity vs power)",
    )

    c.setFont("Helvetica", 7)
    c.setFillColor(GRAY)
    c.drawString(MARGIN, 0.4 * inch, f"Source: {run}")
    c.save()
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run", nargs="?", default="run_covMin15_methSD075_minSize100_deepSplit2")
    args = ap.parse_args()
    run = resolve_run(args.run)
    out = build(run)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
