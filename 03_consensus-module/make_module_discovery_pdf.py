#!/usr/bin/env python3
"""Module discovery report for one consensus results directory.

Reads shared/Significant_ME_Trait_Pairs.txt and the PNGs in shared/modules/.
Writes shared/Module_Discovery.pdf. This report is kept as a PDF; the plots
themselves stay PNG.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

from reportlab.lib.colors import HexColor, white
from reportlab.lib.pagesizes import letter
from reportlab.lib.units import inch
from reportlab.pdfgen import canvas

PAGE_W, PAGE_H = letter[1], letter[0]  # landscape
MARGIN = 0.5 * inch
NAVY = HexColor("#1F4E79")
GRAY = HexColor("#555555")
RULE = HexColor("#D0D5DD")


def load_params(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    if not path.exists():
        return out
    for line in path.read_text().splitlines():
        if ":" not in line:
            continue
        key, value = line.split(":", 1)
        out[key.strip()] = value.strip()
    return out


def load_pairs(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def fmt_num(value: str, digits: int = 3, signed: bool = False) -> str:
    if value is None or value == "" or value.lower() == "na":
        return "NA"
    try:
        number = float(value)
    except ValueError:
        return value
    if signed:
        return f"{number:+.{digits}f}"
    return f"{number:.{digits}g}"


def draw_image(c: canvas.Canvas, path: Path, x: float, y: float, w: float, h: float) -> None:
    if not path.exists():
        c.setStrokeColor(RULE)
        c.setFillColor(HexColor("#F7F7F7"))
        c.rect(x, y, w, h, fill=1, stroke=1)
        c.setFillColor(GRAY)
        c.setFont("Times-Italic", 9)
        c.drawCentredString(x + w / 2, y + h / 2, "not available")
        return
    c.drawImage(str(path), x, y, width=w, height=h, preserveAspectRatio=True, anchor="c", mask="auto")


def summary_pages(c: canvas.Canvas, pairs: list[dict[str, str]], params: dict[str, str]) -> None:
    rows_per_page = 16
    chunks = [pairs[i:i + rows_per_page] for i in range(0, max(len(pairs), 1), rows_per_page)]
    if not pairs:
        chunks = [[]]
    for page_i, chunk in enumerate(chunks, start=1):
        c.setFillColor(NAVY)
        c.rect(0, PAGE_H - 0.7 * inch, PAGE_W, 0.7 * inch, fill=1, stroke=0)
        c.setFillColor(white)
        c.setFont("Times-Bold", 16)
        c.drawString(MARGIN, PAGE_H - 0.42 * inch, "Module discovery")
        c.setFont("Times-Roman", 9)
        subtitle = (
            f"covMin {params.get('reference_region_filter', '')}    "
            f"joint {params.get('joint_sd_mode', '')} SD {params.get('joint_meth_sd', '')}    "
            f"{params.get('joint_regions', '')} joint regions"
        )
        c.drawRightString(PAGE_W - MARGIN, PAGE_H - 0.42 * inch, subtitle[:110])
        y = PAGE_H - 1.05 * inch
        c.setFillColor(GRAY)
        c.setFont("Times-Roman", 10)
        c.drawString(
            MARGIN, y,
            "Nominal p < 0.05, grey excluded. Opposite columns are the same module and trait in the other sex."
        )
        y -= 0.28 * inch
        headers = ["Sex", "Module", "Trait", "n", "bicor", "p", "Other sex", "n", "bicor", "p"]
        widths = [0.8*inch, 1.5*inch, 1.6*inch, 0.4*inch, 0.7*inch, 0.7*inch,
                  0.9*inch, 0.4*inch, 0.7*inch, 0.7*inch]
        c.setFillColor(NAVY)
        c.setFont("Times-Bold", 9)
        x = MARGIN
        for header, width in zip(headers, widths):
            c.drawString(x, y, header)
            x += width
        y -= 0.08 * inch
        c.setStrokeColor(RULE)
        c.line(MARGIN, y, PAGE_W - MARGIN, y)
        y -= 0.22 * inch
        c.setFillColor(HexColor("#222222"))
        c.setFont("Times-Roman", 9)
        if not chunk:
            c.drawString(MARGIN, y, "No module-trait pair reached nominal p < 0.05.")
        for row in chunk:
            values = [
                row.get("sex", ""),
                row.get("module", ""),
                row.get("trait", ""),
                row.get("nObs", ""),
                fmt_num(row.get("bicor", ""), signed=True),
                fmt_num(row.get("p", ""), digits=4),
                row.get("opposite_sex", ""),
                row.get("opposite_nObs", ""),
                fmt_num(row.get("opposite_bicor", ""), signed=True),
                fmt_num(row.get("opposite_p", ""), digits=4),
            ]
            x = MARGIN
            for value, width in zip(values, widths):
                c.drawString(x, y, str(value)[:22])
                x += width
            y -= 0.24 * inch
        c.setFillColor(GRAY)
        c.setFont("Times-Roman", 8)
        c.drawString(MARGIN, 0.32 * inch, f"Summary {page_i} of {len(chunks)}")
        c.showPage()


def pair_page(c: canvas.Canvas, row: dict[str, str], sex: str, modules: Path) -> None:
    module = row["module"]
    trait = row["trait"]
    c.setFillColor(NAVY)
    c.rect(0, PAGE_H - 0.62 * inch, PAGE_W, 0.62 * inch, fill=1, stroke=0)
    c.setFillColor(white)
    c.setFont("Times-Bold", 14)
    c.drawString(MARGIN, PAGE_H - 0.38 * inch, f"{module}  ·  {trait}  ·  {sex}")
    c.setFillColor(HexColor("#222222"))
    c.setFont("Times-Roman", 10)
    y = PAGE_H - 0.9 * inch
    hit = (
        f"{row['sex']}  bicor {fmt_num(row.get('bicor', ''), signed=True)}   "
        f"p {fmt_num(row.get('p', ''), digits=4)}   n {row.get('nObs', '')}"
    )
    other = (
        f"{row.get('opposite_sex', '')}  bicor {fmt_num(row.get('opposite_bicor', ''), signed=True)}   "
        f"p {fmt_num(row.get('opposite_p', ''), digits=4)}   n {row.get('opposite_nObs', '')}"
    )
    c.drawString(MARGIN, y, f"Significant sex: {hit}")
    c.drawString(MARGIN + 5.3 * inch, y, f"Opposite sex: {other}")
    gap = 0.12 * inch
    top = y - 0.18 * inch
    bottom = 0.4 * inch
    usable_h = top - bottom
    panel_h = usable_h * 0.46
    lower_h = usable_h * 0.46
    panel = modules / f"{sex}_{module}_Module_Meth_ME_Panel.png"
    dendro = modules / f"{sex}_{module}_Sample_Dendrogram_by_Meth.png"
    dot = modules / f"{sex}_{module}_{trait}_ME_Dotplot.png"
    draw_image(c, panel, MARGIN, bottom + lower_h + gap, PAGE_W - 2 * MARGIN, panel_h)
    col_w = (PAGE_W - 2 * MARGIN - gap) / 2
    draw_image(c, dendro, MARGIN, bottom, col_w, lower_h)
    draw_image(c, dot, MARGIN + col_w + gap, bottom, col_w, lower_h)
    c.showPage()


def build(out_dir: Path) -> Path:
    shared = out_dir / "shared"
    pairs_path = shared / "Significant_ME_Trait_Pairs.txt"
    if not pairs_path.exists():
        raise SystemExit(f"Missing {pairs_path}")
    pairs = load_pairs(pairs_path)
    params = load_params(out_dir / "PARAMS.txt")
    dest = shared / "Module_Discovery.pdf"
    c = canvas.Canvas(str(dest), pagesize=(PAGE_W, PAGE_H))
    c.setTitle("Module discovery")
    summary_pages(c, pairs, params)
    modules = shared / "modules"
    for row in pairs:
        pair_page(c, row, row["sex"], modules)
        other = row.get("opposite_sex", "")
        if other:
            pair_page(c, row, other, modules)
    c.save()
    return dest


def main() -> None:
    if len(sys.argv) != 2:
        raise SystemExit("usage: make_module_discovery_pdf.py RESULTS_DIR")
    dest = build(Path(sys.argv[1]))
    print(f"Wrote {dest}")


if __name__ == "__main__":
    main()
