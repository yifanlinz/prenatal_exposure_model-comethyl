#!/usr/bin/env python3
"""Module-discoveries PDF for significant ME–trait modules.

For each non-grey module with nominal bicor p < threshold vs Sex / Treatment
traits, compile:
  1) sample dendrogram (relative meth)
  2) Meth / ME panel
  3) Treatment ME dotplot (exposures)

Modules are labeled M01, M02, … (by ascending min p) with the WGCNA color
kept as a secondary tag so color names are less confusing.

Usage:
  python3 make_module_discoveries_pdf.py run_minSize100_deepSplit2
  python3 make_module_discoveries_pdf.py /path/to/run_dir

Writes <run_dir>/Module_Discoveries.pdf
"""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from datetime import date
from pathlib import Path

from reportlab.lib.colors import HexColor, black, Color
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
MARGIN = 0.55 * inch
GRAY = HexColor("#666666")
LIGHT = HexColor("#F5F5F5")
RULE = HexColor("#CCCCCC")

TRAIT_KEEP = {
    "Sex_M",
    "Treatment",
    "Treatment_WF",
    "Treatment_HDM",
    "Treatment_WFHDM",
}

TRAIT_LABEL = {
    "Sex_M": "Sex (M=1)",
    "Treatment": "Treatment (ordinal)",
    "Treatment_WF": "WF vs PBS",
    "Treatment_HDM": "HDM vs PBS",
    "Treatment_WFHDM": "WFHDM vs PBS",
}

# Approximate WGCNA named colors for a small swatch
WGCNA_RGB = {
    "turquoise": (64, 224, 208),
    "blue": (0, 0, 255),
    "brown": (165, 42, 42),
    "yellow": (255, 255, 0),
    "green": (0, 128, 0),
    "red": (255, 0, 0),
    "black": (0, 0, 0),
    "pink": (255, 192, 203),
    "magenta": (255, 0, 255),
    "purple": (128, 0, 128),
    "greenyellow": (173, 255, 47),
    "tan": (210, 180, 140),
    "salmon": (250, 128, 114),
    "cyan": (0, 255, 255),
    "midnightblue": (25, 25, 112),
    "lightcyan": (224, 255, 255),
    "grey60": (153, 153, 153),
    "lightgreen": (144, 238, 144),
    "lightyellow": (255, 255, 224),
    "royalblue": (65, 105, 225),
    "darkred": (139, 0, 0),
    "darkgreen": (0, 100, 0),
    "darkturquoise": (0, 206, 209),
    "darkgrey": (169, 169, 169),
    "orange": (255, 165, 0),
    "darkorange": (255, 140, 0),
    "white": (245, 245, 245),
    "skyblue": (135, 206, 235),
    "saddlebrown": (139, 69, 19),
    "steelblue": (70, 130, 180),
    "grey": (190, 190, 190),
}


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
        w = int.from_bytes(data[16:20], "big")
        h = int.from_bytes(data[20:24], "big")
        return w, h
    raise RuntimeError(f"Cannot read image size for {path}")


def fit_image(path: Path, max_w: float, max_h: float) -> tuple[float, float]:
    w, h = _image_size(path)
    scale = min(max_w / w, max_h / h)
    return w * scale, h * scale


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
    return y - 6


def module_sizes(run: Path) -> dict[str, int]:
    """Count regions per module color from Modules.bed name field."""
    bed = run / "Modules.bed"
    counts: dict[str, int] = defaultdict(int)
    if not bed.exists():
        return {}
    with bed.open() as fh:
        for line in fh:
            if not line.strip() or line.startswith("track"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            name = parts[3]  # Region_<id>_<color>
            m = re.search(r"_([A-Za-z0-9]+)$", name)
            if m:
                counts[m.group(1)] += 1
    return dict(counts)


def load_sig_hits(run: Path, p_cut: float) -> list[dict]:
    pref = run / "Significant_Module_Associations.txt"
    src = pref if pref.exists() else run / "ME_Trait_Correlation_Stats.txt"
    if not src.exists():
        raise SystemExit(f"Missing association table in {run}")
    rows = []
    with src.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("module") == "grey":
                continue
            if r.get("trait") not in TRAIT_KEEP:
                continue
            try:
                p = float(r["p"])
            except (KeyError, ValueError):
                continue
            if p >= p_cut:
                continue
            rows.append(
                {
                    "module": r["module"],
                    "trait": r["trait"],
                    "bicor": float(r["bicor"]),
                    "p": p,
                }
            )
    rows.sort(key=lambda r: (r["p"], r["module"], r["trait"]))
    return rows


def build_module_index(hits: list[dict], sizes: dict[str, int]) -> list[dict]:
    by_mod: dict[str, list[dict]] = defaultdict(list)
    for h in hits:
        by_mod[h["module"]].append(h)
    mods = sorted(by_mod.keys(), key=lambda m: min(h["p"] for h in by_mod[m]))
    out = []
    for i, color in enumerate(mods, start=1):
        hs = by_mod[color]
        mid = f"M{i:02d}"
        out.append(
            {
                "id": mid,
                "color": color,
                "folder": f"{mid}_{color}",
                "n_regions": sizes.get(color),
                "hits": hs,
                "min_p": min(h["p"] for h in hs),
            }
        )
    return out


def find_asset(run: Path, mod: dict, filename: str, kind: str) -> Path:
    """Resolve figure/table path under modules/ or gsea/ layout, with flat fallback.

    kind: 'module' | 'gsea'
    filename: e.g. '{color}_Module_Meth_ME_Panel.png' (may include {color})
    """
    color = mod["color"]
    name = filename.format(color=color)
    folder = mod.get("folder") or f"{mod['id']}_{color}"
    candidates = []
    if kind == "module":
        candidates = [
            run / "modules" / folder / name,
            run / "modules" / folder / name.replace(f"{color}_", ""),
            run / name,
        ]
    else:
        candidates = [
            run / "gsea" / folder / name,
            run / "gsea" / folder / name.replace(f"{color}_", ""),
            run / name,
        ]
    for p in candidates:
        if p.exists():
            return p
    return candidates[0]


def new_page(c: canvas.Canvas, title: str) -> float:
    c.showPage()
    c.setFont("Helvetica-Bold", 13)
    c.setFillColor(black)
    c.drawString(MARGIN, PAGE_H - 0.5 * inch, title[:95])
    c.setStrokeColor(RULE)
    c.setLineWidth(0.7)
    c.line(MARGIN, PAGE_H - 0.58 * inch, PAGE_W - MARGIN, PAGE_H - 0.58 * inch)
    return PAGE_H - 0.82 * inch


def draw_swatch(c: canvas.Canvas, color_name: str, x: float, y: float, s: float = 10):
    rgb = WGCNA_RGB.get(color_name.lower(), (128, 128, 128))
    c.setFillColor(Color(rgb[0] / 255, rgb[1] / 255, rgb[2] / 255))
    c.setStrokeColor(HexColor("#444444"))
    c.setLineWidth(0.4)
    c.rect(x, y - 2, s, s, fill=1, stroke=1)


def overview_page(c: canvas.Canvas, run: Path, modules: list[dict], p_cut: float) -> None:
    c.setFont("Helvetica-Bold", 15)
    c.setFillColor(black)
    c.drawString(MARGIN, PAGE_H - 0.55 * inch, "Module discoveries — trait-associated modules")
    c.setFont("Helvetica", 9)
    c.setFillColor(GRAY)
    c.drawString(
        MARGIN,
        PAGE_H - 0.72 * inch,
        f"{run.name}  |  bicor p < {p_cut:g} vs Sex / Treatment  |  {date.today().isoformat()}",
    )
    y = PAGE_H - 1.0 * inch
    y = draw_wrapped(
        c,
        "WGCNA labels modules by color, which is easy to confuse across runs. "
        "Here each significant module gets a stable ID (M01… by ascending min p). "
        "The WGCNA color is kept only as a secondary tag / swatch. "
        "Figures: sample dendrogram (relative methylation), Meth+ME panel, "
        "and ME by exposure (Treatment dotplot).",
        MARGIN,
        y,
        PAGE_W - 2 * MARGIN,
        size=9,
        leading=12,
    )
    y -= 10
    c.setFont("Helvetica-Bold", 10)
    c.setFillColor(black)
    c.drawString(MARGIN, y, "Index of significant modules")
    y -= 16

    # table header
    cols = [
        (MARGIN, "ID", 36),
        (MARGIN + 40, "Color", 70),
        (MARGIN + 120, "#regions", 55),
        (MARGIN + 180, "Significant trait association(s)", 320),
    ]
    c.setFillColor(LIGHT)
    c.rect(MARGIN - 2, y - 4, PAGE_W - 2 * MARGIN + 4, 16, fill=1, stroke=0)
    c.setFont("Helvetica-Bold", 8)
    c.setFillColor(black)
    for x, lab, _ in cols:
        c.drawString(x, y, lab)
    y -= 14

    c.setFont("Helvetica", 8)
    for mod in modules:
        if y < 1.0 * inch:
            y = new_page(c, "Module discoveries — index (continued)")
            c.setFont("Helvetica", 8)
        draw_swatch(c, mod["color"], MARGIN + 40, y)
        c.setFillColor(black)
        c.drawString(MARGIN, y, mod["id"])
        c.drawString(MARGIN + 54, y, mod["color"])
        n = mod["n_regions"]
        c.drawString(MARGIN + 120, y, str(n) if n is not None else "?")
        hit_txt = "; ".join(
            f"{TRAIT_LABEL.get(h['trait'], h['trait'])} "
            f"(bicor={h['bicor']:+.3f}, p={h['p']:.3g})"
            for h in mod["hits"]
        )
        y = draw_wrapped(
            c, hit_txt, MARGIN + 180, y, PAGE_W - MARGIN - (MARGIN + 180),
            size=8, leading=10
        )
        y -= 6

    y -= 8
    y = draw_wrapped(
        c,
        "Following pages: one module per section (dendrogram + Meth/ME panel + "
        "Treatment ME dotplot + GREAT enrichment: FDR and nominal).",
        MARGIN,
        y,
        PAGE_W - 2 * MARGIN,
        size=8,
        color=GRAY,
    )


def read_enrich_table(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with path.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return rows


def enrichment_summary(
    run: Path, mod: dict
) -> tuple[list[dict], list[dict], int, int]:
    """Return (fdr_rows, nominal_rows, n_genes, n_fdr)."""
    fdr_path = find_asset(run, mod, "{color}_Module_Enrichment.txt", "gsea")
    nom_path = find_asset(run, mod, "{color}_Module_Enrichment_nominal.txt", "gsea")
    gpath = find_asset(run, mod, "{color}_Gene_List.txt", "gsea")
    fdr = read_enrich_table(fdr_path)
    nom = read_enrich_table(nom_path)
    n_genes = 0
    if gpath.exists():
        n_genes = max(0, sum(1 for _ in gpath.open()) - 1)
    return fdr, nom, n_genes, len(fdr)


def module_pages(c: canvas.Canvas, run: Path, mod: dict) -> None:
    color = mod["color"]
    mid = mod["id"]
    n = mod["n_regions"]
    n_lab = f"{n} regions" if n is not None else "n regions unknown"
    hit_lab = ", ".join(
        f"{TRAIT_LABEL.get(h['trait'], h['trait'])} p={h['p']:.3g}"
        for h in mod["hits"]
    )
    title = f"{mid}  ({color})  —  {n_lab}"
    y = new_page(c, title)
    draw_swatch(c, color, PAGE_W - MARGIN - 14, PAGE_H - 0.52 * inch, s=12)
    y = draw_wrapped(
        c,
        f"Significant associations: {hit_lab}",
        MARGIN,
        y,
        PAGE_W - 2 * MARGIN,
        size=9,
        leading=11,
    )
    y -= 4

    dendro = find_asset(run, mod, "{color}_Sample_Dendrogram_by_Meth.png", "module")
    panel = find_asset(run, mod, "{color}_Module_Meth_ME_Panel.png", "module")
    dot = find_asset(run, mod, "{color}_ME_Treatment_Dotplot.png", "module")

    # Dendrogram full width
    y = place_image(
        c,
        dendro,
        MARGIN,
        y,
        PAGE_W - 2 * MARGIN,
        2.6 * inch,
        f"{mid}: sample dendrogram (correlation distance on relative methylation); "
        "leaf colors = Treatment",
    )
    if y < 3.2 * inch:
        y = new_page(c, f"{mid} ({color}) — continued")

    # Panel
    y = place_image(
        c,
        panel,
        MARGIN,
        y,
        PAGE_W - 2 * MARGIN,
        3.0 * inch,
        f"{mid}: relative methylation heatmap + module eigennode (ME) bars; "
        "samples ordered PBS→WF→HDM→WFHDM, then by ME",
    )
    if y < 2.6 * inch:
        y = new_page(c, f"{mid} ({color}) — Treatment ME")

    # Dotplot
    y = place_image(
        c,
        dot,
        MARGIN,
        y,
        PAGE_W - 2 * MARGIN,
        2.8 * inch,
        f"{mid}: module eigennode (ME) by exposure group (Treatment dotplot)",
    )

    # Optional sex scatter if present and Sex was a hit
    sex_hit = any(h["trait"] == "Sex_M" for h in mod["hits"])
    sex_png = find_asset(run, mod, "{color}_ME_Sex_M_Scatterplot.png", "module")
    if sex_hit and sex_png.exists():
        if y < 2.4 * inch:
            y = new_page(c, f"{mid} ({color}) — Sex")
        y = place_image(
            c,
            sex_png,
            MARGIN,
            y,
            PAGE_W - 2 * MARGIN,
            2.5 * inch,
            f"{mid}: module eigennode vs Sex_M (0=F, 1=M)",
        )

    # ---- GREAT enrichment (FDR + nominal) ----
    fdr_rows, nom_rows, n_genes, n_fdr = enrichment_summary(run, mod)
    fdr_plot = find_asset(run, mod, "{color}_Module_Enrichment_Plot.png", "gsea")
    nom_plot = find_asset(run, mod, "{color}_Module_Enrichment_nominal_Plot.png", "gsea")
    has_enrich = bool(fdr_rows or nom_rows or fdr_plot.exists() or nom_plot.exists())

    if has_enrich:
        y = new_page(c, f"{mid} ({color}) — GREAT enrichment")
        y = draw_wrapped(
            c,
            f"Local rGREAT basalPlusExt (mm10); background = all filtered regions. "
            f"Annotated genes: {n_genes}. "
            f"FDR≤0.01 terms: {n_fdr}. "
            f"Nominal p≤0.01 & ≥2 region hits: {len(nom_rows)}.",
            MARGIN,
            y,
            PAGE_W - 2 * MARGIN,
            size=9,
            leading=11,
        )
        y -= 4

        if fdr_rows:
            c.setFont("Helvetica-Bold", 9)
            c.setFillColor(black)
            c.drawString(MARGIN, y, "FDR-significant terms (p_adj ≤ 0.01):")
            y -= 12
            for r in fdr_rows[:8]:
                term = (r.get("term") or r.get("ID") or "")[:72]
                line = (
                    f"{r.get('ontology', '')}: {term}  "
                    f"(p={float(r['p']):.2g}, padj={float(r['p_adj']):.2g})"
                )
                y = draw_wrapped(
                    c, "• " + line, MARGIN, y, PAGE_W - 2 * MARGIN,
                    size=8, leading=10
                )
                if y < 1.2 * inch:
                    y = new_page(c, f"{mid} ({color}) — FDR terms (continued)")
            y -= 4
        else:
            y = draw_wrapped(
                c,
                "No FDR≤0.01 terms for this module (common with the filtered-region background).",
                MARGIN,
                y,
                PAGE_W - 2 * MARGIN,
                size=8,
                color=GRAY,
            )
            y -= 4

        if nom_rows:
            c.setFont("Helvetica-Bold", 9)
            c.setFillColor(black)
            c.drawString(MARGIN, y, "Top nominal terms (p ≤ 0.01; exploratory):")
            y -= 12
            for r in nom_rows[:6]:
                term = (r.get("term") or r.get("ID") or "")[:72]
                line = (
                    f"{r.get('ontology', '')}: {term}  "
                    f"(p={float(r['p']):.2g}, padj={float(r['p_adj']):.2g})"
                )
                y = draw_wrapped(
                    c, "• " + line, MARGIN, y, PAGE_W - 2 * MARGIN,
                    size=8, leading=10
                )
                if y < 1.2 * inch:
                    y = new_page(c, f"{mid} ({color}) — nominal terms (continued)")
            y -= 4

        if fdr_plot.exists():
            if y < 2.8 * inch:
                y = new_page(c, f"{mid} ({color}) — enrichment plot (FDR)")
            y = place_image(
                c,
                fdr_plot,
                MARGIN,
                y,
                PAGE_W - 2 * MARGIN,
                2.8 * inch,
                f"{mid}: FDR-significant enrichment plot",
            )

        if nom_plot.exists():
            if y < 2.8 * inch:
                y = new_page(c, f"{mid} ({color}) — enrichment plot (nominal)")
            y = place_image(
                c,
                nom_plot,
                MARGIN,
                y,
                PAGE_W - 2 * MARGIN,
                2.8 * inch,
                f"{mid}: nominal enrichment plot (p≤0.01)",
            )
    else:
        # Note missing enrichment so the report is explicit
        if y < 1.0 * inch:
            y = new_page(c, f"{mid} ({color}) — enrichment")
        y = draw_wrapped(
            c,
            f"[enrichment pending/missing for {mid} / {color}]",
            MARGIN,
            y,
            PAGE_W - 2 * MARGIN,
            size=8,
            color=GRAY,
        )

    c.setFont("Helvetica", 7)
    c.setFillColor(GRAY)
    c.drawString(
        MARGIN,
        0.35 * inch,
        f"{mid} = WGCNA color '{color}'  |  {run.name}",
    )


def build_pdf(run: Path, p_cut: float) -> Path:
    hits = load_sig_hits(run, p_cut)
    if not hits:
        raise SystemExit(f"No significant modules at p < {p_cut}")
    sizes = module_sizes(run)
    modules = build_module_index(hits, sizes)
    out = run / "Module_Discoveries.pdf"

    c = canvas.Canvas(str(out), pagesize=letter)
    overview_page(c, run, modules, p_cut)
    for mod in modules:
        module_pages(c, run, mod)
    c.save()

    # Also write a small ID map table for reuse
    map_path = run / "Module_Discoveries_ID_map.txt"
    with map_path.open("w") as fh:
        fh.write("module_id\twgcna_color\tfolder\tn_regions\tsig_traits\tmin_p\n")
        for mod in modules:
            traits = ",".join(
                f"{h['trait']}:{h['bicor']:+.3f}:{h['p']:.4g}" for h in mod["hits"]
            )
            n = mod["n_regions"] if mod["n_regions"] is not None else ""
            fh.write(
                f"{mod['id']}\t{mod['color']}\t{mod['folder']}\t{n}\t"
                f"{traits}\t{mod['min_p']:.6g}\n"
            )
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "run",
        nargs="?",
        default="run_minSize100_deepSplit2",
        help="Run folder name under results/ or absolute path",
    )
    ap.add_argument(
        "--p",
        type=float,
        default=0.05,
        help="Nominal bicor p-value cutoff (default 0.05)",
    )
    args = ap.parse_args()
    run = resolve_run(args.run)
    out = build_pdf(run, args.p)
    print(f"Wrote {out}")
    print(f"ID map: {run / 'Module_Discoveries_ID_map.txt'}")


if __name__ == "__main__":
    main()
