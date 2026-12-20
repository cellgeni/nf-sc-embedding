"""Draws the pipeline diagram on the README and the docs home: docs/assets/pipeline.svg.

One lane per group of routes that chain the same steps, one column per kind of step, each step a chip in its column:
solid for a route's default step, dashed for a step the runs sheet adds, tinted for a step that corrects for batches.
Edit LANES when a route or a step is added, then run, from the repository root (standard library only):

    python3 docs/_scripts/diagram/pipeline.py
"""
import html
import pathlib

OUT = pathlib.Path(__file__).resolve().parents[2] / "assets" / "pipeline.svg"
FONT = "font-family:Inter,Helvetica,Arial,sans-serif"
MONO = "Menlo,Consolas,monospace"
X0 = 200
# a column name's | breaks it into lines
COLS = [("Read and pool", 150), ("Normalise and select", 220), ("Regress, scale", 140), ("Embed", 250),
        ("Integrate", 120), ("Low-dimensional|visualisation", 130), ("Embedding|metrics", 130)]
# (routes joined by |, colour, the chips of each of the first five columns); a chip is (text, style), where style
# holds o for a step the runs sheet adds (dashed) and b for a step that corrects for batches (tinted)
LANES = [
    ("gex:pca", "#2db572", [[], [("log1p | Pearson | PFlog", ""), ("HVG", "")], [("regress", "ob"), ("scale", "ob")],
                            [("PCA", "")], [("Harmony", "ob")]]),
    ("gex:scvi|gex:scanvi|gex:bivi", "#0570b0", [[], [("log1p", ""), ("HVG", "")], [],
                                                [("scVI", ""), ("scANVI", ""), ("biVI", "")], [("in the model", "b")]]),
    ("gex:banksy", "#e6550d", [[], [("log1p", "")], [], [("BANKSY", "")], [("Harmony", "ob")]]),
    ("gex:resolvi|gex:scviva", "#a63603", [[], [], [], [("ResolVI", ""), ("scVI", ""), ("scVIVA", "")],
                                           [("in the model", "b")]]),
    ("atac:lsi|atac:spectral", "#756bb1", [[], [("accessible peaks", ""), ("TF-IDF", "")], [],
                                           [("LSI", ""), ("spectral", "")], [("Harmony", "ob")]]),
    ("atac:peakvi", "#c51b8a", [[], [("accessible peaks", "")], [], [("PeakVI", "")], [("in the model", "b")]]),
    ("multiome:wnn|multiome:mofa|multiome:spectral", "#636363",
     [[], [], [], [("WNN", ""), ("MOFA+", ""), ("joint spectral", "")], []]),
    ("multiome:multivi", "#252525", [[], [], [], [("MultiVI", "")], [("in the model", "b")]]),
]
SHARED = [(0, ["10x to AnnData,", "metadata,", "pool or split,", "shared cells", "(multiome)"]),
          (5, ["UMAP,", "t-SNE,", "figures"]), (6, ["scib-metrics,", "kNN agreement,", "report.html"])]
NOTES = ["The models take the batch as a covariate (--batch_key by default); scale corrects for batches with scale_by, "
         "and regress with a batch column.",
         "The joint multiome routes read a gex run and an atac run of the same cells."]
TOP, STEP = 82, 50


def width(text):
    return round(7.4 * len(text)) + 16


def chip(x, y, text, color, style):
    dash = ' stroke-dasharray="4 3"' if "o" in style else ""
    fill = f'fill="{color}" fill-opacity=".16"' if "b" in style else 'fill="#fff"'
    back = f'<rect x="{x}" y="{y}" width="{width(text)}" height="22" rx="11" fill="#fff"/>' if "b" in style else ""
    return (f'{back}<rect x="{x}" y="{y}" width="{width(text)}" height="22" rx="11" {fill} stroke="{color}" '
            f'stroke-width="1.5"{dash}/><text x="{x + width(text) / 2}" y="{y + 15}" text-anchor="middle" '
            f'font-size="12" fill="#222">{html.escape(text)}</text>')


def svg():
    xs, x = [], X0
    for _, w in COLS:
        xs.append(x)
        x += w
    W = x + 10
    bottom = TOP + STEP * (len(LANES) - 1) + 22
    H = bottom + 96
    s = [f'<svg viewBox="0 0 {W} {H}" width="{W}" height="{H}" style="{FONT}" xmlns="http://www.w3.org/2000/svg">',
         '<title>nf-sc-embedding: routes and their steps</title>',
         f'<rect width="{W}" height="{H}" fill="#fff"/>']
    bx0, bx1 = xs[2] + 4, xs[4] + COLS[4][1] - 8
    s.append(f'<path d="M{bx0} 24 V16 H{bx1} V24" fill="none" stroke="#888" stroke-width="1.2"/>')
    s.append(f'<text x="{(bx0 + bx1) / 2}" y="11" text-anchor="middle" font-size="12" fill="#555">batch correction: '
             f'before, inside or after the embedding</text>')
    for (name, w), cx in zip(COLS, xs):
        s.append(f'<rect x="{cx}" y="52" width="{w - 8}" height="{bottom - 40}" rx="8" fill="#f4f5f7"/>')
        lines = name.split("|")
        for j, line in enumerate(lines):
            s.append(f'<text x="{cx + (w - 8) / 2}" y="{42 - 15 * (len(lines) - 1 - j)}" text-anchor="middle" '
                     f'font-size="13" font-weight="600" fill="#333">{line}</text>')
    s.append(f'<text x="{X0 - 14}" y="42" text-anchor="end" font-size="13" font-weight="600" fill="#333">Routes</text>')
    for i, (name, color, cells) in enumerate(LANES):
        y = TOP + STEP * i
        s.append(f'<line x1="{X0 - 6}" y1="{y + 11}" x2="{W - 14}" y2="{y + 11}" stroke="{color}" stroke-width="5" '
                 f'stroke-linecap="round" opacity=".85"/>')
        parts = name.split("|")
        for j, part in enumerate(parts):
            s.append(f'<text x="{X0 - 14}" y="{y + 16 + 15 * (j - (len(parts) - 1) / 2)}" text-anchor="end" '
                     f'font-size="13" font-weight="600" font-family="{MONO}" fill="{color}">{html.escape(part)}</text>')
        for (_, cw), cx, items in zip(COLS, xs, cells):
            total = sum(width(t) for t, _ in items) + 6 * (len(items) - 1)
            px = cx + (cw - 8 - total) / 2
            for t, style in items:
                s.append(chip(px, y, t, color, style))
                px += width(t) + 6
    for k, lines in SHARED:
        cx, cw = xs[k], COLS[k][1]
        s.append(f'<rect x="{cx + 8}" y="{TOP - 12}" width="{cw - 24}" height="{bottom - TOP + 24}" rx="10" '
                 f'fill="#fff" stroke="#555" stroke-width="1.5"/>')
        mid = (TOP + bottom) / 2 - 8 * (len(lines) - 1)
        for j, line in enumerate(lines):
            s.append(f'<text x="{cx + (cw - 8) / 2}" y="{mid + 16 * j + 4}" text-anchor="middle" font-size="12" '
                     f'fill="#222">{line}</text>')
    ly, lx = bottom + 30, X0
    for text, style in [("a route's default step", ""), ("a step the runs sheet adds", "o"),
                        ("corrects for batches", "b")]:
        s.append(chip(lx, ly, text, "#555", style))
        lx += width(text) + 18
    for j, line in enumerate(NOTES):
        s.append(f'<text x="{X0}" y="{ly + 44 + 17 * j}" font-size="12" fill="#555">{html.escape(line)}</text>')
    s.append("</svg>")
    return "\n".join(s) + "\n"


if __name__ == "__main__":
    OUT.write_text(svg())
    print(OUT)
