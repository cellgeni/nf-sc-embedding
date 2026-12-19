#!/usr/bin/env python3
"""A self-contained HTML report of a results folder: what each run stands for (runs.csv), and per folder (unit) its
figures on the cells' coordinates and comparison figures, its scib-metrics table and figure, and the kNN agreement of
its runs. Figures are embedded (PNG as
base64, SVG inline), so the page opens on its own.

--manifest is a TSV without a header: unit, folder, kind, name, position. kind is unit (a folder, with no file:
position -1), spatial_figure (a PNG of the cells at their coordinates), umap_figure or tsne_figure (a PNG comparing the
runs on their UMAPs or t-SNEs), scib_table, scib_figure, agreement_table or agreement_figure; position indexes --files.
--runs is runs.csv's text. Standard library only.
"""

import argparse
import base64
import csv
import datetime
import html
import io
import sys
from pathlib import Path

STYLE = """
:root { --fg: #1d1f21; --bg: #ffffff; --muted: #5f6368; --line: #dadce0; --head: #f1f3f4; --accent: #1a73e8; }
@media (prefers-color-scheme: dark) {
  :root { --fg: #e8eaed; --bg: #202124; --muted: #9aa0a6; --line: #3c4043; --head: #2d2e31; --accent: #8ab4f8; }
  img { background: #ffffff; }
  .svg { background: #ffffff; border-radius: 4px; }
}
body { font: 15px/1.5 system-ui, -apple-system, "Segoe UI", sans-serif; color: var(--fg); background: var(--bg);
       margin: 0 auto; max-width: 1200px; padding: 16px; }
h1 { font-size: 1.6em; margin-bottom: 0; } h2 { margin-top: 2em; border-bottom: 1px solid var(--line); }
h3 { margin-top: 1.4em; } .muted { color: var(--muted); } a { color: var(--accent); }
nav ul { columns: 3 220px; padding-left: 1.2em; }
.scroll { overflow-x: auto; border: 1px solid var(--line); border-radius: 4px; margin: 8px 0; }
table { border-collapse: collapse; font-size: 13px; white-space: nowrap; }
th, td { padding: 3px 8px; border-bottom: 1px solid var(--line); text-align: left; }
th { background: var(--head); position: sticky; top: 0; } td.num { text-align: right; font-variant-numeric: tabular-nums; }
figure { margin: 12px 0; } figure img, .svg svg { max-width: 100%; height: auto; }
figcaption { color: var(--muted); font-size: 13px; }
"""


def table_html(rows, numeric=True):
    if not rows:
        return "<p class='muted'>Empty.</p>"
    head = "".join(f"<th>{html.escape(c)}</th>" for c in rows[0])
    body = []
    for row in rows[1:]:
        cells = []
        for value in row:
            text = value
            number = None
            if numeric:
                try:
                    number = float(value)
                except ValueError:
                    pass
            if number is not None and value.strip():
                text = f"{number:.3f}" if abs(number) < 1000 and number != int(number) else value
                cells.append(f"<td class='num'>{html.escape(text)}</td>")
            else:
                cells.append(f"<td>{html.escape(text)}</td>")
        body.append("<tr>" + "".join(cells) + "</tr>")
    return f"<div class='scroll'><table><thead><tr>{head}</tr></thead><tbody>{''.join(body)}</tbody></table></div>"


def read_csv(text):
    return [row for row in csv.reader(io.StringIO(text)) if row]


def png(path, caption):
    data = base64.b64encode(Path(path).read_bytes()).decode("ascii")
    return (f"<figure><img alt='{html.escape(caption)}' src='data:image/png;base64,{data}'>"
            f"<figcaption>{html.escape(caption)}</figcaption></figure>")


def svg(path):
    text = Path(path).read_text()
    start = text.find("<svg")
    return f"<div class='svg'>{text[start:] if start >= 0 else ''}</div>"


def anchor(unit):
    return "u-" + "".join(c if c.isalnum() else "-" for c in unit)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--files", nargs="*", default=[])
    parser.add_argument("--runs", help="runs.csv")
    parser.add_argument("--title", default="nf-sc-embedding report")
    parser.add_argument("--version", default="")
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args(argv)

    units = {}
    for line in Path(args.manifest).read_text().splitlines():
        if not line.strip():
            continue
        unit, folder, kind, name, position = line.split("\t")
        entry = units.setdefault(unit, {"dir": folder, "items": []})
        if kind != "unit":
            entry["items"].append((kind, name, args.files[int(position)]))

    parts = [f"<h1>{html.escape(args.title)}</h1>",
             f"<p class='muted'>nf-sc-embedding {html.escape(args.version)} · "
             f"{datetime.date.today().isoformat()} · {len(units)} folders</p>"]
    order = sorted(units, key=lambda u: units[u]["dir"])
    parts.append("<nav><ul>" + "".join(f"<li><a href='#{anchor(u)}'>{html.escape(units[u]['dir'])}</a></li>"
                                       for u in order) + "<li><a href='#runs'>Runs</a></li></ul></nav>")
    for unit in order:
        entry = units[unit]
        items = entry["items"]
        parts.append(f"<h2 id='{anchor(unit)}'>{html.escape(entry['dir'])} "
                     f"<span class='muted'>({html.escape(unit)})</span></h2>")
        spatial = sorted((name, path) for kind, name, path in items if kind == "spatial_figure")
        if spatial:
            parts.append("<h3>Coordinates</h3>")
            parts += [png(path, "cells" if name == "cells" else f"coloured by {name}") for name, path in spatial]
        for kind_figure, title in (("umap_figure", "UMAPs"), ("tsne_figure", "t-SNEs")):
            figures = sorted((name, path) for kind, name, path in items if kind == kind_figure)
            if figures:
                parts.append(f"<h3>{title}</h3>")
                parts += [png(path, "cells" if name == "cells" else f"coloured by {name}") for name, path in figures]
        for kind_table, kind_figure, title in (("scib_table", "scib_figure", "scib-metrics"),
                                                ("agreement_table", "agreement_figure", "kNN agreement")):
            tables = [path for kind, _, path in items if kind == kind_table]
            pictures = [path for kind, _, path in items if kind == kind_figure]
            if tables or pictures:
                parts.append(f"<h3>{title}</h3>")
                parts += [table_html(read_csv(Path(path).read_text())) for path in tables]
                parts += [svg(path) for path in pictures]
        if not items:
            parts.append("<p class='muted'>No figures or scores (--lowdim none, and no --scib).</p>")
    parts.append("<h2 id='runs'>Runs</h2><p class='muted'>What each run name stands for (runs.csv).</p>")
    runs = Path(args.runs).read_text() if args.runs else ""
    parts.append(table_html(read_csv(runs), numeric=False))
    page = (f"<!doctype html><html lang='en'><head><meta charset='utf-8'>"
            f"<meta name='viewport' content='width=device-width, initial-scale=1'>"
            f"<title>{html.escape(args.title)}</title><style>{STYLE}</style></head><body>"
            + "\n".join(parts) + "</body></html>\n")
    Path(f"{args.prefix}.html").write_text(page)
    return 0


if __name__ == "__main__":
    sys.exit(main())
