"""Offline Venn and UpSet views of the same exclusive gene intersections."""

import math
from html import escape


# Coordinates are normalized. Anchors are indexed by the nonzero membership mask
# and lie in the matching exclusive region of the corresponding ellipse layout.
VENN_LAYOUTS = {
    2: (.275, .76, .72, ((.613, .032), (-.613, -.032), (0, 0))),
    3: (.325, .76, 0, (
        (.677, 0), (-.339, .581), (.258, .419), (-.339, -.581),
        (.258, -.419), (-.5, 0), (0, 0),
    )),
    4: (.1, .38, 1.56, (
        (.194, -.516), (.516, .194), (.323, .306), (-.194, .516), (0, -.532),
        (-.306, .323), (0, .371), (-.516, -.194), (.306, -.323), (.532, 0),
        (.371, 0), (-.323, -.306), (0, -.371), (-.371, 0), (0, 0),
    )),
    5: (.2, .32, .24, (
        (.532, .113), (.032, .532), (.355, .258), (-.5, .21), (.387, -.048),
        (-.161, .419), (.339, .081), (-.371, -.403), (-.323, -.21), (.145, .355),
        (.242, .29), (-.452, -.032), (-.355, -.113), (.048, .339), (.242, .177),
        (.274, -.468), (.387, -.242), (.081, -.371), (.145, -.306), (-.29, .242),
        (.355, -.129), (-.21, .306), (.258, -.145), (-.097, -.452), (-.242, -.226),
        (-.032, -.371), (-.065, -.29), (-.29, .161), (-.29, -.048), (-.113, .274), (0, 0),
    )),
}
COLORS = ("#0072b2", "#d55e00", "#009e73", "#cc79a7", "#917000")

PLOT_STYLES = """
.ga-kpi{background:#e9f5f3;border-radius:10px;padding:12px 18px;display:inline-flex;align-items:center;gap:14px;margin:0 0 16px}
.ga-kpi strong{font-size:1.8rem;color:#174b51}
.ga-overlap{padding:12px 0;border-top:1px solid var(--line)}
.ga-overlap summary{cursor:pointer;font-weight:650;padding:8px 0}
.ga-plots{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,360px),1fr));gap:16px}
.ga-plots figure{margin:0;border:1px solid var(--line);border-radius:10px;padding:12px;min-width:0}
.ga-plots figcaption{font-weight:650;margin-bottom:8px}
.ga-venn{display:block;width:100%;max-width:470px;margin:auto;overflow:visible}
.ga-key{display:flex;flex-wrap:wrap;gap:5px 14px;list-style:none;padding:0;margin:6px 0 0;font-size:.87rem}
.ga-key span{margin-right:5px;font-weight:bold}
.ga-venn .region circle{fill:white;stroke:#234c56;stroke-width:1.3}
.ga-venn .region:hover circle,.ga-venn .region:focus circle{fill:#c5eeea;stroke-width:2.5}
.ga-venn .region text{fill:#173e4c;font:600 11px system-ui;text-anchor:middle;dominant-baseline:central}
.ga-upset{overflow:auto;padding-bottom:8px}
.ga-upset svg{display:block;font:12px system-ui;fill:#173e4c}
.ga-upset .gridline{stroke:#dbe7ea;stroke-width:1}
.ga-upset .bar{fill:#236672}
.ga-upset .intersection:hover .bar,.ga-upset .intersection:focus .bar{fill:#007e88;stroke:#103d49;stroke-width:2}
.ga-upset .background-dot{fill:#ccd8de}
.ga-upset .member-dot{fill:#173e4c}
.ga-upset .member-line{stroke:#173e4c;stroke-width:2.5}
.ga-upset .set-bar{fill:#67828c}
.ga-plots .ga-upset-figure{grid-column:1/-1}
.ga-dialog td{vertical-align:top}
.ga-dialog{width:min(74rem,calc(100% - 32px));max-height:80vh;border:1px solid #819aa2;border-radius:12px;padding:18px}
.ga-dialog::backdrop{background:#172b3a99}.ga-dialog header{display:flex;justify-content:space-between;gap:12px;align-items:start}
.ga-dialog h2{margin:0}.ga-dialog table{width:100%}.ga-dialog #ga-genes-table{overflow:auto}
"""

DIALOG = """<dialog class="ga-dialog" id="ga-genes" aria-labelledby="ga-genes-title">
<header><h2 id="ga-genes-title">Intersection genes</h2><form method="dialog"><button autofocus>Close</button></form></header>
<p id="ga-genes-count"></p><div id="ga-genes-table"></div></dialog>
<script>
(() => {
  const dialog = document.getElementById('ga-genes');
  let trigger;
  document.addEventListener('click', event => {
    const link = event.target.closest('[data-ga-intersection]');
    if (!link) return;
    const template = document.getElementById(link.dataset.gaIntersection);
    if (!template) return;
    event.preventDefault();
    trigger = link;
    document.getElementById('ga-genes-title').textContent = template.dataset.title;
    document.getElementById('ga-genes-count').textContent = template.dataset.count;
    document.getElementById('ga-genes-table').replaceChildren(template.content.cloneNode(true));
    dialog.showModal();
  });
  dialog.addEventListener('close', () => trigger?.focus());
})();
</script>"""


def _label(labels, mask):
    return " + ".join(name for bit, name in enumerate(labels) if mask & (1 << bit))


def _venn(labels, patterns, key):
    offset, minor, twist, anchors = VENN_LAYOUTS[len(labels)]
    axis = 175
    ellipses = []
    for i, color in enumerate(COLORS[:len(labels)]):
        angle = math.tau * i / len(labels)
        x, y = 200 + axis * offset * math.cos(angle), 174 + axis * offset * math.sin(angle)
        ellipses.append(
            f'<ellipse cx="{x:.3f}" cy="{y:.3f}" rx="{axis * .63}" ry="{axis * minor}" '
            f'transform="rotate({math.degrees(angle + twist):.3f} {x:.3f} {y:.3f})" '
            f'fill="{color}" fill-opacity=".16" stroke="{color}" stroke-width="1.5"/>'
        )
    regions = []
    for mask, genes in patterns.items():
        x, y = anchors[mask - 1]
        label = escape(f"{_label(labels, mask)} · {len(genes):,} genes", quote=True)
        count = f"{len(genes):,}"
        regions.append(
            f'<a class="region" href="#ga-genes" data-ga-intersection="{key}-{mask}" aria-label="{label}">'
            f'<title>{label}</title><g transform="translate({200 + axis*x:.2f} {174 + axis*y:.2f})">'
            f'<circle r="{max(10, 4 * len(count))}"/><text>{count}</text></g></a>'
        )
    key_items = "".join(
        f'<li><span style="color:{color}" aria-hidden="true">●</span>{escape(label)}</li>'
        for color, label in zip(COLORS, labels)
    )
    return (
        '<figure><figcaption>Venn diagram</figcaption>'
        '<svg class="ga-venn" viewBox="0 -24 400 396" aria-label="Venn regions">'
        f'{"".join(ellipses)}{"".join(regions)}</svg><ul class="ga-key">{key_items}</ul>'
        '<p class="muted">Region areas are schematic. Labels show nonzero counts.</p></figure>'
    )


def _upset(labels, patterns, key):
    if not patterns:
        return '<figure><figcaption>UpSet plot</figcaption><p>No nonzero intersections.</p></figure>'
    ordered = sorted(patterns.items(), key=lambda item: (-len(item[1]), item[0]))
    set_sizes = [sum(len(genes) for mask, genes in ordered if mask & (1 << bit))
                 for bit in range(len(labels))]
    max_set_size = max(set_sizes)
    label_x = 130
    axis_x = label_x + max(210, max(map(len, labels)) * 7)
    column_width, row_height = 68, 29
    baseline, scale_height = 205, 145
    width = axis_x + column_width * len(ordered) + 12
    height = baseline + row_height * len(labels) + 62
    maximum = len(ordered[0][1])
    tick_step = max(1, (maximum + 3) // 4)
    scale_max = ((maximum + tick_step - 1) // tick_step) * tick_step
    grid = []
    for tick in range(0, scale_max + 1, tick_step):
        y = baseline - scale_height * tick / scale_max
        grid.append(f'<line class="gridline" x1="{axis_x}" x2="{width - 12}" y1="{y:.2f}" y2="{y:.2f}"/>'
                    f'<text x="{axis_x - 8}" y="{y + 4:.2f}" text-anchor="end">{tick:,}</text>')
    row_centers = [baseline + 24 + bit * row_height for bit in range(len(labels))]
    rows = []
    for name, center, count in zip(labels, row_centers, set_sizes):
        bar_width = 76 * count / max_set_size
        rows.append(
            f'<rect x="{label_x}" y="{center - 13}" width="{width - label_x - 12}" height="26" fill="#f0f5f7"/>'
            f'<text x="{label_x + 6}" y="{center + 4}">{escape(name)}</text>'
            f'<rect class="set-bar" x="{91 - bar_width:.2f}" y="{center - 6}" width="{bar_width:.2f}" height="12"/>'
            f'<text x="98" y="{center + 4}">{count:,}</text>'
        )
    columns = []
    for index, (mask, genes) in enumerate(ordered):
        count = len(genes)
        x = axis_x + (index + .5) * column_width
        bar_height = scale_height * count / scale_max
        y = baseline - bar_height
        membership = [bool(mask & (1 << bit)) for bit in range(len(labels))]
        members = [center for center, included in zip(row_centers, membership) if included]
        line = (
            f'<line class="member-line" x1="{x:g}" x2="{x:g}" y1="{members[0]}" y2="{members[-1]}"/>'
            if len(members) > 1 else ""
        )
        dots = "".join(
            f'<circle class="{"member-dot" if included else "background-dot"}" cx="{x:g}" cy="{center}" r="5"/>'
            for center, included in zip(row_centers, membership)
        )
        label = escape(f"{_label(labels, mask)}: {count:,} genes", quote=True)
        columns.append(
            f'<a class="intersection" href="#ga-genes" data-ga-intersection="{key}-{mask}" aria-label="{label}">'
            f'<title>{label}</title>'
            f'<rect x="{x - 26:g}" y="{y - 16:.2f}" width="52" height="{row_centers[-1] - y + 27:.2f}" fill="transparent"/>'
            f'<rect class="bar" x="{x - 18:g}" y="{y:.2f}" width="36" height="{bar_height:.2f}"/>'
            f'<text x="{x:g}" y="{y - 7:.2f}" text-anchor="middle">{count:,}</text>{line}{dots}</a>'
        )
    return (
        '<figure class="ga-upset-figure"><figcaption>UpSet plot</figcaption><div class="ga-upset">'
        f'<svg width="{width}" height="{height}" viewBox="0 0 {width} {height}" aria-label="Exclusive gene intersections">'
        f'<text x="{axis_x}" y="24" font-weight="bold">Intersection size (genes)</text>'
        f'{"".join(grid)}{"".join(rows)}{"".join(columns)}'
        f'<text x="15" y="{row_centers[-1] + 33}" font-weight="bold">Set size</text>'
        '</svg></div><p class="muted">Set sizes count significant genes in the shared tested set.</p></figure>'
    )


def _gene_table(genes, analyses):
    rows = []
    for gene in sorted(genes):
        records = [stats.get(gene, {}) for _, stats in analyses]
        names = dict.fromkeys(name for record in records for name in record.get("names", ()))
        cells = [f"<td>{escape(gene)}</td><td>{escape(', '.join(names) or 'Unavailable')}</td>"]
        for record in records:
            statistics = "".join(
                f"<dt>{escape(name)}</dt><dd>{escape(value)}</dd>"
                for name, value in record.get("statistics", {}).items()
            )
            other = f"<details><summary>Reported statistics</summary><dl>{statistics}</dl></details>" if statistics else ""
            cells.append(
                "<td>"
                f"<div>P: {escape(record.get('p') or 'Unavailable')}</div>"
                f"<div>BH FDR: {escape(record.get('fdr') or 'Unavailable')}</div>"
                f"<div>Bonferroni: {escape(record.get('bonferroni') or 'Unavailable')}</div>"
                f"{other}</td>"
            )
        rows.append(f'<tr>{"".join(cells)}</tr>')
    headers = "".join(f'<th scope="col">{escape(label)}</th>' for label, _ in analyses)
    return (
        "<p>Values are as reported by each method. Confidence intervals are shown under reported "
        "statistics when supplied by the result file.</p>"
        '<table><thead><tr><th scope="col">Gene ID</th><th scope="col">Gene name</th>'
        f'{headers}</tr></thead><tbody>{"".join(rows)}</tbody></table>'
    )


def render_plots(labels, patterns, key, analyses=()):
    """Generate both views and a single gene-list template per intersection."""
    templates = []
    for mask, genes in patterns.items():
        title = escape(_label(labels, mask), quote=True)
        templates.append(
            f'<template id="{key}-{mask}" data-title="{title}" data-count="{len(genes):,} genes">'
            f'{_gene_table(genes, analyses)}</template>'
        )
    venn = _venn(labels, patterns, key) if len(labels) in VENN_LAYOUTS else ""
    return f'<div class="ga-plots">{venn}{_upset(labels, patterns, key)}</div>{"".join(templates)}'
