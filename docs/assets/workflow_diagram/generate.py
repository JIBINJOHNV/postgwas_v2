"""Render the PostGWAS workflow-at-a-glance figure from data.py.

Outputs:
  out/postgwas-workflow-at-a-glance.png   (static, for the README)
  out/postgwas-workflow.svg               (vector, link-annotated)
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

from data import BOXES, ARROWS, FOOTNOTE, CANVAS_W, CANVAS_H, LINK_COLOR

OUT = os.path.join(os.path.dirname(__file__), "out")
os.makedirs(OUT, exist_ok=True)

BY_ID = {b["id"]: b for b in BOXES}

# Collected after each box is drawn: (text_artist, href_or_None) runs that
# must be laid out left-to-right with a real measured advance, keyed by a
# shared baseline y so later segments start where earlier ones end.
PENDING_ROWS = []  # list of dict(segments=[Text,...], start_x, y, center=bool, total_width=None)


def box_center(b):
    return (b["x"] + b["w"] / 2, b["y"] + b["h"] / 2)


def box_edge_point(b, towards_xy):
    cx, cy = box_center(b)
    tx, ty = towards_xy
    dx, dy = tx - cx, ty - cy
    if dx == 0 and dy == 0:
        return (cx, cy)
    hw, hh = b["w"] / 2, b["h"] / 2
    scale_candidates = []
    if dx != 0:
        scale_candidates.append(hw / abs(dx))
    if dy != 0:
        scale_candidates.append(hh / abs(dy))
    s = min(scale_candidates)
    return (cx + dx * s, cy + dy * s)


def queue_rich_row(ax, x, y, segments, fontsize, ha="left", max_width=None,
                    line_height=None, leading=None):
    """segments: list of (text, href_or_None, bold, color_or_None).

    Each segment is an atomic unit (a tool name together with its trailing
    separator, so wrapping never splits a name from its comma). Creates each
    Text artist at a provisional position; real positions (including line
    wrapping against max_width) are fixed up in `layout_rich_rows` once real
    text extents are known.
    """
    texts = []
    for text, href, bold, color in segments:
        t = ax.text(x, y, text, ha="left", va="top", fontsize=fontsize,
                     fontweight="bold" if bold else "normal",
                     color=color or ("#374151"))
        if href:
            t.set_url(href)
        texts.append(t)
    PENDING_ROWS.append(dict(segments=texts, start_x=x, y=y, ha=ha,
                              max_width=max_width,
                              line_height=line_height or (fontsize * 0.16),
                              leading=leading or segments[0] and None))


def layout_rich_rows(fig, ax):
    fig.canvas.draw()  # one measuring pass
    renderer = fig.canvas.get_renderer()
    inv = ax.transData.inverted()

    def width_of(t):
        bbox = t.get_window_extent(renderer=renderer)
        (x0, _), (x1, _) = inv.transform((bbox.x0, bbox.y0)), inv.transform((bbox.x1, bbox.y1))
        return x1 - x0

    for row in PENDING_ROWS:
        widths = [width_of(t) for t in row["segments"]]
        max_w = row["max_width"]
        if max_w is None:
            lines = [list(range(len(row["segments"])))]
        else:
            lines, cur, cur_w = [], [], 0.0
            for i, w in enumerate(widths):
                if cur and cur_w + w > max_w:
                    lines.append(cur)
                    cur, cur_w = [], 0.0
                cur.append(i)
                cur_w += w
            if cur:
                lines.append(cur)
        for li, line_idxs in enumerate(lines):
            total = sum(widths[i] for i in line_idxs)
            if row["ha"] == "center":
                cursor = row["start_x"] - total / 2
            else:
                cursor = row["start_x"]
            y = row["y"] - li * row["line_height"]
            for i in line_idxs:
                t = row["segments"][i]
                t.set_position((cursor, y))
                cursor += widths[i]


def draw_box(ax, b):
    style = b["style"]
    patch = FancyBboxPatch(
        (b["x"], b["y"]), b["w"], b["h"],
        boxstyle="round,pad=0.4,rounding_size=1.0",
        linewidth=1.6, edgecolor=style["edge"], facecolor=style["fill"],
        mutation_aspect=1,
    )
    ax.add_patch(patch)

    pad_x = 2.2
    cursor_y = b["y"] + b["h"] - 2.8
    title_fs = b.get("title_fontsize", 12.5)
    center = b.get("center", False)
    ha = "center" if center else "left"
    title_x = b["x"] + b["w"] / 2 if center else b["x"] + pad_x
    line_h = title_fs * 0.135

    if b.get("number"):
        badge_r = 1.6
        bx = b["x"] + pad_x + badge_r
        by = cursor_y - 0.1
        ax.add_patch(plt.Circle((bx, by), badge_r, facecolor="#dbe6f3",
                                 edgecolor=style["edge"], linewidth=1.0, zorder=3))
        ax.text(bx, by, str(b["number"]), ha="center", va="center",
                fontsize=9.5, fontweight="bold", color=style["title"], zorder=4)
        title_x = bx + badge_r + 1.8

    title_rich = b.get("title_rich")
    if title_rich:
        segments = [(txt, href, True, style["title"]) for txt, href in title_rich]
        row_x = b["x"] + b["w"] / 2 if center else title_x
        queue_rich_row(ax, row_x, cursor_y, segments, fontsize=title_fs,
                       ha="center" if center else "left")
        cursor_y -= line_h + 1.1
    else:
        title_lines = b["title"].split("\n")
        title_href = b.get("href")
        for i, line in enumerate(title_lines):
            t = ax.text(title_x, cursor_y - i * line_h, line,
                         ha=ha, va="top", fontsize=title_fs, fontweight="bold",
                         color=style["title"])
            if title_href:
                t.set_url(title_href)
        cursor_y -= len(title_lines) * line_h + 1.1

    desc_x = b["x"] + b["w"] / 2 if center else b["x"] + pad_x
    for i, line in enumerate(b.get("desc", [])):
        weight = "bold" if b.get("bold_desc_line") == i else "normal"
        ax.text(desc_x, cursor_y, line, ha=ha, va="top", fontsize=9.6,
                 fontweight=weight, color=style["text"])
        cursor_y -= 2.0

    tools = b.get("tools")
    if tools:
        cursor_y -= 0.5
        items = [(t if isinstance(t, tuple) else (t, None)) for t in tools]
        segments = []
        if not center:
            segments.append(("Tools: ", None, False, "#6b7280"))
        for i, (name, href) in enumerate(items):
            # Each name is fused with its trailing separator into ONE atomic
            # segment so line-wrapping can never split a name from its comma.
            suffix = ", " if i < len(items) - 1 else ""
            segments.append((name + suffix, href, bool(href), LINK_COLOR if href else "#4b5563"))
        row_x = (b["x"] + b["w"] / 2) if center else desc_x
        content_w = b["w"] - 2 * pad_x
        queue_rich_row(ax, row_x, cursor_y, segments, fontsize=9.3,
                       ha="center" if center else "left",
                       max_width=content_w, line_height=2.0)


def draw_arrow(ax, a):
    src, dst = BY_ID[a["src"]], BY_ID[a["dst"]]
    c_src, c_dst = box_center(src), box_center(dst)
    style = a.get("style", "straight")
    bold = a.get("bold", False)
    color = "#15573a" if bold else "#6b7280"
    lw = 2.0 if bold else 1.4

    if style == "arc":
        p0 = (c_src[0], src["y"] + src["h"])
        p1 = (c_dst[0], dst["y"] + dst["h"])
        conn = "arc3,rad=%s" % a.get("rad", -0.3)
        arrow = FancyArrowPatch(p0, p1, connectionstyle=conn,
                                  arrowstyle="-|>", mutation_scale=14,
                                  linewidth=lw, color=color, zorder=1,
                                  shrinkA=2, shrinkB=2)
        ax.add_patch(arrow)
        mx, my = (p0[0] + p1[0]) / 2, max(p0[1], p1[1]) + 7.5
    elif style == "under":
        # A pair of arrows feeding back between two side-by-side boxes is
        # routed through the blank band beneath both of them (rather than
        # the narrow side-gap between them, which is too tight for a label),
        # at a fixed absolute y, approaching each box from below.
        y = a["y"]
        x_src = a.get("src_x", c_src[0])
        x_dst = a.get("dst_x", c_dst[0])
        p0, p1 = (x_src, y), (x_dst, y)
        arrow = FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=13,
                                  linewidth=lw, color=color, zorder=1,
                                  shrinkA=0, shrinkB=0)
        ax.add_patch(arrow)
        mx, my = (p0[0] + p1[0]) / 2, y + 0.55
    elif style == "down":
        # A straight vertical drop from a source box's bottom edge into the
        # wide synthesis bar directly beneath it -- avoids the generic
        # edge-intersection math picking a side edge when a box is much
        # wider than it is tall relative to the line of sight to the target.
        x = a.get("x", c_src[0])
        p0 = (x, src["y"])
        p1 = (x, dst["y"] + dst["h"])
        arrow = FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=13,
                                  linewidth=lw, color=color, zorder=1)
        ax.add_patch(arrow)
        mx, my = p0[0], (p0[1] + p1[1]) / 2
    else:
        p0 = box_edge_point(src, c_dst)
        p1 = box_edge_point(dst, c_src)
        linestyle = "dashed" if style == "dashed" else "solid"
        arrow = FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=13,
                                  linewidth=lw, color=color, linestyle=linestyle,
                                  zorder=1)
        ax.add_patch(arrow)
        mx, my = (p0[0] + p1[0]) / 2, (p0[1] + p1[1]) / 2 + 1.3

    if a.get("label"):
        ax.text(mx, my, a["label"], ha="center", va="center", fontsize=8.4,
                 fontweight="bold" if bold else "normal",
                 color=color,
                 bbox=dict(boxstyle="round,pad=0.18", facecolor="white",
                           edgecolor="none", alpha=0.95), zorder=2)


def build_figure():
    global PENDING_ROWS
    PENDING_ROWS = []
    fig, ax = plt.subplots(figsize=(16.0, 12.6), dpi=150)
    ax.set_xlim(0, CANVAS_W)
    # Extra headroom above the top row so the sample_sheet -> harmonisation
    # arc (which bulges above both boxes' top edge) is never clipped.
    ax.set_ylim(-7, CANVAS_H + 8)
    ax.axis("off")
    ax.set_aspect("equal")

    for a in ARROWS:
        draw_arrow(ax, a)
    for b in BOXES:
        draw_box(ax, b)

    fy = -6.2
    for line in FOOTNOTE:
        ax.text(2, fy, line, ha="left", va="top", fontsize=8.6, color="#374151")
        fy -= 1.9

    layout_rich_rows(fig, ax)
    fig.tight_layout(pad=0.4)
    return fig


def main():
    fig = build_figure()
    png_path = os.path.join(OUT, "postgwas-workflow-at-a-glance.png")
    svg_path = os.path.join(OUT, "postgwas-workflow.svg")
    fig.savefig(png_path, format="png")
    fig.savefig(svg_path, format="svg")
    print("wrote", png_path)
    print("wrote", svg_path)


if __name__ == "__main__":
    main()
