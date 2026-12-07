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


def box_top(b):
    return b["y"] + b["h"]


def box_bottom(b):
    return b["y"]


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


# Every connector in the figure is drawn as an orthogonal (right-angle)
# polyline -- the standard flowchart convention -- never a diagonal line or
# a freehand curve. One routine builds the waypoints for each of a handful
# of named shapes; one routine draws whatever waypoints it is given, with a
# single arrowhead at the very end. Nothing is drawn on a diagonal, so
# nothing in the figure reads as a stray or "drifting" line.


def _waypoints_straight(src, dst, a):
    """Two boxes that already share a row (same y) or a column (same x):
    a direct line between the facing edges, at an optional explicit
    coordinate (src_x/dst_x/y) when the default center would do the wrong
    thing (e.g. a wide box whose center is not where the line should land).
    """
    same_row = abs(box_center(src)[1] - box_center(dst)[1]) < 0.01
    if same_row:
        y = a.get("y", box_center(src)[1])
        left, right = (src, dst) if src["x"] < dst["x"] else (dst, src)
        x0 = left["x"] + left["w"]
        x1 = right["x"]
        p0 = (x0, y) if left is src else (x1, y)
        p1 = (x1, y) if left is src else (x0, y)
        return [p0, p1]
    # Same column (vertical): src above dst, or dst above src.
    x = a.get("x", box_center(src)[0])
    if box_center(src)[1] > box_center(dst)[1]:
        return [(x, box_bottom(src)), (x, box_top(dst))]
    return [(x, box_top(src)), (x, box_bottom(dst))]


def _box_edge_point(b, towards_xy):
    """Where a straight line from this box's center toward towards_xy exits
    the box's rectangle -- used only for direct (single-segment) arrows
    between two boxes that are diagonally offset but have a clear line of
    sight to each other (nothing else sits between them)."""
    cx, cy = box_center(b)
    tx, ty = towards_xy
    dx, dy = tx - cx, ty - cy
    if dx == 0 and dy == 0:
        return (cx, cy)
    hw, hh = b["w"] / 2, b["h"] / 2
    candidates = []
    if dx != 0:
        candidates.append(hw / abs(dx))
    if dy != 0:
        candidates.append(hh / abs(dy))
    s = min(candidates)
    return (cx + dx * s, cy + dy * s)


def _waypoints_direct(src, dst, a):
    """A genuinely direct line: nothing sits between these two boxes, so
    (unlike `elbow`) no bend is needed at all. Used only where a straight
    line between the box centers would not pass through a third box."""
    p0 = _box_edge_point(src, box_center(dst))
    p1 = _box_edge_point(dst, box_center(src))
    return [p0, p1]


def _waypoints_elbow(src, dst, a):
    """General case for two boxes in different rows whose centers are not
    aligned: out of the near (facing) edge, one bend halfway across the
    gap between the rows, into the facing edge of the other box. A single
    shape covers "flows down" and "flows up" by picking the edges that
    actually face each other.

    dst_edge="left"/"right" switches the final leg to enter dst's SIDE
    edge instead of its top/bottom: straight out of src, straight down (or
    up) to dst_y, then straight across into dst's side. Used when a plain
    top/bottom approach would cross a third connector that already fills
    the whole gap between the two rows -- entering from the side, below
    (or above) that connector, reaches dst without crossing it.
    """
    sx = a.get("src_x", box_center(src)[0])
    src_above = box_center(src)[1] > box_center(dst)[1]
    dst_edge = a.get("dst_edge")
    if dst_edge in ("left", "right"):
        y_src = box_bottom(src) if src_above else box_top(src)
        y_dst = a["dst_y"]
        x_dst = dst["x"] if dst_edge == "left" else dst["x"] + dst["w"]
        return [(sx, y_src), (sx, y_dst), (x_dst, y_dst)]
    dx = a.get("dst_x", box_center(dst)[0])
    if src_above:
        y_src, y_dst = box_bottom(src), box_top(dst)
    else:
        y_src, y_dst = box_top(src), box_bottom(dst)
    y_bend = y_src + (y_dst - y_src) * a.get("bend_frac", 0.5)
    return [(sx, y_src), (sx, y_bend), (dx, y_bend), (dx, y_dst)]


def _waypoints_arch(src, dst, a):
    """Two boxes in the same row with something between them: a staple
    that leaves the TOP of src, clears everything in the row, and drops
    into the TOP of dst (side="top") -- or the mirror image along the
    BOTTOM of both (side="bottom"), used for a feedback pair that loops
    underneath two side-by-side boxes instead of squeezing through the
    narrow gap between them.
    """
    sx = a.get("src_x", box_center(src)[0])
    dx = a.get("dst_x", box_center(dst)[0])
    side = a.get("side", "top")
    if side == "top":
        edge_src, edge_dst = box_top(src), box_top(dst)
        y_track = max(edge_src, edge_dst) + a["offset"]
    else:
        edge_src, edge_dst = box_bottom(src), box_bottom(dst)
        y_track = min(edge_src, edge_dst) - a["offset"]
    return [(sx, edge_src), (sx, y_track), (dx, y_track), (dx, edge_dst)]


WAYPOINT_BUILDERS = {
    "straight": _waypoints_straight,
    "direct": _waypoints_direct,
    "elbow": _waypoints_elbow,
    "arch": _waypoints_arch,
}


def _segment_lengths(waypoints):
    return [abs(x1 - x0) + abs(y1 - y0)
            for (x0, y0), (x1, y1) in zip(waypoints, waypoints[1:])]


def draw_arrow(ax, a):
    src, dst = BY_ID[a["src"]], BY_ID[a["dst"]]
    style = a.get("style", "straight")
    bold = a.get("bold", False)
    dashed = a.get("dashed", False)
    color = "#15573a" if bold else "#6b7280"
    lw = 2.1 if bold else 1.5

    waypoints = WAYPOINT_BUILDERS[style](src, dst, a)
    xs, ys = [p[0] for p in waypoints], [p[1] for p in waypoints]

    ax.plot(xs, ys, color=color, linewidth=lw, zorder=1,
            linestyle="dashed" if dashed else "solid",
            solid_capstyle="round", dash_capstyle="round",
            solid_joinstyle="round")
    # A short FancyArrowPatch laid exactly over the final segment supplies
    # the arrowhead; its own line redraws that one segment, which is
    # harmless since it is identical in color/width to the line beneath it.
    head = FancyArrowPatch(waypoints[-2], waypoints[-1], arrowstyle="-|>",
                            mutation_scale=13, linewidth=lw, color=color,
                            linestyle="dashed" if dashed else "solid",
                            shrinkA=0, shrinkB=0, zorder=1)
    ax.add_patch(head)

    if a.get("label"):
        lengths = _segment_lengths(waypoints)
        i = max(range(len(lengths)), key=lambda k: lengths[k])
        (x0, y0), (x1, y1) = waypoints[i], waypoints[i + 1]
        mx, my = (x0 + x1) / 2, (y0 + y1) / 2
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
    ax.set_ylim(10, CANVAS_H + 3)
    ax.axis("off")
    ax.set_aspect("equal")

    for a in ARROWS:
        draw_arrow(ax, a)
    for b in BOXES:
        draw_box(ax, b)

    fy = 13.8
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
