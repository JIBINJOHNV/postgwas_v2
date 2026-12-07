"""Build the interactive, clickable workflow-at-a-glance HTML page.

Unlike the original postgwas-workflow.html (a base64-embedded PNG with ~80
hand-computed absolute-position <a> overlay rectangles), this version embeds
the SVG rendering of the same figure (out/postgwas-workflow.svg) directly in
the page. Every box, box title, and tool name was given a real URL via
matplotlib's Artist.set_url() when the figure was built (see generate.py),
and matplotlib's SVG backend turns each of those into a native
<a xlink:href="..."> wrapping the corresponding shape/text -- so the links
are exact, trivially kept in sync with the figure (same data.py drives both),
and need no coordinate bookkeeping at all.

An accessible fallback list (every link, as visible text) is included via a
<details> element, mirroring the structure of the original file, generated
from the same data so it can never drift from the figure.
"""
import os
import re

from data import BOXES, FOOTNOTE

HERE = os.path.dirname(__file__)
SVG_PATH = os.path.join(HERE, "out", "postgwas-workflow.svg")
OUT_PATH = os.path.join(HERE, "out", "postgwas-workflow.html")


def load_inline_svg():
    svg = open(SVG_PATH, encoding="utf-8").read()
    # Drop the XML prolog/doctype; browsers don't need them for inline SVG.
    start = svg.index("<svg")
    svg = svg[start:]
    # Make it scale to the page width instead of a fixed point size, while
    # keeping the original aspect ratio via the existing viewBox.
    svg = re.sub(
        r'width="[0-9.]+pt" height="[0-9.]+pt"',
        'width="100%" height="auto" role="img" '
        'aria-label="PostGWAS workflow at a glance"',
        svg,
        count=1,
    )
    return svg


def _link(text, href):
    return '<a href="%s" target="_blank" rel="noopener">%s</a>' % (href, text)


def collect_links():
    """One group per box: a rendered label (itself linked, or built from
    title_rich with each named piece linked in place) plus a separate list
    of its tool links -- in the same order boxes/tools appear in data.py,
    so this list and the figure can never drift apart.
    """
    groups = []
    for b in BOXES:
        if b.get("title_rich"):
            label_html = "".join(
                _link(txt, h) if h else txt for txt, h in b["title_rich"]
            )
            plain_label = "".join(t for t, _ in b["title_rich"])
        else:
            plain_label = b["title"].replace("\n", " ")
            href = b.get("href")
            label_html = _link(plain_label, href) if href else plain_label

        tool_links = [(t[0], t[1]) for t in b.get("tools", []) if isinstance(t, tuple) and t[1]]
        if label_html == plain_label and not tool_links:
            continue  # nothing clickable in this box at all
        groups.append((plain_label, label_html, tool_links))
    return groups


def build_fallback_list_html():
    parts = []
    for plain_label, label_html, tool_links in collect_links():
        parts.append("<li>" + label_html)
        if tool_links:
            parts.append(" &mdash; " + ", ".join(_link(n, h) for n, h in tool_links))
        parts.append("</li>")
    return "\n".join(parts)


PAGE_TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>PostGWAS workflow at a glance</title>
<meta name="viewport" content="width=device-width, initial-scale=1">
<style>
  :root {{
    color-scheme: light;
  }}
  body {{
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Helvetica, Arial, sans-serif;
    margin: 0;
    padding: 1.5rem;
    background: #ffffff;
    color: #1f2937;
  }}
  h1 {{
    font-size: 1.25rem;
    margin: 0 0 0.25rem 0;
  }}
  p.sub {{
    margin: 0 0 1.25rem 0;
    color: #4b5563;
    font-size: 0.92rem;
  }}
  .figure-wrap {{
    max-width: 1280px;
    margin: 0 auto;
    border: 1px solid #e5e7eb;
    border-radius: 8px;
    padding: 0.75rem;
    overflow-x: auto;
  }}
  .figure-wrap svg a {{
    cursor: pointer;
  }}
  .figure-wrap svg a:hover {{
    opacity: 0.72;
  }}
  details {{
    max-width: 1280px;
    margin: 1.25rem auto 0 auto;
    border-top: 1px solid #e5e7eb;
    padding-top: 0.75rem;
  }}
  summary {{
    cursor: pointer;
    font-weight: 600;
    font-size: 0.92rem;
  }}
  details ul {{
    columns: 2;
    column-gap: 2rem;
    padding-left: 1.1rem;
    font-size: 0.88rem;
    line-height: 1.55;
  }}
  details li {{
    break-inside: avoid;
    margin-bottom: 0.35rem;
  }}
  a {{
    color: #205d88;
  }}
</style>
</head>
<body>
  <h1>PostGWAS workflow at a glance</h1>
  <p class="sub">
    Click any step, box title, or tool name below to open its wiki page or
    tutorial on GitHub. (Opens in a new tab.)
  </p>
  <div class="figure-wrap">
{svg}
  </div>
  <details>
    <summary>Browse workflow links as a list</summary>
    <ul>
{fallback_list}
    </ul>
  </details>
</body>
</html>
"""


def main():
    svg = load_inline_svg()
    fallback = build_fallback_list_html()
    html = PAGE_TEMPLATE.format(svg=svg, fallback_list=fallback)
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        f.write(html)
    print("wrote", OUT_PATH, "(%d bytes)" % os.path.getsize(OUT_PATH))
    print("link groups:", len(collect_links()))


if __name__ == "__main__":
    main()
