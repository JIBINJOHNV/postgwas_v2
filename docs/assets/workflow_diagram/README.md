# Workflow-at-a-glance diagram generator

Regenerates the two files in `docs/assets/`:

- `postgwas-workflow-at-a-glance.png` — the static figure embedded in the
  project README.
- `postgwas-workflow.html` — an interactive version of the same figure:
  every step, box title and named tool is a real hyperlink to its wiki page
  or tutorial, plus an accessible text-list fallback.

## Why this exists

The previous versions of these two files had no generator: the PNG was a
one-off Matplotlib export with no surviving source, and the HTML was a
hand-maintained set of ~80 absolutely-positioned invisible `<a>` overlays
computed by eye against the PNG's pixel coordinates. Any future change to
the workflow (a renamed module, a new tool, a moved box) meant re-deriving
both files by hand and risking the two drifting out of sync with each other
and with the wiki.

This directory is the single source of truth instead: `data.py` describes
every box, arrow and link once; `generate.py` renders the PNG/SVG from it;
`build_html.py` turns the SVG into the interactive page. The PNG and the
HTML are always built from the same data and can never show different
information.

## How the linking works

Every clickable element (a box's title, an individual tool name) is given
its real URL via Matplotlib's `Artist.set_url()` when the figure is drawn.
Matplotlib's SVG backend turns each of those into a native
`<a xlink:href="...">` wrapping the element, so `build_html.py` only needs
to inline that SVG — there is no coordinate bookkeeping, and the links can
never drift relative to the boxes they sit on.

## Regenerating

```bash
cd docs/assets/workflow_diagram
python3 generate.py    # writes out/postgwas-workflow-at-a-glance.png and out/postgwas-workflow.svg
python3 build_html.py  # writes out/postgwas-workflow.html, built from that SVG
cp out/postgwas-workflow-at-a-glance.png out/postgwas-workflow.html ..
```

The intermediate `postgwas-workflow.svg` is a build artifact (not committed)
— only the two files `build_html.py` and the README reference are published.

Requires `matplotlib>=3.7` (already a project dependency).

## Editing the diagram

Everything you are likely to need to change lives in `data.py`:

- `BOXES` — one dict per box: position/size, colour style, title, body
  text, optional link, and an optional `tools` list of `(name, url)` pairs
  rendered as a linked "Tools: ..." line.
- `ARROWS` — one dict per connector: source/destination box ids, visual
  style (`straight`, `dashed`, `arc`, `under`, `down`), and an optional
  label.
- `FOOTNOTE` — the small print under the figure.

After editing `data.py`, just rerun `generate.py` and `build_html.py` and
inspect the output PNG before committing.
