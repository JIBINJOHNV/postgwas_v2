"""Project the rendered run-report evidence into spreadsheet-friendly fields."""

from html.parser import HTMLParser


def summary_field_text(value):
    """Use the same precision and boolean spelling in both report formats."""
    if isinstance(value, bool):
        return str(value).lower()
    return "" if value is None else str(value)


class _EvidenceParser(HTMLParser):
    """Read the report's tables and visible audit text, without navigation."""

    _blocks = frozenset({"h2", "h3", "h4", "h5", "h6", "p", "summary", "li", "div", "pre"})

    def __init__(self):
        super().__init__()
        self.events = []
        self.parts = []
        self.heading = None
        self.table = None
        self.row = None
        self.cell = None
        self.skip = None

    def _text(self):
        result = " ".join("".join(self.parts).split())
        self.parts.clear()
        return result

    def _flush(self):
        if value := self._text():
            self.events.append((self.heading or "text", value))

    def handle_starttag(self, tag, attrs):
        if self.skip:
            return
        if tag in {"nav", "script", "style"}:
            self._flush()
            self.skip = tag
        elif tag == "table":
            self._flush()
            self.table = []
        elif self.table is not None:
            if tag == "tr":
                self.row = []
            elif tag in {"td", "th"}:
                self.cell = tag
        elif tag in self._blocks:
            self._flush()
            if tag in {"h2", "h3", "h4", "h5", "h6"}:
                self.heading = tag
        elif tag == "br":
            self.parts.append(" ")

    def handle_endtag(self, tag):
        if self.skip:
            if tag == self.skip:
                self.skip = None
            return
        if self.table is not None:
            if tag in {"td", "th"} and self.cell:
                self.row.append(self._text())
                self.cell = None
            elif tag == "tr" and self.row is not None:
                self.table.append(self.row)
                self.row = None
            elif tag == "table":
                self.events.append(("table", self.table))
                self.table = None
        elif tag in self._blocks:
            self._flush()
            if tag == self.heading:
                self.heading = None

    def handle_data(self, data):
        if not self.skip and (self.table is None or self.cell is not None):
            self.parts.append(data)

    def close(self):
        super().close()
        self._flush()


def _events(markup):
    parser = _EvidenceParser()
    parser.feed(markup)
    parser.close()
    return parser.events


def _put(row, key, value):
    """Keep repeated labels and split long values for spreadsheet cell limits."""
    suffix = 1
    for start in range(0, max(len(value), 1), 16000):
        field = key if suffix == 1 else f"{key} [{suffix}]"
        while field in row:
            suffix += 1
            field = f"{key} [{suffix}]"
        row[field] = value[start:start + 16000]
        suffix += 1


def run_report_evidence(primary, articles):
    """Flatten overview metrics and retain complete chapter text per dataset."""
    evidence = {dataset: {} for dataset in articles}
    headings = {}
    for kind, content in _events(primary):
        if kind.startswith("h"):
            depth = int(kind[1:])
            headings = {level: label for level, label in headings.items() if level < depth}
            headings[depth] = content
            continue
        section = " / ".join(headings.values())
        prefix = f"Report / {section}"
        if kind == "table" and content and content[0][0] == "Result":
            for label, *values in content[1:]:
                for dataset, value in zip(content[0][1:], values):
                    _put(evidence[dataset], f"{prefix} / {label}", value)
        elif kind == "table":
            value = "\n".join(" | ".join(row) for row in content)
            for fields in evidence.values():
                _put(fields, f"{prefix} / Table", value)
        else:
            for fields in evidence.values():
                _put(fields, f"{prefix} / Note", content)

    for dataset, article in articles.items():
        chapter, lines = "Dataset", []
        for kind, content in _events(article):
            if kind == "h3":
                if lines:
                    _put(evidence[dataset], f"Audit / {chapter}", "\n".join(lines))
                chapter, lines = content, []
            elif kind == "table":
                lines.extend(" | ".join(row) for row in content)
            else:
                lines.append(content)
        if lines:
            _put(evidence[dataset], f"Audit / {chapter}", "\n".join(lines))
    return evidence
