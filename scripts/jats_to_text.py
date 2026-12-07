"""Render a JATS XML full text as plain text for careful (AI) extraction.

Keeps section headings, paragraphs, tables (as pipe-separated rows with
row/col spans expanded) and figure captions with their image file names, so
the reader knows which figure images to look at for forest plots and
number-at-risk tables. Supplementary-material captions are listed at the end.

    python jats_to_text.py fulltext.xml > fulltext.txt
"""
from __future__ import annotations

import re
import sys
import xml.etree.ElementTree as ET


def _text(el) -> str:
    t = "".join(el.itertext())
    t = t.replace("·", ".")
    return re.sub(r"\s+", " ", t).strip()


def _local(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def table_rows(tbl) -> list[list[str]]:
    rows, pending = [], {}
    for tr in tbl.iter():
        if _local(tr.tag) != "tr":
            continue
        row, col = [], 0
        cells = [c for c in tr if _local(c.tag) in ("td", "th")]
        ci = 0
        while ci < len(cells) or col in pending:
            if col in pending:
                txt, left = pending[col]
                row.append(txt)
                if left > 1:
                    pending[col] = (txt, left - 1)
                else:
                    del pending[col]
                col += 1
                continue
            c = cells[ci]; ci += 1
            txt = _text(c)
            cs = int(c.get("colspan", 1) or 1)
            rs = int(c.get("rowspan", 1) or 1)
            for _ in range(cs):
                row.append(txt)
                if rs > 1:
                    pending[col] = (txt, rs - 1)
                col += 1
        rows.append(row)
    return rows


def render(xml: str) -> str:
    xml = re.sub(r'\sxmlns(:[\w-]+)?="[^"]*"', "", xml)          # drop declarations
    xml = re.sub(r'(\s)([\w-]+):([\w-]+)=', r'\1\2_\3=', xml)       # prefixed attributes
    xml = re.sub(r'<(/?)([\w-]+):([\w-]+)', r'<\1\2_\3', xml)         # prefixed tags
    xml = re.sub(r'<!DOCTYPE[^>]*>', '', xml)
    root = ET.fromstring(xml)
    out = []
    title = root.find(".//article-title")
    if title is not None:
        out.append("# " + _text(title))
    ab = root.find(".//abstract")
    if ab is not None:
        out += ["", "## Abstract", _text(ab)]
    body = root.find(".//body")

    def walk(el, depth=2):
        for ch in el:
            tag = _local(ch.tag)
            if tag == "sec":
                t = ch.find("title")
                out.append("")
                out.append("#" * min(depth, 5) + " " + (_text(t) if t is not None else ""))
                walk(ch, depth + 1)
            elif tag == "p":
                # paragraphs may contain tables/figs; print text then recurse
                out.append(_text(ch))
                walk(ch, depth)
            elif tag == "table-wrap":
                lab = ch.find("label"); cap = ch.find("caption")
                out.append("")
                out.append(f"[TABLE] {(_text(lab) if lab is not None else '')} "
                           f"{(_text(cap) if cap is not None else '')}")
                for tb in ch.iter():
                    if _local(tb.tag) == "table":
                        for r in table_rows(tb):
                            out.append(" | ".join(r))
                for fn in ch.iter():
                    if _local(fn.tag) == "table-wrap-foot":
                        out.append("  footnote: " + _text(fn))
            elif tag == "fig":
                lab = ch.find("label"); cap = ch.find("caption")
                imgs = [g.get("xlink_href") or g.get("href")
                        for g in ch.iter() if _local(g.tag) == "graphic"]
                out.append("")
                out.append(f"[FIGURE] {(_text(lab) if lab is not None else '')} "
                           f"images={imgs} :: {(_text(cap) if cap is not None else '')}")
            elif tag in ("list", "disp-quote", "boxed-text"):
                out.append(_text(ch))
    if body is not None:
        walk(body)
    sup = [s for s in root.iter() if _local(s.tag) == "supplementary-material"]
    if sup:
        out += ["", "## Supplementary material"]
        for s in sup:
            out.append("- " + _text(s)[:300])
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    xml = open(sys.argv[1], encoding="utf-8", errors="replace").read()
    sys.stdout.write(render(xml))
