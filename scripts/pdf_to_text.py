"""Turn a paper PDF into page-numbered text (and optional page images) for extraction.

    python pdf_to_text.py paper.pdf [--out paper_text/] [--png] [--dpi 200] [--ocr auto|always|never]

Writes to the output folder (default: <pdf name>_text/ next to the PDF):
  text.txt          all pages, each starting with "===== page k =====", so every
                    extracted number can carry a `source` such as "p7"
  page_007.txt      the same text, one file per page
  page_007.png      rendered page (with --png, or whenever OCR was needed);
                    tables and figure risk tables should be checked against it
  pages.json        per page: characters of embedded text, whether OCR was used

Text comes from the PDF's own text layer (pypdfium2). A page with almost no
embedded text (a scanned page, or a table stored as an image) is rendered and
read with tesseract when it is installed (--ocr auto). OCR output is marked
"[OCR]" on the page header: OCR confuses 0/O, 1/l, 5/S and drops decimal
points, so every OCR'd number must be checked on the page image before it goes
into the extraction JSON.

Numbers must never be read off curve pixels: only text printed in the PDF
(risk tables, landmark estimates, medians, HR/CI) goes into the extraction.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys

MIN_CHARS = 200          # below this a page is treated as having no text layer


def _ocr_available() -> bool:
    if shutil.which("tesseract") is None:
        return False
    try:
        import pytesseract  # noqa: F401
        return True
    except ImportError:
        return False


def convert(pdf: str, out: str, png: bool = False, dpi: int = 200, ocr: str = "auto") -> list[dict]:
    import pypdfium2 as pdfium

    os.makedirs(out, exist_ok=True)
    doc = pdfium.PdfDocument(pdf)
    can_ocr = ocr != "never" and _ocr_available()
    if ocr == "always" and not can_ocr:
        sys.exit("OCR requested but tesseract/pytesseract is not available.")
    pages, chunks = [], []
    for i in range(len(doc)):
        page = doc[i]
        tp = page.get_textpage()
        text = (tp.get_text_range().replace("\r\n", "\n").replace("\r", "\n")
                .replace("\ufffe", "").replace("\u00ad", ""))   # soft hyphens
        tp.close()
        k = i + 1
        need_ocr = ocr == "always" or (ocr == "auto" and len(text.strip()) < MIN_CHARS)
        image = None
        if png or (need_ocr and can_ocr):
            image = page.render(scale=dpi / 72).to_pil()
            if png or need_ocr:
                image.save(os.path.join(out, f"page_{k:03d}.png"))
        used_ocr = False
        if need_ocr and can_ocr:
            import pytesseract
            ocr_text = pytesseract.image_to_string(image, config="--psm 6")
            if len(ocr_text.strip()) > len(text.strip()):
                text, used_ocr = ocr_text, True
        header = f"===== page {k}{' [OCR]' if used_ocr else ''} ====="
        with open(os.path.join(out, f"page_{k:03d}.txt"), "w", encoding="utf-8") as fh:
            fh.write(text)
        chunks.append(header + "\n" + text.strip() + "\n")
        pages.append({"page": k, "embedded_chars": len(text.strip()) if not used_ocr else 0,
                      "ocr": used_ocr, "needs_ocr_but_unavailable": need_ocr and not can_ocr})
        page.close()
    doc.close()
    with open(os.path.join(out, "text.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(chunks))
    with open(os.path.join(out, "pages.json"), "w", encoding="utf-8") as fh:
        json.dump(pages, fh, indent=1)
    return pages


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("pdf")
    ap.add_argument("--out")
    ap.add_argument("--png", action="store_true", help="render every page to PNG")
    ap.add_argument("--dpi", type=int, default=200)
    ap.add_argument("--ocr", choices=["auto", "always", "never"], default="auto")
    a = ap.parse_args()
    out = a.out or os.path.splitext(a.pdf)[0] + "_text"
    pages = convert(a.pdf, out, a.png, a.dpi, a.ocr)
    n_ocr = sum(p["ocr"] for p in pages)
    missing = [p["page"] for p in pages if p["needs_ocr_but_unavailable"]]
    print(f"{len(pages)} pages -> {out}/text.txt ({n_ocr} OCR'd)")
    if n_ocr:
        print("Check every OCR'd number against its page image before extraction.")
    if missing:
        print(f"Pages {missing} have no text layer and tesseract is not installed: "
              "read them from the page images (--png).")


if __name__ == "__main__":
    main()
