"""Download test samples for calibrating the outcome audit.

Three sample sets (each optional):
  control    open-access RCT reports with hazard ratios and Kaplan-Meier
             analyses (Europe PMC). Mostly ordinary papers: they give the base
             rate of each check, including honest typos.
  retracted  retracted RCT reports mentioning hazard ratios (Europe PMC
             publication type "Retracted Publication"). Positive-ish set;
             retraction reasons vary and are recorded where available.
  zenodo     the manual-review register of 196 confirmed statistical /
             numerical errors (Zenodo record 24752563, CC BY 4.0): downloads
             the register files, extracts DOIs, and fetches the open-access
             full texts it can find in Europe PMC.

For every article it saves, under <out>/<set>/<PMCID or DOI-slug>/:
  meta.json         bibliographic metadata, licence, retraction flags
  fulltext.xml      JATS XML (machine-readable tables; preferred input)
  article.pdf       PDF if downloadable
  figures/          figure images (forest plots, KM curves with risk tables)
                    when the article is in the PMC open-access subset
  supplementary.zip if --supp and available
and writes <out>/manifest.csv. Re-running skips what already exists.

Usage (from the outcome-audit folder):
  python scripts/fetch_samples.py --set control --n 50
  python scripts/fetch_samples.py --set retracted --n 100 --supp
  python scripts/fetch_samples.py --set zenodo
  python scripts/fetch_samples.py --set control --n 30 --journal "Lancet Oncol"

Test the PDF sources for one article first:
  python scripts/fetch_samples.py --diagnose PMC13795454

PDF sources, in order: PMC Cloud Service on AWS; Unpaywall (publisher /
repository copy; needs --email); Europe PMC; PMC page. PMC's datasets carry
no PDF or figure files for retracted articles (and for some licences), so
those PDFs usually come from the publisher via Unpaywall, or by hand: any
article still without a PDF is listed in <out>/manual_pdf_needed.csv with
the path to save it to.

Only open-access content is downloaded. Respect each article's licence;
the files are for internal testing, not redistribution.
Standard library only.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile

EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
ZENODO_RECORD = "24752563"
UA = "outcome-audit-sampler/0.1 (research; contact: set --email)"
HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_OUT = os.path.normpath(os.path.join(HERE, "..", "..", "..", "samples"))

QUERIES = {
    "control": ('PUB_TYPE:"Randomized Controlled Trial" AND "hazard ratio" '
                'AND ("Kaplan-Meier" OR "Kaplan Meier") AND OPEN_ACCESS:Y AND HAS_FT:Y'),
    "retracted": ('PUB_TYPE:"Retracted Publication" AND PUB_TYPE:"Randomized Controlled Trial" '
                  'AND "hazard ratio"'),
}


def http_get(url, binary=False, timeout=60, tries=3, email=None):
    if email:
        sep = "&" if "?" in url else "?"
        url_e = url + f"{sep}email={urllib.parse.quote(email)}" if "europepmc" in url or "ebi.ac.uk" in url else url
    else:
        url_e = url
    last = None
    for k in range(tries):
        try:
            req = urllib.request.Request(url_e, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                data = r.read()
                ctype = r.headers.get("Content-Type", "")
                return (data if binary else data.decode("utf-8", "replace")), ctype
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                return None, f"HTTP {e.code}"
            last = f"HTTP {e.code}"
        except Exception as e:  # network hiccup
            last = repr(e)
        time.sleep(2 * (k + 1))
    return None, last


def epmc_search(query, n, email=None, page=100):
    out, cursor = [], "*"
    while len(out) < n:
        q = urllib.parse.urlencode({"query": query, "format": "json", "resultType": "core",
                                    "pageSize": min(page, n - len(out)), "cursorMark": cursor})
        txt, err = http_get(f"{EPMC}/search?{q}", email=email)
        if txt is None:
            print("search failed:", err, file=sys.stderr)
            break
        d = json.loads(txt)
        res = d.get("resultList", {}).get("result", [])
        if not res:
            break
        out += res
        nxt = d.get("nextCursorMark")
        if not nxt or nxt == cursor:
            break
        cursor = nxt
        time.sleep(0.3)
    return out[:n]


def meta_from_epmc(r, set_name):
    pts = (r.get("pubTypeList") or {}).get("pubType", [])
    ji = (r.get("journalInfo") or {})
    return {
        "set": set_name, "pmcid": r.get("pmcid"), "pmid": r.get("pmid"), "doi": r.get("doi"),
        "title": r.get("title"), "journal": (ji.get("journal") or {}).get("title"),
        "year": r.get("pubYear"), "license": r.get("license"),
        "is_open_access": r.get("isOpenAccess"), "pub_types": pts,
        "retracted": "Retracted Publication" in pts,
        "has_pdf": r.get("hasPDF"), "first_author": r.get("authorString", "").split(",")[0],
    }


def slug(meta):
    if meta.get("pmcid"):
        return meta["pmcid"]
    return re.sub(r"[^A-Za-z0-9._-]+", "_", meta.get("doi") or meta.get("pmid") or "unknown")


def _try(url, timeout=60):
    """GET returning (bytes or None, short diagnostic)."""
    try:
        req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "*/*"})
        with urllib.request.urlopen(req, timeout=timeout) as r:
            data = r.read()
            ct = r.headers.get("Content-Type", "")
            return data, f"{r.status} {ct.split(';')[0]} {len(data)}B"
    except urllib.error.HTTPError as e:
        return None, f"HTTP {e.code}"
    except Exception as e:
        return None, type(e).__name__


def _safe_extract_figures_and_pdf(tgz_bytes, d):
    """From a PMC OA package keep the PDF and figure images only, flattened
    to basenames (no path traversal, no links)."""
    import tarfile
    got_pdf = False
    figdir = os.path.join(d, "figures")
    with tarfile.open(fileobj=io.BytesIO(tgz_bytes), mode="r:gz") as tf:
        for m in tf.getmembers():
            if not m.isfile():
                continue
            name = os.path.basename(m.name)
            low = name.lower()
            if not re.fullmatch(r"[A-Za-z0-9._-]+", name):
                continue
            if low.endswith(".pdf") and not got_pdf and "supp" not in low:
                open(os.path.join(d, "article.pdf"), "wb").write(tf.extractfile(m).read())
                got_pdf = True
            elif low.endswith((".jpg", ".jpeg", ".png", ".gif", ".tif", ".tiff")):
                os.makedirs(figdir, exist_ok=True)
                open(os.path.join(figdir, name), "wb").write(tf.extractfile(m).read())
    return got_pdf


S3 = "https://pmc-oa-opendata.s3.amazonaws.com"


def _s3_https(u):
    u = u.split("?")[0]
    return u.replace("s3://pmc-oa-opendata/", S3 + "/")


def fetch_from_pmc_aws(pmcid, d, tried, supp=False):
    """PMC Cloud Service (AWS open data bucket pmc-oa-opendata), the official
    route for automated retrieval since PMC retired its FTP packages and the
    OA web service in August 2026. Layout: <PMCID>.<version>/ holding
    <PMCID>.<version>.json with pdf_url and media_urls (figures, supplements).
    The highest version number is used (PMC notes numbers follow processing
    order). Figures go to figures/, other media to supplementary/ if supp."""
    lst, diag = _try(f"{S3}/?list-type=2&prefix={pmcid}.&delimiter=/")
    tried.append(f"aws list {diag}")
    if not lst:
        return False
    vers = re.findall(rb"<Prefix>" + pmcid.encode() + rb"\.(\d+)/</Prefix>", lst)
    if not vers:
        tried.append("aws: not in PMC OA subset / Article Datasets")
        return False
    v = max(int(x) for x in vers)
    key = f"{pmcid}.{v}"
    js, diag = _try(f"{S3}/{key}/{key}.json")
    tried.append(f"aws json {diag}")
    if not js:
        return False
    meta = json.loads(js.decode("utf-8", "replace"))
    json.dump(meta, open(os.path.join(d, "pmc_aws_meta.json"), "w", encoding="utf-8"), indent=1)
    got = False
    if meta.get("pdf_url"):
        data, diag = _try(_s3_https(meta["pdf_url"]), timeout=180)
        tried.append(f"aws pdf {diag}")
        if data and data[:5] == b"%PDF-":
            open(os.path.join(d, "article.pdf"), "wb").write(data)
            got = True
    else:
        tried.append("aws: no PDF in this dataset (" + ("retracted article" if meta.get("is_retracted")
                     else "publisher licence") + ")")
    nfig = 0
    for mu in meta.get("media_urls") or []:
        url = _s3_https(mu)
        name = os.path.basename(url)
        if not re.fullmatch(r"[A-Za-z0-9._-]+", name):
            continue
        is_img = name.lower().endswith((".jpg", ".jpeg", ".png", ".gif", ".tif", ".tiff"))
        if not is_img and not supp:
            continue
        sub = "figures" if is_img else "supplementary"
        os.makedirs(os.path.join(d, sub), exist_ok=True)
        out = os.path.join(d, sub, name)
        if os.path.exists(out):
            continue
        data, diag = _try(url, timeout=180)
        if data:
            open(out, "wb").write(data)
            nfig += is_img
    tried.append(f"aws media: {nfig} image(s)")
    return got


def fetch_via_unpaywall(doi, d, email, tried):
    """Publisher or repository PDF located by Unpaywall (needs an e-mail).
    Retracted articles are usually absent from PMC's PDF datasets but often
    still served, watermarked, by the publisher."""
    if not (doi and email):
        tried.append("unpaywall skipped (needs --email and a DOI)")
        return False
    js, diag = _try(f"https://api.unpaywall.org/v2/{urllib.parse.quote(doi)}?email={urllib.parse.quote(email)}")
    tried.append(f"unpaywall {diag}")
    if not js:
        return False
    info = json.loads(js.decode("utf-8", "replace"))
    locs = [info.get("best_oa_location") or {}] + (info.get("oa_locations") or [])
    seen = set()
    for loc in locs:
        url = loc.get("url_for_pdf")
        if not url or url in seen:
            continue
        seen.add(url)
        data, diag = _try(url, timeout=120)
        tried.append(f"{url.split('/')[2]} {diag}" + ("" if (data or b"")[:5] == b"%PDF-" else " (not a PDF)" if data else ""))
        if data and data[:5] == b"%PDF-":
            open(os.path.join(d, "article.pdf"), "wb").write(data)
            return True
    return False


def fetch_pdf_and_figures(pmcid, d, email=None, doi=None):
    """Try, in order: (1) PMC Cloud Service on AWS (PDF + figure images);
    (2) Europe PMC render backend; (3) Europe PMC / PMC article PDF pages
    (these often answer scripts with an HTML challenge page). Returns
    (ok, diagnostics)."""
    tried = []
    ok = fetch_from_pmc_aws(pmcid, d, tried) if pmcid else False
    if ok:
        return True, tried
    if fetch_via_unpaywall(doi, d, email, tried):
        return True, tried
    if not pmcid:
        return False, tried
    for url in (f"https://europepmc.org/backend/ptpmcrender.fcgi?accid={pmcid}&blobtype=pdf",
                f"https://europepmc.org/articles/{pmcid}?pdf=render",
                f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/pdf/"):
        data, diag = _try(url, timeout=60)
        head = (data or b"")[:5]
        tried.append(f"{url.split('/')[2]} {diag}{'' if head == b'%PDF-' else ' (not a PDF)' if data else ''}")
        if head == b"%PDF-":
            open(os.path.join(d, "article.pdf"), "wb").write(data)
            return True, tried
        time.sleep(0.5)
    return False, tried


def download_article(meta, out_dir, supp=False, email=None, pdf=True):
    d = os.path.join(out_dir, slug(meta))
    os.makedirs(d, exist_ok=True)
    status = {"xml": "skip", "pdf": "skip", "supp": "skip"}
    pmcid = meta.get("pmcid")
    if pmcid:
        p = os.path.join(d, "fulltext.xml")
        if not os.path.exists(p):
            txt, err = http_get(f"{EPMC}/{pmcid}/fullTextXML", email=email)
            if txt and txt.lstrip().startswith("<"):
                open(p, "w", encoding="utf-8").write(txt)
                status["xml"] = "ok"
            else:
                status["xml"] = f"fail {err}"
        else:
            status["xml"] = "exists"
        p = os.path.join(d, "article.pdf")
        if not pdf:
            status["pdf"] = "not requested"
        elif not os.path.exists(p):
            ok, tried = fetch_pdf_and_figures(pmcid, d, email=email, doi=meta.get("doi"))
            status["pdf"] = "ok" if ok else "fail: " + "; ".join(tried)[:400]
            if os.path.isdir(os.path.join(d, "figures")):
                status["figures"] = len(os.listdir(os.path.join(d, "figures")))
        else:
            status["pdf"] = "exists"
        if supp:
            p = os.path.join(d, "supplementary.zip")
            if not os.path.exists(p):
                data, err = http_get(f"{EPMC}/{pmcid}/supplementaryFiles", binary=True, email=email)
                if data and data[:2] == b"PK":
                    open(p, "wb").write(data)
                    status["supp"] = "ok"
                else:
                    status["supp"] = f"none ({err})"
    meta = dict(meta, download=status)
    if os.path.exists(os.path.join(d, "fulltext.xml")):
        x = open(os.path.join(d, "fulltext.xml"), encoding="utf-8", errors="replace").read()
        meta["mentions_hazard_ratio"] = bool(re.search(r"hazard ratio|\bHR\b", x, re.I))
        meta["mentions_kaplan_meier"] = bool(re.search(r"Kaplan.?Meier", x, re.I))
        meta["mentions_number_at_risk"] = bool(re.search(r"(number|no\.)\s+at\s+risk", x, re.I))
    json.dump(meta, open(os.path.join(d, "meta.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)
    time.sleep(0.3)
    return meta


# ------------------------------------------------------------------ zenodo

def xlsx_strings(blob: bytes) -> list[str]:
    """All text in an .xlsx (shared strings, inline strings, hyperlink targets)."""
    out = []
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        for name in z.namelist():
            if name.endswith(".xml") or name.endswith(".rels"):
                txt = z.read(name).decode("utf-8", "replace")
                out += re.findall(r">([^<]{3,})<", txt)
                out += re.findall(r'Target="([^"]+)"', txt)
    return out


def xlsx_rows(blob: bytes) -> dict[str, list[list[str]]]:
    """Minimal sheet reader: {sheet_name: rows of cell strings}."""
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
          "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships"}
    import xml.etree.ElementTree as ET
    sheets = {}
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        ss = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in root.findall("m:si", ns):
                ss.append("".join(t.text or "" for t in si.iter(f"{{{ns['m']}}}t")))
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rid2t = {r.get("Id"): r.get("Target") for r in rels}
        for sh in wb.find("m:sheets", ns):
            name = sh.get("name")
            target = rid2t[sh.get(f"{{{ns['r']}}}id")].lstrip("/")
            path = target if target.startswith("xl/") else "xl/" + target
            root = ET.fromstring(z.read(path))
            rows = []
            for row in root.iter(f"{{{ns['m']}}}row"):
                cells = []
                for c in row.findall("m:c", ns):
                    v = c.find("m:v", ns)
                    t = c.get("t")
                    if t == "s" and v is not None:
                        cells.append(ss[int(v.text)])
                    elif t == "inlineStr":
                        cells.append("".join(x.text or "" for x in c.iter(f"{{{ns['m']}}}t")))
                    else:
                        cells.append(v.text if v is not None else "")
                rows.append(cells)
            sheets[name] = rows
    return sheets


def fetch_zenodo(out_root, email=None, supp=False, limit=None, pdf=True):
    zdir = os.path.join(out_root, "zenodo")
    reg = os.path.join(zdir, "_register")
    os.makedirs(reg, exist_ok=True)
    txt, err = http_get(f"https://zenodo.org/api/records/{ZENODO_RECORD}")
    if txt is None:
        print("Zenodo API not reachable:", err, file=sys.stderr)
        return []
    rec = json.loads(txt)
    xlsx_blob = None
    for f in rec.get("files", []):
        name = f.get("key") or f.get("filename")
        url = (f.get("links") or {}).get("self") or (f.get("links") or {}).get("content")
        p = os.path.join(reg, name)
        if not os.path.exists(p):
            data, err = http_get(url, binary=True, timeout=120)
            if data:
                open(p, "wb").write(data)
                print("saved", name)
            else:
                print("failed", name, err, file=sys.stderr)
                continue
        if name.lower().endswith(".xlsx"):
            xlsx_blob = open(p, "rb").read()
    if xlsx_blob is None:
        print("register workbook not found", file=sys.stderr)
        return []
    # one CSV per register sheet, for the AI and for calibration labels
    entries = []
    for sheet, rows in xlsx_rows(xlsx_blob).items():
        with open(os.path.join(reg, re.sub(r"[^A-Za-z0-9_]+", "_", sheet) + ".csv"), "w",
                  newline="", encoding="utf-8") as fh:
            csv.writer(fh).writerows(rows)
        header = None
        for row in rows:
            text = " | ".join(row)
            dois = set(m.rstrip(".,;)") for m in re.findall(r"10\.\d{4,9}/[^\s\"<>|]+", text))
            if header is None and not dois:
                header = row
                continue
            for doi in dois:
                entries.append({"doi": doi.lower(), "sheet": sheet,
                                "row": dict(zip(header or [], row)) if header else row})
    seen, metas = set(), []
    for e in entries[: limit or len(entries)]:
        if e["doi"] in seen:
            continue
        seen.add(e["doi"])
        res = epmc_search(f'DOI:"{e["doi"]}"', 1, email=email)
        if res:
            m = meta_from_epmc(res[0], "zenodo")
        else:
            m = {"set": "zenodo", "doi": e["doi"], "pmcid": None}
        m["register_sheet"] = e["sheet"]
        m["register_entry"] = e["row"]
        if m.get("pmcid") and (m.get("is_open_access") == "Y"):
            m = download_article(m, zdir, supp=supp, email=email, pdf=pdf)
        else:
            d = os.path.join(zdir, slug(m))
            os.makedirs(d, exist_ok=True)
            m["download"] = {"xml": "not open access in Europe PMC", "pdf": "manual"}
            json.dump(m, open(os.path.join(d, "meta.json"), "w", encoding="utf-8"),
                      indent=1, ensure_ascii=False)
        metas.append(m)
        print(f"[zenodo] {m.get('doi')} -> {m.get('pmcid') or 'no PMC'}")
    return metas


# ------------------------------------------------------------------ main

def write_manifest(out_root):
    rows = []
    for set_name in sorted(os.listdir(out_root)):
        sd = os.path.join(out_root, set_name)
        if not os.path.isdir(sd):
            continue
        for art in sorted(os.listdir(sd)):
            mp = os.path.join(sd, art, "meta.json")
            if os.path.exists(mp):
                m = json.load(open(mp, encoding="utf-8"))
                rows.append({
                    "set": set_name, "folder": f"{set_name}/{art}", "pmcid": m.get("pmcid"),
                    "doi": m.get("doi"), "journal": m.get("journal"), "year": m.get("year"),
                    "retracted": m.get("retracted"), "license": m.get("license"),
                    "xml": os.path.exists(os.path.join(sd, art, "fulltext.xml")),
                    "pdf": os.path.exists(os.path.join(sd, art, "article.pdf")),
                    "supp": os.path.exists(os.path.join(sd, art, "supplementary.zip")),
                    "hazard_ratio": m.get("mentions_hazard_ratio"),
                    "number_at_risk": m.get("mentions_number_at_risk"),
                    "title": m.get("title")})
    if rows:
        with open(os.path.join(out_root, "manifest.csv"), "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        need = [r for r in rows if not r["pdf"]]
        with open(os.path.join(out_root, "manual_pdf_needed.csv"), "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["set", "save_pdf_as", "open_this_link", "title"])
            for r in need:
                w.writerow([r["set"], os.path.join(out_root, r["folder"], "article.pdf"),
                            f"https://doi.org/{r['doi']}" if r.get("doi") else "", r.get("title")])
        print(f"{len(need)} article(s) still without a PDF -> manual_pdf_needed.csv "
              "(open the link, download the PDF, save it under the path given; rerun to pick it up)")
    print(f"manifest: {len(rows)} articles -> {os.path.join(out_root, 'manifest.csv')}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--set", choices=["control", "retracted", "zenodo", "all"], default="control")
    ap.add_argument("--n", type=int, default=30, help="articles per Europe PMC set")
    ap.add_argument("--out", default=DEFAULT_OUT)
    ap.add_argument("--journal", help='restrict to a journal title, e.g. "Lancet Oncol"')
    ap.add_argument("--from-year", type=int)
    ap.add_argument("--extra-query", help="appended with AND to the Europe PMC query")
    ap.add_argument("--supp", action="store_true", help="also download supplementary files")
    ap.add_argument("--diagnose", metavar="PMCID",
                    help="only test the PDF/figure sources for one PMCID and print what each returns")
    ap.add_argument("--no-pdf", action="store_true", help="skip PDFs (XML is enough for auto checks)")
    ap.add_argument("--email", help="contact e-mail passed to Europe PMC (recommended)")
    a = ap.parse_args(argv)
    if a.diagnose:
        import tempfile
        with tempfile.TemporaryDirectory() as td:
            ok, tried = fetch_pdf_and_figures(a.diagnose, td)
            for t in tried:
                print("  ", t)
            figs = os.listdir(os.path.join(td, "figures")) if os.path.isdir(os.path.join(td, "figures")) else []
            print("PDF obtained:", ok, "| figure images:", len(figs))
        return
    os.makedirs(a.out, exist_ok=True)
    sets = ["control", "retracted", "zenodo"] if a.set == "all" else [a.set]
    for s in sets:
        if s == "zenodo":
            fetch_zenodo(a.out, email=a.email, supp=a.supp, pdf=not a.no_pdf)
            continue
        q = QUERIES[s]
        if a.journal:
            q += f' AND JOURNAL:"{a.journal}"'
        if a.from_year:
            q += f" AND PUB_YEAR:[{a.from_year} TO 3000]"
        if a.extra_query:
            q += f" AND ({a.extra_query})"
        res = epmc_search(q, a.n, email=a.email)
        print(f"[{s}] {len(res)} hits to fetch")
        sd = os.path.join(a.out, s)
        for r in res:
            m = meta_from_epmc(r, s)
            if s == "retracted" and r.get("isOpenAccess") != "Y":
                d = os.path.join(sd, slug(m))
                os.makedirs(d, exist_ok=True)
                st = {"xml": "not open access", "pdf": "manual"}
                if not a.no_pdf and not os.path.exists(os.path.join(d, "article.pdf")):
                    tried = []
                    if fetch_via_unpaywall(m.get("doi"), d, a.email, tried):
                        st["pdf"] = "ok (unpaywall)"
                    else:
                        st["pdf"] = "manual: " + "; ".join(tried)[:300]
                elif os.path.exists(os.path.join(d, "article.pdf")):
                    st["pdf"] = "exists"
                m["download"] = st
                json.dump(m, open(os.path.join(d, "meta.json"), "w", encoding="utf-8"),
                          indent=1, ensure_ascii=False)
                print(f"[{s}] {m.get('doi')} {st}")
                continue
            m = download_article(m, sd, supp=a.supp, email=a.email, pdf=not a.no_pdf)
            print(f"[{s}] {m.get('pmcid')} {m['download']}")
    write_manifest(a.out)


if __name__ == "__main__":
    sys.exit(main())
