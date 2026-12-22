"""Scholarly lookups: PubMed, Crossref, arXiv, OpenAlex. Every function returns plain metadata records.

Record keys: doi pmid pmcid arxiv url title authors[{family,given}|{name}] year venue volume issue pages kind
abstract cited_by oa_url meta{abbr, refs[doi…], via[…]}.
"""
from __future__ import annotations

import concurrent.futures as cf
import os
import re
import threading
import time
from pathlib import Path

UA = "lab-evidence/4 (local research tool)"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
_client_lock = threading.Lock()
_client = None


def client():
    global _client
    if _client is None:
        with _client_lock:
            if _client is None:
                import httpx

                _client = httpx.Client(headers={"User-Agent": UA}, follow_redirects=True,
                                       timeout=httpx.Timeout(14.0, connect=7.0))
    return _client


_PACE = {"eutils.ncbi.nlm.nih.gov": [threading.Lock(), 0.0, 0.36],   # ~3 requests/second without a key
         "api.crossref.org": [threading.Lock(), 0.0, 0.22]}          # anonymous pool: one at a time, ~5/second


_limit = threading.local()        # .at = monotonic time by which the current request chain must be done


class deadline:
    """`with lit.deadline(12):` — every lookup started inside (in this thread) gives up by then, whatever it retries."""

    def __init__(self, seconds: float | None = None, at: float | None = None):
        self.at = at if at is not None else (time.monotonic() + seconds if seconds is not None else None)

    def __enter__(self):
        self.prev = getattr(_limit, "at", None)
        if self.at is not None:
            _limit.at = self.at if self.prev is None else min(self.at, self.prev)
        return self

    def __exit__(self, *exc):
        _limit.at = self.prev
        return False


def remaining() -> float | None:
    at = getattr(_limit, "at", None)
    return None if at is None else at - time.monotonic()


def bound(fn, *args, **kw):
    """Run fn in a worker thread under the caller's deadline (thread-locals do not cross into a pool by themselves)."""
    at = getattr(_limit, "at", None)

    def run():
        with deadline(at=at):
            return fn(*args, **kw)

    return run


def get(url: str, params: dict | None = None, timeout: float | None = None, tries: int = 3):
    """GET with pacing per host and patient retries, inside the current deadline (monotonic clock).

    Returns the response for 2xx and for 4xx other than 429.  Raises ConnectionError when the service refuses or
    fails (429 / 5xx / network / out of time), so a failed lookup is never mistaken for 'not found'."""
    import httpx

    host = url.split("/")[2]
    pace = _PACE.get(host)
    last = "no response"
    for attempt in range(tries):
        left = remaining()
        if left is not None and left <= 0.2:
            raise ConnectionError(f"{host}: out of time ({last})"[:160])
        per = min(x for x in (timeout or 14.0, left) if x is not None)
        try:
            if pace:
                with pace[0]:  # Crossref wants one request at a time; holding the lock through the call does that
                    wait = pace[2] - (time.monotonic() - pace[1])
                    if wait > 0:
                        time.sleep(wait)
                    r = client().get(url, params=params, timeout=per)
                    pace[1] = time.monotonic()
            else:
                r = client().get(url, params=params, timeout=per)
        except httpx.HTTPError as exc:
            last = repr(exc)
            time.sleep(min(0.6 * (attempt + 1), max(0.0, (remaining() or 9) - 0.2)))
            continue
        if r.status_code in (429, 500, 502, 503, 504):
            last = f"HTTP {r.status_code}"
            if attempt + 1 < tries:
                try:
                    pause = float(r.headers.get("retry-after", ""))
                except ValueError:
                    pause = 1.2 * (attempt + 1)
                time.sleep(min(pause, 5.0, max(0.0, (remaining() or 9) - 0.2)))
            continue
        return r
    raise ConnectionError(f"{host}: {last}"[:160])


def _must(r, what: str, absent=(404,)):
    """2xx passes; a status that means "no such thing" returns None; anything else is a failed lookup."""
    if r.status_code == 200:
        return r
    if r.status_code in absent:
        return None
    raise ConnectionError(f"{what} HTTP {r.status_code}")


# ---------------------------------------------------------------- identifiers
_DOI_RE = re.compile(r"\b(10\.\d{4,9}/[^\s\"<>]+)", re.I)
_ARXIV_RE = re.compile(r"(?:arxiv[:\s/]*|arxiv\.org/(?:abs|pdf|html)/)((?:\d{4}\.\d{4,5}|[a-z-]+(?:\.[A-Z]{2})?/\d{7}))(?:v\d+)?", re.I)


def clean_doi(s: str) -> str:
    return s.strip().rstrip(".,;)]}>\"'").lower()


def parse_key(s: str) -> tuple[str, str]:
    """What kind of pointer is this? -> (sid|doi|pmid|pmcid|arxiv|url|file|'', value)."""
    s = (s or "").strip().strip('"')
    if not s:
        return "", ""
    if re.fullmatch(r"[Ss]\d+", s):
        return "sid", s[1:]
    m = re.fullmatch(r"(?:pmcid:?\s*)?(PMC\d+)", s, re.I)
    if m:
        return "pmcid", m.group(1).upper()
    m = re.search(r"(?:pmc\.ncbi\.nlm\.nih\.gov/articles|ncbi\.nlm\.nih\.gov/pmc/articles)/(PMC\d+)", s, re.I)
    if m:
        return "pmcid", m.group(1).upper()
    m = re.fullmatch(r"(?:pmid:?\s*)?(\d{4,9})", s, re.I) or re.search(r"pubmed\.ncbi\.nlm\.nih\.gov/(\d+)", s)
    if m:
        return "pmid", m.group(1)
    m = _ARXIV_RE.search(s) or re.fullmatch(r"(\d{4}\.\d{4,5})(?:v\d+)?", s)
    if m:
        return "arxiv", m.group(1)
    m = re.search(r"10\.48550/arxiv\.(\d{4}\.\d{4,5})", s, re.I)
    if m:
        return "arxiv", m.group(1)
    m = _DOI_RE.search(s)
    if m and (s.lower().startswith(("10.", "doi", "http")) or len(s) < 120):
        return "doi", clean_doi(m.group(1))
    if re.match(r"https?://", s, re.I):
        return "url", s
    try:
        if len(s) < 400 and Path(s).is_file():
            return "file", str(Path(s))
    except OSError:
        pass
    return "", s


def year_range(spec: str) -> tuple[int | None, int | None]:
    spec = (spec or "").strip()
    m = re.fullmatch(r"(\d{4})?\s*[-–:]\s*(\d{4})?", spec)
    if m:
        return (int(m.group(1)) if m.group(1) else None, int(m.group(2)) if m.group(2) else None)
    if re.fullmatch(r"\d{4}", spec):
        return int(spec), int(spec)
    return None, None


def _strip_tags(s: str | None) -> str:
    s = re.sub(r"</?(?:i|b|em|strong|sub|sup|scp|u|span|jats:(?:italic|bold|sub|sup|sc))\b[^>]*>", "", s or "", flags=re.I)
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", s)).strip()


# ---------------------------------------------------------------- PubMed
def _pm_article(art) -> dict | None:
    mc = art.find("MedlineCitation")
    a = mc.find("Article") if mc is not None else None
    if a is None:
        return None
    title = "".join(a.find("ArticleTitle").itertext()).strip() if a.find("ArticleTitle") is not None else ""
    parts = []
    for at in a.findall("Abstract/AbstractText"):
        txt = re.sub(r"\s+", " ", "".join(at.itertext())).strip()
        if txt:
            parts.append(f"{at.get('Label').capitalize()}: {txt}" if at.get("Label") else txt)
    authors = []
    for au in a.findall("AuthorList/Author"):
        if au.findtext("LastName"):
            authors.append({"family": au.findtext("LastName"), "given": au.findtext("ForeName") or au.findtext("Initials") or ""})
        elif au.findtext("CollectiveName"):
            authors.append({"name": au.findtext("CollectiveName")})
    ji = a.find("Journal/JournalIssue")
    year = None
    if ji is not None:
        y = ji.findtext("PubDate/Year") or (re.search(r"\d{4}", ji.findtext("PubDate/MedlineDate") or "") or [None])[0]
        year = int(y) if y else None
    if year is None and a.findtext("ArticleDate/Year"):
        year = int(a.findtext("ArticleDate/Year"))
    doi = next((e.text for e in a.findall("ELocationID") if e.get("EIdType") == "doi" and e.text), None)
    pmcid = None
    for aid in art.findall("PubmedData/ArticleIdList/ArticleId"):
        if aid.get("IdType") == "doi" and not doi:
            doi = aid.text
        elif aid.get("IdType") == "pmc":
            pmcid = aid.text
    types = [pt.text or "" for pt in a.findall("PublicationTypeList/PublicationType")]
    kind = "preprint" if "Preprint" in types else "review" if any("Review" in t or "Meta-Analysis" in t for t in types) \
        else "article"
    return {"pmid": mc.findtext("PMID"), "doi": clean_doi(doi) if doi else None, "pmcid": pmcid,
            "title": title.rstrip("."), "authors": authors, "year": year, "venue": a.findtext("Journal/Title"),
            "volume": ji.findtext("Volume") if ji is not None else None,
            "issue": ji.findtext("Issue") if ji is not None else None,
            "pages": a.findtext("Pagination/MedlinePgn"), "kind": kind, "abstract": "\n".join(parts),
            "meta": {"abbr": a.findtext("Journal/ISOAbbreviation") or "", "types": types[:6]}}


def pubmed_fetch(pmids: list[str]) -> list[dict]:
    from lxml import etree

    out: list[dict] = []
    for i in range(0, len(pmids), 150):
        r = get(EUTILS + "efetch.fcgi", {"db": "pubmed", "id": ",".join(pmids[i:i + 150]), "retmode": "xml",
                                         "tool": "lab-evidence"})
        if r.status_code != 200:
            raise ConnectionError(f"pubmed efetch HTTP {r.status_code}")
        root = etree.fromstring(r.content)
        got = {}
        for art in root.findall("PubmedArticle"):
            rec = _pm_article(art)
            if rec:
                got[rec["pmid"]] = rec
        out += [got[p] for p in pmids[i:i + 150] if p in got]
    return out


def pubmed_ids(term: str, n: int = 20, year: str = "") -> list[str]:
    params = {"db": "pubmed", "term": term, "retmax": n, "retmode": "json", "sort": "relevance", "tool": "lab-evidence"}
    lo, hi = year_range(year)
    if lo or hi:
        params.update(datetype="pdat", mindate=str(lo or 1800), maxdate=str(hi or 2100))
    r = get(EUTILS + "esearch.fcgi", params)
    if r.status_code != 200:
        raise ConnectionError(f"pubmed esearch HTTP {r.status_code}")
    return r.json().get("esearchresult", {}).get("idlist", [])


def pubmed_search(query: str, n: int = 20, year: str = "") -> list[dict]:
    ids = pubmed_ids(query, n, year)
    return pubmed_fetch(ids) if ids else []


def pubmed_by_doi(doi: str) -> dict | None:
    ids = pubmed_ids(f'"{doi}"[AID]', 2)
    recs = pubmed_fetch(ids[:1]) if ids else []
    return recs[0] if recs and (recs[0].get("doi") or "").lower() == doi.lower() else None


def pubmed_links(pmid: str, kind: str, n: int = 60) -> list[str]:
    """kind: refs | cited_by | similar -> PMIDs."""
    name = {"refs": "pubmed_pubmed_refs", "cited_by": "pubmed_pubmed_citedin", "similar": "pubmed_pubmed"}[kind]
    r = get(EUTILS + "elink.fcgi", {"dbfrom": "pubmed", "db": "pubmed", "id": pmid, "linkname": name,
                                    "retmode": "json", "tool": "lab-evidence"})
    if _must(r, "pubmed elink") is None:
        return []
    try:
        dbs = r.json()["linksets"][0].get("linksetdbs", [])
    except (KeyError, IndexError, ValueError):
        return []
    ids = [str(x) for d in dbs for x in d.get("links", [])]
    return [x for x in ids if x != str(pmid)][:n]


# ---------------------------------------------------------------- Crossref
def _cr(msg: dict) -> dict:
    year = None
    for k in ("published-print", "published-online", "published", "issued", "created"):
        dp = (msg.get(k) or {}).get("date-parts") or [[None]]
        if dp and dp[0] and dp[0][0]:
            year = int(dp[0][0])
            break
    authors = []
    for a in msg.get("author") or []:
        if a.get("family"):
            authors.append({"family": a["family"], "given": a.get("given", "")})
        elif a.get("name"):
            authors.append({"name": a["name"]})
    typ = msg.get("type") or ""
    kind = {"journal-article": "article", "posted-content": "preprint", "proceedings-article": "conference",
            "book-chapter": "chapter", "book": "book", "monograph": "book", "dissertation": "thesis"}.get(typ, typ or "article")
    return {"doi": clean_doi(msg.get("DOI") or "") or None, "title": _strip_tags((msg.get("title") or [""])[0]),
            "authors": authors, "year": year, "venue": _strip_tags((msg.get("container-title") or [""])[0]) or None,
            "volume": msg.get("volume"), "issue": msg.get("issue"), "pages": msg.get("page") or msg.get("article-number"),
            "kind": kind, "abstract": re.sub(r"^(?:Abstract|ABSTRACT|Summary)[\s:.]+", "", _strip_tags(msg.get("abstract"))),
            "cited_by": msg.get("is-referenced-by-count"),
            "meta": {"abbr": (msg.get("short-container-title") or [""])[0],
                     "refs": [clean_doi(r["DOI"]) for r in msg.get("reference") or [] if r.get("DOI")][:400],
                     "publisher": msg.get("publisher") or ""}}


def crossref_work(doi: str) -> dict | None:
    from urllib.parse import quote

    r = get("https://api.crossref.org/works/" + quote(doi, safe="/"))
    if r.status_code == 404:
        return None
    if r.status_code != 200:
        raise ConnectionError(f"crossref HTTP {r.status_code}")
    return _cr(r.json().get("message", {}))


_CR_NOISE = {"peer-review", "component", "grant", "journal-issue", "journal", "journal-volume", "book-series"}
_CR_NOISE_TITLE = re.compile(r"\s*(Faculty of 1000 evaluation|Faculty Opinions recommendation|Review for|Decision letter|"
                             r"Author response|Peer review|Reviewer report|Editorial decision)\b", re.I)
_CR_SELECT = ("DOI,title,author,issued,published,published-print,published-online,container-title,"
              "short-container-title,volume,issue,page,type,abstract,is-referenced-by-count,article-number")


def crossref_search(query: str, n: int = 20, year: str = "", bibliographic: bool = False) -> list[dict]:
    params = {("query.bibliographic" if bibliographic else "query"): query[:900], "rows": n, "select": _CR_SELECT}
    lo, hi = year_range(year)
    flt = ([f"from-pub-date:{lo}"] if lo else []) + ([f"until-pub-date:{hi}"] if hi else [])
    if flt:
        params["filter"] = ",".join(flt)
    r = get("https://api.crossref.org/works", params)
    if r.status_code != 200:
        raise ConnectionError(f"crossref HTTP {r.status_code}")
    return [_cr(m) for m in r.json().get("message", {}).get("items", [])
            if m.get("title") and m.get("type") not in _CR_NOISE and not _CR_NOISE_TITLE.match(m["title"][0] or "")]


def crossref_dois(dois: list[str]) -> list[dict]:
    out: list[dict] = []
    for i in range(0, len(dois), 40):
        part = dois[i:i + 40]
        r = get("https://api.crossref.org/works", {"filter": ",".join(f"doi:{d}" for d in part), "rows": len(part),
                                                   "select": _CR_SELECT})
        if _must(r, "crossref", absent=(400, 404)) is not None:
            got = {rec["doi"]: rec for rec in (_cr(m) for m in r.json().get("message", {}).get("items", [])) if rec["doi"]}
            out += [got[d] for d in part if d in got]
    return out


# ---------------------------------------------------------------- arXiv
_ATOM = "{http://www.w3.org/2005/Atom}"
_ARX = "{http://arxiv.org/schemas/atom}"


def _arxiv_entries(xml: bytes) -> list[dict]:
    from lxml import etree

    out = []
    for e in etree.fromstring(xml).findall(_ATOM + "entry"):
        aid = (e.findtext(_ATOM + "id") or "").rsplit("/abs/", 1)[-1]
        aid = re.sub(r"v\d+$", "", aid)
        if not aid or not e.findtext(_ATOM + "title"):
            continue
        out.append({"arxiv": aid, "doi": clean_doi(e.findtext(_ARX + "doi") or "") or None,
                    "title": re.sub(r"\s+", " ", e.findtext(_ATOM + "title")).strip(),
                    "authors": [{"name": a.findtext(_ATOM + "name")} for a in e.findall(_ATOM + "author")],
                    "year": int((e.findtext(_ATOM + "published") or "0000")[:4]) or None,
                    "venue": e.findtext(_ARX + "journal_ref") or "arXiv", "kind": "preprint",
                    "abstract": re.sub(r"\s+", " ", e.findtext(_ATOM + "summary") or "").strip(),
                    "oa_url": f"https://arxiv.org/pdf/{aid}", "url": f"https://arxiv.org/abs/{aid}",
                    "meta": {"category": (e.find(_ARX + "primary_category").get("term")
                                          if e.find(_ARX + "primary_category") is not None else "")}})
    return out


_ARXIV_STOP = set("a an the of for and or in on to by with from at as is are be using use via versus vs how what "
                  "which does do can".split())


def arxiv_fetch(ids: list[str]) -> list[dict]:
    r = get("https://export.arxiv.org/api/query", {"id_list": ",".join(ids), "max_results": len(ids)})
    return _arxiv_entries(r.content) if _must(r, "arxiv", absent=(400, 404)) is not None else []


def arxiv_search(query: str, n: int = 15, year: str = "") -> list[dict]:
    words = [w for w in re.findall(r"[A-Za-z0-9][A-Za-z0-9\-]+", query) if w.lower() not in _ARXIV_STOP]
    recs: list[dict] = []
    for take in (6, 3):  # strict first, then looser
        q = " AND ".join(f"all:{w}" for w in words[:take]) or f"all:{query}"
        r = get("https://export.arxiv.org/api/query", {"search_query": q, "max_results": n, "sortBy": "relevance"})
        recs = _arxiv_entries(r.content) if _must(r, "arxiv", absent=(400, 404)) is not None else []
        if recs or len(words) <= 3:
            break
    lo, hi = year_range(year)
    return [x for x in recs if (not lo or (x["year"] or 0) >= lo) and (not hi or (x["year"] or 9999) <= hi)]


# ---------------------------------------------------------------- OpenAlex (budgeted: ~100 keyless calls/day per IP)
def _oa(w: dict) -> dict:
    ids = w.get("ids") or {}
    inv = w.get("abstract_inverted_index") or {}
    abstract = ""
    if inv:
        pos = sorted((p, word) for word, ps in inv.items() for p in ps)
        abstract = " ".join(word for _, word in pos)
    loc = w.get("primary_location") or {}
    src = loc.get("source") or {}
    best = w.get("best_oa_location") or {}
    bib = w.get("biblio") or {}
    pages = bib.get("first_page")
    if pages and bib.get("last_page") and bib["last_page"] != pages:
        pages = f"{pages}-{bib['last_page']}"
    doi = clean_doi((w.get("doi") or "").replace("https://doi.org/", "")) or None
    arx = re.search(r"10\.48550/arxiv\.(.+)", doi or "")
    authors = []
    for au in (w.get("authorships") or [])[:60]:
        name = (au.get("author") or {}).get("display_name") or ""
        if name:
            bits = name.rsplit(" ", 1)
            authors.append({"family": bits[-1], "given": bits[0] if len(bits) > 1 else ""})
    typ = w.get("type") or "article"
    return {"doi": doi, "pmid": (ids.get("pmid") or "").rsplit("/", 1)[-1] or None,
            "pmcid": ("PMC" + (ids.get("pmcid") or "").rsplit("/", 1)[-1].replace("PMC", "")) if ids.get("pmcid") else None,
            "arxiv": arx.group(1) if arx else None, "title": _strip_tags(w.get("title") or w.get("display_name")),
            "authors": authors, "year": w.get("publication_year"), "venue": src.get("display_name"),
            "volume": bib.get("volume"), "issue": bib.get("issue"), "pages": pages,
            "kind": {"article": "article", "preprint": "preprint", "review": "review"}.get(typ, typ),
            "abstract": abstract, "cited_by": w.get("cited_by_count"),
            "oa_url": best.get("pdf_url") or (w.get("open_access") or {}).get("oa_url"),
            "url": None if doi else (loc.get("landing_page_url") or w.get("id")),
            "meta": {"openalex": (w.get("id") or "").rsplit("/", 1)[-1]}}


_OA_SELECT = ("id,doi,title,display_name,publication_year,cited_by_count,ids,open_access,best_oa_location,"
              "primary_location,authorships,biblio,type,abstract_inverted_index")


def _oa_get(params: dict) -> list[dict]:
    key = os.environ.get("OPENALEX_API_KEY")
    if key:
        params = {**params, "api_key": key}
    r = get("https://api.openalex.org/works", {**params, "select": _OA_SELECT}, tries=1)
    if r.status_code != 200:
        raise ConnectionError(f"openalex {r.status_code}")
    return [_oa(w) for w in r.json().get("results", []) if w.get("title") or w.get("display_name")]


def openalex_search(query: str, n: int = 20, year: str = "") -> list[dict]:
    params = {"search": query, "per-page": min(n, 50)}
    lo, hi = year_range(year)
    if lo or hi:
        params["filter"] = f"publication_year:{lo or 1500}-{hi or 2100}"
    return _oa_get(params)


def openalex_work(doi: str) -> dict | None:
    key = os.environ.get("OPENALEX_API_KEY")
    r = get(f"https://api.openalex.org/works/doi:{doi}", {"select": _OA_SELECT, **({"api_key": key} if key else {})},
            tries=1)
    return _oa(r.json()) if _must(r, "openalex") is not None else None


# ---------------------------------------------------------------- Europe PMC
def _epmc(rec: dict) -> dict:
    authors = []
    for a in ((rec.get("authorList") or {}).get("author") or [])[:60]:
        if a.get("lastName"):
            authors.append({"family": a["lastName"], "given": a.get("firstName") or a.get("initials") or ""})
        elif a.get("collectiveName"):
            authors.append({"name": a["collectiveName"]})
    j = (rec.get("journalInfo") or {})
    types = (rec.get("pubTypeList") or {}).get("pubType") or []
    kind = "preprint" if rec.get("source") == "PPR" else "review" if any("review" in str(t).lower() for t in types) else "article"
    year = rec.get("pubYear")
    return {"doi": clean_doi(rec["doi"]) if rec.get("doi") else None, "pmid": rec.get("pmid"), "pmcid": rec.get("pmcid"),
            "title": _strip_tags(rec.get("title") or "").rstrip("."), "authors": authors,
            "year": int(year) if str(year or "").isdigit() else None, "venue": (j.get("journal") or {}).get("title"),
            "volume": j.get("volume"), "issue": j.get("issue"), "pages": rec.get("pageInfo"), "kind": kind,
            "abstract": _strip_tags(rec.get("abstractText") or ""), "cited_by": rec.get("citedByCount"),
            "meta": {"abbr": (j.get("journal") or {}).get("isoabbreviation") or "", "epmc_source": rec.get("source"),
                     "open_access": rec.get("isOpenAccess") == "Y"}}


def europepmc_search(query: str, n: int = 20, year: str = "") -> list[dict]:
    lo, hi = year_range(year)
    q = query + (f" AND PUB_YEAR:[{lo or 1800} TO {hi or 2100}]" if lo or hi else "")
    r = get("https://www.ebi.ac.uk/europepmc/webservices/rest/search",
            {"query": q, "format": "json", "resultType": "core", "pageSize": min(n, 50)})
    if _must(r, "europepmc", absent=(400, 404)) is None:
        return []
    return [_epmc(x) for x in (r.json().get("resultList") or {}).get("result") or [] if x.get("title")]


def openalex_cited_by(doi: str, n: int = 30) -> list[dict]:
    return _oa_get({"filter": f"cites:https://doi.org/{doi}", "per-page": min(n, 50), "sort": "cited_by_count:desc"})


# ---------------------------------------------------------------- merge / resolve / search
def _tkey(rec: dict) -> str:
    t = re.sub(r"[^a-z0-9㐀-鿿]+", "", (rec.get("title") or "").lower())
    return t[:70]


def merge(a: dict, b: dict) -> dict:
    out = dict(a)
    for k, v in b.items():
        if k == "meta":
            m = dict(out.get("meta") or {})
            for mk, mv in (v or {}).items():
                if mk not in m or not m[mk]:
                    m[mk] = mv
            out["meta"] = m
        elif k == "cited_by":
            out[k] = max(x for x in (out.get(k), v, 0) if x is not None) if (out.get(k) or v) else out.get(k)
        elif k == "abstract":
            if len(v or "") > len(out.get(k) or ""):
                out[k] = v
        elif out.get(k) in (None, "", []):
            out[k] = v
    return out


def dedupe(lists: list[list[dict]]) -> tuple[list[dict], list[list[int]]]:
    """Merge records across result lists. Returns merged records and, per list, the merged index of each item.

    Two records are one paper only when they share a strong identifier (DOI, PMID, PMCID, arXiv id) and do not
    contradict each other on another one.  The same title is not enough: a preprint and the published article share
    it.  A same-title neighbour is noted on the record (meta.same_title_as) for the reader, and nothing is merged."""
    from .store import norm_id

    def ids_of(rec: dict) -> dict[str, str]:
        out = {}
        for k in ("doi", "pmid", "pmcid", "arxiv"):
            v = norm_id(k, rec.get(k))
            if v:
                out[k] = v
        m = re.fullmatch(r"10\.48550/arxiv\.(.+)", out.get("doi", ""))
        if m and "arxiv" not in out:
            out["arxiv"] = re.sub(r"v\d+$", "", m.group(1))
        return out

    merged: list[dict] = []
    held: list[dict[str, str]] = []
    index: dict[tuple[str, str], int] = {}
    titles: dict[str, int] = {}
    ranks: list[list[int]] = []
    for lst in lists:
        cur = []
        for rec in lst:
            ids = ids_of(rec)
            hits = {index[(k, v)] for k, v in ids.items() if (k, v) in index}
            hit = None
            if len(hits) == 1:
                cand = next(iter(hits))
                if all(held[cand].get(k, v) == v for k, v in ids.items()):
                    hit = cand
            if hit is None:
                hit = len(merged)
                merged.append(dict(rec))
                held.append(dict(ids))
                tk = _tkey(rec)
                if len(tk) > 25:
                    if tk in titles:
                        merged[hit].setdefault("meta", {})
                        merged[hit]["meta"] = {**merged[hit]["meta"], "same_title_as": titles[tk]}
                    else:
                        titles[tk] = hit
            else:
                merged[hit] = merge(merged[hit], rec)
                held[hit].update(ids)
            for kv in ids.items():
                index.setdefault(kv, hit)
            cur.append(hit)
        ranks.append(cur)
    return merged, ranks


def resolve(kind: str, value: str) -> dict | None:
    """Metadata for one identifier (doi / pmid / pmcid / arxiv)."""
    if kind == "pmid":
        recs = pubmed_fetch([value])
        return recs[0] if recs else None
    if kind == "arxiv":
        recs = arxiv_fetch([value])
        return recs[0] if recs else None
    if kind == "pmcid":
        ids = pubmed_ids(f"{value}[pmcid]", 1)
        recs = pubmed_fetch(ids[:1]) if ids else []
        if recs:
            recs[0]["pmcid"] = value
            return recs[0]
        return {"pmcid": value, "title": value}
    if kind == "doi":
        ex = cf.ThreadPoolExecutor(3)
        with deadline(20):
            f1, f2 = ex.submit(bound(crossref_work, value)), ex.submit(bound(pubmed_by_doi, value))
            f3 = ex.submit(bound(openalex_work, value))  # adds the open-access link and an abstract when the others lack them
        recs, failed = [], 0
        for f in (f1, f2, f3):
            try:
                rec = f.result(timeout=21)
            except Exception:
                rec, failed = None, failed + 1
            if rec:
                recs.append(rec)
        ex.shutdown(wait=False, cancel_futures=True)
        if not recs:
            if failed:           # an index that did not answer might have known it: "could not ask", not "does not exist"
                raise ConnectionError(f"{failed} of crossref, pubmed and openalex did not answer; the rest do not have it")
            return None
        out = recs[0]
        for r in recs[1:]:
            out = merge(r, out) if r.get("pmid") else merge(out, r)
        out["doi"] = value
        return out
    return None


BACKENDS = {"pubmed": pubmed_search, "europepmc": europepmc_search, "openalex": openalex_search,
            "crossref": crossref_search, "arxiv": arxiv_search}


def search_all(query: str, n: int = 20, year: str = "", where: str = "all", budget: float = 13.0):
    """Query the backends in parallel -> (per-backend result lists, notes)."""
    names = list(BACKENDS) if where in ("", "all") else [w for w in re.split(r"[,\s+]+", where.lower()) if w in BACKENDS]
    if not names:
        raise ValueError(f"where must be all or some of: {', '.join(BACKENDS)}")
    ex = cf.ThreadPoolExecutor(len(names))
    with deadline(budget):
        futs = {ex.submit(bound(BACKENDS[b], query, n, year)): b for b in names}
    done, pending = cf.wait(futs, timeout=budget + 0.5)
    lists, notes = {}, []
    for f in done:
        b = futs[f]
        try:
            lists[b] = f.result()
        except Exception as exc:
            notes.append(f"{b} unavailable ({str(exc)[:60]})")
    for f in pending:
        notes.append(f"{futs[f]} unavailable (timed out)")
    ex.shutdown(wait=False, cancel_futures=True)
    return lists, notes


def snowball(rec: dict, n: int = 30, budget: float = 16.0) -> tuple[dict[str, list[dict]], list[str]]:
    """References, citing papers and similar papers of one record."""
    jobs = {}
    ex = cf.ThreadPoolExecutor(4)
    with deadline(budget):
        if rec.get("pmid"):
            for kind in ("refs", "cited_by", "similar"):
                jobs[ex.submit(bound(lambda k=kind: pubmed_fetch(pubmed_links(rec["pmid"], k, 150 if k == "refs" else n))))] = kind
        elif rec.get("doi"):
            def refs():
                dois = ((crossref_work(rec["doi"]) or {}).get("meta") or {}).get("refs") or []
                return crossref_dois(dois[:n])

            jobs[ex.submit(bound(refs))] = "refs"
            jobs[ex.submit(bound(openalex_cited_by, rec["doi"], n))] = "cited_by"
    done, pending = cf.wait(jobs, timeout=budget + 0.5)
    out, notes = {}, []
    for f in done:
        try:
            out[jobs[f]] = f.result()
        except Exception as exc:
            notes.append(f"{jobs[f]} unavailable ({str(exc)[:60]})")
    for f in pending:
        notes.append(f"{jobs[f]} timed out")
    ex.shutdown(wait=False, cancel_futures=True)
    if not jobs:
        notes.append("this source has no PMID or DOI to follow")
    return out, notes


def author_short(rec: dict) -> str:
    au = rec.get("authors") or []
    if not au:
        return ""
    def fam(a):
        if isinstance(a, str):
            a = {"name": a}
        if a.get("family"):
            return a["family"]
        name = a.get("name") or ""
        if re.search(r"group|consorti|collaborat|committee|investigators|network|team|society|on behalf|\(", name, re.I):
            return name
        words = name.split()
        if len(words) > 1 and re.fullmatch(r"[A-Z]{1,3}", words[-1]):    # "van der Berg JH": family name, then initials
            return " ".join(words[:-1])
        return words[-1] if words else ""

    return fam(au[0]) + (" et al." if len(au) > 2 else f" & {fam(au[1])}" if len(au) == 2 else "")


def cite_short(rec: dict) -> str:
    bits = [author_short(rec), str(rec.get("year") or ""), (rec.get("meta") or {}).get("abbr") or rec.get("venue") or ""]
    return " · ".join(b for b in bits if b)
