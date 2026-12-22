"""Europe PMC REST requests and search-record helpers."""
from __future__ import annotations

import json
import time
from collections.abc import Iterator
from datetime import date, datetime, timezone
from email.utils import parsedate_to_datetime
from http.client import HTTPException
from threading import Lock
from urllib.error import HTTPError
from urllib.parse import quote, urlencode
from urllib.request import Request, urlopen

from lit import ids


class EpmcError(Exception):
    """A request failed permanently or ran out of retries."""


def _urllib_open(url, headers, timeout):
    try:
        with urlopen(Request(url, headers=headers), timeout=timeout) as response:
            return response.status, dict(response.headers), response.read()
    except HTTPError as error:
        with error:
            return error.code, dict(error.headers or {}), b""


def _retry_delay(headers: dict, backoff: int) -> float:
    value = next((value for key, value in headers.items() if key.lower() == "retry-after"), None)
    if value is None:
        return backoff
    try:
        delay = float(value)
    except ValueError:
        try:
            retry_at = parsedate_to_datetime(value)
        except (ValueError, OverflowError):
            return backoff
        if retry_at.tzinfo is None:
            retry_at = retry_at.replace(tzinfo=timezone.utc)
        delay = (retry_at - datetime.now(timezone.utc)).total_seconds()
    return min(120, max(0, delay))


class EpmcClient:
    def __init__(
        self,
        base="https://www.ebi.ac.uk/europepmc/webservices/rest",
        min_interval=0.34,
        timeout=60,
        user_agent="lit-crawler/1 (literature library; research use)",
        opener=None,
        sleep=time.sleep,
        clock=time.monotonic,
    ):
        self._base = base.rstrip("/")
        self._min_interval = min_interval
        self._timeout = timeout
        self._headers = {"User-Agent": user_agent}
        self._opener = _urllib_open if opener is None else opener
        self._sleep = sleep
        self._clock = clock
        self._last_request = None
        self._request_lock = Lock()

    def _open(self, url):
        with self._request_lock:
            if self._last_request is not None:
                wait = self._min_interval - (self._clock() - self._last_request)
                if wait > 0:
                    self._sleep(wait)
            self._last_request = self._clock()
            return self._opener(url, self._headers.copy(), self._timeout)

    def _get(self, path: str, **params) -> bytes | None:
        url = self._base + path
        if params:
            url += "?" + urlencode(params)
        for attempt in range(5):
            backoff = 2 ** (attempt + 1)
            try:
                status, headers, body = self._open(url)
            except (OSError, HTTPException) as error:
                if attempt == 4:
                    raise EpmcError(f"Europe PMC connection failed for {url}") from error
                self._sleep(backoff)
                continue

            if 200 <= status < 300:
                return body
            if status == 404:
                return None
            if attempt == 4 or not (status == 429 or 500 <= status < 600):
                raise EpmcError(f"Europe PMC returned HTTP {status} for {url}")
            self._sleep(_retry_delay(headers, backoff))

    def search_page(self, query, *, cursor="*", page_size=100, result_type="core") -> dict | None:
        body = self._get(
            "/search", query=query, resultType=result_type, pageSize=page_size,
            format="json", cursorMark=cursor,
        )
        if body is None:
            return None
        data = json.loads(body)
        next_cursor = data.get("nextCursorMark")
        return {
            "hit_count": data.get("hitCount", 0),
            "next_cursor": next_cursor if next_cursor and next_cursor != cursor else None,
            "results": (data.get("resultList") or {}).get("result") or [],
        }

    def iter_search(self, query, *, max_records, page_size=100, cursor="*") -> Iterator[tuple[dict, str]]:
        remaining = max_records
        while remaining > 0:
            page = self.search_page(query, cursor=cursor, page_size=page_size)
            if page is None or not page["results"]:
                return
            for record in page["results"][:remaining]:
                yield record, cursor
                remaining -= 1
            cursor = page["next_cursor"]
            if cursor is None:
                return

    def fulltext_xml(self, pmcid) -> bytes | None:
        return self._get(f"/{quote(pmcid, safe='')}/fullTextXML")

    def citations(self, source, ext_id, *, page=1, page_size=1000) -> dict | None:
        path = f"/{quote(source, safe='')}/{quote(ext_id, safe='')}/citations"
        body = self._get(path, page=page, pageSize=page_size, format="json")
        if body is None:
            return None
        data = json.loads(body)
        return {
            "hit_count": data.get("hitCount", 0),
            "citations": (data.get("citationList") or {}).get("citation") or [],
        }

    def lookup(self, identifier) -> dict | None:
        doi = ids.normalize_doi(identifier)
        pmid = ids.normalize_pmid(identifier)
        pmcid = ids.normalize_pmcid(identifier)
        if doi:
            query = f'DOI:"{doi}"'
        elif pmid:
            query = f"EXT_ID:{pmid} AND SRC:MED"
        elif pmcid:
            query = f"PMCID:{pmcid}"
        else:
            return None
        return next((record for record, _ in self.iter_search(query, max_records=1, page_size=1)), None)

    def lookup_many_med(self, pmids: list[str]) -> list[dict] | None:
        records = []
        for start in range(0, len(pmids), 50):
            batch = pmids[start:start + 50]
            query = f"EXT_ID:({' OR '.join(batch)}) AND SRC:MED"
            page = self.search_page(query, page_size=len(batch))
            if page is None:
                return None
            records.extend(page["results"])
        return records


def record_ids(rec) -> dict:
    return {
        "doi": ids.normalize_doi(rec.get("doi")),
        "pmid": ids.normalize_pmid(rec.get("pmid")),
        "pmcid": ids.normalize_pmcid(rec.get("pmcid")),
    }


def record_license(rec) -> tuple[str | None, str]:
    license_text = rec.get("license")
    if not license_text or not license_text.strip():
        return None, "unknown"
    return license_text, ids.license_class(license_text)


def record_meta(rec) -> dict:
    journal = (rec.get("journalInfo") or {}).get("journal") or {}
    return {
        "title": rec.get("title"),
        "journal": journal.get("title"),
        "year": rec.get("pubYear"),
        "pub_date": rec.get("firstPublicationDate"),
        "first_index_date": rec.get("firstIndexDate"),
    }


def date_window_query(base_query, start: date, end: date) -> str:
    return f"({base_query}) AND FIRST_PDATE:[{start:%Y-%m-%d} TO {end:%Y-%m-%d}]"
