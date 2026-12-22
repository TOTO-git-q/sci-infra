"""Extract article metadata, paragraphs and captions from JATS XML."""
from __future__ import annotations

import gzip
from collections.abc import Iterable, Iterator
from xml.etree import ElementTree as ET

from lit.sections import classify_heading


_PARAGRAPH_EXCLUSIONS = {"fig", "table-wrap", "disp-formula"}


def _collapsed(parts: Iterator[str]) -> str:
    return " ".join("".join(parts).split())


def _text(node: ET.Element | None) -> str:
    return _collapsed(node.itertext()) if node is not None else ""


def _paragraph_parts(node: ET.Element) -> Iterator[str]:
    if node.text:
        yield node.text
    for child in node:
        if child.tag not in _PARAGRAPH_EXCLUSIONS:
            yield from _paragraph_parts(child)
        if child.tail:
            yield child.tail


def _paragraph_nodes(node: ET.Element) -> Iterator[ET.Element]:
    """Find paragraphs owned by this container, stopping at child sections."""
    for child in node:
        if child.tag == "p":
            yield child
        elif child.tag != "sec" and child.tag not in _PARAGRAPH_EXCLUSIONS:
            yield from _paragraph_nodes(child)


def _join_paragraphs(paragraphs: Iterable[ET.Element]) -> str:
    return "\n\n".join(filter(None, (_collapsed(_paragraph_parts(p)) for p in paragraphs)))


def _abstract_paragraphs(node: ET.Element) -> list[str]:
    if node.tag == "p":
        text = _collapsed(_paragraph_parts(node))
        return [text] if text else []

    paragraphs = [
        text
        for child in node
        if child.tag not in _PARAGRAPH_EXCLUSIONS and child.tag != "title"
        for text in _abstract_paragraphs(child)
    ]
    if node.tag == "sec" and paragraphs:
        title = _text(node.find("title"))
        if title:
            paragraphs[0] = f"{title}: {paragraphs[0]}"
    return paragraphs


def _sections(node: ET.Element, titles: tuple[str, ...] = (), sec_type: str | None = None) -> Iterator[dict]:
    if node.tag == "sec":
        title = _text(node.find("title"))
        if title:
            titles = (*titles, title)
        sec_type = node.get("sec-type") or sec_type
        paragraphs = []
        for child in node:
            if child.tag == "p":
                paragraphs.append(child)
            elif child.tag == "list":
                paragraphs.extend(_paragraph_nodes(child))
        text = _join_paragraphs(paragraphs)
        if text:
            heading = " > ".join(titles)
            yield {"heading": heading, "kind": classify_heading(heading, sec_type), "text": text}

    for child in node:
        if child.tag not in _PARAGRAPH_EXCLUSIONS:
            yield from _sections(child, titles, sec_type)


def parse_jats(xml_bytes) -> dict:
    if xml_bytes.startswith(b"\x1f\x8b"):
        xml_bytes = gzip.decompress(xml_bytes)
    article = ET.fromstring(xml_bytes)
    for node in article.iter():
        node.tag = node.tag.rsplit("}", 1)[-1]
        node.attrib = {key.rsplit("}", 1)[-1]: value for key, value in node.attrib.items()}
    for node in article.iter():
        for back in node.findall("back"):
            node.remove(back)

    meta = "front/article-meta/"
    title = _text(article.find(meta + "title-group/article-title"))
    abstract = "\n\n".join(
        paragraph
        for node in article.findall(meta + "abstract")
        for paragraph in _abstract_paragraphs(node)
    )
    license_node = article.find(meta + "permissions/license")
    license_info = None
    if license_node is not None:
        url = license_node.get("href", "").strip()
        if not url:
            url = next((
                text
                for child in license_node.iter()
                if child.tag in {"ext-link", "license_ref"} and (text := _text(child))
            ), None)
        license_info = {"url": url, "text": _text(license_node)}

    sections = []
    body = article.find("body")
    if body is not None:
        outside = _join_paragraphs(_paragraph_nodes(body))
        if outside:
            sections.append({"heading": "", "kind": "other", "text": outside})
        sections.extend(_sections(body))

    captions = [
        f"{_text(node.find('label'))}: {_text(node.find('caption'))}"
        for node in article.iter()
        if node.tag in {"fig", "table-wrap"}
    ]
    return {
        "title": title,
        "abstract": abstract,
        "license": license_info,
        "sections": sections,
        "captions": captions,
    }
