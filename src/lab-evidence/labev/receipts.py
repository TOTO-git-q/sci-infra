"""The receipts page: a draft as a marked-up proof. Every number shows where it comes from; problems sit in the
margin next to the line they belong to. One self-contained HTML file, written next to the draft."""
from __future__ import annotations

import datetime as _dt
import html
import json
from pathlib import Path

from . import values
from .check import Result
from .store import HOME, Store

FACET_ZH = {"est": "估计值", "lo": "区间下限", "hi": "区间上限", "p": "P 值", "n": "样本量"}
KIND_ZH = {"stale": "已过期", "against": "和参照文档不一致", "conflict": "和登记值对不上", "inconsistent": "自相矛盾", "unbacked": "找不到出处",
           "abstract": "摘要独有", "cite": "引用", "quote": "引语", "ref": "参考文献", "figure": "图片"}
VERDICT_ZH = {"ok": "核实无误", "minor": "有小出入", "mismatch": "信息对不上", "wrong": "编号指向另一篇论文",
              "missing": "查无此文", "unindexed": "库里查不到", "unchecked": "没查成"}


def ago_zh(ts: str | None) -> str:
    try:
        t = _dt.datetime.strptime(ts or "", "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=_dt.timezone.utc)
    except ValueError:
        return ""
    s = (_dt.datetime.now(_dt.timezone.utc) - t).total_seconds()
    if s < 90:
        return "刚刚"
    if s < 5400:
        return f"{round(s / 60)} 分钟前"
    if s < 129600:
        return f"{round(s / 3600)} 小时前"
    if s < 86400 * 45:
        return f"{round(s / 86400)} 天前"
    return t.astimezone().strftime("%Y-%m-%d")


def _info(store: Store, pid: str, m, hist_cache: dict) -> dict:
    t, f = m.tok, m.fact
    d: dict = {"st": m.status, "shown": t.text, "note": m.note}
    if f is None:
        return d
    if f.role == "doc":
        d.update(doc=f.where, quote=f.label[:260])
        return d
    v = store.value(pid, f.name)
    if v is None:
        return d
    facet = FACET_ZH.get(f.facet) or (f.facet.split(":", 1)[1].replace("|", " / ") if ":" in f.facet else f.facet)
    d.update(name=v["name"], facet=facet, value=values.fmt_value(v), label=v.get("label") or "",
             ver=v["ver"], when=ago_zh(v.get("created")), origin=values.origin_str(v.get("origin") or {}),
             formula=v.get("formula") or "")
    if v.get("kind") == "num" and v.get("num") is not None:
        raw = f"{v['num']:.8g}"
        if v.get("lo") is not None:
            raw += f"（{v['lo']:.8g} 到 {v['hi']:.8g}）"
        if v.get("p") is not None:
            raw += f"，p = {v['p']:.3g}"
        d["raw"] = raw
    key = v["name"].lower()
    if key not in hist_cache:
        hist_cache[key] = [{"ver": h["ver"], "value": values.fmt_value(h), "when": h["created"][:10],
                            "origin": values.origin_str(h.get("origin") or {})} for h in store.history(pid, v["name"])]
    if len(hist_cache[key]) > 1:
        d["hist"] = hist_cache[key]
    return d


def _summary(res: Result) -> list[str]:
    c = res.counts
    out = []
    solid = sum(c.get(k, 0) for k in ("ok", "doc", "derived", "stale", "conflict", "unbacked"))
    if res.has_facts:
        parts = [f"{c.get('ok', 0) + c.get('doc', 0)} 个有出处"]
        if c.get("derived"):
            parts.append(f"{c['derived']} 个能由登记的数算出来")
        if c.get("stale"):
            parts.append(f"{c['stale']} 个已经过期")
        if c.get("conflict"):
            parts.append(f"{c['conflict']} 个和登记值对不上")
        if c.get("unbacked"):
            parts.append(f"{c['unbacked']} 个找不到出处")
        out.append(f"文中有 {solid} 个要紧的数字：" + "，".join(parts) + "。")
    else:
        out.append("这个项目还没有登记任何数值，所以数字只查了彼此是否矛盾。")
    inc = sum(1 for i in res.issues if i.kind == "inconsistent")
    if inc:
        out.append(f"有 {inc} 处统计量自相矛盾。")
    if res.refs:
        n = len(res.refs)
        ok = sum(1 for e in res.refs if e.verdict in ("ok", "minor"))
        bad = [(k, sum(1 for e in res.refs if e.verdict == k)) for k in ("mismatch", "wrong", "missing")]
        tail = "，".join(f"{cnt} 条{VERDICT_ZH[k]}" for k, cnt in bad if cnt)
        out.append(f"参考文献 {n} 条，{ok} 条核实无误" + (f"，{tail}" if tail else "") + "。")
    if not any(i.sev >= 2 for i in res.issues):
        out.append("没有需要处理的地方。")
    return out


def build(store: Store, pid: str, res: Result) -> dict:
    hist_cache: dict = {}
    info: list[dict] = []
    by_seg: dict[int, list[dict]] = {}
    strip: list[dict] = []
    for m in res.marks:
        if m.status == "skip":
            continue
        i = len(info)
        info.append(_info(store, pid, m, hist_cache))
        by_seg.setdefault(m.seg, []).append({"s": m.tok.start, "e": m.tok.end, "st": m.status, "i": i})
        strip.append({"st": m.status, "seg": m.seg, "i": i})
    for si, a, b, idxs, ok in res.cites:
        i = len(info)
        if idxs:
            e = res.refs[idxs[0]]
            info.append({"st": "cite", "shown": res.segs[si].text[a:b], "ref": e.text[:300],
                         "verdict": VERDICT_ZH.get(e.verdict, e.verdict), "bad": e.verdict in ("wrong", "missing", "mismatch"),
                         "note": "；".join(e.problems_zh)})
            st = "citebad" if e.verdict in ("wrong", "missing", "mismatch") else "cite"
        else:
            info.append({"st": "cite", "shown": res.segs[si].text[a:b], "bad": True, "note": "参考文献表里没有对应条目"})
            st = "citebad"
        by_seg.setdefault(si, []).append({"s": a, "e": b, "st": st, "i": i})
    notes: dict[int, list[dict]] = {}
    loose: list[dict] = []
    for it in sorted(res.issues, key=lambda x: (-x.sev, x.start)):
        if it.kind == "ref":
            continue
        row = {"kind": KIND_ZH.get(it.kind, it.kind), "k": it.kind, "zh": it.zh or it.msg, "s": it.start, "e": it.end,
               "sev": it.sev}
        if it.seg >= 0:
            notes.setdefault(it.seg, []).append(row)
        else:
            loose.append(row)
    ref_span = None
    if res.refs:
        ref_span = (min(e.seg for e in res.refs) - 1, max(e.seg for e in res.refs))
    segs = []
    for si, s in enumerate(res.segs):
        if ref_span and ref_span[0] <= si <= ref_span[1]:
            continue
        marks = sorted(by_seg.get(si, []), key=lambda x: (x["s"], -x["e"]))
        clean, end = [], -1
        for mk in marks:  # overlapping spans cannot both be drawn; the first one wins
            if mk["s"] >= end:
                clean.append(mk)
                end = mk["e"]
        segs.append({"loc": s.loc, "kind": s.kind, "text": s.text, "marks": clean, "notes": notes.get(si, []), "si": si})
    refs = [{"n": e.n if e.n is not None else "", "text": e.text, "v": e.verdict, "verdict": VERDICT_ZH.get(e.verdict, e.verdict),
             "zh": "；".join(e.problems_zh), "doi": (e.rec or {}).get("doi") or "", "cited": e.cited} for e in res.refs]
    sections, last = [], None
    for k, st in enumerate(strip):
        sec = (res.segs[st["seg"]].section or "").split(" > ")[0]
        if sec != last:
            sections.append({"name": sec, "at": k})
            last = sec
    name = Path(res.target).name if res.target != "(text)" else "粘贴的文字"
    return {"file": name, "project": pid, "when": _dt.datetime.now().strftime("%Y-%m-%d %H:%M"),
            "summary": _summary(res), "segs": segs, "info": info, "refs": refs, "strip": strip,
            "sections": sections, "loose": loose, "has_facts": res.has_facts,
            "figures": [{"loc": f["loc"], "name": f["name"],
                         "status": {"current": "是登记的最新版", "stale": "是旧版", "unregistered": "没登记过",
                                    "unverified": "像登记过的图，但分不出是哪一版"}[f["status"]],
                         "bad": f["status"] in ("stale", "unverified")} for f in res.figures]}


def write(store: Store, pid: str, res: Result) -> str:
    data = build(store, pid, res)
    if res.target != "(text)":
        src = Path(res.target)
        out = src.with_name(src.stem + ".receipts.html")
    else:
        folder = HOME / "reports"
        folder.mkdir(parents=True, exist_ok=True)
        out = folder / f"{pid}-{_dt.datetime.now().strftime('%Y%m%d-%H%M%S')}.receipts.html"
    blob = json.dumps(data, ensure_ascii=False).replace("</", "<\\/")
    page = PAGE.replace("__TITLE__", html.escape(data["file"] + " 的核对回执")).replace("__DATA__", blob)
    out.write_text(page, encoding="utf-8", newline="\n")
    return str(out)


PAGE = r"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
:root {
  --paper: #F3F5F7; --sheet: #FFFFFF; --ink: #17212B; --graphite: #66727F; --rule: #DCE2E8;
  --blue: #7CC4E0; --blue-deep: #17698C; --red: #CF2F2A; --red-wash: #FCE9E7; --amber: #9A6700; --amber-wash: #FFEFC2;
  --ui: Bahnschrift, "DIN Alternate", "DengXian", "Microsoft YaHei UI", "PingFang SC", sans-serif;
  --text: "Sitka Text", Cambria, "Source Han Serif SC", "Songti SC", SimSun, serif;
}
* { box-sizing: border-box; }
html { background: var(--paper); }
body { margin: 0; color: var(--ink); font: 15px/1.6 var(--ui); -webkit-font-smoothing: antialiased; }
.sheet { max-width: 1180px; margin: 0 auto; background: var(--sheet); min-height: 100vh; padding: 56px 56px 96px; }
header h1 { font: 600 34px/1.15 var(--ui); font-stretch: 87%; letter-spacing: -0.01em; margin: 0 0 6px; overflow-wrap: anywhere; }
header .meta { color: var(--graphite); font-size: 14px; margin: 0 0 22px; }
header .sum { max-width: 62ch; font-size: 17px; line-height: 1.65; margin: 0; }
header .sum + .sum { margin-top: 4px; }

.strip { margin: 34px 0 6px; }
.strip svg { display: block; width: 100%; height: 112px; overflow: visible; }
.strip .labels { position: relative; height: 22px; margin-top: 4px; }
.strip .labels span { position: absolute; top: 0; font-size: 12.5px; color: var(--graphite); white-space: nowrap; }
.strip .base { stroke: var(--ink); stroke-width: 1; }
.strip rect { cursor: pointer; transform-box: fill-box; }
.strip rect.up { transform-origin: bottom; }
.strip rect.down { transform-origin: top; }
.strip rect:hover, .strip rect.on { filter: brightness(0.72); }
@media (prefers-reduced-motion: no-preference) {
  .strip rect { animation: draw 420ms cubic-bezier(.2,.7,.2,1) both; }
  @keyframes draw { from { transform: scaleY(0); } to { transform: scaleY(1); } }
}
.legend { display: flex; flex-wrap: wrap; gap: 6px 22px; color: var(--graphite); font-size: 13px; margin: 0 0 8px; padding: 0; list-style: none; }
.legend i { display: inline-block; width: 4px; height: 14px; margin-right: 7px; vertical-align: -2px; }
.tools { display: flex; align-items: center; gap: 18px; margin: 18px 0 0; padding: 14px 0 0; border-top: 1px solid var(--rule); font-size: 14px; }
.tools label { cursor: pointer; user-select: none; }
.tools input { accent-color: var(--ink); margin-right: 6px; }

.proof { margin-top: 26px; }
.row { display: grid; grid-template-columns: 62px minmax(0, 66ch) minmax(220px, 1fr); column-gap: 22px; padding: 7px 0; }
.row.h { padding-top: 30px; }
.row .loc { color: var(--graphite); font-size: 12px; padding-top: 5px; text-align: right; font-variant-numeric: tabular-nums; white-space: nowrap; }
.row .body { font: 17px/1.78 var(--text); overflow-wrap: anywhere; }
.row.h .body { font: 600 19px/1.3 var(--ui); font-stretch: 90%; }
.row.table .body, .row.caption .body { font-size: 15px; line-height: 1.6; }
.row.table .body { font-family: var(--ui); font-variant-numeric: tabular-nums; }
.row .sep { color: var(--rule); padding: 0 .5em; }
.row.quiet { display: none; }
.only-issues .row.clean { display: none; }

.n { border-bottom: 2px solid var(--blue); cursor: default; border-radius: 1px; outline-offset: 2px; }
.n.derived { border-bottom-style: dotted; }
.n.doc { border-bottom-color: var(--blue-deep); }
.n.weak { border-bottom: 1px dotted #B8C1CA; }
.n.stale { background: var(--amber-wash); border-bottom-color: var(--amber); }
.n.unbacked { border-bottom: 2px dashed var(--red); }
.n.conflict, .n.hot { background: var(--red-wash); border-bottom-color: var(--red); }
.n.cite { border-bottom: 1px dotted var(--graphite); }
.n.citebad { border-bottom: 2px dashed var(--red); }
.n.flash { animation: flash 1.2s ease-out; }
@keyframes flash { 0%, 40% { box-shadow: 0 0 0 4px #FFD84D; } 100% { box-shadow: 0 0 0 4px transparent; } }
.lit { background: #FFF6CF; }

.margin { font-size: 13.5px; line-height: 1.5; padding-top: 4px; }
.margin p { margin: 0 0 9px; padding-left: 12px; border-left: 3px solid var(--red); cursor: default; }
.margin p.stale { border-left-color: var(--amber); }
.margin p.sev1 { border-left-color: var(--rule); color: var(--graphite); }
.margin b { font-weight: 600; margin-right: .5em; color: var(--red); }
.margin p.stale b { color: var(--amber); }
.margin p.sev1 b { color: var(--graphite); }

.pop { position: absolute; z-index: 5; width: min(400px, calc(100vw - 32px)); background: var(--ink); color: #F3F5F7; padding: 14px 16px 15px;
  font: 13.5px/1.55 var(--ui); border-radius: 3px; box-shadow: 0 10px 30px rgba(23,33,43,.28); display: none; }
.pop.show { display: block; }
.pop .t { font-size: 16px; font-weight: 600; margin: 0 0 2px; overflow-wrap: anywhere; }
.pop .v { font-size: 15px; margin: 0 0 8px; font-variant-numeric: tabular-nums; }
.pop dl { margin: 0; display: grid; grid-template-columns: max-content 1fr; gap: 2px 12px; }
.pop dt { color: #9DB0C1; }
.pop dd { margin: 0; overflow-wrap: anywhere; font-variant-numeric: tabular-nums; }
.pop .note { margin: 9px 0 0; padding-top: 9px; border-top: 1px solid #3A4856; color: #FFD9A0; }
.pop .hist { margin: 9px 0 0; padding: 9px 0 0; border-top: 1px solid #3A4856; list-style: none; color: #C9D4DE; }
.pop .hist li.cur { color: #fff; }

h2 { font: 600 22px/1.2 var(--ui); font-stretch: 90%; margin: 56px 0 14px; }
.refs { list-style: none; margin: 0; padding: 0; }
.refs li { display: grid; grid-template-columns: 62px 164px minmax(0, 1fr); column-gap: 22px; padding: 9px 0; border-top: 1px solid var(--rule); }
.refs .num { color: var(--graphite); text-align: right; font-variant-numeric: tabular-nums; }
.refs .verdict { font-weight: 600; color: var(--blue-deep); }
.refs li.bad .verdict { color: var(--red); }
.refs li.soft .verdict { color: var(--graphite); }
.refs .txt { font: 15px/1.6 var(--text); overflow-wrap: anywhere; }
.refs .why { font: 13.5px/1.5 var(--ui); color: var(--red); margin-top: 3px; }
.refs li.soft .why { color: var(--graphite); }
.refs a { color: inherit; text-decoration-color: var(--blue); text-underline-offset: 3px; }
.loose p { margin: 0 0 8px; max-width: 70ch; }
footer { margin-top: 64px; color: var(--graphite); font-size: 13px; }
:focus-visible { outline: 2px solid var(--blue-deep); }

@media (max-width: 900px) {
  .sheet { padding: 28px 18px 72px; }
  header h1 { font-size: 26px; }
  .row { grid-template-columns: 44px minmax(0, 1fr); }
  .row .margin { grid-column: 2; padding-top: 8px; }
  .refs li { grid-template-columns: 44px minmax(0, 1fr); }
  .refs .verdict { grid-column: 2; }
  .refs .txt { grid-column: 2; }
}
@media print { .pop, .tools { display: none !important; } .sheet { padding: 0; } html { background: #fff; } }
</style>
</head>
<body>
<div class="sheet">
  <header>
    <h1 id="file"></h1>
    <p class="meta" id="meta"></p>
    <div id="sum"></div>
  </header>
  <section class="strip" aria-label="全文数字一览">
    <svg id="strip" role="img"></svg>
    <div class="labels" id="labels"></div>
    <ul class="legend" id="legend"></ul>
  </section>
  <div class="tools"><label><input type="checkbox" id="only">只看要处理的段落</label><span id="count"></span></div>
  <main class="proof" id="proof"></main>
  <section id="loose"></section>
  <section id="figs"></section>
  <section id="refsec"></section>
  <footer>蓝线是核对过的数字，鼠标移上去能看到它登记时的值、版本和来源。本页由 lab-evidence 生成，重新核对一次就会更新。</footer>
</div>
<div class="pop" id="pop" role="tooltip"></div>
<script id="data" type="application/json">__DATA__</script>
<script>
(function () {
  var D = JSON.parse(document.getElementById('data').textContent);
  var $ = function (id) { return document.getElementById(id); };
  var el = function (tag, cls, text) { var e = document.createElement(tag); if (cls) e.className = cls; if (text != null) e.textContent = text; return e; };
  var COLOR = { ok: '#7CC4E0', derived: '#7CC4E0', doc: '#17698C', weak: '#C3CCD5', stale: '#C98A0A', conflict: '#CF2F2A', unbacked: '#CF2F2A' };
  var NAME = { ok: '有出处', derived: '能由登记的数算出来', doc: '和参照文档一致', stale: '已过期，数值后来改过', conflict: '和登记值对不上', unbacked: '找不到出处', weak: '没核对的小数字' };
  var DOWN = { stale: 1, conflict: 1, unbacked: 1 };

  $('file').textContent = D.file + ' 的核对回执';
  $('meta').textContent = D.project + ' 项目，' + D.when + ' 核对';
  D.summary.forEach(function (s) { $('sum').appendChild(el('p', 'sum', s)); });

  // ---- the strip: one stroke per number, in reading order; problems hang below the line
  var svgNS = 'http://www.w3.org/2000/svg', svg = $('strip');
  var N = D.strip.length, W = 1000, base = 62, gap = 14;
  var secAt = {}; D.sections.forEach(function (s, i) { if (i) secAt[s.at] = 1; });
  var units = N + (D.sections.length - 1) * (gap / 6), step = Math.min(14, W / Math.max(units, 1)), bw = Math.max(1.2, step * 0.55);
  svg.setAttribute('viewBox', '0 0 ' + W + ' 112'); svg.setAttribute('preserveAspectRatio', 'none');
  var x = 0, xs = [], rects = [];
  D.strip.forEach(function (t, k) {
    if (secAt[k]) x += step * (gap / 6);
    var h = t.st === 'weak' ? 8 : DOWN[t.st] ? 44 : 38;
    var r = document.createElementNS(svgNS, 'rect');
    r.setAttribute('x', x.toFixed(2)); r.setAttribute('width', bw.toFixed(2));
    r.setAttribute('y', DOWN[t.st] ? base + 1 : base - h); r.setAttribute('height', h);
    r.setAttribute('fill', COLOR[t.st] || '#C3CCD5'); r.setAttribute('class', DOWN[t.st] ? 'down' : 'up');
    r.style.animationDelay = Math.min(k * 7, 520) + 'ms';
    if (t.st === 'derived') r.setAttribute('fill-opacity', '0.55');
    r.addEventListener('click', function () { jump(t.i); });
    r.addEventListener('mouseenter', function () { var n = document.querySelector('.n[data-i="' + t.i + '"]'); if (n) n.classList.add('lit'); });
    r.addEventListener('mouseleave', function () { var n = document.querySelector('.n[data-i="' + t.i + '"]'); if (n) n.classList.remove('lit'); });
    var title = document.createElementNS(svgNS, 'title'); title.textContent = D.info[t.i].shown + '：' + (NAME[t.st] || ''); r.appendChild(title);
    svg.appendChild(r); xs.push(x); rects[t.i] = r; x += step;
  });
  var line = document.createElementNS(svgNS, 'line');
  line.setAttribute('x1', 0); line.setAttribute('x2', Math.max(x, 40)); line.setAttribute('y1', base + 0.5); line.setAttribute('y2', base + 0.5); line.setAttribute('class', 'base');
  svg.insertBefore(line, svg.firstChild);
  var labels = $('labels');
  D.sections.forEach(function (s) {
    if (!s.name || xs[s.at] == null) return;
    var sp = el('span', null, s.name.length > 24 ? s.name.slice(0, 23) + '…' : s.name);
    sp.style.left = (xs[s.at] / W * 100) + '%'; labels.appendChild(sp);
  });
  var spans = Array.prototype.slice.call(labels.children), named = D.sections.filter(function (s) { return s.name && xs[s.at] != null; });
  var size = named.map(function (s) { var j = D.sections.indexOf(s); return (j + 1 < D.sections.length ? D.sections[j + 1].at : N) - s.at; });
  var placed = [];  // sections holding more numbers keep their label when two would collide
  spans.map(function (sp, i) { return i; }).sort(function (a, b) { return size[b] - size[a]; }).forEach(function (i) {
    var r = spans[i].getBoundingClientRect();
    if (placed.some(function (q) { return r.left < q.right + 10 && r.right > q.left - 10; })) spans[i].style.visibility = 'hidden';
    else placed.push(r);
  });
  if (!N) { svg.style.display = 'none'; labels.style.display = 'none'; }
  var seen = {}; D.strip.forEach(function (t) { seen[t.st] = (seen[t.st] || 0) + 1; });
  ['ok', 'derived', 'doc', 'stale', 'conflict', 'unbacked', 'weak'].forEach(function (k) {
    if (!seen[k]) return;
    var li = el('li'); var i = el('i'); i.style.background = COLOR[k]; if (k === 'derived') i.style.opacity = .55;
    li.appendChild(i); li.appendChild(document.createTextNode(NAME[k] + ' ' + seen[k])); $('legend').appendChild(li);
  });

  // ---- the proof: text with marks, problems in the margin beside their line
  var proof = $('proof'), issueRows = 0;
  D.segs.forEach(function (s) {
    var row = el('div', 'row ' + s.kind + (s.notes.length ? '' : ' clean'));
    row.appendChild(el('div', 'loc', s.kind === 'h' ? '' : s.loc));
    var body = el('div', 'body'), pos = 0, hot = s.notes.filter(function (n) { return n.sev >= 2 && n.e > n.s; });
    var put = function (text) {
      if (s.kind !== 'table') { body.appendChild(document.createTextNode(text)); return; }
      text.split(' | ').forEach(function (cell, i) { if (i) body.appendChild(el('span', 'sep', '|')); body.appendChild(document.createTextNode(cell)); });
    };
    s.marks.forEach(function (m) {
      if (m.s > pos) put(s.text.slice(pos, m.s));
      var cls = 'n ' + m.st;
      if (m.st !== 'stale' && m.st !== 'cite' && hot.some(function (n) { return n.k === 'inconsistent' && m.s >= n.s && m.e <= n.e; })) cls += ' hot';
      var sp = el('span', cls, s.text.slice(m.s, m.e)); sp.dataset.i = m.i; sp.tabIndex = 0; body.appendChild(sp); pos = m.e;
    });
    if (pos < s.text.length) put(s.text.slice(pos));
    row.appendChild(body);
    var mg = el('div', 'margin');
    s.notes.forEach(function (n) {
      var p = el('p', (n.k === 'stale' ? 'stale ' : '') + 'sev' + n.sev); p.appendChild(el('b', null, n.kind)); p.appendChild(document.createTextNode(n.zh));
      p.addEventListener('mouseenter', function () { mark(body, n, true); }); p.addEventListener('mouseleave', function () { mark(body, n, false); });
      mg.appendChild(p);
    });
    if (s.notes.some(function (n) { return n.sev >= 2; })) issueRows++;
    row.appendChild(mg); proof.appendChild(row);
  });
  function mark(body, n, on) {
    body.querySelectorAll('.n').forEach(function (sp) {
      var m = null, i = +sp.dataset.i;
      D.segs.some(function (s) { return s.marks.some(function (k) { if (k.i === i) { m = k; return true; } }); });
      if (m && m.s >= n.s && m.e <= n.e) sp.classList.toggle('lit', on);
    });
  }
  $('count').textContent = issueRows ? '有 ' + issueRows + ' 段需要处理' : '';
  $('only').addEventListener('change', function (e) { proof.classList.toggle('only-issues', e.target.checked); });

  // ---- provenance popover
  var pop = $('pop'), pinned = null;
  function fill(i) {
    var d = D.info[i]; pop.textContent = '';
    if (d.st === 'cite') {
      pop.appendChild(el('p', 't', d.bad ? (d.verdict || '没有对应条目') : (d.verdict || '引用')));
      if (d.ref) pop.appendChild(el('p', 'v', d.ref));
      if (d.note) pop.appendChild(el('p', 'note', d.note));
      return;
    }
    pop.appendChild(el('p', 't', d.name ? d.name + (d.facet ? ' 的' + d.facet : '') : d.doc ? '见 ' + d.doc : NAME[d.st] || ''));
    if (d.value) pop.appendChild(el('p', 'v', d.value));
    var dl = el('dl');
    var add = function (k, v) { if (!v) return; dl.appendChild(el('dt', null, k)); dl.appendChild(el('dd', null, v)); };
    add('文中写的', d.shown); add('登记的原值', d.raw); add('含义', d.label); add('算法', d.formula);
    if (d.ver) add('版本', '第 ' + d.ver + ' 版，' + d.when + '登记');
    add('来源', d.origin); add('参照原文', d.quote);
    pop.appendChild(dl);
    if (d.note) pop.appendChild(el('p', 'note', d.note));
    if (d.hist) {
      var ul = el('ul', 'hist');
      d.hist.forEach(function (h) { ul.appendChild(el('li', h.ver === d.ver ? 'cur' : '', '第 ' + h.ver + ' 版  ' + h.value + '  （' + h.when + (h.origin ? '，' + h.origin : '') + '）')); });
      pop.appendChild(ul);
    }
  }
  function show(sp) {
    fill(+sp.dataset.i); pop.classList.add('show');
    var r = sp.getBoundingClientRect(), pw = pop.offsetWidth, ph = pop.offsetHeight;
    var left = Math.max(12, Math.min(window.scrollX + r.left, window.scrollX + document.documentElement.clientWidth - pw - 12));
    var top = window.scrollY + r.bottom + 8;
    if (r.bottom + ph + 16 > window.innerHeight && r.top - ph - 8 > 0) top = window.scrollY + r.top - ph - 8;
    pop.style.left = left + 'px'; pop.style.top = top + 'px';
    if (rects[+sp.dataset.i]) rects[+sp.dataset.i].classList.add('on');
  }
  function hide() { pop.classList.remove('show'); rects.forEach(function (r) { if (r) r.classList.remove('on'); }); }
  proof.addEventListener('mouseover', function (e) { var sp = e.target.closest('.n'); if (sp && !pinned) show(sp); });
  proof.addEventListener('mouseout', function (e) { if (e.target.closest('.n') && !pinned) hide(); });
  proof.addEventListener('focusin', function (e) { var sp = e.target.closest('.n'); if (sp) show(sp); });
  proof.addEventListener('focusout', function () { if (!pinned) hide(); });
  document.addEventListener('click', function (e) {
    var sp = e.target.closest && e.target.closest('.n');
    if (sp) { pinned = sp; hide(); show(sp); } else if (!e.target.closest('.pop')) { pinned = null; hide(); }
  });
  document.addEventListener('keydown', function (e) { if (e.key === 'Escape') { pinned = null; hide(); } });
  function jump(i) {
    var sp = document.querySelector('.n[data-i="' + i + '"]'); if (!sp) return;
    $('only').checked = false; proof.classList.remove('only-issues');
    sp.scrollIntoView({ block: 'center', behavior: window.matchMedia('(prefers-reduced-motion: reduce)').matches ? 'auto' : 'smooth' });
    sp.classList.remove('flash'); void sp.offsetWidth; sp.classList.add('flash');
  }

  // ---- things that belong to no single line, figures, references
  if (D.loose.length) {
    var ls = $('loose'); ls.className = 'loose'; ls.appendChild(el('h2', null, '全文层面'));
    D.loose.forEach(function (n) { ls.appendChild(el('p', null, n.zh)); });
  }
  if (D.figures.length) {
    var fs = $('figs'); fs.appendChild(el('h2', null, '图片')); var ul = el('ul', 'refs');
    D.figures.forEach(function (f) {
      var li = el('li', f.bad ? 'bad' : ''); li.appendChild(el('span', 'num', f.loc)); li.appendChild(el('span', 'verdict', f.status)); li.appendChild(el('span', 'txt', f.name)); ul.appendChild(li);
    });
    fs.appendChild(ul);
  }
  if (D.refs.length) {
    var rs = $('refsec'); rs.appendChild(el('h2', null, '参考文献')); var ul2 = el('ul', 'refs');
    D.refs.forEach(function (r) {
      var soft = { minor: 1, unindexed: 1, unchecked: 1 }[r.v], bad = { mismatch: 1, wrong: 1, missing: 1 }[r.v];
      var li = el('li', bad ? 'bad' : soft ? 'soft' : '');
      li.appendChild(el('span', 'num', r.n === '' ? '' : String(r.n))); li.appendChild(el('span', 'verdict', r.verdict));
      var t = el('div', 'txt'); t.appendChild(document.createTextNode(r.text));
      if (r.zh) t.appendChild(el('div', 'why', r.zh));
      if (r.doi && !bad) { var a = el('a', null, '查到的记录'); a.href = 'https://doi.org/' + r.doi; a.rel = 'noopener'; var w = el('div', 'why'); w.style.color = 'inherit'; w.appendChild(a); t.appendChild(w); }
      li.appendChild(t); ul2.appendChild(li);
    });
    rs.appendChild(ul2);
  }
})();
</script>
</body>
</html>
"""
