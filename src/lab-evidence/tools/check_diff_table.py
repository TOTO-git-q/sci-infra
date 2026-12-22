"""Turn the number-by-number comparison of two check runs (tools/check_diff.py --json) into a table that says, for
every number judged differently, which kind of difference it is.

    python tools/check_diff_table.py <diff.json> <out.md>

Kinds (A = the older checker, B = the newer one):
  cited-source    A called it unbacked, or tied it to an unrelated recorded value, or 'derived' it from unrelated
                  numbers; B finds it in a passage of the paper the sentence cites
  label           a section / percentile / figure number that A read as a statistic and B does not read
  false-derive    A passed it as 'derivable' from numbers that have no backing themselves; B reports it unbacked
  coincidence     both tie it by value alone, to different recorded values (the known limit of matching by value)
  doc-to-ledger   A found it in the reference document; B does not read that number there (a number inside a
                  name such as "1000 Genomes" is no longer read) and ties it to a recorded value of the same size
Anything else is printed as 'UNCLASSIFIED' and makes the exit code 1: it has to be looked at by hand.
"""
import json
import sys
from pathlib import Path

ZH = {"cited-source/unbacked": "v3 误报无出处 → v4 在所引文献原文里找到",
      "cited-source/ok": "v3 误绑到无关的自家数值 → v4 改绑到所引文献原文",
      "cited-source/derived": "v3 凑出的推导 → v4 在所引文献原文里找到",
      "label/ok": "编号或标签：v3 当成数字并碰巧绑上 → v4 不读",
      "label/unbacked": "编号或标签：v3 误报无出处 → v4 不读",
      "label/other": "编号或标签：v4 不读（v3 也没核对它）",
      "false-derive": "v3 凑出的推导（假通过）→ v4 如实判无出处",
      "coincidence": "两版都只凭数值碰上，绑到的记录不同（按数值匹配的已知局限）",
      "doc-to-ledger": "v3 在参照文档里找到 → v4 在那里读不到这个数（名称里的数字不再当数字读），改按数值绑到账本"}


def kind(r: dict) -> str:
    a, b = r["a"], r["b"]
    if r["kind"] == "status" and b["status"] == "doc" and a["status"] in ("unbacked", "ok", "derived"):
        return f"cited-source/{a['status']}"
    if r["kind"] == "status" and a["status"] == "derived" and b["status"] == "unbacked":
        return "false-derive"
    if r["kind"] == "only_a":
        return f"label/{a['status'] if a['status'] in ('ok', 'unbacked') else 'other'}"
    if r["kind"] == "binding" and a["status"] == b["status"]:
        return "coincidence"
    if r["kind"] == "status" and a["status"] == "doc" and b["status"] == "ok":
        return "doc-to-ledger"
    return "UNCLASSIFIED"


def main(src: str, dst: str) -> int:
    d = json.loads(Path(src).read_bytes().decode("utf-8"))
    out = ["# v3 与 v4 的 check：逐个数字的差异", "",
           "由 `tools/check_diff.py` 比对两版在同一批稿件、同一份账本上的判定，再由 `tools/check_diff_table.py` 归类。", ""]
    odd = 0
    for name in sorted(d, key=lambda n: (".against" in n, n)):
        r = d[name]
        out += [f"## {name}", "", f"- v3：{r['counts_a']}，问题 {r['issues_a']} 条", f"- v4：{r['counts_b']}，问题 {r['issues_b']} 条", ""]
        if not r["marks"]:
            out += ["逐个数字的判定完全相同。", ""]
            continue
        tally: dict[str, int] = {}
        rows = []
        for m in r["marks"]:
            k = kind(m)
            odd += k == "UNCLASSIFIED"
            tally[k] = tally.get(k, 0) + 1
            a = f"{m['a']['status']} · {m['a']['fact']}" if m["a"] else "（未读）"
            b = f"{m['b']['status']} · {m['b']['fact']}" if m["b"] else "（未读）"
            ctx = m["context"].replace("|", "¦").replace("\n", " ")[20:95]
            rows.append(f"| {m['loc']} | `{m['text']}` | {a} | {b} | {ZH.get(k, k)} | {ctx} |")
        out += ["小计：" + "；".join(f"{ZH.get(k, k)} {n} 个" for k, n in sorted(tally.items(), key=lambda kv: -kv[1])), "",
                "| 位置 | 数字 | v3 | v4 | 归类 | 上下文 |", "|---|---|---|---|---|---|", *rows, ""]
        print(name, {ZH.get(k, k): n for k, n in tally.items()})
    Path(dst).write_bytes("\n".join(out).encode("utf-8"))
    print(f"written {dst}" + (f" · {odd} UNCLASSIFIED" if odd else " · every difference classified"))
    return 1 if odd else 0


if __name__ == "__main__":
    raise SystemExit(main(*sys.argv[1:3]))
