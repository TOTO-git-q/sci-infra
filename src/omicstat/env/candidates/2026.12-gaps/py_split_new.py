#!/usr/bin/env python3
"""Split the 2026.12 Python add-on lock into the parts the gap image installs.

Usage: python py_split_new.py <base_py_lock.txt> <py_addons_lock.txt> <out_wheels.txt> <out_sdists.txt> <out_buildreq.txt> <compile_csv> <buildreq_csv>

- Only packages absent from the base lock are kept (the base image already has the rest).
- A package present in both locks must have the same version, otherwise the layer would not be additive
  (OS_ENV_LAYER_FAILED).
- <compile_csv> names the sdist-only packages that are built into wheels in the compiler stage; each must be new.
- <buildreq_csv> names new packages the compiler stage needs installed before building (for example cython).
Requirement blocks keep every --hash line exactly as exported, so `pip install --require-hashes` still refuses
any file that is not in the lock. Standard library only. ASCII only.
"""
import re
import sys


def blocks(text):
    out, cur = [], []
    for line in text.splitlines():
        if re.match(r"^[A-Za-z0-9]", line):
            if cur:
                out.append(cur)
            cur = [line]
        elif cur and line.startswith("    --hash="):
            cur.append(line)
    if cur:
        out.append(cur)
    result = {}
    for block in out:
        m = re.match(r"^([A-Za-z0-9_.\-]+)==([^\s\\]+)", block[0])
        if not m:
            raise SystemExit("OS_ENV_CHECK_FAILED: cannot read requirement line %r" % block[0])
        name = re.sub(r"[-_.]+", "-", m.group(1)).lower()
        if not any(x.lstrip().startswith("--hash=") for x in block[1:]):
            raise SystemExit("OS_ENV_CHECK_FAILED: %s has no hashes" % name)
        lines = [x.rstrip() for x in block]
        lines[-1] = lines[-1].rstrip("\\").rstrip()
        result[name] = (m.group(2), lines)
    return result


def norm(csv):
    return [re.sub(r"[-_.]+", "-", x.strip()).lower() for x in csv.split(",") if x.strip()]


def main(argv):
    if len(argv) != 8:
        raise SystemExit(__doc__)
    base = blocks(open(argv[1], encoding="utf-8").read())
    add = blocks(open(argv[2], encoding="utf-8").read())
    compile_set, buildreq = norm(argv[6]), norm(argv[7])
    drift = sorted("%s base=%s addons=%s" % (k, base[k][0], add[k][0]) for k in add if k in base and base[k][0] != add[k][0])
    if drift:
        raise SystemExit("OS_ENV_LAYER_FAILED: " + "; ".join(drift))
    new = sorted(k for k in add if k not in base)
    for k in compile_set + buildreq:
        if k not in new:
            raise SystemExit("OS_ENV_CHECK_FAILED: %s is not a new package of the add-on lock" % k)
    emit = lambda names: "\n".join("\n".join(add[k][1]) for k in names) + "\n"
    open(argv[3], "w", encoding="utf-8", newline="\n").write(emit([k for k in new if k not in compile_set]))
    open(argv[4], "w", encoding="utf-8", newline="\n").write(emit(compile_set))
    open(argv[5], "w", encoding="utf-8", newline="\n").write(emit(buildreq))
    print("base %d, add-on lock %d, new %d (wheels %d, built from source %d)"
          % (len(base), len(add), len(new), len(new) - len(compile_set), len(compile_set)))


if __name__ == "__main__":
    main(sys.argv)
