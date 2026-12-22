#!/usr/bin/env python3
"""Check that a gap image is exactly the sealed image plus the declared additions.

  python3 compare_locks.py r  <base pkg_lock.csv> <image pkg_lock.csv> <r_addons_lock.csv>
  python3 compare_locks.py py <base py_installed.csv> <image py_installed.csv> <base py_lock.txt> <py_addons_lock.txt>

R: every base row keeps its version, and the rows added by the image equal the add-on lock (name and version).
py: every base distribution keeps its version, and the distributions added by the image equal the add-on lock
minus the base lock (name and version). Exit 1 and print each difference otherwise. Standard library only. ASCII only.
"""
import csv
import re
import sys


def norm(name):
    return re.sub(r"[-_.]+", "-", name).lower()


def read_csv(path, name_key, version_key):
    out = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            out[norm(row[name_key])] = (row[name_key], row[version_key])
    return out


def read_requirements(path):
    out = {}
    for line in open(path, encoding="utf-8"):
        m = re.match(r"^([A-Za-z0-9_.\-]+)==([^\s\\]+)", line)
        if m:
            out[norm(m.group(1))] = (m.group(1), m.group(2))
    return out


def compare(base, image, expected_new):
    problems = []
    for k, (name, version) in sorted(base.items()):
        if k not in image:
            problems.append("lost: %s %s" % (name, version))
        elif image[k][1] != version:
            problems.append("changed: %s %s -> %s" % (name, version, image[k][1]))
    added = {k: v for k, v in image.items() if k not in base}
    for k, (name, version) in sorted(expected_new.items()):
        if k not in added:
            problems.append("missing addition: %s %s" % (name, version))
        elif added[k][1] != version:
            problems.append("wrong version: %s wanted %s got %s" % (name, version, added[k][1]))
    for k, (name, version) in sorted(added.items()):
        if k not in expected_new:
            problems.append("unexpected addition: %s %s" % (name, version))
    return problems, len(added)


def main(argv):
    if len(argv) >= 5 and argv[1] == "r":
        base = read_csv(argv[2], "package", "version")
        image = read_csv(argv[3], "package", "version")
        expected = read_csv(argv[4], "package", "version")
    elif len(argv) == 6 and argv[1] == "py":
        base = read_csv(argv[2], "package", "version")
        image = read_csv(argv[3], "package", "version")
        base_lock = read_requirements(argv[4])
        expected = {k: v for k, v in read_requirements(argv[5]).items() if k not in base_lock}
    else:
        raise SystemExit(__doc__)
    problems, n_added = compare(base, image, expected)
    for p in problems:
        print("  " + p)
    print("%s: base %d, image %d, added %d, expected additions %d -> %s"
          % (argv[1], len(base), len(image), n_added, len(expected), "FAIL" if problems else "PASS"))
    return 1 if problems else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
