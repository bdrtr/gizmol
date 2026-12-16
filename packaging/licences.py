#!/usr/bin/env python3
"""Writes the licences of the libraries and the data in gizmol's program, for the release to carry.

    python3 packaging/licences.py x86_64-unknown-linux-gnu > THIRD-PARTY.txt

The libraries are the ones cargo says are built into the program for that system; their licences
are the files in their sources. Stops at a library whose licence is not among ACCEPTED: the ones
that ask for no more than their text, and MPL-2.0, which asks where an unchanged library's source is
(its line says).
"""

import json
import pathlib
import re
import subprocess
import sys

ACCEPTED = {
    "0BSD", "Apache-2.0", "BSD-2-Clause", "BSD-3-Clause", "BSL-1.0", "CC0-1.0", "CDLA-Permissive-2.0",
    "ISC", "MIT", "MIT-0", "MPL-2.0", "OFL-1.1", "OpenSSL", "Unicode-3.0", "Unlicense", "Zlib",
}
FILES = re.compile(r"(un)?licen[cs]e|copying|notice|ofl", re.IGNORECASE)
# Libraries whose packages leave their licence out: it is here as their repository has it.
KEPT = pathlib.Path(__file__).parent / "licences"
KEPT_FOR = {"rusty_h264-common": "rusty_h264.txt", "rusty_h264-encoder": "rusty_h264.txt"}
# Data in the program that is not a library's: the notice it asks for.
DATA = ["top8000.txt", "cctbx.txt"]
NOT_TEXT = {".rs", ".py", ".html", ".json", ".toml", ".c", ".h", ".go", ".sh", ".pl"}


def is_accepted(expression):
    """Whether an SPDX expression can be met by the licences accepted."""
    tokens = re.findall(r"\(|\)|[^\s()/]+|/", expression)
    python = []
    for i, token in enumerate(tokens):
        if token == "WITH" or (i and tokens[i - 1] == "WITH"):
            continue  # An exception only gives more.
        words = {"OR": "or", "/": "or", "AND": "and", "(": "(", ")": ")"}
        python.append(words.get(token) or str(token in ACCEPTED))
    return bool(python) and eval(" ".join(python), {"__builtins__": {}})


def built_in(metadata):
    """The packages built into the program: what it needs to run, and what those do."""
    nodes = {node["id"]: node for node in metadata["resolve"]["nodes"]}
    packages = {package["id"]: package for package in metadata["packages"]}
    start = next(i for i, package in packages.items() if package["name"] == "gizmol")
    found, waiting = set(), [start]
    while waiting:
        package = waiting.pop()
        if package in found:
            continue
        found.add(package)
        for dep in nodes[package]["deps"]:
            runs = any(kind["kind"] is None for kind in dep["dep_kinds"])
            macro = any("proc-macro" in t["kind"] for t in packages[dep["pkg"]]["targets"])
            if runs and not macro:
                waiting.append(dep["pkg"])
    return sorted((packages[i] for i in found), key=lambda p: (p["name"], p["version"]))


def texts(package):
    """The licence files of a package, or of the repository it is a part of."""
    folder = pathlib.Path(package["manifest_path"]).parent
    named = [p for p in folder.rglob("*") if FILES.search(p.name) and p.suffix not in NOT_TEXT]
    # A crate of a larger repository has its licence at the top of it.
    for above in folder.parents[:3] if not named or (package["source"] or "").startswith("git") else []:
        named += [p for p in above.glob("*") if FILES.match(p.name)]
    files = sorted(p for p in named if p.is_file())
    if not files and package["name"] in KEPT_FOR:
        files = [KEPT / KEPT_FOR[package["name"]]]
    return [p.read_text(encoding="utf-8", errors="replace").strip() for p in files]


def main():
    command = ["cargo", "metadata", "--format-version=1", "--locked", "--filter-platform", sys.argv[1]]
    metadata = json.loads(subprocess.run(command, check=True, stdout=subprocess.PIPE).stdout)
    by_text, refused = {}, []
    for package in built_in(metadata):
        if package["source"] is None:
            continue  # gizmol's own
        name = f"{package['name']} {package['version']}"
        licence = package["license"] or "no licence stated"
        if not is_accepted(licence):
            refused.append(f"{name}: {licence}")
        line = f"  {name} ({licence})"
        if package["repository"]:
            line += f" — {package['repository']}"
        authors = ", ".join(a.split(" <")[0] for a in package["authors"]) or "its authors"
        none = [f"(Its package carries no licence text.) By {authors}."]
        for text in dict.fromkeys(texts(package) or none):
            by_text.setdefault(text, []).append(line)
    if refused:
        sys.exit("not among the licences accepted:\n" + "\n".join(refused))
    out = ["The libraries and data gizmol's program is built from, and their licences.",
           "gizmol itself is MIT OR Apache-2.0."]
    for text, lines in by_text.items():
        out += ["", "=" * 80, *lines, "", text]
    for name in DATA:
        out += ["", "=" * 80, "", (KEPT / name).read_text(encoding="utf-8").strip()]
    sys.stdout.reconfigure(encoding="utf-8")
    print("\n".join(out))


if __name__ == "__main__":
    main()
