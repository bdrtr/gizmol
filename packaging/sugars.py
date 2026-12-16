#!/usr/bin/env python3
"""Writes which sugar each of the PDB's components is, for core/src/sugars.rs.

    python3 packaging/sugars.py components.cif.gz > core/src/sugars/names.txt

The file is the wwPDB's Chemical Component Dictionary (https://files.wwpdb.org/pub/pdb/data/monomers/, CC0). Of most
single sugars it has the symbol they are drawn by (SNFG). Of those with a sulphate, a phosphate, a methyl or an acetyl on
an oxygen it has the name alone: such a one is the sugar whose name is left without them, as 2-O-sulfo-alpha-L-
idopyranuronic acid is an iduronic acid. Where it has the short IUPAC name too, as DGlcpNS[6S]a, that is to say the same.

A line of what is written is a symbol's name and then the components that are drawn as it.
"""

import collections
import gzip
import re
import sys

SYMBOL, SHORT = "SNFG CARBOHYDRATE SYMBOL", "CONDENSED IUPAC CARBOHYDRATE SYMBOL"
ON_OXYGEN = re.compile(r"\d(,\d)*-(di-|tri-|tetra-)?O-(sulfonato|sulfono|sulfo|phosphonato|phosphono|methyl|acetyl)-?")


def without(name):
    """A systematic name without what is on its oxygens, and without which way round its first carbon is."""
    name = re.sub(r"^methyl (.*)oside$", r"\1ose", name)
    name = ON_OXYGEN.sub("", name).replace("(sulfoamino)", "amino")
    return re.sub(r"(^|-)(alpha|beta)-", r"\1", name)


def of_short(name):
    """The symbol of a short name: DGlcpNS[6S]a is GlcN. None for one that there is none for."""
    if re.search(r"\[[^]]*\dH", name):  # another sugar, that lacks an oxygen
        return None
    parts = re.match(r"^[DL]([A-Z][a-z]{2})[pf](NAc|NS|N|A|)[ab]?$", re.sub(r"\[.*?\]", "", name))
    return parts and parts[1] + {"NS": "N"}.get(parts[2], parts[2])


names, symbols, shorts, sugars = {}, {}, {}, set()
with gzip.open(sys.argv[1], "rt", encoding="utf-8", errors="replace") as components:
    for line in components:
        if line.startswith("data_"):
            component, above = line[5:].strip(), ""
        if line.startswith("_chem_comp.type ") and "saccharide" in line.lower():
            sugars.add(component)
        if line.startswith("_chem_comp.name "):
            names[component] = line[16:].strip().strip('"')
        for what, found in [(SYMBOL, symbols), (SHORT, shorts)]:
            if what in line:
                # (the program, its version and, last, the name)
                found[component] = line.split(what)[1].lstrip("\"'").split(None, 2)[2].strip().strip('"')

plain = {}
for component, symbol in symbols.items():
    assert plain.setdefault(without(names[component]), symbol) == symbol, component
    assert of_short(shorts.get(component, "")) in (None, symbol), component
known = dict(symbols)
for component in sugars - set(symbols):
    by_name = plain.get(without(names.get(component, "")))
    by_short = of_short(shorts.get(component, ""))
    by_short = by_short if by_short in symbols.values() else None
    assert None in (by_name, by_short) or by_name == by_short, component
    if by_name or by_short:
        known[component] = by_name or by_short

grouped = collections.defaultdict(list)
for component, symbol in known.items():
    grouped[symbol].append(component)
print(len(symbols), "with a symbol,", len(known) - len(symbols), "more by their names", file=sys.stderr)
for symbol in sorted(grouped):
    print(symbol, *sorted(grouped[symbol]))
