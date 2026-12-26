"""Every element that applies element loads declares which ones (source scan).

An element load reaches its element only through ElementalLoad::applyLoad, which
first asks ElementalLoad::isTakenBy, the same question Domain::addElementalLoad
asks when the load is defined: for a load applied with one factor, the element's
canTakeLoad; for one applied with a vector of factors (FireLoadPattern), its
canTakeLoadFactors. An element's addLoad therefore only ever sees the load types
its list admits. This test reads the C++ sources and checks each addLoad and its
list stay together:

- every class that overrides Element::addLoad(ElementalLoad *, double) also
  defines canTakeLoad, and every class that overrides
  Element::addLoad(ElementalLoad *, const Vector &) defines canTakeLoadFactors
  (an addLoad without a list would never be called: its loads would be refused
  before reaching it);
- no class defines a list without the addLoad that applies what it admits.

It needs the source tree (../SRC next to this file) and is skipped without it.
"""

import pathlib
import re

import pytest

SRC = pathlib.Path(__file__).resolve().parent.parent / "SRC"

# the base class; the parallel subdomain (an Element that loads never target);
# ExternalElement, which is in no build file and hands every load to an external
# plug-in through a function pointer, so its list is the plug-in's, not this tree's
EXEMPT = {"Element", "Subdomain", "ExternalElement"}


def _list_inline(name):
    return re.compile(r"class\s+(\w+)[^{;]*\{(?:[^{}]|\{[^{}]*\})*?\b" + name
                      + r"\s*\(\s*int\s+\w*\s*\)\s*const\s*\{", re.S)


# each addLoad overload and the list beside it: (addLoad, list defined in a .cpp, list inline in a .h)
PAIRS = {
    "canTakeLoad": (
        re.compile(r"\b(\w+)::addLoad\s*\(\s*ElementalLoad\s*\*\s*\w*\s*,\s*double"),
        re.compile(r"\b(\w+)::canTakeLoad\s*\(\s*int\s+\w*\s*\)\s*const"),
        _list_inline("canTakeLoad")),
    "canTakeLoadFactors": (
        re.compile(r"\b(\w+)::addLoad\s*\(\s*ElementalLoad\s*\*\s*\w*\s*,\s*const\s+Vector\s*&"),
        re.compile(r"\b(\w+)::canTakeLoadFactors\s*\(\s*int\s+\w*\s*\)\s*const"),
        _list_inline("canTakeLoadFactors")),
}


def strip_comments(text):
    """C++ text with comments blanked out (strings and character literals kept).

    One pass over the characters, so that a '/*' inside a '//' comment or a
    string does not start a block comment (a regular expression gets this wrong
    and then hides real code)."""
    out, i, n = [], 0, len(text)
    while i < n:
        c, nxt = text[i], text[i + 1] if i + 1 < n else ""
        if c == "/" and nxt == "/":
            j = text.find("\n", i)
            i = n if j < 0 else j
        elif c == "/" and nxt == "*":
            j = text.find("*/", i + 2)
            i = n if j < 0 else j + 2
            out.append(" ")
        elif c in "\"'":
            j = i + 1
            while j < n and text[j] != c and text[j] != "\n":
                j += 2 if text[j] == "\\" else 1
            out.append(text[i:j + 1])
            i = j + 1
        else:
            out.append(c)
            i += 1
    return "".join(out)


@pytest.fixture(scope="module")
def sources():
    """The text of every source file with a word that the patterns look for."""
    texts = {".cpp": [], ".h": []}
    for suffix, files in texts.items():
        for path in SRC.rglob("*" + suffix):
            text = path.read_text(encoding="latin-1")
            if "addLoad" in text or "canTakeLoad" in text:
                files.append((path, strip_comments(text)))
    return texts


def scan(list_name, sources):
    addload_re, list_re, inline_re = PAIRS[list_name]
    addload, lists = {}, {}
    for path, text in sources[".cpp"]:
        for m in addload_re.finditer(text):
            addload.setdefault(m.group(1), str(path.relative_to(SRC)))
        for m in list_re.finditer(text):
            lists.setdefault(m.group(1), str(path.relative_to(SRC)))
    for path, text in sources[".h"]:
        for m in inline_re.finditer(text):
            lists.setdefault(m.group(1), str(path.relative_to(SRC)))
    return addload, lists


@pytest.mark.skipif(not SRC.is_dir(), reason="needs the source tree")
@pytest.mark.parametrize("list_name", sorted(PAIRS))
def test_every_addload_has_its_list(list_name, sources):
    addload, lists = scan(list_name, sources)
    missing = sorted(f"{c} ({p})" for c, p in addload.items()
                     if c not in lists and c not in EXEMPT)
    assert not missing, f"addLoad without {list_name}:\n  " + "\n  ".join(missing)


@pytest.mark.skipif(not SRC.is_dir(), reason="needs the source tree")
@pytest.mark.parametrize("list_name", sorted(PAIRS))
def test_every_list_has_its_addload(list_name, sources):
    addload, lists = scan(list_name, sources)
    orphan = sorted(f"{c} ({p})" for c, p in lists.items()
                    if c not in addload and c not in EXEMPT)
    assert not orphan, f"{list_name} without addLoad:\n  " + "\n  ".join(orphan)
