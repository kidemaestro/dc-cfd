"""Minimal readers for ASCII OpenFOAM files (read only)."""
import re
from pathlib import Path

import numpy as np


def _list_after(text, start):
    """Parse 'N\n(\n ... \n)' that begins at or after index start. Returns (array-text, end index, N)."""
    m = re.compile(r"(\d+)\s*\(").search(text, start)
    n = int(m.group(1))
    i0 = m.end()
    # find matching close paren of the list: the list ends with '\n)' at line start
    j = text.index("\n)", i0)
    return text[i0:j], j + 2, n


def read_points(path):
    t = Path(path).read_text()
    body, _, n = _list_after(t, t.index("FoamFile") + 10 + t[t.index("FoamFile"):].index("}"))
    a = np.array(body.replace("(", " ").replace(")", " ").split(), dtype=float).reshape(n, 3)
    return a


def read_faces(path):
    t = Path(path).read_text()
    hdr_end = t.index("}", t.index("FoamFile")) + 1
    body, _, n = _list_after(t, hdr_end)
    toks = re.findall(r"(\d+)\(([^)]*)\)", body)
    assert len(toks) == n
    assert all(k == "4" for k, _ in toks), "only quads expected"
    return np.array(" ".join(v for _, v in toks).split(), dtype=np.int64).reshape(n, 4)


def read_labels(path):
    t = Path(path).read_text()
    hdr_end = t.index("}", t.index("FoamFile")) + 1
    body, _, n = _list_after(t, hdr_end)
    a = np.array(body.split(), dtype=np.int64)
    assert len(a) == n
    return a


def read_boundary(path):
    t = Path(path).read_text()
    out = {}
    for m in re.finditer(r"\n\s*(\w+)\s*\n\s*\{([^}]*)\}", t):
        name, body = m.group(1), m.group(2)
        nf = re.search(r"nFaces\s+(\d+)", body)
        sf = re.search(r"startFace\s+(\d+)", body)
        if nf and sf:
            out[name] = (int(sf.group(1)), int(nf.group(1)))
    return out


def read_field(path, patches=()):
    """Internal field (scalar or vector) and, for the named patches, their 'value' lists (or uniform)."""
    t = Path(path).read_text()
    i = t.index("internalField")
    vec = "List<vector>" in t[i:i + 80] or "uniform (" in t[i:i + 80]
    if "nonuniform" in t[i:i + 60]:
        body, end, n = _list_after(t, i)
        if vec:
            a = np.array(body.replace("(", " ").replace(")", " ").split(), dtype=float).reshape(n, 3)
        else:
            a = np.array(body.split(), dtype=float)
    else:
        raise ValueError("uniform internal field not handled")
    res = {"internal": a}
    for p in patches:
        k = re.search(r"\n\s*" + p + r"\s*\n\s*\{", t[end:])
        if not k:
            continue
        s = end + k.end()
        blk_end = t.index("\n    }", s)
        blk = t[s:blk_end]
        v = re.search(r"value\s+nonuniform", blk)
        if v:
            body, _, n = _list_after(t, s + v.end())
            if vec:
                res[p] = np.array(body.replace("(", " ").replace(")", " ").split(), dtype=float).reshape(n, 3)
            else:
                res[p] = np.array(body.split(), dtype=float)
        else:
            u = re.search(r"value\s+uniform\s+([^;]+);", blk)
            if u:
                res[p] = np.array(u.group(1).replace("(", " ").replace(")", " ").split(), dtype=float)
    return res
