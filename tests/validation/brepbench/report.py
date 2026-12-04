"""report.py <repo copy> <board.json> <out dir> <list.tsv>: our brep-bench grades beside OCCT's and SMLib's from the board.

Reads <repo copy>/results/laika_cpp.json (harness/run.py's whole-suite run), laika_cpp_asis.json beside it (the same run
with BB_AS_IS=1: results bop marks with Report::failure written instead of refused), the runner's --list (what it builds), the cases' headers for their expected
values and tags (through the copy's harness/suite.py, run with -I from outside it), and board.json's codes per kernel.
Writes results.tsv (one row per case) and results.md (counts and the wrong/crashed list)."""
import collections
import json
import os
import sys

repo, board_path, out, listing = sys.argv[1:5]
sys.path.insert(0, os.path.join(repo, "harness"))
from suite import cases  # noqa: E402

def run(name):
    return {c["case"]: c for c in json.load(open(os.path.join(repo, "results", name)))["cases"]}


ours, asis = run("laika_cpp.json"), run("laika_cpp_asis.json")
built = [w[0] for w in (l.rstrip("\n").split("\t") for l in open(listing)) if w[1] == "built"]
board = json.load(open(board_path))
names = {v: k for k, v in board["outcomes"].items()}
ids = [c[0] for c in board["cases"]]


def board_kernel(name):
    r = board["results"][name]
    return {cid: (names.get(code, "missing"), r["own"][i] if r.get("own") else None, r["seconds"][i])
            for i, (cid, code) in enumerate(zip(ids, r["codes"]))}


occt, smlib = board_kernel("occt"), board_kernel("smlib")
spec = {c["id"]: c for c in cases()}
ORDER = ["pass", "built", "refused", "wrong", "crashed", "timeout", "missing"]


def tally(sel, src):
    t = collections.Counter(src(cid) for cid in sel)
    return " / ".join(f"{t[o]}" for o in ORDER)


rows = []
for cid in sorted(spec):
    o = ours.get(cid, {})
    e = spec[cid]["expect"] or {}
    rows.append({
        "case": cid,
        "boolean": "boolean" in spec[cid]["tags"],
        "ours": o.get("outcome", "missing"),
        "as_is": asis.get(cid, {}).get("outcome", "missing"),
        "occt": occt.get(cid, ("missing",))[0],
        "smlib": smlib.get(cid, ("missing",))[0],
        "our_s": o.get("own_seconds") if o.get("own_seconds") is not None else o.get("seconds"),
        "occt_s": occt.get(cid, (None, None))[1],
        "vol": o.get("volume"), "vol_exp": e.get("volume", {}).get("value"),
        "area": o.get("area"), "area_exp": e.get("area", {}).get("value"),
        "why": (o.get("why") or "").replace("\t", " ").replace("\n", " "),
    })

os.makedirs(out, exist_ok=True)
with open(os.path.join(out, "results.tsv"), "w") as f:
    cols = ["case", "boolean", "ours", "as_is", "occt", "smlib", "our_s", "occt_s", "vol", "vol_exp", "area", "area_exp", "why"]
    f.write("\t".join(cols) + "\n")
    for r in rows:
        f.write("\t".join("" if r[c] is None else (f"{r[c]:.9g}" if isinstance(r[c], float) else str(r[c])) for c in cols) + "\n")

LATER = ("offset", "shell", "thicken", "draft", "chamfer", "nurbs")
FIRST = ("geometry/horn-torus", "geometry/torus-nearly-horn")
sets = {
    "all cases": [r["case"] for r in rows],
    "boolean-tagged": [r["case"] for r in rows if r["boolean"]],
    "boolean/ category": [r["case"] for r in rows if r["case"].startswith("boolean/")],
    "cases built": built,
    "cases built, the first runner's": [c for c in built if c in FIRST or c.split("/")[0] not in LATER + ("geometry",)],
}
by = {r["case"]: r for r in rows}
md = ["# laika_cpp on brep-bench", "",
      "Counts are " + " / ".join(ORDER) + ". OCCT and SMLib from the board (board.json); ours from harness/run.py:",
      "laika_cpp refuses a result bop marks with Report::failure, as-is writes it as the answer.", "",
      "| cases | n | laika_cpp | laika_cpp as-is | OCCT | SMLib |", "|---|---|---|---|---|---|"]
for label, sel in sets.items():
    md.append(f"| {label} | {len(sel)} | {tally(sel, lambda c: by[c]['ours'])} | {tally(sel, lambda c: by[c]['as_is'])} | {tally(sel, lambda c: by[c]['occt'])} "
              f"| {tally(sel, lambda c: by[c]['smlib'])} |")
md += ["", "## Wrong and crashed", "",
       "| case | ours | as-is | OCCT | SMLib | volume (ours / expected) | area (ours / expected) | why | our s | OCCT s |",
       "|---|---|---|---|---|---|---|---|---|---|"]
fmt = lambda x: "" if x is None else f"{x:.6g}"  # noqa: E731
for r in rows:
    if {r["ours"], r["as_is"]} & {"wrong", "crashed", "timeout"}:
        md.append(f"| {r['case']} | {r['ours']} | {r['as_is']} | {r['occt']} | {r['smlib']} | {fmt(r['vol'])} / {fmt(r['vol_exp'])} | "
                  f"{fmt(r['area'])} / {fmt(r['area_exp'])} | {r['why'][:90]} | {fmt(r['our_s'])} | {fmt(r['occt_s'])} |")
md += ["", "## Cases built", "", "| case | ours | as-is | OCCT | SMLib | our s | OCCT s | why |", "|---|---|---|---|---|---|---|---|"]
for c in built:
    r = by[c]
    md.append(f"| {c} | {r['ours']} | {r['as_is']} | {r['occt']} | {r['smlib']} | {fmt(r['our_s'])} | {fmt(r['occt_s'])} | {r['why'][:90]} |")
with open(os.path.join(out, "results.md"), "w") as f:
    f.write("\n".join(md) + "\n")
print("\n".join(md[:11]))
