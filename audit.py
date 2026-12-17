"""Audit both W3 selection rules and optionally look up identifiers. Python 3.9+."""
import csv
import hashlib
import re
import sys
from pathlib import Path
from collections import Counter

def rows(path):
    with path.open(encoding="utf-8",newline="") as stream:
        yield from csv.DictReader(stream)

def check(root, queries):
    gaia, wise, matches = set(), set(), set()
    counts = Counter()
    histogram = Counter()
    for part in rows(root / "index.csv"):
        name = part["file"]
        assert re.fullmatch(r"data/[0-9]{2}\.csv", name)
        file = root / name
        assert hashlib.sha256(file.read_bytes()).hexdigest() == part["sha256"]
        ids = []
        for r in rows(file):
            g, w, shell = r["gaia_dr3"], r["allwise"], r["shell"]
            assert g.isdigit() and int(g)//10**17 == int(file.stem)
            assert re.fullmatch(r"J\d{6}\.\d{2}[+-]\d{6}\.\d",w)
            assert g not in gaia and w not in wise and shell in ("near","outer")
            ids.append(int(g))
            gaia.add(g)
            wise.add(w)
            counts[shell] += 1
            for key, floor, cut in (("primary",.09,4),("local",.08,3.5)):
                d,s,h = (float(r[key+"_"+k]) for k in ("delta","scale","half_color"))
                assert 0 < s < 10 and 0 <= h < 20 and abs(d) < 20
                assert abs(d) < max(floor,cut*s,.04+h), (g,key)
                if key == "primary":
                    histogram[min(8,int(abs(d)/s*2))] += 1
            found = queries.intersection((g,w))
            if found:
                print(r)
                matches.update(found)
        assert ids==sorted(ids) and len(ids)==int(part["rows"])
        assert [ids[0],ids[-1]] == [int(part[k]) for k in ("min_gaia_dr3","max_gaia_dr3")]
    for r in rows(root / "counts.csv"):
        assert counts[r["shell"]] == int(r["listed"])
        assert int(r["screened"]) == sum(int(v) for k,v in r.items() if k not in ("shell","screened"))
    assert counts=={"near":141826,"outer":176599}
    print("Verified",len(gaia),"unique negative-screen rows.")
    print("Absolute primary z in 0.5 bins from zero, final bin >=4:", [histogram[i] for i in range(9)])
    for q in sorted(queries-matches):
        print(q, "is not listed. No inference about unlisted objects is possible.")

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so validation is enabled")
    check(Path(__file__).resolve().parent, set(sys.argv[1:]))
