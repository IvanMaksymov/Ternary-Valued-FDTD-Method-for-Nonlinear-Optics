#!/usr/bin/env python3
"""
gowin_census.py -- one table row of Gowin cell counts from a yosys JSON
netlist, for `make fixed-compare`.

Counts cell INSTANCES (modules -> cells -> type), never library
declarations, for the reason given at the top of dsp_census.py.

    usage:  python3 golden/gowin_census.py <netlist.json> <label>
            python3 golden/gowin_census.py --header
"""

import collections
import json
import re
import sys

COLS = [
    ("LUT",   re.compile(r'^LUT[1-4]$')),
    ("ALU",   re.compile(r'^ALU$')),                 # carry chain, not a DSP
    ("FF",    re.compile(r'^DFF')),
    ("MUX",   re.compile(r'^MUX2')),
    ("BSRAM", re.compile(r'^(SDPB|SDPX9B|DPB|DPX9B|SP|SPX9|pROM|pROMX9)$')),
    ("MULT",  re.compile(r'^(MULT9X9|MULT18X18|MULT36X36|MULTALU|MULTADDALU)')),
    ("DSP*",  re.compile(r'^(ALU54D|PADD|MAC)')),
    ("$mul",  re.compile(r'^(mul|macc)$')),           # unmapped multiplier
]
FMT = "{:<44s}" + "{:>7s}" * len(COLS)


def main():
    if sys.argv[1:] == ["--header"]:
        print(FMT.format("configuration", *[c for c, _ in COLS]))
        return 0
    path, label = sys.argv[1], sys.argv[2]
    net = json.load(open(path))
    counts = collections.Counter()
    for mod in net.get("modules", {}).values():
        for cell in (mod.get("cells") or {}).values():
            counts[cell.get("type", "?").lstrip("$\\")] += 1
    row = []
    for _, rx in COLS:
        row.append(str(sum(n for t, n in counts.items() if rx.search(t))))
    print(FMT.format(label, *row))
    return 0


if __name__ == "__main__":
    sys.exit(main())
