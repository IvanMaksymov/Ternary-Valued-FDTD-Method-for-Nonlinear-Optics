#!/usr/bin/env python3
"""
dsp_census.py -- count the CELL INSTANCES in a yosys JSON netlist and
fail if any of them is a DSP primitive.

WHY THIS IS NOT A grep.  A yosys JSON netlist contains two different
things: the modules of the design, and BLACKBOX DECLARATIONS for every
primitive in the target cell library.  `grep -c MULT9X9 ...` matches the
library declaration whether or not a single multiplier was instantiated,
so it reports a constant non-zero count on a design that contains no
multipliers at all.  That is exactly what it did here: four matches, for
the four library declarations of MULT9X9, MULT18X18, MULT36X36 and
ALU54D, on a netlist whose DSP instance count is zero.

A check that cannot distinguish "the claim is false" from "the claim is
true" is worse than no check, because it gets believed.  This one walks
modules -> cells -> type, which counts instances and nothing else.

Note that plain `ALU` is NOT a DSP: on Gowin it is the ordinary carry
chain, and this design uses a great many of them.  Only ALU54D is the
DSP accumulator.  A census that flagged `ALU` would fail every build.

    usage:  python3 golden/dsp_census.py build/top_fdtd1d_hw.json
"""

import collections
import json
import re
import sys

# Gowin DSP primitives.  Matched on the whole type name, after yosys's
# leading '$' or '\\' is stripped.
DSP = re.compile(r'(MULT|MAC|PADD|^DSP|^ALU54D$)')

# Generic yosys cells that should all have been mapped away by synth_gowin.
# A surviving $mul is a multiplier that simply has not been technology
# mapped yet, which is the same claim failing one stage earlier.
GENERIC_MUL = re.compile(r'^\$(mul|div|mod|macc)$')


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "build/top_fdtd1d_hw.json"
    with open(path) as f:
        net = json.load(f)

    counts = collections.Counter()
    for mname, mod in net.get("modules", {}).items():
        # A blackbox has no cells of its own; this loop therefore never
        # sees a library declaration, which is the whole point.
        for cname, cell in (mod.get("cells") or {}).items():
            counts[cell.get("type", "?").lstrip("$\\")] += 1

    if not counts:
        print("   no cells in the netlist -- synthesis produced nothing")
        return 1

    dsp = {t: n for t, n in counts.items() if DSP.search(t)}
    gen = {t: n for t, n in counts.items()
           if GENERIC_MUL.match("$" + t) or GENERIC_MUL.match(t)}

    total = sum(counts.values())
    print(f"   {total} cell instances, {len(counts)} distinct types")
    for t, n in counts.most_common(8):
        print(f"      {n:6d}  {t}")

    bad = {**dsp, **gen}
    if bad:
        print("   DSP / multiplier instances found:")
        for t, n in sorted(bad.items()):
            print(f"      {n:6d}  {t}")
        print("   FAIL: the design is not multiplier-free")
        return 1

    print("   0 DSP primitives, 0 generic multipliers: PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
