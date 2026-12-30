#!/usr/bin/env python3
# =====================================================================
# fsm_check.py -- cycle-accurate replay of fdtd1d_core.v's state
# machine, including the two-cycle BRAM read latency, compared against
# the C reference record.
#
# WHY THIS EXISTS AS A SEPARATE LAYER.  The memories have a registered
# address and a registered output, so data for an address set in cycle n
# is valid in cycle n+2, and every sweep in the RTL is written out state
# by state around that fact.  An off-by-one there reads a STALE
# NEIGHBOUR -- and the solver still produces a perfectly plausible
# travelling wave, at a slightly wrong speed, with a spectrum that looks
# entirely reasonable.  It is the single most likely thing to be wrong
# and the single least likely to look wrong.
#
# This file deliberately duplicates the FSM rather than importing
# anything: the point is an independent reading of the same state chart.
# It also reports the CYCLE COUNT PER STEP, which is where the link
# budget in the README comes from -- counted, not estimated.
#
#   usage:  python3 golden/fsm_check.py [build_dir] [nsteps]
#   default build_dir = build/sim
# =====================================================================

import re
import sys


def read_params(path):
    """Parse the `define lines of a generated params.vh."""
    par = {}
    txt = open(path).read()
    # the MUR_* defines are function-like, so the name is followed by
    # "(d)" rather than whitespace; both forms are accepted here
    for m in re.finditer(r'^`define\s+FDTD_(\w+)(?:\(d\))?\s+(.+?)\s*$',
                         txt, re.M):
        k, v = m.group(1), m.group(2).strip()
        if k.endswith('PATH'):
            par[k] = v.strip('"')
        elif re.fullmatch(r'-?\d+', v):
            par[k] = int(v)
        else:
            par[k] = v                       # the MUR_* macro bodies
    return par


def csd_terms(macro):
    """Pull (sign, shift) pairs out of a `FDTD_MUR_x macro body."""
    return [(1 if sg == '+' else -1, int(sh))
            for sg, sh in re.findall(r'([+-])\s*`SRS\(d,(\d+)\)', macro)]


def srs(v, n):
    """Symmetric rounded shift right -- the `SRS macro / srs() in C."""
    if n <= 0:
        return v << (-n)
    h = 1 << (n - 1)
    return (v + h) >> n if v >= 0 else -(((-v) + h) >> n)


def read_hex(path):
    out = []
    for line in open(path):
        line = line.strip()
        if line:
            out.append(int(line, 16))
    return out


class Mem:
    """A BRAM: registered address, registered output, 2-cycle latency.

    The Verilog is
        always @(posedge clk) q <= mem[ra];
    with ra itself a register.  So at each edge, q takes mem[ra_before],
    and ra takes its new value.  Data for an address presented in cycle
    n is therefore readable in cycle n+2, which is what tick() models.
    """

    def __init__(self, n, init=None):
        self.m = list(init) if init is not None else [0] * n
        self.ra = 0            # current address register
        self.ra_next = 0       # value scheduled by this cycle's state
        self.q = 0             # current output register

    def set_addr(self, a):
        self.ra_next = a

    def tick(self):
        self.q = self.m[self.ra]
        self.ra = self.ra_next


def main():
    bdir = sys.argv[1] if len(sys.argv) > 1 else 'build/sim'
    par = read_params(f'{bdir}/params.vh')

    NX, XI = par['NX'], par['XI']
    M_LOG, MC_LOG, W = par['M_LOG'], par['MC_LOG'], par['W']
    NL_BITS = par['NL_BITS']
    LUT_LOG, PRESCALE_LOG, SPP_LOG = (par['LUT_LOG'], par['PRESCALE_LOG'],
                                      par['SPP_LOG'])
    ENV0 = par['ENV_SHIFT0']
    SRC_X, PROBE_D = par['SRC_X'], par['PROBE_D']
    M, NL_N = 1 << M_LOG, 1 << NL_BITS

    murL = csd_terms(par['MUR_L'])
    murR = csd_terms(par['MUR_R'])

    lut = read_hex(par['LUT_PATH'])
    rom = read_hex(par['ROM_PATH'])
    lut = [v - 0x10000 if v >= 0x8000 else v for v in lut]   # int16

    nsteps = int(sys.argv[2]) if len(sys.argv) > 2 else par['NSTEP']

    # ---------------- the encoder, as in tern_encode.v ----------------
    nsat = nwind = 0

    def enc(x, e1, e2):
        nonlocal nsat, nwind
        # symmetric rounded halving, matching srs(.,1) in the C model
        # and the fb network in tern_encode.v
        _n = (3 * e1) - e2
        v = x + (((_n + 1) >> 1) if _n >= 0 else -(((-_n) + 1) >> 1))
        s = (v + M // 2) >> M_LOG if v >= 0 else -((-v + M // 2) >> M_LOG)
        if s > 1:
            s, nsat = 1, nsat + 1
        if s < -1:
            s, nsat = -1, nsat + 1
        e1n = v - s * M
        if e1n > 2 * M:
            e1n, nwind = 2 * M, nwind + 1
        if e1n < -2 * M:
            e1n, nwind = -2 * M, nwind + 1
        return s, e1n, e1

    def rom_addr(i, a):
        mag = -a if a < 0 else a
        sh = mag >> (M_LOG - NL_BITS)
        return ((1 if i >= XI else 0) << NL_BITS) | min(sh, NL_N - 1)

    def cmul(c, d):
        return {-2: -(c << 1), -1: -c, 0: 0, 1: c, 2: (c << 1)}[d]

    # ---------------- memories ----------------
    sE = Mem(NX); sH = Mem(NX)
    aE = Mem(NX); aH = Mem(NX)
    e1E = Mem(NX); e2E = Mem(NX); e1H = Mem(NX); e2H = Mem(NX)
    romM = Mem(len(rom), rom)
    lutM = Mem(len(lut), lut)
    mems = [sE, sH, aE, aH, e1E, e2E, e1H, e2H, romM, lutM]

    # ---------------- state ----------------
    st = 'SRCA'
    x = 0
    nstep = 0
    env = ENV0
    src_val = 0
    side = 0
    r = {}                      # pipeline registers
    wr = []                     # writes scheduled for the end of the cycle

    ref = open(f'{bdir}/golden_dump.txt')
    nbad_sym = nbad_st = nchk = nnz = 0
    first_bad = None
    cyc = 0
    cyc_at_step_start = 0
    step_cycles = []

    while nchk < nsteps:
        cyc += 1
        wr.clear()

        if st == 'SRCA':
            lutM.set_addr((nstep >> PRESCALE_LOG) & ((1 << LUT_LOG) - 1))
            st = 'SRCB'
        elif st == 'SRCB':
            st = 'SRCC'
        elif st == 'SRCC':
            src_val = srs(lutM.q, env)
            if nstep != 0 and (nstep & ((1 << SPP_LOG) - 1)) == 0 and env > 0:
                env -= 1
            x, st = 0, 'HA'

        # ---------------- H sweep, i = 0 .. NX-2 ----------------
        elif st == 'HA':
            sE.set_addr(x); aH.set_addr(x)
            e1H.set_addr(x); e2H.set_addr(x)
            st = 'HB'
        elif st == 'HB':
            sE.set_addr(x + 1); st = 'HC'
        elif st == 'HC':
            r['se_cur'] = sE.q
            r['ah'] = aH.q; r['e1h'] = e1H.q; r['e2h'] = e2H.q
            st = 'HD'
        elif st == 'HD':
            r['se_nxt'] = sE.q; st = 'HE'
        elif st == 'HE':
            r['axh'] = r['ah'] + ((r['se_nxt'] - r['se_cur']) << MC_LOG)
            st = 'HW'
        elif st == 'HW':
            s, e1n, e2n = enc(r['axh'], r['e1h'], r['e2h'])
            wr.append((sH, x, s)); wr.append((aH, x, r['axh']))
            wr.append((e1H, x, e1n)); wr.append((e2H, x, e2n))
            st = 'HN'
        elif st == 'HN':
            st = 'PA' if x == NX - 2 else 'HA'
            if x != NX - 2:
                x += 1

        # ---- capture the boundary history before the E sweep ----
        elif st == 'PA':
            aE.set_addr(0); st = 'PB'
        elif st == 'PB':
            aE.set_addr(1); st = 'PC'
        elif st == 'PC':
            aE.set_addr(NX - 1); r['aE0_prev'] = aE.q; st = 'PD'
        elif st == 'PD':
            aE.set_addr(NX - 2); r['aE1_prev'] = aE.q; st = 'PE'
        elif st == 'PE':
            r['aEn_prev'] = aE.q; st = 'PF'
        elif st == 'PF':
            r['aEn1_prev'] = aE.q; x, st = 1, 'EA'

        # ---------------- E sweep, i = 1 .. NX-2 ----------------
        elif st == 'EA':
            sH.set_addr(x); aE.set_addr(x)
            e1E.set_addr(x); e2E.set_addr(x)
            st = 'EB'
        elif st == 'EB':
            sH.set_addr(x - 1); st = 'EC'
        elif st == 'EC':
            r['sh_cur'] = sH.q
            r['ae'] = aE.q; r['e1e'] = e1E.q; r['e2e'] = e2E.q
            romM.set_addr(rom_addr(x, aE.q))
            st = 'ED'
        elif st == 'ED':
            r['sh_prv'] = sH.q; st = 'EE'
        elif st == 'EE':
            r['axe'] = (r['ae'] + cmul(romM.q, r['sh_cur'] - r['sh_prv'])
                        + (src_val if x == SRC_X else 0))
            st = 'EW'
        elif st == 'EW':
            s, e1n, e2n = enc(r['axe'], r['e1e'], r['e2e'])
            wr.append((sE, x, s)); wr.append((aE, x, r['axe']))
            wr.append((e1E, x, e1n)); wr.append((e2E, x, e2n))
            if x == 1:
                r['aE1_new'] = r['axe']
            if x == NX - 2:
                r['aEn1_new'] = r['axe']
            if x == PROBE_D:
                r['probe_sym'], r['probe_state'] = s, r['axe']
            st = 'EN'
        elif st == 'EN':
            if x == NX - 2:
                side, st = 0, 'BA'
            else:
                x += 1; st = 'EA'

        # ---------------- the two Mur walls ----------------
        elif st == 'BA':
            a = (NX - 1) if side else 0
            e1E.set_addr(a); e2E.set_addr(a); st = 'BB'
        elif st == 'BB':
            st = 'BC'
        elif st == 'BC':
            r['e1e'] = e1E.q; r['e2e'] = e2E.q; st = 'BD'
        elif st == 'BD':
            if side:
                d = r['aEn1_new'] - r['aEn_prev']
                base, terms = r['aEn1_prev'], murR
            else:
                d = r['aE1_new'] - r['aE0_prev']
                base, terms = r['aE1_prev'], murL
            r['axe'] = base + sum(sg * srs(d, sh) for sg, sh in terms)
            st = 'BW'
        elif st == 'BW':
            a = (NX - 1) if side else 0
            s, e1n, e2n = enc(r['axe'], r['e1e'], r['e2e'])
            wr.append((sE, a, s)); wr.append((aE, a, r['axe']))
            wr.append((e1E, a, e1n)); wr.append((e2E, a, e2n))
            if a == PROBE_D:
                r['probe_sym'], r['probe_state'] = s, r['axe']
            if side:
                st = 'EMIT'
            else:
                side, st = 1, 'BA'

        # ---------------- end of step ----------------
        elif st == 'EMIT':
            line = ref.readline().split()
            if len(line) != 6:
                print(f'reference record ended after {nchk} steps')
                break
            g_step, g_src, g_se, g_ae = (int(line[0]), int(line[1]),
                                         int(line[2]), int(line[3]))
            if g_step != nstep:
                print(f'FAIL: reference step {g_step} but replaying {nstep}')
                return 1
            if g_src != src_val:
                print(f'step {nstep}: SOURCE rtl {src_val} ref {g_src}')
                nbad_st += 1
            if r.get('probe_sym') != g_se:
                nbad_sym += 1
                if first_bad is None:
                    first_bad = nstep
                if nbad_sym <= 10:
                    print(f'step {nstep}: symbol replay '
                          f"{r.get('probe_sym')} ref {g_se}")
            if r.get('probe_state') != g_ae:
                nbad_st += 1
                if first_bad is None:
                    first_bad = nstep
                if nbad_st <= 10:
                    print(f'step {nstep}: state  replay '
                          f"{r.get('probe_state')} ref {g_ae} "
                          f"diff {r.get('probe_state', 0) - g_ae}")
            if g_ae != 0:
                nnz += 1
            nstep += 1
            nchk += 1
            step_cycles.append(cyc - cyc_at_step_start)
            cyc_at_step_start = cyc
            st = 'SRCA'          # the host ack is immediate in this replay

        # commit the scheduled writes, then clock every memory
        for mem, a, v in wr:
            mem.m[a] = v
        for mem in mems:
            mem.tick()

    bits = max((abs(v).bit_length() for v in aE.m), default=0) + 1
    print('-' * 58)
    print(f'steps compared        {nchk}')
    print(f'non-zero reference    {nnz}')
    print(f'symbol mismatches     {nbad_sym}')
    print(f'state  mismatches     {nbad_st}')
    print(f'encoder saturations   {nsat}')
    print(f'anti-windup events    {nwind}')
    if step_cycles:
        body = step_cycles[1:] or step_cycles
        print(f'cycles per step       {min(body)} .. {max(body)}'
              f'  ({sum(body)/len(body):.1f} mean)')
        print(f'  -> {max(body)/27.0:.0f} us per step at 27 MHz;'
              f' a 6-byte frame at 115200 baud is 521 us,'
              f' so the LINK is the bottleneck')
    print(f'final |aE| needs      {bits} bits signed')
    print('-' * 58)
    if nnz < nchk // 4:
        print(f'FAIL: only {nnz} of {nchk} reference samples are non-zero;'
              ' the wave never reached the probe, so this compares zeros'
              ' against zeros and proves nothing.')
        return 1
    if nbad_sym == 0 and nbad_st == 0:
        print(f'PASS: the FSM replay is bit-exact against the C reference'
              f' over {nchk} steps')
        return 0
    print(f'FAIL: first mismatch at step {first_bad}')
    return 1


if __name__ == '__main__':
    sys.exit(main())
