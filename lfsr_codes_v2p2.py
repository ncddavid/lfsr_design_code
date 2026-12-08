#!/usr/bin/env python3
"""
Generate N binary codes from an n-bit Galois LFSR, for any polynomial and seed.

The output taps (which flip-flops are XORed to form each code) are searched
automatically for the chosen polynomial, so that:
  - each code uses at most --max-xor XOR2 gates (default 1: one flip-flop,
    or the XOR of two), and
  - the codes are non-overlapping windows of the LFSR's m-sequence
    (start positions at least --min-gap bits apart around the cycle).

Galois convention (same as the hardware): for P(x) = x^n + ... + x^k + ... + 1,
  D0 = Q(n-1);  Dk = Q(k-1) XOR Q(n-1) for every middle term x^k;  else Dk = Q(k-1).
Bit t of every code comes from the LFSR state after t clock edges (bit 0 = seed).

Examples
  python3 lfsr_codes_v2.py                                   # asks for settings
  python3 lfsr_codes_v2.py --poly 16,14,13,11 --seed 0x0001  # original design
  python3 lfsr_codes_v2.py --poly 16,15,13,4 --seed 0xACE1 --out codes_b.txt
  python3 lfsr_codes_v2.py --find-polys 16                   # list valid polynomials

--poly accepts "16,14,13,11", "16 14 13 11 0" or "x^16+x^14+x^13+x^11+1".
Outputs: <out> (one line per code: "CODEk <bits>") and <out stem>_info.txt
(settings, taps and offsets). Standard Python 3 only.
"""

import argparse
import itertools
import os
import re
import sys

MAX_BITS = 16          # largest LFSR allowed (number of flip-flops)
DEFAULTS = dict(poly="16,14,13,11", seed="0x0001", nbits=2000, nchannels=16,
                out="lfsr_codes.txt")


# ----------------------------polynomial------------------------------------ 
def parse_poly(text):
    """Return (n, middle_terms) from '16,14,13,11' or 'x^16+x^14+x^13+x^11+1'."""
    # Collect the exponents, drop the constant term, then split into
    # n (highest power = number of flip-flops) and the middle terms (XOR positions).
    t = text.replace(" ", "").lower()
    if "x" in t:                                        # 'x^16+x^14+...+x+1' form
        exps = set()
        for term in filter(None, t.split("+")):
            if term == "1":
                exps.add(0)
            elif term == "x":
                exps.add(1)
            elif re.fullmatch(r"x\^\d+", term):
                exps.add(int(term[2:]))
            else:
                raise ValueError(f"cannot read term '{term}' in '{text}'")
    else:                                               # '16,14,13,11' form
        exps = {int(e) for e in re.findall(r"\d+", text)}
    exps.discard(0)
    if not exps:
        raise ValueError(f"cannot read polynomial '{text}'")
    n = max(exps)
    middle = sorted((e for e in exps if 0 < e < n), reverse=True)
    if not middle:
        raise ValueError("polynomial needs at least one middle term (one XOR)")
    if n > MAX_BITS:
        raise ValueError(f"degree above {MAX_BITS} is not allowed (max {MAX_BITS} flip-flops)")
    return n, middle


def poly_str(n, middle):
    # Inverse of parse_poly, for printing: (16, [14, 13, 11]) -> "x^16 + x^14 + x^13 + x^11 + 1"
    return "x^%d + %s + 1" % (n, " + ".join(f"x^{k}" for k in middle))


def make_step(n, middle):
    # Returns a function that clocks this LFSR once (same as lfsr_next in v1).
    full = (1 << n) - 1                      # n ones: keeps the state to n bits
    xmask = sum(1 << k for k in middle)      # a 1 at each feedback XOR position

    def step(s):
        msb = (s >> (n - 1)) & 1             # feedback bit Q(n-1)
        s = ((s << 1) & full) | msb          # shift up one stage, Q(n-1) -> Q0
        return s ^ xmask if msb else s       # XOR the feedback into the tapped stages
    return step


def period(n, middle, limit=None):
    # Count clock edges until the state returns to 1 (2^n - 1 if maximal-length).
    step = make_step(n, middle)
    limit = limit or (1 << n)
    s, p = step(1), 1
    while s != 1 and p <= limit:               # keep stepping until limit (65535 steps for maximal-length poly.)               
        s, p = step(s), p + 1
    return p


def find_polys(n, n_middle=3):
    """All maximal-length polynomials of degree n with n_middle middle terms."""
    # Try every choice of n_middle XOR positions; keep those with the full period.
    full = (1 << n) - 1
    found = []
    for middle in itertools.combinations(range(n - 1, 0, -1), n_middle):
        if period(n, list(middle), full) == full:
            found.append(list(middle))
    return found


# --------------------------------tap search-------------------------------- 
def search_taps(n, middle, seed, nbits, nchan, min_gap, balance, max_xor=1):
    """Choose nchan output taps (groups of flip-flops to XOR) whose codes are
    non-overlapping windows of the m-sequence, using as few XOR2 as possible.
    Depends on the spacing we want between each sequence."""
    # 1) Run one full period from state 1; reject non-maximal polynomials.
    
    step = make_step(n, middle)
    P = (1 << n) - 1
    states = [0] * P
    s = 1
    for t in range(P):
        states[t] = s
        s = step(s)
    if s != 1 or len(set(states)) != P:
        raise ValueError("polynomial is not maximal-length (period != 2^n - 1)")
    # 2) Reference sequence: the top flip-flop's output over one period.
    m = [(x >> (n - 1)) & 1 for x in states]           # reference m-sequence
    # every n-bit window occurs once per period -> window value gives position
    win = {}
    w = 0
    for i in range(P + n - 1):
        w = ((w << 1) | m[i % P]) & ((1 << n) - 1)
        if i >= n - 1:
            win[w] = i - n + 1
    pos_of_state = {x: t for t, x in enumerate(states)}
    p0 = pos_of_state[seed]                              # where the seed sits

    # 3) A candidate's position in m: look up its first n output bits in win.
    def offset(taps):
        w = 0
        for t in range(n):
            b = 0
            for i in taps:
                b ^= (states[t] >> i) & 1
            w = (w << 1) | b
        return win[w]

    # 4) All groups of 1 .. max_xor+1 flip-flops, cheapest first, then by position.
    cands = [list(c) for size in range(1, max_xor + 2)
             for c in itertools.combinations(range(n), size)]
    cands = sorted(((len(c), offset(c), c) for c in cands))
    if balance is not None:              # optional: drop codes far from 50% ones
        cands = [c for c in cands
                 if abs(sum(m[(p0 + c[1] + t) % P] for t in range(nbits)) - nbits / 2) <= balance]

    # 5a) Going for the cheapest candidates first (reproduces the original design's taps)
    chosen = []
    for w_, d, taps in cands:
        if all(min((d - e) % P, (e - d) % P) >= min_gap for _, e in chosen):
            chosen.append((taps, d))
        if len(chosen) == nchan:         # stop as soon as 16 chosen is reached
            break
    # 5b) If 5a falls short, exact search for the fewest XORs
    if len(chosen) < nchan:
        chosen = exact_select(cands, nchan, min_gap, P)
    if chosen is None or len(chosen) < nchan:
        raise ValueError(f"{nchan} channels don't fit with at most {max_xor} XOR(s) each "
                         f"(min gap {min_gap}); try --max-xor {max_xor + 1}, fewer channels, "
                         f"a smaller gap, a looser --balance or another polynomial")
    chosen.sort(key=lambda c: c[1])      # number the channels by position: CODE0, CODE1, ...
    return [c[0] for c in chosen], [c[1] for c in chosen], P


def exact_select(cands, nchan, min_gap, P):
    """Pick nchan candidates on the circle, pairwise >= min_gap apart, with the
    fewest XOR gates (dynamic programming over each possible first channel)."""
    # Candidates on a circle as (position, XOR cost, taps). For each possible first
    # channel, add channels one at a time going round, keeping the cheapest way to
    # reach each candidate; finally check the last one is min_gap before the first.
    # see slides for illustration
    
    pts = sorted(((d, len(t) - 1, t) for _, d, t in cands))
    C, INF, best = len(pts), float("inf"), None
    for s in range(C):
        ring = pts[s:] + pts[:s]
        r = [(d - ring[0][0]) % P for d, _, _ in ring]
        cost = [c for _, c, _ in ring]
        last, k = [], -1                     # last[i] = last index k with r[i]-r[k] >= gap
        for i in range(C):
            while k + 1 < C and r[i] - r[k + 1] >= min_gap:
                k += 1
            last.append(k)
        dp = [cost[0]] + [INF] * (C - 1)     # one channel placed: the start     # dp[i]: min cost, j channels, last one = i
        parents = []
        for _ in range(nchan - 1):           # place channels 2 .. nchan
            pm, pa, run, arg = [], [], INF, -1   # running cheapest dp and where it is
            for i in range(C):
                if dp[i] < run:
                    run, arg = dp[i], i
                pm.append(run)
                pa.append(arg)
            new, par = [INF] * C, [-1] * C
            for i in range(1, C):
                if last[i] >= 0 and pm[last[i]] < INF:
                    new[i], par[i] = cost[i] + pm[last[i]], pa[last[i]]
            dp = new
            parents.append(par)
        for i in range(C):                   # close the circle, trace back the best set
            if dp[i] < INF and P - r[i] >= min_gap and (best is None or dp[i] < best[0]):
                path, j = [i], i
                for par in reversed(parents):
                    j = par[j]
                    path.append(j)
                best = (dp[i], [(ring[p][2], ring[p][0]) for p in path])
    return best[1] if best else None


# --------------------------- generation--------------------------------------
def generate(n, middle, seed, nbits, taps_list):
    # Simulate the circuit from the seed: each cycle, read every code's taps from
    # the current state (one bit per code), then clock the LFSR once.
    step = make_step(n, middle)
    codes = [[] for _ in taps_list]
    s = seed
    for _ in range(nbits):
        for k, taps in enumerate(taps_list):
            b = 0
            for i in taps:
                b ^= (s >> i) & 1
            codes[k].append(b)
        s = step(s)
    return codes


# ---------------------------- main------------------------------------
def ask(prompt, default):
    # Prompt for a value; pressing Enter keeps the default.
    v = input(f"{prompt} [{default}]: ").strip()
    return v or str(default)


def main():
    # Read options (or prompts), search taps, generate the codes,
    # then write the codes file and the _info.txt summary.
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--poly", help="polynomial, e.g. 16,14,13,11 (default: original design)")
    ap.add_argument("--seed", help="starting state, hex or decimal, nonzero (default 0x0001)")
    ap.add_argument("--nbits", type=int, help="bits per code (default 2000)")
    ap.add_argument("--nchannels", type=int, help="number of codes (default 16)")
    ap.add_argument("--min-gap", type=int, help="min spacing between code windows "
                    "(default = nbits, i.e. no shared bits)")
    ap.add_argument("--balance", type=int, help="optional: only accept codes whose number "
                    "of ones is within this many of nbits/2")
    ap.add_argument("--max-xor", type=int, default=1, help="max XOR2 gates per code "
                    "in the tap network (default 1; 2 or 3 makes more polynomials usable)")
    ap.add_argument("--out", help="output file (default lfsr_codes.txt)")
    ap.add_argument("--find-polys", type=int, metavar="N",
                    help="list maximal-length polynomials of degree N with 3 XORs, then exit")
    a = ap.parse_args()

    if a.find_polys:
        if not 1 < a.find_polys <= MAX_BITS:
            sys.exit(f"Error: --find-polys must be between 2 and {MAX_BITS}")
        print(f"Maximal-length polynomials of degree {a.find_polys} with 3 XOR gates:")
        for mid in find_polys(a.find_polys):
            print("  --poly " + ",".join(map(str, [a.find_polys] + mid)) +
                  "    " + poly_str(a.find_polys, mid))
        return

    interactive = len(sys.argv) == 1
    if interactive:
        print("Press Enter to keep a default.")
        a.poly = ask("Polynomial (exponents, e.g. 16,14,13,11)", DEFAULTS["poly"])
        a.seed = ask("Seed (hex like 0x0001, or decimal)", DEFAULTS["seed"])
        a.nbits = int(ask("Bits per code", DEFAULTS["nbits"]))
        a.nchannels = int(ask("Number of codes", DEFAULTS["nchannels"]))
        a.out = ask("Output file", DEFAULTS["out"])
    poly = a.poly or DEFAULTS["poly"]
    nbits = a.nbits or DEFAULTS["nbits"]
    nchan = a.nchannels or DEFAULTS["nchannels"]
    out = a.out or DEFAULTS["out"]
    min_gap = a.min_gap if a.min_gap is not None else nbits

    try:
        n, middle = parse_poly(poly)
        seed = int(a.seed or DEFAULTS["seed"], 0)
        if not 0 < seed < (1 << n):
            raise ValueError(f"seed must be nonzero and fit in {n} bits")
        taps_list, offsets, P = search_taps(n, middle, seed, nbits, nchan, min_gap, a.balance,
                                             a.max_xor)
    except ValueError as e:
        sys.exit(f"Error: {e}")

    codes = generate(n, middle, seed, nbits, taps_list)
    n_xor_core = len(middle)
    n_xor_taps = sum(len(t) - 1 for t in taps_list)

    with open(out, "w") as f:
        for k, c in enumerate(codes):
            f.write(f"CODE{k} {''.join(map(str, c))}\n")

    lines = [
        f"Polynomial : {poly_str(n, middle)}   (--poly {','.join(map(str, [n] + middle))})",
        f"LFSR       : {n}-bit Galois, period {P}, feedback XORs at D{', D'.join(map(str, middle))}",
        f"Seed       : 0x{seed:0{(n + 3) // 4}X}",
        f"Codes      : {nchan} x {nbits} bits -> {out}",
        f"Hardware   : {n} DFF + {n_xor_core} XOR2 (LFSR) + {n_xor_taps} XOR2 (taps)",
        "",
        f"{'code':<8}{'taps':<14}{'offset':>8}",
    ]
    for k, (t, d) in enumerate(zip(taps_list, offsets)):
        lines.append(f"CODE{k:<4}{' ^ '.join(f'Q{i}' for i in t):<14}{d:>8}")
    info = os.path.splitext(out)[0] + "_info.txt"
    with open(info, "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\nWrote {out} and {info}")


if __name__ == "__main__":
    main()
