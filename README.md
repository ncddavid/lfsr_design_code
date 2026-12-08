# LFSR code generator: 16 × 2000-bit binary codes

Generates binary {0,1} gating codes for coded SPAD LiDAR design from a single
Galois LFSR, for any LFSR polynomial (feedback XOR placement) and starting seed.
By default it produces 16 distinct codes of 2,000 bits each. Use it to try
different LFSR setups and to create the expected codes. (for comparison with a
SPICE/Cadence simulation of the circuit).

## Hardware being modelled

**LFSR core:** an n-bit Galois LFSR (n ≤ 16) with feedback polynomial
P(x) = xⁿ + … + xᵏ + … + 1. Each middle term xᵏ is one XOR2 gate in front of
flip-flop k:

```
D0 = Q(n-1)
Dk = Q(k-1) XOR Q(n-1)   for every middle term x^k
Dk = Q(k-1)              otherwise
```

The default is the 16-bit P(x) = x¹⁶ + x¹⁴ + x¹³ + x¹¹ + 1 (period 65,535), with
feedback XORs in front of FF14, FF13 and FF11, and seed `Q[15:0] = 0x0001`.

**Output tap network:** each code is one flip-flop output, or the XOR of two
(one XOR2 gate). With the default polynomial the taps are:

| Code | Taps | Code | Taps |
|---|---|---|---|
| CODE0 | Q15 | CODE8 | Q5 ⊕ Q10 |
| CODE1 | Q1 ⊕ Q10 | CODE9 | Q2 ⊕ Q10 |
| CODE2 | Q5 ⊕ Q13 | CODE10 | Q4 ⊕ Q13 |
| CODE3 | Q13 | CODE11 | Q1 ⊕ Q13 |
| CODE4 | Q4 ⊕ Q12 | CODE12 | Q7 ⊕ Q12 |
| CODE5 | Q6 ⊕ Q10 | CODE13 | Q11 ⊕ Q13 |
| CODE6 | Q2 ⊕ Q13 | CODE14 | Q13 ⊕ Q14 |
| CODE7 | Q12 | CODE15 | Q9 ⊕ Q13 |

Hardware for the default design: 16 DFF + 3 XOR2 (LFSR) + 13 XOR2 (taps).

## How it works

1. **Check the polynomial.** The LFSR is run through one full period. Only
   maximal-length polynomials (period 2ⁿ − 1) are accepted; others repeat too soon.
2. **Find the taps.** Every flip-flop output, and every XOR of two outputs,
   produces the same m-sequence shifted to a different start position. The script
   finds each candidate's position, then picks the cheapest set of 16 whose
   2,000-bit windows don't overlap (start positions at least 2,000 bits apart
   around the cycle), so no two codes share bits.
3. **Generate the codes.** Starting from the seed, each clock cycle reads every
   code's taps from the current LFSR state (one bit per code), then clocks the
   LFSR once. After 2,000 cycles each code has 2,000 bits.

A different polynomial gives a completely different sequence, so the taps are
searched again for each one. A different seed starts all codes at a different
point of the same sequence: the bits change, but the codes stay non-overlapping.

## Usage

```
python3 lfsr_codes.py                                    # asks for settings
python3 lfsr_codes.py --poly 16,14,13,11 --seed 0x0001   # default design
python3 lfsr_codes.py --poly 16,15,13,4 --seed 0xACE1 --out codes_b.txt
python3 lfsr_codes.py --find-polys 16                    # list valid 16-bit polynomials
```

Run with no options, it prompts for each setting; press Enter to keep the default.
Standard Python 3 (3.6 or newer) only; no packages needed.

| Option | Meaning (default) |
|---|---|
| `--poly` | Polynomial, as `16,14,13,11` or `x^16+x^14+x^13+x^11+1` (`16,14,13,11`) |
| `--seed` | Starting state, hex or decimal, nonzero (`0x0001`) |
| `--nbits` | Bits per code (2000) |
| `--nchannels` | Number of codes (16) |
| `--min-gap` | Minimum spacing between code windows (= `--nbits`, no shared bits) |
| `--max-xor` | Max XOR2 gates per code in the tap network (1) |
| `--balance` | Only accept codes whose number of ones is within this many of half (off) |
| `--out` | Output file (`lfsr_codes.txt`) |
| `--find-polys N` | List maximal-length polynomials of degree N with 3 feedback XORs |

There are 52 maximal-length 16-bit polynomials with 3 feedback XORs. For 36 of
them, 16 non-overlapping codes fit with one XOR2 per code; for the rest the script
says so, and `--max-xor 2` makes them work.

## Outputs

The default run's outputs are included in this repository as a reference:
`lfsr_codes.txt` and `lfsr_codes_info.txt`.

- **`lfsr_codes.txt`** (or the `--out` name): one line per code, `CODEk <bits>`.
  ```
  CODE0 0000000000000001011110100001011010110100...
  CODE1 0100000000100000010111101010101011101111...
  ```
- **`lfsr_codes_info.txt`**: the polynomial, LFSR length and period, seed,
  hardware count, and each code's taps and start position (offset) in the
  m-sequence. The same summary is printed to the screen.

## Slides

[`docs/design_presentation.pdf`](docs/design_presentation.pdf) explains the
circuit: the gate-level LFSR, the block diagram, the XOR output taps, and a
transient simulation of the codes.

## Timing convention

Bit *t* of every code comes from the LFSR state after *t* clock edges, counted
from reset (bit 0 = the seed state). If the hardware has a retime flip-flop on
each output, the CODE pins show bit *t* one cycle later, after edge *t*+1.
