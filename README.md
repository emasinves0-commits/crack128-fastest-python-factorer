# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/emasinves0-commits/crack128-fastest-python-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/emasinves0-commits/crack128-fastest-python-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the [Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) bounty on [make.fun](https://make.fun): factor up to 128 integers below 2^62 into primes, in pure Python, least CPU time wins.

## How it works

`main.py` reads the single `/input/<id>.in` file (or `$MAKEFUN_INPUT_DIR`) and writes `/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR`), one line of prime factors per number, non-decreasing, with multiplicity. It is deterministic: the same bytes on every run.

Three ideas, in order of where the time goes:

1. **Batch Pollard rho.** The expensive numbers are the few hard semiprimes, and a plain Brent rho spends a Python loop per number. Instead, Brent's rho runs once modulo the *product* of a group of ten composite remainders: the same polynomial sequence reduced modulo each prime factor, so one loop serves ten numbers. A block gcd against the product reveals whichever numbers collided; solved numbers drop out and the modulus shrinks, so a lone hard semiprime finishes at plain single-number cost while equally hard numbers share the loop. Measured on ten hard semiprimes (smallest factor 2^24 to 2^31) this is about 30% faster than one-at-a-time Brent on the same machine.
2. **Primorial-chunk trial division.** Small factors are stripped with one C-level `gcd` per primorial chunk (product of a block of primes kept under 2^62), covering the primes up to 241 in six gcds instead of 53 Python-level trial divisions. Prime squares are caught by an `isqrt` check before rho, which matters on the prime-powers test.
3. **Size-banded deterministic Miller-Rabin.** Each size band uses its proven base set — two bases below 1.4 million, three below 2^32, up to the seven-base set that decides every integer below 2^64 — so large primes (the mostly-primes test) pay only for the bases their size actually needs, and strong pseudoprimes to small base sets are still judged composite.

## Verification

All four public examples (`ex1-brief`, `ex2-edges`, `p1-practice`, `p2-full`) reproduce the reference outputs byte for byte. On the build machine, in-process factoring of the practice and full examples takes roughly 42 ms and 38 ms at best-of-15, against roughly 57 ms for a reference-style implementation (trial division below 1000, seven-base Miller-Rabin, single-number Brent rho) measured beside it.

## License

MIT.
