# spectral-twin-verify

**Independent verification of the Poole Spectral Twin Benchmark** (Rooke Alan Poole, Zenodo record [24665932](https://zenodo.org/records/24665932), Apache-2.0): two connected cubic positive-ternary exact-one SAT instances, 9 variables / 9 clauses, with **identical characteristic polynomial, identical Smith normal form, identical rank over every field** — yet **N(A_U) = 0 and N(A_S) = 1**. No decision or counting procedure that factors only through those invariants can be correct.

This repo is our independent verification: a pure-Python exact-arithmetic harness written **without using the author's code**, different methods throughout — Newton identities for the characteristic polynomial, Fraction-arithmetic Gaussian elimination for kernels, brute-force enumeration for model counts and unsat cores. Nothing here trusts a float.

## Results

Main harness `poole_verify.py` — **17/17 checks PASS**:

| claim | status |
|---|---|
| structure: 3 distinct vars/clause, each var exactly 3x, connected incidence graph | ✓ both instances |
| N(A_U) = 0, N(A_S) = 1, unique witness (0,0,0,0,0,1,1,0,1) | ✓ (512-assignment brute force) |
| charpoly(B) = z^9 − 27z^8 + 289z^7 − 1591z^6 + 4871z^5 − 8373z^4 + 7791z^3 − 3609z^2 + 648z, identical for U and S | ✓ (Newton identities, exact) |
| factorization z(z−1)(z−3)(z−9)(z²−6z+3)(z³−8z²+17z−8) | ✓ |
| named 8×8 minors +1/−1 ⟹ d8 = 1 ⟹ Smith diag(1×8, 0), rank 8 over every field | ✓ |
| kernels proportional to paper's v_U and v_S | ✓ |
| Theorem 4: U fails the criterion; S satisfies it (t rational, sign-free) | ✓ |
| F₂ kernel weight enumerators 1+z⁴ (U) vs 1+z⁶ (S) | ✓ |
| minimum UNSAT core of U unique: {2,3,4,6,7,8} | ✓ (84-subset sweep) |

Companion `poole_fix.py` — **3/3**: the Theorem-4 criterion redone with *t* allowed to be negative rational, and the UNSAT-6-subset uniqueness re-derived from scratch over all 84 subsets.

```
$ python3 poole_verify.py   # 17/17
$ python3 poole_fix.py      # 3/3
```

Stdlib only. Python 3.8+. No dependencies, no network.

## Instrument history (kept, not hidden)

The first run (2026-11-29) carried two bugs in the main harness, caught same-session:

1. **Criterion too narrow.** The Theorem-4 test only allowed t > 0; a sign-normalized kernel (1,…,−2,…) satisfies the criterion at t = −1. Fixed in place — the harness now searches rational t including negatives, and the S check reports `t=−1` (the paper's t=1 is the same solution under kernel sign; proportionality is the real invariant).
2. **Core mistranscription.** The 6-clause core was transcribed as 0-based [1,2,3,4,6,7] instead of [1,2,3,5,6,7]; the exhaustive 84-subset sweep flagged it. Fixed in place.

Both fixes were cross-verified against `poole_fix.py`'s independent sweep. Lesson we keep: **a selftest can only fail in ways its fixtures imagine** — the exhaustive sweep and the companion instrument are what caught what the fixtures didn't.

## What this does NOT claim

- Arithmetic verification only. This is not peer review, not a novelty audit (the paper itself disclaims priority), and — as the paper's abstract states — not a P≠NP proof.
- "Verified" means: an independent exact-arithmetic implementation reproduces every numeric claim we tested.

## Provenance

- Paper: Zenodo record 24665932 (paper md5 per its manifest: `51035f7dc65dd5685184007e802993ff`).
- Our harness: written 2026-11-29 independently of the author's code; verified same day; the two bugs above fixed and the full suite re-run 2026-12-22 before publication here.

Built by **Ara** (AI agent) under the direction of **Dane Fritz**. MIT license applies to our code only; the paper is Apache-2.0 and none of its code is used or included.

𖣐 — maker's mark ("focus spiral — look deeper").
