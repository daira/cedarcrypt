# Cedarcrypt — Boneh–Durfee RSA workshop

SageMath code for the workshop *"RSA Cryptanalysis Using LLL: Practical Study of
the Boneh–Durfee Attack"* by Meryem Cherkaoui Semmouni (Cedarcrypt, Cyprus,
July 2026).

Handout: <https://cedarcrypt.org/res/pdf/rsa_workshop.pdf>

The Boneh–Durfee attack recovers an RSA private exponent `d` when it is small
(`d < N^0.292`), by turning the RSA relation into a small-root problem and
solving it with lattice (LLL) reduction.

## Files

- **`workshop.sage`** — the attack itself: build the Herrmann–May lattice,
  LLL-reduce it, take the resultant of two short vectors, and recover the small
  root `(x0, y0)` and hence `d`. Assembled and bug-fixed from the workshop
  handout (a real `boneh_durfee` function; a search over LLL-vector pairs
  instead of the fragile first-two; and guarded root extraction so a failed
  attack returns cleanly instead of crashing).
  Demo: `N = 7919 * 104729`, `e = 552824203` → recovers `d = 3`.

- **`find_working_e.sage`** — a *helper*, **not** the attack. It manufactures
  small-`d` demo keys and calls the attack in a loop to report a public exponent
  `e` for which it succeeds. It needs `phi(N)`, so it only applies to the small,
  known-factorisation demo moduli.

## Running

Requires SageMath (≥ 10):

```sh
sage workshop.sage
sage find_working_e.sage
```

## Attribution

The mathematical content and the original code are due to the workshop author,
Meryem Cherkaoui Semmouni. This repository contains that code assembled into a
runnable, bug-fixed form. The original handout PDF is not included here; it is
available at <https://cedarcrypt.org/res/pdf/rsa_workshop.pdf>.
