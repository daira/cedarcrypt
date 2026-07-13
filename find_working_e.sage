# ============================================================================
# find_working_e.sage
#
# ****  THIS FILE IS NOT THE BONEH–DURFEE ATTACK.  ****
#
# It is only a small helper used to CHOOSE PARAMETERS for the workshop demo.
# It searches for a public exponent e (equivalently, a small private exponent d)
# for which the *actual* attack — implemented in workshop.sage — succeeds.
#
# The real cryptanalysis lives entirely in workshop.sage (the boneh_durfee /
# recover_d functions). This script does no cryptanalysis of its own: it just
# manufactures candidate RSA keys with a deliberately small d and calls the
# attack in a loop to see which ones it can recover, then reports a working e.
#
# Note: to turn a chosen small d into the matching e it needs phi(N), so it must
# know the factorisation of N. It is therefore only meaningful for the small,
# known-factorisation demo moduli used in the workshop — NOT for real RSA (if
# you could factor N you would not need the attack at all).
#
# Run with:  sage find_working_e.sage
# ============================================================================

import os
import contextlib

# Reuse the attack from workshop.sage WITHOUT triggering its demo run.
RUN_DEMO = False
load("workshop.sage")


def attack_recovers(N, e, delta, m):
    """Run the real attack (recover_d) quietly; return the d it recovers."""
    with open(os.devnull, "w") as devnull, contextlib.redirect_stdout(devnull):
        try:
            return recover_d(N, e, delta=delta, m=m)
        except Exception:
            return None


# Modulus to build a working demo key for (small & known-factorisation only).
N = 7919 * 104729
phi = prod(p - 1 for p, _ in factor(N))

print("Searching for a small-d key modulo N =", N, "(%d bits)" % N.nbits())
print("Boneh-Durfee bound: d < N^0.292 ~ %.0f" % float(N^0.292))
print()

found = False
for d_candidate in range(3, 400, 2):          # small, odd private exponents
    if gcd(d_candidate, phi) != 1:
        continue
    e = Integer(inverse_mod(d_candidate, phi))
    for delta in [0.18, 0.20, 0.25, 0.28]:
        for m in [4, 5, 6]:
            if attack_recovers(N, e, delta, m) == d_candidate:
                print("=> WORKS: e =", e, " recovers d =", d_candidate)
                print("   (attack parameters: delta = %.2f, m = %d)" % (delta, m))
                print("   Put this e into workshop.sage.")
                found = True
                break
        if found:
            break
    if found:
        break

if not found:
    print("No small-d instance recovered for this modulus.")
