# Workshop: RSA Cryptanalysis Using LLL — the Boneh–Durfee attack
# Based on the handout by Meryem Cherkaoui Semmouni (Cedarcrypt, Cyprus, 2026-07-13).
# Handout: https://cedarcrypt.org/res/pdf/rsa_workshop.pdf
#
# This is the code from rsa_workshop.pdf, assembled into a runnable and
# bug-fixed form. Section numbers in the comments refer to the handout.
#
# Fixes / deviations from the handout:
#   * boneh_durfee() is defined as a real function (the handout §6 calls it but
#     only gives its body inline as steps §5.2–§5.15);
#   * it uses the §7 "general search" over pairs of LLL vectors instead of the
#     fragile first-two-vectors choice of §5.13;
#   * the root extraction is guarded, so a failed attack returns cleanly instead
#     of crashing on an empty roots list (the handout's unguarded roots_y[0][0]);
#   * indentation in §5.8/§5.9 corrected; the Python-2 `from __future__` import
#     dropped (a no-op that breaks `sage file.sage` on Sage 10).
#
# Run with:  sage workshop.sage

import time


# --------------------------------------------------------------------------
# §5.9  Display the matrix structure (0 / X, ~ marks a possibly-unhelpful row)
# --------------------------------------------------------------------------
def matrix_overview(BB, bound):
    for ii in range(BB.dimensions()[0]):
        line = ("%02d " % ii)
        for jj in range(BB.dimensions()[1]):
            line += "0 " if BB[ii, jj] == 0 else "X "
        if BB[ii, ii] >= bound:
            line += "~"
        print(line)


# --------------------------------------------------------------------------
# §5.10  Count the unhelpful vectors (diagonal entry >= e^m)
# --------------------------------------------------------------------------
def helpful_vectors(BB, bound):
    not_helpful = 0
    for ii in range(BB.dimensions()[0]):
        if BB[ii, ii] >= bound:
            not_helpful += 1
    print(not_helpful, "/", BB.dimensions()[0], "vectors are not helpful")


# --------------------------------------------------------------------------
# §5  The Boneh–Durfee attack: build the lattice, LLL-reduce it, and recover
# the small root (x0, y0) of f(x, y) = 1 + x(A + y) modulo e.
# Returns (x0, y0), or (-1, -1) if no usable small root is found.
# --------------------------------------------------------------------------
def boneh_durfee(pol, e, m, t, X, Y):
    # §5.2  Herrmann–May substitution u = xy + 1
    PR.<u, x, y> = PolynomialRing(ZZ)
    Q = PR.quotient(x*y + 1 - u)
    polZ = Q(pol).lift()

    # §5.3  Bound on u
    U = X*Y + 1

    # §5.4  x-shifts:  x^i * e^(m-k) * f^k
    gg = []
    for kk in range(m + 1):
        for ii in range(m - kk + 1):
            gg.append(x^ii * e^(m - kk) * polZ(u, x, y)^kk)
    gg.sort()

    # §5.5  Monomials from the x-shifts (columns of the lattice)
    monomials = []
    for polynomial in gg:
        for monomial in polynomial.monomials():
            if monomial not in monomials:
                monomials.append(monomial)
    monomials.sort()

    # §5.6  y-shifts (Herrmann–May strategy)
    for jj in range(1, t + 1):
        for kk in range(floor(m/t) * jj, m + 1):
            yshift = y^jj * polZ(u, x, y)^kk * e^(m - kk)
            gg.append(Q(yshift).lift())

    # §5.7  Monomials from the y-shifts
    for jj in range(1, t + 1):
        for kk in range(floor(m/t) * jj, m + 1):
            monomials.append(u^kk * y^jj)

    print("Total number of shifts :", len(gg))

    # §5.8  Build the lattice matrix (rows = polynomials, columns = monomials)
    nn = len(monomials)
    BB = Matrix(ZZ, nn)
    for ii in range(nn):
        BB[ii, 0] = gg[ii](0, 0, 0)
        for jj in range(1, ii + 1):
            if monomials[jj] in gg[ii].monomials():
                coefficient = gg[ii].monomial_coefficient(monomials[jj])
                BB[ii, jj] = coefficient * monomials[jj](U, X, Y)

    # §5.9 / §5.10  Diagnostics
    matrix_overview(BB, e^m)
    helpful_vectors(BB, e^m)

    # §5.11  Determinant condition det(L) < e^(m*n)
    if BB.det() < e^(m * nn):
        print("Good : det(L) < e^(m*n)")
    else:
        print("Warning : det(L) >= e^(m*n)")

    # §5.12  LLL reduction
    print("Running LLL ...")
    BB = BB.LLL()
    print("LLL done .")

    # §5.13 + §7  Turn LLL rows back into polynomials (substituting u = wz + 1)
    # and search over pairs until one gives a usable resultant and small root.
    PR.<w, z> = PolynomialRing(ZZ)

    def row_polynomial(row):
        p = 0
        for jj in range(nn):
            p += monomials[jj](w*z + 1, w, z) * BB[row, jj] / monomials[jj](U, X, Y)
        return p

    PRq.<q> = PolynomialRing(ZZ)
    for pol1_idx in range(nn - 1):
        for pol2_idx in range(pol1_idx + 1, nn):
            pol1 = row_polynomial(pol1_idx)
            pol2 = row_polynomial(pol2_idx)

            # §5.14  Resultant eliminates one variable
            rr = pol1.resultant(pol2)
            if rr.is_zero() or rr.monomials() == [1]:
                continue

            # §5.15  Recover y0 then x0, guarding against empty root lists
            rr = rr(q, q)
            roots_y = rr.roots()
            if not roots_y:
                continue
            y0 = roots_y[0][0]

            ss = pol1(q, y0)
            roots_x = ss.roots()
            if not roots_x:
                continue
            x0 = roots_x[0][0]

            print("Using LLL vectors", pol1_idx, "and", pol2_idx)
            print("x0 =", x0)
            print("y0 =", y0)
            return x0, y0

    print("No small root found — d is not small enough for Boneh–Durfee.")
    return -1, -1


# --------------------------------------------------------------------------
# §6  Putting all steps together: set up the polynomial and parameters, run the
# attack, and turn the recovered root into the private exponent d.
# --------------------------------------------------------------------------
def recover_d(N, e, delta=0.18, m=4):
    t = int((1 - 2*delta) * m)

    X = 2*floor(N^delta)
    Y = floor(N^(1/2))

    P.<x, y> = PolynomialRing(ZZ)
    A = int((N + 1)/2)
    pol = 1 + x*(A + y)

    print("Parameters :")
    print("delta =", delta)
    print("m =", m)
    print("t =", t)
    print("X =", X)
    print("Y =", Y)

    solx, soly = boneh_durfee(pol, e, m, t, X, Y)

    if solx > 0:
        d = int(pol(solx, soly) / e)
        print("Private exponent found :")
        print("d =", d)
        return d
    else:
        print("No solution found .")
        return None


# --------------------------------------------------------------------------
# Demonstration.  N = 7919 * 104729 with e = 552824203 corresponds to the small
# private exponent d = 3, which Boneh–Durfee recovers.  (See find_working_e.sage
# for how such an e is found; setting RUN_DEMO = False before `load`-ing this
# file suppresses the run below so the functions can be reused.)
# --------------------------------------------------------------------------
try:
    RUN_DEMO
except NameError:
    RUN_DEMO = True

if RUN_DEMO:
    N = 7919 * 104729
    e = 552824203

    t0 = time.time()
    d = recover_d(N, e, delta=0.18, m=4)
    print("Elapsed : %.2fs" % (time.time() - t0))
