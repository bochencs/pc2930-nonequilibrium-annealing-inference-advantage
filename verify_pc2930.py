"""Exact finite checks for thermal prediction by a transverse-field sweep.

Run with python3 -I -B verify_pc2930.py.  Uses no files, network, or float
arithmetic. The asymptotic claim and the query lower bounds require the proof.
"""
from fractions import Fraction as Q
from math import comb, factorial, isqrt, lcm
from random import Random


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def risk(n, d, deep):
    N = 1 << n
    w = Q(N, n)
    W = w**8
    s = n - d
    Z = N - n - deep + n * w + deep * W
    numerator = (N - 2*s - d - 2*deep + 4*s*w/(w+1) + d*w
                 + 4*deep*W/(W+1))
    check(numerator-N-d*w == 2*s*(w-1)/(w+1)-d+2*deep*(W-1)/(W+1),
          "risk residual identity")
    check(abs(numerator-N-d*w) <= 2*n+2, "risk residual bound")
    return numerator / Z


def kernel(n):
    """Return radial G and G^2 via integer recurrence and spectral diagonals.

    Radius j has j inward and n-j outward neighbors. Use one common
    denominator for both inverses, checking divisibility at every step.
    """
    N = 1 << n
    m = 2*lcm(*range(1, n+1))
    denom = m*m*N
    a0 = b0 = 0
    multiplicity = 1
    for k in range(1, n+1):
        multiplicity = multiplicity*(n-k+1)//k
        term = n*m//(2*k)
        a0 += multiplicity * term * m
        b0 += multiplicity * term**2
    a, b = [a0], [b0]
    for j in range(n+1):
        for v, rhs in [(a, denom*int(j == 0)-m*m), (b, a[j])]:
            q = n*(v[j]-rhs)-j*v[j-1]
            if j < n:
                value, remainder = divmod(q, n-j)
                check(remainder == 0, "radial integrality")
                v.append(value)
            else:
                check(q == 0, "radial boundary")
    check(a0-a[1] == denom-m*m, "neighbor entry")
    check(a[1] > 0, "positive detuning")
    return a, b, denom


def small_kernel(n):
    a, b, denom = kernel(n)
    for j in range(n+1):
        # Independent Fourier calculation by splitting support across j bits.
        multiplicities = [sum((-1)**r*comb(j, r)*comb(n-j, k-r)
                              for r in range(min(k, j)+1)) for k in range(n+1)]
        for v, power in [(a, 1), (b, 2)]:
            expected = sum(multiplicities[k]*Q(n, 2*k)**power
                           for k in range(1, n+1)) / (1 << n)
            check(Q(v[j], denom) == expected, "Walsh kernel")
    return [Q(u, a[0]) for u in a], Q(a[0], denom)


def check_instance(rng, d, deep, B, g):
    n, N = 8, 256
    # The least significant bit is the missing spin.
    zs = []
    while len(zs) < n - d//2:
        z = rng.randrange(N//2)
        if min((z ^ y).bit_count() for y in [0]+zs) >= n//4:
            zs.append(z)
    s = n-d
    S = {2*z + rng.randrange(2) for z in zs[:s]}
    D = {2*z+i for z in zs[s:] for i in [0, 1]}
    V = [int(x in S or x in D) + 8*deep*int(x == 0) for x in range(N)]
    w = Q(N, n)
    probs = [w**v for v in V]
    loss = 0
    for x in range(0, N, 2):
        u, v = probs[x:x+2]
        y = (u-v)/(u+v)
        loss += u*(1-y)**2 + v*(-1-y)**2
    check(loss/sum(probs) == risk(n, d, deep), "explicit loss minimizer")

    def H(vector, x):
        return g*(vector[x]-sum(vector[x ^ (1 << j)] for j in range(n))/n) - V[x]*vector[x]

    def compressed(group):
        return [sum(B[(x ^ y).bit_count()] for y in group) for x in range(N)]

    BS, BD, BF = map(compressed, [S, D, {0}])
    rho = B[1]
    Uprime = [1-BD[x]/rho-8*deep*BF[x]/7 for x in range(N)]
    for x in range(N):
        eS = int(x in S)-V[x]*BS[x]
        eD = (1+rho)*int(x in D)-V[x]*BD[x]
        eF = 8*deep*int(x == 0)-V[x]*BF[x]
        check(H(BS, x) == -Q(s, N)+eS, "singleton equation")
        check(H(BD, x) == -Q(d, N)-rho*int(x in D)+eD, "dimer equation")
        check(H(BF, x) == -Q(1, N)+(1-8*deep)*int(x == 0)+eF, "deep equation")
        expected = (-int(x in S)+Q(d, N)/rho + Q(8*deep, 7*N)
                    -eD/rho - 8*deep*eF/7)
        check(H(Uprime, x) == expected, "corrected state")
    # Negative control. Ignoring the off-resonant dimer in HU leaves unit
    # residual there in this unnormalized coordinate system.
    x = min(D)
    check(-V[x] != -int(x in S), "undressed dimer control")


def check_product():
    def factors(sequence):
        # Noncommuting power-series coefficients, truncated after degree 3.
        values = {"": Q(1)}
        for label, time in sequence:
            out = {}
            for word, v in values.items():
                for j in range(4-len(word)):
                    dest = word + j*label
                    out[dest] = out.get(dest, 0) + v*time**j/factorial(j)
            values = out
        return values

    step = factors([("C", Q(1, 2)), ("D", Q(1)), ("C", Q(1, 2))])
    for word in ("", "C", "D", "CC", "CD", "DC", "DD"):
        check(step[word] == Q(1, factorial(len(word))), "symmetric product")
    check(step["CDC"] != Q(1, 6), "third-order control")
    bad = factors([("C", Q(1)), ("D", Q(1))])
    check(bad.get("DC", 0) != Q(1, 2), "first-order product control")


def large_certificate(n):
    """Finite, worst-case state and energy-hit bounds with instantaneous ramps."""
    N = 1 << n
    root = isqrt(n)
    check(root**2 == n, "square size")
    a, b, denom = kernel(n)
    g, rho = Q(a[0], denom), Q(a[1], a[0])
    check(1 < g < 2 and rho > Q(1, 4*n), "diagonal and detuning")
    eta = max(Q(max(map(abs, a[n//4:])), a[0]),
              Q(max(map(abs, b[n//4:]))*denom, a[0]**2))
    check(eta <= n**4 * Q(27, 256)**(n//4), "far entries")
    c = Q(1, 1 << (n//2))
    h = c*root
    corr = h/rho + 8*c/7
    herr = 8*(n+1)*eta
    drift_u = corr*n/(2*g)
    drift_s_sq = Q(b[0]*denom, a[0]**2)-1 + 3*n*eta
    check(drift_s_sq > 0, "positive squared drift")
    # An upward-rounded square root certified entirely with integers.
    scale = 10**12
    drift_s = Q(1+isqrt((drift_s_sq*scale**2).__floor__()), scale)
    check(drift_s**2 >= drift_s_sq, "rounded square root")
    # Initial mismatch + integrated residual + final mismatch.
    state = 3*drift_u + 2*drift_s + (h*h/rho + 8*c*c/7 + (1+corr)*herr)/h
    hit = 2*(state+h)
    # For theta=1/4 vs 3/4, the derivative bound separates ideal rates by 1/4.
    check(2*hit < Q(1, 4), "finite separation")
    return (hit*10**6).__ceil__()


def main():
    rng = Random(2930)
    for n in (8, 16, 24, 32):
        B, g = small_kernel(n)
        if n == 8:
            for d in (2, 4, 6):
                for deep in (0, 1):
                    for _ in range(4):
                        check_instance(rng, d, deep, B, g)
    print("PASS radial kernels vs Walsh sums and 24 explicit 256-state Hamiltonians")
    check_product()
    print("PASS noncommuting product, dimer and low-order negative controls")
    for _ in range(500):
        n = 8*rng.randrange(2, 33)
        deep = rng.randrange(2)
        d = 2*rng.randrange(n//8, 3*n//8+1)
        N = 1 << n
        check(0 < risk(n, d, deep) < 1, "risk range")
        check(17*risk(n, n//4, deep) < 15*risk(n, 3*n//4, deep), "disjoint intervals")
        t = Q(1 << rng.randrange(2*n), 1 << rng.randrange(n))
        p = n*t/(N-n-1 + n*t + t**8)
        check(p <= Q(2*n, 1 << (7*n//8)), "deep-well suppression")
        # No deep well invalidates the uniform-in-temperature bound.
        control = Q(n*N, N-n + n*N)
        check(control > Q(2*n, 1 << (7*n//8)), "untrapped control")
        q = Q(rng.randrange(1001), 2000)
        check(Q(27, 256)-q*(1-q)**3 ==
              (q-Q(1, 4))**2*((q-Q(5, 4))**2 + Q(1, 8)), "kernel maximum")
    print("PASS 500 exact risk, temperature, kernel and untrapped control cases")
    for n in (1600, 2304, 4096):
        bound = large_certificate(n)
        print(f"PASS n={n} ideal hit probability error <= {bound}/1000000")
    print("Only finite checks. No hardware timing, asymptotic proof or novelty test.")


if __name__ == "__main__":
    main()
