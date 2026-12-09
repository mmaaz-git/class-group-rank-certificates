"""Check a file of class-group certificates, one per line, in the format l|r|D|a1,b1,c1|...|ar,br,cr.

    python3 verifier.py certificates.txt

Needs only Python 3.8 or later.  For each line the program checks that l is prime, that -D is a
fundamental discriminant, that every form is primitive and positive definite with discriminant -D
and has order exactly l under composition, and that the r forms generate a subgroup of order l^r.
It prints one PASS line per certificate and exits with status 1 at the first line that fails.

To show that -D is fundamental the program factors D.  A prime factor below 3.3 * 10^24 is proved
prime by the Miller-Rabin test with the first thirteen primes as bases.  A larger one must also pass
forty rounds with random bases, which a composite number survives with probability below 4^-40.

Factoring can fail when D has two or more large prime factors.  In that case write the prime
factors on a line "D p1 p2 ..." of a file factorizations.txt next to the certificate file.  The
program checks every number given there and trusts none of them.
"""

import argparse
from math import gcd, isqrt
from pathlib import Path
import random
import re
import sys

FIRST_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
PROVEN_BELOW = 3317044064679887385961981      # the thirteen bases above decide primality below this
TRIAL_LIMIT = 1000000
RHO_STEPS = 1 << 26                           # work allowed for one hard factorization


def integer(text):
    if not re.fullmatch(r"[+-]?[0-9]+", text.strip()):
        raise ValueError(f"expected a decimal integer, got {text!r}")
    return int(text)


def read_line(line):
    fields = line.split("|")
    if len(fields) < 3:
        raise ValueError("expected prime|rank|D followed by the forms")
    prime, rank, d = map(integer, fields[:3])
    if prime < 2 or rank < 1 or d < 1 or len(fields) != rank + 3:
        raise ValueError("invalid prime, rank, discriminant magnitude, or form count")
    forms = []
    for i, raw in enumerate(fields[3:], 1):
        parts = raw.split(",")
        if len(parts) != 3:
            raise ValueError(f"form {i} needs three integer coefficients")
        a, b, c = map(integer, parts)
        if a <= 0 or b*b - 4*a*c != -d or gcd(a, gcd(b, c)) != 1:
            raise ValueError(f"form {i} must be primitive and positive definite with discriminant -{d}")
        forms.append((a, b, c))
    return prime, rank, d, forms


# Primality and factoring, used only to show that -D is a fundamental discriminant.

def strong_probable_prime(n, base):
    d, s = n - 1, 0
    while d % 2 == 0:
        d, s = d // 2, s + 1
    x = pow(base, d, n)
    if x in (1, n - 1):
        return True
    for _ in range(s - 1):
        x = x * x % n
        if x == n - 1:
            return True
    return False


def is_prime(n):
    if n < 2:
        return False
    for p in FIRST_PRIMES:
        if n % p == 0:
            return n == p
    if not all(strong_probable_prime(n, p) for p in FIRST_PRIMES):
        return False
    if n < PROVEN_BELOW:
        return True
    rng = random.SystemRandom()
    return all(strong_probable_prime(n, rng.randrange(2, n - 1)) for _ in range(40))


def small_primes(limit):
    sieve = bytearray([1]) * (limit + 1)
    sieve[0:2] = b"\0\0"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i*i::i] = bytearray(len(range(i*i, limit + 1, i)))
    return [i for i in range(limit + 1) if sieve[i]]


def pollard_brent(n, steps):
    """A proper factor of the odd composite n, or None after about `steps` multiplications."""
    for c in range(1, 50):
        y, r, q, g, used = 2, 1, 1, 1, 0
        while g == 1 and used < steps:
            x = y
            for _ in range(r):
                y = (y*y + c) % n
            k = 0
            while k < r and g == 1:
                saved = y
                for _ in range(min(256, r - k)):
                    y = (y*y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += 256
            used += 2 * r
            r *= 2
        if g == 1:
            return None
        if g == n:                # the batch overshot: repeat it one step at a time
            g, y = 1, saved
            while g == 1:
                y = (y*y + c) % n
                g = gcd(abs(x - y), n)
        if g != n:
            return g
    return None


SMALL_PRIMES = []


def factor(n, suggested=()):
    """The prime factorization of n as a dictionary, or ValueError if it is out of reach.

    `suggested` holds possible prime factors.  Each is used only if it is prime and divides n.
    """
    if not SMALL_PRIMES:
        SMALL_PRIMES.extend(small_primes(TRIAL_LIMIT))
    found = {}
    for p in suggested:
        if p > 1 and n % p == 0 and is_prime(p):
            while n % p == 0:
                found[p] = found.get(p, 0) + 1
                n //= p
    for p in SMALL_PRIMES:
        if p * p > n:
            break
        while n % p == 0:
            found[p] = found.get(p, 0) + 1
            n //= p
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if is_prime(m):
            found[m] = found.get(m, 0) + 1
            continue
        root = isqrt(m)
        g = root if root * root == m else pollard_brent(m, RHO_STEPS)
        if g is None:
            raise ValueError(f"could not factor the {len(str(m))}-digit cofactor {m} of the discriminant; "
                             "list its prime factors in factorizations.txt (see the top of verifier.py)")
        stack += [g, m // g]
    return found


def is_fundamental(d, suggested=()):
    """Whether the negative integer -d is a fundamental discriminant."""
    if d % 4 == 3:
        core = d                                  # -d = 1 mod 4 must be squarefree
    elif d % 16 in (4, 8):
        core = d // 4                             # -d = 4m with m = 2 or 3 mod 4 squarefree
    else:
        return False
    return all(e == 1 for e in factor(core, suggested).values())


# Classes of primitive positive definite forms of discriminant -d under Gauss composition.

def reduce_form(a, b, d):
    while True:
        b %= 2 * a
        if b > a:
            b -= 2 * a
        c = (b*b + d) // (4*a)
        if a > c:
            a, b = c, -b
            continue
        if a == c and b < 0:
            b = -b
        return (a, b, c)


def extended_gcd(a, b):
    """(g, u, v) with u*a + v*b = g = gcd(a, b)."""
    u0, u1, v0, v1 = 1, 0, 0, 1
    while b:
        q = a // b
        a, b = b, a - q*b
        u0, u1 = u1, u0 - q*u1
        v0, v1 = v1, v0 - q*v1
    return a, u0, v0


def compose(f1, f2, d):
    # Cohen, A Course in Computational Algebraic Number Theory, Algorithm 5.4.7.
    if f1[0] > f2[0]:
        f1, f2 = f2, f1
    (a1, b1, _), (a2, b2, c2) = f1, f2
    s = (b1 + b2) // 2
    n = b2 - s
    if a2 % a1 == 0:
        y1, g = 0, a1
    else:
        g, y1, _ = extended_gcd(a2, a1)
    if s % g == 0:
        y2, x2, g1 = -1, 0, g
    else:
        g1, x2, v = extended_gcd(s, g)
        y2 = -v
    v1, v2 = a1 // g1, a2 // g1
    r = (y1*y2*n - x2*c2) % v1
    return reduce_form(v1 * v2, b2 + 2*v2*r, d)


def power(form, exponent, d, identity):
    result = identity
    while exponent:
        if exponent & 1:
            result = compose(result, form, d)
        form = compose(form, form, d)
        exponent >>= 1
    return result


def span(forms, prime, d, identity):
    """The subgroup generated by forms of order `prime`, or None if they are dependent."""
    group = {identity}
    for count, form in enumerate(forms, 1):
        powers = [identity]
        for _ in range(prime - 1):
            powers.append(compose(powers[-1], form, d))
        group = {compose(g, p, d) for g in group for p in powers}
        if len(group) != prime ** count:
            return None
    return group


def verify(line, factors=None):
    prime, rank, d, forms = read_line(line)
    if not is_prime(prime):
        raise ValueError("requested order is not prime")
    if not is_fundamental(d, (factors or {}).get(d, ())):
        raise ValueError("discriminant is not fundamental")
    identity = reduce_form(1, d % 2, d)
    forms = [reduce_form(a, b, d) for a, b, _ in forms]
    for i, form in enumerate(forms, 1):
        if form == identity or power(form, prime, d, identity) != identity:
            raise ValueError(f"generator {i} has the wrong order")
    half = len(forms) // 2
    left = span(forms[:half], prime, d, identity)
    right = span(forms[half:], prime, d, identity)
    if left is None or right is None or left & right != {identity}:
        raise ValueError("the generators are dependent")
    return f"PASS ({prime}, {rank})  discriminant -{d}  subgroup order {prime**rank}"


def read_factors(path):
    """{D: [suggested prime factors]} from lines "D p1 p2 ..." of an optional file."""
    factors = {}
    if path.exists():
        for line in path.read_text().splitlines():
            numbers = [int(x) for x in re.findall(r"[0-9]+", line)]
            if len(numbers) > 1:
                factors.setdefault(numbers[0], []).extend(numbers[1:])
    return factors


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("certificates", type=Path)
    args = parser.parse_args()
    try:
        factors = read_factors(args.certificates.with_name("factorizations.txt"))
        lines = args.certificates.read_text().splitlines()
        if not any(line.strip() for line in lines):
            raise ValueError("empty certificate file")
        for number, line in enumerate(lines, 1):
            if line.strip():
                try:
                    print(verify(line, factors), flush=True)
                except ValueError as exc:
                    raise ValueError(f"line {number}: {exc}") from exc
    except (ValueError, OSError) as exc:
        print(f"Verification failed: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
