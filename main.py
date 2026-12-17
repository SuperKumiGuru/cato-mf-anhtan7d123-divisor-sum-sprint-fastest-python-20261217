import os, sys, math


# ----- small primes for trial division (up to 1023) -----
_PRIMES = []
def _init_primes():
    sieve = bytearray(b'\x01') * 1024
    sieve[0:2] = b'\x00\x00'
    for p in range(2, 32):
        if sieve[p]:
            for i in range(p*p, 1024, p):
                sieve[i] = 0
    _PRIMES[:] = [i for i, s in enumerate(sieve) if s]

_init_primes()


# ----- GCD -----
def gcd(a, b):
    while b:
        a, b = b, a % b
    return a


# ----- Miller-Rabin (deterministic for n < 2^64) -----
_mr_bases = [2, 3, 5, 7, 11, 13, 17, 19, 23]

def is_prime(n):
    if n < 2:
        return False
    for p in _mr_bases:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    r = 0
    while (d & 1) == 0:
        d >>= 1
        r += 1
    for a in _mr_bases:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


# ----- Pollard's rho with Brent's cycle detection -----
def pollard_brent(n, c=2):
    if n % 2 == 0:
        return 2
    x = y = d = 1
    f = lambda v: (v * v + c) % n
    while d == 1:
        t = q = 1
        while t < 128:
            x = f(x)
            y = f(f(y))
            diff = abs(x - y)
            if diff == 0:
                break
            q = q * diff % n
            t += 1
        d = gcd(q, n)
        if d > 1 and d < n:
            return d
    # backtrack to find partial factor
    if d != n and d != 0:
        return d
    x = 2
    for _ in range(t):
        x = f(x)
    x0 = x
    step = min(t, 64)
    while t > 0 and t >= step:
        xi = x
        for _ in range(step):
            xi = f(xi)
        g = gcd(abs(xi - x0), n)
        if g > 1 and g < n:
            return g
        x0 = xi
        t -= step
    return None


# ----- Factorization -----
def find_factor(n):
    for c in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        d = pollard_brent(n, c)
        if d and d > 1:
            return d
    return None


def trial_divide(n):
    """Divide out all prime factors from n using precomputed primes. Return (remaining, dict_of_factors)."""
    factors = {}
    rem = n
    for p in _PRIMES:
        if p * p > rem:
            break
        if rem % p == 0:
            cnt = 0
            while rem % p == 0:
                cnt += 1
                rem //= p
            factors[p] = cnt
    return rem, factors


def _factor_to_queue(n, queue):
    """Decompose n into coprime factors by splitting with pollard_brent."""
    if is_prime(n):
        queue.append(n)
        return
    d = find_factor(n)
    if not d:
        # Could not split — assume n is prime (shouldn't happen with correct MR bases)
        queue.append(n)
        return
    g = math.gcd(d, n)
    while g > 1 and g < n:
        co = n // g
        if math.gcd(g, co) == 1:
            # Fully coprime split achieved
            _factor_to_queue(g, queue)
            _factor_to_queue(co, queue)
            return
        else:
            # Partial overlap; keep splitting g until coprime
            inner = find_factor(g)
            if not inner or math.gcd(inner, g) != inner:
                break  # can't split g further, yield as-is
            g = math.gcd(inner, g)
    # Fallback: trust our current `g` as a factor anyway
    queue.append(g)
    co = n // g
    if co > 1 and co != g:
        _factor_to_queue(co, queue)


def factorize(n):
    """Return prime factorization as {prime: exponent}."""
    if n <= 1:
        return {}
    factors = {}
    rem, extra = trial_divide(n)
    for p, e in extra.items():
        factors[p] = factors.get(p, 0) + e
    if rem <= 1:
        return factors
    queue = []
    _factor_to_queue(rem, queue)
    for p in queue:
        factors[p] = factors.get(p, 0) + 1
    return factors

def sigma(n):
    """Sum of divisors σ(n)."""
    if n == 1:
        return 1
    facts = factorize(n)
    result = 1
    for p, e in facts.items():
        result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


# ----- I/O -----
def main():
    input_dir = '/input'
    output_dir = '/output'

    os.makedirs(output_dir, exist_ok=True)

    for fname in sorted(os.listdir(input_dir)):
        if not fname.endswith('.in'):
            continue
        in_path = os.path.join(input_dir, fname)
        out_path = os.path.join(output_dir, fname[:-3] + '.out')

        with open(in_path, 'r') as fin:
            lines = fin.read().splitlines()

        N = int(lines[0])
        results = []
        for i in range(N):
            X = int(lines[i + 1])
            results.append(str(sigma(X)))

        with open(out_path, 'w') as fout:
            fout.write('\n'.join(results) + '\n')


if __name__ == '__main__':
    main()
