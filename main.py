import sys
from math import isqrt


def primes_upto(n):
    if n < 2:
        return []
    sieve = bytearray(b'\x01') * (n + 1)
    sieve[0:2] = b'\x00\x00'
    for i in range(2, isqrt(n) + 1):
        if sieve[i]:
            start = i * i
            sieve[start:n + 1:i] = b'\x00' * ((n - start) // i + 1)
    return [i for i in range(2, n + 1) if sieve[i]]


def sigma_all_numpy(m):
    import numpy as np
    rem = np.arange(m + 1, dtype=np.int64)
    sig = np.ones(m + 1, dtype=np.int64)
    sig[0] = 0
    for p in primes_upto(isqrt(m)):
        part = sig[p::p]
        fac = np.full(part.shape, 1 + p, dtype=np.int64)
        pw = p * p
        while pw <= m:
            fac[pw - p::pw] += pw
            if pw > m // p:
                break
            pw *= p
        part *= fac
        pw = p
        while pw <= m:
            rem[pw::pw] //= p
            if pw > m // p:
                break
            pw *= p
    rest = rem > 1
    sig[rest] *= rem[rest] + 1
    return sig


def sigma_one(n, primes):
    if n <= 1:
        return n
    result = 1
    x = n
    for p in primes:
        if p * p > x:
            break
        if x % p == 0:
            term = 1
            pw = 1
            while x % p == 0:
                x //= p
                pw *= p
                term += pw
            result *= term
    if x > 1:
        result *= x + 1
    return result


def sigma_all_linear(m):
    sig = [0] * (m + 1)
    if m >= 1:
        sig[1] = 1
    primes = []
    is_comp = bytearray(m + 1)
    exp = [0] * (m + 1)
    pw_sum = [1] * (m + 1)
    for i in range(2, m + 1):
        if not is_comp[i]:
            primes.append(i)
            exp[i] = 1
            pw_sum[i] = 1 + i
            sig[i] = 1 + i
        for p in primes:
            v = i * p
            if v > m:
                break
            is_comp[v] = 1
            if i % p == 0:
                exp[v] = exp[i] + 1
                pw_sum[v] = pw_sum[i] + p ** exp[v]
                sig[v] = sig[i] // pw_sum[i] * pw_sum[v]
                break
            exp[v] = 1
            pw_sum[v] = 1 + p
            sig[v] = sig[i] * (1 + p)
    return sig


def solve() -> None:
    data = list(map(int, sys.stdin.buffer.read().split()))
    if not data:
        return
    t = data[0]
    queries = data[1:1 + t] if t >= 0 else []
    if len(queries) < t:
        queries = data[1:]
    if not queries:
        return
    m = max(queries)
    out = []
    if 0 <= m <= 40000000 and len(queries) >= 50:
        try:
            sig = sigma_all_numpy(m)
            out = [str(int(sig[n])) if n >= 0 else '0' for n in queries]
        except Exception:
            if m <= 5000000:
                sig = sigma_all_linear(m)
                out = [str(sig[n]) if n >= 0 else '0' for n in queries]
    if not out:
        primes = primes_upto(isqrt(m) if m > 0 else 0)
        cache = {}
        for n in queries:
            v = cache.get(n)
            if v is None:
                v = sigma_one(n, primes)
                cache[n] = v
            out.append(str(v))
    sys.stdout.write('\n'.join(out))


if __name__ == '__main__':
    solve()
