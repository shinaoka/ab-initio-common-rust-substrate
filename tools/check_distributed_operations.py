#!/usr/bin/env python3
"""Check the identities of src/methods/paw/modules/distributed-operations.md on random data."""
import numpy as np

# Some BLAS builds raise floating-point flags in matmul for finite data; the results are compared below.
np.seterr(all="ignore")
rng = np.random.default_rng(7)
NG, NB, NP = 37, 9, 5


def parts(n, k, cyclic=False):
    """k disjoint sets that cover range(n); one is empty if k > 2."""
    p = rng.permutation(n)
    if cyclic:
        return [np.arange(i, n, k) for i in range(k)]
    cuts = np.sort(rng.integers(0, n + 1, k - 1)) if k > 1 else np.array([], int)
    if k > 2:
        cuts[1] = cuts[0]
    return np.split(p, cuts)


def cplx(*s):
    return rng.normal(size=s) + 1j * rng.normal(size=s)


def close(a, b, what):
    assert np.allclose(a, b, rtol=0, atol=1e-11), what


psi, other = cplx(NG, 2, NB), cplx(NG, 2, NB)
beta, z = cplx(NG, 2, NP), np.linalg.qr(cplx(NB, NB))[0]
f = rng.uniform(0, 2, NB)


def flat(a):
    return a.reshape(a.shape[0] * a.shape[1], a.shape[2])


p_ref = flat(beta).conj().T @ flat(psi)
gram_ref = flat(psi).conj().T @ flat(other)
rot_ref = psi @ z
rho_ref = np.einsum("n,in,jn->ij", f, p_ref.conj(), p_ref)

for kg, kb, cyc in [(1, 1, False), (4, 1, False), (1, 4, False), (4, 3, False), (3, 4, True)]:
    gs, bs = parts(NG, kg), parts(NB, kb, cyc)
    p, gram = np.zeros_like(p_ref), np.zeros_like(gram_ref)
    rot, rho = np.zeros_like(rot_ref), np.zeros_like(rho_ref)
    diagonal_only = np.zeros_like(gram_ref)
    for g in gs:
        for b in bs:
            local = psi[np.ix_(g, [0, 1], b)]
            p[:, b] += flat(beta[g]).conj().T @ flat(local)
            for c in bs:
                block = flat(local).conj().T @ flat(other[np.ix_(g, [0, 1], c)])
                gram[np.ix_(b, c)] += block
                if c is b:
                    diagonal_only[np.ix_(b, c)] += block
            for c in bs:
                rot[np.ix_(g, [0, 1], c)] += local @ z[np.ix_(b, c)]
    for b in bs:
        rho += np.einsum("n,in,jn->ij", f[b], p[:, b].conj(), p[:, b])
    close(p, p_ref, "projections")
    close(gram, gram_ref, "gram")
    close(rot, rot_ref, "rotation")
    close(rho, rho_ref, "rho_ij")
    if sum(len(b) > 0 for b in bs) > 1:
        assert not np.allclose(diagonal_only, gram_ref), "local products must not be enough"
    a, r = flat(psi), flat(rot)
    close(r @ r.conj().T, a @ a.conj().T, "unitary rotation")

# Real functions at Gamma: half sphere against full sphere; G = 0 in the first or the last part.
half_a, half_b = cplx(NG, NB), cplx(NG, NB)
half_a[0], half_b[0] = half_a[0].real, half_b[0].real
full = lambda h: np.concatenate([h, h[1:].conj()])
ref = full(half_a).conj().T @ full(half_b)
close(ref.imag, 0, "real matrix")
for order in (1, -1):
    m = np.zeros((NB, NB))
    for g in np.array_split(np.arange(NG)[::order], 4):
        w = np.where(g == 0, 1.0, 2.0)[:, None]
        m += (half_a[g].conj().T @ (w * half_b[g])).real
    close(m, ref.real, "half sphere")

# Density as a sum over parts of the bands; pairs of real functions share one transform.
n = 16
coef = np.fft.fft(rng.normal(size=(n, 5)), axis=0)
real = np.fft.ifft(coef, axis=0)
rho_r = (np.abs(real) ** 2).sum(1)
acc = np.zeros(n)
for pair in ([0, 1], [2, 3], [4]):
    c = coef[:, pair[0]] + (1j * coef[:, pair[1]] if len(pair) == 2 else 0)
    acc += np.abs(np.fft.ifft(c)) ** 2
close(acc, rho_r, "pairs")
print("distributed operations: all checks passed")
