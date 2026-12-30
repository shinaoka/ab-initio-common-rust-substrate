#!/usr/bin/env python3
"""Check the identities of src/methods/paw/modules/distributed-operations.md on random data."""
import numpy as np

# Some BLAS builds raise floating-point flags in matmul for finite data; the results are compared below.
np.seterr(all="ignore")
rng = np.random.default_rng(7)
NG, NB, NP = 37, 9, 5


def parts(n, k, cyclic=False):
    """k disjoint sets that cover range(n). Random cuts with one empty set if k > 2; dealt out in turn if cyclic."""
    p = rng.permutation(n)
    if cyclic:
        return [np.arange(i, n, k) for i in range(k)]
    cuts = np.sort(rng.integers(0, n + 1, k - 1)) if k > 1 else np.array([], int)
    if k > 2:
        cuts[1] = cuts[0]
    return np.split(p, cuts)


def cplx(*s):
    return rng.normal(size=s) + 1j * rng.normal(size=s)


def check(ok, what):
    if not ok:
        raise SystemExit(f"FAILED: {what}")


def close(a, b, what, scale, terms):
    """Frobenius norm of the difference against 10 eps terms scale; scale = product of the operand norms."""
    check(np.linalg.norm(a - b) <= 10 * np.finfo(float).eps * terms * scale, what)


psi, other = cplx(NG, 2, NB), cplx(NG, 2, NB)
beta, z = cplx(NG, 2, NP), np.linalg.qr(cplx(NB, NB))[0]
f = rng.uniform(0, 2, NB)
eps = rng.normal(size=NB)


def flat(a):
    return a.reshape(a.shape[0] * a.shape[1], a.shape[2])


p_ref = flat(beta).conj().T @ flat(psi)
gram_ref = flat(psi).conj().T @ flat(other)
rot_ref = psi @ z
norm = np.linalg.norm
n_psi, n_other, n_beta, n_z = norm(psi), norm(other), norm(beta), norm(z)
rho_ref = np.einsum("n,in,jn->ij", f, p_ref.conj(), p_ref)

for kg, kb, cyc in [(1, 1, False), (4, 1, False), (1, 4, False), (4, 3, False), (3, 4, True)]:
    gs, bs = parts(NG, kg), parts(NB, kb, cyc)
    p, gram = np.zeros_like(p_ref), np.zeros_like(gram_ref)
    rot, rho = np.zeros_like(rot_ref), np.zeros_like(rho_ref)
    diagonal_only, local_rot = np.zeros_like(gram_ref), np.zeros_like(rot_ref)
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
                if c is b:
                    local_rot[np.ix_(g, [0, 1], c)] += local @ z[np.ix_(b, c)]
    for b in bs:
        rho += np.einsum("n,in,jn->ij", f[b], p[:, b].conj(), p[:, b])
    close(p, p_ref, "projections", n_beta * n_psi, 2 * NG)
    close(gram, gram_ref, "gram", n_psi * n_other, 2 * NG)
    close(rot, rot_ref, "rotation", n_psi * n_z, NB)
    close(rho, rho_ref, "rho_ij", norm(p_ref * np.sqrt(f)) ** 2, NB)
    if sum(len(b) > 0 for b in bs) > 1:
        check(not np.allclose(diagonal_only, gram_ref), "local products must not be enough")
    a, r, w = flat(psi), flat(rot), flat(local_rot)
    close(r @ r.conj().T, a @ a.conj().T, "unitary rotation", (n_psi * n_z) ** 2, NB)
    if sum(len(b) > 0 for b in bs) > 1:
        check(not np.allclose(w @ w.conj().T, a @ a.conj().T), "local rotation must break the invariant")

    # Norms, residuals A Z - B Z e, density with unequal occupations; arrays filled with NaN beyond the local part.
    norms, res, dens = np.zeros(NB), np.zeros_like(rot_ref), np.zeros(2 * NG)
    rows = max(map(len, gs)) + 1
    for b in bs:
        for g in gs:
            pad = np.full((rows, 2, len(b) + 1), np.nan + 0j)
            pad[: len(g), :, : len(b)] = psi[np.ix_(g, [0, 1], b)]
            used = pad[: len(g), :, : len(b)]
            norms[b] += (np.abs(used) ** 2).sum((0, 1))
            for c in bs:
                part = other[np.ix_(g, [0, 1], b)] @ (z[np.ix_(b, c)] * eps[c])
                res[np.ix_(g, [0, 1], c)] += used @ z[np.ix_(b, c)] - part
        box = np.zeros((2 * NG, 2, len(b)), complex)
        for g in gs:
            box[g] = psi[np.ix_(g, [0, 1], b)]
        dens += ((np.abs(np.fft.ifft(box, axis=0)) ** 2).sum(1) * f[b]).sum(1)
    close(norms, (np.abs(psi) ** 2).sum((0, 1)), "norms", n_psi**2, 2 * NG)
    close(res, psi @ z - (other @ z) * eps, "residuals", n_psi * n_z + n_other * norm(z * eps), NB)
    whole = np.concatenate([psi, np.zeros_like(psi)])
    psi_r = np.fft.ifft(whole, axis=0)
    scale, terms = norm(psi_r * np.sqrt(f)) ** 2, 2 * NB + np.log2(2 * NG)
    close(dens, ((np.abs(psi_r) ** 2).sum(1) * f).sum(1), "density", scale, terms)

# Real functions at Gamma: half sphere against full sphere, even and odd number of bands.
for nb in (4, 5):
    n = 2 * NG - 1  # G = -(NG-1) ... NG-1 in the order of the FFT
    a, b = np.fft.fft(rng.normal(size=(n, nb)), axis=0), np.fft.fft(rng.normal(size=(n, nb)), axis=0)
    ref = a.conj().T @ b
    close(ref.imag, 0 * ref.imag, "real matrix", norm(a) * norm(b), n)
    for order in (1, -1):  # G = 0 in the first or in the last part
        m = np.zeros((nb, nb))
        for g in np.array_split(np.arange(NG)[::order], 4):
            w = np.where(g == 0, 1.0, 2.0)[:, None]
            m += (a[g].conj().T @ (w * b[g])).real
        close(m, ref.real, "half sphere", norm(a) * norm(b), n)
    # Two real functions in one transform; the last one of an odd number alone.
    occ, dens = rng.uniform(0, 2, nb), np.zeros(n)
    for k in range(0, nb, 2):
        half = a[:NG, k : k + 2]
        full = np.concatenate([half, half[:0:-1].conj()])
        both = np.fft.ifft(full[:, 0] + (1j * full[:, 1] if full.shape[1] == 2 else 0))
        dens += occ[k] * both.real**2 + (occ[k + 1] * both.imag**2 if full.shape[1] == 2 else 0)
    a_r = np.fft.ifft(a, axis=0)
    close(dens, (np.abs(a_r) ** 2) @ occ, "pairs", norm(a_r * np.sqrt(occ)) ** 2, nb + np.log2(n))
print("distributed operations: all checks passed")
