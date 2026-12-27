#!/usr/bin/env python3
"""Checks of the PAW design chapter (methods/paw/design/architecture.md).

1. On-site Coulomb energy: the precomputed tensors A, B, C reproduce the radial integrals,
   and dE/drho_ij = B_ij + 2 sum C_ijkl rho_kl.
2. Global functional with synthetic datasets (random tensors, Gaussian radial functions):
   H psi is the derivative of the energy, and the force formula is the derivative of the
   Lagrangian E - sum_n f_n eps_n (<psi|S|psi> - 1) at fixed coefficients. Both dataset
   conventions are covered: "separate" (compensation charge only in the Hartree term, PAW-XML
   zero potential) and "augmented" (it enters every density-dependent term, UPF).
3. PAW overlaps for Wannier functions: the partial-wave expansion of Q_ij(b) against direct
   quadrature, its limit b -> 0, and the phase of M under a rigid translation.

No external data are needed. Run: uv run --no-build --with numpy --with scipy tools/check_paw_design.py
"""
import itertools
import sys

import numpy as np

rng = np.random.default_rng(7)
ok = True


def check(name, err, tol):
    global ok
    good = err < tol
    ok &= good
    print(f"{'OK ' if good else 'NG '} {name}: {err:.2e} (tol {tol:.0e})")


# ---- angular part -------------------------------------------------------------------------
xg, wg = np.polynomial.legendre.leggauss(12)
ph = 2 * np.pi * np.arange(24) / 24
DIR = np.array([[np.sqrt(1 - z * z) * np.cos(p), np.sqrt(1 - z * z) * np.sin(p), z] for z in xg for p in ph])
WA = np.repeat(wg, 24) * 2 * np.pi / 24


def solid(v):
    """r^l Y_lm for l = 0, 1, 2 (9 columns)."""
    x, y, z = np.moveaxis(np.asarray(v, float), -1, 0)
    r2 = x * x + y * y + z * z
    c0, c1, c2 = np.sqrt(1 / 4 / np.pi), np.sqrt(3 / 4 / np.pi), np.sqrt(15 / 4 / np.pi)
    return np.stack([c0 + 0 * x, c1 * y, c1 * z, c1 * x, c2 * x * y, c2 * y * z,
                     c2 / np.sqrt(12) * (3 * z * z - r2), c2 * x * z, c2 / 2 * (x * x - y * y)], -1)


LL = np.array([0, 1, 1, 1, 2, 2, 2, 2, 2])
YL = solid(DIR)
GAUNT = np.einsum("a,ai,aj,aL->ijL", WA, YL, YL, YL)

# ---- 1. on-site tensors -------------------------------------------------------------------
xr, wr = np.polynomial.legendre.leggauss(90)
rc = 1.6
r, w = rc * (xr + 1) / 2, wr * rc / 2
# channels: two s and one p; phi and phi~ differ inside rc only
chan = [(0, np.exp(-1.7 * r), np.exp(-0.6 * r * r)), (0, (1 - r) * np.exp(-r), 0.3 - 0.2 * r * r),
        (1, r * np.exp(-1.1 * r), r * np.exp(-0.5 * r * r))]
orb = [(c, m) for c, (l, _, _) in enumerate(chan) for m in range(l * l, (l + 1) ** 2)]
no = len(orb)
Z, nc, nct = 5.0, 4.0 * np.exp(-3 * r), 0.7 * np.exp(-1.5 * r * r)
bump = (1 - (r / rc) ** 2) ** 3
g = np.array([r ** l * bump for l in range(3)])
g /= np.array([np.sum(w * r ** (2 + l) * g[l]) for l in range(3)])[:, None]
y00 = np.sqrt(1 / 4 / np.pi)


TC = 0.5 * r[:, None] * (xr + 1)                      # inner quadrature nodes for each r
IP = np.polynomial.chebyshev.chebvander(2 * TC / rc - 1, 40) @ np.linalg.pinv(
    np.polynomial.chebyshev.chebvander(2 * r / rc - 1, 40))   # interpolation r -> TC


def coul(l, a, b):
    """4 pi/(2l+1) int int r<^l/r>^(l+1) a(r) b(r') r^2 r'^2 dr dr', integrated piecewise."""
    wt = 0.5 * r[:, None] * wr * TC ** (l + 2)
    lo, lob = np.sum(wt * (IP @ a), 1), np.sum(wt * (IP @ b), 1)
    return 4 * np.pi / (2 * l + 1) * np.sum(w * r ** (1 - l) * (b * lo + a * lob))


PAIR = {k: np.einsum("ijL,ijr->ijLr", GAUNT[np.ix_([m for _, m in orb], [m for _, m in orb])],
                     np.array([[chan[i][k] * chan[j][k] for j, _ in orb] for i, _ in orb])) for k in (1, 2)}


def expand(rho, which):
    """n_L(r) of sum rho_ij phi_i phi_j."""
    return np.einsum("ij,ijLr->Lr", rho, PAIR[which])


def moments(rho):
    d = expand(rho, 1) - expand(rho, 2)
    return np.array([np.sum(w * r ** (2 + LL[L]) * d[L]) for L in range(9)])


D0 = np.zeros(9)
D0[0] = -Z * y00 + np.sum(w * r * r * (nc - nct))   # n_c stored as the coefficient of Y00


def e_coul(rho):
    n, nt = expand(rho, 1), expand(rho, 2)
    n[0] += nc
    nt[0] += nct
    q = moments(rho) + D0
    nt = nt + q[:, None] * g[LL]
    e = -Z / y00 * np.sum(w * r * n[0])             # nucleus-electron (self-energy of Z removed)
    for L in range(9):
        e += 0.5 * (coul(LL[L], n[L], n[L]) - coul(LL[L], nt[L], nt[L]))
    return e


def sym(i, j):
    m = np.zeros((no, no))
    m[i, j] += 0.5
    m[j, i] += 0.5
    return m


pairs = [(i, j) for i in range(no) for j in range(i, no)]
A = e_coul(np.zeros((no, no)))
E1 = {p: e_coul(sym(*p)) for p in pairs}
Em = {p: e_coul(-sym(*p)) for p in pairs}
B = np.array([(E1[p] - Em[p]) / 2 for p in pairs])
C = np.zeros((len(pairs),) * 2)
for a, p in enumerate(pairs):
    C[a, a] = (E1[p] + Em[p]) / 2 - A
for a, b in itertools.combinations(range(len(pairs)), 2):
    C[a, b] = C[b, a] = (e_coul(sym(*pairs[a]) + sym(*pairs[b])) - A - B[a] - B[b] - C[a, a] - C[b, b]) / 2
R = rng.normal(size=(no, no))
R = R + R.T
v = np.array([R[i, j] * (1 if i == j else 2) for i, j in pairs])
ref = e_coul(R)
check("on-site Coulomb energy from A, B, C", abs(A + B @ v + v @ C @ v - ref) / abs(ref), 1e-10)
dR = rng.normal(size=v.size)
dm = sum(d * sym(*p) for d, p in zip(dR, pairs))
h = 1e-3
check("dE/drho = B + 2 C rho", abs((e_coul(R + h * dm) - e_coul(R - h * dm)) / 2 / h - (B + 2 * C @ v) @ dR) / abs(ref), 1e-9)
# neutrality of the compensated on-site density: monopole of n - n~ - g~ vanishes with Z
q = moments(R) + D0
n0 = expand(R, 1)[0] + nc - expand(R, 2)[0] - nct
check("compensation charge restores the monopole", abs(np.sum(w * r * r * n0) - Z * y00 - q[0]), 1e-12)

# ---- 2. global functional ------------------------------------------------------------------
cell = np.array([[7.0, 0.3, 0.0], [0.0, 6.5, 0.4], [0.5, 0.0, 7.2]])
rec, vol = 2 * np.pi * np.linalg.inv(cell).T, abs(np.linalg.det(cell))
N = 16
ints = np.array(list(itertools.product(np.fft.fftfreq(N, 1 / N).astype(int), repeat=3)))
G = ints @ rec
G2 = np.sum(G * G, 1)
k = np.array([0.13, 0.21, -0.17]) @ rec
sel = np.where(np.sum((G + k) ** 2, 1) / 2 < 2.2)[0]
K = G[sel] + k
nb, f = 3, np.array([2.0, 1.3, 0.4])
psi = (rng.normal(size=(sel.size, nb)) + 1j * rng.normal(size=(sel.size, nb))) / (1 + np.sum(K * K, 1))[:, None]
psi /= np.linalg.norm(psi, axis=0)
eps = rng.normal(size=nb)
nat = 2
pos = np.array([[0.4, 0.2, 0.1], [3.1, 2.7, 3.9]])
LP = np.array([0, 0, 1, 1, 1])                       # projector l
MP = np.array([0, 0, 1, 2, 3])
al = np.array([0.9, 0.5, 0.7, 0.7, 0.7])


def symm(a):
    return a + a.T


dS = [0.1 * symm(rng.normal(size=(5, 5))) for _ in range(nat)]
DEL = [0.2 * (lambda t: t + t.transpose(1, 0, 2))(rng.normal(size=(5, 5, 9))) for _ in range(nat)]
BB = [symm(rng.normal(size=(5, 5))) for _ in range(nat)]
CC = []
for _ in range(nat):
    m = rng.normal(size=(25, 25))
    m = (m + m.T).reshape(5, 5, 5, 5)
    CC.append((m + m.transpose(1, 0, 2, 3) + m.transpose(0, 1, 3, 2) + m.transpose(1, 0, 3, 2)) / 40)
ZL = (-1j) ** LL
GF = 4 * np.pi * ZL * solid(G) * np.exp(-0.08 * G2)[:, None]        # transform of g_L
GF = GF / np.array([1.0, 3.0, 15.0])[LL]
NC = [1.1 * np.exp(-0.20 * G2), 0.6 * np.exp(-0.25 * G2)]
VB = [-0.7 * np.exp(-0.22 * G2), 0.5 * np.exp(-0.3 * G2)]
TI = 4 * np.pi * (-1j) ** LP * solid(K)[:, MP] * np.exp(-al * np.sum(K * K, 1)[:, None] / 4) / np.sqrt(vol)
G2s = np.where(G2 > 0, G2, 1)
# drop unpaired Nyquist components: they break the reality of translated fields
KEEP = np.all(np.abs(ints) < N // 2, axis=1)


def toG(x):
    return np.fft.fftn(x.reshape(N, N, N)).ravel() / N ** 3


def toR(x):
    return np.fft.ifftn(x.reshape(N, N, N)).ravel() * N ** 3


def state(c, pos):
    ph = [np.exp(-1j * G @ p) * KEEP for p in pos]
    box = np.zeros((N ** 3, nb), complex)
    box[sel] = c
    u = np.stack([toR(box[:, n]) for n in range(nb)], 1)
    nv = np.sum(f * abs(u) ** 2, 1) / vol
    nt = nv + sum(toR(NC[a] * ph[a]).real for a in range(nat)) / vol
    P = [np.conj(TI * np.exp(-1j * K @ pos[a])[:, None]).T @ c for a in range(nat)]
    rho = [np.einsum("in,n,jn->ij", np.conj(p), f, p).real for p in P]
    Q = [np.einsum("ijL,ij->L", DEL[a], rho[a]) for a in range(nat)]
    rg = toG(nt) + sum((GF @ Q[a]) * ph[a] for a in range(nat)) / vol
    return ph, u, nt, P, rho, Q, rg


X2, X3 = -0.8, 0.5                                    # toy local functional X2 n^2 + X3 n^3


def energy(c, pos, aug):
    ph, u, nt, P, rho, Q, rg = state(c, pos)
    if aug:
        nt = toR(rg).real
    vb = sum(toR(VB[a] * ph[a]).real for a in range(nat)) / vol
    e = np.sum(f * np.sum(np.sum(K * K, 1)[:, None] / 2 * abs(c) ** 2, 0))
    e += vol / 2 * np.sum((4 * np.pi * abs(rg) ** 2 / G2s)[G2 > 0])
    e += vol / N ** 3 * np.sum(nt * vb + X2 * nt ** 2 + X3 * nt ** 3)
    for a in range(nat):
        e += np.sum(BB[a] * rho[a]) + np.einsum("ij,ijkl,kl->", rho[a], CC[a], rho[a])
    return e


def norm(c, pos):
    P = state(c, pos)[3]
    return np.sum(abs(c) ** 2, 0) + sum(np.einsum("in,ij,jn->n", np.conj(P[a]), dS[a], P[a]).real for a in range(nat))


for name, aug in (("separate", False), ("augmented", True)):
    ph, u, nt, P, rho, Q, rg = state(psi, pos)
    nx = toR(rg).real if aug else nt                  # density in E_xc and in the local potential
    vH = np.where(G2 > 0, 4 * np.pi * rg / G2s, 0)
    vb = sum(toR(VB[a] * ph[a]).real for a in range(nat)) / vol
    veff = toR(vH).real + vb + 2 * X2 * nx + 3 * X3 * nx ** 2
    vtG, nxG = toG(veff), toG(nx)
    vQ = vtG if aug else vH                           # potential seen by the compensation charge
    W = [np.array([np.sum(np.conj(vQ) * GF[:, L] * ph[a]).real for L in range(9)]) for a in range(nat)]
    dH = [DEL[a] @ W[a] + BB[a] + 2 * np.einsum("ijkl,kl->ij", CC[a], rho[a]) for a in range(nat)]
    hpsi = np.sum(K * K, 1)[:, None] / 2 * psi + np.stack([toG(veff * u[:, n])[sel] for n in range(nb)], 1)
    for a in range(nat):
        hpsi = hpsi + TI * np.exp(-1j * K @ pos[a])[:, None] @ (dH[a] @ P[a])
    d = rng.normal(size=psi.shape) + 1j * rng.normal(size=psi.shape)
    d /= np.linalg.norm(d)
    h = 1e-4
    fd = (energy(psi + h * d, pos, aug) - energy(psi - h * d, pos, aug)) / 2 / h
    check(f"{name}: H psi is the derivative of E", abs(fd - 2 * np.sum(f * np.sum(np.conj(d) * hpsi, 0)).real), 1e-6)

    def lagr(x):
        return energy(psi, x, aug) - np.sum(f * eps * (norm(psi, x) - 1))

    for a in range(nat):
        F = np.zeros(3)
        # moved charges in their potentials, density in the moved local potential
        s = np.conj(vQ) * (GF @ Q[a]) + np.conj(vtG) * NC[a] + np.conj(nxG) * VB[a]
        F -= np.sum((s * ph[a])[:, None] * (-1j * G), 0).real
        t = TI * np.exp(-1j * K @ pos[a])[:, None]
        num = np.zeros(3)
        for x in range(3):
            dP = np.conj(-1j * K[:, x][:, None] * t).T @ psi
            for n in range(nb):
                F[x] -= 2 * f[n] * (np.conj(dP[:, n]) @ (dH[a] - eps[n] * dS[a]) @ P[a][:, n]).real
            dp = np.zeros((nat, 3))
            dp[a, x] = 1e-4
            num[x] = -(lagr(pos + dp) - lagr(pos - dp)) / 2e-4
        check(f"{name}: force on atom {a}", np.max(abs(F - num)), 1e-6)

# ---- 3. overlaps for Wannier functions -----------------------------------------------------
bvec = np.array([0.21, -0.13, 0.32])
bn = np.linalg.norm(bvec)
x = bn * r
jl = np.array([np.sin(x) / x, np.sin(x) / x ** 2 - np.cos(x) / x, (3 / x ** 3 - 1 / x) * np.sin(x) - 3 * np.cos(x) / x ** 2])


def onsite_q(jr, yb):
    q = np.zeros((no, no), complex)
    for i, (ci, mi) in enumerate(orb):
        for j, (cj, mj) in enumerate(orb):
            fr = chan[ci][1] * chan[cj][1] - chan[ci][2] * chan[cj][2]
            q[i, j] = 4 * np.pi * np.sum((-1j) ** LL * yb * GAUNT[mi, mj] * (jr[LL] @ (w * r * r * fr)))
    return q


Qb = onsite_q(jl, solid(bvec / bn))
dirq = np.zeros((no, no), complex)
phase = np.exp(-1j * np.outer(r, DIR @ bvec))
for i, (ci, mi) in enumerate(orb):
    for j, (cj, mj) in enumerate(orb):
        fr = chan[ci][1] * chan[cj][1] - chan[ci][2] * chan[cj][2]
        dirq[i, j] = np.einsum("r,a,ra->", w * r * r * fr, WA * YL[:, mi] * YL[:, mj], phase)
check("Q_ij(b): partial-wave expansion", np.max(abs(Qb - dirq)), 1e-10)
j0 = np.array([np.ones_like(r), 0 * r, 0 * r])
dS0 = np.array([[(mi == mj) * np.sum(w * r * r * (chan[ci][1] * chan[cj][1] - chan[ci][2] * chan[cj][2]))
                 for cj, mj in orb] for ci, mi in orb])
check("Q_ij(0) is the overlap correction", np.max(abs(onsite_q(j0, solid(np.array([0, 0, 1.0]))) - dS0)), 1e-12)


def overlap(ck, ckb, R0):
    """<psi_k| e^{-ibr} |psi_k+b>, one atom at R0, coefficients on the common G set."""
    def proj(c, kk):
        t = 4 * np.pi * (-1j) ** LP * solid(kk)[:, MP] * np.exp(-al * np.sum(kk * kk, 1)[:, None] / 4) / np.sqrt(vol)
        return np.conj(t * np.exp(-1j * kk @ R0)[:, None]).T @ c
    return np.conj(ck).T @ ckb + np.exp(-1j * bvec @ R0) * np.conj(proj(ck, K)).T @ Qb @ proj(ckb, K + bvec)


cb = rng.normal(size=psi.shape) + 1j * rng.normal(size=psi.shape)
tr = np.array([0.7, -1.1, 0.4])
M0 = overlap(psi, cb, pos[0])
M1 = overlap(psi * np.exp(-1j * K @ tr)[:, None], cb * np.exp(-1j * (K + bvec) @ tr)[:, None], pos[0] + tr)
check("M under translation: exp(-i b t)", np.max(abs(M1 - np.exp(-1j * bvec @ tr) * M0)), 1e-12)

print("ALL OK" if ok else "FAILED")
sys.exit(0 if ok else 1)
