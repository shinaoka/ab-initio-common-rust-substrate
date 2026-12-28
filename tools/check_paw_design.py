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
    """Real r^l Y_lm for l = 0, 1, 2 in the order of the book: 1; x, y, z; 3z2-r2, x2-y2, xy, xz, yz."""
    x, y, z = np.moveaxis(np.asarray(v, float), -1, 0)
    r2 = x * x + y * y + z * z
    c0, c1, c2 = np.sqrt(1 / 4 / np.pi), np.sqrt(3 / 4 / np.pi), np.sqrt(15 / 4 / np.pi)
    return np.stack([c0 + 0 * x, c1 * x, c1 * y, c1 * z, c2 / np.sqrt(12) * (3 * z * z - r2), c2 / 2 * (x * x - y * y),
                     c2 * x * y, c2 * x * z, c2 * y * z], -1)


LL = np.array([0, 1, 1, 1, 2, 2, 2, 2, 2])
YL = solid(DIR)
check("p harmonics on the axes are +x, +y, +z", np.max(abs(solid(np.eye(3))[:, 1:4] - np.sqrt(3 / 4 / np.pi) * np.eye(3))), 1e-14)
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
# prefactor of the radial Coulomb energy against Fourier space: n = r^l Y_L inside a sphere of radius rc has
# E = 4 int f_l(q)^2 dq with f_l = rc^(l+2) j_(l+1)(q rc)/q, which gives the closed form below
for l in range(3):
    exact = 4 * np.pi * rc ** (2 * l + 5) / ((2 * l + 1) * (2 * l + 3) * (2 * l + 5))
    check(f"radial Coulomb energy against Fourier space, l = {l}", abs(0.5 * coul(l, r ** l, r ** l) / exact - 1), 1e-10)
# C assembled directly from the pair functions of the text (separate form), against the fitted one
DIJL = np.einsum("r,Lr,ijLr->ijL", w, r ** (2 + LL[:, None]), PAIR[1] - PAIR[2])
PT = PAIR[2] + DIJL[..., None] * g[LL]
err = 0
for a, b in itertools.combinations_with_replacement(range(len(pairs)), 2):
    (i, j), (m, n) = pairs[a], pairs[b]
    c = 0.5 * sum(coul(LL[L], PAIR[1][i, j, L], PAIR[1][m, n, L]) - coul(LL[L], PT[i, j, L], PT[m, n, L]) for L in range(9))
    err = max(err, abs(c - C[a, b]))
check("C from the formula with pair functions", err, 1e-9)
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


DEL = [0.05 * (lambda t: t + t.transpose(1, 0, 2))(rng.normal(size=(5, 5, 9))) for _ in range(nat)]
for d in DEL:                                         # positive monopole matrix, so that S is positive
    m = rng.normal(size=(5, 5))
    d[:, :, 0] = 0.02 * m @ m.T
dS = [np.sqrt(4 * np.pi) * d[:, :, 0] for d in DEL]   # q is the monopole of the augmentation charge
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


SP = np.array([0, 0, 1])                              # spin of each band
SG = np.array([1.0, -1.0])
CM = [0.3 * m[::-1, ::-1, ::-1, ::-1] for m in CC]    # on-site spin term
Q0 = [np.eye(9)[0] * m for m in (-0.35, 0.22)]        # fixed monopole of the compensation charge, separate form only
X2, X3, X4 = -0.8, 0.5, -0.6                          # toy XC energy density X2 n^2 + X3 n^3 + X4 m^2 n


def state(c, pos, aug):
    """Densities of the two conventions. xc: per spin with half of the core; rg: source of V_H; nl: density in v_a."""
    ph = [np.exp(-1j * G @ p) * KEEP for p in pos]
    box = np.zeros((N ** 3, nb), complex)
    box[sel] = c
    u = np.stack([toR(box[:, n]) for n in range(nb)], 1)
    ns = [np.sum((f * abs(u) ** 2)[:, SP == s], 1) / vol for s in (0, 1)]
    core = sum(toR(NC[a] * ph[a]).real for a in range(nat)) / vol
    P = [np.conj(TI * np.exp(-1j * K @ pos[a])[:, None]).T @ c for a in range(nat)]
    rho = [[np.einsum("in,n,jn->ij", np.conj(p), f * (SP == s), p).real for s in (0, 1)] for p in P]
    Q = [[np.einsum("ijL,ij->L", DEL[a], rho[a][s]) for s in (0, 1)] for a in range(nat)]
    if aug:                                           # core in XC only
        nv = [ns[s] + toR(sum((GF @ Q[a][s]) * ph[a] for a in range(nat))).real / vol for s in (0, 1)]
        xc, nl = [x + core / 2 for x in nv], nv[0] + nv[1]
        rg = toG(nl)
    else:                                             # core and compensation charge in V_H, no compensation in XC
        xc = [x + core / 2 for x in ns]
        nl = xc[0] + xc[1]
        rg = toG(nl) + sum((GF @ (Q[a][0] + Q[a][1] + Q0[a])) * ph[a] for a in range(nat)) / vol
    return ph, u, P, rho, Q, xc, nl, rg


def energy(c, pos, aug):
    ph, u, P, rho, Q, xc, nl, rg = state(c, pos, aug)
    vb = sum(toR(VB[a] * ph[a]).real for a in range(nat)) / vol
    n, m = xc[0] + xc[1], xc[0] - xc[1]
    e = np.sum(f * np.sum(np.sum(K * K, 1)[:, None] / 2 * abs(c) ** 2, 0))
    e += vol / 2 * np.sum((4 * np.pi * abs(rg) ** 2 / G2s)[G2 > 0])
    e += vol / N ** 3 * np.sum(nl * vb + X2 * n ** 2 + X3 * n ** 3 + X4 * m ** 2 * n)
    for a in range(nat):
        t, d = rho[a][0] + rho[a][1], rho[a][0] - rho[a][1]
        e += np.sum(BB[a] * t) + np.einsum("ij,ijkl,kl->", t, CC[a], t) + np.einsum("ij,ijkl,kl->", d, CM[a], d)
    return e


def norm(c, pos):
    P = [np.conj(TI * np.exp(-1j * K @ p)[:, None]).T @ c for p in pos]
    return np.sum(abs(c) ** 2, 0) + sum(np.einsum("in,ij,jn->n", np.conj(P[a]), dS[a], P[a]).real for a in range(nat))


# neutral compensated density in the separate form: the fixed monopoles carry core minus nuclear charge
NVAL = np.sum(f * norm(psi, pos))
Q0 = [-np.eye(9)[0] * (NC[a][0].real + NVAL * x) / np.sqrt(4 * np.pi) for a, x in enumerate((0.6, 0.4))]
check("separate: compensated density is neutral", abs(state(psi, pos, False)[7][0]) * vol, 1e-12)
check("augmented: integral of n is the electron number", abs(state(psi, pos, True)[7][0].real * vol - NVAL), 1e-12)
# occupied orthonormal states: S positive, C^+ S C = 1 for each spin, electron number from the occupations alone
ortho = psi.copy()
smin = np.inf
for s in (0, 1):
    c = psi[:, SP == s]
    pr = [np.conj(TI * np.exp(-1j * K @ p)[:, None]).T for p in pos]
    gram = np.conj(c).T @ c + sum(np.conj(q @ c).T @ dS[a] @ (q @ c) for a, q in enumerate(pr))
    ortho[:, SP == s] = c @ np.linalg.inv(np.linalg.cholesky(gram)).conj().T
smat = np.eye(sel.size) + sum(np.conj(q).T @ dS[a] @ q for a, q in enumerate(pr))
check("S is positive definite", -np.linalg.eigvalsh(smat)[0], 0.0)
for s in (0, 1):
    c = ortho[:, SP == s]
    gram = np.conj(c).T @ c + sum(np.conj(q @ c).T @ dS[a] @ (q @ c) for a, q in enumerate(pr))
    check(f"C^+ S C = 1, spin {s}", np.max(abs(gram - np.eye(c.shape[1]))), 1e-12)
f_saved, Q0_saved = f, Q0
f = np.array([1.0, 0.7, 0.3])                         # admissible for one k point and one spin each
Q0 = [-np.eye(9)[0] * (NC[a][0].real + x) / np.sqrt(4 * np.pi) for a, x in enumerate((1.2, 0.8))]   # nuclei: 2 electrons
check("augmented: electron number of orthonormal states", abs(state(ortho, pos, True)[7][0].real * vol - 2), 1e-12)
check("separate: neutral for orthonormal states", abs(state(ortho, pos, False)[7][0]) * vol, 1e-12)
f, Q0 = f_saved, Q0_saved


def nonlocal_and_local(c, v):
    """V c + sum_a p (int V Q) p^+ c for a potential v on the grid: the part of H that depends on V (augmented form)."""
    vG, out = toG(v), []
    for n in range(c.shape[1]):
        box = np.zeros(N ** 3, complex)
        box[sel] = c[:, n]
        out.append(toG(v * toR(box))[sel])
    out = np.stack(out, 1)
    for a, q in enumerate(pr):
        pc = np.exp(-1j * G @ pos[a]) * KEEP
        d = DEL[a] @ np.array([np.sum(np.conj(vG) * GF[:, L] * pc).real for L in range(9)])
        out = out + np.conj(q).T @ (d @ (q @ c))
    return out


vt = np.cos(ints @ np.array([1, 2, 0]) * 2 * np.pi / N) * 0.4
shift = nonlocal_and_local(ortho, vt + 0.37) - nonlocal_and_local(ortho, vt)
check("augmented: H[V + c] - H[V] = c S on a block", np.max(abs(shift - 0.37 * smat @ ortho)), 1e-12)
check("adding a constant to V changes D by the constant times q",
      max(np.max(abs(DEL[a] @ np.eye(9)[0] * GF[0, 0].real - dS[a])) for a in range(nat)), 1e-12)

for name, aug in (("separate", False), ("augmented", True)):
    ph, u, P, rho, Q, xc, nl, rg = state(psi, pos, aug)
    n, m = xc[0] + xc[1], xc[0] - xc[1]
    vH = np.where(G2 > 0, 4 * np.pi * rg / G2s, 0)
    vb = sum(toR(VB[a] * ph[a]).real for a in range(nat)) / vol
    vxc = [2 * X2 * n + 3 * X3 * n ** 2 + X4 * (m ** 2 + 2 * SG[s] * m * n) for s in (0, 1)]
    veff = [toR(vH).real + vb + vxc[s] for s in (0, 1)]
    vcx = toG((vxc[0] + vxc[1]) / 2)                  # XC potential averaged over spin
    vcf = toG((veff[0] + veff[1]) / 2)
    vcore, vwrong = (vcx, vcf) if aug else (vcf, vcx)
    vQ = [toG(veff[s]) if aug else vH for s in (0, 1)]  # potential seen by the compensation charge
    dH = []
    for a in range(nat):
        t, d = rho[a][0] + rho[a][1], rho[a][0] - rho[a][1]
        dH.append([DEL[a] @ np.array([np.sum(np.conj(vQ[s]) * GF[:, L] * ph[a]).real for L in range(9)]) + BB[a]
                   + 2 * np.einsum("ijkl,kl->ij", CC[a], t) + 2 * SG[s] * np.einsum("ijkl,kl->ij", CM[a], d) for s in (0, 1)])
    hpsi = np.sum(K * K, 1)[:, None] / 2 * psi + np.stack([toG(veff[SP[n]] * u[:, n])[sel] for n in range(nb)], 1)
    for a in range(nat):
        t = TI * np.exp(-1j * K @ pos[a])[:, None]
        hpsi = hpsi + np.stack([t @ (dH[a][SP[n]] @ P[a][:, n]) for n in range(nb)], 1)
    d = rng.normal(size=psi.shape) + 1j * rng.normal(size=psi.shape)
    d /= np.linalg.norm(d)
    h = 1e-4
    fd = (energy(psi + h * d, pos, aug) - energy(psi - h * d, pos, aug)) / 2 / h
    check(f"{name}: H psi is the derivative of E, two spins", abs(fd - 2 * np.sum(f * np.sum(np.conj(d) * hpsi, 0)).real), 1e-6)

    def lagr(x):
        return energy(psi, x, aug) - np.sum(f * eps * (norm(psi, x) - 1))

    for a in range(nat):
        # moved charges in their potentials, density in the moved local potential
        s0 = np.conj(toG(nl)) * VB[a] + sum(np.conj(vQ[s]) * (GF @ Q[a][s]) for s in (0, 1))
        if not aug:
            s0 = s0 + np.conj(vH) * (GF @ Q0[a])
        F, bad = [-np.sum(((s0 + np.conj(v) * NC[a]) * ph[a])[:, None] * (-1j * G), 0).real for v in (vcore, vwrong)]
        t = TI * np.exp(-1j * K @ pos[a])[:, None]
        num, kb = np.zeros(3), np.zeros(3)
        for x in range(3):
            dP = np.conj(-1j * K[:, x][:, None] * t).T @ psi
            for n in range(nb):
                kb[x] -= 2 * f[n] * (np.conj(dP[:, n]) @ (dH[a][SP[n]] - eps[n] * dS[a]) @ P[a][:, n]).real
            dp = np.zeros((nat, 3))
            dp[a, x] = 1e-4
            num[x] = -(lagr(pos + dp) - lagr(pos - dp)) / 2e-4
        check(f"{name}: force on atom {a}, two spins", np.max(abs(F + kb - num)), 1e-6)
        check(f"{name}: the other core potential is detected, atom {a}", 1e-4 / np.max(abs(bad + kb - num)), 1.0)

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
