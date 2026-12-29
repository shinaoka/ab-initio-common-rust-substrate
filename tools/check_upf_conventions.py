#!/usr/bin/env python3
"""Check the UPF v2 PAW conventions of methods/paw/modules/datasets.md on a real file.

The file is not part of this repository. Example:
  curl -O https://pseudopotentials.quantum-espresso.org/upf_files/Si.pbe-n-kjpaw_psl.1.0.0.UPF
  uv run --no-build --with numpy tools/check_upf_conventions.py Si.pbe-n-kjpaw_psl.1.0.0.UPF
"""
import re
import sys

import numpy as np

txt = open(sys.argv[1], errors="replace").read()
ok = True


def check(name, err, tol):
    global ok
    good = err < tol
    ok &= good
    print(f"{'OK ' if good else 'NG '} {name}: {err:.2e} (tol {tol:.0e})")


def node(tag):
    m = re.search(rf"<{re.escape(tag)}(\s[^>]*)?>(.*?)</{re.escape(tag)}>", txt, re.S)
    attr = dict(re.findall(r'(\w+)="\s*([^"]*?)\s*"', m.group(1) or ""))
    body = m.group(2)
    return attr, (np.array(body.split(), float) if "<" not in body else None)


head = dict(re.findall(r'(\w+)="\s*([^"]*?)\s*"', re.search(r"<PP_HEADER(.*?)/>", txt, re.S).group(1)))
nb, zval = int(head["number_of_proj"]), float(head["z_valence"])
r, rab = node("PP_R")[1], node("PP_RAB")[1]
aug = node("PP_AUGMENTATION")[0]
icut = int(aug["cutoff_r_index"])


def integ(f, n=None):
    """Simpson rule on the index variable (odd number of points)."""
    n = len(f) if n is None else n
    n -= 1 - n % 2
    w = np.ones(n) * 2 / 3
    w[1::2] = 4 / 3
    w[0] = w[-1] = 1 / 3
    return np.sum(w * f[:n] * rab[:n])


beta = [node(f"PP_BETA.{i + 1}") for i in range(nb)]
l = [int(b[0]["angular_momentum"]) for b in beta]
ae = [node(f"PP_AEWFC.{i + 1}")[1] for i in range(nb)]
ps = [node(f"PP_PSWFC.{i + 1}")[1] for i in range(nb)]
same = [(i, j) for i in range(nb) for j in range(nb) if l[i] == l[j]]
check("PP_BETA, PP_PSWFC are r*beta, r*phi~: <beta_i|phi~_j> = delta_ij",
      max(abs(integ(beta[i][1] * ps[j], int(beta[i][0]["cutoff_radius_index"])) - (i == j)) for i, j in same), 1e-3)
Q = node("PP_Q")[1].reshape(nb, nb)
up = [(i, j) for i, j in same if i <= j]
qijl = {(i, j, L): node(f"PP_QIJL.{i + 1}.{j + 1}.{L}")[1] for i in range(nb) for j in range(i, nb)
        for L in range(abs(l[i] - l[j]), l[i] + l[j] + 1, 2)}
check("PP_QIJL.i.j.0 is r^2 Q_ij: its integral is PP_Q",
      max(abs(integ(qijl[i, j, 0]) - Q[i, j]) for i, j in up), 1e-4)
check("PP_Q = <phi_i|phi_j> - <phi~_i|phi~_j> inside cutoff_r_index",
      max(abs(integ(ae[i] * ae[j] - ps[i] * ps[j], icut) - Q[i, j]) for i, j in up), 1e-3)
check("PP_QIJL carries the multipole of the AE-PS difference (all l)",
      max(abs(integ(r ** L * (qijl[i, j, L] - ae[i] * ae[j] + ps[i] * ps[j]), icut)) for i, j, L in qijl), 1e-2)
check("PP_RHOATOM is 4 pi r^2 rho: integral = z_valence", abs(integ(node("PP_RHOATOM")[1]) - zval), 1e-2)
vloc = node("PP_LOCAL")[1]
k = np.searchsorted(r, 8.0)
# Strict 1e-6 check for the reference silicon file to verify Ry units;
# the general reader rule (1e-6 warning, 1e-3 error) is in datasets.md.
check("PP_LOCAL is in Ry: r V -> -2 z_valence", abs(r[k] * vloc[k] + 2 * zval), 1e-6)
_, nlcc = node("PP_NLCC")
_, aenlcc = node("PP_AE_NLCC")
print(f"    element {head['element']}, l = {l}, shape = {aug['shape']}, q_with_l = {aug['q_with_l']}")
print(f"    4 pi int r^2 PP_AE_NLCC = {4 * np.pi * integ(r * r * aenlcc):.6f} (core electrons)")
print(f"    4 pi int r^2 PP_NLCC    = {4 * np.pi * integ(r * r * nlcc):.6f} (pseudo core)")
print("ALL OK" if ok else "FAILED")
sys.exit(0 if ok else 1)
