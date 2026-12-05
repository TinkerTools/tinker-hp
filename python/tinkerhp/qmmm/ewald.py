"""Ewald sums for the far field of periodic QM/MM (atomic units, orthorhombic box).

The QM region is represented by atomic multipoles M_i = (q_i, mu_i, Theta_i)
at its nuclei (charge including the nucleus, dipole, traceless quadrupole
Theta = 1/2 (3 rr - r^2 I)). psi(R) is the Ewald potential of a unit charge
at distance R, its periodic images and its neutralizing background, minus
the bare Coulomb 1/R of the pairs that the QM code treats explicitly. The
background term -pi/(V eta^2) makes psi independent of eta; pyscf.qmmm.pbc
leaves it out, which only matters for a charged QM region.

- qm_image_matrix / qm_image_gradient: interaction of the QM multipoles
  with their own images, E = 1/2 M.H.M, with the blocks of pyscf.qmmm.pbc
  (charge-charge, charge-dipole, dipole-dipole, charge-quadrupole)
- mm_far_potential / far_mm_potential: far field of the MM charges and
  multipoles at the QM atoms, V = (phi, grad phi, grad grad phi / 3), and
  that of the QM multipoles at the MM sites, which gives the gradient of
  E = sum_i V_i.M_i with respect to them. Reference implementation of what
  Tinker-HP computes with PME.
- near_weights: the weights w of the near MM sites, which the QM code sees
  directly scaled by w; psi subtracts w times their bare Coulomb, so that a
  site goes smoothly from the exact treatment (w = 1) to the far field
  (w = 0) through a switching shell.

Multipole arrays (n, 10) hold q, mu, theta (xx yy zz xy xz yz); potentials
(n, 20) the potential and its derivatives up to the third in the order of
tinkerhp.qmmm.engine.DERIVATIVES.
"""
from collections import namedtuple

import numpy as np
from scipy.special import erfc

from .engine import DERIVATIVES, unpack_derivatives

_IMAGES = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)],
                   dtype=float)
_EYE = np.eye(3)


def _radial(r, eta, nmax):
    """B_n(r), n = 0..nmax, of erfc(eta r)/r (bare 1/r for eta = 0): the
    derivatives are T1 = -R B1, T2 = RR B2 - I B1, T3 = -RRR B3 + (IR) B2."""
    B = [erfc(eta * r) / r]
    g = np.exp(-(eta * r) ** 2) / (eta * np.sqrt(np.pi)) if eta > 0 else 0.0
    for n in range(1, nmax + 1):
        B.append(((2 * n - 1) * B[-1] + (2 * eta ** 2) ** n * g) / r ** 2)
    return B


def _tensors(R, B, order):
    """Derivative tensors T0..T(order) of a radial function, R: (..., 3)."""
    T = [B[0]]
    if order >= 1:
        T.append(-R * B[1][..., None])
    if order >= 2:
        T.append(np.einsum("...a,...b->...ab", R, R) * B[2][..., None, None]
                 - _EYE * B[1][..., None, None])
    if order >= 3:
        IR = (np.einsum("ab,...c->...abc", _EYE, R) + np.einsum("ac,...b->...abc", _EYE, R)
              + np.einsum("bc,...a->...abc", _EYE, R))
        T.append(-np.einsum("...a,...b,...c->...abc", R, R, R) * B[3][..., None, None, None]
                 + IR * B[2][..., None, None, None])
    return T


def _kvectors(box, eta, tol=1e-14):
    """Reciprocal vectors k != 0 and the weights 4 pi/V exp(-k^2/4 eta^2)/k^2."""
    kmax = 2 * eta * np.sqrt(-np.log(tol))
    n = np.ceil(kmax * np.asarray(box) / (2 * np.pi)).astype(int)
    grid = np.stack(np.meshgrid(*[np.arange(-m, m + 1) for m in n], indexing="ij"), -1)
    k = grid.reshape(-1, 3) * (2 * np.pi / np.asarray(box))
    k2 = np.einsum("ka,ka->k", k, k)
    keep = (k2 > 0) & (k2 <= kmax ** 2)
    k, k2 = k[keep], k2[keep]
    return k, 4 * np.pi / np.prod(box) * np.exp(-k2 / (4 * eta ** 2)) / k2


def _ik_powers(k, order):
    """(ik)^n tensors, n = 0..order, shape (nk, 3, ...)."""
    out = [np.ones(len(k), dtype=complex)]
    if order >= 1:
        out.append(1j * k)
    if order >= 2:
        out.append(-np.einsum("ka,kb->kab", k, k).astype(complex))
    if order >= 3:
        out.append(-1j * np.einsum("ka,kb,kc->kabc", k, k, k))
    return out


def pair_kernel(R, box, eta, bare, order=3):
    """Derivatives (order 0..3) of psi for displacements R (P, 3).

    Sums erfc over the 27 nearest cells and the reciprocal space; bare (P,)
    marks the pairs whose central-cell bare Coulomb is subtracted. R = 0 is
    the self term (images, reciprocal space and the erf limit).
    """
    R = np.atleast_2d(R)
    L = _IMAGES * np.asarray(box)
    T = [np.zeros((len(R),) + (3,) * n) for n in range(order + 1)]
    RL = R[None, :, :] - L[:, None, :]                      # (27, P, 3)
    r = np.linalg.norm(RL, axis=-1)
    zero = r < 1e-12
    r_safe = np.where(zero, 1.0, r)
    for n, t in enumerate(_tensors(RL, _radial(r_safe, eta, order), order)):
        t = np.where(zero.reshape(zero.shape + (1,) * n), 0.0, t)
        T[n] += t.sum(axis=0)
    # bare Coulomb of the pairs in the central cell (L = 0 is image 13)
    r0 = np.linalg.norm(R, axis=-1)
    sub = np.asarray(bare, dtype=bool) & (r0 > 1e-12)
    if sub.any():
        for n, t in enumerate(_tensors(R[sub], _radial(r0[sub], 0.0, order), order)):
            T[n][sub] -= t
    # self term: limit of (erfc - 1)/r = -erf(eta r)/r at r = 0
    self_ = r0 <= 1e-12
    if self_.any():
        T[0][self_] -= 2 * eta / np.sqrt(np.pi)
        if order >= 2:
            T[2][self_] += 4 * eta ** 3 / (3 * np.sqrt(np.pi)) * _EYE
    T[0] -= np.pi / (np.prod(box) * eta ** 2)
    k, w = _kvectors(box, eta)
    phase = np.exp(1j * R @ k.T) * w                        # (P, nk)
    for n, ikn in enumerate(_ik_powers(k, order)):
        T[n] += np.real(np.tensordot(phase, ikn, axes=(1, 0)))
    return T


def qm_image_matrix(coords, box, eta):
    """Blocks (H00, H01, H11, H02) of pyscf.qmmm.pbc for QM atoms coords (nqm, 3)."""
    n = len(coords)
    R = (coords[:, None, :] - coords[None, :, :]).reshape(-1, 3)
    T = pair_kernel(R, box, eta, np.ones(len(R), bool), order=2)
    T = [t.reshape((n, n) + t.shape[1:]) for t in T]
    return T[0], -T[1], -T[2], T[2] / 3


def qm_image_energy(H, M):
    q, mu, theta = M
    return (0.5 * q @ H[0] @ q + np.einsum("i,ija,ja->", q, H[1], mu)
            + 0.5 * np.einsum("ia,ijab,jb->", mu, H[2], mu)
            + np.einsum("i,ijab,jab->", q, H[3], theta))


def qm_image_potential(H, M):
    """Potential (V0, V1, V2) of the QM images at the QM atoms, i.e. dE/dM."""
    q, mu, theta = M
    v0 = H[0] @ q + np.einsum("ija,ja->i", H[1], mu) + np.einsum("ijab,jab->i", H[3], theta)
    v1 = np.einsum("ija,i->ja", H[1], q) + np.einsum("ijab,jb->ia", H[2], mu)
    v2 = np.einsum("ijab,j->iab", H[3], q)
    return v0, v1, v2


def qm_image_gradient(coords, M, box, eta):
    """Gradient of qm_image_energy with respect to the QM atoms, at fixed M."""
    q, mu, theta = M
    n = len(coords)
    R = (coords[:, None, :] - coords[None, :, :]).reshape(-1, 3)
    T = pair_kernel(R, box, eta, np.ones(len(R), bool), order=3)
    T1, T2, T3 = [t.reshape((n, n) + t.shape[1:]) for t in T[1:]]
    # E = sum_ij 1/2 qi qj psi - qi muj.T1 - 1/2 mui.T2.muj + qi T2:Thetaj/3, at R = ri - rj
    dR = (0.5 * np.einsum("i,j,ijx->ijx", q, q, T1)
          - np.einsum("i,ijxa,ja->ijx", q, T2, mu)
          - 0.5 * np.einsum("ia,ijxab,jb->ijx", mu, T3, mu)
          + np.einsum("i,ijxab,jab->ijx", q, T3, theta) / 3)
    return dR.sum(axis=1) - dR.sum(axis=0)


def switch(r, rcut, width):
    """Quintic switch (the taper of Tinker) from 1 at rcut - width to 0 at
    rcut, and its derivative; a step at rcut for width 0."""
    r = np.asarray(r, dtype=float)
    if width <= 0.0:
        return (r <= rcut).astype(float), np.zeros_like(r)
    x = np.clip((r - (rcut - width)) / width, 0.0, 1.0)
    s = 1.0 - x ** 3 * (10.0 - 15.0 * x + 6.0 * x ** 2)
    ds = -30.0 * x ** 2 * (1.0 - x) ** 2 / width
    return s, ds


# shell: indices (into the MM sites) of those with 0 < w < 1; site: dw/dx
# of each (ns, 3); qm: dw/dx of the QM atoms (ns, nqm, 3)
SwitchGradient = namedtuple("SwitchGradient", ["shell", "site", "qm"])


def near_weights(qm_coords, mm_coords, box, rcut, width=0.0, cutoff="center"):
    """MM coordinates moved to their minimum image around the QM centre, the
    weights w (nmm,) of the near sites (0 for the far ones) and their
    derivatives (SwitchGradient).

    cutoff "center": w = s(|r - c|), c the mean QM position; "atoms": w = 1 -
    prod_A (1 - s(|r - r_A|)) over the QM atoms, a smooth union of spheres.
    s is the switch from 1 at rcut - width to 0 at rcut.
    """
    qm_coords = np.asarray(qm_coords, dtype=float)
    center = qm_coords.mean(axis=0)
    box = np.asarray(box)
    d = mm_coords - center
    d -= np.round(d / box) * box
    coords = center + d
    nqm = len(qm_coords)
    if cutoff == "center":
        r = np.linalg.norm(d, axis=-1)
        w, dw = switch(r, rcut, width)
        shell = np.flatnonzero((w > 0) & (w < 1))
        u = d[shell] / r[shell, None]
        site = dw[shell, None] * u
        qm = np.broadcast_to(-site[:, None, :] / nqm, (len(shell), nqm, 3)).copy()
    elif cutoff == "atoms":
        dA = coords[:, None, :] - qm_coords[None, :, :]          # (nmm, nqm, 3)
        rA = np.linalg.norm(dA, axis=-1)
        sA, dsA = switch(rA, rcut, width)
        w = 1.0 - np.prod(1.0 - sA, axis=1)
        shell = np.flatnonzero((w > 0) & (w < 1))
        # dw/dr_A = s'_A prod_(B != A) (1 - s_B)
        others = np.stack([np.prod(np.delete(1.0 - sA[shell], a, axis=1), axis=1)
                           for a in range(nqm)], axis=1) if len(shell) else np.zeros((0, nqm))
        g = (dsA[shell] * others)[..., None] * dA[shell] / rA[shell, :, None]
        site = g.sum(axis=1)
        qm = -g
    else:
        raise ValueError("cutoff must be 'center' or 'atoms'")
    return coords, w, SwitchGradient(shell, site, qm)


_POWERS = [tuple(idx.count(a) for a in range(3)) for idx in DERIVATIVES]
_D2 = DERIVATIVES[4:10]


def multipole_array(q, mu=None, theta=None):
    """(n, 10) multipoles from charges (n,), dipoles (n, 3), Theta (n, 3, 3)."""
    q = np.asarray(q, dtype=float)
    out = np.zeros((len(q), 10))
    out[:, 0] = q
    if mu is not None:
        out[:, 1:4] = mu
    if theta is not None:
        for l, (a, b) in enumerate(_D2):
            out[:, 4 + l] = np.asarray(theta)[:, a, b]
    return out


def _hermite(R, eta, order):
    """Derivatives d^(t,u,v) of erfc(eta r)/r at R (P, 3), t+u+v <= order, by
    the Hermite recursion R^n_(t+1,u,v) = x R^n+1_(t,u,v) + t R^n+1_(t-1,u,v)."""
    B = _radial(np.linalg.norm(R, axis=-1), eta, order)
    H = {(n, 0, 0, 0): (-1) ** n * B[n] for n in range(order + 1)}
    for L in range(1, order + 1):
        for n in range(order - L + 1):
            for t in range(L + 1):
                for u in range(L - t + 1):
                    v = L - t - u
                    p, a = ([t, u, v], 0) if t else (([t, u, v], 1) if u else ([t, u, v], 2))
                    p[a] -= 1
                    val = R[:, a] * H[(n + 1,) + tuple(p)]
                    if p[a] > 0:
                        p[a] -= 1
                        val = val + (p[a] + 1) * H[(n + 1,) + tuple(p)]
                    H[(n, t, u, v)] = val
    return {k[1:]: h for k, h in H.items() if k[0] == 0}


def _field(R, mult, eta):
    """(P, 20) potential at R (P, 3) of the multipoles mult (P, 10) at the
    origin: phi = q F - mu.dF + Theta:ddF/3, F = erfc(eta r)/r."""
    H = _hermite(R, eta, 5)
    out = np.zeros((len(R), 20))
    for l, (t, u, v) in enumerate(_POWERS):
        out[:, l] = (mult[:, 0] * H[(t, u, v)] - mult[:, 1] * H[(t + 1, u, v)]
                     - mult[:, 2] * H[(t, u + 1, v)] - mult[:, 3] * H[(t, u, v + 1)]
                     + (mult[:, 4] * H[(t + 2, u, v)] + mult[:, 5] * H[(t, u + 2, v)]
                        + mult[:, 6] * H[(t, u, v + 2)]
                        + 2 * (mult[:, 7] * H[(t + 1, u + 1, v)] + mult[:, 8] * H[(t + 1, u, v + 1)]
                               + mult[:, 9] * H[(t, u + 1, v + 1)])) / 3)
    return out


def _ewald_field(targets, sources, mult, bare, box, eta):
    """(nt, 20) Ewald potential at targets of the multipoles mult at sources,
    minus the bare Coulomb of the pairs in the central cell times their
    weight bare (nt, ns)."""
    nt, ns = len(targets), len(sources)
    R = (targets[:, None, :] - sources[None, :, :]).reshape(-1, 3)
    M = np.broadcast_to(mult[None], (nt, ns, 10)).reshape(-1, 10)
    out = np.zeros((nt * ns, 20))
    for l in _IMAGES * np.asarray(box):
        out += _field(R - l, M, eta)
    wb = np.asarray(bare, dtype=float).ravel()
    sub = wb != 0
    out[sub] -= wb[sub, None] * _field(R[sub], M[sub], 0.0)
    out = out.reshape(nt, ns, 20).sum(axis=1)
    out[:, 0] -= np.pi / (np.prod(box) * eta ** 2) * np.sum(mult[:, 0])
    k, w = _kvectors(box, eta)
    # structure factor: a source at r_j has e^(ik.(r - r_j)) (q - i k.mu - k.Theta.k/3)
    theta = np.zeros((ns, 3, 3))
    for l, (a, b) in enumerate(_D2):
        theta[:, a, b] = theta[:, b, a] = mult[:, 4 + l]
    P = mult[:, :1].T - 1j * k @ mult[:, 1:4].T - np.einsum("ka,jab,kb->kj", k, theta, k) / 3
    S = np.sum(P * np.exp(-1j * k @ sources.T), axis=1) * w        # (nk,)
    phase = np.exp(1j * targets @ k.T) * S                          # (nt, nk)
    for l, (t, u, v) in enumerate(_POWERS):
        ik = (1j * k[:, 0]) ** t * (1j * k[:, 1]) ** u * (1j * k[:, 2]) ** v
        out[:, l] += np.real(phase @ ik)
    return out


def mm_far_potential(qm_coords, mm_coords, mm_mult, w, box, eta):
    """U_n, n = 0..3, the far potential of the MM sites at the QM atoms and its
    derivatives, as tensors. mm_mult: charges (nmm,) or multipoles (nmm, 10);
    mm_coords and the weights w (nmm,) as given by near_weights. V = (U0, U1,
    U2/3) acts on the QM multipoles."""
    mm_mult = np.asarray(mm_mult, dtype=float)
    if mm_mult.ndim == 1:
        mm_mult = multipole_array(mm_mult)
    bare = np.broadcast_to(np.asarray(w, dtype=float)[None, :], (len(qm_coords), len(mm_coords)))
    return unpack_derivatives(_ewald_field(qm_coords, mm_coords, mm_mult, bare, box, eta))


def far_mm_potential(qm_coords, M, mm_coords, w, box, eta):
    """(nmm, 20) far potential of the QM multipoles M = (q, mu, Theta) at the MM
    sites: the gradient of sum_i V_i.M_i with respect to an MM site, at fixed
    weights, is that of its multipole in this potential."""
    bare = np.broadcast_to(np.asarray(w, dtype=float)[:, None], (len(mm_coords), len(qm_coords)))
    return _ewald_field(mm_coords, qm_coords, multipole_array(*M), bare, box, eta)


def bare_mm_potential(qm_coords, M, mm_coords):
    """(nmm, 20) bare Coulomb potential of the QM multipoles M at the MM sites
    (the part of psi that the weights scale)."""
    nt, ns = len(mm_coords), len(qm_coords)
    R = (np.asarray(mm_coords)[:, None, :] - qm_coords[None, :, :]).reshape(-1, 3)
    mult = np.broadcast_to(multipole_array(*M)[None], (nt, ns, 10)).reshape(-1, 10)
    return _field(R, mult, 0.0).reshape(nt, ns, 20).sum(axis=1)


def site_energy(mult, pot):
    """(n,) energy of the multipoles mult (n, 10) in the potentials pot (n, 20):
    q phi + mu.grad phi + Theta:grad grad phi / 3."""
    mult = np.asarray(mult)
    pot = np.asarray(pot)
    return (mult[:, 0] * pot[:, 0] + np.einsum("ia,ia->i", mult[:, 1:4], pot[:, 1:4])
            + (np.einsum("ia,ia->i", mult[:, 4:7], pot[:, 4:7])
               + 2 * np.einsum("ia,ia->i", mult[:, 7:10], pot[:, 7:10])) / 3)


def far_qm_gradient(U, M):
    """Explicit gradient of sum_i V_i.M_i with respect to the QM atoms, at fixed M."""
    q, mu, theta = M
    return (q[:, None] * U[1] + np.einsum("iab,ib->ia", U[2], mu)
            + np.einsum("iabc,ibc->ia", U[3], theta) / 3)
