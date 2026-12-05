"""QM/MM energy and gradient from a Tinker-HP Simulation and a QM engine."""
import contextlib
import inspect
import warnings

import numpy as np

from . import ewald
from .engine import DERIVATIVES, FarField, MMSites, QMEngine, unpack_derivatives

# xx yy zz xy xz yz: the quadrupole components of Simulation.mm_multipoles
_D2 = DERIVATIVES[4:10]
_ORDER = np.array([len(idx) for idx in DERIVATIVES])
# kcal/mol to g/mol A^2/ps^2 (Tinker-HP's convert)
_CONVERT = 418.4
# a starting box this close (relative) to the smallest one QM/MM accepts gets a warning
_BOX_MARGIN = 0.05
# X-H bond lengths (A) placing the link atoms, by atomic number of the QM atom
_LINK_BOND = {6: 1.09, 7: 1.01, 8: 0.96, 14: 1.48, 15: 1.42, 16: 1.34}


class _Links:
    """Link atoms on the bonds Q1-M1 that cross the boundary of the QM region:
    R_L = R_Q1 + g (R_M1 - R_Q1). The QM region does not see M1 (neither its
    permanent moments nor its induced dipole), whose charge is spread over
    its MM neighbours M2 (redistributed charge)."""

    def __init__(self, sim, qm, overrides=None):
        overrides = dict(overrides or {})
        isqm = np.zeros(sim.n_atoms, dtype=bool)
        isqm[qm] = True
        ib, r0 = sim.bonds()
        ib = ib - 1
        cut = isqm[ib[:, 0]] != isqm[ib[:, 1]]
        if np.any(cut) and not sim.qm_covalent:
            raise ValueError("bonds cross the QM region: set_qm_atoms(..., covalent=True)")
        neighbours = [[] for _ in range(sim.n_atoms)]
        for a, b in ib:
            neighbours[a].append(b)
            neighbours[b].append(a)
        numbers = sim.atomic_numbers
        self.q1, self.m1, self.g, self.numbers, self.m2 = [], [], [], [], []
        for (a, b), r in zip(ib[cut], r0[cut]):
            q1, m1 = (a, b) if isqm[a] else (b, a)
            if sum(isqm[k] for k in neighbours[m1]) > 1:
                raise ValueError(f"MM atom {m1 + 1} is bonded to several QM atoms")
            m2 = [k for k in neighbours[m1] if not isqm[k]]
            if not m2:
                raise ValueError(f"MM atom {m1 + 1} at the boundary has no MM neighbour "
                                 "to take its charge")
            o = overrides.pop((q1 + 1, m1 + 1), {})
            g = o.get("g")
            if g is None:
                d = _LINK_BOND.get(int(numbers[q1]))
                if d is None or r <= 0:
                    raise ValueError(f"no default link atom on the bond {q1 + 1}-{m1 + 1}: "
                                     "give its g in links")
                g = d / r
            self.q1.append(q1)
            self.m1.append(m1)
            self.g.append(float(g))
            self.numbers.append(int(o.get("element", 1)))
            self.m2.append(m2)
        if overrides:
            raise ValueError(f"links: no boundary bond {sorted(overrides)}")
        self.q1 = np.array(self.q1, dtype=int)
        self.m1 = np.array(self.m1, dtype=int)
        self.g = np.array(self.g)
        self.numbers = np.array(self.numbers, dtype=int)

    def __len__(self):
        return len(self.q1)

    def positions(self, pos):
        """(L, 3) positions of the link atoms from those of all the atoms."""
        return pos[self.q1] + self.g[:, None] * (pos[self.m1] - pos[self.q1])

    def fold(self, grad, g_link):
        """Add the gradient (L, 3) of the link atoms to grad (N, 3)."""
        np.add.at(grad, self.q1, (1 - self.g)[:, None] * g_link)
        np.add.at(grad, self.m1, self.g[:, None] * g_link)

    def m2_atoms(self):
        return sorted({k for m2 in self.m2 for k in m2})

    def redistributed(self, charges):
        """Charge added to each atom (N,) by spreading those of the M1 atoms
        (charges (N,)) over their M2 neighbours."""
        delta = np.zeros(len(charges))
        for m1, m2 in zip(self.m1, self.m2):
            delta[m2] += charges[m1] / len(m2)
        return delta


class QMMM:
    """Electrostatic embedding QM/MM, with MM point charges or multipoles.

    sim: an initialized Simulation whose QM region was set with
    set_qm_atoms(); engine: a QMEngine. The QM engine only runs on MPI rank 0,
    its results are broadcast; all the methods are collective.

    With an Ewald coefficient of 0 (no reciprocal space) the run is treated
    as non-periodic: the QM region sees all the MM sites directly. Otherwise
    the MM sites within rcut (A) of the QM centre (cutoff="center") or of
    any QM atom (cutoff="atoms") are near sites, seen directly at their
    minimum image around the centre, and the others, as well as the
    periodic images of the QM region, act through Ewald sums on atomic
    multipoles of the QM region (tinkerhp.qmmm.engine). In a shell of width
    switch (A) inside rcut, a site goes smoothly from one treatment to the
    other: the QM region sees it scaled by a weight w and the far field
    has the rest (tinkerhp.qmmm.ewald.near_weights), so that the energy is
    smooth when sites cross rcut; switch=0 is a sharp cutoff. The far field
    of the MM sites comes from the PME of Tinker-HP (far="tinker"), or from
    the exact numpy Ewald sums of tinkerhp.qmmm.ewald (far="numpy", a slow
    reference).

    The QM region sees the MM multipoles scaled by coulomb/(hartree*bohr),
    so that the QM-MM electrostatics use the electrostatic constant of the
    force field, like the MM-MM ones.

    Covalent boundaries (sim.set_qm_atoms(..., covalent=True)): every bond
    Q1-M1 from a QM atom to an MM atom gets a link atom, a hydrogen at
    R_Q1 + g (R_M1 - R_Q1) with g = d(Q1-H)/r0(Q1-M1), r0 the equilibrium
    length of the force field and d a standard X-H length; links={(q1, m1):
    dict(g=..., element=...)} (1-indexed atoms) overrides them. The QM
    engine sees the link atoms as QM atoms, and their gradient goes to Q1
    and M1. The QM region does not see M1: its charge is spread over its MM
    neighbours M2, its dipole and quadrupole are dropped and its induced
    dipole is not coupled to the QM region (the MM-MM terms keep the force
    field values). In periodic runs, M1 and M2 must be near sites outside
    the switching shell.

    Constant pressure: only the Monte Carlo barostat (its energies need no
    virial). The box is read at each evaluation; trial boxes smaller than
    QM/MM accepts (2 rcut, or 2 (rcut + the radius of the QM region around
    its centre) with cutoff="atoms") are rejected without evaluation.
    """

    def __init__(self, sim, engine: QMEngine, rcut: float = None, far: str = "tinker",
                 switch: float = 1.0, cutoff: str = "center", links: dict = None):
        if sim.qm_atoms is None:
            raise ValueError("no QM region: call sim.set_qm_atoms() before sim.initialize()")
        if far not in ("tinker", "numpy"):
            raise ValueError("far must be 'tinker' or 'numpy'")
        if cutoff not in ("center", "atoms"):
            raise ValueError("cutoff must be 'center' or 'atoms'")
        self.sim = sim
        self.engine = engine
        engine.share_cores(sim.n_procs)
        self.qm = sim.qm_atoms - 1
        self.links = _Links(sim, self.qm, links)
        self.far = far
        c = sim.coulomb_constants()
        self._coulomb = c["coulomb"]
        self._bohr = c["bohr"]
        self._hartree = c["hartree"]
        self._qscale = c["coulomb"] / (c["hartree"] * c["bohr"])
        self.periodic = sim.ewald_coefficient > 0.0
        self._box_limit = 0.0  # smallest box length (A) accepted, see _check_extent
        if self.periodic:
            box = sim.box
            if not box["orthogonal"]:
                raise NotImplementedError("periodic QM/MM needs an orthorhombic box")
            if rcut is None:
                raise ValueError("periodic QM/MM needs the radius rcut (A) of the near MM sites")
            if rcut >= 0.5 * min(box["lengths"]):
                raise ValueError("rcut must be smaller than half the box")
            if not 0.0 <= switch < rcut:
                raise ValueError("switch must be in [0, rcut)")
            self._read_box()
            self._eta = sim.ewald_coefficient * self._bohr
            self._rcut_a = rcut
            self._rcut = rcut / self._bohr
            self._switch_a = switch
            self.cutoff = cutoff
            # the positions of rank 0, so that all the ranks agree
            self._check_extent(sim.broadcast(self._qm_points(self._positions())))
        self.polarizable = bool(np.any(sim.polarizabilities() > 0))
        self._engine_gradient_flag = _takes_gradient(engine)
        self.last = None  # QMResult of the last evaluation (rank 0)
        self.last_delambdae = 0.0  # QM-MM part of dE/delambda of the last evaluation (kcal/mol)
        self._dipoles = None  # (mu_d + mu_p)/2 of the last solve (e A), every rank
        self._U_ind = None  # far potential of the dipoles at the QM atoms (au), rank 0

    def _positions(self):
        p = self.sim.positions
        return np.column_stack([p["x"], p["y"], p["z"]])

    def _qm_points(self, pos):
        """Positions (A) of the QM atoms, then of the link atoms."""
        return np.vstack([pos[self.qm], self.links.positions(pos)])

    def _far_potential_au(self, u):
        """Field derivatives of Tinker-HP (e/A^(n+1), unscaled charges) in atomic units."""
        U = unpack_derivatives(u)
        return [self._qscale * U[n] * self._bohr ** (n + 1) for n in range(4)]

    def _sites(self, pos, m):
        """MM sites in atomic units from positions (A) and multipoles (e A^n)."""
        s = self._qscale
        b = self._bohr
        if not np.any(m[:, 1:] != 0):
            return MMSites(pos / b, m[:, 0] * s)
        theta = np.zeros((len(m), 3, 3))
        for l, (i, j) in enumerate(_D2):
            theta[:, i, j] = theta[:, j, i] = m[:, 4 + l]
        return MMSites(pos / b, m[:, 0] * s, m[:, 1:4] * s / b, theta * s / b ** 2)

    def _induce(self, mm):
        """On rank 0: the induce callback of the engine for the MM sites mm
        (non-periodic), each call a collective solve of Tinker-HP (see
        _serve_induce)."""
        sim, b, s = self.sim, self._bohr, self._qscale

        def induce(field):
            sim.broadcast(np.ones(1))
            # the field of the QM region per unit MM charge, divided by the
            # electrostatic factor: e/A^2
            f = np.zeros((sim.n_atoms, 3))
            f[mm] = np.asarray(field) / b ** 2
            ud, up = sim.induce_dipoles(f)
            self._dipoles = 0.5 * (ud + up)
            return ud[mm] * s / b, up[mm] * s / b
        return induce

    def _induce_periodic(self, mm, qm, coords, w, near, center, w_all):
        """On rank 0: the periodic induce callback. The field at the MM sites
        is the exact one of the QM region at the near sites seen by the QM
        region (near, from the engine) times their weight w, plus the Ewald
        field of the QM multipoles minus w times its bare part; it returns,
        with the near dipoles (times w), the far potential of the dipoles at
        the QM atoms and the far part of the polarization energy."""
        sim, b, s = self.sim, self._bohr, self._qscale
        tinker = self.far == "tinker"
        links = self._link_args
        wn = w[near, None]

        def induce(field_near, M):
            sim.broadcast(np.ones(1))
            f_far = np.zeros((sim.n_atoms, 3))
            if tinker:
                th = np.asarray(M[2]) * b ** 2
                mult = np.column_stack([M[0], np.asarray(M[1]) * b]
                                       + [th[:, i, j] for i, j in _D2])
                f_far = -sim.qmmm_far_mm_potential(mult, center, w_all, links)[:, 1:4]
            else:
                pot = ewald.far_mm_potential(qm, M, coords, w, self._box, self._eta)
                f_far[mm] = -pot[:, 1:4] / b ** 2
            f = f_far.copy()
            f[mm[near]] += wn * np.asarray(field_near) / b ** 2
            ud, up = sim.induce_dipoles(f)
            mu = 0.5 * (ud + up)
            self._dipoles = mu
            if tinker:
                U = self._far_potential_au(
                    sim.qmmm_far_dipole_potential(mu, center, w_all, links))
            else:
                mult = ewald.multipole_array(np.zeros(len(mm)), mu[mm] * s / b)
                U = ewald.mm_far_potential(qm, coords, mult, w, self._box, self._eta)
            self._U_ind = U
            e_far = -0.5 * np.sum(ud * f_far) * self._coulomb / self._hartree
            return (wn * ud[mm[near]] * s / b, wn * up[mm[near]] * s / b,
                    (U[0], U[1], U[2] / 3), e_far)
        return induce

    def _serve_induce(self, center=None, w_all=None):
        """On the other ranks: take part in the collective calls of rank 0's
        induce until it is done."""
        sim = self.sim
        npt = len(self.qm) + len(self.links)
        tinker = self.periodic and self.far == "tinker"
        links = self._link_args
        while sim.broadcast(np.zeros(1))[0] == 1.0:
            if tinker:
                sim.qmmm_far_mm_potential(np.zeros((npt, 10)), center, w_all, links)
            ud, up = sim.induce_dipoles(np.zeros((sim.n_atoms, 3)))
            self._dipoles = 0.5 * (ud + up)
            if tinker:
                sim.qmmm_far_dipole_potential(self._dipoles, center, w_all, links)

    def _near(self, pos_qm, pos_mm):
        """Minimum images (A) of the MM sites around the QM centre, their
        weights and the derivatives of the weights (1/A)."""
        self._check_extent(pos_qm)
        return ewald.near_weights(pos_qm, pos_mm, self._box_a, self._rcut_a, self._switch_a,
                                  self.cutoff)

    def _read_box(self):
        """The current box (it changes under a barostat)."""
        box = self.sim.box
        if not box["orthogonal"]:
            raise NotImplementedError("periodic QM/MM needs an orthorhombic box")
        self._box_a = np.asarray(box["lengths"])
        self._box = self._box_a / self._bohr

    def _check_extent(self, pos_qm):
        """The near sites and the QM region must be closer to each other than
        to their periodic images. Sets the smallest box length accepted
        with this QM region, _box_limit."""
        r_qm = np.linalg.norm(pos_qm - pos_qm.mean(axis=0), axis=-1).max()
        if self.cutoff == "center" and r_qm >= self._rcut_a:
            raise ValueError("the QM region does not fit within rcut of its centre")
        reach = self._rcut_a + (r_qm if self.cutoff == "atoms" else 0.0)
        self._box_limit = 2.0 * reach
        if self.cutoff == "center" and reach >= 0.5 * self._box_a.min():
            raise ValueError("rcut must be smaller than half the box")
        if self.cutoff == "atoms" and reach >= 0.5 * self._box_a.min():
            raise ValueError("rcut plus the extent of the QM region must be smaller than "
                             "half the box")

    @staticmethod
    def _subset(mm, idx, charges, scale=None):
        """The MM sites idx with the given charges, the moments times scale."""
        def take(v):
            if v is None:
                return None
            v = np.asarray(v)[idx]
            if scale is None:
                return v
            return v * scale.reshape((-1,) + (1,) * (v.ndim - 1))
        q = charges[idx] if scale is None else charges[idx] * scale
        return MMSites(np.asarray(mm.coords)[idx], q, take(mm.dipoles), take(mm.quadrupoles))

    def _compute(self, gradient, *args, **kw):
        """engine.compute, asking for the energy alone (gradient=False) if the
        engine can."""
        if self._engine_gradient_flag:
            kw["gradient"] = gradient
        return self.engine.compute(*args, **kw)

    def _qm_step(self, numbers, qm, mm, u, mm_index, center, keep, delta, near_sites=None,
                 gradient=True):
        """On rank 0: QM energy (Hartree), gradient (Hartree/Bohr) of the QM
        points (QM and link atoms), potential derivatives (atomic units) at
        the MM sites mm_index (atoms), gradient (Hartree/Bohr) of the MM
        sites through the weights of the switch and the redistributed
        charges, and QM multipoles (atomic units, None without far field).
        keep: the sites the QM region sees (not the M1 atoms); delta: charges
        (au) added to the sites (redistributed charge). near_sites: (coords
        (A), w, SwitchGradient) of _near. gradient=False: the energy alone,
        the rest None."""
        charges = np.asarray(mm.charges) + delta
        pot = np.zeros((len(mm_index), 20))
        g_mm = np.zeros((len(mm_index), 3))
        if not self.periodic:
            seen = np.flatnonzero(keep)
            induce = self._induce(mm_index[seen]) if self.polarizable else None
            res = self._compute(gradient, numbers, qm, self._subset(mm, seen, charges),
                                induce=induce)
            self.last = res
            if not gradient:
                return res.energy, None, None, None, None
            pot[seen] = res.mm_potential
            # the redistributed charges in the potential of the QM region
            g_mm += delta[:, None] * pot[:, 1:4]
            return res.energy, res.gradient, pot, g_mm, None
        coords_a, w, sg = near_sites
        coords = coords_a / self._bohr
        boundary = ~keep | (delta != 0)
        if np.any(w[boundary] < 1):
            raise ValueError("the boundary atoms (M1 and their neighbours) must be near sites "
                             "outside the switching shell: increase rcut")
        near = np.flatnonzero((w > 0) & keep)
        if u is None:
            mult = ewald.multipole_array(mm.charges, mm.dipoles, mm.quadrupoles)
            U = ewald.mm_far_potential(qm, coords, mult, w, self._box, self._eta)
        else:
            U = self._far_potential_au(u)
        H = ewald.qm_image_matrix(qm, self._box, self._eta)
        # the radius around the centre that holds all the near sites
        r_hcore = self._rcut
        if self.cutoff == "atoms":
            r_hcore += np.linalg.norm(qm - qm.mean(axis=0), axis=-1).max()
        far = FarField((U[0], U[1], U[2] / 3), H, self._box, r_hcore)
        wn = w[near]
        induce = None
        if self.polarizable:
            induce = self._induce_periodic(mm_index, qm, coords, w, near, center, self._w_all)
        mm_near = mm._replace(coords=coords)
        res = self._compute(gradient, numbers, qm, self._subset(mm_near, near, charges, wn), far,
                            induce=induce)
        self.last = res
        M = res.multipoles
        if abs(np.sum(M[0])) > 1e-6:
            raise NotImplementedError("periodic QM/MM needs a neutral QM region")
        if not gradient:
            return res.energy, None, None, None, None
        if self.polarizable:
            U = [a + c for a, c in zip(U, self._U_ind)]
        g_qm = (res.gradient + ewald.far_qm_gradient(U, M)
                + ewald.qm_image_gradient(qm, M, self._box, self._eta))
        exact = np.zeros((len(coords), 20))
        exact[near] = res.mm_potential
        pot[near] = wn[:, None] * res.mm_potential
        if u is None:
            pot += ewald.far_mm_potential(qm, M, coords, w, self._box, self._eta)
        # the redistributed charges, at sites of weight 1, see the exact
        # potential only (the far field has the force field charges)
        g_mm += delta[:, None] * exact[:, 1:4]
        # the weights: dE/dw of a shell site is its interaction with the QM
        # region, exact minus through the bare QM multipoles, of its
        # permanent and induced (mu_d + mu_p)/2 moments
        if len(sg.shell):
            shell = sg.shell
            m = ewald.multipole_array(mm.charges[shell],
                                      None if mm.dipoles is None else mm.dipoles[shell],
                                      None if mm.quadrupoles is None else mm.quadrupoles[shell])
            if self.polarizable:
                m[:, 1:4] += self._dipoles[mm_index[shell]] * self._qscale / self._bohr
            dE = ewald.site_energy(m, exact[shell]
                                   - ewald.bare_mm_potential(qm, M, coords[shell]))
            g_mm[shell] += dE[:, None] * sg.site * self._bohr
            g_qm = g_qm + np.einsum("s,sax->ax", dE, sg.qm) * self._bohr
        return res.energy, g_qm, pot, g_mm, M

    # integrators whose forces do not all come from Tinker-HP's gradient
    _MULTIPLE_TIMESTEP = ("RESPA", "RESPA1", "BAOABRESPA", "BAOABRESPA1")

    def attach(self):
        """Make every energy and gradient of Tinker-HP (compute_energy*,
        minimize, step) include the QM and QM-MM terms, through the callback
        of Simulation.set_qmmm_hook.
        Multiple timestep integrators are not supported, nor barostats but
        the Monte Carlo one."""
        if self.sim.integrator in self._MULTIPLE_TIMESTEP:
            raise NotImplementedError(
                f"QM/MM does not support the {self.sim.integrator} integrator yet")
        self.sim.set_qmmm_hook(self._increment)
        self._attached = True
        # the accelerations of Tinker-HP's initialization were MM only: the
        # next MD step starts from them
        e, g = self.sim.compute_energy_and_gradient()
        a = self.sim.accelerations
        a[:] = -_CONVERT * g / self.sim.masses[:, None]
        if self.periodic and self._box_a.min() < (1 + _BOX_MARGIN) * self._box_limit:
            warnings.warn(f"the box ({self._box_a.min():.2f} A) is within "
                          f"{100 * _BOX_MARGIN:.0f}% of the smallest one QM/MM accepts "
                          f"({self._box_limit:.2f} A): a barostat will reject the smaller boxes")

    def detach(self):
        """Back to the MM energy and gradient alone."""
        self.sim.set_qmmm_hook(None)
        self.sim.set_qmmm_box_limit(0.0)
        self._attached = False

    @contextlib.contextmanager
    def _hooked(self):
        attached = getattr(self, "_attached", False)
        if not attached:
            self.sim.set_qmmm_hook(self._increment)
        try:
            yield
        finally:
            if not attached:
                self.sim.set_qmmm_hook(None)
                self.sim.set_qmmm_box_limit(0.0)

    def energy_and_gradient(self):
        """Total energy (kcal/mol) and gradient (N, 3) in kcal/mol/A, on every
        rank (collective)."""
        with self._hooked():
            return self.sim.compute_energy_and_gradient()

    def energy(self):
        """Total energy (kcal/mol) alone, on every rank (collective); the QM
        engine skips its gradient if it can (QMEngine.compute)."""
        with self._hooked():
            return self.sim.compute_fresh_energy()

    def _lambda_derivative(self, dm, u_mm):
        """Give Tinker-HP the QM-MM part of dE/delambda: at fixed density and
        dipoles (the energy is variational in both), the interaction of the
        unscaled moments of the mutated MM atoms with the potential u_mm
        (N, 20) of the QM region. dm (N, 10): the unscaled moments
        (Simulation.mm_lambda_multipoles). The scaled polarizabilities are in
        the polarization derivative of Tinker-HP, whose dipoles feel the QM
        field."""
        mut = np.flatnonzero(np.any(dm != 0, axis=1))
        if len(mut) and np.any(np.isin(mut, self.links.m1)):
            raise NotImplementedError("lambda derivative with a mutated MM atom bonded to the "
                                      "QM region (its charge is redistributed)")
        de = float(np.sum(ewald.site_energy(dm[mut], u_mm[mut]))) if len(mut) else 0.0
        self.last_delambdae = de
        self.sim.set_qmmm_lambda_derivative(de)

    def _increment(self, gradient=True):
        """The QM/MM callback: QM and QM-MM energy (kcal/mol) and gradient (N, 3),
        on every rank, from within Tinker-HP's energy and gradient (all the
        positions known, lists set up), before the MM polarization.
        gradient=False (Tinker-HP's energy): the energy alone, gradient None;
        with mutated atoms (lambda), everything is still computed for the
        QM-MM part of dE/delambda."""
        sim = self.sim
        pos = self._positions()
        m = sim.mm_multipoles()
        # the mutated atoms are sites even at elambda = 0, where they have no
        # moment left: the derivative needs the QM potential there
        dm = sim.mm_lambda_multipoles()
        sites = np.any(m != 0, axis=1) | np.any(dm != 0, axis=1)
        full = gradient or bool(np.any(dm != 0))
        if self.polarizable:
            sites |= sim.polarizabilities() > 0
        # the M2 atoms take the charges of the M1 atoms
        sites[self.links.m2_atoms()] = True
        sites[self.qm] = False
        mm = np.flatnonzero(sites)
        nqm, nmm = len(self.qm), len(mm)
        npt = nqm + len(self.links)
        points = self._qm_points(pos)
        center = points.mean(axis=0)
        self._link_args = (points[nqm:], self.links.q1 + 1) if len(self.links) else None
        keep = ~np.isin(mm, self.links.m1)
        delta = self.links.redistributed(m[:, 0])[mm] * self._qscale
        pme = self.periodic and self.far == "tinker"
        near_sites = None
        self._w_all = None
        if self.periodic:
            self._read_box()
            near_sites = self._near(points, pos[mm])
            sim.set_qmmm_box_limit(self._box_limit)
            self._w_all = np.zeros(sim.n_atoms)
            self._w_all[mm] = near_sites[1]
        u = sim.qmmm_far_potential(center, self._w_all, self._link_args) if pme else None
        n_pot = 1 + 3 * npt
        n_mult = n_pot + 20 * nmm
        n_sw = n_mult + 3 * nmm
        buf = np.zeros(n_sw + 10 * npt)
        if sim.rank == 0:
            numbers = np.concatenate([sim.atomic_numbers[self.qm], self.links.numbers])
            try:
                e, g_qm, pot, g_sw, M = self._qm_step(
                    numbers, points / self._bohr, self._sites(pos[mm], m[mm]), u, mm, center,
                    keep, delta, near_sites, full)
            finally:
                if self.polarizable:
                    sim.broadcast(np.zeros(1))
            buf[0] = e
            if full:
                buf[1:n_pot] = np.ravel(g_qm)
                buf[n_pot:n_mult] = np.ravel(pot)
                buf[n_mult:n_sw] = np.ravel(g_sw)
            if full and M is not None:
                th = M[2] * self._bohr ** 2
                buf[n_sw:] = np.column_stack(
                    [M[0], M[1] * self._bohr] + [th[:, a, b] for a, b in _D2]).ravel()
        elif self.polarizable:
            self._serve_induce(center, self._w_all)
        if not full:
            return sim.broadcast(buf[:1])[0] * self._hartree, None
        buf = sim.broadcast(buf)
        grad = np.zeros((sim.n_atoms, 3))
        g_pts = buf[1:n_pot].reshape(npt, 3) * self._hartree / self._bohr
        grad[self.qm] = g_pts[:nqm]
        self.links.fold(grad, g_pts[nqm:])
        grad[mm] += buf[n_mult:n_sw].reshape(nmm, 3) * self._hartree / self._bohr
        # potential of the QM region at the MM sites, per unit MM charge and
        # in the units of Tinker-HP: kcal/mol/e/A^n
        u_mm = np.zeros((sim.n_atoms, 20))
        u_mm[mm] = (buf[n_pot:n_mult].reshape(nmm, 20) * self._qscale * self._hartree
                    / self._bohr ** _ORDER)
        if pme:
            mult = buf[n_sw:].reshape(npt, 10)
            u_mm += self._coulomb * sim.qmmm_far_mm_potential(mult, center, self._w_all,
                                                              self._link_args)
        grad += sim.mm_gradient_from_potential(u_mm)
        self._lambda_derivative(dm, u_mm)
        if self.polarizable:
            # the converged induced dipoles (e A, those of the last solve) in
            # the potential of the QM region; the MM polarization of Tinker-HP,
            # after this callback, has the rest of the polarization gradient
            grad += np.einsum("jb,jab->ja", self._dipoles, unpack_derivatives(u_mm)[2])
        return buf[0] * self._hartree, grad if gradient else None


def _takes_gradient(engine):
    """Whether engine.compute takes the gradient flag (energy alone)."""
    try:
        return "gradient" in inspect.signature(engine.compute).parameters
    except (TypeError, ValueError):
        return False
