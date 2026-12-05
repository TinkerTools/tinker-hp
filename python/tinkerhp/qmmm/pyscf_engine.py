"""QM engine based on PySCF.

Non-periodic: pyscf.qmmm point charge embedding, or, with MM dipoles and
quadrupoles, the point multipole embedding of _MultipoleEmbedding. Periodic:
the SCF of pyscf.qmmm.pbc, with the far field V and the image matrix H of
the driver in place of its own Ewald sums, and the dipoles and quadrupoles
of the near sites from _MultipoleEmbedding.

The SCF and the QM/MM modules are attributes of the engine, so that
gpu4pyscf_engine runs the same embeddings on a GPU: the code here takes
their arrays (numpy or cupy) through _host and _like.
"""
import os

import numpy as np
from pyscf import df, dft, gto, lib, qmmm, scf
from pyscf.qmmm.pbc import itrf as pbc_itrf
from pyscf.qmmm.pbc import mm_mole as pbc_mm_mole
from pyscf.scf.dispersion import parse_dft, parse_disp

from . import ewald
from .engine import QMEngine, QMResult, pack_derivatives


def _on_gpu(a):
    return hasattr(a, "__cuda_array_interface__")


def _host(a):
    """a as a numpy array (from a numpy or cupy array)."""
    return a.get() if _on_gpu(a) else np.asarray(a)


def _like(a, ref):
    """The numpy array a on the device of ref (numpy or cupy)."""
    if not _on_gpu(ref):
        return a
    import cupy
    return cupy.asarray(a)


def _tag_array(a, **kw):
    if not _on_gpu(a):
        return lib.tag_array(a, **kw)
    from gpu4pyscf.lib.cupy_helper import tag_array
    return tag_array(a, **kw)


class PySCFEngine(QMEngine):
    """Hartree-Fock (xc=None) or Kohn-Sham DFT with PySCF.

    The density of each call starts from that of the previous one. Periodic
    runs are restricted to closed shells (spin = 0).

    ecp: effective core potentials, as the ecp of a PySCF Mole (e.g.
    "ccecp" with basis="ccecp-aug-cc-pvtz"). disp: an empirical dispersion
    correction of pyscf-dispersion ("d3bj", "d3zero", "d3bjatm", "d4", or
    "version:method" for the parameters of another method); a suffix of xc
    sets it too, as in PySCF: xc="wb97m-d3bj" is wB97M-V without VV10 plus
    D3(BJ). The dispersion energy and gradient of the QM atoms are added to
    the SCF ones in every embedding (it does not depend on the MM sites).

    density_fit: density fitting of the Coulomb and exchange terms, with
    PySCF's default auxiliary basis for the basis (True) or a named one
    (e.g. "aug-cc-pvtz-jkfit"), in every embedding and in the gradient.
    """

    def __init__(self, basis: str = "6-31g*", xc: str = None, charge: int = 0,
                 spin: int = 0, conv_tol: float = 1e-10, verbose: int = 0,
                 ecp=None, disp: str = None, density_fit=False):
        self.basis = basis
        self.xc = xc
        self.charge = charge
        self.spin = spin
        self.conv_tol = conv_tol
        self.verbose = verbose
        self.ecp = ecp
        self.density_fit = density_fit
        self.mf = None
        self._dm = None
        self._xc, self._nlc, xc_disp = (None, "", None) if xc is None else parse_dft(xc)
        self.disp = disp if disp is not None else xc_disp
        self._disp = None
        if self.disp:
            self._disp = parse_disp("hf" if xc is None else xc, self.disp)
            # fails here, not at the first step, without pyscf-dispersion
            from pyscf.dispersion import dftd3, dftd4  # noqa: F401

    # backend: SCF classes (RHF, UHF; RKS, UKS), point charge embedding
    # (mm_charge) and periodic QM/MM (qmmm_for_scf, create_mm_mol)
    _scf_mod, _dft_mod, _qmmm = scf, dft, qmmm
    _pbc_itrf, _pbc_mm_mole = pbc_itrf, pbc_mm_mole

    def _device(self, a):
        """a on the device of the SCF (numpy here)."""
        return np.asarray(a)

    def share_cores(self, n_procs: int):
        """With several MPI processes, the OpenMP threads of PySCF share the
        cores with them (unless OMP_NUM_THREADS is set): the other processes
        spin in MPI calls while rank 0 runs PySCF, and a thread on one of
        their cores slows every parallel region down (2 processes on 88
        cores: 4 MD steps of QM/MM over 15 minutes, 45 s with 8 threads)."""
        if n_procs > 1 and "OMP_NUM_THREADS" not in os.environ:
            lib.num_threads(max(1, len(os.sched_getaffinity(0)) // n_procs))

    def _scf(self, mol):
        if self.xc is None:
            mf = self._scf_mod.RHF(mol) if self.spin == 0 else self._scf_mod.UHF(mol)
        else:
            mf = self._dft_mod.RKS(mol) if self.spin == 0 else self._dft_mod.UKS(mol)
            mf.xc = self._xc
            mf.nlc = self._nlc
        # the dispersion is added by compute (pyscf.qmmm.pbc drops it from
        # the SCF energy)
        mf.disp = False
        mf.conv_tol = self.conv_tol
        if self.density_fit:
            mf = mf.density_fit(auxbasis=None if self.density_fit is True else self.density_fit)
        return mf

    def _dispersion(self, mol):
        """Dispersion energy (Hartree) and gradient (Hartree/Bohr) of mol."""
        from pyscf.dispersion import dftd3, dftd4
        method, version, atm = self._disp
        if version[:2].lower() == "d3":
            model = dftd3.DFTD3Dispersion(mol, xc=method, version=version, atm=atm)
        else:
            model = dftd4.DFTD4Dispersion(mol, xc=method, atm=atm)
        res = model.get_dispersion(grad=True)
        return float(res["energy"]), np.asarray(res["gradient"])

    def compute(self, numbers, coords, mm, far=None, induce=None, gradient=True) -> QMResult:
        mol = gto.M(atom=[(int(z), tuple(r)) for z, r in zip(numbers, coords)],
                    unit="Bohr", basis=self.basis, ecp=self.ecp or {}, charge=self.charge,
                    spin=self.spin, verbose=self.verbose)
        multipoles = mm.dipoles is not None or mm.quadrupoles is not None
        mm_coords = np.asarray(mm.coords, dtype=float)
        mm_charges = np.asarray(mm.charges, dtype=float)
        emb = None
        if far is None and multipoles:
            emb = _MultipoleEmbedding(mol, mm)
            mf = emb.apply(self._scf(mol))
        elif far is None:
            mf = self._qmmm.mm_charge(self._scf(mol), mm_coords, mm_charges, unit="Bohr")
        else:
            if self.spin != 0:
                raise NotImplementedError("periodic QM/MM needs a closed shell QM region")
            box = np.asarray(far.box, dtype=float)
            # the near charges are given at their minimum image: rcut_hcore
            # selects exactly them, their images being further than rcut
            cell = self._mm_cell(mm_coords, box, mm_charges, far.rcut)
            mf = self._pbc_itrf.qmmm_for_scf(self._scf(mol), cell)
            mf.mm_ewald_pot = tuple(self._device(v) for v in far.V)
            mf.qm_ewald_hess = tuple(self._device(h) for h in far.H)
            if multipoles:
                # the dipoles and quadrupoles of the near sites, on top of
                # the charges of pyscf.qmmm.pbc
                emb = _MultipoleEmbedding(mol, mm._replace(charges=np.zeros_like(mm_charges)))
                mf = emb.apply(mf)
        pol = None
        if induce is not None:
            pol = _Polarization(mol, mm_coords, induce, periodic=far is not None)
            mf = pol.apply(mf)
        try:
            energy = mf.kernel(dm0=self._dm)
        except np.linalg.LinAlgError:
            # from an already converged density, the DIIS error vectors are
            # at the noise of the dipole solver and their matrix can be
            # singular: plain iterations from the same start
            mf.diis = False
            energy = mf.kernel(dm0=self._dm)
        if not mf.converged:
            raise RuntimeError("PySCF SCF did not converge")
        energy = float(energy)
        self._dm = mf.make_rdm1()
        self.mf = mf
        dm = self._dm if self.spin == 0 else self._dm[0] + self._dm[1]
        dm_host = _host(dm)
        mm_dipoles = None
        if pol is not None:
            # the dipoles of the converged density, fixed in the gradient
            mm_dipoles = pol.update(mf, self._dm)
            if pol.V is not None:
                # the far dipoles act on the QM multipoles like the far
                # field: in the gradient at fixed potential
                mf.mm_ewald_pot = tuple(self._device(np.asarray(a) + b)
                                        for a, b in zip(far.V, pol.V))
        qm_multipoles = None
        if far is not None:
            qm_multipoles = (_host(mf.get_qm_charges(dm)), _host(mf.get_qm_dipoles(dm)),
                             _host(mf.get_qm_quadrupoles(dm)))
        if not gradient:
            if self._disp is not None:
                energy = energy + self._dispersion(mol)[0]
            return QMResult(energy, None, None, qm_multipoles, mm_dipoles)
        grad = mf.nuc_grad_method()
        if far is not None:
            # keep only the terms at fixed V and H: the driver adds the rest
            grad.grad_ewald = lambda dm=None, with_mm=False, **kw: _fixed_field_grad(
                grad, dm, with_mm)
        gradient = _host(grad.kernel())
        if pol is not None:
            ind = _MultipoleEmbedding(mol, mm._replace(
                charges=np.zeros_like(mm_charges), dipoles=mm_dipoles, quadrupoles=None))
            g_ind, potential = ind.gradient_and_potential(dm_host)
            gradient = gradient + g_ind
        if emb is not None:
            # the potential of the QM region does not depend on the sites
            g_mm, mm_potential = emb.gradient_and_potential(dm_host)
            gradient = gradient + g_mm
        elif pol is not None:
            mm_potential = potential
        else:
            # charges only: the gradient of q phi gives the first derivatives
            mm_grad = _host(grad.grad_hcore_mm(dm)) + _host(grad.grad_nuc_mm())
            mm_potential = np.zeros((len(mm_charges), 20))
            mm_potential[:, 0] = self._site_potential(mol, dm, mm_coords)
            # the field at sites without charge (mutated atoms at elambda = 0)
            # is not needed: their gradient is zero
            mm_potential[:, 1:4] = np.divide(mm_grad, mm_charges[:, None],
                                             out=np.zeros_like(mm_grad),
                                             where=mm_charges[:, None] != 0)
        if self._disp is not None:
            e_disp, g_disp = self._dispersion(mol)
            energy = energy + e_disp
            gradient = gradient + g_disp
        return QMResult(energy, gradient, mm_potential, qm_multipoles, mm_dipoles)

    def _mm_cell(self, coords, box, charges, rcut):
        """MM cell of periodic QM/MM: point charges."""
        return self._pbc_mm_mole.create_mm_mol(
            coords, np.diag(box), charges,
            rcut_ewald=0.5 * box.min(), rcut_hcore=rcut, unit="Bohr")

    def _site_potential(self, mol, dm, coords):
        """Potential of the nuclei and electrons of mol (density dm) at coords."""
        return _potential(mol, _host(dm), coords)


def _potential(mol, dm, coords, blksize=200):
    """Potential of the nuclei and electrons of mol (density dm) at coords."""
    d = coords[:, None, :] - mol.atom_coords()[None, :, :]
    pot = np.einsum("a,sa->s", mol.atom_charges(), 1.0 / np.linalg.norm(d, axis=-1))
    for i0 in range(0, len(coords), blksize):
        fake = gto.fakemol_for_charges(coords[i0:i0 + blksize])
        j3c = df.incore.aux_e2(mol, fake, intor="int3c2e", aosym="s1")
        pot[i0:i0 + blksize] -= np.einsum("uvs,uv->s", j3c, dm)
    return pot


class _Polarization:
    """MM induced dipoles, solved by an external code at each SCF iteration.

    get_veff computes the field of the density at the MM sites, gets the
    dipoles from induce(field) and tags the result with the potential of
    (mu_d + mu_p)/2 (added to the Fock matrix) and the energy -1/2 mu_d.E
    (added to the electronic energy). In periodic runs (pyscf.qmmm.pbc)
    induce(field, M) also takes the QM multipoles and returns the far
    potential V of the dipoles on them (Fock matrix) and the far energy.
    """

    def __init__(self, mol, coords, induce, periodic=False):
        self.mol = mol
        self.coords = np.asarray(coords, dtype=float)
        self.induce = induce
        self.periodic = periodic
        self.V = None
        nao = mol.nao
        self.ip = np.empty((len(self.coords), 3, nao, nao))
        for s, R in enumerate(self.coords):
            with mol.with_rinv_origin(R):
                self.ip[s] = mol.intor("int1e_iprinv", comp=3)
        # field of the nuclei: -sum_A Z_A grad 1/|R - R_A|
        d = self.coords[:, None, :] - mol.atom_coords()[None]
        r = np.linalg.norm(d, axis=-1)
        self.e_nuc = np.einsum("sa,sax->sx", mol.atom_charges()[None] / r ** 3, d)

    def field(self, dm):
        return self.e_nuc + 2 * np.einsum("uv,sxuv->sx", dm, self.ip)

    def update(self, mf, dm):
        """Solve the dipoles for the density dm; returns (mu_d + mu_p)/2 of
        the sites (the near ones in periodic runs)."""
        dm_tot = dm if dm.ndim == 2 else dm[0] + dm[1]
        e = self.field(_host(dm_tot))
        if self.periodic:
            M = (_host(mf.get_qm_charges(dm_tot)), _host(mf.get_qm_dipoles(dm_tot)),
                 _host(mf.get_qm_quadrupoles(dm_tot)))
            mu_d, mu_p, V, e_far = self.induce(e, M)
        else:
            mu_d, mu_p = self.induce(e)
        mu = 0.5 * (np.asarray(mu_d) + np.asarray(mu_p))
        d1 = self.ip + self.ip.transpose(0, 1, 3, 2)
        self.v = -np.einsum("sx,sxuv->uv", mu, d1)
        self.e = -0.5 * np.sum(np.asarray(mu_d) * e)
        if self.periodic:
            # the far dipoles act on the QM multipoles: Fock matrix only,
            # their energy is in e_far
            self.V = tuple(np.asarray(v) for v in V)
            self.v = self.v + _host(mf.get_vdiff(mf.mol, self.V))
            self.e += e_far
        return mu

    def apply(self, mf):
        base_veff, base_fock, base_elec = mf.get_veff, mf.get_fock, mf.energy_elec
        pol = self

        def get_veff(mol=None, dm=None, *args, **kw):
            if dm is None:
                dm = mf.make_rdm1()
            vhf = base_veff(mol, dm, *args, **kw)
            pol.update(mf, dm)
            return _tag_array(vhf, v_pol=_like(pol.v, vhf), e_pol=pol.e)

        def get_fock(h1e=None, s1e=None, vhf=None, dm=None, *args, **kw):
            if dm is None:
                dm = mf.make_rdm1()
            if h1e is None:
                h1e = mf.get_hcore()
            if vhf is None or getattr(vhf, "v_pol", None) is None:
                vhf = get_veff(mf.mol, dm)
            return base_fock(h1e + vhf.v_pol, s1e, vhf, dm, *args, **kw)

        def energy_elec(dm=None, h1e=None, vhf=None):
            if dm is None:
                dm = mf.make_rdm1()
            if vhf is None or getattr(vhf, "e_pol", None) is None:
                vhf = get_veff(mf.mol, dm)
            e, e2 = base_elec(dm, h1e, vhf)
            return e + vhf.e_pol, e2

        mf.get_veff, mf.get_fock, mf.energy_elec = get_veff, get_fock, energy_elec
        return mf


class _MultipoleEmbedding:
    """QM region in the field of MM point multipoles, for any PySCF SCF.

    The potential of site s at r is phi_s(r) = q T + mu.dT + 1/3 Theta:ddT,
    T = 1/|r - R_s| and d the derivatives with respect to R_s. Its matrix
    elements and their derivatives come from the int1e_*rinv* integrals at
    origin R_s, with d<f|T|g> = <grad f|T|g> + <f|T|grad g>.
    """

    def __init__(self, mol, mm):
        self.mol = mol
        self.coords = np.asarray(mm.coords, dtype=float)
        n = len(self.coords)
        self.q = np.asarray(mm.charges, dtype=float)
        self.mu = np.zeros((n, 3)) if mm.dipoles is None else np.asarray(mm.dipoles, dtype=float)
        self.theta = (np.zeros((n, 3, 3)) if mm.quadrupoles is None
                      else np.asarray(mm.quadrupoles, dtype=float))

    def _ints(self, R, order):
        """Integrals at origin R: rinv, ip (3), ipip, ipvip (3, 3) and, for
        order 3, ipipip and ipipvip (3, 3, 3; the last index on the ket)."""
        mol, nao = self.mol, self.mol.nao
        with mol.with_rinv_origin(R):
            out = [mol.intor("int1e_rinv"), mol.intor("int1e_iprinv", comp=3),
                   mol.intor("int1e_ipiprinv", comp=9).reshape(3, 3, nao, nao),
                   mol.intor("int1e_iprinvip", comp=9).reshape(3, 3, nao, nao)]
            if order >= 3:
                out += [mol.intor("int1e_ipipiprinv", comp=27).reshape(3, 3, 3, nao, nao),
                        mol.intor("int1e_ipiprinvip", comp=27).reshape(3, 3, 3, nao, nao)]
        return out

    def _nuclear_tensors(self, s, order):
        """Derivatives T0..T(order) of 1/|d|, d = R_A - R_s, for the nuclei A."""
        d = self.mol.atom_coords() - self.coords[s]
        r = np.linalg.norm(d, axis=-1)
        return ewald._tensors(d, ewald._radial(r, 0.0, order), order)

    def apply(self, mf):
        """mf with the MM potential in its core Hamiltonian and nuclear energy."""
        nao = self.mol.nao
        h = np.zeros((nao, nao))
        e_nuc = 0.0
        Z = self.mol.atom_charges()
        for s, R in enumerate(self.coords):
            rinv, ip, ipip, ipvip = self._ints(R, 2)
            d1 = ip + ip.transpose(0, 2, 1)
            d2 = (ipip + ipip.transpose(0, 1, 3, 2) + ipvip
                  + ipvip.transpose(1, 0, 2, 3))
            # electrons have charge -1
            h -= (self.q[s] * rinv + np.einsum("a,auv->uv", self.mu[s], d1)
                  + np.einsum("ab,abuv->uv", self.theta[s], d2) / 3)
            T = self._nuclear_tensors(s, 2)
            e_nuc += np.dot(Z, self.q[s] * T[0] - T[1] @ self.mu[s]
                            + np.einsum("ab,iab->i", self.theta[s], T[2]) / 3)
        base_hcore, base_nuc = mf.get_hcore, mf.energy_nuc
        mf.get_hcore = lambda *args, **kw: _add(base_hcore(*args, **kw), h)
        mf.energy_nuc = lambda *args, **kw: base_nuc(*args, **kw) + e_nuc
        return mf

    def gradient_and_potential(self, dm):
        """Gradient (nqm, 3) of the MM terms with respect to the QM nuclei, and
        the potential of the QM region and its derivatives at the sites (nmm, 20)."""
        mol, nao = self.mol, self.mol.nao
        Z = mol.atom_charges()
        g = np.zeros((mol.natm, 3))
        # w[c] = <grad_c mu|phi_mm|nu>
        w = np.zeros((3, nao, nao))
        pot = [np.zeros(len(self.coords)), np.zeros((len(self.coords), 3)),
               np.zeros((len(self.coords), 3, 3)), np.zeros((len(self.coords), 3, 3, 3))]
        for s, R in enumerate(self.coords):
            rinv, ip, ipip, ipvip, ipipip, ipipvip = self._ints(R, 3)
            mu, th = self.mu[s], self.theta[s] / 3
            w += self.q[s] * ip
            w += np.einsum("a,acuv->cuv", mu, ipip) + np.einsum("a,cauv->cuv", mu, ipvip)
            w += (np.einsum("ab,abcuv->cuv", th, ipipip)
                  + 2 * np.einsum("ab,acbuv->cuv", th, ipipvip)
                  + np.einsum("ab,abcvu->cuv", th, ipipvip))
            T = self._nuclear_tensors(s, 3)
            g += Z[:, None] * (self.q[s] * T[1] - np.einsum("b,iab->ia", mu, T[2])
                               + np.einsum("ab,iabc->ic", th, T[3]))
            # potential of the QM region at R_s: nuclei (d = R_s - R_A = -d)
            # minus the electrons
            B = np.einsum("uv,abcuv->abc", dm, ipipvip)
            pot[0][s] = np.dot(Z, T[0]) - np.einsum("uv,uv", dm, rinv)
            pot[1][s] = -np.dot(Z, T[1]) - 2 * np.einsum("uv,auv->a", dm, ip)
            pot[2][s] = (np.einsum("i,iab->ab", Z, T[2])
                         - 2 * np.einsum("uv,abuv->ab", dm, ipip)
                         - np.einsum("uv,abuv->ab", dm, ipvip)
                         - np.einsum("uv,bauv->ab", dm, ipvip))
            pot[3][s] = (-np.einsum("i,iabc->abc", Z, T[3])
                         - 2 * (np.einsum("uv,abcuv->abc", dm, ipipip) + B
                                + B.transpose(0, 2, 1) + B.transpose(2, 0, 1)))
        for i, (p0, p1) in enumerate(mol.aoslice_by_atom()[:, 2:]):
            g[i] += 2 * np.einsum("uv,cuv->c", dm[p0:p1], w[:, p0:p1])
        return g, pack_derivatives(pot)


def _add(a, h):
    """a + h, h (numpy) moved to the device of a."""
    return a + _like(h, a)


def _fixed_field_grad(grad, dm, with_mm):
    """Gradient of sum_i V_i.M_i + 1/2 M.H.M at fixed V and H: the change of
    the QM multipoles with the nuclear positions (through the basis).

    Adapted from the first part of pyscf.qmmm.pbc.itrf.QMMMGrad.grad_ewald
    (Apache License 2.0, author Chenghan Li), whose other terms recompute
    PySCF's own Ewald sums.
    """
    base = grad.base
    if dm is None:
        dm = base.make_rdm1()
    mol = base.mol
    qm_coords = mol.atom_coords()
    aoslices = mol.aoslice_by_atom()
    mm_pot = base.mm_ewald_pot
    qm_pot = base.get_qm_ewald_pot(mol, dm, base.qm_ewald_hess)
    ewald_pot = [_host(mm_pot[n]) + _host(qm_pot[n]) for n in range(3)]
    dm = _host(dm)

    dEds = np.zeros((mol.nao, mol.nao))
    dEdsr = np.zeros((3, mol.nao, mol.nao))
    dEdsrr = np.zeros((3, 3, mol.nao, mol.nao))
    s1 = _host(grad.get_ovlp(mol))
    s1r, s1rr = [], []
    bas_atom = mol._bas[:, gto.ATOM_OF]
    for iatm in range(mol.natm):
        p0, p1 = aoslices[iatm, 2:]
        dEds[p0:p1] -= ewald_pot[0][iatm] * dm[p0:p1]
        dEdsr[:, p0:p1] -= lib.einsum("x,uv->xuv", ewald_pot[1][iatm], dm[p0:p1])
        dEdsrr[:, :, p0:p1] -= lib.einsum("xy,uv->xyuv", ewald_pot[2][iatm], dm[p0:p1])
        b0, b1 = np.where(bas_atom == iatm)[0][[0, -1]]
        shlslc = (b0, b1 + 1, 0, mol.nbas)
        with mol.with_common_orig(qm_coords[iatm]):
            s1r.append(np.asarray(-mol.intor("int1e_irp", shls_slice=shlslc)
                                  .reshape(3, 3, -1, mol.nao)))
            s1rr_ = np.asarray(-mol.intor("int1e_irrp", shls_slice=shlslc)
                               .reshape(3, 3, 3, -1, mol.nao))
            s1rr_trace = lib.einsum("aaxuv->xuv", s1rr_)
            s1rr_ *= 3 / 2
            for k in range(3):
                s1rr_[k, k] -= 0.5 * s1rr_trace
            s1rr.append(s1rr_)

    g = np.zeros_like(qm_coords)
    for jatm in range(mol.natm):
        p0, p1 = aoslices[jatm, 2:]
        g[jatm] += (lib.einsum("uv,xuv->x", dEds[p0:p1], s1[:, p0:p1])
                    - lib.einsum("uv,xuv->x", dEds[:, p0:p1], s1[:, :, p0:p1]))
        g[jatm] -= lib.einsum("auv,axuv->x", dEdsr[:, p0:p1], s1r[jatm])
        s1r_ = np.concatenate([s[..., p0:p1] for s in s1r], axis=-2)
        g[jatm] += lib.einsum("auv,axuv->x", dEdsr[..., p0:p1], s1r_)
        g[jatm] -= lib.einsum("abuv,abxuv->x", dEdsrr[:, :, p0:p1], s1rr[jatm])
        s1rr_ = np.concatenate([s[..., p0:p1] for s in s1rr], axis=-2)
        g[jatm] += lib.einsum("abuv,abxuv->x", dEdsrr[..., p0:p1], s1rr_)
    if with_mm:
        return g, np.zeros_like(base.mm_mol.atom_coords())
    return g
