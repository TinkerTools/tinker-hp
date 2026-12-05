"""QM engine on a GPU, with gpu4pyscf.

PySCFEngine with the SCF, its gradient and the point charge and periodic
QM/MM of gpu4pyscf (gpu4pyscf.qmmm, gpu4pyscf.qmmm.pbc): the two-electron
and exchange-correlation terms, which dominate, run on the GPU. The AMOEBA
multipole and polarization terms of the MM sites, the far field gradient
at fixed potential and the dispersion stay the CPU code of PySCFEngine, on
host copies of the density.
"""
from types import SimpleNamespace

import cupy
import numpy as np
from gpu4pyscf import dft, scf
from gpu4pyscf.lib.cupy_helper import tag_array
from gpu4pyscf.gto.int3c1e import int1e_grids
from gpu4pyscf.scf import hf
from gpu4pyscf.qmmm import itrf as qmmm
from gpu4pyscf.qmmm.pbc import itrf as pbc_itrf
from gpu4pyscf.qmmm.pbc import mm_mole as pbc_mm_mole

from .pyscf_engine import PySCFEngine


class _RHF(hf.RHF):
    """gpu4pyscf's RHF whose Fock contribution always carries its Coulomb
    energy: RHF.get_veff tags it in incremental builds only, and
    gpu4pyscf.qmmm.pbc gives scf.hf.energy_elec the untagged one, which
    fails (gpu4pyscf 1.8.1). The incremental builds that follow a tagged
    one are gpu4pyscf's own."""

    def get_veff(self, mol=None, dm=None, dm_last=None, vhf_last=None, hermi=1):
        if dm_last is not None and self.direct_scf and hasattr(vhf_last, "ecoul"):
            return super().get_veff(mol, dm, dm_last, vhf_last, hermi)
        if mol is None:
            mol = self.mol
        if dm is None:
            dm = self.make_rdm1()
        dm = cupy.asarray(dm)
        vj = self.get_j(mol, dm, hermi)
        vhf = vj - 0.5 * self.get_k(mol, dm, hermi)
        return tag_array(vhf, ecoul=float(0.5 * cupy.einsum("ij,ji->", dm, vj).real.get()))


class Gpu4PySCFEngine(PySCFEngine):
    """PySCFEngine on a GPU (gpu4pyscf): same options and results.

    device: the CUDA device of the engine (default: the current one, the
    first of CUDA_VISIBLE_DEVICES). memory_pool: keep all the GPU memory in
    the CuPy pool, for the whole process (gpu4pyscf allocates the blocks
    over 100 MB with cudaMalloc each time, to give them back; MD asks for the
    same sizes at every step, and mapping new device memory can be slow:
    0.3 s per GB on the A100 node of the tests, 5x the SCF of a water).
    """

    _scf_mod, _dft_mod, _qmmm = SimpleNamespace(RHF=_RHF, UHF=scf.UHF), dft, qmmm
    _pbc_itrf, _pbc_mm_mole = pbc_itrf, pbc_mm_mole

    def __init__(self, *args, device: int = None, memory_pool: bool = True, **kw):
        super().__init__(*args, **kw)
        self.device = device
        if device is not None:
            cupy.cuda.Device(device).use()
        if memory_pool:
            cupy.cuda.set_allocator(cupy.get_default_memory_pool().malloc)

    def _device(self, a):
        return cupy.asarray(a)

    def _mm_cell(self, coords, box, charges, rcut):
        """gpu4pyscf.qmmm.pbc only has Gaussian MM charges (with point charges
        its core Hamiltonian leaves them out): Gaussians of 1e-7 Bohr, point
        charges to 1e-12 Hartree."""
        return self._pbc_mm_mole.create_mm_mol(
            coords, np.diag(box), charges, radii=np.full(len(charges), 1e-7),
            rcut_ewald=0.5 * box.min(), rcut_hcore=rcut, unit="Bohr")

    def _site_potential(self, mol, dm, coords):
        d = coords[:, None, :] - mol.atom_coords()[None, :, :]
        pot = np.einsum("a,sa->s", mol.atom_charges(), 1.0 / np.linalg.norm(d, axis=-1))
        return pot - int1e_grids(mol, coords, dm=cupy.asarray(dm)).get()
