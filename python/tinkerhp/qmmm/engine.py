"""Interface between the QM/MM driver and a QM code.

Everything is in atomic units (Hartree, Bohr, e).

The QM code sees the MM sites (MMSites): point charges, or point
multipoles (charge, dipole, traceless quadrupole Theta = 1/2 (3 rr - r^2 I)
in the global frame, AMOEBA) treated exactly. It returns, with its energy and
the gradient of its nuclei, the potential of the QM region (electrons and
nuclei) and its derivatives up to the third at the MM sites, from which the
driver gets the forces and torques on them: a charge needs the derivatives
up to the first, a dipole the second, a quadrupole the third.

Polarizable embedding: induce(field) -> (mu_d, mu_p) gives
the induced dipoles of the MM sites, each (nmm, 3), in the field (nmm, 3)
of the QM region (electrons and nuclei) plus that of the MM permanent
multipoles; AMOEBA has two sets, induced by differently scaled MM fields,
others return the same dipoles twice. The QM code calls it at each SCF
iteration, with the field of its current density. Its Hamiltonian contains
the potential of the dipoles (mu_d + mu_p)/2, its energy the polarization
term -1/2 mu_d.E (the MM part, -1/2 mu_d.E_MM, is the MM code's), and its
gradient treats the converged dipoles as fixed: the energy is variational
in the dipoles and the density.

Periodic runs split the MM sites: the near ones (minimum images within a
cutoff of the QM region) are still treated exactly, possibly with moments
scaled down by the driver's switch at the cutoff, the rest comes as a
far field acting on atomic multipoles of the QM region
M_i = (q_i, mu_i, Theta_i): charge including the nucleus, dipole and
traceless quadrupole about each nucleus (the definitions of
pyscf.qmmm.pbc). With V_i = (phi_i, grad phi_i, grad grad phi_i / 3) the
far potential of the MM sites at QM atom i and H the interaction matrix
of the QM multipoles with their periodic images (blocks H00, H01, H11, H02
of tinkerhp.qmmm.ewald.qm_image_matrix), the QM code adds

    E_far = sum_i V_i.M_i + 1/2 M.H.M

to its energy, self-consistently. Its gradient is taken at fixed V and H:
the driver adds the explicit dependence of V and H on the positions.

With periodic polarizable embedding, induce(field, M) takes the field at the
near sites and the current QM multipoles M, and returns
(mu_d, mu_p, V_ind, e_far): the dipoles of the near sites, the far potential
V_ind = (phi, grad phi, grad grad phi / 3) of all the induced dipoles (the
far ones and the images) on the QM multipoles, which enters the
Hamiltonian only, and e_far = -1/2 mu_d.E_far over all the sites, E_far
being the far field of the QM multipoles, which enters the energy. The
gradient of V_ind.M at fixed V_ind is taken like that of the far field.
"""
import itertools
from collections import namedtuple

import numpy as np

# V: (V0 (nqm,), V1 (nqm, 3), V2 (nqm, 3, 3)); H: (H00, H01, H11, H02);
# box: (3,) orthorhombic box lengths; rcut: radius around the mean QM
# position that holds all the near MM sites, whose periodic images are
# further
FarField = namedtuple("FarField", ["V", "H", "box", "rcut"])

# coords: (n, 3); charges: (n,); dipoles: (n, 3) or None; quadrupoles:
#   (n, 3, 3) traceless Theta or None
MMSites = namedtuple("MMSites", ["coords", "charges", "dipoles", "quadrupoles"])
MMSites.__new__.__defaults__ = (None, None)

# energy: QM energy in the field of the MM sites, including the interaction
#   of the QM nuclei with the near sites and E_far
# gradient: (nqm, 3) gradient of that energy with respect to the QM nuclei,
#   at fixed V and H
# mm_potential: (nmm, 20) potential of the QM region (electrons and nuclei)
#   and its derivatives up to the third at the near MM sites, in the order of
#   DERIVATIVES; the potential itself is always needed (the switch of the
#   periodic cutoff), the derivatives the MM sites do not need may be left
#   zero
# multipoles: (q, mu, Theta) of the QM region, None without far field
#   (needed even for the energy alone)
# mm_dipoles: (nmm, 3) converged induced dipoles (mu_d + mu_p)/2 of the MM
#   sites, None without polarization
QMResult = namedtuple("QMResult", ["energy", "gradient", "mm_potential", "multipoles",
                                   "mm_dipoles"])
QMResult.__new__.__defaults__ = (None, None)

# the 20 potential derivatives (order of fphi in Tinker-HP): (), x, y, z,
# xx, yy, zz, xy, xz, yz, xxx, yyy, zzz, xxy, xxz, xyy, yyz, xzz, yzz, xyz
DERIVATIVES = ([()] + [(a,) for a in range(3)]
               + [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
               + [(0, 0, 0), (1, 1, 1), (2, 2, 2), (0, 0, 1), (0, 0, 2), (0, 1, 1),
                  (1, 1, 2), (0, 2, 2), (1, 2, 2), (0, 1, 2)])


def pack_derivatives(T):
    """[T0 (n,), T1 (n, 3), T2 (n, 3, 3), T3 (n, 3, 3, 3)] -> (n, 20); missing
    orders at the end of the list are zero."""
    out = np.zeros((len(T[0]), 20))
    for l, idx in enumerate(DERIVATIVES):
        if len(idx) < len(T):
            out[:, l] = T[len(idx)][(slice(None),) + idx]
    return out


def unpack_derivatives(u):
    """(n, 20) -> [T0, T1, T2, T3], the symmetric derivative tensors."""
    n = len(u)
    T = [np.zeros((n,) + (3,) * k) for k in range(4)]
    for l, idx in enumerate(DERIVATIVES):
        for perm in set(itertools.permutations(idx)):
            T[len(idx)][(slice(None),) + perm] = u[:, l]
    return T


class QMEngine:
    """A QM code computing the QM region embedded in MM charges or multipoles."""

    def compute(self, numbers, coords, mm: MMSites, far=None, induce=None,
                gradient=True) -> QMResult:
        """numbers: (nqm,) atomic numbers; coords: (nqm, 3) in Bohr; mm: the
        MM sites; far: FarField or None; induce: None, or for polarizable
        embedding the MM polarization, see below. gradient=False asks for
        the energy alone (and the multipoles with a far field): gradient
        and mm_potential may then be None. An engine whose compute has no
        gradient parameter is always asked for everything."""
        raise NotImplementedError

    def share_cores(self, n_procs: int):
        """Called by the driver with the number of MPI processes of the run:
        a threaded QM code should leave the cores of the other processes,
        which wait for its results in MPI calls that spin on their core."""
