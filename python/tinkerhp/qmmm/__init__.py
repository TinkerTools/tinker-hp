"""QM/MM with electrostatic embedding on top of a Tinker-HP Simulation.

Additive partition: E = E_QM(QM region in the field of the MM charges or
multipoles) + E_MM(MM region and QM-MM van der Waals). With periodic
boundaries, the far MM charges and the periodic images of the QM region act
on atomic multipoles of the QM region (see tinkerhp.qmmm.engine). Tinker-HP
removes the MM charges and multipoles of the QM atoms and the interactions
within the QM region (Simulation.set_qm_atoms); a QMEngine computes the QM part.

The PySCF engine lives in tinkerhp.qmmm.pyscf_engine, imported on demand so
that PySCF stays optional.
"""
from .engine import FarField, MMSites, QMEngine, QMResult
from .driver import QMMM

__all__ = ["FarField", "MMSites", "QMEngine", "QMResult", "QMMM"]
