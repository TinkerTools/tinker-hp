import numpy as np
from ase.units import kcal, mol
from ase.calculators.calculator import Calculator, all_changes
from ase import Atoms
from .simulation import Simulation

# Conversion Factors
KCAL_MOL_TO_EV = kcal / mol
EV_TO_KCAL_MOL = 1.0 / KCAL_MOL_TO_EV

# Tinker-HP acceleration conversion factor (convert = 418.400000)
# a = convert * F / m  ==>  F = (m * a) / convert
TINKER_ACC_CONVERT = 418.400000


def read_tinker_xyz(filename: str) -> Atoms:
    """Parses a Tinker XYZ file into an ASE Atoms object."""
    with open(filename, 'r') as f:
        lines = f.readlines()
    
    first_line = lines[0].split()
    n_atoms = int(first_line[0])
    
    symbols = []
    positions = []
    
    for line in lines[1:n_atoms + 1]:
        parts = line.split()
        if not parts:
            continue
        symbols.append(parts[1])
        positions.append([float(parts[2]), float(parts[3]), float(parts[4])])
        
    return Atoms(symbols=symbols, positions=np.array(positions))


class TinkerHPCalculator(Calculator):
    """
    ASE Calculator wrapper for Tinker-HP.
    """
    implemented_properties = ['energy', 'forces']

    def __init__(self, xyz: str, key: str, prm: str, lib_path: str = None, platform: str = "cpu",
                 keywords=None, comm=None, **kwargs):
        """platform, keywords, comm: as for Simulation."""
        super().__init__(**kwargs)

        self.sim = Simulation(xyz=xyz, key=key, prm=prm, lib_path=lib_path, platform=platform,
                              keywords=keywords, comm=comm)
        self.sim.set_io_type("none")  # Silence trajectory disk writes during relaxation
        # No MD steps are taken here, but initialize() still validates the dynamics setup
        # of the key file, and Langevin integrators (e.g. "integrator baoab") require a
        # thermostated ensemble. The ensemble has no effect on energies and forces.
        self.sim.set_ensemble("NVT")
        self.sim.set_temperature(300.0)
        self.sim.initialize()
        # The induced dipole predictor extrapolates from previous MD steps and diverges
        # on optimizer moves, so always solve the polarization from scratch
        self.sim.set_polar_prediction(False)
        
        self.n_atoms = self.sim.n_atoms
        self._step_counter = 0

    def calculate(self, atoms=None, properties=['energy'], system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)

        if atoms is None:
            raise ValueError("No ASE Atoms object provided to calculate().")

        # 1. Synchronize cell parameters if cell changed
        if "cell" in system_changes:
            cell = atoms.get_cell()
            lengths = cell.lengths()
            angles = cell.angles()
            if np.all(lengths > 0):
                self.sim.set_box(
                    x=lengths[0],
                    y=lengths[1],
                    z=lengths[2],
                    alpha=angles[0],
                    beta=angles[1],
                    gamma=angles[2],
                )

        # 2. Synchronize atomic positions (ASE Å -> Tinker-HP Å); the atoms
        # are redistributed over the MPI processes and the lists rebuilt
        if 'positions' in system_changes:
            self.sim.set_positions(atoms.get_positions())

        # 3. Compute forces and energy with incrementing step counter
        self._step_counter += 1
        epot_kcal = self.sim.compute_gradient(istep=self._step_counter)

        # 4. Energy in eV, forces of all the atoms in eV/Å
        self.results['energy'] = epot_kcal * KCAL_MOL_TO_EV
        self.results['forces'] = self.sim.get_forces() * KCAL_MOL_TO_EV
