!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  module qmmm  --  atoms of the QM region of a QM/MM run      ##
!     ##                                                              ##
!     ##################################################################
!
!
!> @file MOD_qmmm.f90
!> @brief Global data of the QM/MM coupling: QM atoms, external field and callback.
!
!> @brief Atoms of the QM region, the field of the QM region on the MM dipoles and
!> the QM/MM callback with its last energy and gradient.
!>
!> QM/MM uses an additive partition: the QM atoms carry no MM electrostatics
!> (their charges, multipoles and polarizabilities are removed by kcharge, kmpole
!> and kpolar), the QM-QM interactions are switched off through a dedicated atom
!> group and the QM-MM electrostatics are left to the QM code. With polarization,
!> the field of the QM region (efext) is added to the field that induces the MM
!> dipoles, in every solve. When a QM/MM callback is set, energy and gradient call
!> it first (qmmm_hook): it adds the QM and QM-MM energy and gradient to the extra
!> term.
!> @ingroup qmmm
module qmmm
   use iso_c_binding, only: c_funptr, c_null_funptr
   implicit none
   integer :: nqm = 0 !<number of QM atoms
   logical, allocatable :: isqm(:) !<true for the atoms of the QM region
   logical :: qm_covalent = .false. !<whether bonds may cross the QM/MM boundary
   logical :: use_efext = .false. !<whether efext is added to the induction field
   real*8, allocatable :: efext(:,:) !<external field (3,n) at each atom, in e/A^2
   logical :: use_qmmm_hook = .false. !<whether energy and gradient call qmmm_hook
   type(c_funptr) :: qmmm_hookptr = c_null_funptr !<QM/MM callback (python), see qmmm_hook
   real*8 :: eqmmm = 0.0d0 !<QM and QM-MM energy of the last callback (kcal/mol)
   real*8, allocatable :: gqmmm(:,:) !<their gradient (3,n) (kcal/mol/A)
   real*8 :: qmmm_boxmin = 0.0d0 !<smallest box length (A) the QM/MM callback accepts, see pmonte
   real*8 :: deqmmm = 0.0d0 !<their derivative with respect to elambda (kcal/mol)
   save
end module qmmm
