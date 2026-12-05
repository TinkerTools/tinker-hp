!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  module merck  --  parameters specific for MMFF force field  ##
!     ##                                                              ##
!     ##################################################################
!
!> @file MOD_merck.f90
!> @brief Parameters specific to the MMFF force field.
!
!> @brief Parameters specific to the MMFF force field, read from the MMFF*
!> keywords of the parameter file by readprm and used by the k* routines.
!>
!> Several arrays exist once per MMFF bond, angle, stretch-bend or torsion
!> type (suffixes 1 to 11). The atom properties follow T. A. Halgren,
!> J. Comput. Chem., 17, 616-645 (1995); the class equivalencies follow
!> J. Comput. Chem., 17, 490-519 ('95), Table IV.
!> @ingroup params
module merck
   use sizes
   implicit none
   integer bt_1(500,2) !<atom pairs having MMFF Bond Type 1
   integer nlignes !<number of atom pairs having MMFF Bond Type 1
   integer eqclass(500,5) !<atom class equivalencies used to find default parameters
                          !< when explicit values are missing (keyword MMFFEQUIV)
   integer :: crd(100) !<number of attached neighbors (crd to sbmb: keyword MMFFPROP)
   integer :: val(100) !<valency value
   integer :: pilp(100) !<0 if no lone pair, 1 if one or more lone pairs
   integer :: mltb(100) !<multibond indicator
   integer :: arom(100) !<aromaticity indicator
   integer :: lin(100) !<linearity indicator
   integer :: sbmb(100) !<single- vs multiple-bond flag
   integer :: mmffarom(maxtyp,6) !<aromatic ring atom types (keyword MMFFAROM)
   integer :: mmffaromc(maxtyp,6) !<cationic aromatic ring atom types (keyword MMFFAROM)
   integer :: mmffaroma(maxtyp,6) !<anionic aromatic ring atom types (keyword MMFFAROM)
   real*8 :: mmff_kb(100,100),mmff_kb1(100,100) !< bond force constants, bond types 0 and 1
   real*8 :: mmff_b0(100,100),mmff_b1(100,100) !< ideal bond lengths, bond types 0 and 1
   real*8 :: rad0(100),r0ref(100,100) !< covalent radius per atomic number (MMFFCOVRAD) and
                                      !< reference bond length per atomic number pair (MMFFBONDER)
   real*8 :: kbref(100,100),paulel(100) !< reference bond force constant (MMFFBONDER) and
                                        !< electronegativity (MMFFCOVRAD), empirical bond rule
   real*8 :: mmff_ka(0:100,100,0:100),mmff_ka1(0:100,100,0:100) !< angle constants, types 0, 1
   real*8 :: mmff_ka2(0:100,100,0:100) !< angle force constants, angle type 2
   real*8 :: mmff_ka3(0:100,100,0:100),mmff_ka4(0:100,100,0:100) !< angle constants, types 3, 4
   real*8 :: mmff_ka5(0:100,100,0:100) !< angle force constants, angle type 5
   real*8 :: mmff_ka6(0:100,100,0:100),mmff_ka7(0:100,100,0:100) !< angle constants, types 6, 7
   real*8 :: mmff_ka8(0:100,100,0:100) !< angle force constants, angle type 8
   real*8 :: mmff_ang0(0:100,100,0:100),mmff_ang1(0:100,100,0:100) !< ideal angles, types 0, 1
   real*8 :: mmff_ang2(0:100,100,0:100) !< ideal angles, angle type 2
   real*8 :: mmff_ang3(0:100,100,0:100),mmff_ang4(0:100,100,0:100) !< ideal angles, types 3, 4
   real*8 :: mmff_ang5(0:100,100,0:100) !< ideal angles, angle type 5
   real*8 :: mmff_ang6(0:100,100,0:100),mmff_ang7(0:100,100,0:100) !< ideal angles, types 6, 7
   real*8 :: mmff_ang8(0:100,100,0:100) !< ideal angles, angle type 8
   real*8 :: stbn_abc(100,100,100),stbn_cba(100,100,100) !< stretch-bend force constants of the
                                                         !< a-b and c-b bonds, stretch-bend type 0
   real*8 :: stbn_abc1(100,100,100),stbn_cba1(100,100,100) !< same for stretch-bend type 1
   real*8 :: stbn_abc2(100,100,100),stbn_cba2(100,100,100) !< same for stretch-bend type 2
   real*8 :: stbn_abc3(100,100,100),stbn_cba3(100,100,100) !< same for stretch-bend type 3
   real*8 :: stbn_abc4(100,100,100),stbn_cba4(100,100,100) !< same for stretch-bend type 4
   real*8 :: stbn_abc5(100,100,100),stbn_cba5(100,100,100) !< same for stretch-bend type 5
   real*8 :: stbn_abc6(100,100,100),stbn_cba6(100,100,100) !< same for stretch-bend type 6
   real*8 :: stbn_abc7(100,100,100),stbn_cba7(100,100,100) !< same for stretch-bend type 7
   real*8 :: stbn_abc8(100,100,100),stbn_cba8(100,100,100) !< same for stretch-bend type 8
   real*8 :: stbn_abc9(100,100,100),stbn_cba9(100,100,100) !< same for stretch-bend type 9
   real*8 :: stbn_abc10(100,100,100),stbn_cba10(100,100,100) !< same for stretch-bend type 10
   real*8 :: stbn_abc11(100,100,100),stbn_cba11(100,100,100) !< same for stretch-bend type 11
   real*8 :: defstbn_abc(0:4,0:4,0:4),defstbn_cba(0:4,0:4,0:4) !< default stretch-bend constants
                                                               !< per periodic table rows
   real*8 :: t1_1(2,0:2000),t2_1(2,0:2000),t3_1(2,0:2000) !< 1-, 2- and 3-fold torsion amplitude
                                                         !< and phase, torsion type 1
   real*8 :: t1_2(2,0:2000),t2_2(2,0:2000),t3_2(2,0:2000) !< same for torsion type 2
   character*16 :: kt_1(0:2000),kt_2(0:2000) !< class strings of torsion types 1 and 2
   real*8 :: g(maxclass),alph(maxclass),nn(maxclass) !< MMFF vdW parameters G, alpha and N
                                                     !< (keyword MMFFVDW)
   character*1 :: da(maxclass) !< donor or acceptor character of the MMFF vdW site (MMFFVDW)
   real*8 :: bci(100,100),bci_1(100,100) !< bond charge increments, bond types 0 and 1 (MMFFBCI)
   real*8 :: pbci(maxclass),fcadj(maxclass) !< partial bond charge increments and formal charge
                                            !< adjustment factors (MMFFPBCI)
   save
end
