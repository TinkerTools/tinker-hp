!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine field  --  get the potential energy functions  ##
!     ##                                                            ##
!     ################################################################
!
!> @file field.f90
!> @brief Selection of the potential energy functions of the force field.
!
!> @brief Sets the force field potential energy functions from a parameter file and
!> modifications specified in a keyfile.
!>
!> Turns on the default terms (the use_* flags of module potent) and the neighbor
!> lists (use_vlist, use_dlist, use_mlist, use_clist, which a previous force field,
!> as state 0 of bar, may have turned off), reads the parameter file (getprm), then
!> applies the potential function keywords of the keyfile (prmkey).
!> @ingroup setup
subroutine field
   use cutoff, only: use_vlist,use_dlist,use_mlist,use_clist
   use inform
   use iounit
   use keys
   use potent
   implicit none
   integer i
   character*240 record
!
!
   if (deb_Path) write(iout,*), 'field '
!
!
!     set the default values for the active potentials
!
   use_bond = .true.
   use_angle = .true.
   use_strbnd = .true.
   use_urey = .true.
   use_angang = .true.
   use_opbend = .true.
   use_opdist = .true.
   use_improp = .true.
   use_imptor = .true.
   use_tors = .true.
   use_pitors = .true.
   use_angtor = .true.
   use_strtor = .true.
   use_tortor = .true.
   use_vdw = .true.
   use_vdwshort = .false.
   use_vdwlong = .false.
   use_charge = .true.
   use_cshortreal = .false.
   use_clong = .false.
   use_creal = .true.
   use_crec = .true.
   use_cself = .true.
   use_mpole = .true.
   use_mpoleshortreal = .false.
   use_mpolelong = .false.
   use_mreal = .true.
   use_mrec = .true.
   use_mself = .true.
   use_polar = .true.
   use_preal = .true.
   use_prec = .true.
   use_pself = .true.
   use_solv = .false.
   use_geom = .true.
   use_extra = .true.
   use_repulsshort = .false.
   use_repulslong = .false.
   use_repuls = .true.
   use_disp = .true.
   use_dispshortreal = .false.
   use_displong = .false.
   use_dispreal = .true.
   use_disprec = .true.
   use_dispself = .true.
   use_chgtrn = .true.
   use_chgflx = .true.
   use_lambdadyn = .false.
!
!     and their neighbour lists: a previous force field (bar, state 0)
!     may have turned some off, term_lists keeps those of the terms on
!
   use_vlist = .true.
   use_dlist = .true.
   use_mlist = .true.
   use_clist = .true.
!
!     read the potential energy force field parameter file
!
   call getprm
!
!     check keywords for potential function control parameters
!
   do i = 1, nkey
      record = keyline(i)
      call prmkey (record)
   end do
   return
end
