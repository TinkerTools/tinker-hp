!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine unitcell  --  get periodic boundary conditions  ##
!     ##                                                             ##
!     #################################################################
!
!
!> @file unitcell.f90
!> @brief Periodic boundary box read from the keyfile.
!
!> @brief Gets the periodic boundary box size and related values from
!> the keyword file.
!>
!> Reads the X-AXIS (A-AXIS), Y-AXIS, Z-AXIS, ALPHA, BETA, GAMMA,
!> OCTAHEDRON, SPACEGROUP and NO-SYMMETRY keywords into the boxes
!> module, sets use_bounds when a cell is defined and determines the
!> lattice type (orthogonal, monoclinic or triclinic). A truncated
!> octahedron is not implemented and stops the program. Without a cell,
!> a cubic box twice the system extent plus the Ewald cutoff is set for
!> nonperiodic Ewald summation.
!> @ingroup setup
subroutine unitcell
   use bound
   use boxes
   use cutoff
   use domdec
   use keys
   use inform
   use iounit
   implicit none
   integer i,next
   real*8 boxmax,rmax
   logical nosymm
   character*20 keyword
   character*240 record
   character*240 string
!
   if (deb_Path) write(iout,*), 'unitcell '
!
!
!
!     set the default values for periodic boundary conditions
!
   use_bounds = .false.
!      use_replica = .false.
!c
!c     set the default values for the unitcell variables
!c
!      xbox = 0.0d0
!      ybox = 0.0d0
!      zbox = 0.0d0
!      alpha = 0.0d0
!      beta = 0.0d0
!      gamma = 0.0d0
   orthogonal = .false.
   monoclinic = .false.
   triclinic = .false.
   octahedron = .false.
   spacegrp = '          '
   nosymm = .false.
!
!     get keywords containing crystal lattice dimensions
!
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      string = record(next:240)
      if (keyword(1:7) .eq. 'X-AXIS ') then
         read (string,*,err=10,end=10)  xbox
      else if (keyword(1:7) .eq. 'Y-AXIS ') then
         read (string,*,err=10,end=10)  ybox
      else if (keyword(1:7) .eq. 'Z-AXIS ') then
         read (string,*,err=10,end=10)  zbox
      else if (keyword(1:7) .eq. 'A-AXIS ') then
         read (string,*,err=10,end=10)  xbox
      else if (keyword(1:7) .eq. 'B-AXIS ') then
         read (string,*,err=10,end=10)  ybox
      else if (keyword(1:7) .eq. 'C-AXIS ') then
         read (string,*,err=10,end=10)  zbox
      else if (keyword(1:6) .eq. 'ALPHA ') then
         read (string,*,err=10,end=10)  alpha
      else if (keyword(1:5) .eq. 'BETA ') then
         read (string,*,err=10,end=10)  beta
      else if (keyword(1:6) .eq. 'GAMMA ') then
         read (string,*,err=10,end=10)  gamma
      else if (keyword(1:11) .eq. 'OCTAHEDRON ') then
         octahedron = .true.
      else if (keyword(1:11) .eq. 'SPACEGROUP ') then
         call getword (record,spacegrp,next)
      else if (keyword(1:12) .eq. 'NO-SYMMETRY ' .or.&
      &keyword(1:11) .eq. 'NOSYMMETRY ') then
         nosymm = .true.
      end if
10    continue
   end do
!
!     use periodic boundary conditions if a cell was defined
!
   boxmax = max(xbox,ybox,zbox)
   if (boxmax .ne. 0.0d0)  use_bounds = .true.
!
!     return error for truncated octahedron
!
   if (octahedron) then
      if (rank.eq.0) then
         write(iout,*) 'Truncated octahedron not implemented yet'
      end if
      call fatal
   end if
!
!     set unspecified periodic boundary box lengths and angles
!
   if (use_bounds) then
      if (xbox .eq. 0.0d0)  xbox = boxmax
      if (ybox .eq. 0.0d0)  ybox = xbox
      if (zbox .eq. 0.0d0)  zbox = xbox
      if (alpha .eq. 0.0d0)  alpha = 90.0d0
      if (beta .eq. 0.0d0)  beta = 90.0d0
      if (gamma .eq. 0.0d0)  gamma = 90.0d0
!
!     determine the general periodic boundary lattice type
!
      if (nosymm) then
         triclinic = .true.
      else if (alpha.eq.90.0d0 .and. beta.eq.90.0d0&
      &.and. gamma.eq.90.0d0) then
         orthogonal = .true.
      else if (alpha.eq.90.0d0 .and. gamma.eq.90.0d0) then
         monoclinic = .true.
      else
         triclinic = .true.
      end if
   end if
!
!     check for proper use of truncated octahedron boundary
!
   if (octahedron) then
      if (xbox.eq.ybox .and. xbox.eq.zbox .and. orthogonal) then
         orthogonal = .false.
         monoclinic = .false.
         triclinic = .false.
      else
         write (iout,20)
20       format (/,' UNITCELL  --  Truncated Octahedron',&
         &' Incompatible with Defined Cell')
         call fatal
      end if
   end if
!
!     set the system extent for nonperiodic Ewald summation
!
   if (.not. use_bounds) then
      call extent (rmax)
      xbox = 2.0d0 * (rmax+max(ewaldcut,dewaldcut))
      ybox = xbox
      zbox = xbox
      alpha = 90.0d0
      beta = 90.0d0
      gamma = 90.0d0
      orthogonal = .true.
!         call lattice
!         boundary = 'NONE'
!         dens = 0.75d0
   end if
!!
!!     return error for non orthorombic unit cells
!!
!   if ((alpha.ne.90d0).or.(beta.ne.90d0).or.(gamma.ne.90d0)) then
!      if (rank.eq.0) then
!         write(iout,*) 'Only orthorombic unit cells are implemented'
!      end if
!      call fatal
!   end if
!
   return
end
