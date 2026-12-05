!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine cutoffs  --  set distance                      ##
!     ##                                                            ##
!     ################################################################
!
!> @file cutoffs.f90
!> @brief Cutoff distances, tapering windows and neighbor list settings.
!
!> @brief Initializes and stores the spherical energy cutoff distances, the
!> tapering windows, the Ewald sum cutoffs and the pairwise neighbor list
!> settings (module cutoff and neigh), in Angstrom.
!>
!> Sets the defaults, reads the cutoff, short range (RESPA1) cutoff, taper,
!> SHORT-HEAL, TRUNCATE, LIST-BUFFER and DD-CUTOFF keywords, then applies
!> the cutoffs chosen from Python. Stops with an error if the EWALD keyword
!> is absent (only PME is supported). Short Ewald cutoffs above the full
!> ones are reduced to them, the charge and multipole (resp. dispersion)
!> cutoffs are set to the Ewald (resp. dispersion Ewald) ones, taper values
!> below 1 are converted from fractions of the cutoff to distances, and the
!> neighbor list buffers are set by update_lbuffer.
!> @ingroup neighbors
subroutine cutoffs
   use bound
   use cutoff
   use domdec
   use keys
   use inform
   use iounit
   use neigh
   use potent
   use pyoverride, only: apply_python_cutoffs
   implicit none
   integer i,next
   real*8 big,value
   logical truncate
   logical ewaldshort_set,dewaldshort_set
   logical, save :: noticed = .false.
   character*13 chgcut_key,mpolecut_key,chgtaper_key,mpoletaper_key
   character*20 keyword
   character*240 record
   character*240 string
!
   if (deb_Path) write(iout,*), 'cutoffs '
!
!
!     set defaults for spherical energy cutoff distances
!
   big = 1.0d12
   if (use_bounds) then
      vdwcut = 9.0d0
      dispcut = 9.0d0
      repcut = 9.0d0
      ctrncut = 9.0d0
      chgcut = 9.0d0
      mpolecut = 9.0d0
   else
      vdwcut = big
      dispcut = big
      repcut = big
      ctrncut = big
      chgcut = big
      mpolecut = big
   end if
   repcut = 6.0d0
   ctrncut = 6.0d0
   ewaldcut = 7.0d0
   ewaldshortcut = 5.0d0
   repshortcut = 4.0d0
   dispshortcut = 7.0d0
   dewaldcut = 7.0d0
   dewaldshortcut = 5.0d0
   ctrnshortcut = 4.0d0
   mpoleshortcut = 5.0d0
   chgshortcut = 5.0d0
   vdwshortcut = 7.0d0
   ddcut = 0.0d0
!
   shortheal = 0.5d0
!
!     set defaults for tapering, neighbor buffers
!
   vdwtaper = 0.90d0
   reptaper = 0.90d0
   disptaper = 0.90d0
   ctrntaper = 0.90d0
   chgtaper = 0.65d0
   mpoletaper = 0.65d0
   lbuffer = 2.0d0
!
!     set defaults for Ewald sum, tapering style and neighbor method
!
   use_ewald = .false.
   use_dewald = .false.
   truncate = .false.
   ewaldshort_set = .false.
   dewaldshort_set = .false.
   chgcut_key = ' '
   mpolecut_key = ' '
   chgtaper_key = ' '
   mpoletaper_key = ' '
   use_list = .true.
   use_vlist = .true.
   use_dlist = .true.
   use_mlist = .true.
   use_clist = .true.
   use_shortvlist = .false.
   use_shortmlist = .false.
   use_shortclist = .false.
   use_shortdlist = .false.
!
!      set default for neighbor list update, reference = 20 for a 2fs time step
!
   ineigup = 20
!
!     search the keywords for various cutoff parameters
!
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      string = record(next:240)
!
!     get values related to use of Ewald summation
!
      if (keyword(1:6) .eq. 'EWALD ') then
         use_ewald = .true.
      else if (keyword(1:13) .eq. 'EWALD-CUTOFF ') then
         read (string,*,err=10,end=10)  ewaldcut
      else if (keyword(1:18) .eq. 'EWALDSHORT-CUTOFF ') then
         read (string,*,err=10,end=10)  ewaldshortcut
         ewaldshort_set = .true.
      else if (keyword(1:11) .eq. 'SHORT-HEAL ') then
         read (string,*,err=10,end=10)  shortheal
!
!     get values related to use of Ewald for dispersion
!
      else if (keyword(1:7) .eq. 'DEWALD ') then
         use_dewald = .true.
      else if (keyword(1:14) .eq. 'DEWALD-CUTOFF ') then
         read (string,*,err=10,end=10)  dewaldcut
      else if (keyword(1:19) .eq. 'DEWALDSHORT-CUTOFF ') then
         read (string,*,err=10,end=10)  dewaldshortcut
         dewaldshort_set = .true.

!     get values for the tapering style and neighbor method
!
      else if (keyword(1:9) .eq. 'TRUNCATE ') then
         truncate = .true.
!
!     get the cutoff radii for potential energy functions
!
      else if (keyword(1:7) .eq. 'CUTOFF ') then
         read (string,*,err=10,end=10)  value
         vdwcut = value
         mpolecut = value
         ewaldcut = value
         dispcut = value
         repcut = value
         ctrncut = value
      else if (keyword(1:11) .eq. 'VDW-CUTOFF ') then
         read (string,*,err=10,end=10)  vdwcut
      else if (keyword(1:16) .eq. 'VDWSHORT-CUTOFF ') then
         read (string,*,err=10,end=10)  vdwshortcut
      else if (keyword(1:14) .eq. 'REPULS-CUTOFF ') then
         read (string,*,err=10,end=10)  repcut
      else if (keyword(1:19) .eq. 'REPULSSHORT-CUTOFF ') then
         read (string,*,err=10,end=10)  repshortcut
      else if (keyword(1:12) .eq. 'DISP-CUTOFF ') then
         read (string,*,err=10,end=10)  dispcut
      else if (keyword(1:17) .eq. 'DISPSHORT-CUTOFF ') then
         read (string,*,err=10,end=10)  dispshortcut
      else if (keyword(1:11) .eq. 'CHG-CUTOFF ' .or.&
      &keyword(1:14) .eq. 'CHARGE-CUTOFF ') then
         chgcut_key = keyword
         read (string,*,err=10,end=10)  chgcut
      else if (keyword(1:13) .eq. 'MPOLE-CUTOFF ') then
         mpolecut_key = keyword
         read (string,*,err=10,end=10)  mpolecut
      else if (keyword(1:14) .eq. 'CHGTRN-CUTOFF ') then
         read (string,*,err=10,end=10)  ctrncut
      else if (keyword(1:19) .eq. 'CHGTRNSHORT-CUTOFF ') then
         read (string,*,err=10,end=10)  ctrnshortcut
!
!     get distance for initialization of energy switching
!
      else if (keyword(1:6) .eq. 'TAPER ') then
         read (string,*,err=10,end=10)  value
         vdwtaper = value
         chgtaper = value
         mpoletaper = value
         disptaper = value
         reptaper = value
         ctrntaper = value
      else if (keyword(1:10) .eq. 'VDW-TAPER ') then
         read (string,*,err=10,end=10)  vdwtaper
      else if (keyword(1:13) .eq. 'REPULS-TAPER ') then
         read (string,*,err=10,end=10)  reptaper
      else if (keyword(1:11) .eq. 'DISP-TAPER ') then
         read (string,*,err=10,end=10)  disptaper
      else if (keyword(1:13) .eq. 'CHARGE-TAPER ') then
         chgtaper_key = keyword
         read (string,*,err=10,end=10)  chgtaper
      else if (keyword(1:12) .eq. 'MPOLE-TAPER ') then
         mpoletaper_key = keyword
         read (string,*,err=10,end=10)  mpoletaper
      else if (keyword(1:13) .eq. 'CHGTRN-TAPER ') then
         read (string,*,err=10,end=10)  ctrntaper
!
!     get buffer width for use with pairwise neighbor lists
!
      else if (keyword(1:12) .eq. 'LIST-BUFFER ') then
         read (string,*,err=10,end=10)  lbuffer
      end if
10    continue
   end do
!
!     keyword to include another (bigger than the non bonded ones) cutoff in the
!     spatial decomposition. This will add the processes within this cutoff in the
!     communication routines: positions, indexes, forces
!
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call upcase (record)
      call gettext (record,keyword,next)
      string = record(next:240)
      if (keyword(1:10) .eq. 'DD-CUTOFF ') then
         read (string,*,err=100,end=100)  ddcut
         if (rank.eq.0) write(iout,1000) ddcut
      end if
1000  format (/,' Additional cutoff for spatial decompostion: ',&
      &F14.5)
100   continue
   end do
!
!     return an error if PME is not used
!
   if (.not.(use_ewald)) then
      if (rank.eq.0)&
      &write(iout,*) 'This program is only compatible with PME'
      call fatal
   end if
!
!     cutoffs chosen from python (they take precedence over the keyfile)
!
   call apply_python_cutoffs
!
!     the short range part of the Ewald real space terms (respa1) stops
!     at the short range cutoff: above the cutoff of the term, it would
!     take pairs that the whole term leaves out
!
   if (ewaldshortcut .gt. ewaldcut) then
      if (use_ewald .and. ewaldshort_set .and. rank.eq.0)&
      &write (iout,20)  'EWALDSHORT-CUTOFF',ewaldshortcut,'EWALD-CUTOFF',&
      &ewaldcut
      ewaldshortcut = ewaldcut
   end if
   if (dewaldshortcut .gt. dewaldcut) then
      if (use_dewald .and. dewaldshort_set .and. rank.eq.0)&
      &write (iout,20)  'DEWALDSHORT-CUTOFF',dewaldshortcut,&
      &'DEWALD-CUTOFF',dewaldcut
      dewaldshortcut = dewaldcut
   end if
20 format (' CUTOFFS  --  ',a,' (',f8.3,') above ',a,' (',f8.3,&
   &'): reduced to the latter')
!
!     apply any Ewald cutoff to charge and multipole terms
!
   if (use_ewald) then
      mpolecut = ewaldcut
      mpoleshortcut = ewaldshortcut
      chgcut = ewaldcut
      chgshortcut = ewaldshortcut
   end if
!
!     the Ewald real space sums take EWALD-CUTOFF and are not switched:
!     say so once for the keywords that would set them
!
   if (rank.eq.0 .and. .not.noticed) then
      if (chgcut_key.ne.' ')  write (iout,30)  trim(chgcut_key)
      if (mpolecut_key.ne.' ')  write (iout,30)  trim(mpolecut_key)
      if (chgtaper_key.ne.' ')  write (iout,40)  trim(chgtaper_key)
      if (mpoletaper_key.ne.' ')  write (iout,40)  trim(mpoletaper_key)
   end if
   noticed = .true.
30 format (' CUTOFFS  --  ',a,' Has No Effect, EWALD-CUTOFF Is Used')
40 format (' CUTOFFS  --  ',a,' Has No Effect, the Ewald Real Space',&
   &' Sums Are Not Switched')
   if (use_dewald) then
      dispcut = dewaldcut
      dispshortcut = dewaldshortcut
   end if
!
!     convert any tapering percentages to absolute distances
!
   if (vdwtaper .lt. 1.0d0)  vdwtaper = vdwtaper * vdwcut
   if (reptaper .lt. 1.0d0)  reptaper = reptaper * repcut
   if (disptaper .lt. 1.0d0)  disptaper = disptaper * dispcut
   if (ctrntaper .lt. 1.0d0)  ctrntaper = ctrntaper * ctrncut
   if (mpoletaper .lt. 1.0d0)  mpoletaper = mpoletaper * mpolecut
   if (chgtaper .lt. 1.0d0)  chgtaper = chgtaper * chgcut
!
!     apply truncation cutoffs if they were requested
!
   if (truncate) then
      vdwtaper = big
      reptaper = big
      disptaper = big
      chgtaper = big
      mpoletaper = big
      ctrntaper = big
   end if
!
!     set buffer region limits for pairwise neighbor lists
!
   call update_lbuffer(lbuffer)
   return
end

!> @brief Sets the neighbor list buffer and the squared list radii (cutoff
!> plus buffer) of every pairwise neighbor list.
!>
!> Fills lbuffer, lbuf2 (half buffer squared), vbuf2, cbuf2, dbuf2, mbuf2
!> and their short range counterparts, in Angstrom^2. The multipole lists
!> also serve repulsion and charge transfer, so mbuf2 and mshortbuf2 use
!> the largest of these cutoffs.
!> @param[in] list_buff neighbor list buffer width (Angstrom)
!> @ingroup neighbors
subroutine update_lbuffer(list_buff)
   use cutoff
   use inform
   use iounit
   use neigh
   implicit none
   real*8,intent(in):: list_buff
!
   if (deb_Path) write(iout,*), 'update_lbuffer '
!
!
!     set buffer region limits for pairwise neighbor lists
!
   lbuffer    = list_buff
   lbuf2      = (0.5d0*lbuffer)**2
   vbuf2      = (vdwcut+lbuffer)**2
   cbuf2      = (chgcut+lbuffer)**2
   dbuf2      = (dispcut+lbuffer)**2
!
!     the multipole lists also serve the repulsion and charge transfer
!
   mbuf2      = (max(mpolecut,repcut,ctrncut)+lbuffer)**2
   vshortbuf2 = (vdwshortcut+lbuffer)**2
   cshortbuf2 = (chgshortcut+lbuffer)**2
   mshortbuf2 = (max(mpoleshortcut,repshortcut,ctrnshortcut)+lbuffer)**2
   dshortbuf2 = (dispshortcut+lbuffer)**2

end subroutine
!
!> @brief Turns off the neighbor lists of the potential terms that are off.
!>
!> Called once the terms are known (after mechanic): cutoffs sets every
!> list, and the keyfile terms (*TERM NONE, potoff) or the parameters (no
!> site) turn a term off without its list, which would then be built for
!> nothing and its cutoff checked against the box. The multipole list is
!> kept if any of multipoles, polarization, charge transfer or repulsion
!> is used.
!> @ingroup neighbors
subroutine term_lists
   use cutoff
   use potent
   implicit none
   use_vlist = use_vlist .and. use_vdw
   use_dlist = use_dlist .and. use_disp
   use_clist = use_clist .and. use_charge
   use_mlist = use_mlist .and. (use_mpole .or. use_polar .or. use_chgtrn&
   &.or. use_repuls)
end subroutine
