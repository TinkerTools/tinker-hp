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
!
!     "cutoffs" initializes and stores spherical energy cutoff
!     distance windows and Ewald sum cutoffs,
!     and the pairwise neighbor generation method
!
!
#include "tinker_macro.h"
subroutine cutoffs
   use atoms  ,only: n
   use mlpot    ,only: mlpotcut,mlpot_rfield
   use bound
   use cutoff
   use config ,only: count_key_records,fetch_key_record
   use domdec
   use iounit
   use mdstuf ,only: integrate
   use neigh
   use potent ,only: use_dewald,use_vdw,use_disp,use_mpole,use_polar&
      &,use_chgtrn,use_repuls,use_charge
   use status ,only: failed,status_t
   use tinheader
   use beads, only: centroid_recip
   implicit none
   integer i,next
   real(t_p) big,value
   real(t_p) readBuf
   logical truncate
   logical ewaldshort_set,dewaldshort_set
   logical chgcut_set,mpolecut_set,mpoletaper_set
   logical, save :: noticed = .false.
   character*20 keyword
   character*240 record
   character*240 string
   type(status_t) key_status
!
!
!     set defaults for spherical energy cutoff distances
!
   integrate = 'VERLET'
   big       = 1.0d12
   if (use_bounds) then
      vdwcut   = 9.0_ti_p
      dispcut  = 9.0_ti_p
      repcut   = 9.0_ti_p
      ctrncut  = 9.0_ti_p
      chgcut   = 9.0_ti_p
      mpolecut = 9.0_ti_p
   else
      vdwcut   = big
      dispcut  = big
      repcut   = big
      ctrncut  = big
      chgcut   = big
      mpolecut = big
   end if
   repcut        = 6.0_ti_p
   ctrncut       = 6.0_ti_p
   mlpotcut      = -1.0_ti_p
   mlpot_rfield  = 0.0_ti_p
   ewaldcut      = 7.0_ti_p
   ewaldshortcut = 5.0_ti_p
   repshortcut   = 4.0_ti_p
   dispshortcut  = 7.0_ti_p
   dewaldcut     = 7.0_ti_p
   dewaldshortcut= 5.0_ti_p
   ctrnshortcut  = 4.0_ti_p
   mpoleshortcut = 5.0_ti_p
   chgshortcut   = 5.0_ti_p
   vdwshortcut   = 7.0_ti_p
   ddcut         = 0.0_ti_p
   readBuf       = a_init
!
   shortheal = 0.5_ti_p
!
!     set defaults for tapering, neighbor buffers
!
   vdwtaper   = 0.90_ti_p
   reptaper   = 0.90_ti_p
   disptaper  = 0.90_ti_p
   ctrntaper  = 0.90_ti_p
   chgtaper   = 0.65_ti_p
   mpoletaper = 0.65_ti_p
!
!     set defaults for Ewald sum, tapering style and neighbor method
!
   use_ewald = .false.
   truncate  = .false.
   ewaldshort_set  = .false.
   dewaldshort_set = .false.
   chgcut_set      = .false.
   mpolecut_set    = .false.
   mpoletaper_set  = .false.
   use_list  = .true.
   ! the keyfile terms are read: a term turned off (*TERM NONE, MLPOT ONLY)
   ! builds no list, whose cutoff then needs not fit in the box
   use_vlist = use_vdw
   use_dlist = use_disp
   use_mlist = use_mpole .or. use_polar .or. use_chgtrn .or. use_repuls
   use_clist = use_charge
   use_shortvlist = .false.
   use_shortdlist = .false.
   use_shortmlist = .false.
   use_shortclist = .false.
   rebuild_lst    = .true.
!
!      set default for neighbor list update, reference = 20 for a 2fs time step
!
   ineigup = 20
!
!     set default buffer for nblist
!
#if TINKER_SINGLE_PREC+TINKER_MIXED_PREC
   defaultlbuffer  = merge( 0.4,0.7,(n.gt.95000) )
   defaultlbuffer1 = merge( 0.5,1.0,(n.gt.95000) )
#else
   defaultlbuffer  = 2.0
   defaultlbuffer1 = 2.0
#endif
!
!     search the keywords for various cutoff parameters
!
   do i = 1, count_key_records()
      next = 1
      call fetch_key_record (i,record,key_status)
      if (failed(key_status)) then
         write (0,'(/,a)') trim(key_status%message)
         call fatal
      end if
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
         vdwcut  = value
         mpolecut = value
         ewaldcut = value
         dispcut = value
         repcut  = value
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
      else if (keyword(1:11) .eq. 'CHG-CUTOFF ') then
         chgcut_set = .true.
         read (string,*,err=10,end=10)  chgcut
      else if (keyword(1:13) .eq. 'MPOLE-CUTOFF ') then
         mpolecut_set = .true.
         read (string,*,err=10,end=10)  mpolecut
      else if (keyword(1:14) .eq. 'CHGTRN-CUTOFF ') then
         read (string,*,err=10,end=10)  ctrncut
      else if (keyword(1:19) .eq. 'CHGTRNSHORT-CUTOFF ') then
         read (string,*,err=10,end=10)  ctrnshortcut
      else if (keyword(1:13) .eq. 'MLPOT-CUTOFF ') then
         read (string,*,err=10,end=10)  mlpotcut
      else if (keyword(1:13) .eq. 'MLPOT-RFIELD ') then
         read (string,*,err=10,end=10)  mlpot_rfield
!
!     get distance for initialization of energy switching
!
      else if (keyword(1:6) .eq. 'TAPER ') then
         read (string,*,err=10,end=10)  value
         vdwtaper  = value
         chgtaper  = value
         mpoletaper = value
         disptaper = value
         reptaper  = value
         ctrntaper = value
      else if (keyword(1:10) .eq. 'VDW-TAPER ') then
         read (string,*,err=10,end=10)  vdwtaper
      else if (keyword(1:13) .eq. 'REPULS-TAPER ') then
         read (string,*,err=10,end=10)  reptaper
      else if (keyword(1:11) .eq. 'DISP-TAPER ') then
         read (string,*,err=10,end=10)  disptaper
      else if (keyword(1:12) .eq. 'MPOLE-TAPER ') then
         mpoletaper_set = .true.
         read (string,*,err=10,end=10)  mpoletaper
      else if (keyword(1:13) .eq. 'CHGTRN-TAPER ') then
         read (string,*,err=10,end=10)  ctrntaper
!
!     get buffer width for use with pairwise neighbor lists
!
      else if (keyword(1:12) .eq. 'LIST-BUFFER ') then
         read (string,*,err=10,end=10) readBuf
!
!     fetch integrator
!
      else if (keyword(1:11) .eq. 'INTEGRATOR ') then
         call getword (record,integrate,next)
         call upcase (integrate)
      end if
10    continue
   end do
!
!     keyword to include another (bigger than the non bonded ones) cuto.f90 in the
!     spatial decomposition. This will add the processes within this cutoff in the
!     communication routines: positions, indexes, forces
!
   do i = 1, count_key_records()
      next   = 1
      call fetch_key_record (i,record,key_status)
      if (failed(key_status)) then
         write (0,'(/,a)') trim(key_status%message)
         call fatal
      end if
      call upcase (record)
      call gettext (record,keyword,next)
      string = record(next:240)
      if (keyword(1:15) .eq. 'DD-CUTOFF ') then
         read (string,*,err=100,end=100)  ddcut
         if (rank.eq.0) write(iout,1000) ddcut
      end if
1000  format (/,' Additional cutoff for spatial decompostion: ',&
      &F14.5)
100   continue
   end do

   mlpot_rfield = max(mlpot_rfield,mlpotcut)

   !Default buffer
   if (integrate.eq.'RESPA1'.or.integrate.eq.'BAOABRESPA1') then
      lbuffer = defaultlbuffer1
   else
      lbuffer = defaultlbuffer
   end if

   ! Change buffer if keyword
   if (readBuf .ne. a_init) lbuffer = readBuf

   ! Return an error if PME is not used
   if (.not.(use_ewald)) then
      if (rank.eq.0)&
      &write (*,*) 'This program is only compatible with PME'
      call fatal
   end if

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

   !apply any Ewald cutoff to charge and multipole terms
   if (use_ewald) then
      mpolecut      = ewaldcut
      mpoleshortcut = ewaldshortcut
      chgcut        = ewaldcut
      chgshortcut   = ewaldshortcut
   end if
!
!     the Ewald real space sums take EWALD-CUTOFF and are not switched:
!     say so once for the keywords that would set them
!
   if (rank.eq.0 .and. .not.noticed) then
      if (chgcut_set)  write (iout,30)  'CHG-CUTOFF'
      if (mpolecut_set)  write (iout,30)  'MPOLE-CUTOFF'
      if (mpoletaper_set)  write (iout,40)
   end if
   noticed = .true.
30 format (' CUTOFFS  --  ',a,' Has No Effect, EWALD-CUTOFF Is Used')
40 format (' CUTOFFS  --  MPOLE-TAPER Has No Effect, the Ewald Real',&
   &' Space Sums Are Not Switched')
   if (use_dewald) then
      dispcut = dewaldcut
      dispshortcut = dewaldshortcut
   end if
!
!     convert any tapering percentages to absolute distances
!
   if (vdwtaper   .lt. 1.0_ti_p) vdwtaper   = vdwtaper  * vdwcut
   if (reptaper   .lt. 1.0_ti_p) reptaper   = reptaper  * repcut
   if (disptaper  .lt. 1.0_ti_p) disptaper  = disptaper * dispcut
   if (ctrntaper  .lt. 1.0_ti_p) ctrntaper  = ctrntaper * ctrncut
   if (mpoletaper .lt. 1.0_ti_p) mpoletaper = mpoletaper* mpolecut
   if (chgtaper   .lt. 1.0_ti_p) chgtaper   = chgtaper  * chgcut
!
!     apply truncation cutoffs if they were requested
!
   if (truncate) then
      vdwtaper   = big
      reptaper   = big
      disptaper  = big
      chgtaper   = big
      mpoletaper = big
      ctrntaper  = big
   end if
   call update_lbuffer(lbuffer)
end

subroutine update_lbuffer(list_buff)
   use argue
   use bath
   use cutoff
   use neigh
   use tinheader
   implicit none
   real(t_p),intent(in):: list_buff
   real(r_p) dt
!
!     set buffer region limits for pairwise neighbor lists
!
   lbuffer    = list_buff
   lbuf2      = (0.5_ti_p*lbuffer)**2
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

   ! Update ineigup
   read(arg(3),*,err=30,end=30) dt           ! Fetch timestep among arguments
   dt         = dt*0.001_re_p  ! Convert to picoseconds

   if (.not.isothermal .and. .not.isobaric) then  !Microcanonical (NVE)
      ineigup = max( 1,int(((real(lbuffer,r_p)*0.015_re_p)/dt)+1d-3))
   else
      ineigup = max( 1,int(((real(lbuffer,r_p)*0.02_re_p)/dt)+1d-3) )
   end if
30 continue
end subroutine
