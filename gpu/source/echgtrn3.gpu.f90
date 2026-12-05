!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine echgtrn3  --  charge transfer energy & derivs  ##
!     ##                                                            ##
!     ################################################################
!
!
!     "echgtrn1" calculates the charge transfer energy and first
!     derivatives with respect to Cartesian coordinates
!
!
#include "tinker_macro.h"
subroutine echgtrn3gpu
   implicit none
#ifdef _OPENACC
   call echgtrn3c_cu
#else
   call echgtrn3
#endif
end subroutine
!
!
!     ####################################################################
!     ##                                                                ##
!     ##  subroutine echgtrn1cgpu  --  charge transfer derivs via list  ##
!     ##                                                                ##
!     ####################################################################
!
!
!     "echgtrn1cgpu" calculates the charge transfer energy and first
!     derivatives using a pairwise neighbor list on device
!
!
subroutine echgtrn3c_cu
#ifdef _OPENACC
   use action ,only: nect
   use atoms
   use atmlst
   use bound
   use cell
   use chgpot
   use chgtrn
   use ctrpot
   use couple
   use ctrpot
   use cutoff
   use deriv
   use domdec
   use echgtrncu
   use energi
   use group
   use inform ,only: deb_Path, minmaxone
   use mplpot
   use mpole
   use mutant ,only: mutInt,elambda
   use neigh  ,only:ipole_s=>celle_glob,pglob_s=>celle_pole&
      &, loc_s=>celle_loc, ieblst, eblst&
      &, x_s=>celle_x, y_s=>celle_y, z_s=>celle_z&
      &, seblst_s=>shorteblst,iseblst_s=>ishorteblst
   use potent
   use shunt
   use tinheader
   use usage
   use mdevice, only: check_launch_kernel, main_work, grid_dim
   use reduction, only: ered_buf1,lam_buff,vred_buff,nred_buff,&
      &reduce_energy_action
   use virial
   implicit none
   integer   i,st,gS,elsI
   real(t_p) p_xbeg,p_xend,p_ybeg,p_yend,p_zbeg,p_zend,rinv&
      &,ctrnshortcut2,f
   character*11 mode
   character*64 srami
!
   if (nct.eq.0) return
   if (deb_Path) then
      srami = 'echgtrn3c_cu'
      if (use_chgtrnshort) then
         srami=trim(srami)//' SHORT'
      else if (use_chgtrnlong) then
         srami=trim(srami)//' LONG'
      end if
      write(*,*) trim(srami)
   end if

   mode = 'CHGTRN'
!
!     set the coefficients for the switching function
!
   call switch (mode)
!     the short range part uses the switch of the whole term, whose taper
!     it applies; its pairs stop at the short range cutoff (s = 0 beyond)
   if (use_chgtrnshort) off2 = ctrnshortcut**2
   ctrnshortcut2 = merge&
      &((ctrnshortcut-shortheal)**2,zeror,use_chgtrnlong)
   p_xbeg = xbegproc(rank+1)
   p_xend = xendproc(rank+1)
   p_ybeg = ybegproc(rank+1)
   p_yend = yendproc(rank+1)
   p_zbeg = zbegproc(rank+1)
   p_zend = zendproc(rank+1)
   rinv   = 1.0d0/real(cut-off,r_p)
   st     = 2*npolelocnlb_pair+1

   !set conversion factor
   f      = electric / dielec

   !set kernel ressources
   elsI   = merge(nshortpolelocnlb2_pair,npolelocnlb2_pair&
      &,use_chgtrnshort)
   gs     = grid_dim(elsI,BLOCK_DIM)

   if      (use_chgtrnshort) then
      __TINKER_FATAL__
   else if (use_chgtrnlong) then
!!$acc host_data use_device(ipole_s,pglob_s,loc_s,ieblst,eblst
!!$acc    ,x_s,y_s,z_s
!!$acc    ,chgct,dmpct,grplist,wgrp,dect,ered_buf1,vred_buff,nred_buff
!!$acc    ,mcorrect_ik,mcorrect_scale,ipole,loc,x,y,z)
!      call echgtrn3l_kcu<<<gS,BLOCK_DIM,0,main_work%stream>>>
!           ( ipole_s,pglob_s,loc_s,ieblst,eblst,x_s,y_s,z_s,chgct&
!           , dmpct,mutInt,grplist,wgrp&
!           , dect,ered_buf1,lam_buff,vred_buff,nred_buff&
!           , npolelocnl, nbloc, npolelocnlb, npolelocnlb2_pair&
!           , ctrntyp_ID, use_group, use_lambdadyn&
!           , f,elambda,ctrnshortcut,ctrnshortcut2,off2,off,cut2,shortheal,rinv&
!           , p_xbeg,p_xend,p_ybeg,p_yend,p_zbeg,p_zend&
!           , mcorrect_ik, mcorrect_scale, ipole, loc, x, y, z&
!           , n_mscale&
!           )
!      call check_launch_kernel("echgtrn3l_kcu")
!!$acc end host_data
   else
!$acc host_data use_device(ipole_s,pglob_s,loc_s,ieblst,eblst &
!$acc    ,x_s,y_s,z_s &
!$acc    ,chgct,dmpct,grplist,wgrp,mutInt,dect,ered_buf1,lam_buff,vred_buff,nred_buff &
!$acc    ,mcorrect_ik,mcorrect_scale,ipole,loc,x,y,z)
      call echgtrn3_kcu<<<gS,BLOCK_DIM,0,main_work%stream>>>&
          ( ipole_s,pglob_s,loc_s,ieblst,eblst(st),x_s,y_s,z_s&
          , chgct,dmpct,mutInt,grplist,wgrp&
          , dect,ered_buf1,lam_buff,vred_buff,nred_buff&
          , npolelocnl, nbloc, npolelocnlb, npolelocnlb2_pair&
          , ctrntyp_ID, use_group, use_lambdadyn&
          , f,elambda,ctrnshortcut,ctrnshortcut2,off2,off,cut2,shortheal,rinv&
          , p_xbeg,p_xend,p_ybeg,p_yend,p_zbeg,p_zend&
          , mcorrect_ik, mcorrect_scale, ipole, loc, x, y, z&
          , n_mscale&
          , nproc,ngrp)
      call check_launch_kernel("echgtrn3_kcu")
!$acc end host_data
   end if

   call reduce_energy_action(ect,nect,ered_buf1,main_work%queue)
#else
   __TINKER_FATAL__
#endif
end
