!
!     sorbonne university
!     washington university in saint louis
!     university of texas at austin
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine elj1cu  --  Lennard-Jones energy & derivatives ##
!     ##                                                            ##
!     ################################################################
!
!
!     "ehal1" calculates the Lennard-Jones van der waals energy and
!     its first derivatives with respect to cartesian coordinates
!
#define TINKER_CUF
#include  "tinker_macro.h"
module eljcu
   use cudafor
   use tinheader,only: ti_p
   use tintypes ,only: real3
   use sizes    ,only: maxclass,maxvalue
#if TINKER_SINGLE_PREC + TINKER_MIXED_PREC
   use libm     ,only: f_sqrt=>TINKERHP_LIBM_SQRT
#endif
   use reduction,only: RED_BUFF_SIZE
   use sizes    ,only: maxgrp
   use vdw      ,only: vdw_lcut2,vdweAbsurd
   use vdwpot   ,only: ARITHMETIC_RL,GEOMETRIC_RL

   implicit none
   private
   integer,parameter :: VDW_BLOCK_DIM=128,BLOCK_SIZE=32,WARP_SIZE=32
   integer(1) one1,two1
#include "atomicOp.h.f90"

   parameter( one1=1, two1=2 )

   public :: lj1_kcu,lj1_shr_kcu,lj1_lgr_kcu,lj3_kcu
   public :: VDW_BLOCK_DIM,BLOCK_SIZE,WARP_SIZE

contains

#include "convert.inc.f90"
#include "image.inc.f90"
#include "midpointimage.inc.f90"
#include "atomicOp.inc.f90"
#include "groups.inc.f90"
#include "pair_lj.inc.f90"

   M_subroutine&
      get_rad(radi,radk,rv,rule)
   implicit none
   integer  ,intent(in)::rule
   real(t_p),intent(in)::radi,radk
   real(t_p) rv
   rv = merge(radi+radk,2.0_ti_p*f_sqrt(radi*radk)&
      ,rule.eq.ARITHMETIC_RL)
   end subroutine
   M_subroutine&
      get_eps(epsi,epsk,ep,rule)
   implicit none
   integer  ,intent(in)::rule
   real(t_p),intent(in)::epsi,epsk
   real(t_p) ep
   ep = merge(f_sqrt(epsi*epsk),0.5_ti_p*(epsi+epsk)&
      ,rule.eq.GEOMETRIC_RL)
   end subroutine

#define __tver__ (__use_grd__+__use_ene__+__use_vir__)
#define __tfea__ (__use_mpi__+__use_softcore__+__use_groups__+__use_lambdadyn__)
#define __sufx__ 1_kcu
#include "eljcu.tpl.f90"
#undef __sufx__
#undef __tfea__
#undef __tver__

#define __tver__ (__use_grd__+__use_ene__+__use_vir__)
#define __tfea__ (__use_mpi__+__use_softcore__+__use_groups__+__use_lambdadyn__+__use_shortRange__)
#define __sufx__ 1_shr_kcu
#include "eljcu.tpl.f90"
#undef __sufx__
#undef __tfea__
#undef __tver__

#define __tver__ (__use_grd__+__use_ene__+__use_vir__)
#define __tfea__ (__use_mpi__+__use_softcore__+__use_groups__+__use_lambdadyn__+__use_longRange__)
#define __sufx__ 1_lgr_kcu
#include "eljcu.tpl.f90"
#undef __sufx__
#undef __tfea__
#undef __tver__

! no lambda derivative in the energy kernel: elj3c_cu never reduces lam_buff,
! whose leftover was added to the derivative of the next gradient
#define __tver__ (__use_ene__+__use_act__)
#define __tfea__ (__use_mpi__+__use_softcore__+__use_groups__)
#define __sufx__ 3_kcu
#include "eljcu.tpl.f90"
#undef __sufx__
#undef __tfea__
#undef __tver__

end module
