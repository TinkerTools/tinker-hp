#ifndef PAIR_CHGTRN_INC
#define PAIR_CHGTRN_INC
#include "tinker_cudart.h"
#include "convert.inc.f90"
#include "switch_respa.inc.f90"

M_subroutine duo_chgtrn&
    (r2,xr,yr,zr,chgi,chgk,alphai,alphak,f,scal,fgrp&
    ,rinv,off,ctrnscut,cut2,sheal,ctrntyp,u_grp,u_lamdyn,mutik,elambda,delambdae,e,frc&
    ,ver,fea)
use ctrpot   ,only: CHGT_SEPARATE
use tinTypes ,only: real3
implicit none
integer    ,intent(in):: ctrntyp,ver,fea
integer(1) ,intent(in):: mutik
logical    ,intent(in):: u_grp,u_lamdyn
real(t_p)  ,intent(in):: r2,xr,yr,zr,chgi,chgk,alphai,alphak,fgrp&
    ,f,scal,off,ctrnscut,cut2,sheal,rinv,elambda
real(t_p)  ,intent(inout):: delambdae,e
type(real3),intent(out):: frc

integer    grd,ene,sca,grp,shr,lgr,lbd
real(t_p)  rik,rr1,expi,expk,de,chgik,alphaik
real(t_p)  r,rr,r3,taper,dtaper
real(t_p)  s,ds
parameter(grd=__use_grd__,ene=__use_ene__,sca=__use_sca__&
    ,grp=__use_groups__,shr=__use_shortRange__&
    ,lgr=__use_longRange__&
    ,lbd=__use_lambdadyn__&
    )

rik = f_sqrt(r2)
 !TODO when Loading check alpha[ik] value
 !TODO if (alpha[ik] .eq. 0.0) alpha[ik] = 100.0
if (ctrntyp .eq. CHGT_SEPARATE) then
   expi = f_exp(-alphai*rik)
   expk = f_exp(-alphak*rik)
   IF (IAND(ver,ene).NE.0)  e=-chgi*expk - chgk*expi
   IF (IAND(ver,grd).NE.0) de= chgi*expk*alphak + chgk*expi*alphai
else
   !associate(chgik=>expi,alphaik=>expk)
      chgik   = f_sqrt(f_abs(chgi*chgk))
      alphaik = 0.5* (alphai+alphak)
      IF (IAND(ver,ene).NE.0)  e= -chgik* f_exp(-alphaik*rik)
      IF (IAND(ver,grd).NE.0) de= -e* alphaik
   !end associate
end if

IF (IAND(ver,sca).NE.0) THEN
   IF (IAND(ver,ene).NE.0) e  = f*  e* scal
   IF (IAND(ver,grd).NE.0) de = f* de* scal
ELSE
   IF (IAND(ver,ene).NE.0) e  = f* e
   IF (IAND(ver,grd).NE.0) de = f* de
END IF
!
!     use energy switching if near the cutoff distance (the short range
!     part of respa1 too, so that its part and the long range one add up)
!
if (r2 .gt. cut2) then
   r      = (rik - off)*rinv
   rr     = r  * r
   r3     = rr * r
   taper  = r3 * (6*rr - 15*r + 10)
   dtaper = 30* (r*(1.0-r))*(r*(1.0-r)) *rinv;
   IF (IAND(ver,grd).NE.0) de = e*dtaper + de*taper
   IF (IAND(ver,ene).NE.0)  e = e * taper
end if
!
!     scale the interaction based on its group membership
!
if (IAND(fea,grp).NE.0.and.u_grp) then
   IF (IAND(ver,ene).NE.0)  e =  e* fgrp
   IF (IAND(ver,grd).NE.0) de = de* fgrp
end if
IF (IAND(fea,shr+lgr).NE.0) THEN
   !block
      call switch_respa_inl(rik,ctrnscut,sheal,s,ds)
      IF (IAND(fea,shr).NE.0) THEN
         IF (IAND(ver,grd).NE.0) de = de*s + e*ds
         IF (IAND(ver,ene).NE.0)  e =  e*s
      ELSE
         IF (IAND(ver,grd).NE.0) de = de*(1.0-s) - e*ds
         IF (IAND(ver,ene).NE.0)  e =  e*(1.0-s)
      END IF
   !end block
END IF
!
!     a pair with a mutated site decouples linearly in elambda (scaling
!     the charges alone would leave the environment damped by the
!     ligand alpha); the derivative is the pair energy before the factor
!
IF (IAND(fea,lbd).NE.0) THEN
   delambdae = 0.0
   if (mutik.gt.0) then
      if (u_lamdyn) delambdae = e
      IF (IAND(ver,ene).NE.0)  e = e*elambda
      IF (IAND(ver,grd).NE.0) de = de*elambda
   end if
END IF
!
!     compute the force components for this interaction
!
IF (IAND(ver,grd).NE.0) THEN
   rr1 = rik**(-1)
   frc%x = de * xr * rr1
   frc%y = de * yr * rr1
   frc%z = de * zr * rr1
END IF
end subroutine
#endif
