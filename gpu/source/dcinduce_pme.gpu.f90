!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     Implemented by Dominique Nocito and Gregory Beran
!     solve the polarization equations with a DC/JI-DIIS algorithm
!
!     literature reference:
!     "Fast Divide-and-Conquer Scheme for Evaluating Polarization
!     in Classical Force Fields" D. Nocito and G. Beran. J. Chem. Phys. 146,
!     114103 (2017)
!
!
#include "tinker_precision.h"

subroutine dc_factorgpu
!
!     compute the direct space contribution to the electric field due to the current value
!     of the induced dipoles
!
   use divcon, only: kofst, km, maxdim, npergrp, zmat, zmatDn
   use domdec, only: rank
#ifdef _OPENACC
   use interfaces ,only: cuPOTRF
   use mdevice    ,only: main_work
#endif
   use tinMemory  ,only: prmem_request
   implicit none
   integer k,mdim,knd,kbeg,inf
!     loop over the k blocks and perform a cholesky factorization
#ifdef _OPENACC
   integer i, j, read0, zst

   call prmem_request(zmatDn,maxdim**2,async=.true.)
#endif

!$acc data present(zmatDn,zmat,npergrp,kofst) async
   do k = 1, km
      mdim = npergrp(k)*3
      if (mdim.gt.0) then
         knd  = kofst(k) + mdim*(mdim+1)/2
         kbeg = kofst(k) + 1
#ifdef _OPENACC
!$acc parallel loop vector_length(32) async
         do i = 0,mdim-1         ! Zmat packed to zmatDn Dense
            zst  = i*mdim - (i*(i-1))/2
!$acc loop vector
            do j = i,mdim-1
               read0  = zst + j-i
               !print*, i,j,mdim,kbeg,read0
               zmatDn(i*mdim + j+1) = zmat(kbeg+read0)
            end do
         end do

!$acc host_data use_device(zmatDn)
         call cuPOTRF(mdim,zmatDn,mdim,main_work%stream)
!$acc end host_data
!         call DPOTRF("L",mdim,zmatDn,mdim,inf)

!$acc parallel loop vector_length(32) async
         do i = 0,mdim-1           ! Write result back in packed format of zmat
            zst = mdim*i - (i*(i-1))/2
!$acc loop vector
            do j = i,mdim-1
               zmat(kbeg+zst + j-i) = zmatDn(i*mdim + j+1)
            end do
         end do
#else
         call M_PPTRF("L",mdim,zmat(kbeg:knd),inf)
         if(inf .ne. 0)then
            print*,rank,k,"error ",inf,"with factorization of zmat"
         end if
#endif
      end if
   end do
!$acc end data
end

subroutine pc_dc_tmatxb_pmegpu(nrhs,dodiag,mu,efi)
!
!     Compute the direct space contribution to the electric field due to the current value
!     of the induced dipoles
!
   use atmlst   , only: poleglob, poleglobnl
   use atoms    , only: x, y, z
   use divcon   , only: grplst, ytab
   use domdec   , only: loc
   use inform   , only: deb_Path
   use mpole    , only: ipole, npolebloc, npoleloc, npolelocnl, poleloc, pollist
   use neigh    , only: elst, nelst
   use polar    , only: polarity
   use shunt    , only: cut2
   use tinheader, only: ti_p
   implicit none
   integer i,nrhs,iglob,kglob,kbis,iipole,kkpole,kkpoleloc
   integer ipoleloc,l
   real(t_p)  mu(3,nrhs,*), efi(3,nrhs,npolebloc)
   logical dodiag
   integer j, ii, kkk, irhs, tpos
   real(t_p) dx, dy, dz, d2
   real(t_p) dukx, duky, dukz, pukx, puky, pukz
   real(t_p) duix, duiy, duiz, puix, puiy, puiz
   real(t_p)  zero, one, f50
   real(t_p)  cutoff2
   save    zero, one, f50
   character*10 mode

   if (deb_Path)&
      &write(*,'(4x,a)') 'pc_dc_tmatxb_pmegpu'

   zero = 0.0d0
   one  = 1.0d0
   f50  = 50.d0
!
!     initialize the result vector
!
   do i = 1, npolebloc
      do irhs = 1, nrhs
         do j = 1, 3
            efi(j,irhs,i) = zero
         end do
      end do
   end do

!
!     gather some parameters, then set up the damping factors.
!
   mode = 'EWALD'
   call switch (mode)
   cutoff2 = cut2
   tpos = 1
!
   do ii = 1, npolelocnl
      iipole = poleglobnl(ii)
      iglob = ipole(iipole)
      l = grplst(iglob)
      i = loc(iglob)
      ipoleloc = poleloc(iipole)
      if (i.eq.0) cycle
      duix = mu(1,1,ipoleloc)
      duiy = mu(2,1,ipoleloc)
      duiz = mu(3,1,ipoleloc)
      puix = mu(1,2,ipoleloc)
      puiy = mu(2,2,ipoleloc)
      puiz = mu(3,2,ipoleloc)
!
      do kkk = 1,nelst(ii)
         kglob = elst(kkk,ii)
!
!     only build induced field for interactons outside of a block
!     check if the atoms are in the same block
!
         if(l .ne. grplst(kglob) .or. l .lt. 0)then
            kkpole = pollist(kglob)
            kbis = loc(kglob)
            kkpoleloc = poleloc(kkpole)
            if (kkpoleloc.eq.0) cycle
            dx = x(kglob) - x(iglob)
            dy = y(kglob) - y(iglob)
            dz = z(kglob) - z(iglob)
            call image(dx,dy,dz)
            d2 = dx*dx + dy*dy + dz*dz
            if (d2.le.cutoff2) then
               dukx = mu(1,1,kkpoleloc)
               duky = mu(2,1,kkpoleloc)
               dukz = mu(3,1,kkpoleloc)
               pukx = mu(1,2,kkpoleloc)
               puky = mu(2,2,kkpoleloc)
               pukz = mu(3,2,kkpoleloc)

               efi(1,1,ipoleloc) = efi(1,1,ipoleloc)&
                  &+ ytab(tpos)*dukx + ytab(tpos+1)*duky + ytab(tpos+2)*dukz
               efi(2,1,ipoleloc) = efi(2,1,ipoleloc)&
                  &+ ytab(tpos+1)*dukx + ytab(tpos+3)*duky + ytab(tpos+4)*dukz
               efi(3,1,ipoleloc) = efi(3,1,ipoleloc)&
                  &+ ytab(tpos+2)*dukx + ytab(tpos+4)*duky + ytab(tpos+5)*dukz

               efi(1,2,ipoleloc) = efi(1,2,ipoleloc)&
                  &+ ytab(tpos)*pukx + ytab(tpos+1)*puky + ytab(tpos+2)*pukz
               efi(2,2,ipoleloc) = efi(2,2,ipoleloc)&
                  &+ ytab(tpos+1)*pukx + ytab(tpos+3)*puky + ytab(tpos+4)*pukz
               efi(3,2,ipoleloc) = efi(3,2,ipoleloc)&
                  &+ ytab(tpos+2)*pukx + ytab(tpos+4)*puky + ytab(tpos+5)*pukz
!
               efi(1,1,kkpoleloc) = efi(1,1,kkpoleloc)&
                  &+ ytab(tpos)*duix + ytab(tpos+1)*duiy + ytab(tpos+2)*duiz
               efi(2,1,kkpoleloc) = efi(2,1,kkpoleloc)&
                  &+ ytab(tpos+1)*duix + ytab(tpos+3)*duiy + ytab(tpos+4)*duiz
               efi(3,1,kkpoleloc) = efi(3,1,kkpoleloc)&
                  &+ ytab(tpos+2)*duix + ytab(tpos+4)*duiy + ytab(tpos+5)*duiz

               efi(1,2,kkpoleloc) = efi(1,2,kkpoleloc)&
                  &+ ytab(tpos)*puix + ytab(tpos+1)*puiy + ytab(tpos+2)*puiz
               efi(2,2,kkpoleloc) = efi(2,2,kkpoleloc)&
                  &+ ytab(tpos+1)*puix + ytab(tpos+3)*puiy + ytab(tpos+4)*puiz
               efi(3,2,kkpoleloc) = efi(3,2,kkpoleloc)&
                  &+ ytab(tpos+2)*puix + ytab(tpos+4)*puiy + ytab(tpos+5)*puiz
               tpos = tpos + 6
            end if
         end if
      end do

   end do
   if(dodiag) then
!
!     if dodiag is true, also compute the "self-induced" field,
!     i.e., the diagonal portion of the matrix/vector product.
!
      do i = 1, npoleloc
         iipole = poleglob(i)
         if (polarity(iipole) .eq. 0_ti_p) then
            cycle
         else
            do irhs = 1, nrhs
               do j = 1, 3
                  efi(j,irhs,i) = efi(j,irhs,i) +&
                     &mu(j,irhs,i)/polarity(iipole)
               end do
            end do
         end if
      end do
   end if

end
