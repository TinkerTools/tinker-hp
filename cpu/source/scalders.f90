!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  scalderfieldzmat*  --  TCG polarization gradient: scalar    ##
!     ##  products of fields and their derivatives (direct, recip)    ##
!     ##                                                              ##
!     ##################################################################
!
!> @file scalders.f90
!> @brief Derivatives of field scalar products for the TCG polarization gradient.
!
!> @brief Reciprocal space part of the derivatives of the field scalar products
!> needed by the truncated conjugate gradient (TCG) polarization gradient.
!>
!> No scaling in \f$E_{recip}\f$. Given a pair of vectors a and b, as well
!> as their potential and subsequent derivatives fphia, fphib, returns
!> \f$\langle a, dE_{recip}/dr \rangle + \langle b, dE_{recip}/dr \rangle\f$ in
!> aderec, the same with respect to the permanent dipoles (mu) in admerec
!> and to the permanent quadrupoles (theta) in adterec. Given npair pairs
!> dd(:,:,p), ee(:,:,p), along with their potential and successive
!> derivatives fphid, fphie, computes the reciprocal part of
!> \f$\langle d, T' e \rangle\f$ in adtb. All vectors are given in
!> Cartesian coordinates and converted to fractional ones. For the atoms
!> whose reciprocal space owner (repart) is not this process, the bis
!> arrays (indexed by the reciprocal space list) are used instead of the
!> direct space ones.
!>
!> Uses no FFT. Warning from the original notes: finishes with an extra -1
!> factor (aderec, admerec and adterec are accumulated with a minus sign).
!> @param[in] a first vector, direct space block (npolebloc)
!> @param[in] abis first vector, reciprocal space list (npolerecloc)
!> @param[in] fphia fractional potential of a and its derivatives (20)
!> @param[in] b second vector, direct space block
!> @param[in] bbis second vector, reciprocal space list
!> @param[in] fphib fractional potential of b and its derivatives
!> @param[in] npair number of (d, e) pairs
!> @param[in] dd first vectors of the pairs, direct space block
!> @param[in] ddbis first vectors of the pairs, reciprocal space list
!> @param[in] fphid fractional potentials of the dd vectors
!> @param[in] ee second vectors of the pairs, direct space block
!> @param[in] eebis second vectors of the pairs, reciprocal space list
!> @param[in] fphie fractional potentials of the ee vectors
!> @param[out] aderec derivatives with respect to the positions (a and b)
!> @param[out] admerec derivatives with respect to the permanent dipoles
!> @param[out] adterec derivatives with respect to the permanent quadrupoles
!> @param[out] adtb derivatives with respect to the positions of the sum of
!>                  the reciprocal parts of the pair products
!> @ingroup polarization
subroutine scalderfieldzmatrec_core(a,abis,fphia,b,bbis,fphib,npair,&
&dd,ddbis,fphid,ee,eebis,fphie,aderec,admerec,adterec,adtb)
   use atmlst
   use boxes
   use domdec
   use inform
   use iounit
   use mpole
   use pme
   implicit none
   integer, intent(in) :: npair
   real*8, intent(in), dimension(3,npolebloc) :: a, b
   real*8, intent(in), dimension(3,npolerecloc) :: abis, bbis
   real*8, intent(in), dimension(20,npolerecloc) :: fphia, fphib
   real*8, intent(in), dimension(3,npolebloc,npair) :: dd, ee
   real*8, intent(in), dimension(3,npolerecloc,npair) :: ddbis, eebis
   real*8, intent(in), dimension(20,npolerecloc,npair) :: fphid, fphie
   real*8, intent(out), dimension(3,npolerecloc) :: aderec, admerec, adtb
   real*8, intent(out), dimension(3,3,npolerecloc) :: adterec

   integer :: i,iipole,iglob,iloc,j,k,l,p
   integer, dimension(10) :: deriv1, deriv2, deriv3
   integer, dimension(3,10) :: derivi
   real*8 :: ctf(10,10), cmp(10), fmp(10), cphia(20), cphib(20)
   real*8, dimension(3) :: af, bf, df, ef, g
   real*8, dimension(2) :: f1, f2, f3
   real*8, dimension(3,2) :: dm, frc, frcdm

   data deriv1  / 2, 5,  8,  9, 11, 16, 18, 14, 15, 20 /
   data deriv2  / 3, 8,  6, 10, 14, 12, 19, 16, 20, 17 /
   data deriv3  / 4, 9, 10,  7, 15, 17, 13, 20, 18, 19 /
!
   if (deb_Path) write(iout,*), 'scalderfieldzmatrec_core '
!
   derivi(1,:) = deriv1
   derivi(2,:) = deriv2
   derivi(3,:) = deriv3
   call cart_to_frac (ctf)

   aderec = 0d0
   admerec = 0d0
   adterec = 0d0
   adtb = 0d0

   do i = 1, npolerecloc
      iipole = polerecglob(i)
      iglob = ipole(iipole)
      iloc = poleloc(iipole)
      cmp(1) =  rpole(1,iipole)
      cmp(2) =  rpole(2,iipole)
      cmp(3) =  rpole(3,iipole)
      cmp(4) =  rpole(4,iipole)
      cmp(5) =  rpole(5,iipole)
      cmp(6) =  rpole(9,iipole)
      cmp(7) =  rpole(13,iipole)
      cmp(8) =  rpole(6,iipole)  *2d0
      cmp(9) =  rpole(7,iipole)  *2d0
      cmp(10) = rpole(10,iipole)*2d0
      call cmp_to_fmp_site(cmp, fmp)
      if (repart(iglob).ne.rank) then
         af = frac(abis(:,i))
         bf = frac(bbis(:,i))
      else
         af = frac(a(:,iloc))
         bf = frac(b(:,iloc))
      end if
      call fphi_to_cphi_site(fphia(:,i), cphia)
      call fphi_to_cphi_site(fphib(:,i), cphib)
!
!     a and b: forces, and derivatives with respect to the permanent
!     dipoles (dm) and quadrupoles
!
      f1 = 0.0d0
      f2 = 0.0d0
      f3 = 0.0d0
      do k = 1, 10
         f1(1) = f1(1) + fmp(k)*fphia(deriv1(k),i)
         f2(1) = f2(1) + fmp(k)*fphia(deriv2(k),i)
         f3(1) = f3(1) + fmp(k)*fphia(deriv3(k),i)
         f1(2) = f1(2) + fmp(k)*fphib(deriv1(k),i)
         f2(2) = f2(2) + fmp(k)*fphib(deriv2(k),i)
         f3(2) = f3(2) + fmp(k)*fphib(deriv3(k),i)
      end do
      do k = 1, 3
         f1(1) = f1(1) + af(k)*fphirec(deriv1(k+1),i)
         f2(1) = f2(1) + af(k)*fphirec(deriv2(k+1),i)
         f3(1) = f3(1) + af(k)*fphirec(deriv3(k+1),i)
         f1(2) = f1(2) + bf(k)*fphirec(deriv1(k+1),i)
         f2(2) = f2(2) + bf(k)*fphirec(deriv2(k+1),i)
         f3(2) = f3(2) + bf(k)*fphirec(deriv3(k+1),i)
      end do
      f1 = dble(nfft1) * f1
      f2 = dble(nfft2) * f2
      f3 = dble(nfft3) * f3
      do k = 1, 3
         dm(k,1) = fphia(derivi(k,1), i)
         dm(k,2) = fphib(derivi(k,1), i)
      end do
      dm(1,:) = dble(nfft1)*dm(1,:)
      dm(2,:) = dble(nfft2)*dm(2,:)
      dm(3,:) = dble(nfft3)*dm(3,:)
      frcdm = 0d0
      do l = 1, 2
         frc(1,l)=recip(1,1)*f1(l)+recip(1,2)*f2(l)+recip(1,3)*f3(l)
         frc(2,l)=recip(2,1)*f1(l)+recip(2,2)*f2(l)+recip(2,3)*f3(l)
         frc(3,l)=recip(3,1)*f1(l)+recip(3,2)*f2(l)+recip(3,3)*f3(l)
         do k = 1, 3
            do j = 1, 3
               frcdm(k,l) = frcdm(k,l) + recip(k,j)*dm(j,l)
            end do
         end do
      end do
      do k = 1, 3
         do l = 1, 2
            aderec(k,i) = aderec(k,i) - frc(k,l)
            admerec(k,i) = admerec(k,i) - frcdm(k,l)
         end do
         do j = 1, 3
            adterec(k,j,i) = adterec(k,j,i) - cphia(derivi(k,j+1))
            adterec(k,j,i) = adterec(k,j,i) - cphib(derivi(k,j+1))
         end do
      end do
!
!     pairs (d, e): reciprocal part of < d, T' e >
!
      do p = 1, npair
         if (repart(iglob).ne.rank) then
            df = frac(ddbis(:,i,p))
            ef = frac(eebis(:,i,p))
         else
            df = frac(dd(:,iloc,p))
            ef = frac(ee(:,iloc,p))
         end if
         g = 0d0
         do k = 1, 3
            g(1) = g(1) + df(k)*fphie(deriv1(k+1),i,p)&
            &+ ef(k)*fphid(deriv1(k+1),i,p)
            g(2) = g(2) + df(k)*fphie(deriv2(k+1),i,p)&
            &+ ef(k)*fphid(deriv2(k+1),i,p)
            g(3) = g(3) + df(k)*fphie(deriv3(k+1),i,p)&
            &+ ef(k)*fphid(deriv3(k+1),i,p)
         end do
         g(1) = dble(nfft1) * g(1)
         g(2) = dble(nfft2) * g(2)
         g(3) = dble(nfft3) * g(3)
         do k = 1, 3
            adtb(k,i) = adtb(k,i)&
            &+ (recip(k,1)*g(1)+recip(k,2)*g(2)+recip(k,3)*g(3))
         end do
      end do
   end do
   return
contains
!
!> @brief Converts a Cartesian vector to fractional coordinates.
!> @param[in] v Cartesian vector
!> @return the vector in fractional coordinates (rows 2-4 of ctf)
!> @ingroup polarization
   function frac(v)
      real*8 :: v(3), frac(3)
      integer :: jj, kk
      do jj = 1, 3
         frac(jj) = 0.0d0
         do kk = 1, 3
            frac(jj) = frac(jj) + ctf(jj+1,kk+1)*v(kk)
         end do
      end do
   end function
end
!
!> @brief Calls scalderfieldzmatrec_core with 4 pairs of vectors (d, e).
!> @param[in] a first vector, direct space block
!> @param[in] abis first vector, reciprocal space list
!> @param[in] fphia fractional potential of a and its derivatives
!> @param[in] b second vector, direct space block
!> @param[in] bbis second vector, reciprocal space list
!> @param[in] fphib fractional potential of b and its derivatives
!> @param[in] d1 first vector of pair 1, direct space block
!> @param[in] d1bis first vector of pair 1, reciprocal space list
!> @param[in] fphid1 fractional potential of d1 and its derivatives
!> @param[in] e1 second vector of pair 1, direct space block
!> @param[in] e1bis second vector of pair 1, reciprocal space list
!> @param[in] fphie1 fractional potential of e1 and its derivatives
!> @param[in] d2 first vector of pair 2, direct space block
!> @param[in] d2bis first vector of pair 2, reciprocal space list
!> @param[in] fphid2 fractional potential of d2 and its derivatives
!> @param[in] e2 second vector of pair 2, direct space block
!> @param[in] e2bis second vector of pair 2, reciprocal space list
!> @param[in] fphie2 fractional potential of e2 and its derivatives
!> @param[in] d3 first vector of pair 3, direct space block
!> @param[in] d3bis first vector of pair 3, reciprocal space list
!> @param[in] fphid3 fractional potential of d3 and its derivatives
!> @param[in] e3 second vector of pair 3, direct space block
!> @param[in] e3bis second vector of pair 3, reciprocal space list
!> @param[in] fphie3 fractional potential of e3 and its derivatives
!> @param[in] d4 first vector of pair 4, direct space block
!> @param[in] d4bis first vector of pair 4, reciprocal space list
!> @param[in] fphid4 fractional potential of d4 and its derivatives
!> @param[in] e4 second vector of pair 4, direct space block
!> @param[in] e4bis second vector of pair 4, reciprocal space list
!> @param[in] fphie4 fractional potential of e4 and its derivatives
!> @param[out] aderec derivatives with respect to the positions (a and b)
!> @param[out] admerec derivatives with respect to the permanent dipoles
!> @param[out] adterec derivatives with respect to the permanent quadrupoles
!> @param[out] adtb derivatives with respect to the positions of the pair products
!> @ingroup polarization
subroutine scalderfieldzmatrec8(a,abis,fphia,b,bbis,fphib,&
&d1,d1bis,fphid1,e1,e1bis,fphie1,d2,d2bis,fphid2,&
&e2,e2bis,fphie2,d3,d3bis,fphid3,e3,e3bis,fphie3,&
&d4,d4bis,fphid4,e4,e4bis,fphie4,&
&aderec, admerec, adterec, adtb)
   use mpole
   implicit none
   real*8, intent(in), dimension(3,npolebloc) :: a, b, d1, d2, d3,&
   &d4, e1, e2, e3, e4
   real*8, intent(in), dimension(3,npolerecloc) :: abis, bbis, d1bis,&
   &d2bis, d3bis, d4bis, e1bis, e2bis, e3bis, e4bis
   real*8, intent(in), dimension(20,npolerecloc) :: fphia, fphib,&
   &fphid1, fphid2, fphid3, fphid4, fphie1, fphie2, fphie3, fphie4
   real*8, intent(out), dimension(3,npolerecloc) :: aderec, adtb,&
   &admerec
   real*8, intent(out), dimension(3,3,npolerecloc) :: adterec
   real*8, allocatable :: dd(:,:,:), ee(:,:,:), ddbis(:,:,:),&
   &eebis(:,:,:), fphid(:,:,:), fphie(:,:,:)
   allocate (dd(3,npolebloc,4), ee(3,npolebloc,4))
   allocate (ddbis(3,npolerecloc,4), eebis(3,npolerecloc,4))
   allocate (fphid(20,npolerecloc,4), fphie(20,npolerecloc,4))
   dd(:,:,1) = d1
   dd(:,:,2) = d2
   dd(:,:,3) = d3
   dd(:,:,4) = d4
   ee(:,:,1) = e1
   ee(:,:,2) = e2
   ee(:,:,3) = e3
   ee(:,:,4) = e4
   ddbis(:,:,1) = d1bis
   ddbis(:,:,2) = d2bis
   ddbis(:,:,3) = d3bis
   ddbis(:,:,4) = d4bis
   eebis(:,:,1) = e1bis
   eebis(:,:,2) = e2bis
   eebis(:,:,3) = e3bis
   eebis(:,:,4) = e4bis
   fphid(:,:,1) = fphid1
   fphid(:,:,2) = fphid2
   fphid(:,:,3) = fphid3
   fphid(:,:,4) = fphid4
   fphie(:,:,1) = fphie1
   fphie(:,:,2) = fphie2
   fphie(:,:,3) = fphie3
   fphie(:,:,4) = fphie4
   call scalderfieldzmatrec_core(a,abis,fphia,b,bbis,fphib,4,&
   &dd,ddbis,fphid,ee,eebis,fphie,aderec,admerec,adterec,adtb)
end
!
!> @brief Calls scalderfieldzmatrec_core with 3 pairs of vectors (d, e).
!> @param[in] a first vector, direct space block
!> @param[in] abis first vector, reciprocal space list
!> @param[in] fphia fractional potential of a and its derivatives
!> @param[in] b second vector, direct space block
!> @param[in] bbis second vector, reciprocal space list
!> @param[in] fphib fractional potential of b and its derivatives
!> @param[in] d1 first vector of pair 1, direct space block
!> @param[in] d1bis first vector of pair 1, reciprocal space list
!> @param[in] fphid1 fractional potential of d1 and its derivatives
!> @param[in] e1 second vector of pair 1, direct space block
!> @param[in] e1bis second vector of pair 1, reciprocal space list
!> @param[in] fphie1 fractional potential of e1 and its derivatives
!> @param[in] d2 first vector of pair 2, direct space block
!> @param[in] d2bis first vector of pair 2, reciprocal space list
!> @param[in] fphid2 fractional potential of d2 and its derivatives
!> @param[in] e2 second vector of pair 2, direct space block
!> @param[in] e2bis second vector of pair 2, reciprocal space list
!> @param[in] fphie2 fractional potential of e2 and its derivatives
!> @param[in] d3 first vector of pair 3, direct space block
!> @param[in] d3bis first vector of pair 3, reciprocal space list
!> @param[in] fphid3 fractional potential of d3 and its derivatives
!> @param[in] e3 second vector of pair 3, direct space block
!> @param[in] e3bis second vector of pair 3, reciprocal space list
!> @param[in] fphie3 fractional potential of e3 and its derivatives
!> @param[out] aderec derivatives with respect to the positions (a and b)
!> @param[out] admerec derivatives with respect to the permanent dipoles
!> @param[out] adterec derivatives with respect to the permanent quadrupoles
!> @param[out] adtb derivatives with respect to the positions of the pair products
!> @ingroup polarization
subroutine scalderfieldzmatrec6(a,abis,fphia,b,bbis,fphib,&
&d1,d1bis,fphid1,e1,e1bis,fphie1,d2,d2bis,fphid2,&
&e2,e2bis,fphie2,d3,d3bis,fphid3,e3,e3bis,fphie3,&
&aderec, admerec, adterec, adtb)
   use mpole
   implicit none
   real*8, intent(in), dimension(3,npolebloc) :: a, b, d1, d2, d3,&
   &e1, e2, e3
   real*8, intent(in), dimension(3,npolerecloc) :: abis, bbis, d1bis,&
   &d2bis, d3bis, e1bis, e2bis, e3bis
   real*8, intent(in), dimension(20,npolerecloc) :: fphia, fphib,&
   &fphid1, fphid2, fphid3, fphie1, fphie2, fphie3
   real*8, intent(out), dimension(3,npolerecloc) :: aderec, adtb,&
   &admerec
   real*8, intent(out), dimension(3,3,npolerecloc) :: adterec
   real*8, allocatable :: dd(:,:,:), ee(:,:,:), ddbis(:,:,:),&
   &eebis(:,:,:), fphid(:,:,:), fphie(:,:,:)
   allocate (dd(3,npolebloc,3), ee(3,npolebloc,3))
   allocate (ddbis(3,npolerecloc,3), eebis(3,npolerecloc,3))
   allocate (fphid(20,npolerecloc,3), fphie(20,npolerecloc,3))
   dd(:,:,1) = d1
   dd(:,:,2) = d2
   dd(:,:,3) = d3
   ee(:,:,1) = e1
   ee(:,:,2) = e2
   ee(:,:,3) = e3
   ddbis(:,:,1) = d1bis
   ddbis(:,:,2) = d2bis
   ddbis(:,:,3) = d3bis
   eebis(:,:,1) = e1bis
   eebis(:,:,2) = e2bis
   eebis(:,:,3) = e3bis
   fphid(:,:,1) = fphid1
   fphid(:,:,2) = fphid2
   fphid(:,:,3) = fphid3
   fphie(:,:,1) = fphie1
   fphie(:,:,2) = fphie2
   fphie(:,:,3) = fphie3
   call scalderfieldzmatrec_core(a,abis,fphia,b,bbis,fphib,3,&
   &dd,ddbis,fphid,ee,eebis,fphie,aderec,admerec,adterec,adtb)
end
!
!> @brief Calls scalderfieldzmatrec_core with 2 pairs of vectors (d, e).
!> @param[in] a first vector, direct space block
!> @param[in] abis first vector, reciprocal space list
!> @param[in] fphia fractional potential of a and its derivatives
!> @param[in] b second vector, direct space block
!> @param[in] bbis second vector, reciprocal space list
!> @param[in] fphib fractional potential of b and its derivatives
!> @param[in] d1 first vector of pair 1, direct space block
!> @param[in] d1bis first vector of pair 1, reciprocal space list
!> @param[in] fphid1 fractional potential of d1 and its derivatives
!> @param[in] e1 second vector of pair 1, direct space block
!> @param[in] e1bis second vector of pair 1, reciprocal space list
!> @param[in] fphie1 fractional potential of e1 and its derivatives
!> @param[in] d2 first vector of pair 2, direct space block
!> @param[in] d2bis first vector of pair 2, reciprocal space list
!> @param[in] fphid2 fractional potential of d2 and its derivatives
!> @param[in] e2 second vector of pair 2, direct space block
!> @param[in] e2bis second vector of pair 2, reciprocal space list
!> @param[in] fphie2 fractional potential of e2 and its derivatives
!> @param[out] aderec derivatives with respect to the positions (a and b)
!> @param[out] admerec derivatives with respect to the permanent dipoles
!> @param[out] adterec derivatives with respect to the permanent quadrupoles
!> @param[out] adtb derivatives with respect to the positions of the pair products
!> @ingroup polarization
subroutine scalderfieldzmatrec3(a,abis,fphia,b,bbis,fphib,&
&d1,d1bis,fphid1,e1,e1bis,fphie1,d2,d2bis,fphid2,&
&e2,e2bis,fphie2,&
&aderec, admerec, adterec, adtb)
   use mpole
   implicit none
   real*8, intent(in), dimension(3,npolebloc) :: a, b, d1, d2, e1, e2
   real*8, intent(in), dimension(3,npolerecloc) :: abis, bbis, d1bis,&
   &d2bis, e1bis, e2bis
   real*8, intent(in), dimension(20,npolerecloc) :: fphia, fphib,&
   &fphid1, fphid2, fphie1, fphie2
   real*8, intent(out), dimension(3,npolerecloc) :: aderec, adtb,&
   &admerec
   real*8, intent(out), dimension(3,3,npolerecloc) :: adterec
   real*8, allocatable :: dd(:,:,:), ee(:,:,:), ddbis(:,:,:),&
   &eebis(:,:,:), fphid(:,:,:), fphie(:,:,:)
   allocate (dd(3,npolebloc,2), ee(3,npolebloc,2))
   allocate (ddbis(3,npolerecloc,2), eebis(3,npolerecloc,2))
   allocate (fphid(20,npolerecloc,2), fphie(20,npolerecloc,2))
   dd(:,:,1) = d1
   dd(:,:,2) = d2
   ee(:,:,1) = e1
   ee(:,:,2) = e2
   ddbis(:,:,1) = d1bis
   ddbis(:,:,2) = d2bis
   eebis(:,:,1) = e1bis
   eebis(:,:,2) = e2bis
   fphid(:,:,1) = fphid1
   fphid(:,:,2) = fphid2
   fphie(:,:,1) = fphie1
   fphie(:,:,2) = fphie2
   call scalderfieldzmatrec_core(a,abis,fphia,b,bbis,fphib,2,&
   &dd,ddbis,fphid,ee,eebis,fphie,aderec,admerec,adterec,adtb)
end
!
!> @brief Calls scalderfieldzmatrec_core with 1 pair of vectors (d, e).
!> @param[in] a first vector, direct space block
!> @param[in] abis first vector, reciprocal space list
!> @param[in] fphia fractional potential of a and its derivatives
!> @param[in] b second vector, direct space block
!> @param[in] bbis second vector, reciprocal space list
!> @param[in] fphib fractional potential of b and its derivatives
!> @param[in] d1 first vector of pair 1, direct space block
!> @param[in] d1bis first vector of pair 1, reciprocal space list
!> @param[in] fphid1 fractional potential of d1 and its derivatives
!> @param[in] e1 second vector of pair 1, direct space block
!> @param[in] e1bis second vector of pair 1, reciprocal space list
!> @param[in] fphie1 fractional potential of e1 and its derivatives
!> @param[out] aderec derivatives with respect to the positions (a and b)
!> @param[out] admerec derivatives with respect to the permanent dipoles
!> @param[out] adterec derivatives with respect to the permanent quadrupoles
!> @param[out] adtb derivatives with respect to the positions of the pair products
!> @ingroup polarization
subroutine scalderfieldzmatrec1(a,abis,fphia,b,bbis,fphib,&
&d1,d1bis,fphid1,e1,e1bis,fphie1,&
&aderec, admerec, adterec, adtb)
   use mpole
   implicit none
   real*8, intent(in), dimension(3,npolebloc) :: a, b, d1, e1
   real*8, intent(in), dimension(3,npolerecloc) :: abis, bbis, d1bis,&
   &e1bis
   real*8, intent(in), dimension(20,npolerecloc) :: fphia, fphib,&
   &fphid1, fphie1
   real*8, intent(out), dimension(3,npolerecloc) :: aderec, adtb,&
   &admerec
   real*8, intent(out), dimension(3,3,npolerecloc) :: adterec
   call scalderfieldzmatrec_core(a,abis,fphia,b,bbis,fphib,1,&
   &d1,d1bis,fphid1,e1,e1bis,fphie1,aderec,admerec,adterec,adtb)
end
!
!> @brief Derivatives of the TCG energy with respect to the positions,
!> permanent dipoles and quadrupoles through the direct space fields.
!>
!> Computes the permanent fields contracted with a1 (d scaling) and a2
!> (p scaling), and the field of each dipole ee(:,:,kp) contracted with
!> dd(:,:,kp), over the real space Ewald (or short range Ewald) neighbor
!> list, with the Thole damping (thlval; thdval for the permanent fields
!> with use_tholed) and the 1-n scaling factors of efld0_direct and
!> tmatxb (intragroup p scales, d = p scales with dpequal). The Ewald self
!> field term is added to adme except for the short range real space part.
!> @param[in] a1 vectors contracted with the permanent field (d scaling)
!> @param[in] a2 vectors contracted with the permanent field (p scaling)
!> @param[in] npair number of (d, e) pairs
!> @param[in] dd first vectors of the pairs (3, npair, npolebloc)
!> @param[in] ee dipoles of the pairs (3, npair, npolebloc)
!> @param[out] ade derivatives with respect to the positions, for a1 and a2
!> @param[out] adme derivatives with respect to the permanent dipoles, for
!>                  a1 and a2
!> @param[out] adte derivatives with respect to the permanent quadrupoles,
!>                  for a1 and a2
!> @param[out] adtb derivatives with respect to the positions of the sum of
!>                  the pair products
!> @ingroup polarization
subroutine scalderfieldzmat_core(a1, a2, npair, dd, ee, ade, adme, adte,&
&adtb)
   use atmlst
   use atoms
   use bound
   use couple
   use domdec
   use ewald
   use inform
   use iounit
   use math
   use mpole
   use neigh
   use polar
   use polgrp
   use polpot
   use potent
   use shunt
   implicit none
   real*8, dimension(3,npolebloc), intent(in) :: a1, a2
   integer, intent(in) :: npair
   real*8, dimension(3,npair,npolebloc), intent(in) :: dd, ee
   real*8, dimension(3,npolebloc), intent(out) :: adtb
   real*8, dimension(3,2,npolebloc), intent(out) :: adme, ade
   real*8, dimension(3,3,2,npolebloc), intent(out) :: adte
   integer :: ii, iipole, iglob, i, jjpole, jglob, jjj, jbis, k, j, l,&
   &kp, nk, m, it

   real*8 :: pdi, rrij3, rrij5, rrij7, rrij9, urr5, urr7,&
   &scale3, scale5, scale7, scale9, ci, cj, invrij2, alsq2n,&
   &cutoff2, exp2a, ralpha, d, rij2, damp, expdamp, pgamma, alsq2,&
   &term, sc, ari, arj, dsi, dsj, qsi, qsj, tscale5, tscale7
   real*8 :: bn(0:4), b(4,2)
   real*8, dimension(3) :: rij, di, dj, ai, aj, thi, thj, dep
   real*8, dimension(3,3) :: qi, qj
   real*8 :: si, sj, dri, drj, deij, deji
   real*8, allocatable, dimension(:) :: dscale, pscale, uscale, r2k
   real*8, allocatable :: rk(:,:), bk(:,:,:), uk(:,:)
   integer, allocatable :: kpole(:)
   character(11) :: mode

1000 format(' Warning, system moved too much since last neighbor list&
   &   update, try lowering nlupdate')


!
   if (deb_Path) write(iout,*), 'scalderfieldzmat_core '
!

   ade = 0d0
   adme = 0d0
   adte = 0d0
   adtb = 0d0

   mode = 'EWALD'
   if (use_polarshortreal) mode = 'SHORTEWALD'
   call switch (mode)
   cutoff2 = cut2

   allocate(dscale(n), pscale(n), uscale(n))
   allocate(kpole(size(elst,1)), rk(3,size(elst,1)), r2k(size(elst,1)))
   allocate(bk(4,2,size(elst,1)), uk(2,size(elst,1)))
   alsq2 = 2.0d0 * aewald**2
   alsq2n = 0.0d0
   if (aewald .gt. 0.0d0) alsq2n = 1.0d0 / (sqrtpi*aewald)
   dscale = 1d0
   pscale = 1d0
   uscale = 1.0d0

   do ii = 1, npolelocnl
      iipole = poleglobnl(ii)
      iglob = ipole(iipole)
      i = poleloc(iipole)
      if ((i.eq.0).or.(i.gt.nbloc)) then
         write(iout,1000)
         cycle
      end if
      pdi = pdamp(iipole)
      it = jpolar(iglob)

      ci      = rpole(1,iipole)
      di(1)   = rpole(2,iipole)
      di(2)   = rpole(3,iipole)
      di(3)   = rpole(4,iipole)
      qi(1,1) = rpole(5, iipole)
      qi(2,1) = rpole(6, iipole)
      qi(3,1) = rpole(7, iipole)
      qi(1,2) = rpole(6, iipole)
      qi(2,2) = rpole(9, iipole)
      qi(3,2) = rpole(10,iipole)
      qi(1,3) = rpole(7, iipole)
      qi(2,3) = rpole(10,iipole)
      qi(3,3) = rpole(13,iipole)

!
!        exclusion coefficients, as in efld0_direct (intragroup p scales,
!        d scales equal to the p ones with dpequal)
!
      do j = 1, n12(iglob)
         pscale(i12(j,iglob)) = p2scale
         do k = 1, np11(iglob)
            if (i12(j,iglob) .eq. ip11(k,iglob))&
            &pscale(i12(j,iglob)) = p2iscale
         end do
      end do
      do j = 1, n13(iglob)
         pscale(i13(j,iglob)) = p3scale
         do k = 1, np11(iglob)
            if (i13(j,iglob) .eq. ip11(k,iglob))&
            &pscale(i13(j,iglob)) = p3iscale
         end do
      end do
      do j = 1, n14(iglob)
         pscale(i14(j,iglob)) = p4scale
         do k = 1, np11(iglob)
            if (i14(j,iglob) .eq. ip11(k,iglob))&
            &pscale(i14(j,iglob)) = p4iscale
         end do
      end do
      do j = 1, n15(iglob)
         pscale(i15(j,iglob)) = p5scale
         do k = 1, np11(iglob)
            if (i15(j,iglob) .eq. ip11(k,iglob))&
            &pscale(i15(j,iglob)) = p5iscale
         end do
      end do
      do j = 1, np11(iglob)
         if (.not.dpequal) dscale(ip11(j,iglob)) = d1scale
         uscale(ip11(j,iglob)) = u1scale
      end do
      do j = 1, np12(iglob)
         if (.not.dpequal) dscale(ip12(j,iglob)) = d2scale
         uscale(ip12(j,iglob)) = u2scale
      end do
      do j = 1, np13(iglob)
         if (.not.dpequal) dscale(ip13(j,iglob)) = d3scale
         uscale(ip13(j,iglob)) = u3scale
      end do
      do j = 1, np14(iglob)
         if (.not.dpequal) dscale(ip14(j,iglob)) = d4scale
         uscale(ip14(j,iglob)) = u4scale
      end do
      if (dpequal) then
         do j = 1, n12(iglob)
            dscale(i12(j,iglob)) = pscale(i12(j,iglob))
         end do
         do j = 1, n13(iglob)
            dscale(i13(j,iglob)) = pscale(i13(j,iglob))
         end do
         do j = 1, n14(iglob)
            dscale(i14(j,iglob)) = pscale(i14(j,iglob))
         end do
         do j = 1, n15(iglob)
            dscale(i15(j,iglob)) = pscale(i15(j,iglob))
         end do
      end if

!
!        neighbours within the cutoff
!
      nk = 0
      do jjj = 1, nelst(ii)
         jjpole = elst(jjj,ii)
         jglob = ipole(jjpole)
         if (poleloc(jjpole).eq.0) then
            write(iout,1000)
            cycle
         end if
         rij(1) = x(jglob) - x(iglob)
         rij(2) = y(jglob) - y(iglob)
         rij(3) = z(jglob) - z(iglob)
         call image(rij(1), rij(2), rij(3))
         rij2 = dot_product(rij,rij)
         if (rij2 .gt. cutoff2) cycle
         nk = nk + 1
         kpole(nk) = jjpole
         rk(:,nk) = rij
         r2k(nk) = rij2
      end do
!
!        damped radial factors b(n,l) of the permanent fields, with the
!        d (l = 1) and p (l = 2) scalings, and urr5, urr7 of the induced
!        ones (separate loop, so that erfc and exp vectorize)
!
      do m = 1, nk
         jjpole = kpole(m)
         jglob = ipole(jjpole)
         d = sqrt(r2k(m))
         invrij2 = 1d0/r2k(m)
         rrij3 = invrij2/d
         rrij5 = 3d0*rrij3*invrij2
         rrij7 = 5d0*rrij5*invrij2
         rrij9 = 7d0*rrij7*invrij2
         ralpha = aewald * d
         exp2a = alsq2n*exp(-ralpha**2)
         bn(0) = erfc(ralpha) / d
         bn(1) = (bn(0) + alsq2*exp2a)*invrij2
         bn(2) = (3d0*bn(1) + alsq2**2*exp2a)*invrij2
         bn(3) = (5d0*bn(2) + alsq2**3*exp2a)*invrij2
         bn(4) = (7d0*bn(3) + alsq2**4*exp2a)*invrij2
         scale3 = 1d0
         scale5 = 1d0
         scale7 = 1d0
         scale9 = 1d0
         damp = pdi*pdamp(jjpole)
         pgamma = thlval(it,jpolar(jglob))
         if (damp.ne.0d0 .and. pgamma.ne.0d0) then
            damp = -pgamma*(d/damp)**3
            if (damp .gt. -50d0) then
               expdamp = exp(damp)
               scale3 = 1d0 - expdamp
               scale5 = 1d0 - expdamp*(1d0 - damp)
               scale7 = 1d0 - (1d0 - damp + 0.6d0*damp**2)*expdamp
               scale9 = 1d0 - expdamp*(1d0 - damp + (18d0*damp**2 -&
               &9d0*damp**3)/35d0)
            end if
         end if
!
!        the mutual (u) terms keep the Thole damping; with use_tholed
!        the permanent fields use the alternate one (thdval, as
!        damptholed), with scale9 from scale(n+2) = scale(n) - r
!        dscale(n)/dr / n
!
         tscale5 = scale5
         tscale7 = scale7
         if (use_tholed) then
            scale3 = 1d0
            scale5 = 1d0
            scale7 = 1d0
            scale9 = 1d0
            damp = pdi*pdamp(jjpole)
            pgamma = thdval(it,jpolar(jglob))
            if (damp.ne.0d0 .and. pgamma.ne.0d0) then
               damp = pgamma*(d/damp)**1.5d0
               if (damp .lt. 50d0) then
                  expdamp = exp(-damp)
                  scale3 = 1d0 - expdamp
                  scale5 = 1d0 - expdamp*(1d0 + 0.5d0*damp)
                  scale7 = 1d0 - expdamp*(1d0 + 0.65d0*damp&
                  &+ 0.15d0*damp**2)
                  scale9 = 1d0 - expdamp*(1d0 + 0.725d0*damp&
                  &+ 0.225d0*damp**2 + 9d0*damp**3/280d0)
               end if
            end if
         end if
         sc = dscale(jglob)
         bk(1,1,m) = bn(1) - (1d0 - scale3*sc)*rrij3
         bk(2,1,m) = bn(2) - (1d0 - scale5*sc)*rrij5
         bk(3,1,m) = bn(3) - (1d0 - scale7*sc)*rrij7
         bk(4,1,m) = bn(4) - (1d0 - scale9*sc)*rrij9
         sc = pscale(jglob)
         bk(1,2,m) = bn(1) - (1d0 - scale3*sc)*rrij3
         bk(2,2,m) = bn(2) - (1d0 - scale5*sc)*rrij5
         bk(3,2,m) = bn(3) - (1d0 - scale7*sc)*rrij7
         bk(4,2,m) = bn(4) - (1d0 - scale9*sc)*rrij9
         sc = uscale(jglob)
         uk(1,m) = (1d0 - tscale5*sc)*rrij5 - bn(2)
         uk(2,m) = (1d0 - tscale7*sc)*rrij7 - bn(3)
      end do

      do m = 1, nk
         jjpole = kpole(m)
         jbis = poleloc(jjpole)
         rij = rk(:,m)
         b = bk(:,:,m)
         urr5 = uk(1,m)
         urr7 = uk(2,m)

         cj      = rpole(1,jjpole)
         dj(1)   = rpole(2,jjpole)
         dj(2)   = rpole(3,jjpole)
         dj(3)   = rpole(4,jjpole)
         qj(1,1) = rpole(5, jjpole)
         qj(2,1) = rpole(6, jjpole)
         qj(3,1) = rpole(7, jjpole)
         qj(1,2) = rpole(6, jjpole)
         qj(2,2) = rpole(9, jjpole)
         qj(3,2) = rpole(10,jjpole)
         qj(1,3) = rpole(7, jjpole)
         qj(2,3) = rpole(10,jjpole)
         qj(3,3) = rpole(13,jjpole)
!
!        the field gradient at r of a multipole (c, d, q) at the origin,
!        contracted with a, is
!        a (c b1 + (d.r) b2 + (r.q.r) b3) + (a.r) (b2 d + 2 b3 q.r)
!        - 2 b2 q.a + r ((a.d - c (a.r)) b2 + (2 a.q.r - (a.r)(d.r)) b3
!        - (a.r)(r.q.r) b4)
!
         dsi = dot_product(di,rij)
         dsj = dot_product(dj,rij)
         thi = matmul(qi,rij)
         thj = matmul(qj,rij)
         qsi = dot_product(thi,rij)
         qsj = dot_product(thj,rij)

         do l = 1, 2
            if (l.eq.1) then
               ai = a1(:,i)
               aj = a1(:,jbis)
            else
               ai = a2(:,i)
               aj = a2(:,jbis)
            end if
            ari = dot_product(ai,rij)
            arj = dot_product(aj,rij)
!
!           field gradient of j at i (r -> -r) contracted with a(i),
!           minus the one of i at j contracted with a(j)
!
            dep = ai*(cj*b(1,l) - dsj*b(2,l) + qsj*b(3,l))&
            &- ari*(b(2,l)*dj - 2d0*b(3,l)*thj)&
            &- 2d0*b(2,l)*matmul(qj,ai)&
            &- rij*((dot_product(ai,dj) + cj*ari)*b(2,l)&
            &- (2d0*dot_product(ai,thj) + ari*dsj)*b(3,l)&
            &+ ari*qsj*b(4,l))&
            &- aj*(ci*b(1,l) + dsi*b(2,l) + qsi*b(3,l))&
            &- arj*(b(2,l)*di + 2d0*b(3,l)*thi)&
            &+ 2d0*b(2,l)*matmul(qi,aj)&
            &- rij*((dot_product(aj,di) - ci*arj)*b(2,l)&
            &+ (2d0*dot_product(aj,thi) - arj*dsi)*b(3,l)&
            &- arj*qsi*b(4,l))
            ade(:,l,i) = ade(:,l,i) + dep
            ade(:,l,jbis) = ade(:,l,jbis) - dep
!
!           derivatives with respect to the permanent dipoles
!           (field of a(j) at i and of a(i) at j) and quadrupoles
!
            adme(:,l,i) = adme(:,l,i) - b(1,l)*aj + b(2,l)*arj*rij
            adme(:,l,jbis) = adme(:,l,jbis) - b(1,l)*ai + b(2,l)*ari*rij
            do k = 1, 3
               adte(k,:,l,i) = adte(k,:,l,i)&
               &+ (b(3,l)*arj*rij(k) - 2d0*b(2,l)*aj(k))*rij
               adte(k,:,l,jbis) = adte(k,:,l,jbis)&
               &- (b(3,l)*ari*rij(k) - 2d0*b(2,l)*ai(k))*rij
            end do
         end do
!
!      gradient of the field of the dipoles ee(:,:,kp), contracted with
!      dd(:,:,kp): with s = e.r for each pair (d,e),
!      urr5*(s_i d_j + (d_j.e_i) r + (d_j.r) e_i) - urr7*s_i*(d_j.r)*r
!      and the same with i and j exchanged
!
         dep = 0d0
         do kp = 1, npair
            si = dot_product(ee(:,kp,i),rij)
            sj = dot_product(ee(:,kp,jbis),rij)
            drj = dot_product(dd(:,kp,jbis),rij)
            dri = dot_product(dd(:,kp,i),rij)
            deji = dot_product(dd(:,kp,jbis),ee(:,kp,i))
            deij = dot_product(dd(:,kp,i),ee(:,kp,jbis))
            dep = dep + urr5*(si*dd(:,kp,jbis) + deji*rij&
            &+ drj*ee(:,kp,i) + sj*dd(:,kp,i) + deij*rij + dri*ee(:,kp,jbis))&
            &- urr7*(si*drj + sj*dri)*rij
         end do
         adtb(:,i) = adtb(:,i) - dep
         adtb(:,jbis) = adtb(:,jbis) + dep

      end do !jj


      do j = 1, np11(iglob)
         dscale(ip11(j,iglob)) = 1.0d0
         uscale(ip11(j,iglob)) = 1.0d0
      end do
      do j = 1, np12(iglob)
         dscale(ip12(j,iglob)) = 1.0d0
         uscale(ip12(j,iglob)) = 1.0d0
      end do
      do j = 1, np13(iglob)
         dscale(ip13(j,iglob)) = 1.0d0
         uscale(ip13(j,iglob)) = 1.0d0
      end do
      do j = 1, np14(iglob)
         dscale(ip14(j,iglob)) = 1.0d0
         uscale(ip14(j,iglob)) = 1.0d0
      end do
      do j = 1, n12(iglob)
         pscale(i12(j,iglob)) = 1.0d0
      end do
      do j = 1, n13(iglob)
         pscale(i13(j,iglob)) = 1.0d0
      end do
      do j = 1, n14(iglob)
         pscale(i14(j,iglob)) = 1.0d0
      end do
      do j = 1, n15(iglob)
         pscale(i15(j,iglob)) = 1.0d0
      end do
      if (dpequal) then
         do j = 1, n12(iglob)
            dscale(i12(j,iglob)) = 1.0d0
         end do
         do j = 1, n13(iglob)
            dscale(i13(j,iglob)) = 1.0d0
         end do
         do j = 1, n14(iglob)
            dscale(i14(j,iglob)) = 1.0d0
         end do
         do j = 1, n15(iglob)
            dscale(i15(j,iglob)) = 1.0d0
         end do
      end if
   end do
!
!     self field of the Ewald sum (not in the short range real space part)
!
   if (.not.use_polarshortreal) then
      term = (4.0d0/3.0d0) * aewald**3 / sqrtpi
      adme(:,1,1:npoleloc) = adme(:,1,1:npoleloc) + term*a1(:,1:npoleloc)
      adme(:,2,1:npoleloc) = adme(:,2,1:npoleloc) + term*a2(:,1:npoleloc)
   end if

   deallocate(dscale, pscale, uscale)
   deallocate(kpole, rk, r2k, bk, uk)
   return
end
!
!> @brief Calls scalderfieldzmat_core with 4 pairs of vectors (d, e).
!> @param[in] a1 vector contracted with the permanent field (d scaling)
!> @param[in] a2 vector contracted with the permanent field (p scaling)
!> @param[in] d1 vector contracted with the field of e1
!> @param[in] e1 dipoles of pair 1
!> @param[in] d2 vector contracted with the field of e2
!> @param[in] e2 dipoles of pair 2
!> @param[in] d3 vector contracted with the field of e3
!> @param[in] e3 dipoles of pair 3
!> @param[in] d4 vector contracted with the field of e4
!> @param[in] e4 dipoles of pair 4
!> @param[out] ade derivatives with respect to the positions, for a1 and a2
!> @param[out] adme derivatives with respect to the permanent dipoles
!> @param[out] adte derivatives with respect to the permanent quadrupoles
!> @param[out] adtb derivatives with respect to the positions of the pair products
!> @ingroup polarization
subroutine scalderfieldzmat8(a1, a2, d1, e1, d2, e2, d3, e3, d4, e4,&
&ade, adme, adte, adtb)
   use mpole
   implicit none
   real*8, dimension(3,npolebloc), intent(in) :: a1, a2, d1, e1, d2, e2, d3, e3, d4, e4
   real*8, dimension(3,npolebloc), intent(out) :: adtb
   real*8, dimension(3,2,npolebloc), intent(out) :: adme, ade
   real*8, dimension(3,3,2,npolebloc), intent(out) :: adte
   real*8, allocatable :: dd(:,:,:), ee(:,:,:)
   allocate (dd(3,4,npolebloc), ee(3,4,npolebloc))
   dd(:,1,:) = d1
   ee(:,1,:) = e1
   dd(:,2,:) = d2
   ee(:,2,:) = e2
   dd(:,3,:) = d3
   ee(:,3,:) = e3
   dd(:,4,:) = d4
   ee(:,4,:) = e4
   call scalderfieldzmat_core(a1, a2, 4, dd, ee, ade, adme, adte, adtb)
end
!
!> @brief Calls scalderfieldzmat_core with 3 pairs of vectors (d, e).
!> @param[in] a1 vector contracted with the permanent field (d scaling)
!> @param[in] a2 vector contracted with the permanent field (p scaling)
!> @param[in] d1 vector contracted with the field of e1
!> @param[in] e1 dipoles of pair 1
!> @param[in] d2 vector contracted with the field of e2
!> @param[in] e2 dipoles of pair 2
!> @param[in] d3 vector contracted with the field of e3
!> @param[in] e3 dipoles of pair 3
!> @param[out] ade derivatives with respect to the positions, for a1 and a2
!> @param[out] adme derivatives with respect to the permanent dipoles
!> @param[out] adte derivatives with respect to the permanent quadrupoles
!> @param[out] adtb derivatives with respect to the positions of the pair products
!> @ingroup polarization
subroutine scalderfieldzmat6(a1, a2, d1, e1, d2, e2, d3, e3,&
&ade, adme, adte, adtb)
   use mpole
   implicit none
   real*8, dimension(3,npolebloc), intent(in) :: a1, a2, d1, e1, d2, e2, d3, e3
   real*8, dimension(3,npolebloc), intent(out) :: adtb
   real*8, dimension(3,2,npolebloc), intent(out) :: adme, ade
   real*8, dimension(3,3,2,npolebloc), intent(out) :: adte
   real*8, allocatable :: dd(:,:,:), ee(:,:,:)
   allocate (dd(3,3,npolebloc), ee(3,3,npolebloc))
   dd(:,1,:) = d1
   ee(:,1,:) = e1
   dd(:,2,:) = d2
   ee(:,2,:) = e2
   dd(:,3,:) = d3
   ee(:,3,:) = e3
   call scalderfieldzmat_core(a1, a2, 3, dd, ee, ade, adme, adte, adtb)
end
!
!> @brief Calls scalderfieldzmat_core with 2 pairs of vectors (d, e).
!> @param[in] a1 vector contracted with the permanent field (d scaling)
!> @param[in] a2 vector contracted with the permanent field (p scaling)
!> @param[in] d1 vector contracted with the field of e1
!> @param[in] e1 dipoles of pair 1
!> @param[in] d2 vector contracted with the field of e2
!> @param[in] e2 dipoles of pair 2
!> @param[out] ade derivatives with respect to the positions, for a1 and a2
!> @param[out] adme derivatives with respect to the permanent dipoles
!> @param[out] adte derivatives with respect to the permanent quadrupoles
!> @param[out] adtb derivatives with respect to the positions of the pair products
!> @ingroup polarization
subroutine scalderfieldzmat3(a1, a2, d1, e1, d2, e2,&
&ade, adme, adte, adtb)
   use mpole
   implicit none
   real*8, dimension(3,npolebloc), intent(in) :: a1, a2, d1, e1, d2, e2
   real*8, dimension(3,npolebloc), intent(out) :: adtb
   real*8, dimension(3,2,npolebloc), intent(out) :: adme, ade
   real*8, dimension(3,3,2,npolebloc), intent(out) :: adte
   real*8, allocatable :: dd(:,:,:), ee(:,:,:)
   allocate (dd(3,2,npolebloc), ee(3,2,npolebloc))
   dd(:,1,:) = d1
   ee(:,1,:) = e1
   dd(:,2,:) = d2
   ee(:,2,:) = e2
   call scalderfieldzmat_core(a1, a2, 2, dd, ee, ade, adme, adte, adtb)
end
!
!> @brief Calls scalderfieldzmat_core with 1 pair of vectors (d, e).
!> @param[in] a1 vector contracted with the permanent field (d scaling)
!> @param[in] a2 vector contracted with the permanent field (p scaling)
!> @param[in] d1 vector contracted with the field of e1
!> @param[in] e1 dipoles of pair 1
!> @param[out] ade derivatives with respect to the positions, for a1 and a2
!> @param[out] adme derivatives with respect to the permanent dipoles
!> @param[out] adte derivatives with respect to the permanent quadrupoles
!> @param[out] adtb derivatives with respect to the positions of the pair products
!> @ingroup polarization
subroutine scalderfieldzmat1(a1, a2, d1, e1,&
&ade, adme, adte, adtb)
   use mpole
   implicit none
   real*8, dimension(3,npolebloc), intent(in) :: a1, a2, d1, e1
   real*8, dimension(3,npolebloc), intent(out) :: adtb
   real*8, dimension(3,2,npolebloc), intent(out) :: adme, ade
   real*8, dimension(3,3,2,npolebloc), intent(out) :: adte
   real*8, allocatable :: dd(:,:,:), ee(:,:,:)
   allocate (dd(3,1,npolebloc), ee(3,1,npolebloc))
   dd(:,1,:) = d1
   ee(:,1,:) = e1
   call scalderfieldzmat_core(a1, a2, 1, dd, ee, ade, adme, adte, adtb)
end
