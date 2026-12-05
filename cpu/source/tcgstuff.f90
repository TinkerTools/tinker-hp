!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  tcgstuff  --  helpers of the truncated conjugate gradient   ##
!     ##  (TCG) polarization: PME potentials, torques, T products     ##
!     ##                                                              ##
!     ##################################################################
!
!> @file tcgstuff.f90
!> @brief Helpers of the TCG polarization: reciprocal potentials, torques, T products.
!
!> @brief Computes the reciprocal space contribution to the electric field due
!> to the current value of the induced dipoles, saving the potential and
!> subsequent derivatives in a fphi(20,2,npolerecloc) vector.
!>
!> Calls tmatxbrecip_core with dosave set.
!> @param[in] mu induced dipoles of the local sites, (3,nrhs,*)
!> @param[in] murec induced dipoles of the reciprocal sites, (3,nrhs,*)
!> @param[in] nrhs number of right hand sides
!> @param[out] dipfield field at the local sites owned by this process
!> @param[out] dipfieldbis field at the other reciprocal sites
!> @param[out] fphivec fractional potential and its derivatives at the
!>                     reciprocal sites, (20,2,npolerecloc)
!> @ingroup polarization
subroutine tmatxbrecipsave(mu,murec,nrhs,dipfield,dipfieldbis,&
&fphivec)
   use mpole
   implicit none
   integer nrhs
   real*8 dipfield(3,nrhs,*),dipfieldbis(3,nrhs,*)
   real*8 mu(3,nrhs,*),murec(3,nrhs,*)
   real*8 fphivec(20,2,max(1,npolerecloc))
   call tmatxbrecip_core(mu,murec,nrhs,dipfield,dipfieldbis,.true.,&
   &fphivec)
end



!
!> @brief Puts the two vectors of vec on the PME grid and returns the potential
!> and successive derivatives in fphivec.
!>
!> This is the reciprocal part of a T product, without the field (the
!> field computed by tmatxbrecip_core is discarded).
!> @param[in] vec the two vectors on the local sites, (3,2,npoleloc)
!> @param[in] vecbis the two vectors on the reciprocal sites,
!>                   (3,2,npolerecloc)
!> @param[out] fphivec fractional potential and its derivatives at the
!>                     reciprocal sites, (20,2,npolerecloc)
!> @ingroup polarization
subroutine fftthatplz2(vec,vecbis,fphivec)
   use mpole
   implicit none
   real*8, intent(in), dimension(3,2,npoleloc) :: vec
   real*8, intent(in), dimension(3,2,npolerecloc) :: vecbis
   real*8, intent(out), dimension(20,2,npolerecloc) :: fphivec
   real*8, allocatable :: field(:,:,:), fieldbis(:,:,:)
   allocate (field(3,2,npolebloc), fieldbis(3,2,npolerecloc))
   fphivec = 0d0
   call tmatxbrecip_core(vec, vecbis, 2, field, fieldbis, .true., fphivec)
   deallocate (field, fieldbis)
end

!
!> @brief Puts a single vector on the PME grid and returns the potential and
!> successive derivatives in fphivec (fftthatplz2 for one vector).
!> @param[in] vec the vector on the local sites, (3,npoleloc)
!> @param[in] vecbis the vector on the reciprocal sites, (3,npolerecloc)
!> @param[out] fphivec fractional potential and its derivatives at the
!>                     reciprocal sites, (20,npolerecloc)
!> @ingroup polarization
subroutine fftthatplz(vec,vecbis,fphivec)
   use mpole
   implicit none

   real*8, intent(in), dimension(3,npoleloc) :: vec
   real*8, intent(in), dimension(3,npolerecloc) :: vecbis
   real*8, intent(out), dimension(20, npolerecloc) :: fphivec

   real*8, allocatable, dimension(:,:,:) :: vec2, vecbis2, fphivec2

   allocate(vec2(3,2,npoleloc), vecbis2(3,2,npolerecloc),&
   &fphivec2(20,2,npolerecloc))
   vec2(:,1,:) = vec
   vec2(:,2,:) = vec
   vecbis2(:,1,:) = vecbis
   vecbis2(:,2,:) = vecbis
   call fftthatplz2(vec2, vecbis2, fphivec2)
   fphivec = fphivec2(:,1,:)
   deallocate(vec2, vecbis2, fphivec2)
end

!> @brief Converts a Cartesian vector to fractional coordinates.
!> @param[in] a_in vector in Cartesian coordinates
!> @param[out] a_out the vector in fractional coordinates
!> @ingroup polarization
subroutine cart_to_frac_vec(a_in,a_out)
   implicit none
   integer j,k
   real*8 ctf(10,10)
   real*8,intent(in) :: a_in(3)
   real*8 ::  a_out(3)
!
!
!     find the matrix to convert Cartesian to fractional
!
   call cart_to_frac (ctf)
!
!     apply the transformation to get the fractional multipoles
!
   !a_out(1) = ctf(1,1) * a_in(1)
   do j = 1, 3
      a_out(j) = 0.0d0
      do k = 1, 3
         a_out(j) = a_out(j) + ctf(j+1,k+1)*a_in(k)
      end do
   end do

end
!
!> @brief Potential and its derivatives up to order 3 (20 components,
!> fractional coordinates) at the reciprocal space site impi (atom isite),
!> for the two grids grid(1,...) and grid(2,...).
!>
!> The grid values of the B-spline stencil are read from the local block
!> when the whole stencil is inside it, otherwise point by point from the
!> block (local or received from prec_send) that holds them.
!> @param[in] isite global index of the atom
!> @param[in] impi index of the site in the reciprocal space list
!>                 (B-spline coefficients thetai1, thetai2, thetai3)
!> @param[in] grid the two potential grids, local block and blocks received
!>                 from the neighbouring reciprocal space processes
!> @param[out] fphi potential and derivatives for the two grids, (20,2)
!> @ingroup polarization
subroutine tcg_fphi20(isite,impi,grid,fphi)
   use domdec
   use fft
   use pme
   use potent
   implicit none
   integer isite,impi
   real*8 grid(2,n1mpimax,n2mpimax,n3mpimax,nrec_send+1)
   real*8 fphi(20,2)
   integer i,j,k,l,i0,it1,it2,it3,iproc,proc,rankloc
   integer istart,iend,jstart,jend,kstart,kend
   integer ig(maxorder),jg(maxorder),kg(maxorder)
   logical inside
   real*8 q(2,maxorder,maxorder,maxorder)
   real*8 t(4,2),tu(10,2)
   real*8 u0,u1,u2,u3,v0,v1,v2,v3
!
   if (use_pmecore) then
      rankloc = rank_bis
   else
      rankloc = rank
   end if
!
!     grid points of the B-spline stencil (with periodic wrapping)
!
   do it1 = 1, bsorder
      i0 = igrid(1,isite) + it1
      ig(it1) = i0 + 1 + (nfft1-isign(nfft1,i0))/2
      i0 = igrid(2,isite) + it1
      jg(it1) = i0 + 1 + (nfft2-isign(nfft2,i0))/2
      i0 = igrid(3,isite) + it1
      kg(it1) = i0 + 1 + (nfft3-isign(nfft3,i0))/2
   end do
!
!     gather the grid values: directly when the whole stencil is in the
!     local block, otherwise point by point from the block holding it
!
   istart = istart1(rankloc+1)
   iend = iend1(rankloc+1)
   jstart = jstart1(rankloc+1)
   jend = jend1(rankloc+1)
   kstart = kstart1(rankloc+1)
   kend = kend1(rankloc+1)
   inside = .true.
   do it1 = 1, bsorder
      inside = inside .and. ig(it1).ge.istart .and. ig(it1).le.iend&
      &.and. jg(it1).ge.jstart .and. jg(it1).le.jend&
      &.and. kg(it1).ge.kstart .and. kg(it1).le.kend
   end do
   if (inside) then
      do it3 = 1, bsorder
         k = kg(it3) - kstart + 1
         do it2 = 1, bsorder
            j = jg(it2) - jstart + 1
            do it1 = 1, bsorder
               i = ig(it1) - istart + 1
               q(1,it1,it2,it3) = grid(1,i,j,k,1)
               q(2,it1,it2,it3) = grid(2,i,j,k,1)
            end do
         end do
      end do
   else
      do it3 = 1, bsorder
         k = kg(it3)
         do it2 = 1, bsorder
            j = jg(it2)
            do it1 = 1, bsorder
               i = ig(it1)
               q(:,it1,it2,it3) = 0.0d0
               do iproc = 0, nrec_send
                  if (iproc.eq.0) then
                     proc = rankloc
                  else
                     proc = prec_send(iproc)
                  end if
                  if (k.ge.kstart1(proc+1) .and. k.le.kend1(proc+1)&
                  &.and. j.ge.jstart1(proc+1) .and. j.le.jend1(proc+1)&
                  &.and. i.ge.istart1(proc+1) .and. i.le.iend1(proc+1))&
                  &then
                     q(:,it1,it2,it3) = grid(:,i-istart1(proc+1)+1,&
                     &j-jstart1(proc+1)+1,k-kstart1(proc+1)+1,iproc+1)
                     exit
                  end if
               end do
            end do
         end do
      end do
   end if
!
!     contract with the B-splines and their derivatives
!
   fphi = 0.0d0
   do it3 = 1, bsorder
      v0 = thetai3(1,it3,impi)
      v1 = thetai3(2,it3,impi)
      v2 = thetai3(3,it3,impi)
      v3 = thetai3(4,it3,impi)
      tu = 0.0d0
      do it2 = 1, bsorder
         u0 = thetai2(1,it2,impi)
         u1 = thetai2(2,it2,impi)
         u2 = thetai2(3,it2,impi)
         u3 = thetai2(4,it2,impi)
         t = 0.0d0
         do it1 = 1, bsorder
            do l = 1, 2
               t(1,l) = t(1,l) + q(l,it1,it2,it3)*thetai1(1,it1,impi)
               t(2,l) = t(2,l) + q(l,it1,it2,it3)*thetai1(2,it1,impi)
               t(3,l) = t(3,l) + q(l,it1,it2,it3)*thetai1(3,it1,impi)
               t(4,l) = t(4,l) + q(l,it1,it2,it3)*thetai1(4,it1,impi)
            end do
         end do
         do l = 1, 2
            tu(1,l) = tu(1,l) + t(1,l)*u0
            tu(2,l) = tu(2,l) + t(2,l)*u0
            tu(3,l) = tu(3,l) + t(1,l)*u1
            tu(4,l) = tu(4,l) + t(3,l)*u0
            tu(5,l) = tu(5,l) + t(2,l)*u1
            tu(6,l) = tu(6,l) + t(1,l)*u2
            tu(7,l) = tu(7,l) + t(4,l)*u0
            tu(8,l) = tu(8,l) + t(3,l)*u1
            tu(9,l) = tu(9,l) + t(2,l)*u2
            tu(10,l) = tu(10,l) + t(1,l)*u3
         end do
      end do
!
!     tu: 00 10 01 20 11 02 30 21 12 03; fphi: 000 100 010 001 200 020
!     002 110 101 011 300 030 003 210 201 120 021 102 012 111
!
      do l = 1, 2
         fphi(1,l) = fphi(1,l) + tu(1,l)*v0
         fphi(2,l) = fphi(2,l) + tu(2,l)*v0
         fphi(3,l) = fphi(3,l) + tu(3,l)*v0
         fphi(4,l) = fphi(4,l) + tu(1,l)*v1
         fphi(5,l) = fphi(5,l) + tu(4,l)*v0
         fphi(6,l) = fphi(6,l) + tu(6,l)*v0
         fphi(7,l) = fphi(7,l) + tu(1,l)*v2
         fphi(8,l) = fphi(8,l) + tu(5,l)*v0
         fphi(9,l) = fphi(9,l) + tu(2,l)*v1
         fphi(10,l) = fphi(10,l) + tu(3,l)*v1
         fphi(11,l) = fphi(11,l) + tu(7,l)*v0
         fphi(12,l) = fphi(12,l) + tu(10,l)*v0
         fphi(13,l) = fphi(13,l) + tu(1,l)*v3
         fphi(14,l) = fphi(14,l) + tu(8,l)*v0
         fphi(15,l) = fphi(15,l) + tu(4,l)*v1
         fphi(16,l) = fphi(16,l) + tu(9,l)*v0
         fphi(17,l) = fphi(17,l) + tu(6,l)*v1
         fphi(18,l) = fphi(18,l) + tu(2,l)*v2
         fphi(19,l) = fphi(19,l) + tu(3,l)*v2
         fphi(20,l) = fphi(20,l) + tu(5,l)*v1
      end do
   end do
end


!
!> @brief Products of the derivatives of the rotation matrix with the local
!> dipole and quadrupole of a site, a small utility to lighten the torque
!> routines.
!> @param[in] d dipole (local frame, unrotated), (3)
!> @param[in] q2 quadrupole (local frame, unrotated) to be derived, (3,3)
!> @param[in] rmat rotation matrix, (3,3)
!> @param[in] dri derivative of the rotation matrix with respect to the
!>                positions of one atom, (3,3,3)
!> @param[out] di derived rotated dipole, (3,3)
!> @param[out] qi derived rotated quadrupole, (3,3,3)
!> @ingroup polarization
subroutine torque_prods(d, q2, rmat, dri,di, qi )
   implicit none

   integer :: l1, l2, l3, n1, n2
   real*8, dimension(3)   :: d
   real*8, dimension(3,3) :: di, q2, rmat
   real*8, dimension(3,3,3) :: qi, dri

   call aclear(9,di)
   call aclear(27,qi)
   do l1 = 1,3
      do l2 = 1,3
         do l3 = 1,3
            di(l3,l1) = di(l3,l1)&
            &+ dri(l3,l1,l2)*d(l2)
         end do
         do n1 = 1,3
            do n2 = 1,3
               do l3 = 1,3
                  qi(l3,l1,l2) = qi(l3,l1,l2)&
                  &+ q2(n1,n2)*(dri(l3,l1,n1)&
                  &*rmat(l2,n2)&
                  &+ dri(l3,l2,n2)*rmat(l1,n1))
               end do
            end do
         end do
      end do
   end do
   return
end subroutine
!
!> @brief Computes the contribution of the torques to the derivatives of the
!> polarization energy with TCG (direct space part).
!>
!> For each multipole site of the neighbor list held in the local block,
!> the derivatives of the rotated dipole and quadrupole with respect to the
!> site and its frame atoms (derrot, torque_prods) are contracted with the
!> derivatives of the energy with respect to the permanent dipoles and
!> quadrupoles. Frame atoms outside the local block are skipped.
!> @param[out] torq_mu contribution through the permanent dipoles, (3,nbloc)
!> @param[out] torq_t contribution through the permanent quadrupoles,
!>                   (3,nbloc)
!> @param[in] denedmu derivatives of the energy with respect to the
!>                    permanent dipoles, (3,npolebloc)
!> @param[in] denedt derivatives of the energy with respect to the
!>                   permanent quadrupoles, (3,3,npolebloc)
!> @ingroup polarization
subroutine torquetcg_dir(torq_mu,torq_t,denedmu,denedt)
   use atmlst
   use domdec
   use mpole
   implicit none
   integer i,ii,iipole,iglob,iz,ix,iy
   integer jj,jjpole,jglob,jloc,jpoleloc
   integer jx,jy,jz,alphac,betac,jxloc,jyloc,jzloc
   logical doi,doix,doiy,doiz
   real*8 :: torq_mu(3,nbloc),torq_t(3,nbloc)
   real*8 :: denedmu(3,npolebloc),denedt(3,3,npolebloc)
   real*8, allocatable :: dtorquemu(:,:,:,:),dtorquetheta(:,:,:,:,:)
   real*8 sprod
   real*8, dimension(3) :: d
   real*8, dimension(3,3) :: q2,di,rmat
   real*8, dimension(3,3,3) :: qi, dri, drix, driy, driz
!
   allocate (dtorquemu(3,4,3,nbloc))
   allocate (dtorquetheta(3,4,3,3,nbloc))
!
   torq_mu = 0d0
   torq_t = 0d0
   dtorquemu = 0d0
   dtorquetheta = 0d0

!
!     sites held for the reciprocal space only (loc > nbloc), and frame
!     atoms the process does not hold, have no slot in the torque arrays
!
   do ii = 1, npolelocnl
      iipole = poleglobnl(ii)
      iglob = ipole(iipole)
      i = loc(iglob)
      if ((i.le.0).or.(i.gt.nbloc)) cycle
      iz = zaxis(iipole)
      ix = xaxis(iipole)
      iy = yaxis(iipole)
      do alphac = 1,3
         d(alphac) = pole(alphac + 1,iipole)
         q2(1,alphac) = pole(4+alphac,iipole)
         q2(2,alphac) = pole(7+alphac, iipole)
         q2(3,alphac) = pole(10+alphac, iipole)
      end do

      call derrot(iipole,.true.,iglob,iz,ix,iy,rmat,dri,&
      &driz,drix,driy)
      doi = .true.
      doix = .false.
      doiy = .false.
      doiz = .false.
      if (iz.gt.0) doiz = .true.
      if (ix.gt.0) doix = .true.
      if (iy.gt.0) doiy = .true.

      if (doi) then
         call torque_prods(d,q2,rmat,dri,di,qi)
         dtorquemu(:,1,:,i) = di
         dtorquetheta(:,1,:,:,i) = qi

      end if
      if (doix) then
         call torque_prods(d,q2,rmat,drix,di,qi)
         dtorquemu(:,2,:,i) = di
         dtorquetheta(:,2,:,:,i) = qi

      end if
      if (doiy) then
         call torque_prods(d,q2,rmat,driy,di,qi)
         dtorquemu(:,3,:,i) = di
         dtorquetheta(:,3,:,:,i) = qi

      end if
      if (doiz) then
         call torque_prods(d,q2,rmat,driz,di,qi)
         dtorquemu(:,4,:,i) = di
         dtorquetheta(:,4,:,:,i) = qi

      end if
   end do ! ii

   do jj = 1, npolelocnl
      jjpole  = poleglobnl(jj)
      jglob = ipole(jjpole)
      jloc  = loc(jglob)
      jpoleloc = poleloc(jjpole)
      if ((jloc.le.0).or.(jloc.gt.nbloc)) cycle
      jx = xaxis(jjpole)
      if (jx.gt.0) jxloc = loc(jx)
      jy = yaxis(jjpole)
      if (jy.gt.0) jyloc = loc(jy)
      jz = zaxis(jjpole)
      if (jz.gt.0) jzloc = loc(jz)
      do betac = 1,3
         torq_mu(betac,jloc) = torq_mu(betac,jloc)&
         &+ sprod(3,dEnedmu(:,jpoleloc),dtorquemu(betac,1,:,jloc))

         torq_t(betac,jloc) = torq_t(betac,jloc)&
         &+ sprod(9,dEnedt(:,:,jpoleloc),&
         &dtorquetheta(betac,1,:,:,jloc))

         if ((jx.gt.0).and.(jxloc.ge.1).and.(jxloc.le.nbloc)) then
            torq_mu(betac,jxloc) = torq_mu(betac,jxloc)&
            &+ sprod(3,dEnedmu(:,jpoleloc), dtorquemu(betac,2,:,jloc))
            torq_t(betac,jxloc) = torq_t(betac,jxloc)&
            &+ sprod(9,dEnedt(:,:,jpoleloc),&
            &dtorquetheta(betac,2,:,:,jloc))
         end if
         if ((jy.gt.0).and.(jyloc.ge.1).and.(jyloc.le.nbloc)) then
            torq_mu(betac,jyloc) = torq_mu(betac,jyloc)&
            &+ sprod(3,dEnedmu(:,jpoleloc), dtorquemu(betac,3,:,jloc))
            torq_t(betac,jyloc) = torq_t(betac,jyloc)&
            &+ sprod(9,dEnedt(:,:,jpoleloc),&
            &dtorquetheta(betac,3,:,:,jloc))
         end if
         if ((jz.gt.0).and.(jzloc.ge.1).and.(jzloc.le.nbloc)) then
            torq_mu(betac,jzloc) = torq_mu(betac,jzloc)&
            &+ sprod(3,dEnedmu(:,jpoleloc), dtorquemu(betac,4,:,jloc))
            torq_t(betac,jzloc) = torq_t(betac,jzloc)&
            &+ sprod(9,dEnedt(:,:,jpoleloc),&
            &dtorquetheta(betac,4,:,:,jloc))
         end if
      end do
   end do
!
   deallocate (dtorquemu,dtorquetheta)
   return
end subroutine
!
!> @brief Computes the contribution of the torques to the derivatives of the
!> polarization energy with TCG (reciprocal space part).
!>
!> Same as torquetcg_dir over the reciprocal space sites, the results being
!> indexed by locrec.
!> @param[out] torq_mu contribution through the permanent dipoles,
!>                     (3,nlocrec2)
!> @param[out] torq_t contribution through the permanent quadrupoles,
!>                    (3,nlocrec2)
!> @param[in] denedmu derivatives of the energy with respect to the
!>                    permanent dipoles, (3,nlocrec)
!> @param[in] denedt derivatives of the energy with respect to the
!>                   permanent quadrupoles, (3,3,nlocrec)
!> @ingroup polarization
subroutine torquetcg_rec(torq_mu,torq_t,denedmu,denedt)
   use atmlst
   use domdec
   use mpole
   implicit none
   integer ii,iipole,iglob,iz,ix,iy
   integer jj,jjj,jjpole,jglob
   integer jx,jy,jz,alphac,betac,jxloc,jyloc,jzloc
   logical doi,doix,doiy,doiz
   real*8 :: torq_mu(3,nlocrec2),torq_t(3,nlocrec2)
   real*8 :: denedmu(3,nlocrec),denedt(3,3,nlocrec)
   real*8, allocatable :: dtorquemu(:,:,:,:),dtorquetheta(:,:,:,:,:)
   real*8 sprod
   real*8, dimension(3) :: d
   real*8, dimension(3,3) :: q2,di,rmat
   real*8, dimension(3,3,3) :: qi, dri, drix, driy, driz
!
   allocate (dtorquemu(3,4,3,npolerecloc))
   allocate (dtorquetheta(3,4,3,3,npolerecloc))
!
   torq_mu = 0d0
   torq_t = 0d0
   dtorquemu = 0d0
   dtorquetheta = 0d0

   do ii = 1, npolerecloc
      iipole = polerecglob(ii)
      iglob = ipole(iipole)
      iz = zaxis(iipole)
      ix = xaxis(iipole)
      iy = yaxis(iipole)
      do alphac = 1,3
         d(alphac) = pole(alphac + 1,iipole)
         q2(1,alphac) = pole(4+alphac,iipole)
         q2(2,alphac) = pole(7+alphac, iipole)
         q2(3,alphac) = pole(10+alphac, iipole)
      end do

      call derrot(iipole,.true.,iglob,iz,ix,iy,rmat,dri,&
      &driz,drix,driy)
      doi = .true.
      doix = .false.
      doiy = .false.
      doiz = .false.
      if (iz.gt.0) doiz = .true.
      if (ix.gt.0) doix = .true.
      if (iy.gt.0) doiy = .true.

      if (doi) then
         call torque_prods(d,q2,rmat,dri,di,qi)
         dtorquemu(:,1,:,ii) = di
         dtorquetheta(:,1,:,:,ii) = qi

      end if
      if (doix) then
         call torque_prods(d,q2,rmat,drix,di,qi)
         dtorquemu(:,2,:,ii) = di
         dtorquetheta(:,2,:,:,ii) = qi

      end if
      if (doiy) then
         call torque_prods(d,q2,rmat,driy,di,qi)
         dtorquemu(:,3,:,ii) = di
         dtorquetheta(:,3,:,:,ii) = qi

      end if
      if (doiz) then
         call torque_prods(d,q2,rmat,driz,di,qi)
         dtorquemu(:,4,:,ii) = di
         dtorquetheta(:,4,:,:,ii) = qi

      end if
   end do ! ii

   do jj = 1, npolerecloc
      jjpole  = polerecglob(jj)
      jglob = ipole(jjpole)
      jjj = locrec(jglob)
      jx = xaxis(jjpole)
      if (jx.gt.0) jxloc = locrec(jx)
      jy = yaxis(jjpole)
      if (jy.gt.0) jyloc = locrec(jy)
      jz = zaxis(jjpole)
      if (jz.gt.0) jzloc = locrec(jz)
      do betac = 1,3
         torq_mu(betac,jjj) = torq_mu(betac,jjj)&
         &+ sprod(3,dEnedmu(:,jj),dtorquemu(betac,1,:,jj))

         torq_t(betac,jjj) = torq_t(betac,jjj)&
         &+ sprod(9,dEnedt(:,:,jj),&
         &dtorquetheta(betac,1,:,:,jj))

         if (jx .gt. 0) then
            torq_mu(betac,jxloc) = torq_mu(betac,jxloc)&
            &+ sprod(3,dEnedmu(:,jj), dtorquemu(betac,2,:,jj))
            torq_t(betac,jxloc) = torq_t(betac,jxloc)&
            &+ sprod(9,dEnedt(:,:,jj),&
            &dtorquetheta(betac,2,:,:,jj))
         end if
         if (jy .gt. 0) then
            torq_mu(betac,jyloc) = torq_mu(betac,jyloc)&
            &+ sprod(3,dEnedmu(:,jj), dtorquemu(betac,3,:,jj))
            torq_t(betac,jyloc) = torq_t(betac,jyloc)&
            &+ sprod(9,dEnedt(:,:,jj),&
            &dtorquetheta(betac,3,:,:,jj))
         end if
         if (jz .gt. 0) then
            torq_mu(betac,jzloc) = torq_mu(betac,jzloc)&
            &+ sprod(3,dEnedmu(:,jj), dtorquemu(betac,4,:,jj))
            torq_t(betac,jzloc) = torq_t(betac,jzloc)&
            &+ sprod(9,dEnedt(:,:,jj),&
            &dtorquetheta(betac,4,:,:,jj))
         end if
      end do
   end do
!
   deallocate (dtorquemu,dtorquetheta)
   return
end subroutine
!
!> @brief T product of the TCG gradient routines, Tx = T.x, sent to the
!> neighbours, with its copy Txbis on the reciprocal space sites.
!>
!> Calls pol_apply_T (saving the potential of x in fphix), pol_dirdir and
!> pol_dir2rec.
!> @param[in] nrhs number of right hand sides
!> @param[in] x direct space vector, (3,nrhs,*)
!> @param[in,out] xbis x on the reciprocal sites; input with havebis, else
!>                     filled by pol_apply_T
!> @param[in] havebis xbis already holds x
!> @param[in] dirdone Tx already holds the direct space part on input
!> @param[in,out] Tx result, (3,nrhs,*)
!> @param[out] Txbis Tx on the reciprocal sites
!> @param[out] fphix potential of x and its derivatives at the reciprocal
!>                   sites, (20,2,npolerecloc); zero without Ewald
!>                   (aewald = 0) and on the processes that do no
!>                   reciprocal space work
!> @ingroup polarization
subroutine tcg_Tprod(nrhs, x, xbis, havebis, dirdone, Tx, Txbis, fphix)
   use mpole
   implicit none
   integer nrhs
   real*8 x(3,nrhs,*), xbis(3,nrhs,*), Tx(3,nrhs,*), Txbis(3,nrhs,*)
   real*8 fphix(20,2,*)
   logical havebis, dirdone
!
!     tmatxbrecip_core leaves fphix untouched without Ewald
!
   fphix(:,:,1:npolerecloc) = 0d0
   call pol_apply_T(nrhs, x, xbis, Tx, .true., fphix, havebis, dirdone)
   call pol_dirdir(nrhs, Tx)
   call pol_dir2rec(nrhs, Tx, Txbis)
end
