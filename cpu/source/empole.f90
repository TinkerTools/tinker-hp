!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###################################################################
!     ##                                                               ##
!     ##  atomic multipoles: energy (empole0), energy and derivatives  ##
!     ##  (empole1), energy and analysis (empole3)                     ##
!     ##                                                               ##
!     ###################################################################
!
!
!     the three entry points share the driver empolec, the reciprocal
!     space routine emrecip1 and the real space kernel emrealc
!
!> @file empole.f90
!> @brief Permanent atomic multipole interactions: energy, gradient and
!> analysis.
!
!> @brief Permanent atomic multipole energy (particle mesh Ewald), in em.
!> @ingroup nonbonded
subroutine empole0
   use inform
   use iounit
   implicit none
   if (deb_Path) write(iout,*), 'empole0 '
   call empolec (.false.,.false.)
end
!
!> @brief Permanent atomic multipole energy, gradient (dem) and virial.
!> @ingroup nonbonded
subroutine empole1
   use inform
   use iounit
   implicit none
   if (deb_Path) write(iout,*), 'empole1 '
   call empolec (.true.,.false.)
end
!
!> @brief Permanent atomic multipole energy, number of interactions (nem)
!> and energy partitioned among the atoms (aem).
!> @ingroup nonbonded
subroutine empole3
   use inform
   use iounit
   implicit none
   if (deb_Path) write(iout,*), 'empole3 '
   call empolec (.false.,.true.)
end
!
!> @brief Driver of the permanent atomic multipole interaction:
!> reciprocal space, real space, self energy and cell dipole terms of the
!> particle mesh Ewald summation.
!>
!> Checks the chirality signs and rotates the multipoles into the global
!> frame first. With use_pmecore, the reciprocal space part is done by
!> the reciprocal processes and the rest by the direct ones. The self
!> term also gives the charge flux gradient (use_chgflx), and the cell
!> dipole correction is added for a 'VACUUM' boundary. With lambda
!> dynamics, delambdae is reset here and the self contribution of the
!> mutated sites is added to it.
!> @param[in] dograd compute the derivatives (dem) and the virial
!> @param[in] doanal count the interactions (nem) and partition the
!>                   energy among the atoms (aem)
!> @ingroup nonbonded
subroutine empolec (dograd,doanal)
   use action
   use analyz
   use sizes
   use atmlst
   use atoms
   use boxes
   use chgpot
   use deriv
   use domdec
   use energi
   use ewald
   use inform
   use iounit
   use math
   use mpole
   use mutant
   use pme
   use potent
   use timestat
   use virial
   use mpi
   implicit none
   logical, intent(in) :: dograd,doanal
   integer commloc
   integer i,ii
   integer iipole,iglob,iloc,ierr
   real*8 e,f
   real*8 term,fterm
   real*8 cii,dii,qii
   real*8 xi,yi,zi
   real*8 xd,yd,zd
   real*8 xq,yq,zq
   real*8 xv,yv,zv,vterm
   real*8 ci,dix,diy,diz
   real*8 qixx,qixy,qixz
   real*8 qiyy,qiyz,qizz
   real*8 xdfield,ydfield
   real*8 zdfield
   real*8 fx,fy,fz
   real*8 vxx,vyy,vzz
   real*8 vxy,vxz,vyz
   real*8 trq(3),frcx(3)
   real*8 frcy(3),frcz(3)
   real*8 time0,time1
   real*8 citemp,dixtemp,diytemp,diztemp
   real*8 qixxtemp,qixytemp,qixztemp
   real*8 qiyytemp,qiyztemp,qizztemp
   real*8, allocatable :: pot(:)
   real*8, allocatable :: decfx(:)
   real*8, allocatable :: decfy(:)
   real*8, allocatable :: decfz(:)
!
   if (deb_Path) write(iout,*), 'empolec '
!
!
!     zero out the atomic multipole energy, derivatives and analysis
!
   em = 0.0d0
   if (dograd) dem = 0d0
   if (doanal) then
      nem = 0
      aem = 0.0d0
   end if
   if (npole .eq. 0)  return
   aewald = aeewald
!
!     reset lambda elec forces for lambda dynamics
!
   if (use_lambdadyn .and. dograd) then
      delambdae = 0d0
   end if
!
!     set the energy unit conversion factor
!
   f = electric / dielec
!
!     check the sign of multipole components at chiral sites
!
   call chkpole(.false.)
!
!     rotate the multipole components into the global frame
!
   call rotpole
!
!     compute the reciprocal space part of the Ewald summation
!
   if ((.not.(use_pmecore)).or.(use_pmecore).and.(rank.gt.ndir-1))&
   &then
      if (use_mrec) then
         time0 = mpi_wtime()
         call emrecip1 (dograd)
         time1 = mpi_wtime()
         timerec = timerec + time1 - time0
      end if
   end if
!
!     compute the reciprocal space part of the Ewald summation
!
   if ((.not.(use_pmecore)).or.(use_pmecore).and.(rank.le.ndir-1))&
   &then
      if (use_mreal) then
         time0 = mpi_wtime()
         call emrealc (dograd,doanal)
         time1 = mpi_wtime()
         timereal = timereal + time1 - time0
      end if
!
      if (use_mself) then
!
!     compute the Ewald self-energy term over all the atoms
!
!
!     perform dynamic allocation of some local arrays
!
         allocate (pot(nbloc))
         allocate (decfx(nbloc))
         allocate (decfy(nbloc))
         allocate (decfz(nbloc))
         pot = 0d0
         term = 2.0d0 * aewald * aewald
         fterm = -f * aewald / sqrtpi
         do i = 1, npoleloc
            iipole = poleglob(i)
            iglob = ipole(iipole)
            iloc = loc(iglob)
            ci = rpole(1,iipole)
            dix = rpole(2,iipole)
            diy = rpole(3,iipole)
            diz = rpole(4,iipole)
            qixx = rpole(5,iipole)
            qixy = rpole(6,iipole)
            qixz = rpole(7,iipole)
            qiyy = rpole(9,iipole)
            qiyz = rpole(10,iipole)
            qizz = rpole(13,iipole)
            cii = ci*ci
            dii = dix*dix + diy*diy + diz*diz
            qii = 2.0d0*(qixy*qixy+qixz*qixz+qiyz*qiyz)&
            &+ qixx*qixx + qiyy*qiyy + qizz*qizz
            e = fterm * (cii + term*(dii/3.0d0+2.0d0*term*qii/5.0d0))
            em = em + e
            if (doanal) then
               nem = nem + 1
               aem(iloc) = aem(iloc) + e
            end if
            pot(iloc) = 2.0d0 * fterm * ci
!
!     compute self contribution to lambda derivative for lambda dynamics
!
            if (use_lambdadyn.and.dograd.and.mut(iglob)&
            &.and.elambda.gt.0) then
               citemp = ci/elambda
               dixtemp = rpole(2,iipole)/elambda
               diytemp = rpole(3,iipole)/elambda
               diztemp = rpole(4,iipole)/elambda
               qixxtemp = rpole(5,iipole)/elambda
               qixytemp = rpole(6,iipole)/elambda
               qixztemp = rpole(7,iipole)/elambda
               qiyytemp = rpole(9,iipole)/elambda
               qiyztemp = rpole(10,iipole)/elambda
               qizztemp = rpole(13,iipole)/elambda
               delambdae = delambdae + fterm*2d0*elambda*citemp**2
               delambdae = delambdae + fterm*term*2d0*elambda*&
               &(dixtemp**2 + diytemp**2 + diztemp**2)/3d0
               delambdae = delambdae + fterm*term**2*8d0*elambda*&
               &(qixytemp**2 + qixztemp**2 + qiyztemp**2)/5d0
               delambdae = delambdae + fterm*term**2*4d0*elambda*&
               &(qixxtemp**2 + qiyytemp**2 + qizztemp**2)/5d0
            end if
         end do
!
!     modify gradient and virial for charge flux self-energy
!
         if (use_chgflx .and. dograd) then
            call commpot(pot,1)
            call dcflux (pot,decfx,decfy,decfz)
            do i = 1, npolebloc
               iipole = poleglob(i)
               iglob = ipole(iipole)
               iloc = loc(iglob)
               xi = x(iglob)
               yi = y(iglob)
               zi = z(iglob)
               fx = decfx(iloc)
               fy = decfy(iloc)
               fz = decfz(iloc)
               dem(1,iloc) = dem(1,iloc) + fx
               dem(2,iloc) = dem(2,iloc) + fy
               dem(3,iloc) = dem(3,iloc) + fz
               vxx = xi * fx
               vxy = yi * fx
               vxz = zi * fx
               vyy = yi * fy
               vyz = zi * fy
               vzz = zi * fz
               vir(1,1) = vir(1,1) + vxx
               vir(2,1) = vir(2,1) + vxy
               vir(3,1) = vir(3,1) + vxz
               vir(1,2) = vir(1,2) + vxy
               vir(2,2) = vir(2,2) + vyy
               vir(3,2) = vir(3,2) + vyz
               vir(1,3) = vir(1,3) + vxz
               vir(2,3) = vir(2,3) + vyz
               vir(3,3) = vir(3,3) + vzz
            end do
         end if
!
!     perform deallocation of some local arrays
!
         deallocate (pot)
         deallocate (decfx)
         deallocate (decfy)
         deallocate (decfz)
!
!       compute the cell dipole boundary correction term
!
         if (boundary .eq. 'VACUUM') then
            commloc = COMM_TINKER
            if (use_pmecore) commloc = comm_dir
            xd = 0.0d0
            yd = 0.0d0
            zd = 0.0d0
            do i = 1, npoleloc
               iipole = poleglob(i)
               iglob = ipole(iipole)
               xd = xd + rpole(2,iipole) + rpole(1,iipole)*x(iglob)
               yd = yd + rpole(3,iipole) + rpole(1,iipole)*y(iglob)
               zd = zd + rpole(4,iipole) + rpole(1,iipole)*z(iglob)
            end do
            call MPI_ALLREDUCE(MPI_IN_PLACE,xd,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE,yd,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE,zd,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            term = (2.0d0/3.0d0) * f * (pi/volbox)
            e = term * (xd*xd+yd*yd+zd*zd)
            if (rank.eq.0) then
               em = em + e
               if (doanal) nem = nem + 1
            end if
            if (doanal) then
               do ii = 1, npoleloc
                  iipole = poleglob(ii)
                  i = loc(ipole(iipole))
                  aem(i) = aem(i) + e/dble(npole)
               end do
            end if
            if (.not.dograd) return
            do ii = 1, npoleloc
               iipole = poleglob(ii)
               iglob = ipole(iipole)
               i = loc(iglob)
               dem(1,i) = dem(1,i) + 2.0d0*term*rpole(1,iipole)*xd
               dem(2,i) = dem(2,i) + 2.0d0*term*rpole(1,iipole)*yd
               dem(3,i) = dem(3,i) + 2.0d0*term*rpole(1,iipole)*zd
            end do
            xdfield = -2.0d0 * term * xd
            ydfield = -2.0d0 * term * yd
            zdfield = -2.0d0 * term * zd
            do i = 1, npoleloc
               iipole = poleglob(i)
               trq(1) = rpole(3,iipole)*zdfield - rpole(4,iipole)*ydfield
               trq(2) = rpole(4,iipole)*xdfield - rpole(2,iipole)*zdfield
               trq(3) = rpole(2,iipole)*ydfield - rpole(3,iipole)*xdfield
               call torque(iipole,trq,frcx,frcy,frcz,dem)
            end do
!
!       boundary correction to virial due to overall cell dipole
!
            xd = 0.0d0
            yd = 0.0d0
            zd = 0.0d0
            xq = 0.0d0
            yq = 0.0d0
            zq = 0.0d0
            do i = 1, npoleloc
               iipole = poleglob(i)
               iglob = ipole(iipole)
               xd = xd + rpole(2,iipole)
               yd = yd + rpole(3,iipole)
               zd = zd + rpole(4,iipole)
               xq = xq + rpole(1,iipole)*x(iglob)
               yq = yq + rpole(1,iipole)*y(iglob)
               zq = zq + rpole(1,iipole)*z(iglob)
            end do
            call MPI_ALLREDUCE(MPI_IN_PLACE,xd,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE,yd,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE,zd,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE,xq,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE,yq,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE,zq,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            if (rank.eq.0) then
               xv = xd * xq
               yv = yd * yq
               zv = zd * zq
               vterm = term * (xd*xd + yd*yd + zd*zd + 2.0d0*(xv+yv+zv)&
               &+ xq*xq + yq*yq + zq*zq)
               vir(1,1) = vir(1,1) + 2.0d0*term*(xq*xq+xv) + vterm
               vir(2,1) = vir(2,1) + 2.0d0*term*(xq*yq+xv)
               vir(3,1) = vir(3,1) + 2.0d0*term*(xq*zq+xv)
               vir(1,2) = vir(1,2) + 2.0d0*term*(yq*xq+yv)
               vir(2,2) = vir(2,2) + 2.0d0*term*(yq*yq+yv) + vterm
               vir(3,2) = vir(3,2) + 2.0d0*term*(yq*zq+yv)
               vir(1,3) = vir(1,3) + 2.0d0*term*(zq*xq+zv)
               vir(2,3) = vir(2,3) + 2.0d0*term*(zq*yq+zv)
               vir(3,3) = vir(3,3) + 2.0d0*term*(zq*zq+zv) + vterm
            end if
         end if
      end if
   end if
   return
end

!
!> @brief Reciprocal space part of the particle mesh Ewald energy of the
!> permanent multipoles, with its gradient (demrec) and virial.
!>
!> Leaves the reciprocal potential and its derivatives of each site in
!> the global arrays cphirec (Cartesian) and fphirec (fractional), adds
!> the charge flux gradient when use_chgflx is set, and with lambda
!> dynamics the contribution of the mutated sites to delambdae.
!> @param[in] dograd compute the gradient (demrec) and the virial
!> @ingroup nonbonded
subroutine emrecip1 (dograd)
   use atmlst
   use atoms
   use bound
   use boxes
   use chgpot
   use deriv
   use domdec
   use energi
   use ewald
   use fft
   use inform
   use iounit
   use pme
   use math
   use mpole
   use mutant
   use potent
   use timestat
   use virial
   use mpi
   implicit none
   logical, intent(in) :: dograd
   integer status(MPI_STATUS_SIZE),tag,ierr
   integer i,j,k,ii,iipole,iglob,iloc,ilocrec
   integer k1,k2,k3
   integer m1,m2,m3
   integer nff
   integer nf1,nf2,nf3
   integer deriv1(10)
   integer deriv2(10)
   integer deriv3(10)
   real*8 e,eterm,f
   real*8 r1,r2,r3
   real*8 h1,h2,h3
   real*8 f1,f2,f3
   real*8 vxx,vyy,vzz
   real*8 vxy,vxz,vyz
   real*8 volterm,denom
   real*8 hsq,expterm
   real*8 term,pterm
   real*8 vterm,struc2
   real*8 xi,yi,zi,frcx,frcy,frcz
   real*8 trq(3),fix(3),vtrq(3,3)
   real*8 fiy(3),fiz(3)
   real*8, allocatable :: cmp(:,:),fmp(:,:)
   real*8, allocatable :: pot(:),potrec(:)
   real*8, allocatable :: decfx(:)
   real*8, allocatable :: decfy(:)
   real*8, allocatable :: decfz(:)
   integer nprocloc,commloc,rankloc,proc
   real*8 time0,time1
   time0 = mpi_wtime()
!
   if (deb_Path) write(iout,*), 'emrecip1 '
!
!
   if (use_pmecore) then
      nprocloc = nrec
      commloc  = comm_rec
      rankloc  = rank_bis
   else
      nprocloc = nproc
      commloc  = COMM_TINKER
      rankloc  = rank
   end if
!
!     set Ewald coefficient
!
   aewald = aeewald

!
!     indices into the electrostatic field array
!
   data deriv1  / 2, 5,  8,  9, 11, 16, 18, 14, 15, 20 /
   data deriv2  / 3, 8,  6, 10, 14, 12, 19, 16, 20, 17 /
   data deriv3  / 4, 9, 10,  7, 15, 17, 13, 20, 18, 19 /
!
!
!     return if the Ewald coefficient is zero
!
   if (aewald .lt. 1.0d-6)  return
   f = electric / dielec
!
!     perform dynamic allocation of some global arrays
!
   if (allocated(cphirec)) deallocate (cphirec)
   allocate (cphirec(10,max(npolerecloc,1)))
   cphirec = 0d0
   if (allocated(fphirec)) deallocate(fphirec)
   allocate (fphirec(20,max(npolerecloc,1)))
   fphirec = 0d0
!
!     dynamic allocation of local arrays
!
   allocate (cmp(10,npolerecloc))
   allocate (fmp(10,npolerecloc))
!
!     zero out the temporary virial accumulation variables
!
   vxx = 0.0d0
   vxy = 0.0d0
   vxz = 0.0d0
   vyy = 0.0d0
   vyz = 0.0d0
   vzz = 0.0d0
!
!     zero out pme grid
!
   qgridin_2d = 0d0
   qfac_2d = 0d0
!
!     copy multipole moments and coordinates to local storage
!
   do i = 1, npolerecloc
      iipole = polerecglob(i)
      iglob = ipole(iipole)
      cmp(1,i) = rpole(1,iipole)
      cmp(2,i) = rpole(2,iipole)
      cmp(3,i) = rpole(3,iipole)
      cmp(4,i) = rpole(4,iipole)
      cmp(5,i) = rpole(5,iipole)
      cmp(6,i) = rpole(9,iipole)
      cmp(7,i) = rpole(13,iipole)
      cmp(8,i) = 2.0d0 * rpole(6,iipole)
      cmp(9,i) = 2.0d0 * rpole(7,iipole)
      cmp(10,i) = 2.0d0 * rpole(10,iipole)
      call cmp_to_fmp_site(cmp(1,i),fmp(1,i))
      call bspline_fill_site(iglob,i)
   end do
!
!     assign permanent multipoles to PME grid and perform
!     the 3-D FFT forward transformation
!
   do i = 1, npolerecloc
      iipole = polerecglob(i)
      iglob = ipole(iipole)
      call grid_mpole_site(iglob,i,fmp(1,i))
   end do
   time1 = mpi_wtime()
   timegrid = timegrid + time1-time0
!
!     MPI : Begin reception
!
   time0 = mpi_wtime()
!
!     MPI : add the contributions of the neighbouring processes
!
   call pme_ghost_sum(qgridin_2d)
   time1 = mpi_wtime()
   timerecreccomm = timerecreccomm + time1 - time0
!
!     Perform 3-D FFT forward transform
!
   time0 = mpi_wtime()
   call fft2d_frontmpi(qgridin_2d,qgridout_2d,n1mpimax,n2mpimax,&
   &n3mpimax)
   time1 = mpi_wtime()
   timefft = timefft + time1-time0
!
!     initialize variables required for the scalar summation
!
   time0 = mpi_wtime()
   pterm = (pi/aewald)**2
   volterm = pi * volbox
   nff = nfft1 * nfft2
   nf1 = (nfft1+1) / 2
   nf2 = (nfft2+1) / 2
   nf3 = (nfft3+1) / 2
!
   if ((istart2(rankloc+1).eq.1).and.(jstart2(rankloc+1).eq.1).and.&
   &(kstart2(rankloc+1).eq.1)) then
      qfac_2d(1,1,1) = 0.0d0
   end if
!
!     make the scalar summation over reciprocal lattice
!
   do k3 = kstart2(rankloc+1),kend2(rankloc+1)
      do k2 = jstart2(rankloc+1),jend2(rankloc+1)
         do k1 = istart2(rankloc+1),iend2(rankloc+1)
            m1 = k1 - 1
            m2 = k2 - 1
            m3 = k3 - 1
            if (k1 .gt. nf1)  m1 = m1 - nfft1
            if (k2 .gt. nf2)  m2 = m2 - nfft2
            if (k3 .gt. nf3)  m3 = m3 - nfft3
            if ((m1.eq.0).and.(m2.eq.0).and.(m3.eq.0)) goto 10
            r1 = dble(m1)
            r2 = dble(m2)
            r3 = dble(m3)
            h1 = recip(1,1)*r1 + recip(1,2)*r2 + recip(1,3)*r3
            h2 = recip(2,1)*r1 + recip(2,2)*r2 + recip(2,3)*r3
            h3 = recip(3,1)*r1 + recip(3,2)*r2 + recip(3,3)*r3
            hsq = h1*h1 + h2*h2 + h3*h3
            term = -pterm * hsq
            expterm = 0.0d0
            if (term .gt. -50.0d0) then
               denom = volterm*hsq*bsmod1(k1)*bsmod2(k2)*bsmod3(k3)
               expterm = exp(term) / denom
               if (.not. use_bounds) then
                  expterm = expterm * (1.0d0-cos(pi*xbox*sqrt(hsq)))
               else if (octahedron) then
                  if (mod(m1+m2+m3,2) .ne. 0)  expterm = 0.0d0
               end if
               struc2 = qgridout_2d(1,k1-istart2(rankloc+1)+1,&
               &k2-jstart2(rankloc+1)+1,k3-kstart2(rankloc+1)+1)**2&
               &+ qgridout_2d(2,k1-istart2(rankloc+1)+1,k2-&
               &jstart2(rankloc+1)+1,k3-kstart2(rankloc+1)+1)**2
               eterm = 0.5d0 * f * expterm * struc2
               vterm = (2.0d0/hsq) * (1.0d0-term) * eterm
               vxx = vxx + h1*h1*vterm - eterm
               vxy = vxy + h1*h2*vterm
               vxz = vxz + h1*h3*vterm
               vyy = vyy + h2*h2*vterm - eterm
               vyz = vyz + h2*h3*vterm
               vzz = vzz + h3*h3*vterm - eterm
               qfac_2d(k1-istart2(rankloc+1)+1,k2-jstart2(rankloc+1)+1,k3-&
               &kstart2(rankloc+1)+1) = expterm
            end if
10          continue
         end do
      end do
   end do
!
!     save the virial for use in polarization computation
!
   if (dograd) then
   vmxx = vxx
   vmxy = vxy
   vmxz = vxz
   vmyy = vyy
   vmyz = vyz
   vmzz = vzz
   end if
!
!     account for zeroth grid point for nonperiodic system
!
   if ((istart2(rankloc+1).eq.1).and.(jstart2(rankloc+1).eq.1)&
   &.and.(kstart2(rankloc+1).eq.1)) then
      if (.not. use_bounds) then
         expterm = 0.5d0 * pi / xbox
         struc2 = qgridout_2d(1,1,1,1)**2 + qgridout_2d(2,1,1,1)**2
         e = f * expterm * struc2
         em = em + e
      end if
   end if
!
!     complete the transformation of the PME grid
!
   do k = 1, ksize2(rankloc+1)
      do j = 1, jsize2(rankloc+1)
         do i = 1, isize2(rankloc+1)
            term = qfac_2d(i,j,k)
            qgridout_2d(1,i,j,k) = term*qgridout_2d(1,i,j,k)
            qgridout_2d(2,i,j,k) = term*qgridout_2d(2,i,j,k)
         end do
      end do
   end do
   time1 = mpi_wtime()
   timescalar = timescalar + time1-time0
!
!     perform 3-D FFT backward transform and get potential
!
   time0 = mpi_wtime()
   call fft2d_backmpi(qgridin_2d,qgridout_2d,n1mpimax,n2mpimax,&
   &n3mpimax)
   time1 = mpi_wtime()
   timefft = timefft + time1-time0
!
!     MPI : Begin reception
!
   time0 = mpi_wtime()
!
!     MPI : get the planes of the neighbouring grids the stencils reach
!
   call pme_ghost_scatter(qgridin_2d)
   time1 = mpi_wtime()
   timerecreccomm = timerecreccomm + time1-time0

   time0 = mpi_wtime()
   do i = 1, npolerecloc
      iipole = polerecglob(i)
      iglob = ipole(iipole)
      call fphi_mpole_site(iglob,i)
   end do
   do i = 1, npolerecloc
      do j = 1, 20
         fphirec(j,i) = f * fphirec(j,i)
      end do
      call fphi_to_cphi_site (fphirec(1,i),cphirec(1,i))
   end do
!
!     energy only: the permanent multipole energy
!
   if (.not.dograd) then
      e = 0.0d0
      do i = 1, npolerecloc
         do k = 1, 10
            e = e + fmp(k,i)*fphirec(k,i)
         end do
      end do
      em = em + 0.5d0*e
      return
   end if
!
!     increment the permanent multipole energy and gradient
!
   e = 0.0d0
   do i = 1, npolerecloc
      f1 = 0.0d0
      f2 = 0.0d0
      f3 = 0.0d0
      do k = 1, 10
         e = e + fmp(k,i)*fphirec(k,i)
         f1 = f1 + fmp(k,i)*fphirec(deriv1(k),i)
         f2 = f2 + fmp(k,i)*fphirec(deriv2(k),i)
         f3 = f3 + fmp(k,i)*fphirec(deriv3(k),i)
      end do
      f1 = dble(nfft1) * f1
      f2 = dble(nfft2) * f2
      f3 = dble(nfft3) * f3
      h1 = recip(1,1)*f1 + recip(1,2)*f2 + recip(1,3)*f3
      h2 = recip(2,1)*f1 + recip(2,2)*f2 + recip(2,3)*f3
      h3 = recip(3,1)*f1 + recip(3,2)*f2 + recip(3,3)*f3
      iipole = polerecglob(i)
      iglob = ipole(iipole)
      ii = locrec(iglob)
      demrec(1,ii) = demrec(1,ii) + h1
      demrec(2,ii) = demrec(2,ii) + h2
      demrec(3,ii) = demrec(3,ii) + h3
   end do
   e = 0.5d0 * e
   em = em + e
!
!     distribute torques into the permanent multipole gradient
!
   do i = 1, npolerecloc
      iipole = polerecglob(i)
      trq(1) = cmp(4,i)*cphirec(3,i) - cmp(3,i)*cphirec(4,i)&
      &+ 2.0d0*(cmp(7,i)-cmp(6,i))*cphirec(10,i)&
      &+ cmp(9,i)*cphirec(8,i) + cmp(10,i)*cphirec(6,i)&
      &- cmp(8,i)*cphirec(9,i) - cmp(10,i)*cphirec(7,i)
      trq(2) = cmp(2,i)*cphirec(4,i) - cmp(4,i)*cphirec(2,i)&
      &+ 2.0d0*(cmp(5,i)-cmp(7,i))*cphirec(9,i)&
      &+ cmp(8,i)*cphirec(10,i) + cmp(9,i)*cphirec(7,i)&
      &- cmp(9,i)*cphirec(5,i) - cmp(10,i)*cphirec(8,i)
      trq(3) = cmp(3,i)*cphirec(2,i) - cmp(2,i)*cphirec(3,i)&
      &+ 2.0d0*(cmp(6,i)-cmp(5,i))*cphirec(8,i)&
      &+ cmp(8,i)*cphirec(5,i) + cmp(10,i)*cphirec(9,i)&
      &- cmp(8,i)*cphirec(6,i) - cmp(9,i)*cphirec(10,i)
      call torque_rec (iipole,trq,fix,fiy,fiz,demrec,vtrq)
      vxx = vxx + vtrq(1,1)
      vxy = vxy + vtrq(1,2)
      vxz = vxz + vtrq(1,3)
      vyy = vyy + vtrq(2,2)
      vyz = vyz + vtrq(2,3)
      vzz = vzz + vtrq(3,3)
   end do
!
!     permanent multipole contribution to the internal virial
!
   do i = 1, npolerecloc
      vxx = vxx - cmp(2,i)*cphirec(2,i) - 2.0d0*cmp(5,i)*cphirec(5,i)&
      &- cmp(8,i)*cphirec(8,i) - cmp(9,i)*cphirec(9,i)
      vxy = vxy - 0.5d0*(cmp(3,i)*cphirec(2,i)+cmp(2,i)*cphirec(3,i))&
      &-(cmp(5,i)+cmp(6,i))*cphirec(8,i)&
      &-0.5d0*cmp(8,i)*(cphirec(5,i)+cphirec(6,i))&
      &-0.5d0*(cmp(9,i)*cphirec(10,i)+cmp(10,i)*cphirec(9,i))
      vxz = vxz - 0.5d0*(cmp(4,i)*cphirec(2,i)+cmp(2,i)*cphirec(4,i))&
      &-(cmp(5,i)+cmp(7,i))*cphirec(9,i)&
      &-0.5d0*cmp(9,i)*(cphirec(5,i)+cphirec(7,i))&
      &-0.5d0*(cmp(8,i)*cphirec(10,i)+cmp(10,i)*cphirec(8,i))
      vyy = vyy - cmp(3,i)*cphirec(3,i) - 2.0d0*cmp(6,i)*cphirec(6,i)&
      &- cmp(8,i)*cphirec(8,i) - cmp(10,i)*cphirec(10,i)
      vyz = vyz - 0.5d0*(cmp(4,i)*cphirec(3,i)+cmp(3,i)*cphirec(4,i))&
      &- (cmp(6,i)+cmp(7,i))*cphirec(10,i)&
      &- 0.5d0*cmp(10,i)*(cphirec(6,i)+cphirec(7,i))&
      &- 0.5d0*(cmp(8,i)*cphirec(9,i)+cmp(9,i)*cphirec(8,i))
      vzz = vzz - cmp(4,i)*cphirec(4,i) - 2.0d0*cmp(7,i)*cphirec(7,i)&
      &- cmp(9,i)*cphirec(9,i) - cmp(10,i)*cphirec(10,i)
   end do
!
!     perform dynamic allocation of some local arrays
!
   if (use_chgflx) then
      allocate (pot(nbloc))
      allocate (potrec(nlocrec))
      allocate (decfx(nbloc))
      allocate (decfy(nbloc))
      allocate (decfz(nbloc))
!
!     modify the gradient and virial for charge flux
!
      pot = 0d0
      do i = 1, npolerecloc
         iipole = polerecglob(i)
         iglob = ipole(iipole)
         ilocrec = locrec(iglob)
         potrec(ilocrec) = cphirec(1,i)
      end do
!
!     communicate reciprocal potential to get local values
!
      call commpotrec(pot,potrec)
      call commpot(pot,1)
!
      call dcflux (pot,decfx,decfy,decfz)
      do i = 1, npolebloc
         iipole = poleglob(i)
         ii = ipole(iipole)
         iloc = loc(ii)
         xi = x(ii)
         yi = y(ii)
         zi = z(ii)
         frcx = decfx(iloc)
         frcy = decfy(iloc)
         frcz = decfz(iloc)
         dem(1,iloc) = dem(1,iloc) + frcx
         dem(2,iloc) = dem(2,iloc) + frcy
         dem(3,iloc) = dem(3,iloc) + frcz
         vxx = vxx + xi*frcx
         vxy = vxy + yi*frcx
         vxz = vxz + zi*frcx
         vyy = vyy + yi*frcy
         vyz = vyz + zi*frcy
         vzz = vzz + zi*frcz
      end do

!     perform deallocation of some local arrays

      deallocate (potrec)
      deallocate (pot)
      deallocate (decfx)
      deallocate (decfy)
      deallocate (decfz)
   end if
!
!     increment the internal virial tensor components
!
   vir(1,1) = vir(1,1) + vxx
   vir(2,1) = vir(2,1) + vxy
   vir(3,1) = vir(3,1) + vxz
   vir(1,2) = vir(1,2) + vxy
   vir(2,2) = vir(2,2) + vyy
   vir(3,2) = vir(3,2) + vyz
   vir(1,3) = vir(1,3) + vxz
   vir(2,3) = vir(2,3) + vyz
   vir(3,3) = vir(3,3) + vzz
!
   time1 = mpi_wtime()
   timegrid2 = timegrid2 + time1-time0
!
!     compute recip contribution to lambda derivative for lambda dynamics
!
   if (use_lambdadyn) then
      do i = 1, npolerecloc
         iipole = polerecglob(i)
         iglob = ipole(iipole)
         if (mut(iglob).and.elambda.gt.0) then
            delambdae = delambdae + (rpole(1,iipole)*cphirec(1,i)&
            &+           rpole(2,iipole)*cphirec(2,i)&
            &+           rpole(3,iipole)*cphirec(3,i)&
            &+           rpole(4,iipole)*cphirec(4,i)&
            &+           rpole(5,iipole)*cphirec(5,i)&
            &+           rpole(9,iipole)*cphirec(6,i)&
            &+           rpole(13,iipole)*cphirec(7,i)&
            &+           2d0*rpole(6,iipole)*cphirec(8,i)&
            &+           2d0*rpole(7,iipole)*cphirec(9,i)&
            &+           2d0*rpole(10,iipole)*cphirec(10,i))/elambda
         end if
      end do
   end if
   return
end

!
!> @brief Real space part of the Ewald sum of the permanent multipole
!> interactions, over the pairwise neighbor list.
!>
!> Computes the whole real space part, or its short or long range part
!> for RESPA1 (use_mpoleshortreal, use_mpolelong), with charge
!> penetration damping when use_chgpen is set. The analysis partitions
!> the full (not Ewald) energy of each pair among the atoms. With lambda
!> dynamics, a pair with m mutated sites scales as elambda**m and its
!> derivative goes to delambdae (delambdaesave for the short range part).
!>
!> Reference: W. Smith, "Point Multipoles in the Ewald Summation
!> (Revisited)", CCP5 Newsletter, 46, 18-30, 1998
!> (see http://www.ccp5.org/).
!> @param[in] dograd compute the gradient (dem), the virial and, with
!>                   charge flux, its gradient
!> @param[in] doanal count the interactions (nem), partition the energy
!>                   among the atoms (aem) and print the large
!>                   interactions (verbose) or all of them (debug)
!> @ingroup nonbonded
subroutine emrealc (dograd,doanal)
   use action
   use analyz
   use atmtyp
   use inter
   use molcul
   use atmlst
   use atoms
   use bound
   use boxes
   use cell
   use chgpen
   use chgpot
   use couple
   use cutoff
   use deriv
   use domdec
   use energi
   use ewald
   use group
   use inform
   use iounit
   use math
   use mplpot
   use mpole
   use mutant
   use neigh
   use potent
   use shunt
   use usage
   use virial
   implicit none
   logical, intent(in) :: dograd,doanal
   integer i,j,iglob,kglob,kbis,nnelst
   integer izloc,iyloc,ixloc
   integer ii,kkk,iipole,kkpole
   integer ix,iy,iz
   integer kk,nk,maxk,ib
   integer, allocatable :: klst(:),kpair(:)
   real*8 e,de,f,efull
   real*8 scalek
   real*8 xi,yi,zi
   real*8 xr,yr,zr
   real*8 xix,yix,zix
   real*8 xiy,yiy,ziy
   real*8 xiz,yiz,ziz
   real*8 r,r2,rr1,rr3
   real*8 rr5,rr7,rr9,rr11
   real*8 rr1i,rr3i,rr5i,rr7i
   real*8 rr1k,rr3k,rr5k,rr7k
   real*8 rr1ik,rr3ik,rr5ik
   real*8 rr7ik,rr9ik,rr11ik
   real*8 ci,dix,diy,diz
   real*8 qixx,qixy,qixz
   real*8 qiyy,qiyz,qizz
   real*8 ck,dkx,dky,dkz
   real*8 qkxx,qkxy,qkxz
   real*8 qkyy,qkyz,qkzz
   real*8 dir,dkr,dik,qik
   real*8 qix,qiy,qiz,qir
   real*8 qkx,qky,qkz,qkr
   real*8 diqk,dkqi,qiqk
   real*8 dirx,diry,dirz
   real*8 dkrx,dkry,dkrz
   real*8 dikx,diky,dikz
   real*8 qirx,qiry,qirz
   real*8 qkrx,qkry,qkrz
   real*8 qikx,qiky,qikz
   real*8 qixk,qiyk,qizk
   real*8 qkxi,qkyi,qkzi
   real*8 qikrx,qikry,qikrz
   real*8 qkirx,qkiry,qkirz
   real*8 diqkx,diqky,diqkz
   real*8 dkqix,dkqiy,dkqiz
   real*8 diqkrx,diqkry,diqkrz
   real*8 dkqirx,dkqiry,dkqirz
   real*8 dqikx,dqiky,dqikz
   real*8 corei,corek
   real*8 vali,valk
   real*8 alphai,alphak
   real*8 term1,term2,term3
   real*8 term4,term5,term6
   real*8 term1i,term2i,term3i
   real*8 term1k,term2k,term3k
   real*8 term1ik,term2ik,term3ik
   real*8 term4ik,term5ik
   real*8 poti,potk
   real*8 frcx,frcy,frcz
   real*8 vxx,vyy,vzz
   real*8 vxy,vxz,vyz
   real*8 ttmi(3),ttmk(3)
   real*8 fix(3),fiy(3),fiz(3)
   real*8 dmpi(9),dmpk(9)
   real*8 dmpik(11),dmpe(11)
   real*8 fgrp
   real*8 s,ds,mpoleshortcut2
   real*8 facts,factds
   real*8 delambdaetemp
   real*8 xinv,yinv,zinv
   real*8 ra,expterm,aesq2,afac,bn0,bn1,bn2,bn3,bn4,bn5
   real*8, allocatable :: xpos(:),ypos(:),zpos(:),rpair(:)
   real*8, allocatable :: dmpek(:,:)
   logical testcut,shortrange,longrange,fullrange
   logical usei,proceed
   logical header,huge
   real*8, allocatable, save :: mscale(:)
   real*8, allocatable :: tem(:,:)
   real*8, allocatable :: pot(:)
   real*8, allocatable :: decfx(:)
   real*8, allocatable :: decfy(:)
   real*8, allocatable :: decfz(:)
   character*11 mode
1000 format(' Warning, system moved too much since last neighbor list'&
   &' update, try lowering nlupdate')
!
   if (deb_Path) write(iout,*), 'emrealc '
   header = .true.
!
!     compute the short, long, or full real space part of the summation
   shortrange = use_mpoleshortreal
   longrange  = use_mpolelong
   fullrange  = .not.(shortrange.or.longrange)
   if (shortrange) then
      mode        = 'SHORTEWALD'
   else if (longrange) then
      mode        = 'EWALD'
   else
      mode        = 'EWALD'
   endif
!
!
!     perform dynamic allocation of some local arrays
!
   allocate (tem(3,nbloc))
   allocate (pot(nbloc))
   allocate (decfx(nbloc))
   allocate (decfy(nbloc))
   allocate (decfz(nbloc))
   if (shortrange) then
      maxk = max(1,size(shortelst,1))
   else
      maxk = max(1,size(elst,1))
   end if
   allocate (klst(maxk),kpair(maxk))
   allocate (xpos(maxk),ypos(maxk),zpos(maxk),rpair(maxk))
   allocate (dmpek(6,maxk))
!
!     initialize connected atom scaling and torque arrays
!
   call scale_setup(mscale,n)
   tem = 0.0d0
   pot = 0d0
!
!     set conversion factor, cutoff and switching coefficients
!
   f = electric / dielec
   call switch (mode)
   mpoleshortcut2 = (mpoleshortcut-shortheal)**2
   xinv = 1.0d0 / xcell
   yinv = 1.0d0 / ycell
   zinv = 1.0d0 / zcell
   aesq2 = 2.0d0 * aewald * aewald
   afac = 0.0d0
   if (aewald .gt. 0.0d0)  afac = 1.0d0 / (sqrtpi*aewald)
!
!     compute the real space portion of the Ewald summation
!
   do ii = 1, npolelocnl
      iipole = poleglobnl(ii)
      iglob  = ipole(iipole)
      i      = loc  (iglob)
      if ((i.le.0).or.(i.gt.nbloc)) cycle
      xi = x(iglob)
      yi = y(iglob)
      zi = z(iglob)
      ci = rpole(1,iipole)
      dix = rpole(2,iipole)
      diy = rpole(3,iipole)
      diz = rpole(4,iipole)
      qixx = rpole(5,iipole)
      qixy = rpole(6,iipole)
      qixz = rpole(7,iipole)
      qiyy = rpole(9,iipole)
      qiyz = rpole(10,iipole)
      qizz = rpole(13,iipole)
      usei = use(iglob)
      if (use_chgpen) then
         corei = pcore(iipole)
         vali = pval(iipole)
         alphai = palpha(iipole)
      end if
      do j = 1, n12(iglob)
         mscale(i12(j,iglob)) = m2scale
      end do
      do j = 1, n13(iglob)
         mscale(i13(j,iglob)) = m3scale
      end do
      do j = 1, n14(iglob)
         mscale(i14(j,iglob)) = m4scale
      end do
      do j = 1, n15(iglob)
         mscale(i15(j,iglob)) = m5scale
      end do
!
!     separations to the sites of the list, with the nearest image
!
      if (shortrange) then
         nnelst = nshortelst(ii)
         klst(1:nnelst) = shortelst(1:nnelst,ii)
      else
         nnelst = nelst(ii)
         klst(1:nnelst) = elst(1:nnelst,ii)
      end if
      do kkk = 1, nnelst
         kglob = ipole(klst(kkk))
         xpos(kkk) = x(kglob) - xi
         ypos(kkk) = y(kglob) - yi
         zpos(kkk) = z(kglob) - zi
      end do
      if (use_bounds) then
         if (orthogonal) then
            do kkk = 1, nnelst
               xpos(kkk) = xpos(kkk) - xcell*anint(xpos(kkk)*xinv)
               ypos(kkk) = ypos(kkk) - ycell*anint(ypos(kkk)*yinv)
               zpos(kkk) = zpos(kkk) - zcell*anint(zpos(kkk)*zinv)
            end do
         else
            do kkk = 1, nnelst
               call image (xpos(kkk),ypos(kkk),zpos(kkk))
            end do
         end if
      end if
!
!     keep the sites within the cutoff distance
!
      nk = 0
      do kkk = 1, nnelst
         r2 = xpos(kkk)**2 + ypos(kkk)**2 + zpos(kkk)**2
         testcut = merge(r2 .le. off2.and.r2.ge.mpoleshortcut2,&
         &r2 .le. off2,&
         &longrange&
         &)
         if (testcut) then
            nk = nk + 1
            kpair(nk) = kkk
            rpair(nk) = r2
         end if
      end do
!
!     real space Ewald error function damping of these pairs
!
      do kk = 1, nk
         r2 = rpair(kk)
         r = sqrt(r2)
         ra = aewald * r
         bn0 = erfc(ra) / r
         expterm = exp(-ra*ra)
         bn1 = (bn0+afac*aesq2*expterm) / r2
         bn2 = (3.0d0*bn1+afac*aesq2**2*expterm) / r2
         bn3 = (5.0d0*bn2+afac*aesq2**3*expterm) / r2
         bn4 = (7.0d0*bn3+afac*aesq2**4*expterm) / r2
         bn5 = (9.0d0*bn4+afac*aesq2**5*expterm) / r2
         dmpek(1,kk) = f * bn0
         dmpek(2,kk) = f * bn1
         dmpek(3,kk) = f * bn2
         dmpek(4,kk) = f * bn3
         dmpek(5,kk) = f * bn4
         dmpek(6,kk) = f * bn5
      end do
!
!     evaluate the sites within the cutoff distance
!
      do kk = 1, nk
         kkk = kpair(kk)
         kkpole = klst(kkk)
         kglob = ipole(kkpole)
         if (use_group)  call groups (fgrp,iglob,kglob,0,0,0,0)
         kbis = loc(kglob)
         proceed = (usei .or. use(kglob))
         if (.not.proceed) cycle
         if (kbis.eq.0) then
            write(iout,1000)
            cycle
         end if
         xr = xpos(kkk)
         yr = ypos(kkk)
         zr = zpos(kkk)
         r2 = rpair(kk)
         r = sqrt(r2)
         ck = rpole(1,kkpole)
         dkx = rpole(2,kkpole)
         dky = rpole(3,kkpole)
         dkz = rpole(4,kkpole)
         qkxx = rpole(5,kkpole)
         qkxy = rpole(6,kkpole)
         qkxz = rpole(7,kkpole)
         qkyy = rpole(9,kkpole)
         qkyz = rpole(10,kkpole)
         qkzz = rpole(13,kkpole)
!
!     intermediates involving moments and separation distance
!
         dir = dix*xr + diy*yr + diz*zr
         qix = qixx*xr + qixy*yr + qixz*zr
         qiy = qixy*xr + qiyy*yr + qiyz*zr
         qiz = qixz*xr + qiyz*yr + qizz*zr
         qir = qix*xr + qiy*yr + qiz*zr
         dkr = dkx*xr + dky*yr + dkz*zr
         qkx = qkxx*xr + qkxy*yr + qkxz*zr
         qky = qkxy*xr + qkyy*yr + qkyz*zr
         qkz = qkxz*xr + qkyz*yr + qkzz*zr
         qkr = qkx*xr + qky*yr + qkz*zr
         dik = dix*dkx + diy*dky + diz*dkz
         qik = qix*qkx + qiy*qky + qiz*qkz
         diqk = dix*qkx + diy*qky + diz*qkz
         dkqi = dkx*qix + dky*qiy + dkz*qiz
         qiqk = 2.0d0*(qixy*qkxy+qixz*qkxz+qiyz*qkyz)&
         &+ qixx*qkxx + qiyy*qkyy + qizz*qkzz
!
!     additional intermediates involving moments and distance
!
         dirx = diy*zr - diz*yr
         diry = diz*xr - dix*zr
         dirz = dix*yr - diy*xr
         dkrx = dky*zr - dkz*yr
         dkry = dkz*xr - dkx*zr
         dkrz = dkx*yr - dky*xr
         dikx = diy*dkz - diz*dky
         diky = diz*dkx - dix*dkz
         dikz = dix*dky - diy*dkx
         qirx = qiz*yr - qiy*zr
         qiry = qix*zr - qiz*xr
         qirz = qiy*xr - qix*yr
         qkrx = qkz*yr - qky*zr
         qkry = qkx*zr - qkz*xr
         qkrz = qky*xr - qkx*yr
         qikx = qky*qiz - qkz*qiy
         qiky = qkz*qix - qkx*qiz
         qikz = qkx*qiy - qky*qix
         qixk = qixx*qkx + qixy*qky + qixz*qkz
         qiyk = qixy*qkx + qiyy*qky + qiyz*qkz
         qizk = qixz*qkx + qiyz*qky + qizz*qkz
         qkxi = qkxx*qix + qkxy*qiy + qkxz*qiz
         qkyi = qkxy*qix + qkyy*qiy + qkyz*qiz
         qkzi = qkxz*qix + qkyz*qiy + qkzz*qiz
         qikrx = qizk*yr - qiyk*zr
         qikry = qixk*zr - qizk*xr
         qikrz = qiyk*xr - qixk*yr
         qkirx = qkzi*yr - qkyi*zr
         qkiry = qkxi*zr - qkzi*xr
         qkirz = qkyi*xr - qkxi*yr
         diqkx = dix*qkxx + diy*qkxy + diz*qkxz
         diqky = dix*qkxy + diy*qkyy + diz*qkyz
         diqkz = dix*qkxz + diy*qkyz + diz*qkzz
         dkqix = dkx*qixx + dky*qixy + dkz*qixz
         dkqiy = dkx*qixy + dky*qiyy + dkz*qiyz
         dkqiz = dkx*qixz + dky*qiyz + dkz*qizz
         diqkrx = diqkz*yr - diqky*zr
         diqkry = diqkx*zr - diqkz*xr
         diqkrz = diqky*xr - diqkx*yr
         dkqirx = dkqiz*yr - dkqiy*zr
         dkqiry = dkqix*zr - dkqiz*xr
         dkqirz = dkqiy*xr - dkqix*yr
         dqikx = diy*qkz - diz*qky + dky*qiz - dkz*qiy&
         &- 2.0d0*(qixy*qkxz+qiyy*qkyz+qiyz*qkzz&
         &-qixz*qkxy-qiyz*qkyy-qizz*qkyz)
         dqiky = diz*qkx - dix*qkz + dkz*qix - dkx*qiz&
         &- 2.0d0*(qixz*qkxx+qiyz*qkxy+qizz*qkxz&
         &-qixx*qkxz-qixy*qkyz-qixz*qkzz)
         dqikz = dix*qky - diy*qkx + dkx*qiy - dky*qix&
         &- 2.0d0*(qixx*qkxy+qixy*qkyy+qixz*qkyz&
         &-qixy*qkxx-qiyy*qkxy-qiyz*qkxz)
!
!     get reciprocal distance terms for this interaction
!
         rr1 = f / r
         rr3 = rr1 / r2
         rr5 = 3.0d0 * rr3 / r2
         rr7 = 5.0d0 * rr5 / r2
         rr9 = 7.0d0 * rr7 / r2
         rr11 = 9.0d0 * rr9 / r2
!
!     calculate real space Ewald error function damping
!
         do ib = 1, 6
            dmpe(2*ib-1) = dmpek(ib,kk)
         end do
!
!     find damped multipole intermediates and energy value
!
         if (use_chgpen) then
            corek = pcore(kkpole)
            valk = pval(kkpole)
            alphak = palpha(kkpole)
            term1 = corei*corek
            term1i = corek*vali
            term2i = corek*dir
            term3i = corek*qir
            term1k = corei*valk
            term2k = -corei*dkr
            term3k = corei*qkr
            term1ik = vali*valk
            term2ik = valk*dir - vali*dkr + dik
            term3ik = vali*qkr + valk*qir - dir*dkr&
            &+ 2.0d0*(dkqi-diqk+qiqk)
            term4ik = dir*qkr - dkr*qir - 4.0d0*qik
            term5ik = qir*qkr
            call damppole (r,11,alphai,alphak,&
            &dmpi,dmpk,dmpik)
!
!     the full (not Ewald) energy of the interaction for the analysis
!
            if (doanal) efull = mscale(kglob) * (term1*rr1&
            &+ term4ik*dmpik(7)*rr7 + term5ik*dmpik(9)*rr9&
            &+ term1i*dmpi(1)*rr1 + term1k*dmpk(1)*rr1&
            &+ term1ik*dmpik(1)*rr1 + term2i*dmpi(3)*rr3&
            &+ term2k*dmpk(3)*rr3 + term2ik*dmpik(3)*rr3&
            &+ term3i*dmpi(5)*rr5 + term3k*dmpk(5)*rr5&
            &+ term3ik*dmpik(5)*rr5)
            scalek = mscale(kglob)
            if (use_group)  scalek = scalek * fgrp
            rr1i = dmpe(1) - (1.0d0-scalek*dmpi(1))*rr1
            rr3i = dmpe(3) - (1.0d0-scalek*dmpi(3))*rr3
            rr5i = dmpe(5) - (1.0d0-scalek*dmpi(5))*rr5
            rr7i = dmpe(7) - (1.0d0-scalek*dmpi(7))*rr7
            rr1k = dmpe(1) - (1.0d0-scalek*dmpk(1))*rr1
            rr3k = dmpe(3) - (1.0d0-scalek*dmpk(3))*rr3
            rr5k = dmpe(5) - (1.0d0-scalek*dmpk(5))*rr5
            rr7k = dmpe(7) - (1.0d0-scalek*dmpk(7))*rr7
            rr1ik = dmpe(1) - (1.0d0-scalek*dmpik(1))*rr1
            rr3ik = dmpe(3) - (1.0d0-scalek*dmpik(3))*rr3
            rr5ik = dmpe(5) - (1.0d0-scalek*dmpik(5))*rr5
            rr7ik = dmpe(7) - (1.0d0-scalek*dmpik(7))*rr7
            rr9ik = dmpe(9) - (1.0d0-scalek*dmpik(9))*rr9
            rr11ik = dmpe(11) - (1.0d0-scalek*dmpik(11))*rr11
            rr1 = dmpe(1) - (1.0d0-scalek)*rr1
            rr3 = dmpe(3) - (1.0d0-scalek)*rr3
            e = term1*rr1 + term4ik*rr7ik + term5ik*rr9ik&
            &+ term1i*rr1i + term1k*rr1k + term1ik*rr1ik&
            &+ term2i*rr3i + term2k*rr3k + term2ik*rr3ik&
            &+ term3i*rr5i + term3k*rr5k + term3ik*rr5ik
!
!     find damped multipole intermediates for force and torque
!
            de = term1*rr3 + term4ik*rr9ik + term5ik*rr11ik&
            &+ term1i*rr3i + term1k*rr3k + term1ik*rr3ik&
            &+ term2i*rr5i + term2k*rr5k + term2ik*rr5ik&
            &+ term3i*rr7i + term3k*rr7k + term3ik*rr7ik
            term1 = -corek*rr3i - valk*rr3ik&
            &+ dkr*rr5ik - qkr*rr7ik
            term2 = corei*rr3k + vali*rr3ik&
            &+ dir*rr5ik + qir*rr7ik
            term3 = 2.0d0 * rr5ik
            term4 = -2.0d0 * (corek*rr5i+valk*rr5ik&
            &-dkr*rr7ik+qkr*rr9ik)
            term5 = -2.0d0 * (corei*rr5k+vali*rr5ik&
            &+dir*rr7ik+qir*rr9ik)
            term6 = 4.0d0 * rr7ik
!
!     find standard multipole intermediates and energy value
!
         else
            term1 = ci*ck
            term2 = ck*dir - ci*dkr + dik
            term3 = ci*qkr + ck*qir - dir*dkr&
            &+ 2.0d0*(dkqi-diqk+qiqk)
            term4 = dir*qkr - dkr*qir - 4.0d0*qik
            term5 = qir*qkr
            if (doanal) efull = mscale(kglob) * (term1*rr1&
            &+ term2*rr3 + term3*rr5 + term4*rr7 + term5*rr9)
            scalek = 1.0d0 - mscale(kglob)
            if (use_group)  then
               scalek = 1.0d0 - mscale(kglob) * fgrp
            end if
            rr1 = dmpe(1) - scalek*rr1
            rr3 = dmpe(3) - scalek*rr3
            rr5 = dmpe(5) - scalek*rr5
            rr7 = dmpe(7) - scalek*rr7
            rr9 = dmpe(9) - scalek*rr9
            rr11 = dmpe(11) - scalek*rr11
            e = term1*rr1 + term2*rr3 + term3*rr5&
            &+ term4*rr7 + term5*rr9
!
!
!     find standard multipole intermediates for force and torque
!
            de = term1*rr3 + term2*rr5 + term3*rr7&
            &+ term4*rr9 + term5*rr11
            term1 = -ck*rr3 + dkr*rr5 - qkr*rr7
            term2 = ci*rr3 + dir*rr5 + qir*rr7
            term3 = 2.0d0 * rr5
            term4 = -2.0d0 * (ck*rr5-dkr*rr7+qkr*rr9)
            term5 = -2.0d0 * (ci*rr5+dir*rr7+qir*rr9)
            term6 = 4.0d0 * rr7
         end if
!
!     the multipoles (and charge penetration and charge flux parameters)
!     of the mutated sites are elambda times their original values, so
!     the pair energy is elambda**m times its original value with m the
!     number of mutated sites of the pair
!
         if (use_lambdadyn .and. dograd) then
            delambdaetemp = 0.0d0
            if (elambda.gt.0.0d0) then
               if (mut(iglob)) delambdaetemp = delambdaetemp + e/elambda
               if (mut(kglob)) delambdaetemp = delambdaetemp + e/elambda
            end if
         end if
!
!     compute the energy contributions for this interaction
!
         if(shortrange .or. longrange)&
         &call switch_respa(r,ewaldshortcut,shortheal,s,ds)

!
!     fix the s and ds factors, depending on the range
!
         if(shortrange) then
            facts  =         s
            factds =      - ds
         else if(longrange) then
            facts  = 1.0d0 - s
            factds =        ds
         else
            facts  = 1.0d0
            factds = 0.0d0
         endif
!
!     store the potential at each site for use in charge flux, with
!     the switching factor of the short or long range part
!
         if (use_chgflx .and. dograd) then
            if (use_chgpen) then
               term1i = corek*rr1i + valk*rr1ik
               term1k = corei*rr1k + vali*rr1ik
               term2i = -dkr * rr3ik
               term2k = dir * rr3ik
               term3i = qkr * rr5ik
               term3k = qir * rr5ik
               poti = term1i + term2i + term3i
               potk = term1k + term2k + term3k
            else
               poti = ck*rr1 - dkr*rr3 + qkr*rr5
               potk = ci*rr1 + dir*rr3 + qir*rr5
            end if
            pot(i) = pot(i) + facts*poti
            pot(kbis) = pot(kbis) + facts*potk
         end if

         em = em + facts * e
!
!     count the interactions, partition their full energy among the
!     atoms, and print a message if it is large
!
         if (doanal .and. efull.ne.0.0d0) then
            nem = nem + 1
            aem(i) = aem(i) + 0.5d0*efull
            aem(kbis) = aem(kbis) + 0.5d0*efull
            if (molcule(iglob) .ne. molcule(kglob)) then
               einter = einter + efull
            end if
            huge = (abs(efull) .gt. 100.0d0)
            if (debug .or. (verbose.and.huge)) then
               if (header) then
                  header = .false.
                  write (iout,20)
20                   format (/,' Individual Atomic Multipole',&
                  &' Interactions :',&
                  &//,' Type',14x,'Atom Names',&
                  &15x,'Distance',8x,'Energy',/)
               end if
               write (iout,30)  iglob,name(iglob),kglob,name(kglob),&
               &r,efull
30                format (' M-Pole',4x,2(i7,'-',a3),9x,&
               &f10.4,2x,f12.4)
            end if
         end if
         if (.not.dograd) cycle

         if (use_lambdadyn) then
            delambdaetemp = facts*delambdaetemp
            if (shortrange) then
               delambdaesave = delambdaesave + delambdaetemp
            else
               delambdae = delambdae + delambdaetemp
            end if
         end if
!
!     compute the force components for this interaction
!
         frcx = facts*(de*xr + term1*dix + term2*dkx&
         &+ term3*(diqkx-dkqix) + term4*qix&
         &+ term5*qkx + term6*(qixk+qkxi))&
         &+ factds*xr*e/r
         frcy = facts*(de*yr + term1*diy + term2*dky&
         &+ term3*(diqky-dkqiy) + term4*qiy&
         &+ term5*qky + term6*(qiyk+qkyi))&
         &+ factds*yr*e/r
         frcz = facts*(de*zr + term1*diz + term2*dkz&
         &+ term3*(diqkz-dkqiz) + term4*qiz&
         &+ term5*qkz + term6*(qizk+qkzi))&
         &+ factds*zr*e/r
!
!     compute the torque components for this interaction
!
         if (use_chgpen)  rr3 = rr3ik
         ttmi(1) = facts*(-rr3*dikx + term1*dirx&
         &+ term3*(dqikx+dkqirx)&
         &- term4*qirx - term6*(qikrx+qikx))
         ttmi(2) = facts*(-rr3*diky + term1*diry&
         &+ term3*(dqiky+dkqiry)&
         &- term4*qiry - term6*(qikry+qiky))
         ttmi(3) = facts*(-rr3*dikz + term1*dirz&
         &+ term3*(dqikz+dkqirz)&
         &- term4*qirz - term6*(qikrz+qikz))
         ttmk(1) = facts*(rr3*dikx + term2*dkrx&
         &- term3*(dqikx+diqkrx)&
         &- term5*qkrx - term6*(qkirx-qikx))
         ttmk(2) = facts*(rr3*diky + term2*dkry&
         &- term3*(dqiky+diqkry)&
         &- term5*qkry - term6*(qkiry-qiky))
         ttmk(3) = facts*(rr3*dikz + term2*dkrz&
         &- term3*(dqikz+diqkrz)&
         &- term5*qkrz - term6*(qkirz-qikz))
!
!     increment force-based gradient and torque on first site
!
         dem(1,i) = dem(1,i) + frcx
         dem(2,i) = dem(2,i) + frcy
         dem(3,i) = dem(3,i) + frcz
         tem(1,i) = tem(1,i) + ttmi(1)
         tem(2,i) = tem(2,i) + ttmi(2)
         tem(3,i) = tem(3,i) + ttmi(3)
!
!     increment force-based gradient and torque on second site
!
         dem(1,kbis) = dem(1,kbis) - frcx
         dem(2,kbis) = dem(2,kbis) - frcy
         dem(3,kbis) = dem(3,kbis) - frcz
         tem(1,kbis) = tem(1,kbis) + ttmk(1)
         tem(2,kbis) = tem(2,kbis) + ttmk(2)
         tem(3,kbis) = tem(3,kbis) + ttmk(3)
!
!     increment the virial due to pairwise Cartesian forces
!
         vxx = -xr * frcx
         vxy = -0.5d0 * (yr*frcx+xr*frcy)
         vxz = -0.5d0 * (zr*frcx+xr*frcz)
         vyy = -yr * frcy
         vyz = -0.5d0 * (zr*frcy+yr*frcz)
         vzz = -zr * frcz
         vir(1,1) = vir(1,1) + vxx
         vir(2,1) = vir(2,1) + vxy
         vir(3,1) = vir(3,1) + vxz
         vir(1,2) = vir(1,2) + vxy
         vir(2,2) = vir(2,2) + vyy
         vir(3,2) = vir(3,2) + vyz
         vir(1,3) = vir(1,3) + vxz
         vir(2,3) = vir(2,3) + vyz
         vir(3,3) = vir(3,3) + vzz
      end do
!
!     reset exclusion coefficients for connected atoms
!
      do j = 1, n12(iglob)
         mscale(i12(j,iglob)) = 1.0d0
      end do
      do j = 1, n13(iglob)
         mscale(i13(j,iglob)) = 1.0d0
      end do
      do j = 1, n14(iglob)
         mscale(i14(j,iglob)) = 1.0d0
      end do
      do j = 1, n15(iglob)
         mscale(i15(j,iglob)) = 1.0d0
      end do
   end do
!
!     resolve site torques then increment forces and virial
!
   if (dograd) then
   do ii = 1, npolelocnl
      iipole = poleglobnl(ii)
      iglob = ipole(iipole)
      i = loc(iglob)
      if ((i.le.0).or.(i.gt.nbloc)) cycle
      iz = zaxis(iipole)
      ix = xaxis(iipole)
      iy = abs(yaxis(iipole))
      if (iz .eq. 0)  iz = iglob
      if (ix .eq. 0)  ix = iglob
      if (iy .eq. 0)  iy = iglob
      izloc = loc(iz)
      ixloc = loc(ix)
      iyloc = loc(iy)
      if ((izloc.lt.0).or.(izloc.gt.nbloc)) cycle
      if ((ixloc.lt.0).or.(ixloc.gt.nbloc)) cycle
      if ((iyloc.lt.0).or.(iyloc.gt.nbloc)) cycle
      call torque (iipole,tem(1,i),fix,fiy,fiz,dem)
      xiz = x(iz) - x(iglob)
      yiz = y(iz) - y(iglob)
      ziz = z(iz) - z(iglob)
      xix = x(ix) - x(iglob)
      yix = y(ix) - y(iglob)
      zix = z(ix) - z(iglob)
      xiy = x(iy) - x(iglob)
      yiy = y(iy) - y(iglob)
      ziy = z(iy) - z(iglob)
      vxx = xix*fix(1) + xiy*fiy(1) + xiz*fiz(1)
      vxy = 0.5d0 * (yix*fix(1) + yiy*fiy(1) + yiz*fiz(1)&
      &+ xix*fix(2) + xiy*fiy(2) + xiz*fiz(2))
      vxz = 0.5d0 * (zix*fix(1) + ziy*fiy(1) + ziz*fiz(1)&
      &+ xix*fix(3) + xiy*fiy(3) + xiz*fiz(3))
      vyy = yix*fix(2) + yiy*fiy(2) + yiz*fiz(2)
      vyz = 0.5d0 * (zix*fix(2) + ziy*fiy(2) + ziz*fiz(2)&
      &+ yix*fix(3) + yiy*fiy(3) + yiz*fiz(3))
      vzz = zix*fix(3) + ziy*fiy(3) + ziz*fiz(3)
      vir(1,1) = vir(1,1) + vxx
      vir(2,1) = vir(2,1) + vxy
      vir(3,1) = vir(3,1) + vxz
      vir(1,2) = vir(1,2) + vxy
      vir(2,2) = vir(2,2) + vyy
      vir(3,2) = vir(3,2) + vyz
      vir(1,3) = vir(1,3) + vxz
      vir(2,3) = vir(2,3) + vyz
      vir(3,3) = vir(3,3) + vzz
   end do
   end if
!
!     modify the gradient and virial for charge flux
!
   if (use_chgflx .and. dograd) then
!
!      first communicate potential
!
      call commpotsum(pot,0)
      call commpot(pot,1)
!
      call dcflux (pot,decfx,decfy,decfz)
      do ii = 1, npolebloc
         iipole = poleglob(ii)
         iglob = ipole(iipole)
         i = loc(iglob)
         xi = x(iglob)
         yi = y(iglob)
         zi = z(iglob)
         frcx = decfx(i)
         frcy = decfy(i)
         frcz = decfz(i)
         dem(1,i) = dem(1,i) + frcx
         dem(2,i) = dem(2,i) + frcy
         dem(3,i) = dem(3,i) + frcz
         vxx = xi * frcx
         vxy = yi * frcx
         vxz = zi * frcx
         vyy = yi * frcy
         vyz = zi * frcy
         vzz = zi * frcz
         vir(1,1) = vir(1,1) + vxx
         vir(2,1) = vir(2,1) + vxy
         vir(3,1) = vir(3,1) + vxz
         vir(1,2) = vir(1,2) + vxy
         vir(2,2) = vir(2,2) + vyy
         vir(3,2) = vir(3,2) + vyz
         vir(1,3) = vir(1,3) + vxz
         vir(2,3) = vir(2,3) + vyz
         vir(3,3) = vir(3,3) + vzz
      end do
   end if
!
!     perform deallocation of some local arrays
!
   deallocate (tem)
   deallocate (pot)
   deallocate (decfx)
   deallocate (decfy)
   deallocate (decfz)
   deallocate (klst,kpair)
   deallocate (xpos,ypos,zpos,rpair)
   deallocate (dmpek)
   return
end
