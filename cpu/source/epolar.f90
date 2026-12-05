!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  induced dipole polarization: energy (epolar), energy and    ##
!     ##  derivatives (epolar1), energy and analysis (epolar3)        ##
!     ##                                                              ##
!     ##################################################################
!
!
!     the three entry points share the driver epolarc, the reciprocal
!     space routine eprecip1 and the real space kernel eprealc (TCG has
!     its own routines)
!
!> @file epolar.f90
!> @brief Induced dipole polarization: energy, gradient and analysis,
!> and the total dipole moment of the system.
!
!> @brief Induced dipole polarization energy, in ep.
!>
!> Uses the TCG routines when polalg is 3 (after epolar_tcg_check), the
!> particle mesh Ewald driver epolarc otherwise.
!> @ingroup polarization
subroutine epolar
   use inform
   use iounit
   use polpot
   implicit none
   if (deb_Path) write(iout,*), 'epolar '
   if (polalg.eq.3) then
      call epolar_tcg_check (.false.)
      call epolar3tcg
   else
      call epolarc (.false.,.false.)
   end if
end
!
!> @brief Induced dipole polarization energy, gradient (dep) and virial.
!>
!> Uses the TCG routines when the solver (polalgshort for the short range
!> part of RESPA1, polalg otherwise) is 3 (after epolar_tcg_check),
!> epolarc otherwise.
!> @ingroup polarization
subroutine epolar1
   use inform
   use iounit
   use polpot
   use potent
   implicit none
   if (deb_Path) write(iout,*), 'epolar1 '
   if (use_polarshortreal) then
      if (polalgshort.eq.3) then
         call epolar_tcg_check (.true.)
         call epolar1tcg
      else
         call epolarc (.true.,.false.)
      end if
   else
      if (polalg.eq.3) then
         call epolar_tcg_check (.true.)
         call epolar1tcg
      else
         call epolarc (.true.,.false.)
      end if
   end if
end
!
!> @brief Induced dipole polarization energy, number of interactions
!> (nep) and energy partitioned among the atoms (aep).
!>
!> Uses the TCG routines when polalg is 3 (after epolar_tcg_check),
!> epolarc otherwise.
!> @ingroup polarization
subroutine epolar3
   use inform
   use iounit
   use polpot
   implicit none
   if (deb_Path) write(iout,*), 'epolar3 '
   if (polalg.eq.3) then
      call epolar_tcg_check (.false.)
      call epolar3tcg
   else
      call epolarc (.false.,.true.)
   end if
end
!
!> @brief Stops with an error when the TCG solver (polar-alg 3) is used
!> with a feature that only epolarc implements.
!>
!> Rejected: group weights that scale some interactions (switch_group is
!> not applied), and for the gradient lambda dynamics (no polarization
!> part in delambdae) and charge flux (no charge flux gradient of the
!> polarization). Uses global data only, so all the processes stop.
!> @param[in] dograd the gradient is computed (epolar1)
!> @ingroup polarization
subroutine epolar_tcg_check (dograd)
   use domdec
   use iounit
   use potent
   implicit none
   logical, intent(in) :: dograd
   logical group_scaled
10 format(/,' EPOLAR  --  TCG (polar-alg 3) does not implement ',a,&
   &/,' use polar-alg 1 or 2')
!
   if (group_scaled()) then
      if (rank.eq.0) write(iout,10) 'group-scaled polarization'
      call fatal
   end if
   if (.not.dograd) return
   if (use_lambdadyn) then
      if (rank.eq.0) write(iout,10) 'lambda dynamics'
      call fatal
   end if
   if (use_chgflx) then
      if (rank.eq.0) write(iout,10) 'charge flux'
      call fatal
   end if
   return
end
!
!> @brief Driver of the polarization: computes the induced dipoles, then
!> the reciprocal space, real space, self and cell dipole terms of the
!> particle mesh Ewald polarization energy.
!>
!> Rotates the multipoles into the global frame first when the permanent
!> multipoles are not used. With use_pmecore, the reciprocal space part
!> is done by the reciprocal processes and the rest by the direct ones.
!> The cell dipole correction is added for a 'VACUUM' boundary. With
!> lambda dynamics, the diagonal term of the mutated sites and the
!> derivative of the permanent field (deflambda) are added to delambdae.
!> With groups, the group polarization is applied at the end
!> (switch_group_grad, which also scales the polarization virial, or
!> switch_group_ene).
!> @param[in] dograd compute the derivatives (dep) and the virial
!> @param[in] doanal count the interactions (nep) and partition the
!>                   energy among the atoms (aep)
!> @ingroup polarization
subroutine epolarc (dograd,doanal)
   use action
   use analyz
   use atmlst
   use atoms
   use boxes
   use chgpot
   use deriv
   use domdec
   use energi
   use ewald
   use group
   use inform
   use iounit
   use math
   use mpole
   use mutant
   use polar
   use polpot
   use potent
   use pme
   use virial
   use mpi
   implicit none
   logical, intent(in) :: dograd,doanal
   integer commloc
   integer i,j,ii,iglob,iipole,ierr
   real*8 e,f,term,fterm
   real*8 dix,diy,diz
   real*8 uix,uiy,uiz,uii
   real*8 xd,yd,zd
   real*8 xq,yq,zq
   real*8 xu,yu,zu
   real*8 xup,yup,zup
   real*8 xv,yv,zv,vterm
   real*8 xufield,yufield
   real*8 zufield
   real*8 fix(3),fiy(3),fiz(3)
   real*8 trq(3)
   real*8 virpol(3,3)
   integer iz,ix,iy
   real*8 lever(3,3),vtrq(3,3)
!
   if (deb_Path) write(iout,*), 'epolarc '
!
!
!     zero out the polarization energy, derivatives and analysis
!
   ep = 0.0d0
   if (dograd) dep = 0d0
   if (doanal) then
      nep = 0
      aep = 0d0
   end if
!
!     keep the virial so that the polarization part can be group scaled
!
   if (use_group .and. dograd) virpol = vir
   if (use_lambdadyn .and. dograd) then
      if (.not.use_mpole) delambdae = 0d0
!
!     allocate derivative of permanent direct field wrt to lambda
!
      if (allocated(deflambda)) deallocate (deflambda)
      allocate (deflambda(3,2,npolebloc))
      deflambda = 0d0
   end if
   if (npole .eq. 0)  return
   aewald = apewald
!
!     set the energy unit conversion factor
!
   f = electric / dielec
!
!     check the sign of multipole components at chiral sites
!
   if (.not. use_mpole)  call chkpole(.false.)
!
!     rotate the multipole components into the global frame
!
   if (.not. use_mpole)  call rotpole
!
!     compute the induced dipoles at each polarizable atom
!
   call induce
!
!     compute the reciprocal space part of the Ewald summation
!
   if ((.not.(use_pmecore)).or.(use_pmecore).and.(rank.gt.ndir-1))&
   &then
      if (use_prec) then
         call eprecip1 (dograd)
      end if
   end if
!
!     compute the real space part of the Ewald summation
!
   if ((.not.(use_pmecore)).or.(use_pmecore).and.(rank.le.ndir-1))&
   &then
      if (use_preal) then
         call eprealc (dograd,doanal)
      end if

      if (use_pself) then
!
!     compute the Ewald self-energy term over all the atoms
!
         term = 2.0d0 * aewald * aewald
         fterm = -f * aewald / sqrtpi
         do ii = 1, npoleloc
            iipole = poleglob(ii)
            dix = rpole(2,iipole)
            diy = rpole(3,iipole)
            diz = rpole(4,iipole)
            uix = uind(1,iipole)
            uiy = uind(2,iipole)
            uiz = uind(3,iipole)
            uii = dix*uix + diy*uiy + diz*uiz
            e = fterm * term * uii / 3.0d0
            ep = ep + e
            if (doanal) then
               i = loc(ipole(iipole))
               nep = nep + 1
               aep(i) = aep(i) + e
            end if
         end do
!
!       compute the self-energy torque term due to induced dipole
!
         if (dograd) then
            term = (4.0d0/3.0d0) * f * aewald**3 / sqrtpi
            do ii = 1, npoleloc
               iipole = poleglob(ii)
               dix = rpole(2,iipole)
               diy = rpole(3,iipole)
               diz = rpole(4,iipole)
               uix = 0.5d0 * (uind(1,iipole)+uinp(1,iipole))
               uiy = 0.5d0 * (uind(2,iipole)+uinp(2,iipole))
               uiz = 0.5d0 * (uind(3,iipole)+uinp(3,iipole))
               trq(1) = term * (diy*uiz-diz*uiy)
               trq(2) = term * (diz*uix-dix*uiz)
               trq(3) = term * (dix*uiy-diy*uix)
               call torque (iipole,trq,fix,fiy,fiz,dep)
!
!     virial of the forces on the frame-defining atoms
!
               iglob = ipole(iipole)
               iz = zaxis(iipole)
               ix = xaxis(iipole)
               iy = abs(yaxis(iipole))
               if (iz .eq. 0)  iz = iglob
               if (ix .eq. 0)  ix = iglob
               if (iy .eq. 0)  iy = iglob
               lever(:,1) = (/x(iz)-x(iglob),y(iz)-y(iglob),z(iz)-z(iglob)/)
               lever(:,2) = (/x(ix)-x(iglob),y(ix)-y(iglob),z(ix)-z(iglob)/)
               lever(:,3) = (/x(iy)-x(iglob),y(iy)-y(iglob),z(iy)-z(iglob)/)
               do j = 1, 3
                  vtrq(:,j) = lever(:,1)*fiz(j) + lever(:,2)*fix(j)&
                  &+ lever(:,3)*fiy(j)
               end do
               vir = vir + 0.5d0*(vtrq+transpose(vtrq))
            end do
         end if
!
!       compute the cell dipole boundary correction term
!
         if (boundary .eq. 'VACUUM') then
            commloc = COMM_TINKER
            if (use_pmecore) commloc = comm_dir
            xd = 0.0d0
            yd = 0.0d0
            zd = 0.0d0
            xu = 0.0d0
            yu = 0.0d0
            zu = 0.0d0
            xup = 0.0d0
            yup = 0.0d0
            zup = 0.0d0
            do i = 1, npoleloc
               iipole = poleglob(i)
               iglob = ipole(iipole)
               xd = xd + rpole(2,iipole) + rpole(1,iipole)*x(iglob)
               yd = yd + rpole(3,iipole) + rpole(1,iipole)*y(iglob)
               zd = zd + rpole(4,iipole) + rpole(1,iipole)*z(iglob)
               xu = xu + uind(1,iipole)
               yu = yu + uind(2,iipole)
               zu = zu + uind(3,iipole)
               xup = xup + uinp(1,iipole)
               yup = yup + uinp(2,iipole)
               zup = zup + uinp(3,iipole)
            end do
            call MPI_ALLREDUCE(MPI_IN_PLACE,xd,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE,yd,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE,zd,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE,xu,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE,yu,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE,zu,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE,xup,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE,yup,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            call MPI_ALLREDUCE(MPI_IN_PLACE,zup,1,MPI_REAL8,MPI_SUM,&
            &commloc,ierr)
            term = (2.0d0/3.0d0) * f * (pi/volbox)
            e = term*(xd*xu+yd*yu+zd*zu)
            if (rank.eq.0) then
               ep = ep + e
               if (doanal) nep = nep + 1
            end if
            if (doanal) then
               do ii = 1, npoleloc
                  iipole = poleglob(ii)
                  i = loc(ipole(iipole))
                  aep(i) = aep(i) + e/dble(npole)
               end do
            end if
            if (dograd) then
            do ii = 1, npoleloc
               iipole = poleglob(ii)
               iglob = ipole(iipole)
               i = loc(iglob)
               dep(1,i) = dep(1,i) + term*rpole(1,iipole)*(xu+xup)
               dep(2,i) = dep(2,i) + term*rpole(1,iipole)*(yu+yup)
               dep(3,i) = dep(3,i) + term*rpole(1,iipole)*(zu+zup)
            end do
            xufield = -term * (xu+xup)
            yufield = -term * (yu+yup)
            zufield = -term * (zu+zup)
            do i = 1, npoleloc
               iipole = poleglob(i)
               trq(1) = rpole(3,iipole)*zufield - rpole(4,iipole)*yufield
               trq(2) = rpole(4,iipole)*xufield - rpole(2,iipole)*zufield
               trq(3) = rpole(2,iipole)*yufield - rpole(3,iipole)*xufield
               call torque (iipole,trq,fix,fiy,fiz,dep)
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
               xv = xq * (xu+xup)
               yv = yq * (yu+yup)
               zv = zq * (zu+zup)
               vterm = xv + yv + zv + xu*xup + yu*yup + zu*zup&
               &+ xd*(xu+xup) + yd*(yu+yup) + zd*(zu+zup)
               vterm = term * vterm
               vir(1,1) = vir(1,1) + term*xv + vterm
               vir(2,1) = vir(2,1) + term*xv
               vir(3,1) = vir(3,1) + term*xv
               vir(1,2) = vir(1,2) + term*yv
               vir(2,2) = vir(2,2) + term*yv + vterm
               vir(3,2) = vir(3,2) + term*yv
               vir(1,3) = vir(1,3) + term*zv
               vir(2,3) = vir(2,3) + term*zv
               vir(3,3) = vir(3,3) + term*zv + vterm
            end if
            end if
         end if
      end if
   end if

   if (use_lambdadyn .and. dograd) then
!
!       get diagonal contribution to delambdae
!
      do i = 1, npoleloc
         iipole = poleglob(i)
         iglob = ipole(iipole)
         if (mut(iglob)) then
            if (elambda.gt.0) then
               do j = 1, 3
                  delambdae = delambdae-(1/(2d0*polarity(iipole)*elambda))*&
                  &uind(j,iipole)*uinp(j,iipole)*f
               end do
            end if
         end if
      end do
!
!       get contribution of the derivative of the permanent field to delambdae
!
      do i = 1, npoleloc
         iipole = poleglob(i)
         do j = 1, 3
            delambdae = delambdae-0.5d0*(uind(j,iipole)*deflambda(j,2,i)&
            &+ uinp(j,iipole)*deflambda(j,1,i))*f
         end do
      end do
   end if
!
!     get group polarization if necessary
!
   if (use_group) then
      if (dograd) then
         virpol = vir - virpol
         call switch_group_grad (virpol)
      else
         call switch_group_ene
      end if
   end if
   return
end
!
!> @brief Reciprocal space part of the particle mesh Ewald polarization
!> energy, with its gradient (deprec) and virial.
!>
!> The gradient and virial are computed only if dograd; the energy
!> alone needs no grid: it is the induced dipoles times the reciprocal
!> permanent field left by induce. The gradient includes the charge flux
!> term when use_chgflx is set, and with lambda dynamics the reciprocal
!> permanent field contribution is added to delambdae. The scalar sum
!> virial of the permanent multipoles alone is removed from the virial:
!> the one saved by emrecip1 (vmxx...), or, without multipole term
!> (use_mpole false), one recomputed here.
!>
!> Modifications for nonperiodic systems suggested by Tom Darden
!> during May 2007.
!>
!> Reference: C. Sagui, L. G. Pedersen and T. A. Darden, "Towards an
!> Accurate Representation of Electrostatics in Classical Force Fields:
!> Efficient Implementation of Multipolar Interactions in Biomolecular
!> Simulations", Journal of Chemical Physics, 120, 73-87 (2004).
!> @param[in] dograd compute the gradient (deprec) and the virial
!> @ingroup polarization
subroutine eprecip1 (dograd)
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
   use math
   use mpole
   use mutant
   use pme
   use polar
   use polpot
   use potent
   use virial
   use mpi
   implicit none
   logical, intent(in) :: dograd
   logical reusevm
   integer status(MPI_STATUS_SIZE),tag,ierr
   integer i,j,k,ii,iipole,iglob,iloc,ilocrec
   integer j1,j2,j3
   integer k1,k2,k3
   integer m1,m2,m3
   integer ntot,nff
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
   real*8 trq(3),fix(3),vtrq(3,3)
   real*8 fiy(3),fiz(3)
   real*8 cphim(4),cphid(4)
   real*8 cphip(4)
   real*8 a(3,3),fuindi(3)
   real*8 xi,yi,zi,frcx,frcy,frcz
   real*8, allocatable :: cmp(:,:),fmp(:,:)
   real*8, allocatable :: fuind(:,:)
   real*8, allocatable :: fuinp(:,:)
   real*8, allocatable :: fphid(:,:)
   real*8, allocatable :: fphip(:,:)
   real*8, allocatable :: qgrip(:,:,:,:)
   real*8, allocatable :: pot(:),potrec(:)
   real*8, allocatable :: decfx(:)
   real*8, allocatable :: decfy(:)
   real*8, allocatable :: decfz(:)
   integer nprocloc,commloc,rankloc
!
   if (deb_Path) write(iout,*), 'eprecip1 '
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
   aewald = apewald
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
!     energy only: induced dipoles times the permanent field
!
   if (.not.dograd) then
      do i = 1, 3
         a(1,i) = dble(nfft1) * recip(i,1)
         a(2,i) = dble(nfft2) * recip(i,2)
         a(3,i) = dble(nfft3) * recip(i,3)
      end do
      e = 0d0
      do i = 1, npolerecloc
         iipole = polerecglob(i)
         do j = 1, 3
            fuindi(j) = a(j,1)*uind(1,iipole) + a(j,2)*uind(2,iipole)&
            &+ a(j,3)*uind(3,iipole)
         end do
         do k = 1, 3
            e = e + fuindi(k)*fphirec(k+1,i)
         end do
      end do
      ep = ep + 0.5d0 * f * e
!
!     no zeroth grid point term for a nonperiodic system: the structure
!     factor of the induced dipoles vanishes at k = 0
!
      return
   end if
!
!     perform dynamic allocation of some global arrays
!
   allocate (fuind(3,npolerecloc))
   allocate (fuinp(3,npolerecloc))
   allocate (cmp(10,npolerecloc))
   allocate (fmp(10,npolerecloc))
   allocate (fphid(10,npolerecloc))
   allocate (fphip(10,npolerecloc))
   if (allocated(cphidprec)) deallocate (cphidprec)
   allocate (cphidprec(10,max(npolerecloc,1)))
   cphidprec = 0d0
   if (allocated(fphidprec)) deallocate(fphidprec)
   allocate (fphidprec(20,max(npolerecloc,1)))
   fphidprec = 0d0
!
!     zero out the temporary virial accumulation variables
!
   vxx = 0.0d0
   vxy = 0.0d0
   vxz = 0.0d0
   vyy = 0.0d0
   vyz = 0.0d0
   vzz = 0.0d0
!c
!c     get the fractional to Cartesian transformation matrix
!c
!      call frac_to_cart (ftc)
!
!     initialize variables required for the scalar summation
!
   ntot = nfft1 * nfft2 * nfft3
   pterm = (pi/aewald)**2
   volterm = pi * volbox
   nff = nfft1 * nfft2
   nf1 = (nfft1+1) / 2
   nf2 = (nfft2+1) / 2
   nf3 = (nfft3+1) / 2
!
!     remove scalar sum virial from prior multipole 3-D FFT, when it used
!     the same Ewald coefficient (otherwise it is computed below from the
!     permanent grid, as without multipole term)
!
   reusevm = use_mpole .and. (aeewald.eq.aewald)
   if (reusevm) then
      vxx = -vmxx
      vxy = -vmxy
      vxz = -vmxz
      vyy = -vmyy
      vyz = -vmyz
      vzz = -vmzz
   end if
!c
!c     compute the arrays of B-spline coefficients
!c
!      else
!         call bspline_fill
!         call table_fill
!c
!c     assign only the permanent multipoles to the PME grid
!c     and perform the 3-D FFT forward transformation
!c
   do i = 1, npolerecloc
      iipole = polerecglob(i)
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
   end do
!
!     without multipole term or with another Ewald coefficient, remove the
!     scalar sum virial of the permanent multipoles here: grid them,
!     transform and sum
!
   if (.not.reusevm) then
      qgridin_2d = 0d0
      do i = 1, npolerecloc
         iipole = polerecglob(i)
         iglob = ipole(iipole)
         call grid_mpole_site(iglob,i,fmp(1,i))
      end do
      call pme_ghost_sum(qgridin_2d)
      call fft2d_frontmpi(qgridin_2d,qgridout_2d,n1mpimax,n2mpimax,&
      &n3mpimax)
      do k3 = kstart2(rankloc+1),kend2(rankloc+1)
         do k2 = jstart2(rankloc+1),jend2(rankloc+1)
            do k1 = istart2(rankloc+1),iend2(rankloc+1)
               m1 = k1 - 1
               m2 = k2 - 1
               m3 = k3 - 1
               if (k1 .gt. nf1)  m1 = m1 - nfft1
               if (k2 .gt. nf2)  m2 = m2 - nfft2
               if (k3 .gt. nf3)  m3 = m3 - nfft3
               if ((m1.eq.0).and.(m2.eq.0).and.(m3.eq.0)) cycle
               r1 = dble(m1)
               r2 = dble(m2)
               r3 = dble(m3)
               h1 = recip(1,1)*r1 + recip(1,2)*r2 + recip(1,3)*r3
               h2 = recip(2,1)*r1 + recip(2,2)*r2 + recip(2,3)*r3
               h3 = recip(3,1)*r1 + recip(3,2)*r2 + recip(3,3)*r3
               hsq = h1*h1 + h2*h2 + h3*h3
               term = -pterm * hsq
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
                  vxx = vxx - h1*h1*vterm + eterm
                  vxy = vxy - h1*h2*vterm
                  vxz = vxz - h1*h3*vterm
                  vyy = vyy - h2*h2*vterm + eterm
                  vyz = vyz - h2*h3*vterm
                  vzz = vzz - h3*h3*vterm + eterm
               end if
            end do
         end do
      end do
   end if
!         call cmp_to_fmp (cmp,fmp)
!         call grid_mpole (fmp)
!         call fftfront
!c
!c     make the scalar summation over reciprocal lattice
!c
!         do i = 1, ntot-1
!            k3 = i/nff + 1
!            j = i - (k3-1)*nff
!            k2 = j/nfft1 + 1
!            k1 = j - (k2-1)*nfft1 + 1
!            m1 = k1 - 1
!            m2 = k2 - 1
!            m3 = k3 - 1
!            if (k1 .gt. nf1)  m1 = m1 - nfft1
!            if (k2 .gt. nf2)  m2 = m2 - nfft2
!            if (k3 .gt. nf3)  m3 = m3 - nfft3
!            r1 = dble(m1)
!            r2 = dble(m2)
!            r3 = dble(m3)
!            h1 = recip(1,1)*r1 + recip(1,2)*r2 + recip(1,3)*r3
!            h2 = recip(2,1)*r1 + recip(2,2)*r2 + recip(2,3)*r3
!            h3 = recip(3,1)*r1 + recip(3,2)*r2 + recip(3,3)*r3
!            hsq = h1*h1 + h2*h2 + h3*h3
!            term = -pterm * hsq
!            expterm = 0.0d0
!            if (term .gt. -50.0d0) then
!               denom = volterm*hsq*bsmod1(k1)*bsmod2(k2)*bsmod3(k3)
!               expterm = exp(term) / denom
!               if (.not. use_bounds) then
!                  expterm = expterm * (1.0d0-cos(pi*xbox*sqrt(hsq)))
!               else if (octahedron) then
!                  if (mod(m1+m2+m3,2) .ne. 0)  expterm = 0.0d0
!               end if
!               struc2 = qgrid(1,k1,k2,k3)**2 + qgrid(2,k1,k2,k3)**2
!               eterm = 0.5d0 * f * expterm * struc2
!               vterm = (2.0d0/hsq) * (1.0d0-term) * eterm
!               vxx = vxx - h1*h1*vterm + eterm
!               vxy = vxy - h1*h2*vterm
!               vxz = vxz - h1*h3*vterm
!               vyy = vyy - h2*h2*vterm + eterm
!               vyz = vyz - h2*h3*vterm
!               vzz = vzz - h3*h3*vterm + eterm
!            end if
!         end do
!c
!c     account for zeroth grid point for nonperiodic system
!c
!         qfac(1,1,1) = 0.0d0
!         if (.not. use_bounds) then
!            expterm = 0.5d0 * pi / xbox
!            struc2 = qgrid(1,1,1,1)**2 + qgrid(2,1,1,1)**2
!            e = f * expterm * struc2
!            qfac(1,1,1) = expterm
!         end if
!c
!c     complete the transformation of the PME grid
!c
!         do k = 1, nfft3
!            do j = 1, nfft2
!               do i = 1, nfft1
!                  term = qfac(i,j,k)
!                  qgrid(1,i,j,k) = term * qgrid(1,i,j,k)
!                  qgrid(2,i,j,k) = term * qgrid(2,i,j,k)
!               end do
!            end do
!         end do
!c
!c     perform 3-D FFT backward transform and get potential
!c
!         call fftback
!         call fphi_mpole (fphi)
!         do i = 1, npole
!            do j = 1, 20
!               fphi(j,i) = f * fphi(j,i)
!            end do
!         end do
!         call fphi_to_cphi (fphi,cphi)
!      end if
!
!     zero out the PME grid
!
   qgrid2in_2d = 0d0
!
!     convert Cartesian induced dipoles to fractional coordinates
!
   do i = 1, 3
      a(1,i) = dble(nfft1) * recip(i,1)
      a(2,i) = dble(nfft2) * recip(i,2)
      a(3,i) = dble(nfft3) * recip(i,3)
   end do
   do ii = 1, npolerecloc
      iipole = polerecglob(ii)
      iglob = ipole(iipole)
      do j = 1, 3
         fuind(j,ii) = a(j,1)*uind(1,iipole) + a(j,2)*uind(2,iipole)&
         &+ a(j,3)*uind(3,iipole)
         fuinp(j,ii) = a(j,1)*uinp(1,iipole) + a(j,2)*uinp(2,iipole)&
         &+ a(j,3)*uinp(3,iipole)
      end do
      call grid_uind_site(iglob,ii,fuind(1,ii),fuinp(1,ii),&
      &qgrid2in_2d)
   end do
!
!     MPI : add the contributions of the neighbouring processes
!
   call pme_ghost_sum(qgrid2in_2d)
!
   call fft2d_frontmpi(qgrid2in_2d,qgrid2out_2d,n1mpimax,n2mpimax,&
   &n3mpimax)
!
!     no zeroth grid point energy for a nonperiodic system: the
!     structure factor of the induced dipoles vanishes at k = 0
!
!
!     complete the transformation of the PME grid
!
   do k = 1, ksize2(rankloc+1)
      do j = 1, jsize2(rankloc+1)
         do i = 1, isize2(rankloc+1)
            term = qfac_2d(i,j,k)
            qgrid2out_2d(1,i,j,k) = term*qgrid2out_2d(1,i,j,k)
            qgrid2out_2d(2,i,j,k) = term*qgrid2out_2d(2,i,j,k)
         end do
      end do
   end do
!
!     perform 3-D FFT backward transform and get potential
!
   call fft2d_backmpi(qgrid2in_2d,qgrid2out_2d,n1mpimax,n2mpimax,&
   &n3mpimax)
!
!     MPI : get the planes of the neighbouring grids the stencils reach
!
   call pme_ghost_scatter(qgrid2in_2d)
   do ii = 1, npolerecloc
      iipole = polerecglob(ii)
      iglob = ipole(iipole)
      call fphi_uind_site(iglob,ii,fphid(1,ii),fphip(1,ii),&
      &fphidprec(1,ii))
      do j = 1, 10
         fphid(j,ii) = f * fphid(j,ii)
         fphip(j,ii) = f * fphip(j,ii)
      end do
      do j = 1, 20
         fphidprec(j,ii) = f * fphidprec(j,ii)
      end do
      do j = 1, 20
         fphirec(j,ii) = f * fphirec(j,ii)
      end do
   end do
!
!     increment the induced dipole energy and gradient
!
   e = 0.0d0
   do i = 1, npolerecloc
      f1 = 0.0d0
      f2 = 0.0d0
      f3 = 0.0d0
      do k = 1, 3
         j1 = deriv1(k+1)
         j2 = deriv2(k+1)
         j3 = deriv3(k+1)
         e = e + fuind(k,i)*fphirec(k+1,i)
         f1 = f1 + (fuind(k,i)+fuinp(k,i))*fphirec(j1,i)&
         &+ fuind(k,i)*fphip(j1,i)&
         &+ fuinp(k,i)*fphid(j1,i)
         f2 = f2 + (fuind(k,i)+fuinp(k,i))*fphirec(j2,i)&
         &+ fuind(k,i)*fphip(j2,i)&
         &+ fuinp(k,i)*fphid(j2,i)
         f3 = f3 + (fuind(k,i)+fuinp(k,i))*fphirec(j3,i)&
         &+ fuind(k,i)*fphip(j3,i)&
         &+ fuinp(k,i)*fphid(j3,i)
      end do
      do k = 1, 10
         f1 = f1 + fmp(k,i)*fphidprec(deriv1(k),i)
         f2 = f2 + fmp(k,i)*fphidprec(deriv2(k),i)
         f3 = f3 + fmp(k,i)*fphidprec(deriv3(k),i)
      end do
      f1 = 0.5d0 * dble(nfft1) * f1
      f2 = 0.5d0 * dble(nfft2) * f2
      f3 = 0.5d0 * dble(nfft3) * f3
      h1 = recip(1,1)*f1 + recip(1,2)*f2 + recip(1,3)*f3
      h2 = recip(2,1)*f1 + recip(2,2)*f2 + recip(2,3)*f3
      h3 = recip(3,1)*f1 + recip(3,2)*f2 + recip(3,3)*f3
      iipole = polerecglob(i)
      iglob = ipole(iipole)
      ii = locrec(iglob)
      deprec(1,ii) = deprec(1,ii) + h1
      deprec(2,ii) = deprec(2,ii) + h2
      deprec(3,ii) = deprec(3,ii) + h3
   end do
   e = 0.5d0 * e
   ep = ep + e
!
!     set the potential to be the induced dipole average
!
   do i = 1, npolerecloc
      do k = 1, 10
         fphidprec(k,i) = 0.5d0  * fphidprec(k,i)
      end do
      call fphi_to_cphi_site(fphidprec(1,i),cphidprec(1,i))
   end do
!
!     distribute torques into the induced dipole gradient
!
   do i = 1, npolerecloc
      iipole = polerecglob(i)
      trq(1) = cmp(4,i)*cphidprec(3,i) - cmp(3,i)*cphidprec(4,i)&
      &+ 2.0d0*(cmp(7,i)-cmp(6,i))*cphidprec(10,i)&
      &+ cmp(9,i)*cphidprec(8,i) +cmp(10,i)*cphidprec(6,i)&
      &- cmp(8,i)*cphidprec(9,i) -cmp(10,i)*cphidprec(7,i)
      trq(2) = cmp(2,i)*cphidprec(4,i) - cmp(4,i)*cphidprec(2,i)&
      &+ 2.0d0*(cmp(5,i)-cmp(7,i))*cphidprec(9,i)&
      &+ cmp(8,i)*cphidprec(10,i) +cmp(9,i)*cphidprec(7,i)&
      &- cmp(9,i)*cphidprec(5,i) -cmp(10,i)*cphidprec(8,i)
      trq(3) = cmp(3,i)*cphidprec(2,i) - cmp(2,i)*cphidprec(3,i)&
      &+ 2.0d0*(cmp(6,i)-cmp(5,i))*cphidprec(8,i)&
      &+ cmp(8,i)*cphidprec(5,i) +cmp(10,i)*cphidprec(9,i)&
      &- cmp(8,i)*cphidprec(6,i) -cmp(9,i)*cphidprec(10,i)
      call torque_rec (iipole,trq,fix,fiy,fiz,deprec,vtrq)
      vxx = vxx + vtrq(1,1)
      vxy = vxy + vtrq(1,2)
      vxz = vxz + vtrq(1,3)
      vyy = vyy + vtrq(2,2)
      vyz = vyz + vtrq(2,3)
      vzz = vzz + vtrq(3,3)
   end do
!
!     induced dipole contribution to the internal virial
!
   do i = 1, npolerecloc
      iipole = polerecglob(i)
      do j = 2, 4
         cphim(j) = 0.0d0
         cphid(j) = 0.0d0
         cphip(j) = 0.0d0
         do k = 2, 4
            cphim(j) = cphim(j) + ftc(j,k)*fphirec(k,i)
            cphid(j) = cphid(j) + ftc(j,k)*fphid(k,i)
            cphip(j) = cphip(j) + ftc(j,k)*fphip(k,i)
         end do
      end do
      vxx = vxx - cphidprec(2,i)*cmp(2,i)&
      &- 0.5d0*(cphim(2)*(uind(1,iipole)+uinp(1,iipole))&
      &+cphid(2)*uinp(1,iipole)+cphip(2)*uind(1,iipole))
      vxy = vxy - 0.5d0*(cphidprec(2,i)*cmp(3,i)+cphidprec(3,i)*&
      &cmp(2,i))&
      &- 0.25d0*(cphim(2)*(uind(2,iipole)+uinp(2,iipole))&
      &+cphim(3)*(uind(1,iipole)+uinp(1,iipole))&
      &+cphid(2)*uinp(2,iipole)+cphip(2)*uind(2,iipole)&
      &+cphid(3)*uinp(1,iipole)+cphip(3)*uind(1,iipole))
      vxz = vxz - 0.5d0*(cphidprec(2,i)*cmp(4,i)+cphidprec(4,i)*&
      &cmp(2,i))&
      &- 0.25d0*(cphim(2)*(uind(3,iipole)+uinp(3,iipole))&
      &+cphim(4)*(uind(1,iipole)+uinp(1,iipole))&
      &+cphid(2)*uinp(3,iipole)+cphip(2)*uind(3,iipole)&
      &+cphid(4)*uinp(1,iipole)+cphip(4)*uind(1,iipole))
      vyy = vyy - cphidprec(3,i)*cmp(3,i)&
      &- 0.5d0*(cphim(3)*(uind(2,iipole)+uinp(2,iipole))&
      &+cphid(3)*uinp(2,iipole)+cphip(3)*uind(2,iipole))
      vyz = vyz - 0.5d0*(cphidprec(3,i)*cmp(4,i)+cphidprec(4,i)*&
      &cmp(3,i))&
      &- 0.25d0*(cphim(3)*(uind(3,iipole)+uinp(3,iipole))&
      &+cphim(4)*(uind(2,iipole)+uinp(2,iipole))&
      &+cphid(3)*uinp(3,iipole)+cphip(3)*uind(3,iipole)&
      &+cphid(4)*uinp(2,iipole)+cphip(4)*uind(2,iipole))
      vzz = vzz - cphidprec(4,i)*cmp(4,i)&
      &- 0.5d0*(cphim(4)*(uind(3,iipole)+uinp(3,iipole))&
      &+cphid(4)*uinp(3,iipole)+cphip(4)*uind(3,iipole))
      vxx = vxx - 2.0d0*cmp(5,i)*cphidprec(5,i) - cmp(8,i)*&
      &cphidprec(8,i)&
      &- cmp(9,i)*cphidprec(9,i)
      vxy = vxy - (cmp(5,i)+cmp(6,i))*cphidprec(8,i)&
      &- 0.5d0*(cmp(8,i)*(cphidprec(6,i)+cphidprec(5,i))&
      &+cmp(9,i)*cphidprec(10,i)+cmp(10,i)*cphidprec(9,i))
      vxz = vxz - (cmp(5,i)+cmp(7,i))*cphidprec(9,i)&
      &- 0.5d0*(cmp(9,i)*(cphidprec(5,i)+cphidprec(7,i))&
      &+cmp(8,i)*cphidprec(10,i)+cmp(10,i)*cphidprec(8,i))
      vyy = vyy - 2.0d0*cmp(6,i)*cphidprec(6,i) - cmp(8,i)*&
      &cphidprec(8,i)&
      &- cmp(10,i)*cphidprec(10,i)
      vyz = vyz - (cmp(6,i)+cmp(7,i))*cphidprec(10,i)&
      &- 0.5d0*(cmp(10,i)*(cphidprec(6,i)+cphidprec(7,i))&
      &+cmp(8,i)*cphidprec(9,i)+cmp(9,i)*cphidprec(8,i))
      vzz = vzz - 2.0d0*cmp(7,i)*cphidprec(7,i) -&
      &cmp(9,i)*cphidprec(9,i)&
      &- cmp(10,i)*cphidprec(10,i)
   end do
!
!     perform deallocation of some local arrays
!
   deallocate (fuind)
   deallocate (fuinp)
   deallocate (fphid)
   deallocate (fphip)
!
!     perform dynamic allocation of some local arrays
!
   allocate (qgrip(2,isize2(rankloc+1),jsize2(rankloc+1),&
   &ksize2(rankloc+1)))
!
!     assign permanent and induced multipoles to the PME grid
!     and perform the 3-D FFT forward transformation
!
!
!    zero out the grid
!
   qgridin_2d = 0d0
!
   do i = 1, npolerecloc
      iipole = polerecglob(i)
      iglob = ipole(iipole)
      do j = 2, 4
         cmp(j,i) = cmp(j,i) + uinp(j-1,iipole)
      end do
      call cmp_to_fmp_site (cmp(1,i),fmp(1,i))
      call grid_mpole_site(iglob,i,fmp(1,i))
   end do
!
!     MPI : add the contributions of the neighbouring processes
!
   call pme_ghost_sum(qgridin_2d)
!
   call fft2d_frontmpi(qgridin_2d,qgridout_2d,n1mpimax,n2mpimax,&
   &n3mpimax)
   do k = 1, ksize2(rankloc+1)
      do j = 1, jsize2(rankloc+1)
         do i = 1, isize2(rankloc+1)
            qgrip(1,i,j,k) = qgridout_2d(1,i,j,k)
            qgrip(2,i,j,k) = qgridout_2d(2,i,j,k)
         end do
      end do
   end do
!
!     zero out the PME grid
!
   qgridin_2d = 0d0
   do i = 1, npolerecloc
      iipole = polerecglob(i)
      iglob = ipole(iipole)
      do j = 2, 4
         cmp(j,i) = cmp(j,i) + uind(j-1,iipole) - uinp(j-1,iipole)
      end do
      call cmp_to_fmp_site(cmp(1,i),fmp(1,i))
      call grid_mpole_site(iglob,i,fmp(1,i))
   end do
!
!     MPI : add the contributions of the neighbouring processes
!
   call pme_ghost_sum(qgridin_2d)
!
   call fft2d_frontmpi(qgridin_2d,qgridout_2d,n1mpimax,n2mpimax,&
   &n3mpimax)
!
!     make the scalar summation over reciprocal lattice
!
   if ((istart2(rankloc+1).eq.1).and.(jstart2(rankloc+1).eq.1).and.&
   &(kstart2(rankloc+1).eq.1)) then
      qfac_2d(1,1,1) = 0.0d0
   end if
   do k3 = kstart2(rankloc+1),kend2(rankloc+1)
      do k2 = jstart2(rankloc+1),jend2(rankloc+1)
         do k1 = istart2(rankloc+1),iend2(rankloc+1)
            m1 = k1 - 1
            m2 = k2 - 1
            m3 = k3 - 1
            if (k1 .gt. nf1)  m1 = m1 - nfft1
            if (k2 .gt. nf2)  m2 = m2 - nfft2
            if (k3 .gt. nf3)  m3 = m3 - nfft3
            if ((m1.eq.0).and.(m2.eq.0).and.(m3.eq.0)) goto 20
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
               &k2-jstart2(rankloc+1)+1,k3-kstart2(rankloc+1)+1)*&
               &qgrip(1,k1-istart2(rankloc+1)+1,&
               &k2-jstart2(rankloc+1)+1,&
               &k3-kstart2(rankloc+1)+1)&
               &+ qgridout_2d(2,k1-istart2(rankloc+1)+1,k2-&
               &jstart2(rankloc+1)+1,k3-kstart2(rankloc+1)+1)*&
               &qgrip(2,k1-istart2(rankloc+1)+1,&
               &k2-jstart2(rankloc+1)+1,&
               &k3-kstart2(rankloc+1)+1)
               eterm = 0.5d0 * f * expterm * struc2
               vterm = (2.0d0/hsq) * (1.0d0-term) * eterm
               vxx = vxx + h1*h1*vterm - eterm
               vxy = vxy + h1*h2*vterm
               vxz = vxz + h1*h3*vterm
               vyy = vyy + h2*h2*vterm - eterm
               vyz = vyz + h2*h3*vterm
               vzz = vzz + h3*h3*vterm - eterm
            end if
            qfac_2d(k1-istart2(rankloc+1)+1,k2-jstart2(rankloc+1)+1,k3-&
            &kstart2(rankloc+1)+1) = expterm
20          continue
         end do
      end do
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
      potrec = 0d0
      do i = 1, npolerecloc
         iipole = polerecglob(i)
         iglob = ipole(iipole)
         ilocrec = locrec(iglob)
         potrec(ilocrec) = cphidprec(1,i)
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
         dep(1,iloc) = dep(1,iloc) + frcx
         dep(2,iloc) = dep(2,iloc) + frcy
         dep(3,iloc) = dep(3,iloc) + frcz
         vxx = vxx + xi*frcx
         vxy = vxy + yi*frcx
         vxz = vxz + zi*frcx
         vyy = vyy + yi*frcy
         vyz = vyz + zi*frcy
         vzz = vzz + zi*frcz
      end do
!
!     perform deallocation of some local arrays
!
      deallocate (pot)
      deallocate (potrec)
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
!     get contribution of the reciprocal permanent electric field to delambdae
!
   if (use_lambdadyn) then
      do i = 1, npolerecloc
         iipole = polerecglob(i)
         iglob = ipole(iipole)
         if (mut(iglob).and.elambda.gt.0) then
            delambdae = delambdae + (rpole(1,iipole)*cphidprec(1,i)&
            &+           rpole(2,iipole)*cphidprec(2,i)&
            &+           rpole(3,iipole)*cphidprec(3,i)&
            &+           rpole(4,iipole)*cphidprec(4,i)&
            &+           rpole(5,iipole)*cphidprec(5,i)&
            &+           rpole(9,iipole)*cphidprec(6,i)&
            &+           rpole(13,iipole)*cphidprec(7,i)&
            &+           2d0*rpole(6,iipole)*cphidprec(8,i)&
            &+           2d0*rpole(7,iipole)*cphidprec(9,i)&
            &+           2d0*rpole(10,iipole)*cphidprec(10,i))/elambda
         end if
      end do
   end if
!
!     perform deallocation of some local arrays
!
   deallocate (qgrip)
!      deallocate (fuind)
!      deallocate (fuinp)
   deallocate (cmp)
   deallocate (fmp)
!      deallocate (fphid)
!      deallocate (fphip)
!      deallocate (fphidp)
   return
end
!
!> @brief Real space part of the Ewald sum of the polarization energy,
!> over the pairwise neighbor list.
!>
!> With use_polarshortreal, only the short range part is computed.
!> The pairs are damped with Thole (use_thole) or charge penetration
!> (use_chgpen) damping. The analysis partitions the energy without
!> Ewald screening among the atoms.
!> @param[in] dograd compute the gradient (dep), the virial and, with
!>                   charge flux, its gradient
!> @param[in] doanal count the interactions (nep), partition the energy
!>                   among the atoms (aep) and print the large
!>                   interactions (verbose) or all of them (debug)
!> @ingroup polarization
subroutine eprealc (dograd,doanal)
   use action
   use analyz
   use atmlst
   use atmtyp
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
   use inter
   use inform
   use iounit
   use math
   use molcul
   use mpole
   use mutant
   use neigh
   use polar
   use polgrp
   use polpot
   use potent
   use shunt
   use virial
   use mpi
   implicit none
   logical, intent(in) :: dograd,doanal
   integer i,j,k,nnelst
   integer izloc,iyloc,ixloc
   integer iglob,kglob,kbis
   integer ii,kkk
   integer it,kt
   integer iipole,kkpole
   integer ix,iy,iz
   real*8 e,efull
   real*8 diu,dku,qiu,qku
   real*8 rrs3,rrs5,rrs7
   integer kk,nk,maxk,ib
   integer, allocatable :: klst(:),kpair(:)
   real*8 xinv,yinv,zinv
   real*8 ra,expterm,aesq2,afac,bn0,bn1,bn2,bn3,bn4
   real*8, allocatable :: xpos(:),ypos(:),zpos(:),rpair(:)
   real*8, allocatable :: dmpek(:,:)
   real*8 f,pgamma
   real*8 pdi,ddi
   real*8 damp,expdamp
   real*8 temp3,temp5,temp7
   real*8 sc3,sc5,sc7
   real*8 psc3,psc5,psc7
   real*8 dsc3,dsc5,dsc7
   real*8 usc3,usc5
   real*8 psr3,psr5,psr7
   real*8 dsr3,dsr5,dsr7
   real*8 usr3,usr5
   real*8 rr3core,rr5core
   real*8 rr3i,rr5i
   real*8 rr7i,rr9i
   real*8 rr3k,rr5k
   real*8 rr7k,rr9k
   real*8 rr5ik,rr7ik
   real*8 prr3,prr3i,prr5i,prr7i
   real*8 prr3k,prr5k,prr7k
   real*8 xi,yi,zi
   real*8 xr,yr,zr
   real*8 r,r2,rr1,rr3
   real*8 rr5,rr7,rr9
   real*8 ci,dix,diy,diz
   real*8 qixx,qixy,qixz
   real*8 qiyy,qiyz,qizz
   real*8 uix,uiy,uiz
   real*8 uixp,uiyp,uizp
   real*8 ck,dkx,dky,dkz
   real*8 qkxx,qkxy,qkxz
   real*8 qkyy,qkyz,qkzz
   real*8 ukx,uky,ukz
   real*8 ukxp,ukyp,ukzp
   real*8 dir,uir,uirp
   real*8 dkr,ukr,ukrp
   real*8 qix,qiy,qiz,qir
   real*8 qkx,qky,qkz,qkr
   real*8 corei,corek
   real*8 vali,valk
   real*8 alphai,alphak
   real*8 tuir,tukr
   real*8 tixx,tiyy,tizz
   real*8 tixy,tixz,tiyz
   real*8 tkxx,tkyy,tkzz
   real*8 tkxy,tkxz,tkyz
   real*8 tix3,tiy3,tiz3
   real*8 tix5,tiy5,tiz5
   real*8 tkx3,tky3,tkz3
   real*8 tkx5,tky5,tkz5
   real*8 term1,term2,term3
   real*8 term4,term5
   real*8 term6,term7
   real*8 term1core
   real*8 term1i,term2i,term3i
   real*8 term4i,term5i,term6i
   real*8 term7i,term8i
   real*8 term1k,term2k,term3k
   real*8 term4k,term5k,term6k
   real*8 term7k,term8k
   real*8 poti,potk
   real*8 depx,depy,depz
   real*8 frcx,frcy,frcz
   real*8 xix,yix,zix
   real*8 xiy,yiy,ziy
   real*8 xiz,yiz,ziz
   real*8 vxx,vyy,vzz
   real*8 vxy,vxz,vyz
   real*8 rc3(3),rc5(3),rc7(3)
   real*8 prc3(3),prc5(3),prc7(3)
   real*8 drc3(3),drc5(3),drc7(3)
   real*8 urc3(3),urc5(3),tep(3)
   real*8 fix(3),fiy(3),fiz(3)
   real*8 dmp3,dmp5,dmp7
   real*8 scalek
   real*8 dmpi(9),dmpk(9)
   real*8 dmpik(9),dmpe(9)
   real*8 fip(3),fkp(3)
   logical shortrange
   logical header,huge
   real*8, allocatable, save :: pscale(:)
   real*8, allocatable, save :: dscale(:)
   real*8, allocatable, save :: uscale(:)
   real*8, allocatable, save :: wscale(:)
   real*8, allocatable :: ufld(:,:)
   real*8, allocatable :: dufld(:,:)
   real*8, allocatable :: pot(:)
   real*8, allocatable :: decfx(:)
   real*8, allocatable :: decfy(:)
   real*8, allocatable :: decfz(:)
   character*11 mode
1000 format(' Warning, system moved too much since last neighbor list'&
   &' update, try lowering nlupdate')
!
   if (deb_Path) write(iout,*), 'eprealc '
!
!     compute the short, or full real space part of the summation
!
   shortrange = use_polarshortreal
   if (shortrange) then
      mode        = 'SHORTEWALD'
   else
      mode        = 'EWALD'
   endif
   if (doanal) header = .true.
!
!
!     perform dynamic allocation of some local arrays
!
   allocate (ufld(3,nbloc))
   allocate (dufld(6,nbloc))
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
   allocate (dmpek(5,maxk))
!
!     set exclusion coefficients and arrays to store fields
!
   call scale_setup(pscale,n)
   call scale_setup(dscale,n)
   call scale_setup(uscale,n)
   call scale_setup(wscale,n)
   ufld = 0.0d0
   dufld = 0.0d0
   pot = 0d0

!
!     set conversion factor, cutoff and switching coefficients
!
   f = 0.5d0 * electric / dielec
   call switch (mode)
   xinv = 1.0d0 / xcell
   yinv = 1.0d0 / ycell
   zinv = 1.0d0 / zcell
   aesq2 = 2.0d0 * aewald * aewald
   afac = 0.0d0
   if (aewald .gt. 0.0d0)  afac = 1.0d0 / (sqrtpi*aewald)
!
!
!     compute the dipole polarization gradient components
!
   do ii = 1, npolelocnl
      iipole = poleglobnl(ii)
      iglob = ipole(iipole)
      i = loc(iglob)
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
      uix = uind(1,iipole)
      uiy = uind(2,iipole)
      uiz = uind(3,iipole)
      uixp = uinp(1,iipole)
      uiyp = uinp(2,iipole)
      uizp = uinp(3,iipole)
      if (use_thole) then
         pdi = pdamp(iipole)
         ddi = tholed(iipole)
      else if (use_chgpen) then
         corei = pcore(iipole)
         vali = pval(iipole)
         alphai = palpha(iipole)
      end if
!
!     set exclusion coefficients for connected atoms
!
      if (dpequal) then
         do j = 1, n12(iglob)
            pscale(i12(j,iglob)) = p2scale
            do k = 1, np11(iglob)
               if (i12(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i12(j,iglob)) = p2iscale
            end do
            dscale(i12(j,iglob)) = pscale(i12(j,iglob))
            wscale(i12(j,iglob)) = w2scale
         end do
         do j = 1, n13(iglob)
            pscale(i13(j,iglob)) = p3scale
            do k = 1, np11(iglob)
               if (i13(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i13(j,iglob)) = p3iscale
            end do
            dscale(i13(j,iglob)) = pscale(i13(j,iglob))
            wscale(i13(j,iglob)) = w3scale
         end do
         do j = 1, n14(iglob)
            pscale(i14(j,iglob)) = p4scale
            do k = 1, np11(iglob)
               if (i14(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i14(j,iglob)) = p4iscale
            end do
            dscale(i14(j,iglob)) = pscale(i14(j,iglob))
            wscale(i14(j,iglob)) = w4scale
         end do
         do j = 1, n15(iglob)
            pscale(i15(j,iglob)) = p5scale
            do k = 1, np11(iglob)
               if (i15(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i15(j,iglob)) = p5iscale
            end do
            dscale(i15(j,iglob)) = pscale(i15(j,iglob))
            wscale(i15(j,iglob)) = w5scale
         end do
         do j = 1, np11(iglob)
            uscale(ip11(j,iglob)) = u1scale
         end do
         do j = 1, np12(iglob)
            uscale(ip12(j,iglob)) = u2scale
         end do
         do j = 1, np13(iglob)
            uscale(ip13(j,iglob)) = u3scale
         end do
         do j = 1, np14(iglob)
            uscale(ip14(j,iglob)) = u4scale
         end do
      else
         do j = 1, n12(iglob)
            pscale(i12(j,iglob)) = p2scale
            do k = 1, np11(iglob)
               if (i12(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i12(j,iglob)) = p2iscale
            end do
            wscale(i12(j,iglob)) = w2scale
         end do
         do j = 1, n13(iglob)
            pscale(i13(j,iglob)) = p3scale
            do k = 1, np11(iglob)
               if (i13(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i13(j,iglob)) = p3iscale
            end do
            wscale(i13(j,iglob)) = w3scale
         end do
         do j = 1, n14(iglob)
            pscale(i14(j,iglob)) = p4scale
            do k = 1, np11(iglob)
               if (i14(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i14(j,iglob)) = p4iscale
            end do
            wscale(i14(j,iglob)) = w4scale
         end do
         do j = 1, n15(iglob)
            pscale(i15(j,iglob)) = p5scale
            do k = 1, np11(iglob)
               if (i15(j,iglob) .eq. ip11(k,iglob))&
               &pscale(i15(j,iglob)) = p5iscale
            end do
            wscale(i15(j,iglob)) = w5scale
         end do
         do j = 1, np11(iglob)
            dscale(ip11(j,iglob)) = d1scale
            uscale(ip11(j,iglob)) = u1scale
         end do
         do j = 1, np12(iglob)
            dscale(ip12(j,iglob)) = d2scale
            uscale(ip12(j,iglob)) = u2scale
         end do
         do j = 1, np13(iglob)
            dscale(ip13(j,iglob)) = d3scale
            uscale(ip13(j,iglob)) = u3scale
         end do
         do j = 1, np14(iglob)
            dscale(ip14(j,iglob)) = d4scale
            uscale(ip14(j,iglob)) = u4scale
         end do
      end if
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
         if (loc(ipole(klst(kkk))).eq.0) then
            write(iout,1000)
            cycle
         end if
         r2 = xpos(kkk)**2 + ypos(kkk)**2 + zpos(kkk)**2
         if (r2 .le. off2) then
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
         dmpek(1,kk) = f * bn0
         dmpek(2,kk) = f * bn1
         dmpek(3,kk) = f * bn2
         dmpek(4,kk) = f * bn3
         dmpek(5,kk) = f * bn4
      end do
!
!     evaluate the sites within the cutoff distance
!
      do kk = 1, nk
         kkk = kpair(kk)
         kkpole = klst(kkk)
         kglob = ipole(kkpole)
         kbis = loc(kglob)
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
         ukx = uind(1,kkpole)
         uky = uind(2,kkpole)
         ukz = uind(3,kkpole)
         ukxp = uinp(1,kkpole)
         ukyp = uinp(2,kkpole)
         ukzp = uinp(3,kkpole)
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
         uir = uix*xr + uiy*yr + uiz*zr
         uirp = uixp*xr + uiyp*yr + uizp*zr
         ukr = ukx*xr + uky*yr + ukz*zr
         ukrp = ukxp*xr + ukyp*yr + ukzp*zr
!
!     get reciprocal distance terms for this interaction
!
         rr1 = f / r
         rr3 = rr1 / r2
         rr5 = 3.0d0 * rr3 / r2
         rr7 = 5.0d0 * rr5 / r2
         rr9 = 7.0d0 * rr7 / r2
!
!     calculate real space Ewald error function damping
!
         do ib = 1, 5
            dmpe(2*ib-1) = dmpek(ib,kk)
         end do
!
!     the scale factors, charge flux potential and induced dipole
!     field are needed for the gradient only
!
         if (dograd) then
!
!     apply Thole polarization damping to scale factors
!
            sc3 = 1.0d0
            sc5 = 1.0d0
            sc7 = 1.0d0
            do j = 1, 3
               rc3(j) = 0.0d0
               rc5(j) = 0.0d0
               rc7(j) = 0.0d0
            end do
!
!     apply Thole polarization damping to scale factors
!
            if (use_thole) then
               damp = pdi * pdamp(kkpole)
               it = jpolar(iglob)
               kt = jpolar(kglob)
               if (use_tholed) then
                  pgamma = thdval(it,kt)
                  if (damp.ne.0.0d0 .and. pgamma.ne.0.0d0) then
                     damp = pgamma * (r/damp)**(1.5d0)
                     if (damp .lt. 50.0d0) then
                        expdamp = exp(-damp)
                        sc3 = 1.0d0 - expdamp
                        sc5 = 1.0d0 - expdamp*(1.0d0+0.5d0*damp)
                        sc7 = 1.0d0 - expdamp*(1.0d0+0.65d0*damp&
                        &+0.15d0*damp**2)
                        temp3 = 1.5d0 * damp * expdamp / r2
                        temp5 = 0.5d0 * (1.0d0+damp)
                        temp7 = 0.7d0 + 0.15d0*damp**2/temp5
                        rc3(1) = xr * temp3
                        rc3(2) = yr * temp3
                        rc3(3) = zr * temp3
                        rc5(1) = rc3(1) * temp5
                        rc5(2) = rc3(2) * temp5
                        rc5(3) = rc3(3) * temp5
                        rc7(1) = rc5(1) * temp7
                        rc7(2) = rc5(2) * temp7
                        rc7(3) = rc5(3) * temp7
                     end if
                  end if
               else
                  pgamma = thlval(it,kt)
                  if (damp.ne.0.0d0 .and. pgamma.ne.0.0d0) then
                     damp = pgamma * (r/damp)**3
                     if (damp .lt. 50.0d0) then
                        expdamp = exp(-damp)
                        sc3 = 1.0d0 - expdamp
                        sc5 = 1.0d0 - (1.0d0+damp)*expdamp
                        sc7 = 1.0d0 - (1.0d0+damp+0.6d0*damp**2)&
                        &*expdamp
                        temp3 = 3.0d0 * damp * expdamp / r2
                        temp5 = damp
                        temp7 = -0.2d0 + 0.6d0*damp
                        rc3(1) = xr * temp3
                        rc3(2) = yr * temp3
                        rc3(3) = zr * temp3
                        rc5(1) = rc3(1) * temp5
                        rc5(2) = rc3(2) * temp5
                        rc5(3) = rc3(3) * temp5
                        rc7(1) = rc5(1) * temp7
                        rc7(2) = rc5(2) * temp7
                        rc7(3) = rc5(3) * temp7
                     end if
                  end if
               end if
               psc3 = 1.0d0 - sc3*pscale(kglob)
               psc5 = 1.0d0 - sc5*pscale(kglob)
               psc7 = 1.0d0 - sc7*pscale(kglob)
               dsc3 = 1.0d0 - sc3*dscale(kglob)
               dsc5 = 1.0d0 - sc5*dscale(kglob)
               dsc7 = 1.0d0 - sc7*dscale(kglob)
               usc3 = 1.0d0 - sc3*uscale(kglob)
               usc5 = 1.0d0 - sc5*uscale(kglob)
               psr3 = dmpe(3) - psc3*rr3
               psr5 = dmpe(5) - psc5*rr5
               psr7 = dmpe(7) - psc7*rr7
               dsr3 = dmpe(3) - dsc3*rr3
               dsr5 = dmpe(5) - dsc5*rr5
               dsr7 = dmpe(7) - dsc7*rr7
               usr3 = dmpe(3) - usc3*rr3
               usr5 = dmpe(5) - usc5*rr5
               do j = 1, 3
                  prc3(j) = rc3(j) * pscale(kglob)
                  prc5(j) = rc5(j) * pscale(kglob)
                  prc7(j) = rc7(j) * pscale(kglob)
                  drc3(j) = rc3(j) * dscale(kglob)
                  drc5(j) = rc5(j) * dscale(kglob)
                  drc7(j) = rc7(j) * dscale(kglob)
                  urc3(j) = rc3(j) * uscale(kglob)
                  urc5(j) = rc5(j) * uscale(kglob)
               end do
!
!     apply charge penetration damping to scale factors
!
            else if (use_chgpen) then
               corek = pcore(kkpole)
               valk = pval(kkpole)
               alphak = palpha(kkpole)
               call damppole (r,9,alphai,alphak,dmpi,dmpk,dmpik)
               rr3core = dmpe(3) - (1.0d0-dscale(kglob))*rr3
               rr5core = dmpe(5) - (1.0d0-dscale(kglob))*rr5
               rr3i = dmpe(3) - (1.0d0-dscale(kglob)*dmpi(3))*rr3
               rr5i = dmpe(5) - (1.0d0-dscale(kglob)*dmpi(5))*rr5
               rr7i = dmpe(7) - (1.0d0-dscale(kglob)*dmpi(7))*rr7
               rr9i = dmpe(9) - (1.0d0-dscale(kglob)*dmpi(9))*rr9
               rr3k = dmpe(3) - (1.0d0-dscale(kglob)*dmpk(3))*rr3
               rr5k = dmpe(5) - (1.0d0-dscale(kglob)*dmpk(5))*rr5
               rr7k = dmpe(7) - (1.0d0-dscale(kglob)*dmpk(7))*rr7
               rr9k = dmpe(9) - (1.0d0-dscale(kglob)*dmpk(9))*rr9
               rr5ik = dmpe(5) - (1.0d0-wscale(kglob)*dmpik(5))*rr5
               rr7ik = dmpe(7) - (1.0d0-wscale(kglob)*dmpik(7))*rr7
            end if
!
!     store the potential at each site for use in charge flux
!
            if (use_chgflx) then
               if (use_thole) then
                  poti = -ukr*psr3 - ukrp*dsr3
                  potk = uir*psr3 + uirp*dsr3
               else if (use_chgpen) then
                  poti = -2.0d0 * ukr * rr3i
                  potk = 2.0d0 * uir * rr3k
               end if
               pot(i) = pot(i) + poti
               pot(kbis) = pot(kbis) + potk
            end if
!
!     get the induced dipole field used for dipole torques
!
            if (use_thole) then
               tix3 = psr3*ukx + dsr3*ukxp
               tiy3 = psr3*uky + dsr3*ukyp
               tiz3 = psr3*ukz + dsr3*ukzp
               tkx3 = psr3*uix + dsr3*uixp
               tky3 = psr3*uiy + dsr3*uiyp
               tkz3 = psr3*uiz + dsr3*uizp
               tuir = -psr5*ukr - dsr5*ukrp
               tukr = -psr5*uir - dsr5*uirp
            else if (use_chgpen) then
               tix3 = 2.0d0*rr3i*ukx
               tiy3 = 2.0d0*rr3i*uky
               tiz3 = 2.0d0*rr3i*ukz
               tkx3 = 2.0d0*rr3k*uix
               tky3 = 2.0d0*rr3k*uiy
               tkz3 = 2.0d0*rr3k*uiz
               tuir = -2.0d0*rr5i*ukr
               tukr = -2.0d0*rr5k*uir
            end if
            ufld(1,i) = ufld(1,i) + tix3 + xr*tuir
            ufld(2,i) = ufld(2,i) + tiy3 + yr*tuir
            ufld(3,i) = ufld(3,i) + tiz3 + zr*tuir
            ufld(1,kbis) = ufld(1,kbis) + tkx3 + xr*tukr
            ufld(2,kbis) = ufld(2,kbis) + tky3 + yr*tukr
            ufld(3,kbis) = ufld(3,kbis) + tkz3 + zr*tukr
         end if
!
!     get permanent field to get polarization energy
!
         if (use_thole) then
            call damptholed (iipole,kkpole,7,r,dmpik)
            scalek = pscale(kglob)
            dmp3 = dmpe(3) - (1.0d0-scalek*dmpik(3))*rr3
            dmp5 = dmpe(5) - (1.0d0-scalek*dmpik(5))*rr5
            dmp7 = dmpe(7) - (1.0d0-scalek*dmpik(7))*rr7
            fip(1) = -xr*(dmp3*ck-dmp5*dkr+dmp7*qkr)&
            &- dmp3*dkx + 2.0d0*dmp5*qkx
            fip(2) = -yr*(dmp3*ck-dmp5*dkr+dmp7*qkr)&
            &- dmp3*dky + 2.0d0*dmp5*qky
            fip(3) = -zr*(dmp3*ck-dmp5*dkr+dmp7*qkr)&
            &- dmp3*dkz + 2.0d0*dmp5*qkz
            fkp(1) = xr*(dmp3*ci+dmp5*dir+dmp7*qir)&
            &- dmp3*dix - 2.0d0*dmp5*qix
            fkp(2) = yr*(dmp3*ci+dmp5*dir+dmp7*qir)&
            &- dmp3*diy - 2.0d0*dmp5*qiy
            fkp(3) = zr*(dmp3*ci+dmp5*dir+dmp7*qir)&
            &- dmp3*diz - 2.0d0*dmp5*qiz
!
!     find the field components for charge penetration damping
!
         else if (use_chgpen) then
            corek = pcore(kkpole)
            valk = pval(kkpole)
            alphak = palpha(kkpole)
            call dampdir (r,alphai,alphak,dmpi,dmpk)
!
!     own variables: rr3i..rr7k keep the d scaled values of the gradient
!
            scalek = pscale(kglob)
            prr3i = dmpe(3) - (1.0d0-scalek*dmpi(3))*rr3
            prr5i = dmpe(5) - (1.0d0-scalek*dmpi(5))*rr5
            prr7i = dmpe(7) - (1.0d0-scalek*dmpi(7))*rr7
            prr3k = dmpe(3) - (1.0d0-scalek*dmpk(3))*rr3
            prr5k = dmpe(5) - (1.0d0-scalek*dmpk(5))*rr5
            prr7k = dmpe(7) - (1.0d0-scalek*dmpk(7))*rr7
            prr3 = dmpe(3) - (1.0d0-scalek)*rr3
            fip(1) = -xr*(prr3*corek + prr3k*valk&
            &- prr5k*dkr + prr7k*qkr)&
            &- prr3k*dkx + 2.0d0*prr5k*qkx
            fip(2) = -yr*(prr3*corek + prr3k*valk&
            &- prr5k*dkr + prr7k*qkr)&
            &- prr3k*dky + 2.0d0*prr5k*qky
            fip(3) = -zr*(prr3*corek + prr3k*valk&
            &- prr5k*dkr + prr7k*qkr)&
            &- prr3k*dkz + 2.0d0*prr5k*qkz
            fkp(1) = xr*(prr3*corei + prr3i*vali&
            &+ prr5i*dir + prr7i*qir)&
            &- prr3i*dix - 2.0d0*prr5i*qix
            fkp(2) = yr*(prr3*corei + prr3i*vali&
            &+ prr5i*dir + prr7i*qir)&
            &- prr3i*diy - 2.0d0*prr5i*qiy
            fkp(3) = zr*(prr3*corei + prr3i*vali&
            &+ prr5i*dir + prr7i*qir)&
            &- prr3i*diz - 2.0d0*prr5i*qiz
         end if

!
!     compute the energy contribution for this interaction
!
         e = 0d0
         do j = 1, 3
            e = e - uind(j,iipole)*fip(j) - uind(j,kkpole)*fkp(j)
         end do
         ep = ep + e
!
!     count the interactions, partition their energy without Ewald
!     screening among the atoms, and print a message if it is large
!
         if (doanal) then
            diu = dix*ukx + diy*uky + diz*ukz
            qiu = qix*ukx + qiy*uky + qiz*ukz
            dku = dkx*uix + dky*uiy + dkz*uiz
            qku = qkx*uix + qky*uiy + qkz*uiz
            rrs3 = scalek * f / (r*r2)
            rrs5 = 3.0d0 * rrs3 / r2
            rrs7 = 5.0d0 * rrs5 / r2
            if (use_thole) then
               efull = (ck*uir - ci*ukr + diu + dku)*dmpik(3)*rrs3&
               &+ (2.0d0*(qiu-qku) - uir*dkr - dir*ukr)*dmpik(5)*rrs5&
               &+ (uir*qkr - ukr*qir)*dmpik(7)*rrs7
            else
               efull = uir*(corek+valk*dmpk(3))*rrs3&
               &- ukr*(corei+vali*dmpi(3))*rrs3&
               &+ diu*dmpi(3)*rrs3 + dku*dmpk(3)*rrs3&
               &+ 2.0d0*(qiu*dmpi(5)-qku*dmpk(5))*rrs5&
               &- dkr*uir*dmpk(5)*rrs5 - dir*ukr*dmpi(5)*rrs5&
               &+ (qkr*uir*dmpk(7) - qir*ukr*dmpi(7))*rrs7
            end if
            if (efull .ne. 0.0d0) then
               nep = nep + 1
               aep(i) = aep(i) + 0.5d0*efull
               aep(kbis) = aep(kbis) + 0.5d0*efull
               if (molcule(iglob) .ne. molcule(kglob)) then
                  einter = einter + efull
               end if
            end if
            huge = (abs(efull) .gt. 10.0d0)
            if ((debug.and.efull.ne.0.0d0)&
            &.or. (verbose.and.huge)) then
               if (header) then
                  header = .false.
                  write (iout,20)
20                   format (/,' Individual Dipole Polarization',&
                  &' Interactions :',&
                  &//,' Type',14x,'Atom Names',&
                  &15x,'Distance',8x,'Energy',/)
               end if
               write (iout,30)  iglob,name(iglob),kglob,&
               &name(kglob),r,efull
30                format (' Polar',5x,2(i7,'-',a3),9x,&
               &f10.4,2x,f12.4)
            end if
         end if
         if (.not.dograd) cycle
!
!     get induced dipole field gradient used for quadrupole torques
!
         if (use_thole) then
            tix5 = 2.0d0 * (psr5*ukx+dsr5*ukxp)
            tiy5 = 2.0d0 * (psr5*uky+dsr5*ukyp)
            tiz5 = 2.0d0 * (psr5*ukz+dsr5*ukzp)
            tkx5 = 2.0d0 * (psr5*uix+dsr5*uixp)
            tky5 = 2.0d0 * (psr5*uiy+dsr5*uiyp)
            tkz5 = 2.0d0 * (psr5*uiz+dsr5*uizp)
            tuir = -psr7*ukr - dsr7*ukrp
            tukr = -psr7*uir - dsr7*uirp
         else if (use_chgpen) then
            tix5 = 4.0d0 * (rr5i*ukx)
            tiy5 = 4.0d0 * (rr5i*uky)
            tiz5 = 4.0d0 * (rr5i*ukz)
            tkx5 = 4.0d0 * (rr5k*uix)
            tky5 = 4.0d0 * (rr5k*uiy)
            tkz5 = 4.0d0 * (rr5k*uiz)
            tuir = -2.0d0*rr7i*ukr
            tukr = -2.0d0*rr7k*uir
         end if
         dufld(1,i) = dufld(1,i) + xr*tix5 + xr*xr*tuir
         dufld(2,i) = dufld(2,i) + xr*tiy5 + yr*tix5&
         &+ 2.0d0*xr*yr*tuir
         dufld(3,i) = dufld(3,i) + yr*tiy5 + yr*yr*tuir
         dufld(4,i) = dufld(4,i) + xr*tiz5 + zr*tix5&
         &+ 2.0d0*xr*zr*tuir
         dufld(5,i) = dufld(5,i) + yr*tiz5 + zr*tiy5&
         &+ 2.0d0*yr*zr*tuir
         dufld(6,i) = dufld(6,i) + zr*tiz5 + zr*zr*tuir
         dufld(1,kbis) = dufld(1,kbis) - xr*tkx5 - xr*xr*tukr
         dufld(2,kbis) = dufld(2,kbis) - xr*tky5 - yr*tkx5&
         &- 2.0d0*xr*yr*tukr
         dufld(3,kbis) = dufld(3,kbis) - yr*tky5 - yr*yr*tukr
         dufld(4,kbis) = dufld(4,kbis) - xr*tkz5 - zr*tkx5&
         &- 2.0d0*xr*zr*tukr
         dufld(5,kbis) = dufld(5,kbis) - yr*tkz5 - zr*tky5&
         &- 2.0d0*yr*zr*tukr
         dufld(6,kbis) = dufld(6,kbis) - zr*tkz5 - zr*zr*tukr
!
!     get the dEd/dR terms used for direct polarization force
!
         if (use_thole) then
            term1 = dmpe(5) - dsc3*rr5
            term2 = dmpe(7) - dsc5*rr7
            term3 = -dsr3 + term1*xr*xr - rr3*xr*drc3(1)
            term4 = rr3*drc3(1) - term1*xr - dsr5*xr
            term5 = term2*xr*xr - dsr5 - rr5*xr*drc5(1)
            term6 = (dmpe(9)-dsc7*rr9)*xr*xr - dmpe(7)&
            &- rr7*xr*drc7(1)
            term7 = rr5*drc5(1) - 2.0d0*dmpe(7)*xr&
            &+ (dsc5+1.5d0*dsc7)*rr7*xr
            tixx = ci*term3 + dix*term4 + dir*term5&
            &+ 2.0d0*dsr5*qixx + (qiy*yr+qiz*zr)*dsc7*rr7&
            &+ 2.0d0*qix*term7 + qir*term6
            tkxx = ck*term3 - dkx*term4 - dkr*term5&
            &+ 2.0d0*dsr5*qkxx + (qky*yr+qkz*zr)*dsc7*rr7&
            &+ 2.0d0*qkx*term7 + qkr*term6
            term3 = -dsr3 + term1*yr*yr - rr3*yr*drc3(2)
            term4 = rr3*drc3(2) - term1*yr - dsr5*yr
            term5 = term2*yr*yr - dsr5 - rr5*yr*drc5(2)
            term6 = (dmpe(9)-dsc7*rr9)*yr*yr - dmpe(7)&
            &- rr7*yr*drc7(2)
            term7 = rr5*drc5(2) - 2.0d0*dmpe(7)*yr&
            &+ (dsc5+1.5d0*dsc7)*rr7*yr
            tiyy = ci*term3 + diy*term4 + dir*term5&
            &+ 2.0d0*dsr5*qiyy + (qix*xr+qiz*zr)*dsc7*rr7&
            &+ 2.0d0*qiy*term7 + qir*term6
            tkyy = ck*term3 - dky*term4 - dkr*term5&
            &+ 2.0d0*dsr5*qkyy + (qkx*xr+qkz*zr)*dsc7*rr7&
            &+ 2.0d0*qky*term7 + qkr*term6
            term3 = -dsr3 + term1*zr*zr - rr3*zr*drc3(3)
            term4 = rr3*drc3(3) - term1*zr - dsr5*zr
            term5 = term2*zr*zr - dsr5 - rr5*zr*drc5(3)
            term6 = (dmpe(9)-dsc7*rr9)*zr*zr - dmpe(7)&
            &- rr7*zr*drc7(3)
            term7 = rr5*drc5(3) - 2.0d0*dmpe(7)*zr&
            &+ (dsc5+1.5d0*dsc7)*rr7*zr
            tizz = ci*term3 + diz*term4 + dir*term5&
            &+ 2.0d0*dsr5*qizz + (qix*xr+qiy*yr)*dsc7*rr7&
            &+ 2.0d0*qiz*term7 + qir*term6
            tkzz = ck*term3 - dkz*term4 - dkr*term5&
            &+ 2.0d0*dsr5*qkzz + (qkx*xr+qky*yr)*dsc7*rr7&
            &+ 2.0d0*qkz*term7 + qkr*term6
            term3 = term1*xr*yr - rr3*yr*drc3(1)
            term4 = rr3*drc3(1) - term1*xr
            term5 = term2*xr*yr - rr5*yr*drc5(1)
            term6 = (dmpe(9)-dsc7*rr9)*xr*yr - rr7*yr*drc7(1)
            term7 = rr5*drc5(1) - term2*xr
            tixy = ci*term3 - dsr5*dix*yr + diy*term4 + dir*term5&
            &+ 2.0d0*dsr5*qixy - 2.0d0*dsr7*yr*qix&
            &+ 2.0d0*qiy*term7 + qir*term6
            tkxy = ck*term3 + dsr5*dkx*yr - dky*term4 - dkr*term5&
            &+ 2.0d0*dsr5*qkxy - 2.0d0*dsr7*yr*qkx&
            &+ 2.0d0*qky*term7 + qkr*term6
            term3 = term1*xr*zr - rr3*zr*drc3(1)
            term5 = term2*xr*zr - rr5*zr*drc5(1)
            term6 = (dmpe(9)-dsc7*rr9)*xr*zr - rr7*zr*drc7(1)
            tixz = ci*term3 - dsr5*dix*zr + diz*term4 + dir*term5&
            &+ 2.0d0*dsr5*qixz - 2.0d0*dsr7*zr*qix&
            &+ 2.0d0*qiz*term7 + qir*term6
            tkxz = ck*term3 + dsr5*dkx*zr - dkz*term4 - dkr*term5&
            &+ 2.0d0*dsr5*qkxz - 2.0d0*dsr7*zr*qkx&
            &+ 2.0d0*qkz*term7 + qkr*term6
            term3 = term1*yr*zr - rr3*zr*drc3(2)
            term4 = rr3*drc3(2) - term1*yr
            term5 = term2*yr*zr - rr5*zr*drc5(2)
            term6 = (dmpe(9)-dsc7*rr9)*yr*zr - rr7*zr*drc7(2)
            term7 = rr5*drc5(2) - term2*yr
            tiyz = ci*term3 - dsr5*diy*zr + diz*term4 + dir*term5&
            &+ 2.0d0*dsr5*qiyz - 2.0d0*dsr7*zr*qiy&
            &+ 2.0d0*qiz*term7 + qir*term6
            tkyz = ck*term3 + dsr5*dky*zr - dkz*term4 - dkr*term5&
            &+ 2.0d0*dsr5*qkyz - 2.0d0*dsr7*zr*qky&
            &+ 2.0d0*qkz*term7 + qkr*term6
            depx = tixx*ukxp + tixy*ukyp + tixz*ukzp&
            &- tkxx*uixp - tkxy*uiyp - tkxz*uizp
            depy = tixy*ukxp + tiyy*ukyp + tiyz*ukzp&
            &- tkxy*uixp - tkyy*uiyp - tkyz*uizp
            depz = tixz*ukxp + tiyz*ukyp + tizz*ukzp&
            &- tkxz*uixp - tkyz*uiyp - tkzz*uizp
            frcx = depx
            frcy = depy
            frcz = depz
!
!     get the dEp/dR terms used for direct polarization force
!
            term1 = dmpe(5) - psc3*rr5
            term2 = dmpe(7) - psc5*rr7
            term3 = -psr3 + term1*xr*xr - rr3*xr*prc3(1)
            term4 = rr3*prc3(1) - term1*xr - psr5*xr
            term5 = term2*xr*xr - psr5 - rr5*xr*prc5(1)
            term6 = (dmpe(9)-psc7*rr9)*xr*xr - dmpe(7)&
            &- rr7*xr*prc7(1)
            term7 = rr5*prc5(1) - 2.0d0*dmpe(7)*xr&
            &+ (psc5+1.5d0*psc7)*rr7*xr
            tixx = ci*term3 + dix*term4 + dir*term5&
            &+ 2.0d0*psr5*qixx + (qiy*yr+qiz*zr)*psc7*rr7&
            &+ 2.0d0*qix*term7 + qir*term6
            tkxx = ck*term3 - dkx*term4 - dkr*term5&
            &+ 2.0d0*psr5*qkxx + (qky*yr+qkz*zr)*psc7*rr7&
            &+ 2.0d0*qkx*term7 + qkr*term6
            term3 = -psr3 + term1*yr*yr - rr3*yr*prc3(2)
            term4 = rr3*prc3(2) - term1*yr - psr5*yr
            term5 = term2*yr*yr - psr5 - rr5*yr*prc5(2)
            term6 = (dmpe(9)-psc7*rr9)*yr*yr - dmpe(7)&
            &- rr7*yr*prc7(2)
            term7 = rr5*prc5(2) - 2.0d0*dmpe(7)*yr&
            &+ (psc5+1.5d0*psc7)*rr7*yr
            tiyy = ci*term3 + diy*term4 + dir*term5&
            &+ 2.0d0*psr5*qiyy + (qix*xr+qiz*zr)*psc7*rr7&
            &+ 2.0d0*qiy*term7 + qir*term6
            tkyy = ck*term3 - dky*term4 - dkr*term5&
            &+ 2.0d0*psr5*qkyy + (qkx*xr+qkz*zr)*psc7*rr7&
            &+ 2.0d0*qky*term7 + qkr*term6
            term3 = -psr3 + term1*zr*zr - rr3*zr*prc3(3)
            term4 = rr3*prc3(3) - term1*zr - psr5*zr
            term5 = term2*zr*zr - psr5 - rr5*zr*prc5(3)
            term6 = (dmpe(9)-psc7*rr9)*zr*zr - dmpe(7)&
            &- rr7*zr*prc7(3)
            term7 = rr5*prc5(3) - 2.0d0*dmpe(7)*zr&
            &+ (psc5+1.5d0*psc7)*rr7*zr
            tizz = ci*term3 + diz*term4 + dir*term5&
            &+ 2.0d0*psr5*qizz + (qix*xr+qiy*yr)*psc7*rr7&
            &+ 2.0d0*qiz*term7 + qir*term6
            tkzz = ck*term3 - dkz*term4 - dkr*term5&
            &+ 2.0d0*psr5*qkzz + (qkx*xr+qky*yr)*psc7*rr7&
            &+ 2.0d0*qkz*term7 + qkr*term6
            term3 = term1*xr*yr - rr3*yr*prc3(1)
            term4 = rr3*prc3(1) - term1*xr
            term5 = term2*xr*yr - rr5*yr*prc5(1)
            term6 = (dmpe(9)-psc7*rr9)*xr*yr - rr7*yr*prc7(1)
            term7 = rr5*prc5(1) - term2*xr
            tixy = ci*term3 - psr5*dix*yr + diy*term4 + dir*term5&
            &+ 2.0d0*psr5*qixy - 2.0d0*psr7*yr*qix&
            &+ 2.0d0*qiy*term7 + qir*term6
            tkxy = ck*term3 + psr5*dkx*yr - dky*term4 - dkr*term5&
            &+ 2.0d0*psr5*qkxy - 2.0d0*psr7*yr*qkx&
            &+ 2.0d0*qky*term7 + qkr*term6
            term3 = term1*xr*zr - rr3*zr*prc3(1)
            term5 = term2*xr*zr - rr5*zr*prc5(1)
            term6 = (dmpe(9)-psc7*rr9)*xr*zr - rr7*zr*prc7(1)
            tixz = ci*term3 - psr5*dix*zr + diz*term4 + dir*term5&
            &+ 2.0d0*psr5*qixz - 2.0d0*psr7*zr*qix&
            &+ 2.0d0*qiz*term7 + qir*term6
            tkxz = ck*term3 + psr5*dkx*zr - dkz*term4 - dkr*term5&
            &+ 2.0d0*psr5*qkxz - 2.0d0*psr7*zr*qkx&
            &+ 2.0d0*qkz*term7 + qkr*term6
            term3 = term1*yr*zr - rr3*zr*prc3(2)
            term4 = rr3*prc3(2) - term1*yr
            term5 = term2*yr*zr - rr5*zr*prc5(2)
            term6 = (dmpe(9)-psc7*rr9)*yr*zr - rr7*zr*prc7(2)
            term7 = rr5*prc5(2) - term2*yr
            tiyz = ci*term3 - psr5*diy*zr + diz*term4 + dir*term5&
            &+ 2.0d0*psr5*qiyz - 2.0d0*psr7*zr*qiy&
            &+ 2.0d0*qiz*term7 + qir*term6
            tkyz = ck*term3 + psr5*dky*zr - dkz*term4 - dkr*term5&
            &+ 2.0d0*psr5*qkyz - 2.0d0*psr7*zr*qky&
            &+ 2.0d0*qkz*term7 + qkr*term6
            depx = tixx*ukx + tixy*uky + tixz*ukz&
            &- tkxx*uix - tkxy*uiy - tkxz*uiz
            depy = tixy*ukx + tiyy*uky + tiyz*ukz&
            &- tkxy*uix - tkyy*uiy - tkyz*uiz
            depz = tixz*ukx + tiyz*uky + tizz*ukz&
            &- tkxz*uix - tkyz*uiy - tkzz*uiz
            frcx = frcx + depx
            frcy = frcy + depy
            frcz = frcz + depz
!
!     get the field gradient for direct polarization force
!
         else if (use_chgpen) then
            term1i = rr3i - rr5i*xr*xr
            term1core = rr3core - rr5core*xr*xr
            term2i = 2.0d0*rr5i*xr
            term3i = rr7i*xr*xr - rr5i
            term4i = 2.0d0*rr5i
            term5i = 5.0d0*rr7i*xr
            term6i = rr9i*xr*xr
            term1k = rr3k - rr5k*xr*xr
            term2k = 2.0d0*rr5k*xr
            term3k = rr7k*xr*xr - rr5k
            term4k = 2.0d0*rr5k
            term5k = 5.0d0*rr7k*xr
            term6k = rr9k*xr*xr
            tixx = vali*term1i + corei*term1core&
            &+ dix*term2i - dir*term3i&
            &- qixx*term4i + qix*term5i - qir*term6i&
            &+ (qiy*yr+qiz*zr)*rr7i
            tkxx = valk*term1k + corek*term1core&
            &- dkx*term2k + dkr*term3k&
            &- qkxx*term4k + qkx*term5k - qkr*term6k&
            &+ (qky*yr+qkz*zr)*rr7k
            term1i = rr3i - rr5i*yr*yr
            term1core = rr3core - rr5core*yr*yr
            term2i = 2.0d0*rr5i*yr
            term3i = rr7i*yr*yr - rr5i
            term4i = 2.0d0*rr5i
            term5i = 5.0d0*rr7i*yr
            term6i = rr9i*yr*yr
            term1k = rr3k - rr5k*yr*yr
            term2k = 2.0d0*rr5k*yr
            term3k = rr7k*yr*yr - rr5k
            term4k = 2.0d0*rr5k
            term5k = 5.0d0*rr7k*yr
            term6k = rr9k*yr*yr
            tiyy = vali*term1i + corei*term1core&
            &+ diy*term2i - dir*term3i&
            &- qiyy*term4i + qiy*term5i - qir*term6i&
            &+ (qix*xr+qiz*zr)*rr7i
            tkyy = valk*term1k + corek*term1core&
            &- dky*term2k + dkr*term3k&
            &- qkyy*term4k + qky*term5k - qkr*term6k&
            &+ (qkx*xr+qkz*zr)*rr7k
            term1i = rr3i - rr5i*zr*zr
            term1core = rr3core - rr5core*zr*zr
            term2i = 2.0d0*rr5i*zr
            term3i = rr7i*zr*zr - rr5i
            term4i = 2.0d0*rr5i
            term5i = 5.0d0*rr7i*zr
            term6i = rr9i*zr*zr
            term1k = rr3k - rr5k*zr*zr
            term2k = 2.0d0*rr5k*zr
            term3k = rr7k*zr*zr - rr5k
            term4k = 2.0d0*rr5k
            term5k = 5.0d0*rr7k*zr
            term6k = rr9k*zr*zr
            tizz = vali*term1i + corei*term1core&
            &+ diz*term2i - dir*term3i&
            &- qizz*term4i + qiz*term5i - qir*term6i&
            &+ (qix*xr+qiy*yr)*rr7i
            tkzz = valk*term1k + corek*term1core&
            &- dkz*term2k + dkr*term3k&
            &- qkzz*term4k + qkz*term5k - qkr*term6k&
            &+ (qkx*xr+qky*yr)*rr7k
            term2i = rr5i*xr
            term1i = yr * term2i
            term1core = rr5core*xr*yr
            term3i = rr5i*yr
            term4i = yr * (rr7i*xr)
            term5i = 2.0d0*rr5i
            term6i = 2.0d0*rr7i*xr
            term7i = 2.0d0*rr7i*yr
            term8i = yr*rr9i*xr
            term2k = rr5k*xr
            term1k = yr * term2k
            term3k = rr5k*yr
            term4k = yr * (rr7k*xr)
            term5k = 2.0d0*rr5k
            term6k = 2.0d0*rr7k*xr
            term7k = 2.0d0*rr7k*yr
            term8k = yr*rr9k*xr
            tixy = -vali*term1i - corei*term1core&
            &+ diy*term2i + dix*term3i&
            &- dir*term4i - qixy*term5i + qiy*term6i&
            &+ qix*term7i - qir*term8i
            tkxy = -valk*term1k - corek*term1core&
            &- dky*term2k - dkx*term3k&
            &+ dkr*term4k - qkxy*term5k + qky*term6k&
            &+ qkx*term7k - qkr*term8k
            term2i = rr5i*xr
            term1i = zr * term2i
            term1core = rr5core*xr*zr
            term3i = rr5i*zr
            term4i = zr * (rr7i*xr)
            term5i = 2.0d0*rr5i
            term6i = 2.0d0*rr7i*xr
            term7i = 2.0d0*rr7i*zr
            term8i = zr*rr9i*xr
            term2k = rr5k*xr
            term1k = zr * term2k
            term3k = rr5k*zr
            term4k = zr * (rr7k*xr)
            term5k = 2.0d0*rr5k
            term6k = 2.0d0*rr7k*xr
            term7k = 2.0d0*rr7k*zr
            term8k = zr*rr9k*xr
            tixz = -vali*term1i - corei*term1core&
            &+ diz*term2i + dix*term3i&
            &- dir*term4i - qixz*term5i + qiz*term6i&
            &+ qix*term7i - qir*term8i
            tkxz = -valk*term1k - corek*term1core&
            &- dkz*term2k - dkx*term3k&
            &+ dkr*term4k - qkxz*term5k + qkz*term6k&
            &+ qkx*term7k - qkr*term8k
            term2i = rr5i*yr
            term1i = zr * term2i
            term1core = rr5core*yr*zr
            term3i = rr5i*zr
            term4i = zr * (rr7i*yr)
            term5i = 2.0d0*rr5i
            term6i = 2.0d0*rr7i*yr
            term7i = 2.0d0*rr7i*zr
            term8i = zr*rr9i*yr
            term2k = rr5k*yr
            term1k = zr * term2k
            term3k = rr5k*zr
            term4k = zr * (rr7k*yr)
            term5k = 2.0d0*rr5k
            term6k = 2.0d0*rr7k*yr
            term7k = 2.0d0*rr7k*zr
            term8k = zr*rr9k*yr
            tiyz = -vali*term1i - corei*term1core&
            &+ diz*term2i + diy*term3i&
            &- dir*term4i - qiyz*term5i + qiz*term6i&
            &+ qiy*term7i - qir*term8i
            tkyz = -valk*term1k - corek*term1core&
            &- dkz*term2k - dky*term3k&
            &+ dkr*term4k - qkyz*term5k + qkz*term6k&
            &+ qky*term7k - qkr*term8k
            depx = tixx*ukx + tixy*uky + tixz*ukz&
            &- tkxx*uix - tkxy*uiy - tkxz*uiz
            depy = tixy*ukx + tiyy*uky + tiyz*ukz&
            &- tkxy*uix - tkyy*uiy - tkyz*uiz
            depz = tixz*ukx + tiyz*uky + tizz*ukz&
            &- tkxz*uix - tkyz*uiy - tkzz*uiz
            frcx = -2.0d0 * depx
            frcy = -2.0d0 * depy
            frcz = -2.0d0 * depz
         end if
!
!     reset Thole values when alternate direct damping is used
!
         if (use_tholed) then
            sc3 = 1.0d0
            sc5 = 1.0d0
            sc7 = 1.0d0
            do j = 1, 3
               rc3(j) = 0.0d0
               rc5(j) = 0.0d0
               rc7(j) = 0.0d0
            end do
            damp = pdi * pdamp(kkpole)
            pgamma = thlval(it,kt)
            if (damp.ne.0.0d0 .and. pgamma.ne.0.0d0) then
               damp = pgamma * (r/damp)**3
               if (damp .lt. 50.0d0) then
                  expdamp = exp(-damp)
                  sc3 = 1.0d0 - expdamp
                  sc5 = 1.0d0 - expdamp*(1.0d0+damp)
                  sc7 = 1.0d0 - expdamp*(1.0d0+damp&
                  &+0.6d0*damp**2)
                  temp3 = 3.0d0 * damp * expdamp / r2
                  temp5 = damp
                  temp7 = -0.2d0 + 0.6d0*damp
                  rc3(1) = xr * temp3
                  rc3(2) = yr * temp3
                  rc3(3) = zr * temp3
                  rc5(1) = rc3(1) * temp5
                  rc5(2) = rc3(2) * temp5
                  rc5(3) = rc3(3) * temp5
                  rc7(1) = rc5(1) * temp7
                  rc7(2) = rc5(2) * temp7
                  rc7(3) = rc5(3) * temp7
               end if
            end if
            usc3 = 1.0d0 - sc3*uscale(kglob)
            usc5 = 1.0d0 - sc5*uscale(kglob)
            usr3 = dmpe(3) - usc3*rr3
            usr5 = dmpe(5) - usc5*rr5
            do j = 1, 3
               urc3(j) = rc3(j) * uscale(kglob)
               urc5(j) = rc5(j) * uscale(kglob)
            end do
         end if
!
!     get the dtau/dr terms used for mutual polarization force
!
         if (use_thole) then
            term1 = dmpe(5) - usc3*rr5
            term2 = dmpe(7) - usc5*rr7
            term3 = usr5 + term1
            term4 = rr3 * uscale(kglob)
            term5 = -xr*term3 + rc3(1)*term4
            term6 = -usr5 + xr*xr*term2 - rr5*xr*urc5(1)
            tixx = uix*term5 + uir*term6
            tkxx = ukx*term5 + ukr*term6
            term5 = -yr*term3 + rc3(2)*term4
            term6 = -usr5 + yr*yr*term2 - rr5*yr*urc5(2)
            tiyy = uiy*term5 + uir*term6
            tkyy = uky*term5 + ukr*term6
            term5 = -zr*term3 + rc3(3)*term4
            term6 = -usr5 + zr*zr*term2 - rr5*zr*urc5(3)
            tizz = uiz*term5 + uir*term6
            tkzz = ukz*term5 + ukr*term6
            term4 = -usr5 * yr
            term5 = -xr*term1 + rr3*urc3(1)
            term6 = xr*yr*term2 - rr5*yr*urc5(1)
            tixy = uix*term4 + uiy*term5 + uir*term6
            tkxy = ukx*term4 + uky*term5 + ukr*term6
            term4 = -usr5 * zr
            term6 = xr*zr*term2 - rr5*zr*urc5(1)
            tixz = uix*term4 + uiz*term5 + uir*term6
            tkxz = ukx*term4 + ukz*term5 + ukr*term6
            term5 = -yr*term1 + rr3*urc3(2)
            term6 = yr*zr*term2 - rr5*zr*urc5(2)
            tiyz = uiy*term4 + uiz*term5 + uir*term6
            tkyz = uky*term4 + ukz*term5 + ukr*term6
            depx = tixx*ukxp + tixy*ukyp + tixz*ukzp&
            &+ tkxx*uixp + tkxy*uiyp + tkxz*uizp
            depy = tixy*ukxp + tiyy*ukyp + tiyz*ukzp&
            &+ tkxy*uixp + tkyy*uiyp + tkyz*uizp
            depz = tixz*ukxp + tiyz*ukyp + tizz*ukzp&
            &+ tkxz*uixp + tkyz*uiyp + tkzz*uizp
            frcx = frcx + depx
            frcy = frcy + depy
            frcz = frcz + depz
!
!     get the dtau/dr terms used for mutual polarization force
!
         else if (use_chgpen) then
            term1 = 2.0d0 * rr5ik
            term2 = term1*xr
            term3 = rr5ik - rr7ik*xr*xr
            tixx = uix*term2 + uir*term3
            tkxx = ukx*term2 + ukr*term3
            term2 = term1*yr
            term3 = rr5ik - rr7ik*yr*yr
            tiyy = uiy*term2 + uir*term3
            tkyy = uky*term2 + ukr*term3
            term2 = term1*zr
            term3 = rr5ik - rr7ik*zr*zr
            tizz = uiz*term2 + uir*term3
            tkzz = ukz*term2 + ukr*term3
            term1 = rr5ik*yr
            term2 = rr5ik*xr
            term3 = yr * (rr7ik*xr)
            tixy = uix*term1 + uiy*term2 - uir*term3
            tkxy = ukx*term1 + uky*term2 - ukr*term3
            term1 = rr5ik * zr
            term3 = zr * (rr7ik*xr)
            tixz = uix*term1 + uiz*term2 - uir*term3
            tkxz = ukx*term1 + ukz*term2 - ukr*term3
            term2 = rr5ik*yr
            term3 = zr * (rr7ik*yr)
            tiyz = uiy*term1 + uiz*term2 - uir*term3
            tkyz = uky*term1 + ukz*term2 - ukr*term3
            depx = tixx*ukxp + tixy*ukyp + tixz*ukzp&
            &+ tkxx*uixp + tkxy*uiyp + tkxz*uizp
            depy = tixy*ukxp + tiyy*ukyp + tiyz*ukzp&
            &+ tkxy*uixp + tkyy*uiyp + tkyz*uizp
            depz = tixz*ukxp + tiyz*ukyp + tizz*ukzp&
            &+ tkxz*uixp + tkyz*uiyp + tkzz*uizp
            frcx = frcx - depx
            frcy = frcy - depy
            frcz = frcz - depz
         end if
!
!     increment force-based gradient on the interaction sites
!
         dep(1,i) = dep(1,i) - frcx
         dep(2,i) = dep(2,i) - frcy
         dep(3,i) = dep(3,i) - frcz
         dep(1,kbis) = dep(1,kbis) + frcx
         dep(2,kbis) = dep(2,kbis) + frcy
         dep(3,kbis) = dep(3,kbis) + frcz
!
!     increment the virial due to pairwise Cartesian forces
!
         vxx = xr * frcx
         vxy = 0.5d0 * (yr*frcx+xr*frcy)
         vxz = 0.5d0 * (zr*frcx+xr*frcz)
         vyy = yr * frcy
         vyz = 0.5d0 * (zr*frcy+yr*frcz)
         vzz = zr * frcz
         vir(1,1) = vir(1,1) + vxx
         vir(2,1) = vir(2,1) + vxy
         vir(3,1) = vir(3,1) + vxz
         vir(1,2) = vir(1,2) + vxy
         vir(2,2) = vir(2,2) + vyy
         vir(3,2) = vir(3,2) + vyz
         vir(1,3) = vir(1,3) + vxz
         vir(2,3) = vir(2,3) + vyz
         vir(3,3) = vir(3,3) + vzz
         if (shortrange) then
            virsave(1,1) = virsave(1,1) + vxx
            virsave(2,1) = virsave(2,1) + vxy
            virsave(3,1) = virsave(3,1) + vxz
            virsave(1,2) = virsave(1,2) + vxy
            virsave(2,2) = virsave(2,2) + vyy
            virsave(3,2) = virsave(3,2) + vyz
            virsave(1,3) = virsave(1,3) + vxz
            virsave(2,3) = virsave(2,3) + vyz
            virsave(3,3) = virsave(3,3) + vzz
         end if
      end do
!
!     reset exclusion coefficients for connected atoms
!
      if (dpequal) then
         do j = 1, n12(iglob)
            pscale(i12(j,iglob)) = 1.0d0
            dscale(i12(j,iglob)) = 1.0d0
            wscale(i12(j,iglob)) = 1.0d0
         end do
         do j = 1, n13(iglob)
            pscale(i13(j,iglob)) = 1.0d0
            dscale(i13(j,iglob)) = 1.0d0
            wscale(i13(j,iglob)) = 1.0d0
         end do
         do j = 1, n14(iglob)
            pscale(i14(j,iglob)) = 1.0d0
            dscale(i14(j,iglob)) = 1.0d0
            wscale(i14(j,iglob)) = 1.0d0
         end do
         do j = 1, n15(iglob)
            pscale(i15(j,iglob)) = 1.0d0
            dscale(i15(j,iglob)) = 1.0d0
            wscale(i15(j,iglob)) = 1.0d0
         end do
         do j = 1, np11(iglob)
            uscale(ip11(j,iglob)) = 1.0d0
         end do
         do j = 1, np12(iglob)
            uscale(ip12(j,iglob)) = 1.0d0
         end do
         do j = 1, np13(iglob)
            uscale(ip13(j,iglob)) = 1.0d0
         end do
         do j = 1, np14(iglob)
            uscale(ip14(j,iglob)) = 1.0d0
         end do
      else
         do j = 1, n12(iglob)
            pscale(i12(j,iglob)) = 1.0d0
            wscale(i12(j,iglob)) = 1.0d0
         end do
         do j = 1, n13(iglob)
            pscale(i13(j,iglob)) = 1.0d0
            wscale(i13(j,iglob)) = 1.0d0
         end do
         do j = 1, n14(iglob)
            pscale(i14(j,iglob)) = 1.0d0
            wscale(i14(j,iglob)) = 1.0d0
         end do
         do j = 1, n15(iglob)
            pscale(i15(j,iglob)) = 1.0d0
            wscale(i15(j,iglob)) = 1.0d0
         end do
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
      end if
   end do
!
!     torque is induced field and gradient cross permanent moments
!
   if (dograd) then
   do ii = 1, npolelocnl
      iipole = poleglobnl(ii)
      iglob = ipole(iipole)
      i = loc(iglob)
      if (i.le.0.or.i.gt.nbloc) cycle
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
      dix = rpole(2,iipole)
      diy = rpole(3,iipole)
      diz = rpole(4,iipole)
      qixx = rpole(5,iipole)
      qixy = rpole(6,iipole)
      qixz = rpole(7,iipole)
      qiyy = rpole(9,iipole)
      qiyz = rpole(10,iipole)
      qizz = rpole(13,iipole)
      tep(1) = diz*ufld(2,i) - diy*ufld(3,i)&
      &+ qixz*dufld(2,i) - qixy*dufld(4,i)&
      &+ 2.0d0*qiyz*(dufld(3,i)-dufld(6,i))&
      &+ (qizz-qiyy)*dufld(5,i)
      tep(2) = dix*ufld(3,i) - diz*ufld(1,i)&
      &- qiyz*dufld(2,i) + qixy*dufld(5,i)&
      &+ 2.0d0*qixz*(dufld(6,i)-dufld(1,i))&
      &+ (qixx-qizz)*dufld(4,i)
      tep(3) = diy*ufld(1,i) - dix*ufld(2,i)&
      &+ qiyz*dufld(4,i) - qixz*dufld(5,i)&
      &+ 2.0d0*qixy*(dufld(1,i)-dufld(3,i))&
      &+ (qiyy-qixx)*dufld(2,i)
      call torque (iipole,tep,fix,fiy,fiz,dep)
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
      if (shortrange) then
         virsave(1,1) = virsave(1,1) + vxx
         virsave(2,1) = virsave(2,1) + vxy
         virsave(3,1) = virsave(3,1) + vxz
         virsave(1,2) = virsave(1,2) + vxy
         virsave(2,2) = virsave(2,2) + vyy
         virsave(3,2) = virsave(3,2) + vyz
         virsave(1,3) = virsave(1,3) + vxz
         virsave(2,3) = virsave(2,3) + vyz
         virsave(3,3) = virsave(3,3) + vzz
      end if
   end do
!
!
!     modify the gradient and virial for charge flux
!
!
!
   end if
   if (use_chgflx .and. dograd) then
!     first communicate potential
      call commpotsum(pot,0)
      call commpot(pot,1)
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
         dep(1,i) = dep(1,i) + frcx
         dep(2,i) = dep(2,i) + frcy
         dep(3,i) = dep(3,i) + frcz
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
         if (shortrange) then
            virsave(1,1) = virsave(1,1) + vxx
            virsave(2,1) = virsave(2,1) + vxy
            virsave(3,1) = virsave(3,1) + vxz
            virsave(1,2) = virsave(1,2) + vxy
            virsave(2,2) = virsave(2,2) + vyy
            virsave(3,2) = virsave(3,2) + vyz
            virsave(1,3) = virsave(1,3) + vxz
            virsave(2,3) = virsave(2,3) + vyz
            virsave(3,3) = virsave(3,3) + vzz
         end if
      end do
   end if
!
!     perform deallocation of some local arrays
!
   deallocate (ufld)
   deallocate (dufld)
   deallocate (pot)
   deallocate (decfx)
   deallocate (decfy)
   deallocate (decfz)
   deallocate (klst,kpair)
   deallocate (xpos,ypos,zpos,rpair)
   deallocate (dmpek)
   return
end
!
!
!> @brief Prints the total dipole moment of the system (permanent plus
!> induced), in Debye.
!>
!> The dipole of each process (compute_dipole) is summed on rank 0,
!> which prints its three components.
!> @ingroup polarization
subroutine totaldipole
   use atmlst
   use atoms
   use boxes
   use charge
   use domdec
   use inform
   use iounit
   use mpole
   use polar
   use potent
   use units
   use mpi
   use spectra, only: compute_dipole
   implicit none
   integer ierr
   real*8 dip(3),dipind(3)
   real*8 dipx,dipy,dipz
1000 format(/'x dipolar moment : ',F14.5)
1010 format(/'y dipolar moment : ',F14.5)
1020 format(/'z dipolar moment : ',F14.5)
!
   if (deb_Path) write(iout,*), 'totaldipole '
!
!
   call compute_dipole(dip,dipind,.TRUE.)

   dipx = debye*(dip(1) + dipind(1))
   dipy = debye*(dip(2) + dipind(2))
   dipz = debye*(dip(3) + dipind(3))

   if (rank.eq.0) then
      call MPI_REDUCE(MPI_IN_PLACE,dipx,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,dipy,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,dipz,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
   else
      call MPI_REDUCE(dipx,dipx,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(dipy,dipy,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(dipz,dipz,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
   end if
   if (rank.eq.0) write(iout,1000) dipx
   if (rank.eq.0) write(iout,1010) dipy
   if (rank.eq.0) write(iout,1020) dipz
   return
end
