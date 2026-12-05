!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  qmmm_far  --  Ewald far field of periodic QM/MM             ##
!     ##                                                              ##
!     ##################################################################
!
!
!     With periodic boundary conditions, the QM region sees the near MM
!     charges and multipoles (minimum images around its centre) exactly,
!     scaled by their weight wnear in [0,1] (a switch at the near/far
!     boundary). All of them act on atomic multipoles of the QM region
!     (charge, dipole and traceless quadrupole theta = 1/2 (3rr - r^2) at
!     each QM atom) through
!
!        psi = Ewald potential of a unit charge - wnear * bare 1/r
!
!     The QM region is given as points: positions pos(3,npt) (A) and host
!     atoms hosts(npt), the QM atoms themselves and, at covalent
!     boundaries, link atoms hosted by their QM neighbour. The host carries
!     the point in the reciprocal space bookkeeping.
!
!     These routines give the two halves of that coupling, without the
!     electrostatic factor (charges in e, distances in A), as potentials and
!     their derivatives up to the third in the order of fphi (1, x, y, z, xx,
!     yy, zz, xy, xz, yz, xxx, yyy, zzz, xxy, xxz, xyy, yyz, xzz, yzz, xyz):
!
!     qmmm_far_potential: potential of the MM charges and multipoles at the
!       QM points
!     qmmm_far_mm_potential: potential of the QM multipoles at the MM atoms
!       (charged, multipolar or polarizable), whose gradient comes from it
!       as in an external potential, and whose field polarizes them
!     qmmm_far_dipole_potential: as qmmm_far_potential, for given MM
!       dipoles (the induced ones)
!
!     The reciprocal space uses the PME grid of the electrostatics, so that
!     both come from the same approximate energy; the real space uses the
!     Ewald cutoff, as the MM-MM interactions. The box must be orthorhombic.
!     A multipole is mult(10) = (q, mu, theta xx yy zz xy xz yz).
!
!
!> @file qmmm_far.f90
!> @brief Ewald far field of periodic QM/MM: potentials of the MM sites at the QM
!> points and of the QM multipoles at the MM atoms.
!
!> @brief Derivatives of erfc(a r)/r (bare 1/r when aew is zero) up to the fifth
!> order, by the Hermite recursion.
!>
!> With \f$F_n = (-1)^n B_n\f$, \f$B_{n+1} = -(1/r)\, dB_n/dr\f$, the recursion is
!> \f$R^n_{t+1,u,v} = x R^{n+1}_{t,u,v} + t R^{n+1}_{t-1,u,v}\f$.
!> @param[in] xr x component of R (Angstrom)
!> @param[in] yr y component of R (Angstrom)
!> @param[in] zr z component of R (Angstrom)
!> @param[in] aew Ewald coefficient (1/Angstrom), zero for the bare Coulomb
!> @param[out] h h(t,u,v): derivative \f$d^{t+u+v}/dx^t dy^u dz^v\f$ at R, for
!>             t+u+v at most 5
!> @ingroup qmmm
subroutine qmmm_hermite(xr,yr,zr,aew,h)
   use math
   implicit none
   real*8 xr,yr,zr,aew,h(0:5,0:5,0:5)
   real*8 rn(0:5,0:5,0:5,0:5),b(0:5),r,r2,g,a2,rr(3)
   integer n,l,t,u,v
!
   rr = [xr,yr,zr]
   r2 = xr*xr + yr*yr + zr*zr
   r = sqrt(r2)
   if (aew .gt. 0.0d0) then
      a2 = aew*aew
      g = exp(-a2*r2) / (aew*sqrtpi)
      b(0) = erfc(aew*r) / r
      do n = 1, 5
         b(n) = (dble(2*n-1)*b(n-1) + (2.0d0*a2)**n*g) / r2
      end do
   else
      b(0) = 1.0d0 / r
      do n = 1, 5
         b(n) = dble(2*n-1)*b(n-1) / r2
      end do
   end if
   rn = 0.0d0
   do n = 0, 5
      rn(0,0,0,n) = (-1)**n * b(n)
   end do
   do l = 1, 5
      do n = 0, 5-l
         do t = 0, l
            do u = 0, l-t
               v = l - t - u
               if (t .gt. 0) then
                  rn(t,u,v,n) = rr(1)*rn(t-1,u,v,n+1)
                  if (t .gt. 1) rn(t,u,v,n) = rn(t,u,v,n) + dble(t-1)*rn(t-2,u,v,n+1)
               else if (u .gt. 0) then
                  rn(t,u,v,n) = rr(2)*rn(t,u-1,v,n+1)
                  if (u .gt. 1) rn(t,u,v,n) = rn(t,u,v,n) + dble(u-1)*rn(t,u-2,v,n+1)
               else
                  rn(t,u,v,n) = rr(3)*rn(t,u,v-1,n+1)
                  if (v .gt. 1) rn(t,u,v,n) = rn(t,u,v,n) + dble(v-1)*rn(t,u,v-2,n+1)
               end if
            end do
         end do
      end do
   end do
   h = rn(:,:,:,0)
end subroutine qmmm_hermite
!
!> @brief Adds sgn times the potential of a multipole at the origin and its
!> derivatives up to the third, at R, to u.
!>
!> \f$\phi = q F - \mu \cdot \nabla F + \Theta : \nabla\nabla F / 3\f$ with
!> \f$F = \mathrm{erfc}(a r)/r\f$ (see qmmm_hermite).
!> @param[in] mult multipole (q, mu, theta xx yy zz xy xz yz), e and Angstrom
!> @param[in] xr x component of R (Angstrom)
!> @param[in] yr y component of R (Angstrom)
!> @param[in] zr z component of R (Angstrom)
!> @param[in] aew Ewald coefficient (1/Angstrom), zero for the bare Coulomb
!> @param[in] sgn factor of the contribution (e.g. -wnear)
!> @param[in,out] u potential and its 19 derivatives, in the order of fphi
!> @ingroup qmmm
subroutine qmmm_field(mult,xr,yr,zr,aew,sgn,u)
   implicit none
   real*8 mult(10),xr,yr,zr,aew,sgn,u(20)
   real*8 h(0:5,0:5,0:5),f
   integer l,t,w,v
   integer, parameter :: pw(3,20) = reshape([0,0,0, 1,0,0, 0,1,0, 0,0,1,&
   &2,0,0, 0,2,0, 0,0,2, 1,1,0, 1,0,1, 0,1,1, 3,0,0, 0,3,0, 0,0,3,&
   &2,1,0, 2,0,1, 1,2,0, 0,2,1, 1,0,2, 0,1,2, 1,1,1],[3,20])
!
   call qmmm_hermite(xr,yr,zr,aew,h)
   do l = 1, 20
      t = pw(1,l)
      w = pw(2,l)
      v = pw(3,l)
      f = mult(1)*h(t,w,v) - mult(2)*h(t+1,w,v) - mult(3)*h(t,w+1,v)&
      &- mult(4)*h(t,w,v+1)&
      &+ (mult(5)*h(t+2,w,v) + mult(6)*h(t,w+2,v) + mult(7)*h(t,w,v+2)&
      &+ 2.0d0*(mult(8)*h(t+1,w+1,v) + mult(9)*h(t+1,w,v+1)&
      &+ mult(10)*h(t,w+1,v+1))) / 3.0d0
      u(l) = u(l) + sgn*f
   end do
end subroutine qmmm_field
!
!> @brief MM charge and permanent multipole of an atom in the global frame (zero
!> for a QM atom), and whether it has any.
!>
!> The multipole is rotated to the global frame (rotmat, rotsite, rpole); since
!> rpole holds theta/3, the quadrupole is multiplied by 3.
!> @param[in] iglob global index of the atom
!> @param[out] mult multipole (q, mu, theta xx yy zz xy xz yz)
!> @param[out] has whether the multipole is nonzero
!> @ingroup qmmm
subroutine qmmm_site_mult(iglob,mult,has)
   use charge
   use mpole
   use potent
   use qmmm
   implicit none
   integer iglob,k
   real*8 mult(10),a(3,3)
   logical has
!
   mult = 0.0d0
   has = .false.
   if (isqm(iglob)) return
   if (use_charge) then
      k = chglist(iglob)
      if (k .gt. 0) mult(1) = pchg(k)
   end if
   if (use_mpole) then
      k = pollist(iglob)
      if (k .gt. 0) then
         call rotmat(k,iglob,a)
         call rotsite(k,a)
         mult(1) = mult(1) + rpole(1,k)
         mult(2:4) = rpole(2:4,k)
!
!     rpole holds theta/3
!
         mult(5:10) = 3.0d0 * rpole([5,9,13,6,7,10],k)
      end if
   end if
   has = any(mult .ne. 0.0d0)
end subroutine qmmm_site_mult
!
!> @brief Source multipole of an atom: its MM charge and permanent multipole, or
!> the dipole dip(:,iglob) when usedip.
!> @param[in] iglob global index of the atom
!> @param[in] usedip use the dipole dip instead of the permanent multipole
!> @param[in] dip dipoles (3,n) of all the atoms (e Angstrom)
!> @param[out] mult multipole (q, mu, theta xx yy zz xy xz yz), zero for a QM atom
!> @param[out] has whether the multipole is nonzero
!> @ingroup qmmm
subroutine qmmm_source(iglob,usedip,dip,mult,has)
   use qmmm
   implicit none
   integer iglob
   logical usedip,has
   real*8 dip(3,*),mult(10)
!
   if (.not. usedip) then
      call qmmm_site_mult(iglob,mult,has)
      return
   end if
   mult = 0.0d0
   has = .false.
   if (isqm(iglob)) return
   mult(2:4) = dip(:,iglob)
   has = any(mult .ne. 0.0d0)
end subroutine qmmm_source
!
!> @brief Whether an MM atom feels the QM region: it has a charge, a permanent
!> multipole or a polarizability.
!> @param[in] iglob global index of the atom
!> @param[out] has whether the atom feels the QM region (false for a QM atom)
!> @ingroup qmmm
subroutine qmmm_target(iglob,has)
   use mpole
   use polar
   use potent
   use qmmm
   implicit none
   integer iglob,k
   logical has
   real*8 mult(10)
!
   call qmmm_site_mult(iglob,mult,has)
   if (has .or. .not. use_polar .or. isqm(iglob)) return
   k = pollist(iglob)
   if (k .gt. 0) has = polarity(k) .ne. 0.0d0
end subroutine qmmm_target
!
!> @brief B-spline coefficients at an arbitrary position, stored for atom iglob
!> (bspline_fill_site at any point).
!>
!> Fills igrid(:,iglob) and thetai1, thetai2, thetai3 at slot.
!> @param[in] iglob global index of the atom that holds the point
!> @param[in] slot index of the reciprocal space site (in globrec)
!> @param[in] xyz position (Angstrom)
!> @ingroup qmmm
subroutine qmmm_bspline_fill(iglob,slot,xyz)
   use boxes
   use pme
   implicit none
   integer iglob,slot,ifr,k
   real*8 xyz(3),w,fr
   real*8, parameter :: eps = 1.0d-8
!
   do k = 1, 3
      w = xyz(1)*recip(1,k) + xyz(2)*recip(2,k) + xyz(3)*recip(3,k)
      if (k .eq. 1) fr = dble(nfft1) * (w-anint(w)+0.5d0)
      if (k .eq. 2) fr = dble(nfft2) * (w-anint(w)+0.5d0)
      if (k .eq. 3) fr = dble(nfft3) * (w-anint(w)+0.5d0)
      ifr = int(fr-eps)
      w = fr - dble(ifr)
      igrid(k,iglob) = ifr - bsorder
      if (k .eq. 1) call bsplgen (w,thetai1(1,1,slot))
      if (k .eq. 2) call bsplgen (w,thetai2(1,1,slot))
      if (k .eq. 3) call bsplgen (w,thetai3(1,1,slot))
   end do
end subroutine qmmm_bspline_fill
!
!> @brief Spreads a multipole at a position, held by atom iglob, on the PME grid
!> qgridin_2d.
!>
!> The multipole is converted to the cartesian multipole of Tinker, with the
!> quadrupole theta/3 and the off-diagonal terms doubled, then to fractional
!> coordinates.
!> @param[in] iglob global index of the atom that holds the point
!> @param[in] slot index of the reciprocal space site (in globrec)
!> @param[in] xyz position (Angstrom)
!> @param[in] mult multipole (q, mu, theta xx yy zz xy xz yz)
!> @ingroup qmmm
subroutine qmmm_spread(iglob,slot,xyz,mult)
   implicit none
   integer iglob,slot
   real*8 xyz(3),mult(10),cmp(10),fmp(10)
!
   cmp(1:4) = mult(1:4)
   cmp(5:7) = mult(5:7) / 3.0d0
   cmp(8:10) = 2.0d0 * mult(8:10) / 3.0d0
   call cmp_to_fmp_site(cmp,fmp)
   call qmmm_bspline_fill(iglob,slot,xyz)
   call grid_mpole_site(iglob,slot,fmp)
end subroutine qmmm_spread
!
!> @brief Adds the potential of the PME grid and its derivatives at a position,
!> held by atom iglob, to u, in cartesian coordinates.
!>
!> The conversion from fractional derivatives uses only the diagonal of recip
!> (orthorhombic box). Uses fphirec(:,slot) as work space.
!> @param[in] iglob global index of the atom that holds the point
!> @param[in] slot index of the reciprocal space site (in globrec)
!> @param[in] xyz position (Angstrom)
!> @param[in,out] u potential and its 19 derivatives, in the order of fphi
!> @ingroup qmmm
subroutine qmmm_interpolate(iglob,slot,xyz,u)
   use boxes
   use pme
   implicit none
   integer iglob,slot,l
   real*8 xyz(3),u(20),s(3)
   integer, parameter :: pw(3,20) = reshape([0,0,0, 1,0,0, 0,1,0, 0,0,1,&
   &2,0,0, 0,2,0, 0,0,2, 1,1,0, 1,0,1, 0,1,1, 3,0,0, 0,3,0, 0,0,3,&
   &2,1,0, 2,0,1, 1,2,0, 0,2,1, 1,0,2, 0,1,2, 1,1,1],[3,20])
!
   s(1) = dble(nfft1) * recip(1,1)
   s(2) = dble(nfft2) * recip(2,2)
   s(3) = dble(nfft3) * recip(3,3)
   call qmmm_bspline_fill(iglob,slot,xyz)
   call fphi_mpole_site(iglob,slot)
   do l = 1, 20
      u(l) = u(l) + s(1)**pw(1,l) * s(2)**pw(2,l) * s(3)**pw(3,l)&
      &* fphirec(l,slot)
   end do
end subroutine qmmm_interpolate
!
!> @brief Reciprocal space solve on the grid qgridin_2d filled by the sites of
!> this process.
!>
!> Sums the grid over the processes, forward FFT, Ewald convolution, backward
!> FFT and copy to the neighbouring processes, as in ecrecip1 but without energy
!> and virial. Collective over the reciprocal space processes.
!> @ingroup qmmm
subroutine qmmm_recip_solve
   use boxes
   use domdec
   use ewald
   use fft
   use math
   use pme
   use potent
   use mpi
   implicit none
   integer i,k1,k2,k3,m1,m2,m3,nf1,nf2,nf3
   integer status(MPI_STATUS_SIZE),tag,ierr
   integer nprocloc,rankloc,commloc,proc
   integer i0,j0,l0
   real*8 term,expterm,denom,hsq,h1,h2,h3,pterm,volterm
   integer, allocatable :: req(:),reqbcast(:)
   real*8, allocatable :: qgridmpi(:,:,:,:,:)
!
   if (use_pmecore) then
      nprocloc = nrec
      commloc  = comm_rec
      rankloc = rank_bis
   else
      nprocloc = nproc
      commloc  = COMM_TINKER
      rankloc = rank
   end if
   allocate (qgridmpi(2,n1mpimax,n2mpimax,n3mpimax,nrec_recep))
   allocate (req(nprocloc*nprocloc))
   allocate (reqbcast(nprocloc*nprocloc))
   do i = 1, nrec_recep
      tag = nprocloc*rankloc + prec_recep(i) + 1
      call MPI_IRECV(qgridmpi(1,1,1,1,i),2*n1mpimax*n2mpimax*&
      &n3mpimax,MPI_REAL8,prec_recep(i),tag,commloc,req(tag),ierr)
   end do
   do i = 1, nrec_send
      proc = prec_send(i)
      tag = nprocloc*prec_send(i) + rankloc + 1
      call MPI_ISEND(qgridin_2d(1,1,1,1,i+1),&
      &2*n1mpimax*n2mpimax*n3mpimax,MPI_REAL8,proc,tag,&
      &commloc,req(tag),ierr)
   end do
   do i = 1, nrec_recep
      tag = nprocloc*rankloc + prec_recep(i) + 1
      call MPI_WAIT(req(tag),status,ierr)
   end do
   do i = 1, nrec_send
      tag = nprocloc*prec_send(i) + rankloc + 1
      call MPI_WAIT(req(tag),status,ierr)
   end do
   do i = 1, nrec_recep
      qgridin_2d(:,:,:,:,1) = qgridin_2d(:,:,:,:,1) + qgridmpi(:,:,:,:,i)
   end do
   call fft2d_frontmpi(qgridin_2d,qgridout_2d,n1mpimax,n2mpimax,n3mpimax)
   pterm = (pi/aewald)**2
   volterm = pi * volbox
   nf1 = (nfft1+1) / 2
   nf2 = (nfft2+1) / 2
   nf3 = (nfft3+1) / 2
   do k3 = kstart2(rankloc+1),kend2(rankloc+1)
      do k2 = jstart2(rankloc+1),jend2(rankloc+1)
         do k1 = istart2(rankloc+1),iend2(rankloc+1)
            i0 = k1-istart2(rankloc+1)+1
            j0 = k2-jstart2(rankloc+1)+1
            l0 = k3-kstart2(rankloc+1)+1
            m1 = k1 - 1
            m2 = k2 - 1
            m3 = k3 - 1
            if (k1 .gt. nf1)  m1 = m1 - nfft1
            if (k2 .gt. nf2)  m2 = m2 - nfft2
            if (k3 .gt. nf3)  m3 = m3 - nfft3
            expterm = 0.0d0
            if ((m1.ne.0).or.(m2.ne.0).or.(m3.ne.0)) then
               h1 = recip(1,1)*m1 + recip(1,2)*m2 + recip(1,3)*m3
               h2 = recip(2,1)*m1 + recip(2,2)*m2 + recip(2,3)*m3
               h3 = recip(3,1)*m1 + recip(3,2)*m2 + recip(3,3)*m3
               hsq = h1*h1 + h2*h2 + h3*h3
               term = -pterm * hsq
               if (term .gt. -50.0d0) then
                  denom = volterm*hsq*bsmod1(k1)*bsmod2(k2)*bsmod3(k3)
                  expterm = exp(term) / denom
               end if
            end if
            qgridout_2d(:,i0,j0,l0) = expterm * qgridout_2d(:,i0,j0,l0)
         end do
      end do
   end do
   call fft2d_backmpi(qgridin_2d,qgridout_2d,n1mpimax,n2mpimax,n3mpimax)
   do i = 1, nrec_send
      tag = nprocloc*rankloc + prec_send(i) + 1
      call MPI_IRECV(qgridin_2d(1,1,1,1,i+1),&
      &2*n1mpimax*n2mpimax*n3mpimax,MPI_REAL8,&
      &prec_send(i),tag,commloc,reqbcast(tag),ierr)
   end do
   do i = 1, nrec_recep
      tag = nprocloc*prec_recep(i) + rankloc + 1
      call MPI_ISEND(qgridin_2d,2*n1mpimax*n2mpimax*n3mpimax,&
      &MPI_REAL8,prec_recep(i),tag,commloc,reqbcast(tag),ierr)
   end do
   do i = 1, nrec_send
      tag = nprocloc*rankloc + prec_send(i) + 1
      call MPI_WAIT(reqbcast(tag),status,ierr)
   end do
   do i = 1, nrec_recep
      tag = nprocloc*prec_recep(i) + rankloc + 1
      call MPI_WAIT(reqbcast(tag),status,ierr)
   end do
   deallocate (qgridmpi,req,reqbcast)
end subroutine qmmm_recip_solve
!
!> @brief Whether this process does reciprocal space work, and its rank there.
!> @param[out] isrec whether the process does reciprocal space work
!> @param[out] rankloc rank among the reciprocal processes (rank_bis with
!>             use_pmecore, rank otherwise)
!> @ingroup qmmm
subroutine qmmm_recrank(isrec,rankloc)
   use domdec
   use potent
   implicit none
   logical isrec
   integer rankloc
   if (use_pmecore) then
      isrec = rank .gt. ndir-1
      rankloc = rank_bis
   else
      isrec = .true.
      rankloc = rank
   end if
end subroutine qmmm_recrank
!
!> @brief Minimum image of an MM atom around the QM centre, and whether it is a
!> near site (positive weight).
!> @param[in] iglob global index of the atom
!> @param[in] center centre of the QM region (Angstrom)
!> @param[in] wnear weights of the near sites (n)
!> @param[out] xn x of the minimum image (Angstrom)
!> @param[out] yn y of the minimum image (Angstrom)
!> @param[out] zn z of the minimum image (Angstrom)
!> @param[out] near whether wnear(iglob) is positive
!> @ingroup qmmm
subroutine qmmm_near(iglob,center,wnear,xn,yn,zn,near)
   use atoms
   implicit none
   integer iglob
   real*8 center(3),wnear(*),xn,yn,zn
   logical near
   xn = x(iglob) - center(1)
   yn = y(iglob) - center(2)
   zn = z(iglob) - center(3)
   call image(xn,yn,zn)
   near = wnear(iglob) .gt. 0.0d0
   xn = xn + center(1)
   yn = yn + center(2)
   zn = zn + center(3)
end subroutine qmmm_near

!> @brief Potential of the MM charges and permanent multipoles and its
!> derivatives up to the third at the QM points.
!>
!> Ewald potential minus the weighted bare Coulomb of the near sites, without
!> the electrostatic factor (see qmmm_far_potential_src). Collective.
!> @param[in] npt number of QM points
!> @param[in] hosts host atom of each point
!> @param[in] pos positions (3,npt) of the points (Angstrom)
!> @param[in] center centre of the QM region (Angstrom)
!> @param[in] wnear weights of the near sites (n)
!> @param[out] u potential and derivatives (20,npt) in the order of fphi,
!>           the same on every process
!> @ingroup qmmm
subroutine qmmm_far_potential(npt,hosts,pos,center,wnear,u)
   implicit none
   integer npt,hosts(npt)
   real*8 pos(3,npt),center(3),wnear(*),u(20,npt),dip(3,1)
   call qmmm_far_potential_src(npt,hosts,pos,center,wnear,.false.,dip,u)
end subroutine qmmm_far_potential
!
!> @brief As qmmm_far_potential, for given MM dipoles (e.g. the induced ones) as
!> sources.
!>
!> Collective.
!> @param[in] npt number of QM points
!> @param[in] hosts host atom of each point
!> @param[in] pos positions (3,npt) of the points (Angstrom)
!> @param[in] center centre of the QM region (Angstrom)
!> @param[in] wnear weights of the near sites (n)
!> @param[in] dip dipoles (3,n) of the MM atoms (e Angstrom)
!> @param[out] u potential and derivatives (20,npt) in the order of fphi,
!>           the same on every process
!> @ingroup qmmm
subroutine qmmm_far_dipole_potential(npt,hosts,pos,center,wnear,dip,u)
   implicit none
   integer npt,hosts(npt)
   real*8 pos(3,npt),center(3),wnear(*),dip(3,*),u(20,npt)
   call qmmm_far_potential_src(npt,hosts,pos,center,wnear,.true.,dip,u)
end subroutine qmmm_far_dipole_potential
!
!> @brief Potential and its derivatives at the QM points of the MM charges and
!> permanent multipoles, or of the dipoles dip (usedip).
!>
!> Real space: the local MM sites within the Ewald cutoff, minus the weighted
!> bare Coulomb of the near sites (minimum images around center). Reciprocal
!> space: potential grid of the MM sites, interpolated at the QM points whose
!> host is a reciprocal atom of this process. The result is summed over the
!> processes (collective over COMM_TINKER).
!> @param[in] npt number of QM points
!> @param[in] hosts host atom of each point
!> @param[in] pos positions (3,npt) of the points (Angstrom)
!> @param[in] center centre of the QM region (Angstrom)
!> @param[in] wnear weights of the near sites (n)
!> @param[in] usedip use the dipoles dip as sources
!> @param[in] dip dipoles (3,n) of the MM atoms (e Angstrom), used if usedip
!> @param[out] u potential and derivatives (20,npt) in the order of fphi,
!>           in e/Angstrom^(k+1) for the k-th derivative
!> @ingroup qmmm
subroutine qmmm_far_potential_src(npt,hosts,pos,center,wnear,usedip,dip,u)
   use atoms
   use cutoff
   use domdec
   use ewald
   use fft
   use pme
   use mpi
   implicit none
   integer npt,hosts(npt)
   real*8 pos(3,npt),center(3),wnear(*),u(20,npt),dip(3,*)
   logical usedip
   integer i,a,iglob,ierr,rankloc
   integer, allocatable :: slot(:)
   real*8 xr,yr,zr,xn,yn,zn,mult(10)
   logical near,isrec,has
!
   u = 0.0d0
!
!     real space: the local MM sites within the Ewald cutoff, minus the
!     weighted bare Coulomb of the near sites
!
   do i = 1, nloc
      iglob = glob(i)
      call qmmm_source(iglob,usedip,dip,mult,has)
      if (.not. has) cycle
      do a = 1, npt
         xr = pos(1,a) - x(iglob)
         yr = pos(2,a) - y(iglob)
         zr = pos(3,a) - z(iglob)
         call image(xr,yr,zr)
         if (xr*xr+yr*yr+zr*zr .le. ewaldcut*ewaldcut) then
            call qmmm_field(mult,xr,yr,zr,aewald,1.0d0,u(1,a))
         end if
      end do
      call qmmm_near(iglob,center,wnear,xn,yn,zn,near)
      if (.not. near) cycle
      do a = 1, npt
         call qmmm_field(mult,pos(1,a)-xn,pos(2,a)-yn,pos(3,a)-zn,0.0d0,&
         &-wnear(iglob),u(1,a))
      end do
   end do
!
!     reciprocal space: potential grid of the MM sites, interpolated at the
!     QM points whose host is a reciprocal atom of this process
!
   call qmmm_recrank(isrec,rankloc)
   if (isrec .and. aewald .gt. 0.0d0) then
      allocate (slot(n))
      slot = 0
      qgridin_2d = 0d0
      do i = 1, nlocrec
         iglob = globrec(i)
         slot(iglob) = i
         call qmmm_source(iglob,usedip,dip,mult,has)
         if (has) call qmmm_spread(iglob,i,[x(iglob),y(iglob),z(iglob)],mult)
      end do
      call qmmm_recip_solve
      if (allocated(fphirec)) deallocate (fphirec)
      allocate (fphirec(20,max(nlocrec,1)))
      do a = 1, npt
         i = slot(hosts(a))
         if (i .gt. 0) call qmmm_interpolate(hosts(a),i,pos(1,a),u(1,a))
      end do
      deallocate (fphirec,slot)
   end if
   call MPI_ALLREDUCE(MPI_IN_PLACE,u,20*npt,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
end subroutine qmmm_far_potential_src

!> @brief Potential of the QM multipoles and its derivatives up to the third at
!> the MM atoms that have a charge, a permanent multipole or a polarizability.
!>
!> Real space: at the local MM sites, the QM multipoles within the Ewald cutoff,
!> minus their weighted bare Coulomb at the near sites. Reciprocal space:
!> potential grid of the QM multipoles, interpolated at the MM sites of this
!> process. The result is summed over the processes (collective over
!> COMM_TINKER).
!> @param[in] npt number of QM points
!> @param[in] hosts host atom of each point
!> @param[in] pos positions (3,npt) of the points (Angstrom)
!> @param[in] mult multipoles (10,npt) at the QM points (q, mu, theta xx yy zz
!>            xy xz yz)
!> @param[in] center centre of the QM region (Angstrom)
!> @param[in] wnear weights of the near sites (n)
!> @param[out] u potential and derivatives (20,n) in the order of fphi, zero
!>           for the atoms that do not feel the QM region
!> @ingroup qmmm
subroutine qmmm_far_mm_potential(npt,hosts,pos,mult,center,wnear,u)
   use atoms
   use cutoff
   use domdec
   use ewald
   use fft
   use pme
   use mpi
   implicit none
   integer npt,hosts(npt)
   real*8 pos(3,npt),mult(10,npt),center(3),wnear(*),u(20,n)
   integer i,a,iglob,ierr,rankloc
   integer, allocatable :: slot(:)
   real*8 xr,yr,zr,xn,yn,zn,mj(10)
   logical near,isrec,has
!
   u = 0.0d0
!
!     real space: at the local MM sites, the QM multipoles within the
!     Ewald cutoff, minus their weighted bare Coulomb at the near sites
!
   do i = 1, nloc
      iglob = glob(i)
      call qmmm_target(iglob,has)
      if (.not. has) cycle
      do a = 1, npt
         xr = x(iglob) - pos(1,a)
         yr = y(iglob) - pos(2,a)
         zr = z(iglob) - pos(3,a)
         call image(xr,yr,zr)
         if (xr*xr+yr*yr+zr*zr .le. ewaldcut*ewaldcut) then
            call qmmm_field(mult(1,a),xr,yr,zr,aewald,1.0d0,u(1,iglob))
         end if
      end do
      call qmmm_near(iglob,center,wnear,xn,yn,zn,near)
      if (.not. near) cycle
      do a = 1, npt
         call qmmm_field(mult(1,a),xn-pos(1,a),yn-pos(2,a),zn-pos(3,a),0.0d0,&
         &-wnear(iglob),u(1,iglob))
      end do
   end do
!
!     reciprocal space: potential grid of the QM multipoles, interpolated at
!     the MM sites of this process
!
   call qmmm_recrank(isrec,rankloc)
   if (isrec .and. aewald .gt. 0.0d0) then
      allocate (slot(n))
      slot = 0
      do i = 1, nlocrec
         slot(globrec(i)) = i
      end do
      qgridin_2d = 0d0
      do a = 1, npt
         i = slot(hosts(a))
         if (i .gt. 0) call qmmm_spread(hosts(a),i,pos(1,a),mult(1,a))
      end do
      call qmmm_recip_solve
      if (allocated(fphirec)) deallocate (fphirec)
      allocate (fphirec(20,max(nlocrec,1)))
      do i = 1, nlocrec
         iglob = globrec(i)
         call qmmm_target(iglob,has)
         if (has) call qmmm_interpolate(iglob,i,[x(iglob),y(iglob),z(iglob)],u(1,iglob))
      end do
      deallocate (fphirec,slot)
   end if
   call MPI_ALLREDUCE(MPI_IN_PLACE,u,20*n,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
end subroutine qmmm_far_mm_potential
!
!> @brief Adds the external field of the QM region (efext) to the fields that
!> induce the dipoles of the local polarizable sites.
!> @param[in] nrhs number of right-hand sides (direct and mutual fields)
!> @param[in,out] ef fields (3,nrhs,npoleloc)
!> @ingroup qmmm
subroutine qmmm_add_efext(nrhs,ef)
   use atmlst
   use domdec
   use mpole
   use qmmm
   implicit none
   integer nrhs,i,k
   real*8 ef(3,nrhs,*)
!
   do i = 1, npoleloc
      do k = 1, nrhs
         ef(:,k,i) = ef(:,k,i) + efext(:,ipole(poleglob(i)))
      end do
   end do
end subroutine qmmm_add_efext
!
!> @brief QM/MM callback, called by energy, gradient and analysis on every rank
!> before their terms.
!>
!> Every rank first gets the positions of all the atoms from their owners (one
!> MPI_ALLREDUCE of 3n values), without touching the domain decomposition
!> (glob, bufbeg, domlen, ...) that commforces and commpos still use after
!> it, then rotates the multipoles of its blocks (rotpole).
!> With all the positions on every rank and the multipoles rotated, the C
!> callback qmmm_hookptr, cb(n, dograd, e, g), gives the QM and QM-MM energy e
!> (kcal/mol), stored in eqmmm, and, if dograd (1, from gradient; 0 from
!> energy and analysis, which drop it), gradient g(3,n) (kcal/mol/Angstrom)
!> of all the atoms, stored in gqmmm, the same on every rank, and leaves the
!> field of the QM region in efext for the polarization that follows.
!> qmmm_hook_add then adds them to the extra term (ex, dex), after the extra
!> routines that reset it. Stops with a barostat other than MONTECARLO (no
!> QM/MM virial) or a nonzero callback status.
!> @param[in] dograd whether the gradient is needed
!> @ingroup qmmm
subroutine qmmm_hook(dograd)
   use iso_c_binding
   use atoms
   use bath, only: isobaric, barostat
   use domdec, only: nloc, glob, COMM_TINKER
   use mpi
   use potent
   use qmmm
   implicit none
   logical dograd
   integer(c_int) status, igrad
   real(c_double) e
   integer i, iglob, ierr
   real*8, allocatable :: postemp(:,:), posall(:,:)
   abstract interface
      !> @brief Interface of the C QM/MM callback.
      !> @param[in] natoms number of atoms
      !> @param[in] dograd 1 if the gradient is needed, 0 otherwise
      !> @param[out] e QM and QM-MM energy (kcal/mol)
      !> @param[out] g gradient (3,natoms) (kcal/mol/Angstrom)
      !> @return status, zero on success
      !> @ingroup qmmm
      function hook_cb(natoms,dograd,e,g) bind(c) result(status)
         import c_int, c_double
         integer(c_int), value :: natoms, dograd
         real(c_double) :: e, g(3,natoms)
         integer(c_int) :: status
      end function hook_cb
   end interface
   procedure(hook_cb), pointer :: cb
!
   if (isobaric .and. barostat .ne. 'MONTECARLO') then
      write(*,*) 'QM/MM does not compute its virial: only the MONTECARLO barostat'
      call fatal
   end if
!
!     all the positions from their owners, the domain decomposition arrays
!     untouched (sendallpos would overwrite the halo part of glob and bufbeg)
!
   allocate (postemp(3,n), posall(3,n))
   postemp = 0d0
   do i = 1, nloc
      iglob = glob(i)
      postemp(1,iglob) = x(iglob)
      postemp(2,iglob) = y(iglob)
      postemp(3,iglob) = z(iglob)
   end do
   call MPI_ALLREDUCE(postemp,posall,3*n,MPI_REAL8,MPI_SUM,COMM_TINKER,&
   &ierr)
   x(1:n) = posall(1,1:n)
   y(1:n) = posall(2,1:n)
   z(1:n) = posall(3,1:n)
   deallocate (postemp, posall)
   if (use_mpole .or. use_polar) then
      call chkpole(.false.)
      call rotpole
   end if
   if (allocated(gqmmm)) deallocate (gqmmm)
   allocate (gqmmm(3,n))
   e = 0.0d0
   gqmmm = 0.0d0
   deqmmm = 0.0d0
   call c_f_procpointer(qmmm_hookptr,cb)
   igrad = 0
   if (dograd) igrad = 1
   status = cb(n,igrad,e,gqmmm)
   if (status .ne. 0) call fatal
   eqmmm = e
end subroutine qmmm_hook

!> @brief Adds the QM/MM energy (on rank 0) and gradient of the local atoms to
!> the extra term ex, dex.
!>
!> With lambda dynamics, the QM-MM part of dE/delambda (deqmmm), the same on
!> every process, is added to delambdae on rank 0 only, since the derivatives
!> are summed over the processes.
!> @param[in] dograd add the gradient (and the lambda derivative)
!> @ingroup qmmm
subroutine qmmm_hook_add(dograd)
   use deriv
   use domdec
   use energi
   use potent, only: use_lambdadyn
   use qmmm
   implicit none
   logical dograd
   integer i
!
   if (rank .eq. 0) ex = ex + eqmmm
   if (dograd) then
      do i = 1, nloc
         dex(:,i) = dex(:,i) + gqmmm(:,glob(i))
      end do
!
!     the QM-MM part of dE/delambda, the same on every process: the
!     derivatives are summed over the processes
!
      if (use_lambdadyn .and. rank .eq. 0) delambdae = delambdae + deqmmm
   end if
end subroutine qmmm_hook_add
