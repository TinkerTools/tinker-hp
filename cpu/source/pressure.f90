!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine pressure  --  constant pressure via barostat  ##
!     ##                                                           ##
!     ###############################################################
!
!
!> @file pressure.f90
!> @brief Pressure, stress tensor and barostats (Berendsen, Monte Carlo,
!> Langevin piston initialization), finite-difference dE/dV.
!
!> @brief Computes the stress tensor and the isotropic pressure from the
!> kinetic energy tensor and the internal virial.
!>
!> \f$ \sigma_{ij} = \mathrm{prescon}\,(2 E^{kin}_{ij} - W_{ij})/V \f$,
!> and the pressure is the average of the diagonal.
!> @param[in] ekin kinetic energy tensor (kcal/mol)
!> @param[in] vir internal virial tensor (kcal/mol)
!> @param[out] pres instantaneous isotropic pressure (atm)
!> @param[out] stress stress tensor (atm)
!> @ingroup dynamics
subroutine stress_press(ekin,vir,pres,stress)
   use boxes
   use inform
   use iounit
   use units
   implicit none
   real*8, intent(in) :: ekin(3,3),vir(3,3)
   real*8, intent(out) :: pres,stress(3,3)
   real*8 factor
   integer i,j
!
   if (deb_Path) write(iout,*), 'stress_press '
!

!
!     calculate the stress tensor for anisotropic systems
!
   factor = prescon / volbox
   do i = 1, 3
      do j = 1, 3
         stress(j,i) = factor * (2.0d0*ekin(j,i)-vir(j,i))
      end do
   end do
!
!     set isotropic pressure to the average of tensor diagonal
!
   pres = (stress(1,1)+stress(2,2)+stress(3,3)) / 3.0d0
!
!     compute pressure via numerical virial if necessary
!
   ! call dedvcalc()
   ! if(kin_instant) then
   !    ekin_trace=(ekin(1,1)+ekin(2,2)+ekin(3,3))/corr_fact_qtb
   !    pres=prescon*(2.0d0*ekin_trace/(3.d0*volbox)-dedv)
   ! else
   !    pres=prescon*(nfree*kelvin*gasconst/(3.d0*volbox)-dedv)
   ! endif

end subroutine stress_press

!> @brief Uses the internal virial to find the pressure in a periodic box
!> and maintains a constant desired pressure via the Berendsen barostat.
!>
!> Does nothing without periodic boundaries; the Monte Carlo barostat
!> is applied by pressure2 instead.
!> @param[in] dt time step (ps)
!> @param[in] ekin kinetic energy tensor (kcal/mol)
!> @param[out] pres instantaneous isotropic pressure (atm)
!> @param[out] stress stress tensor (atm)
!> @param[in] istep index of the time step
!> @ingroup dynamics
subroutine pressure (dt,ekin,pres,stress,istep)
   use bath
   use bound
   use boxes
   use domdec
   use inform
   use iounit
   use units
   use virial
   implicit none
   integer istep
   real*8 dt
   real*8 pres
   real*8 ekin(3,3)
   real*8 stress(3,3)
!
   if (deb_Path) write(iout,*), 'pressure '
!
!
!
!     only necessary if periodic boundaries are in use
!
   if (.not. use_bounds)  return

   call stress_press(ekin,vir,pres,stress)

!     use the Berendsen or Bussi barostat (Monte Carlo: pressure2)
!
   if (isobaric) then
      if (barostat .eq. 'BERENDSEN') then
         call pscale (dt,pres,stress,istep)
      else if (barostat .eq. 'BUSSI') then
         call pbussi (dt,stress,istep)
!         else if (barostat .eq. 'MONTECARLO') then
!            call pmonte(epot,temp)
      end if
   end if
   return
end
!
!
!> @brief Applies a box size and velocity correction at the half time step
!> as needed for the Monte Carlo barostat (calls pmonte if isobaric with
!> barostat MONTECARLO and periodic boundaries).
!> @param[in,out] epot potential energy (kcal/mol), updated if a trial
!>                     move is accepted
!> @param[in] temp instantaneous temperature (K)
!> @ingroup dynamics
subroutine pressure2 (epot,temp)
   use bath
   use bound
   use boxes
   use domdec
   use inform
   use iounit
   use units
   use virial
   implicit none
   real*8 epot
   real*8 temp
!
   if (deb_Path) write(iout,*), 'pressure2 '
!
!
!     only necessary if periodic boundaries are in use
!
   if (.not. use_bounds)  return
!
!
!     use either the Berendsen or Monte Carlo barostat method
!
   if (isobaric) then
!         if (barostat .eq. 'BERENDSEN') then
!            call pscale (dt,pres,stress,istep)
      if (barostat .eq. 'MONTECARLO') then
         call pmonte(epot,temp)
      end if
   end if
   return
end
!
!
!     #############################################################
!     ##                                                         ##
!     ##  subroutine pscale  --  Berendsen barostat via scaling  ##
!     ##                                                         ##
!     #############################################################
!
!
!> @brief Implements a Berendsen barostat by scaling the coordinates and
!> box dimensions via coupling to an external constant pressure bath.
!>
!> The pressure control type (prestyp) sets the deformation of the box:
!> ISOTROPIC scales it by one factor from the pressure, SEMIISO by one
!> factor for x and y from the average of their stresses and one for z,
!> and ANISO by the symmetric matrix \f$ I + \epsilon\,(\sigma - P_0 I) \f$
!> of the whole stress tensor, with \f$ \epsilon = \kappa\,dt/(3\tau_P) \f$,
!> as in Tinker 8. Its off-diagonal terms are the shears the box allows
!> (box_shears): none in an orthogonal box, which then keeps its angles.
!> Deforms the box (deform_box) and the active atoms of the local domain
!> and its neighbors (nbloc).
!>
!> Code for anisotropic pressure coupling was provided by Guido Raos,
!> Dipartimento di Chimica, Politecnico di Milano, Italy.
!>
!> References: H. J. C. Berendsen, J. P. M. Postma, W. F. van Gunsteren,
!> A. DiNola and J. R. Hauk, "Molecular Dynamics with Coupling to an
!> External Bath", J. Chem. Phys. 81, 3684-3690 (1984);
!> S. E. Feller, Y. Zhang, R. W. Pastor, B. R. Brooks, "Constant Pressure
!> Molecular Dynamics Simulation: The Langevin Piston Method", J. Chem.
!> Phys. 103, 4613-4621 (1995).
!> @param[in] dt time step (ps)
!> @param[in] pres instantaneous isotropic pressure (atm)
!> @param[in] stress stress tensor (atm)
!> @param[in] istep index of the time step
!> @ingroup dynamics
subroutine pscale (dt,pres,stress,istep)
   use atoms
   use bath
   use boxes
   use domdec
   use inform
   use iounit
   use math
   use usage
   implicit none
   integer i,j,iglob,istep

   real*8 :: dt,pres,stress(3,3)

   real*8 third,eps
   real*8 :: tbox(3,3),r(3)
   logical :: shear(3,3)
!
   if (deb_Path) write(iout,*), 'pscale '
   third = 1.0d0 / 3.0d0
   eps = third*dt*compress/taupres
   tbox = 0.0d0

   if (prestyp .eq. 'ISOTROPIC') then
      do i = 1, 3
         tbox(i,i) = (1.0d0 + (dt*compress/taupres)*(pres-atmsph))**third
      end do
   else if (prestyp .eq. 'SEMIISO') then
      tbox(1,1) = 1.0d0 + eps*(0.5d0*(stress(1,1)+stress(2,2))-atmsph)
      tbox(2,2) = tbox(1,1)
      tbox(3,3) = 1.0d0 + eps*(stress(3,3)-atmsph)
   else
      call box_shears(shear)
      do i = 1, 3
         tbox(i,i) = 1.0d0 + eps*(stress(i,i)-atmsph)
         do j = i+1, 3
            if (shear(i,j)) then
               tbox(i,j) = eps*0.5d0*(stress(i,j)+stress(j,i))
               tbox(j,i) = tbox(i,j)
            end if
         end do
      end do
   end if
!
!     deform the box, then the atoms with the deformation that it applied
!
   call deform_box(istep,tbox)
   do i = 1, nbloc
      iglob = glob(i)
      if (use(iglob)) then
         r = matmul(tbox,(/x(iglob),y(iglob),z(iglob)/))
         x(iglob) = r(1)
         y(iglob) = r(2)
         z(iglob) = r(3)
      end if
   end do

   return
end
!
!> @brief Implements the Bussi barostat (stochastic cell rescaling): the
!> first order Berendsen-like update plus the noise with which it samples
!> the isothermal-isobaric ensemble, the velocities being scaled by the
!> inverse of the deformation.
!>
!> The strain of the time step is \f$ \sum_k \epsilon_k G_k \f$ over the
!> degrees of freedom of the pressure control type (cell_generators), with
!> \f$ \epsilon_k = \frac{\kappa\,dt}{3\tau_P |G_k|^2}(\sigma - P_0 I):G_k
!> + \sqrt{2 D_k dt}\,\xi_k \f$, \f$ D_k = \frac{\kappa k_BT}{3 V \tau_P
!> |G_k|^2} \f$ (Ito, \f$ \epsilon = \log V \f$: no \f$ k_BT/V \f$ drift),
!> \f$ \xi_k \f$ normal and drawn on process 0. This is Eq. 5 of Bernetti
!> and Bussi for ISOTROPIC and Eq. 9 for SEMIISO; for ANISO, the diagonal
!> as in Tinker 8 (without its \f$ k_BT/V \f$ term) and the allowed shears
!> above it, so that the box does not rotate. The box and the positions of
!> the local domain and its neighbors (nbloc) are deformed by
!> \f$ T = e^{strain} \f$ (deform_box), the local velocities by
!> \f$ T^{-T} \f$. Collective over COMM_TINKER.
!>
!> References: M. Bernetti and G. Bussi, "Pressure Control Using
!> Stochastic Cell Rescaling", J. Chem. Phys. 153, 114107 (2020);
!> V. Del Tatto, P. Raiteri, M. Bernetti and G. Bussi, "Molecular Dynamics
!> of Solids at Constant Pressure and Stress Using Anisotropic Stochastic
!> Cell Rescaling", Appl. Sci. 12, 1139 (2022).
!> @param[in] dt time step (ps)
!> @param[in] stress stress tensor (atm)
!> @param[in] istep index of the time step
!> @ingroup dynamics
subroutine pbussi (dt,stress,istep)
   use atoms
   use bath
   use boxes
   use domdec
   use inform
   use iounit
   use moldyn, only: v
   use mpi
   use units
   use usage
   implicit none
   integer, intent(in) :: istep
   real*8, intent(in) :: dt,stress(3,3)
   integer i,k,ngen,iglob,ierr
   real*8 gen(3,3,6),dw(6),gnorm2,diff
   real*8 sdrive(3,3),strain(3,3),tbox(3,3),tinv(3,3),r(3)
   real*8 normal
!
   if (deb_Path) write(iout,*), 'pbussi '
!
   call cell_generators(ngen,gen)
   if (rank.eq.0) then
      do k = 1, ngen
         dw(k) = normal()
      end do
   end if
   call MPI_BCAST(dw,ngen,MPI_REAL8,0,COMM_TINKER,ierr)
   sdrive = 0.5d0*(stress+transpose(stress))
   do i = 1, 3
      sdrive(i,i) = sdrive(i,i) - atmsph
   end do
   strain = 0d0
   do k = 1, ngen
      gnorm2 = sum(gen(:,:,k)**2)
      diff = compress*prescon*gasconst*kelvin/(3d0*volbox*taupres*gnorm2)
      strain = strain + gen(:,:,k)*(compress*dt/(3d0*taupres*gnorm2)&
      &*sum(sdrive*gen(:,:,k)) + sqrt(2d0*diff*dt)*dw(k))
   end do
!
!     deform the box, then the atoms and their velocities with the
!     deformation that it applied
!
   call matexp(3,strain,tbox)
   call deform_box(istep,tbox)
   tinv = tbox
   call invert(3,tinv)
   do i = 1, nbloc
      iglob = glob(i)
      if (use(iglob)) then
         r = matmul(tbox,(/x(iglob),y(iglob),z(iglob)/))
         x(iglob) = r(1)
         y(iglob) = r(2)
         z(iglob) = r(3)
         if (i.le.nloc)  v(:,iglob) = matmul(v(:,iglob),tinv)
      end if
   end do
end subroutine pbussi
!
!> @brief Initializes the Langevin piston barostat (volume propagated with
!> a Langevin equation and a BAOAB propagator).
!>
!> The piston has npiston degrees of freedom: the box deforms at the rate
!> \f$ \dot{E} = \sum_k v_k G_k \f$ (vpiston, gpiston), with the generators
!> \f$ G_k \f$ of the pressure control type (cell_generators).
!>
!> Sets extvol and extvolold to the box volume. Unless readdyn restored
!> the piston state from the restart file (piston_restart, kept only when
!> it has npiston velocities), draws the piston velocities on process 0
!> from their equilibrium distribution, Gaussians of variance
!> kB*kelvin/masspiston (the one the O block samples), and sets the
!> pressure and the stress tensor (module mdstuf1) that baoab uses to
!> kick the piston at the first step to atmsph. Broadcasts the
!> velocities. Collective over COMM_TINKER.
!> @ingroup dynamics
subroutine initialize_langevin_piston()
   use bath
   use boxes
   use mpi
   use domdec
   use inform
   use iounit
   use mdstuf1, only: pres, stress
   use units, only: boltzmann
   implicit none
   integer i,k,ierr
   real*8 normal
!
   if (deb_Path) write(iout,*), 'initialize_langevin_piston '
!
   call cell_generators(k,gpiston)
   if (piston_restart .and. npiston.ne.k)  piston_restart = .false.
   npiston = k

   extvol = volbox
   extvolold = volbox
   if (.not. piston_restart) then
      if (rank.eq.0) then
         do k = 1, npiston
            vpiston(k) = normal()*sqrt(boltzmann*kelvin/masspiston)
         end do
      end if
      pres = atmsph
      stress = 0d0
      do i = 1, 3
         stress(i,i) = atmsph
      end do
   end if
   call MPI_BCAST(vpiston,npiston,MPI_REAL8,0,COMM_TINKER,ierr)
end subroutine initialize_langevin_piston
!
!> @brief Kicks the velocities of the Langevin piston (vpiston) for a time dt.
!>
!> The force on the degree of freedom k, of generator \f$ G_k \f$, is
!> \f$ V\,(\sigma - P_0 I):G_k + k_BT\,\mathrm{tr}\,G_k \f$, divided by
!> masspiston: \f$ V\,\sigma:G_k \f$ is minus the derivative of the energy
!> with the kinetic term along the deformation \f$ G_k \f$, and
!> \f$ k_BT\,\mathrm{tr}\,G_k \f$ comes from the measure of the volume.
!> The trace of the stress is replaced by 3 pres, so that the volume
!> follows the pressure estimator of the caller (that of the virial in
!> pimd), and the stress is symmetrized. For an isotropic piston this is
!> \f$ 3\,(V (P - P_0) + k_BT) \f$.
!> @param[in] dt time step (ps)
!> @param[in] pres pressure (atm)
!> @param[in] stress stress tensor (atm)
!> @ingroup dynamics
subroutine piston_kick(dt,pres,stress)
   use bath
   use units
   implicit none
   real*8, intent(in) :: dt,pres,stress(3,3)
   integer i,k
   real*8 sdrive(3,3),trace,force
!
   sdrive = 0.5d0*(stress+transpose(stress))
   trace = stress(1,1) + stress(2,2) + stress(3,3)
   do i = 1, 3
      sdrive(i,i) = sdrive(i,i) - trace/3d0 + pres - atmsph
   end do
   do k = 1, npiston
      trace = gpiston(1,1,k) + gpiston(2,2,k) + gpiston(3,3,k)
      force = extvol*sum(sdrive*gpiston(:,:,k))/prescon&
      &+ gasconst*kelvin*trace
      vpiston(k) = vpiston(k) + dt*convert*force/masspiston
   end do
end subroutine piston_kick
!
!> @brief Propagators of the A block of the Langevin piston for a time dt,
!> at the deformation rate \f$ \dot{E} = \sum_k v_k G_k \f$ of the piston.
!>
!> With \f$ \dot{r} = v + \dot{E} r \f$ and
!> \f$ \dot{v} = -\dot{E}^T v \f$, \f$ r(dt) = M r + D v \f$ and
!> \f$ v(dt) = M^{-T} v \f$, where \f$ M = e^{dt \dot{E}} \f$ also deforms
!> the box and \f$ D = \int_0^{dt} e^{(dt-s)\dot{E}} e^{-s\dot{E}^T} ds \f$.
!> All three are blocks of one exponential (Van Loan):
!> \f$ \exp\left(dt \begin{pmatrix} \dot{E} & I \\ 0 & -\dot{E}^T
!> \end{pmatrix}\right) = \begin{pmatrix} M & D \\ 0 & M^{-T}
!> \end{pmatrix} \f$. For a diagonal rate v, \f$ M = e^{dt\,v} \f$ and
!> \f$ D = \sinh(dt\,v)/v \f$.
!> @param[in] dt time step (ps)
!> @param[out] mpos deformation M of the positions and the box
!> @param[out] mdrift drift D of the positions with the velocities
!> @param[out] mvel transformation of the velocities, \f$ M^{-T} \f$
!> @ingroup dynamics
subroutine piston_propagator(dt,mpos,mdrift,mvel)
   use bath
   implicit none
   real*8, intent(in) :: dt
   real*8, intent(out) :: mpos(3,3),mdrift(3,3),mvel(3,3)
   integer i,k
   real*8 rate(3,3),blk(6,6),expblk(6,6)
!
   rate = 0d0
   do k = 1, npiston
      rate = rate + vpiston(k)*gpiston(:,:,k)
   end do
   blk = 0d0
   blk(1:3,1:3) = dt*rate
   blk(4:6,4:6) = -dt*transpose(rate)
   do i = 1, 3
      blk(i,i+3) = dt
   end do
   call matexp(6,blk,expblk)
   mpos = expblk(1:3,1:3)
   mdrift = expblk(1:3,4:6)
   mvel = expblk(4:6,4:6)
end subroutine piston_propagator
!
!> @brief Exponential of a small square matrix, by scaling (to a norm
!> below 1/2), a Taylor series and squaring.
!> @param[in] n order of the matrix
!> @param[in] a matrix
!> @param[out] ea exponential of a
!> @ingroup utils
subroutine matexp(n,a,ea)
   implicit none
   integer, intent(in) :: n
   real*8, intent(in) :: a(n,n)
   real*8, intent(out) :: ea(n,n)
   integer i,k,nsquare
   real*8 as(n,n),term(n,n)
!
   nsquare = max(0,exponent(2d0*maxval(sum(abs(a),dim=1))))
   as = a/2d0**nsquare
   ea = 0d0
   term = 0d0
   do i = 1, n
      ea(i,i) = 1d0
      term(i,i) = 1d0
   end do
   do k = 1, 30
      term = matmul(term,as)/dble(k)
      ea = ea + term
      if (maxval(abs(term)) .le. epsilon(1d0)*maxval(abs(ea))) exit
   end do
   do i = 1, nsquare
      ea = matmul(ea,ea)
   end do
end subroutine matexp
!
!> @brief Degrees of freedom of the box under pressure control: the
!> generators \f$ G_k \f$ of its deformations, for the pressure control
!> type (prestyp).
!>
!> The identity (ISOTROPIC); diag(1,1,0) and diag(0,0,1) (SEMIISO); or the
!> three diagonal units and the units of the shears that the box allows
!> (box_shears) above the diagonal (ANISO). They are upper triangular, so
!> that the box keeps the orientation of Tinker's lattice.
!> @param[out] ngen number of generators (1 to 6)
!> @param[out] gen generators, gen(:,:,1:ngen)
!> @ingroup dynamics
subroutine cell_generators(ngen,gen)
   use bath, only: prestyp
   implicit none
   integer, intent(out) :: ngen
   real*8, intent(out) :: gen(3,3,6)
   integer i,j
   logical shear(3,3)
!
   gen = 0d0
   if (prestyp .eq. 'ISOTROPIC') then
      ngen = 1
      do i = 1, 3
         gen(i,i,1) = 1d0
      end do
   else if (prestyp .eq. 'SEMIISO') then
      ngen = 2
      gen(1,1,1) = 1d0
      gen(2,2,1) = 1d0
      gen(3,3,2) = 1d0
   else
      call box_shears(shear)
      ngen = 3
      do i = 1, 3
         gen(i,i,i) = 1d0
      end do
      do j = 2, 3
         do i = 1, j-1
            if (shear(i,j)) then
               ngen = ngen + 1
               gen(i,j,ngen) = 1d0
            end if
         end do
      end do
   end if
end subroutine cell_generators
!
!> @brief Shears allowed in the periodic box: shear(i,j) is true for the
!> pairs (i,j) and (j,i) of axes whose deformation keeps the box type.
!>
!> None in an orthogonal box, the xz pair in a monoclinic box (it changes
!> beta) and all three pairs in a triclinic box.
!> @param[out] shear allowed shears
!> @ingroup dynamics
subroutine box_shears(shear)
   use boxes
   implicit none
   logical, intent(out) :: shear(3,3)
!
   shear = .false.
   if (monoclinic) then
      shear(1,3) = .true.
      shear(3,1) = .true.
   else if (triclinic) then
      shear = .true.
      shear(1,1) = .false.
      shear(2,2) = .false.
      shear(3,3) = .false.
   end if
end subroutine box_shears
!
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine dedvcalc  --  find virial tensor via finite
!                                                        difference  ##
!     ##                                                             ##
!     #################################################################
!
!
!> @brief Computes dE/dV (dedv, module virial), by finite differences of
!> the energy if virnum, from the trace of the virial otherwise.
!>
!> The finite differences use two isotropic scalings of the box and of
!> the local atoms, with a relative volume change of 1.0d-6.
!> Collective (energies reduced over the MPI processes).
!> @ingroup dynamics
subroutine dedvcalc()
   use atoms
   use bath
   use bound
   use boxes
   use domdec
   use inform
   use iounit
   use units
   use virial
   implicit none
   integer i,iglob
   real*8 energy,third
   real*8 delta,step,scale
   real*8 vold,xboxold
   real*8 yboxold,zboxold
   real*8 epos,eneg
   real*8, allocatable :: xoldloc(:)
   real*8, allocatable :: yoldloc(:)
   real*8, allocatable :: zoldloc(:)
!
   if (deb_Path) write(iout,*), 'dedvcalv '
!
!
!     set relative volume change for finite-differences
!
   if (.not. use_bounds)  return

   if(virnum) then
      delta = 0.000001d0
      step = volbox * delta
!
!     perform dynamic allocation of some local arrays
!
      allocate (xoldloc(n))
      allocate (yoldloc(n))
      allocate (zoldloc(n))
!
!     store original box dimensions and coordinate values
!
      xboxold = xbox
      yboxold = ybox
      zboxold = zbox
      vold = volbox
      do i = 1, nbloc
         iglob = glob(i)
         xoldloc(iglob) = x(iglob)
         yoldloc(iglob) = y(iglob)
         zoldloc(iglob) = z(iglob)
      end do
!
!     get scale factor to reflect a negative volume change
!
      volbox = vold - step
      third = 1.0d0 / 3.0d0
      scale = (volbox/vold)**third
!
!     set new box dimensions and coordinate values
!
      xbox = xboxold * scale
      ybox = yboxold * scale
      zbox = zboxold * scale
      call lattice
      do i = 1, nbloc
         iglob = glob(i)
         x(iglob) = xoldloc(iglob) * scale
         y(iglob) = yoldloc(iglob) * scale
         z(iglob) = zoldloc(iglob) * scale
      end do
!
!     compute potential energy for negative volume change
!
      eneg = energy ()
      call allreduceen(eneg)
!
!     get scale factor to reflect a positive volume change
!
      volbox = vold + step
      third = 1.0d0 / 3.0d0
      scale = (volbox/vold)**third
!
!     set new box dimensions and coordinate values
!
      xbox = xboxold * scale
      ybox = yboxold * scale
      zbox = zboxold * scale
      call lattice
      do i = 1, nbloc
         iglob = glob(i)
         x(iglob) = xoldloc(iglob) * scale
         y(iglob) = yoldloc(iglob) * scale
         z(iglob) = zoldloc(iglob) * scale
      end do
!
!     compute potential energy for positive volume change
!
      epos = energy ()
      call allreduceen(epos)
!
!     restore original box dimensions and coordinate values
!
      xbox = xboxold
      ybox = yboxold
      zbox = zboxold
      call lattice
      do i = 1, nbloc
         iglob = glob(i)
         x(iglob) = xoldloc(iglob)
         y(iglob) = yoldloc(iglob)
         z(iglob) = zoldloc(iglob)
      end do
!
!     perform deallocation of some local arrays
!
      deallocate (xoldloc)
      deallocate (yoldloc)
      deallocate (zoldloc)
!
!     get virial and finite difference values of dE/dV
!
      dedv = (epos-eneg) / (2.0d0*step)
   else
      dedv = (vir(1,1)+vir(2,2)+vir(3,3)) / (3.0d0*volbox)
   endif

end subroutine dedvcalc
!

!
!
!
!
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine ptest  --  find pressure via finite-difference  ##
!     ##                                                             ##
!     #################################################################
!
!
!> @brief Compares the virial-based value of dE/dV to an estimate from
!> finite-difference volume changes; also finds the isotropic pressure
!> via finite differences.
!>
!> Results printed by process 0 (kcal/mol/Angstrom^3 and atm). Collective
!> (energies reduced over the MPI processes).
!>
!> Original version written by John D. Chodera, University of
!> California, Berkeley, December 2010.
!> @ingroup optimization
subroutine ptest
   use atoms
   use bath
   use bound
   use boxes
   use domdec
   use inform
   use iounit
   use units
   use virial
   implicit none
   integer i,iglob
   real*8 energy,third
   real*8 delta,step,scale
   real*8 vold,xboxold
   real*8 yboxold,zboxold
   real*8 epos,eneg
   real*8 dedv_vir,dedv_fd
   real*8 pres_vir,pres_fd
   real*8, allocatable :: xoldloc(:)
   real*8, allocatable :: yoldloc(:)
   real*8, allocatable :: zoldloc(:)
!
   if (deb_Path) write(iout,*), 'ptest '
!
!
!
!     set relative volume change for finite-differences
!
   if (.not. use_bounds)  return
   delta = 0.000001d0
   step = volbox * delta
!
!     perform dynamic allocation of some local arrays
!
   allocate (xoldloc(n))
   allocate (yoldloc(n))
   allocate (zoldloc(n))
!
!     store original box dimensions and coordinate values
!
   xboxold = xbox
   yboxold = ybox
   zboxold = zbox
   vold = volbox
   do i = 1, nbloc
      iglob = glob(i)
      xoldloc(iglob) = x(iglob)
      yoldloc(iglob) = y(iglob)
      zoldloc(iglob) = z(iglob)
   end do
!
!     get scale factor to reflect a negative volume change
!
   volbox = vold - step
   third = 1.0d0 / 3.0d0
   scale = (volbox/vold)**third
!
!     set new box dimensions and coordinate values
!
   xbox = xboxold * scale
   ybox = yboxold * scale
   zbox = zboxold * scale
   call lattice
   do i = 1, nbloc
      iglob = glob(i)
      x(iglob) = xoldloc(iglob) * scale
      y(iglob) = yoldloc(iglob) * scale
      z(iglob) = zoldloc(iglob) * scale
   end do
!
!     compute potential energy for negative volume change
!
   eneg = energy ()
   call allreduceen(eneg)
!
!     get scale factor to reflect a positive volume change
!
   volbox = vold + step
   third = 1.0d0 / 3.0d0
   scale = (volbox/vold)**third
!
!     set new box dimensions and coordinate values
!
   xbox = xboxold * scale
   ybox = yboxold * scale
   zbox = zboxold * scale
   call lattice
   do i = 1, nbloc
      iglob = glob(i)
      x(iglob) = xoldloc(iglob) * scale
      y(iglob) = yoldloc(iglob) * scale
      z(iglob) = zoldloc(iglob) * scale
   end do
!
!     compute potential energy for positive volume change
!
   epos = energy ()
   call allreduceen(epos)
!
!     restore original box dimensions and coordinate values
!
   xbox = xboxold
   ybox = yboxold
   zbox = zboxold
   call lattice
   do i = 1, nbloc
      iglob = glob(i)
      x(iglob) = xoldloc(iglob)
      y(iglob) = yoldloc(iglob)
      z(iglob) = zoldloc(iglob)
   end do
!
!     perform deallocation of some local arrays
!
   deallocate (xoldloc)
   deallocate (yoldloc)
   deallocate (zoldloc)
!
!     get virial and finite difference values of dE/dV
!
   dedv_vir = (vir(1,1)+vir(2,2)+vir(3,3)) / (3.0d0*volbox)
   dedv_fd = (epos-eneg) / (2.0d0*delta*volbox)
   if (rank.eq.0) then
      write (iout,10)  dedv_vir
10    format (/,' dE/dV (Virial-based) :',11x,f15.6,' Kcal/mole/A**3')
      write (iout,20)  dedv_fd
20    format (' dE/dV (Finite Diff) :',12x,f15.6,' Kcal/mole/A**3')
   end if
!
!     compute analytical and finite-difference isotropic pressure
!
   pres_vir = prescon * (dble(n)*gasconst*kelvin/volbox-dedv_vir)
   pres_fd = prescon * (dble(n)*gasconst*kelvin/volbox-dedv_fd)
   if (rank.eq.0) then
      if (kelvin .eq. 0.0d0) then
         write (iout,30)  pres_vir
         write (iout,40)  pres_fd
30       format (/,' Pressure (Analytical, 0 K) :',5x,f15.3,&
         &' Atmospheres')
40       format (' Pressure (Numerical, 0 K) :',6x,f15.3,&
         &' Atmospheres')
      else
         write (iout,50)  nint(kelvin),pres_vir
         write (iout,60)  nint(kelvin),pres_fd
50       format (/,' Pressure (Analytical,',i4,' K) :',3x,f15.3,&
         &' Atmospheres')
60       format (' Pressure (Numerical,',i4,' K) :',4x,f15.3,&
         &' Atmospheres')
      end if
   end if
   return
end
!
!> @brief Applies the Monte Carlo barostat: with probability 1/voltrial,
!> attempts an isotropic box size change, accepted with the Metropolis
!> criterion.
!>
!> The volume step is uniform within plus or minus volmove; atoms are
!> scaled individually or by molecular centers of mass (volscale
!> MOLECULAR), velocities scaled inversely. The acceptance uses the
!> potential energy change, the PV work and an ideal gas estimate of the
!> kinetic energy change. Random numbers are drawn on process 0 and
!> broadcast; collective over COMM_TINKER.
!> @param[in,out] epot potential energy (kcal/mol), updated on acceptance
!> @param[in] temp instantaneous temperature (K), used unless isothermal
!> @ingroup dynamics
subroutine pmonte (epot,temp)
   use atmlst
   use atmtyp
   use atoms
   use bath
   use boxes
   use domdec
   use energi
   use group
   use inform
   use iounit
   use math
   use mdstuf
   use molcul
   use moldyn
   use units
   use usage
   use mpi
   use qmmm, only: qmmm_boxmin
   implicit none
   integer i,j,k,iglob,ierr
   integer imol1
   real*8 epot,temp,term
   real*8 energy
   real*8 kt,expterm
   real*8 third,weigh
   real*8 step,scale
   real*8 eold
   real*8 volold
   real*8 dpot,dpv,dkin
   real*8 xboxold,yboxold,zboxold
   real*8 alphaold,betaold,gammaold



   real*8, allocatable :: xold1(:)
   real*8, allocatable :: yold1(:)
   real*8, allocatable :: zold1(:)
   real*8, allocatable :: vold(:,:)
   real*8, allocatable :: molcm(:,:)
   real*8 valrand
   logical dotrial
   logical isotropic
   real*8 random
   external random
!
   if (deb_Path) write(iout,*), 'pmonte '
!
!
!
!     decide whether to attempt a box size change at this step
!
   dotrial = .false.
   if (rank.eq.0) then
      valrand = random()
   end if
   call MPI_BCAST(valrand,1,MPI_REAL8,0,COMM_TINKER,ierr)
   call MPI_BCAST(epot,1,MPI_REAL8,0,COMM_TINKER,ierr)
!
   if (valrand .lt. 1.0d0/dble(voltrial))  dotrial = .true.
!
!     set constants and decide on type of trial box size change
!
   if (dotrial) then
      third = 1.0d0 / 3.0d0
      kt = gasconst * temp
      if (isothermal)  kt = gasconst * kelvin
      isotropic = .true.
!
!     perform dynamic allocation of some local arrays
!
      allocate (xold1(n))
      allocate (yold1(n))
      allocate (zold1(n))
      allocate (vold(3,n))
!
!     save the system state prior to trial box size change
!
      xboxold = xbox
      yboxold = ybox
      zboxold = zbox
      alphaold = alpha
      betaold  = beta
      gammaold = gamma
      volold = volbox
      eold = epot
      do i = 1, nbloc
         iglob = glob(i)
         if (use(iglob)) then
            xold1(iglob) = x(iglob)
            yold1(iglob) = y(iglob)
            zold1(iglob) = z(iglob)
            vold(1,iglob) = v(1,iglob)
            vold(2,iglob) = v(2,iglob)
            vold(3,iglob) = v(3,iglob)
         end if
      end do
!
!     for the isotropic case, change the lattice lengths uniformly
!
      if (isotropic) then
         if (rank.eq.0) then
            valrand = random()
         end if
         call MPI_BCAST(valrand,1,MPI_REAL8,0,COMM_TINKER,ierr)
         step = volmove * (2.0d0*valrand-1.0d0)
         volbox = volbox + step
         scale = (volbox/volold)**third
         xbox = xbox * scale
         ybox = ybox * scale
         zbox = zbox * scale
!
!     QM/MM: a box smaller than the QM/MM callback accepts has an infinite
!     energy, the move is rejected without evaluating it
!
         if (min(xbox,ybox,zbox) .le. qmmm_boxmin) then
            volbox = volold
            xbox = xboxold
            ybox = yboxold
            zbox = zboxold
            return
         end if
         call lattice
         if (volscale .eq. 'MOLECULAR') then
!
!     move the centers of mass, summed over the atoms each rank owns
!
            allocate (molcm(6,nmol))
            molcm = 0.0d0
            do i = 1, nloc
               iglob = glob(i)
               imol1 = molcule(iglob)
               weigh = mass(iglob)
               molcm(1,imol1) = molcm(1,imol1) + x(iglob)*weigh
               molcm(2,imol1) = molcm(2,imol1) + y(iglob)*weigh
               molcm(3,imol1) = molcm(3,imol1) + z(iglob)*weigh
               molcm(4,imol1) = molcm(4,imol1) + v(1,iglob)*weigh
               molcm(5,imol1) = molcm(5,imol1) + v(2,iglob)*weigh
               molcm(6,imol1) = molcm(6,imol1) + v(3,iglob)*weigh
            end do
            call MPI_ALLREDUCE(MPI_IN_PLACE,molcm,6*nmol,MPI_REAL8,&
            &MPI_SUM,COMM_TINKER,ierr)
            do i = 1, nbloc
               iglob = glob(i)
               if (use(iglob)) then
                  imol1 = molcule(iglob)
                  term = (scale-1.0d0) / molmass(imol1)
                  x(iglob) = x(iglob) + term*molcm(1,imol1)
                  y(iglob) = y(iglob) + term*molcm(2,imol1)
                  z(iglob) = z(iglob) + term*molcm(3,imol1)
                  v(1,iglob) = v(1,iglob) - term*molcm(4,imol1)
                  v(2,iglob) = v(2,iglob) - term*molcm(5,imol1)
                  v(3,iglob) = v(3,iglob) - term*molcm(6,imol1)
               end if
            end do
            deallocate (molcm)
         else
            do i = 1, nbloc
               iglob = glob(i)
               if (use(iglob)) then
                  x(iglob) = x(iglob) * scale
                  y(iglob) = y(iglob) * scale
                  z(iglob) = z(iglob) * scale
                  v(1,iglob) = v(1,iglob) / scale
                  v(2,iglob) = v(2,iglob) / scale
                  v(3,iglob) = v(3,iglob) / scale
               end if
            end do
!            call ddpme3dnpt(scale,0)
         end if
      end if
!
!     get the potential energy and PV work changes for trial move
!
      epot = energy ()
      call allreduceen(epot)
      dpot = epot - eold
      dpv = atmsph * (volbox-volold) / prescon
!
!     estimate the kinetic energy change as an ideal gas term
!
      if (volscale .eq. 'MOLECULAR') then
         dkin = dble(nmol) * kt * log(volold/volbox)
      else
         dkin = dble(nuse) * kt * log(volold/volbox)
      end if
!
!     compute the kinetic energy change from the actual velocities;
!     scale the kinetic energy change to match virial pressure
!
!        dkin = 0.0d0
!        do i = 1, n
!           if (use(i)) then
!              term = 0.5d0 * mass(i) / convert
!              do j = 1, 3
!                 dkin = dkin + term*(v(j,i)**2-vold(j,i)**2)
!              end do
!           end if
!        end do
!        dkin = 0.907d0 * dkin
!
!     acceptance ratio from Epot change, Ekin change and PV work
!
      term = -(dpot+dpv+dkin) / kt
      expterm = exp(term)
!
!     reject the step, and restore values prior to trial change
!
      if (rank.eq.0) then
         valrand = random()
      end if
      call MPI_BCAST(valrand,1,MPI_REAL8,0,COMM_TINKER,ierr)
      if (valrand .gt. expterm) then
         epot = eold
         xbox = xboxold
         ybox = yboxold
         zbox = zboxold
         call lattice
         do i = 1, nbloc
            iglob = glob(i)
            if (use(iglob)) then
               x(iglob) = xold1(iglob)
               y(iglob) = yold1(iglob)
               z(iglob) = zold1(iglob)
               v(1,iglob) = vold(1,iglob)
               v(2,iglob) = vold(2,iglob)
               v(3,iglob) = vold(3,iglob)
            end if
         end do
         deallocate (xold1)
         deallocate (yold1)
         deallocate (zold1)
         deallocate (vold)
         return
      end if
!
!        rescale domain decomposition related stuff
!
      call ddpme3dnpt(scale,0)

!
!     perform deallocation of some local arrays
!
      deallocate (xold1)
      deallocate (yold1)
      deallocate (zold1)
      deallocate (vold)
   end if
   return
end
!
!> @brief Deforms the simulation box by the matrix tbox (the lattice
!> vectors a go to tbox a) and updates the lattice and the domain
!> decomposition (ddpme3dnptaniso).
!>
!> The new lengths are those of the deformed lattice vectors, and the
!> angles change only in a monoclinic (beta) or triclinic box. lattice puts
!> the box back in the orientation of Tinker (a along x, b in the xy
!> plane): on return, tbox is the deformation from the old to the new
!> lattice in this orientation, to be applied to the positions (and its
!> inverse transpose to the velocities). It is upper triangular, and
!> unchanged when it was.
!> @param[in] istep index of the time step
!> @param[in,out] tbox deformation of the box
!> @ingroup dynamics
subroutine deform_box(istep,tbox)
   use boxes
   use inform
   use iounit
   use math, only: radian
   implicit none
   integer, intent(in) :: istep
   real*8, intent(inout) :: tbox(3,3)
   real*8 :: lold(3,3),lnew(3,3),scale(3)
   logical :: scaling
!
   if (deb_Path) write(iout,*), 'deform_box '
!
!     the rows of lvec are the lattice vectors
!
   lold = lvec
   lnew = matmul(lold,transpose(tbox))
   scale(1) = xbox
   scale(2) = ybox
   scale(3) = zbox
   xbox = sqrt(dot_product(lnew(1,:),lnew(1,:)))
   ybox = sqrt(dot_product(lnew(2,:),lnew(2,:)))
   zbox = sqrt(dot_product(lnew(3,:),lnew(3,:)))
!
!     a scaling keeps the angles (exactly, without round-off drift)
!
   scaling = count(tbox.ne.0d0).eq.3 .and. tbox(1,1).eq.tbox(2,2)&
   &.and. tbox(1,1).eq.tbox(3,3)
   if (monoclinic .and. .not.scaling) then
      beta = radian*acos(dot_product(lnew(1,:),lnew(3,:))/(xbox*zbox))
   else if (triclinic .and. .not.scaling) then
      alpha = radian*acos(dot_product(lnew(2,:),lnew(3,:))/(ybox*zbox))
      beta = radian*acos(dot_product(lnew(1,:),lnew(3,:))/(xbox*zbox))
      gamma = radian*acos(dot_product(lnew(1,:),lnew(2,:))/(xbox*ybox))
   end if
   scale(1) = xbox/scale(1)
   scale(2) = ybox/scale(2)
   scale(3) = zbox/scale(3)
   call lattice
!
!     the deformation in Tinker's orientation: lvec = lold tbox^T
!
   call invert(3,lold)
   tbox = transpose(matmul(lold,lvec))
!
!   also rescale xbegproc, xendproc...
!
   call ddpme3dnptaniso(scale,istep)

end subroutine deform_box
