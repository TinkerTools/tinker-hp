!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##########################################################################
!     ##                                                                      ##
!     ##  module utilbaoabpi  --  blocks of the path integral BAOAB steps     ##
!     ##                                                                      ##
!     ##########################################################################
!
!
!> @file MOD_utilbaoabpi.f90
!> @brief Blocks of the path integral BAOAB integrators: kicks, AOA, bead forces, barostats.
!
!> @brief Building blocks of the path integral (PIMD) BAOAB time steps of
!> baoabpi and baoabrespapi, in the normal mode representation of the ring
!> polymer, and the force arrays and timers they share.
!>
!> literature reference for the BAOAB scheme:
!>
!> Efficient molecular dynamics using geodesic integration
!> and solvent-solute splitting B. Leimkuhler and C. Matthews,
!> Proceedings of the Royal Society A, 472: 20160138, 2016
!> @ingroup nqe
module utilbaoabpi
   implicit none

   real*8,allocatable, save::derivs(:,:,:) !< gradient of each local bead (3,nbloc,beads)
   real*8,allocatable, save::derivs_ctr(:,:,:) !< gradient of each local contracted bead
   real*8,allocatable, save::derivs_centroid(:,:) !< slow gradient on the centroid (3,nbloc)
   real*8,allocatable, save::derivsRec(:,:,:) !< reciprocal space gradient of each local bead
   real*8 :: eslow,vir_ctr(3,3) !< energy (kcal/mol) and virial of the slow part

!  PITIMER timers (s); timepush, timeinit, timereass and timesavenl are only reset
   real(8), save :: timepush=0.d0, timeinit=0.d0 !< unused timers
   real(8), save :: timereass=0.d0, timegradpi=0.d0 !< unused timer; timer of the bead gradient
   real(8), save :: timesavenl=0.d0, timecom=0.d0 !< unused timer; timer of the communications
   real(8), save :: timecontract=0d0,timegradfastpi=0.d0 !< contracted, fast gradient timers
   real(8), save :: timeobs=0d0,timeaoa=0d0 !< timers of the observables and of the AOA blocks

contains

!> @brief B block of the path integral BAOAB step: kick of the normal mode
!> velocities (eigvel) by the normal mode forces (eigforces).
!>
!> Applied to the atoms of this process's slice (nlocpi) and all the modes.
!> @param[in,out] polymer ring polymer, eigvel updated
!> @param[in] dt time step (ps)
!> @ingroup nqe
   subroutine apply_B_PI(polymer,dt)
      use beads
      use units, only: convert
      use domdec
      use atmtyp, only: mass
      implicit none
      type(POLYMER_COMM_TYPE), intent(inout) :: polymer
      real*8, intent(in) :: dt
      integer :: nu,iloc, i,k,ilocbeg

      nu=polymer%nbeads
      ilocbeg = ilocpi_beg(rank_polymer+1)
      do k=1,nu; do iloc=1,nlocpi
            i=glob(iloc+ilocbeg-1)
            polymer%eigvel(:,i,k)=polymer%eigvel(:,i,k)&
            &+dt*convert*polymer%eigforces(:,i,k)/mass(i)
         enddo; enddo

   end subroutine apply_B_PI

!> @brief A-O-A blocks of the path integral BAOAB step on the normal modes
!> of the atoms of this process's slice.
!>
!> The centroid gets a half drift, an exact Ornstein-Uhlenbeck update with
!> friction gamma_friction(1) and a half drift. The fluctuation modes get the
!> free ring polymer propagation (apply_A_fluct over dt/2, or the Cayley
!> modified apply_A_cayhalf if cay_correction), the O block with
!> gamma_friction(k), and the propagation again. With piqtb, the QTB random
!> forces (qtbdata fad) replace the white noise, the adQTB velocities vad
!> are stored if register_spectra, and QTB_update_state is called at the end.
!> @param[in,out] polymer ring polymer, eigpos and eigvel updated
!> @param[in] dt time step (ps)
!> @ingroup nqe
   subroutine apply_AOA_PI(polymer,dt)
      use atoms
      use atmtyp
      use beads
      use domdec
      use inform
      use bath
      use qtb
      use langevin, only: gamma_friction
      use units, only: boltzmann,convert
      implicit none
      TYPE(POLYMER_COMM_TYPE), intent(inout) :: polymer
      real*8, intent(in) :: dt
      integer :: i,j,k,iloc,nu
      real*8 :: dt2, a1,a2,Rn
      integer :: ilocbeg, inoise
      interface
!> @brief Interface of the external normal random number generator.
!> @return random number from the standard normal distribution
!> @ingroup utils
         function normal()
            real*8 normal
         end function
      end interface

      !! apply AOA for all beads local atoms !!
      nu=polymer%nbeads
      dt2=0.5d0*dt
      ilocbeg = ilocpi_beg(rank_polymer+1)

      !! CENTROID !!
      a1 = exp(-gamma_friction(1)*dt)
      a2 = sqrt((1.-a1**2)*boltzmann*kelvin)
      if (piqtb) then
         inoise = get_qtb_compteur()
         do iloc=1,nlocpi
            i=glob(iloc+ilocbeg-1)
            do j=1,3
               polymer%eigpos(j,i,1)=polymer%eigpos(j,i,1)&
               &+ dt2*polymer%eigvel(j,i,1)
               if(register_spectra) then
                  qtbdata(i)%vad(j,inoise,1)=real(&
                  &sqrt(a1)*polymer%eigvel(j,i,1)&
                  &+0.5*dt*qtbdata(i)%fad(j,inoise,1)&
                  &/mass(i),4)
               endif
               polymer%eigvel(j,i,1)=a1*polymer%eigvel(j,i,1)&
               &+ dt*qtbdata(i)%fad(j,inoise,1)&
               &/mass(i)
               polymer%eigpos(j,i,1)=polymer%eigpos(j,i,1)&
               &+ dt2*polymer%eigvel(j,i,1)
            enddo
         enddo
      else
         do iloc=1,nlocpi
            i=glob(iloc+ilocbeg-1)
            do j=1,3
               Rn = normal()
               polymer%eigpos(j,i,1)=polymer%eigpos(j,i,1)&
               &+ dt2*polymer%eigvel(j,i,1)
               polymer%eigvel(j,i,1)=polymer%eigvel(j,i,1)*a1&
               &+ a2*Rn/sqrt(mass(i))
               polymer%eigpos(j,i,1)=polymer%eigpos(j,i,1)&
               &+ dt2*polymer%eigvel(j,i,1)
            enddo
         enddo
      endif

      if(nu==1) return
      !! FLUCTUATION MODES !!

      if(cay_correction) then
         call apply_A_cayhalf(polymer,dt)
      else
         call apply_A_fluct(polymer,dt2)
      endif

      if (piqtb) then
         do k=2,nu
            !! BLOCK O fluctuations!!
            a1     = exp(-gamma_friction(k)*dt)
            a2 = sqrt((1.-a1**2)*boltzmann*kelvin)
            do iloc=1,nlocpi
               i=glob(iloc+ilocbeg-1)
               do j=1,3
                  if(register_spectra) then
                     qtbdata(i)%vad(j,inoise,k)=real(&
                     & sqrt(a1)*polymer%eigvel(j,i,k)&
                     &+0.5*dt*qtbdata(i)%fad(j,inoise,k)&
                     &/mass(i),4)
                  endif
                  polymer%eigvel(j,i,k)=a1*polymer%eigvel(j,i,k)&
                  &+ dt*qtbdata(i)%fad(j,inoise,k)&
                  &/mass(i)
               enddo
            enddo
         enddo
      else
         do k=2,nu
            !! BLOCK O fluctuations!!
            a1     = exp(-gamma_friction(k)*dt)
            a2 = sqrt((1.-a1**2)*boltzmann*kelvin)
            do iloc=1,nlocpi
               i=glob(iloc+ilocbeg-1)
               do j=1,3
                  Rn = normal()
                  polymer%eigvel(j,i,k)=polymer%eigvel(j,i,k)*a1&
                  &+ a2*Rn/sqrt(mass(i))
               enddo
            enddo
         enddo
      endif

      if(cay_correction) then
         call apply_A_cayhalf(polymer,dt)
      else
         call apply_A_fluct(polymer,dt2)
      endif

      if(piqtb) call QTB_update_state()

   end subroutine apply_AOA_PI

!> @brief Cayley-modified free ring polymer propagation of the fluctuation
!> modes (k from 2), with the factor \f$ 1/\sqrt{4+(\omega_k dt)^2} \f$.
!>
!> Called around the O block in place of apply_A_fluct when cay_correction.
!> @param[in,out] polymer ring polymer, eigpos and eigvel of the modes k
!>                        from 2 updated
!> @param[in] dt time step (ps)
!> @ingroup nqe
   subroutine apply_A_cayhalf(polymer,dt)
      use atoms
      use atmtyp
      use beads
      use domdec
      use inform
      use bath
      use langevin
      use units, only: boltzmann,convert
      implicit none
      TYPE(POLYMER_COMM_TYPE), intent(inout) :: polymer
      real*8, intent(in) :: dt
      integer :: i,j,k,iloc,nu
      real*8 :: eigx0,eigv0,cayfact
      integer :: ilocbeg

      nu=polymer%nbeads
      ilocbeg = ilocpi_beg(rank_polymer+1)
      !! BLOCK A fluctuations CAY CORRECTION!!
      do k=2,nu
         cayfact = sqrt(1.d0/(4.d0+(omkpi(k)*dt)**2))
         do iloc=1,nlocpi
            i=glob(iloc+ilocbeg-1)
            do j=1,3
               eigx0=polymer%eigpos(j,i,k)*cayfact
               eigv0=polymer%eigvel(j,i,k)*cayfact
               polymer%eigpos(j,i,k)=2*eigx0 + dt*eigv0
               polymer%eigvel(j,i,k)=-dt*omkpi(k)**2*eigx0+2*eigv0
            enddo
         enddo
      enddo

   end subroutine apply_A_cayhalf

!> @brief Exact free ring polymer propagation (harmonic rotation with the
!> frequency omkpi(k)) of the fluctuation modes (k from 2) over dt.
!> @param[in,out] polymer ring polymer, eigpos and eigvel of the modes k
!>                        from 2 updated
!> @param[in] dt propagation time (ps)
!> @ingroup nqe
   subroutine apply_A_fluct(polymer,dt)
      use atoms
      use atmtyp
      use beads
      use domdec
      use inform
      use bath
      use langevin
      use units, only: boltzmann,convert
      implicit none
      TYPE(POLYMER_COMM_TYPE), intent(inout) :: polymer
      real*8, intent(in) :: dt
      integer :: i,j,k,iloc,nu
      real*8 :: eigx0,eigv0
      integer :: ilocbeg

      nu=polymer%nbeads
      ilocbeg = ilocpi_beg(rank_polymer+1)
      !! BLOCK A fluctuations exact integration!!
      do k=2,nu
         do iloc=1,nlocpi
            i=glob(iloc+ilocbeg-1)
            do j=1,3
               eigx0=polymer%eigpos(j,i,k)
               eigv0=polymer%eigvel(j,i,k)
               polymer%eigpos(j,i,k)=eigx0*cos(omkpi(k)*dt)&
               &+eigv0*sin(omkpi(k)*dt)/omkpi(k)
               polymer%eigvel(j,i,k)=eigv0*cos(omkpi(k)*dt)&
               &-eigx0*sin(omkpi(k)*dt)*omkpi(k)
            enddo
         enddo
      enddo

   end subroutine apply_A_fluct

!----------------------------------------------------------------------
!       GRADIENT SUBROUTINES

!> @brief Slow (nonbonded) energy, gradient and virial at the current
!> (centroid) positions, with the bonded terms switched off.
!>
!> If only_long, only the long range part of the RESPA1 split is computed
!> (use_*long); if moreover remove_polarshort, the short range real space
!> polarization is first computed alone and subtracted (energy, virial and
!> desum, which commforcesbloc sends). With ir and on rank_polymer 0, the
!> induced dipole dipindpi is computed (compute_dipole). Colvars and PLUMED
!> are switched off during the call; with lambda dynamics delambdavpi and
!> delambdaepi are accumulated on rank_polymer 0 only (the centroid is
!> computed on every polymer process). The switches are restored on exit.
!> @param[out] epot slow potential energy (kcal/mol)
!> @param[out] derivs_ gradient (kcal/mol/Angstrom), (3,nbloc)
!> @param[out] vir_ virial (kcal/mol)
!> @param[in] only_long compute only the long range part
!> @param[in] remove_polarshort subtract the short range polarization (used
!>                              with only_long)
!> @ingroup nqe
   subroutine compute_gradslow_centroid(epot,derivs_,vir_&
   &,only_long,remove_polarshort)
      use atoms
      use beads
      use cutoff
      use deriv
      use domdec
      use energi
      use moldyn
      use potent
      use virial
      use spectra
      use polpot
#ifdef COLVARS
      use colvars
#endif
#ifdef PLUMED
      use plumed
#endif
      implicit none
      real*8, intent(inout) :: epot,vir_(3,3)
      real*8, intent(inout) :: derivs_(3,nbloc)
      logical, intent(in) :: only_long ! 0 = slow, 1 = int+slow
      logical, intent(in) :: remove_polarshort
      integer i,j
      logical save_bond,save_angle
      logical save_strbnd,save_urey
      logical save_angang,save_opbend
      logical save_opdist,save_improp
      logical save_imptor,save_tors
      logical save_pitors,save_strtor
      logical save_angtor
      logical save_tortor,save_geom
      logical save_extra
      logical save_vdw,save_charge
      logical save_mpole
      logical save_mrec
      logical save_prec,save_crec
      logical save_disprec
      logical save_disp,save_chgtrn,save_repuls
      integer save_polalg,save_tcgorder
      real*8 save_tcgomega
      logical save_tcgprec,save_tcgguess,save_tcgpeek
      real*8 epshort,virshort(3,3)
      real*8, allocatable :: derivs_short(:,:)
      real*8 diploc(3)
#ifdef COLVARS
      logical save_colvars
#endif
#ifdef PLUMED
      logical save_plumed
#endif

#ifdef COLVARS
      save_colvars = use_colvars
      use_colvars = .false.
#endif
#ifdef PLUMED
      save_plumed = lplumed
      lplumed = .false.
#endif

      derivs_(:,:)=0.0d0
!
!     save the original state of fast-evolving potentials
!
      save_bond     = use_bond
      save_angle    = use_angle
      save_strbnd   = use_strbnd
      save_urey     = use_urey
      save_angang   = use_angang
      save_opbend   = use_opbend
      save_opdist   = use_opdist
      save_improp   = use_improp
      save_imptor   = use_imptor
      save_tors     = use_tors
      save_pitors   = use_pitors
      save_strtor   = use_strtor
      save_angtor   = use_angtor
      save_tortor   = use_tortor
      save_geom     = use_geom
      save_extra    = use_extra
!
!     turn off fast-evolving valence potential energy terms
!
      use_bond      = .false.
      use_angle     = .false.
      use_strbnd    = .false.
      use_urey      = .false.
      use_angang    = .false.
      use_opbend    = .false.
      use_opdist    = .false.
      use_improp    = .false.
      use_imptor    = .false.
      use_tors      = .false.
      use_pitors    = .false.
      use_strtor    = .false.
      use_angtor    = .false.
      use_tortor    = .false.
      use_geom      = .false.
      use_extra     = .false.

      if(only_long .and. remove_polarshort) then
!     FIRST PASS TO SUBSTRACT POLAR SHORTRANGE

         save_vdw = use_vdw
         save_charge = use_charge
         save_mpole = use_mpole
         save_disp = use_disp
         save_chgtrn = use_chgtrn
         save_repuls = use_repuls

         save_crec    = use_crec
         save_mrec    = use_mrec
         save_prec    = use_prec
         save_disprec = use_disprec
         save_polalg = polalg
         save_tcgorder = tcgorder
         save_tcgprec = tcgprec
         save_tcgguess = tcgguess
         save_tcgpeek = tcgpeek
         save_tcgomega = tcgomega


!        polarization alone: its energy, gradient and virial are
!        those of the short range part subtracted below
         use_vdw = .false.
         use_charge = .false.
         use_mpole = .false.
         use_disp = .false.
         use_chgtrn = .false.
         use_repuls = .false.

         use_crec     = .false.
         use_mrec     = .false.
         use_prec     = .false.
         use_disprec  = .false.
         use_cself    = .false.
         use_mself    = .false.
         use_pself    = .false.
         use_dispself = .false.
         use_cshortreal     = .true.
         use_mpoleshortreal = .true.
         use_vdwshort       = .true.
         use_polarshortreal = .true.
         use_repulsshort = .true.
         use_dispshort = .true.
         use_dispshortreal = .true.
         use_chgtrnshort = .true.
         polalg = polalgshort
         tcgorder = tcgordershort
         tcgprec = tcgprecshort
         tcgguess = tcgguessshort
         tcgpeek = tcgpeekshort
         tcgomega = tcgomegashort


         call gradient(epshort,derivs_)

         use_vdw = save_vdw
         use_charge = save_charge
         use_mpole = save_mpole
         use_disp = save_disp
         use_chgtrn = save_chgtrn
         use_repuls = save_repuls

         use_crec   = save_crec
         use_mrec   = save_mrec
         use_prec   = save_prec
         use_disprec = save_disprec
         use_cself  = .true.
         use_mself  = .true.
         use_pself  = .true.
         use_dispself = .true.
         use_cshortreal     = .false.
         use_mpoleshortreal = .false.
         use_vdwshort       = .false.
         use_polarshortreal = .false.
         use_repulsshort = .false.
         use_dispshort = .false.
         use_dispshortreal = .false.
         use_chgtrnshort = .false.

         polalg = save_polalg
         tcgorder = save_tcgorder
         tcgprec = save_tcgprec
         tcgguess = save_tcgguess
         tcgpeek = save_tcgpeek
         tcgomega = save_tcgomega


         if (use_polar) then
           DO i=1,nbloc; do j=1,3
               derivs_(j,i) = -dep(j,i)
            ENDDO ; ENDDO
         else
           derivs_(:,1:nbloc) = 0d0
         endif
         allocate(derivs_short(3,nbloc))
         derivs_short(:,:) = derivs_(:,1:nbloc)
         epshort = ep
         virshort(:,:) = vir(:,:)
#ifdef COLVARS
!
!        the centroid is computed on every polymer process: count it once
!
         if (use_lambdadyn .and. rank_polymer==0) then
            delambdavpi = delambdavpi - delambdav
            delambdaepi = delambdaepi - delambdae
         endif
#endif

      endif

!     SECOND PASS TO ADD LONGRANGE

      if(only_long) then
         use_vdwlong   = .true.
         use_clong     = .true.
         use_mpolelong = .true.
         use_repulslong = .true.
         use_displong = .true.
         use_chgtrnlong = .true.
      endif
!
!     get energy and gradient for slow-evolving potential terms
!
      call gradient (epot,derivs_)
      vir_(:,:) = vir(:,:)
      if(ir .and. rank_polymer==0) then
         call compute_dipole(diploc,dipindpi,full_dipole)
      else
         dipindpi=0
      endif

#ifdef COLVARS
      if (use_lambdadyn .and. rank_polymer==0) then
         delambdavpi = delambdavpi + delambdav
         delambdaepi = delambdaepi + delambdae
      endif
#endif

      if(only_long .and. remove_polarshort) then
         epot = epot - epshort
         vir_(:,:) = vir_(:,:)-virshort(:,:)
!
!        commforcesbloc sends the forces of the halo atoms from desum,
!        which has to hold the subtraction too (as in gradslow1)
!
         desum(:,1:nbloc) = desum(:,1:nbloc) + derivs_short(:,1:nbloc)
         deallocate(derivs_short)
      endif


!
!     restore the original state of fast-evolving potentials
!
      use_bond      = save_bond
      use_angle     = save_angle
      use_strbnd    = save_strbnd
      use_urey      = save_urey
      use_angang    = save_angang
      use_opbend    = save_opbend
      use_opdist    = save_opdist
      use_improp    = save_improp
      use_imptor    = save_imptor
      use_tors      = save_tors
      use_pitors    = save_pitors
      use_strtor    = save_strtor
      use_angtor    = save_angtor
      use_tortor    = save_tortor
      use_geom      = save_geom
      use_extra     = save_extra

      if(only_long) then
         use_vdwlong   = .false.
         use_clong     = .false.
         use_mpolelong = .false.
         use_repulslong = .false.
         use_displong = .false.
         use_chgtrnlong = .false.
      endif

#ifdef COLVARS
      use_colvars = save_colvars
#endif
#ifdef PLUMED
      lplumed = save_plumed
#endif


   end subroutine compute_gradslow_centroid

!> @brief Energy, gradient and virial of each bead held by this process,
!> for a choice of the short (bonded), intermediate (short range
!> nonbonded) and long range parts.
!>
!> Without do_short the bonded terms are off; with neither do_long nor
!> do_int only the bonded terms are on (and load_bead uses fast mode);
!> with do_int but not do_long the reciprocal space and self terms are off
!> and the short range real space terms (use_*short, polalgshort...) are
!> used, the polarization only if compute_polar. do_long without do_int
!> is a fatal error. With do_long the reciprocal space gradient of each
!> bead is saved in derivsRec. Fills polymer%epot and polymer%vir per bead
!> and, with ir, the dipoles polymer%dip, polymer%dipind, dippi and
!> dipindpi. The switches are restored on exit.
!> @param[out] epot bead-averaged potential energy (kcal/mol)
!> @param[out] derivs_ gradient of each local bead (kcal/mol/Angstrom),
!>                     (3,nbloc,local beads)
!> @param[out] vir_ bead-averaged virial (kcal/mol)
!> @param[in,out] polymer ring polymer whose beads are evaluated
!> @param[in] do_long include the long range (reciprocal space) part
!> @param[in] do_int include the intermediate (short range nonbonded) part
!> @param[in] do_short include the bonded terms
!> @param[in] compute_polar include the polarization in the short range
!>                          nonbonded part
!> @ingroup nqe
   subroutine compute_grad_beads(epot,derivs_,vir_,polymer&
   &,do_long,do_int,do_short,compute_polar)
      use atoms
      use beads
      use cutoff
      use domdec
      use deriv
      use energi
      use polpot
      use potent
      use commstuffpi
      use virial
      use mpi
      use spectra
#ifdef COLVARS
      use colvars
#endif
#ifdef PLUMED
      use plumed
#endif
      implicit none
      real*8, intent(inout) ::  epot,vir_(3,3)
      real*8, intent(inout) :: derivs_(:,:,:)
      type(POLYMER_COMM_TYPE), intent(inout) :: polymer
      logical, intent(in) :: do_long, do_int, do_short
      logical, intent(in) :: compute_polar
      real*8 save_tcgomega
      integer i,j,k,ibead
      logical save_bond,save_angle
      logical save_strbnd,save_urey
      logical save_angang,save_opbend
      logical save_opdist,save_improp
      logical save_imptor,save_tors
      logical save_pitors,save_strtor
      logical save_angtor
      logical save_tortor,save_geom
      logical save_extra
      logical save_mrec
      logical save_prec,save_crec,save_disprec
      logical save_smdvel, save_smdfor, save_list
      logical save_polar,save_vdw,save_charge,save_mpole
      logical save_repuls,save_disp,save_chgtrn,save_solv
      integer save_polalg,save_tcgorder
      logical save_tcgprec,save_tcgguess,save_tcgpeek
#ifdef COLVARS
      logical save_colvars
#endif
#ifdef PLUMED
      logical save_plumed
#endif
      real*8 nu
      integer nbeadsproc,ibeadbeg,ibeadend
      logical :: fullpotential,bonded_only


      ibeadbeg=polymer%ibead_beg(rank_polymer+1)
      ibeadend=polymer%ibead_end(rank_polymer+1)
      nbeadsproc = ibeadend-ibeadbeg+1

      do k=1,nbeadsproc; do i=1,nbloc; do j=1,3
               derivs_(j,i,k) = 0.0d0
            enddo; enddo; enddo
      if(.not. ANY([do_short,do_int,do_long])) return

      nu=real(polymer%nbeads,8)
      fullpotential = do_short .and. do_int .and. do_long
      bonded_only=.not.(do_long.or.do_int)

      if(do_long .and. (.not. do_int)) then
         if(ranktot==0) then
            write(*,*) "ERROR: compute_grad_beads can't do "&
            &,"long range without int range"
            call fatal
         endif
      endif

      if(do_long) then
         call resetForcesRec
         if(allocated(derivsRec)) deallocate(derivsRec)
         allocate(derivsRec(3,nlocrec2,nbeadsproc))
         derivsRec(:,:,:) = 0.0d0
      endif
!
!     save the original state of fast-evolving potentials
!
#ifdef COLVARS
      save_colvars = use_colvars
      use_colvars = .false.
#endif
#ifdef PLUMED
      save_plumed = lplumed
      lplumed = .false.
#endif

      if(.not.do_short)then
         ! deactivate bonded terms
         save_bond   = use_bond
         save_angle  = use_angle
         save_strbnd = use_strbnd
         save_urey   = use_urey
         save_angang = use_angang
         save_opbend = use_opbend
         save_opdist = use_opdist
         save_improp = use_improp
         save_imptor = use_imptor
         save_tors   = use_tors
         save_pitors = use_pitors
         save_strtor = use_strtor
         save_angtor = use_angtor
         save_tortor = use_tortor
         save_geom   = use_geom
         save_extra  = use_extra
         use_bond   = .false.
         use_angle  = .false.
         use_strbnd = .false.
         use_urey   = .false.
         use_angang = .false.
         use_opbend = .false.
         use_opdist = .false.
         use_improp = .false.
         use_imptor = .false.
         use_tors   = .false.
         use_pitors = .false.
         use_strtor = .false.
         use_angtor = .false.
         use_tortor = .false.
         use_geom   = .false.
         use_extra  = .false.
      endif

      if(bonded_only) then
         ! deactivate non-bonded terms
         save_vdw = use_vdw
         save_charge = use_charge
         save_mpole = use_mpole
         save_polar = use_polar
         save_repuls = use_repuls
         save_disp   = use_disp
         save_chgtrn = use_chgtrn
         save_solv   = use_solv
         save_list = use_list
         save_smdvel = use_smd_velconst
         save_smdfor = use_smd_forconst
!
!     turn off slow-evolving nonbonded potential energy terms
!
         use_vdw = .false.
         use_charge = .false.
         use_mpole = .false.
         use_polar = .false.
         use_list = .false.
         use_solv   = .false.
         use_repuls = .false.
         use_disp   = .false.
         use_chgtrn = .false.
         use_smd_velconst = .false.
         use_smd_forconst = .false.

      elseif(do_int .and.(.not. do_long)) then
         ! deactivate long-range terms (keep short-range non-bonded)
         save_crec   = use_crec
         save_mrec   = use_mrec
         save_prec   = use_prec
         save_disprec  = use_disprec
         save_polalg = polalg
         save_tcgorder = tcgorder
         save_tcgprec  = tcgprec
         save_tcgguess = tcgguess
         save_tcgpeek  = tcgpeek
         save_tcgomega = tcgomega
         save_smdvel = use_smd_velconst
         save_smdfor = use_smd_forconst
         save_polar = use_polar
!
!       turn off fast-evolving valence potential energy terms
!
         use_crec   = .false.
         use_mrec   = .false.
         use_prec   = .false.
         use_disprec= .false.
         use_cself  = .false.
         use_mself  = .false.
         use_pself  = .false.
         use_dispself  = .false.

!        (polarization on the beads only if it is in use at all)
         use_polar  = compute_polar .and. save_polar

         use_cshortreal     = .true.
         use_mpoleshortreal = .true.
         use_vdwshort       = .true.
         use_polarshortreal = use_polar
         use_repulsshort    = .true.
         use_dispshort      = .true.
         use_dispshortreal  = .true.
         use_chgtrnshort    = .true.
         polalg     = polalgshort
         tcgorder   = tcgordershort
         tcgprec    = tcgprecshort
         tcgguess   = tcgguessshort
         tcgpeek    = tcgpeekshort
         tcgomega   = tcgomegashort
         use_smd_velconst   = .false.
         use_smd_forconst   = .false.

      endif

      epot = 0.0d0
      vir_(:,:)=0.0d0
      polymer%epot(:)=0.0d0
      if (ir) then
         polymer%dip(:,:)=0.0d0
         polymer%dipind(:,:)=0.0d0
         if(do_short) dippi=0.0d0
         if(do_long) dipindpi=0.0d0
      endif

      do k=1,nbeadsproc
         ibead = k+ibeadbeg-1
         call load_bead(polymer, ibead, fast=bonded_only)
         call gradient (polymer%epot(k),derivs_(:,:,k))
         if(do_long) call save_deriv_rec(derivsRec(:,:,k))

         if(ir) then
            if(bonded_only) then
               use_mpole = save_mpole
               use_charge = save_charge
               !if(save_mpole .and. full_dipole) call rotpole
            endif
            call compute_dipole(polymer%dip(:,k),polymer%dipind(:,k)&
            &,full_dipole.and.(.not. bonded_only))
            if(do_short) dippi=dippi+polymer%dip(:,k)/nu
            if(do_long) dipindpi=dipindpi+polymer%dipind(:,k)/nu
            if(bonded_only) then
               use_mpole=.FALSE.
               use_charge=.FALSE.
            endif
         endif

         epot = epot+polymer%epot(k)/nu
         polymer%vir(:,:,k)=vir(:,:)
         vir_(:,:)=vir_(:,:)+vir(:,:)/nu
#ifdef COLVARS
         if (use_lambdadyn .and. (.not. bonded_only)) then
            delambdavpi = delambdavpi + delambdav/nu
            delambdaepi = delambdaepi + delambdae/nu
         endif
#endif
      enddo

!
!     restore the original state of fast-evolving potentials
!
      if(.not.do_short)then
         use_bond   = save_bond
         use_angle  = save_angle
         use_strbnd = save_strbnd
         use_urey   = save_urey
         use_angang = save_angang
         use_opbend = save_opbend
         use_opdist = save_opdist
         use_improp = save_improp
         use_imptor = save_imptor
         use_tors   = save_tors
         use_pitors = save_pitors
         use_strtor = save_strtor
         use_angtor = save_angtor
         use_tortor = save_tortor
         use_geom   = save_geom
         use_extra  = save_extra
      endif

      if(bonded_only)then
         use_vdw = save_vdw
         use_charge = save_charge
         use_mpole = save_mpole
         use_polar = save_polar
         use_repuls = save_repuls
         use_disp   = save_disp
         use_chgtrn = save_chgtrn
         use_solv   = save_solv
         use_list = save_list
         use_smd_velconst = save_smdvel
         use_smd_forconst = save_smdfor

      elseif(do_int .and.(.not. do_long)) then

         use_crec   = save_crec
         use_mrec   = save_mrec
         use_prec   = save_prec
         use_disprec= save_disprec
         use_cself  = .true.
         use_mself  = .true.
         use_pself  = .true.
         use_dispself = .true.
         use_cshortreal     = .false.
         use_mpoleshortreal = .false.
         use_vdwshort       = .false.
         use_polarshortreal = .false.
         use_repulsshort = .false.
         use_dispshort = .false.
         use_dispshortreal = .false.
         use_chgtrnshort = .false.
         polalg     = save_polalg
         tcgorder   = save_tcgorder
         tcgprec    = save_tcgprec
         tcgguess   = save_tcgguess
         tcgpeek    = save_tcgpeek
         tcgomega   = save_tcgomega
         use_smd_velconst = save_smdvel
         use_smd_forconst = save_smdfor
         use_polar = save_polar
      endif

#ifdef COLVARS
      use_colvars = save_colvars
#endif
#ifdef PLUMED
      lplumed = save_plumed
#endif

   end subroutine compute_grad_beads


!> @brief Forces applied on the centroid after the bead forces: the Colvars
!> bias (colvars_run_pi) when compiled with COLVARS and use_colvars.
!> @param[in,out] polymer ring polymer, centroid forces updated
!> @ingroup nqe
   subroutine centroid_force_corrections(polymer)
#ifdef COLVARS
      use colvars
#endif
      use domdec
      use deriv
      use beads
      implicit none
      type(POLYMER_COMM_TYPE), intent(inout) :: polymer

#ifdef COLVARS
      if (use_colvars) then
         call colvars_run_pi(polymer)
      endif
#endif
   end subroutine centroid_force_corrections


#ifdef COLVARS
!> @brief Colvars step on the centroid: gather the centroid positions and
!> forces, run Colvars on rank 0, distribute its forces.
!>
!> Collective over MPI_COMM_WORLD.
!> @param[in,out] polymer ring polymer, centroid forces updated
!> @ingroup nqe
   subroutine colvars_run_pi(polymer)
      use colvars
      use domdec
      use deriv
      use beads
      implicit none
      type(POLYMER_COMM_TYPE), intent(inout) :: polymer

      call prepare_colvars_pi(polymer)

      !only the master does colvars computations
      if (ranktot.eq.0) call compute_colvars_tinker()

      call distrib_colvars_pi(polymer)

   end subroutine colvars_run_pi

!> @brief Gather on rank 0 the centroid positions of the Colvars atoms
!> (cv_pos, unwrapped with pbcwrapindex) and their bead-averaged gradient
!> (decv_tot), with the lambda derivatives for lambda dynamics and OSRW.
!>
!> Collective over MPI_COMM_WORLD (MPI_REDUCE to rank 0).
!> @param[in,out] polymer ring polymer (centroid eigpos, forces and
!>                        forces_slow read)
!> @ingroup nqe
   subroutine prepare_colvars_pi(polymer)
      use atmtyp
      use beads
      use atoms
      use boxes
      use colvars
      use deriv
      use domdec
      use mdstuf
      use moldyn
      use mpi
      use potent
      use units
      implicit none
      integer i,j,k,iglob,iloc,ilocrec,ierr,iproc
      real*8 nuinv
      real*8 shift(3)
      integer :: maxloc,nbeadslocmax,nlocproc
      type(POLYMER_COMM_TYPE), intent(inout) :: polymer

      decv     = 0d0
      decv_tot = 0d0
      cv_pos   = 0d0

      maxloc=nlocpis(nproc_polymer)
      nbeadslocmax=polymer%nbeadsloc(nproc_polymer)
      nlocproc=max(1,nloc/nproc_polymer)

      nuinv = 1.0d0/polymer%nbeads

      do i = 1, ncvatoms
         iglob = cvatoms_ids(i)
         iloc = loc(iglob)
         if (repart(iglob) /= rank) cycle
         iproc=min(nproc_polymer,int((iloc-1)/nlocproc)+1)
         if (rank_polymer/=iproc-1) cycle

         call wrap_index_shift(pbcwrapindex(:,iglob),shift)
         cv_pos(:,i) = polymer%eigpos(:,iglob,1) + shift

         do k=1,nbeads; do j=1,3
               decv_tot(j,i) = decv_tot(j,i)&
               &- (polymer%forces(j,iglob,k)&
               &+ polymer%forces_slow(j,iglob,k))*nuinv
            enddo; enddo

      end do

      if (use_lambdadyn) then
         delambdav = delambdavpi
         delambdae = delambdaepi
         delambdavpi = 0d0
         delambdaepi = 0d0
      endif
!
      if (nproctot == 1) return

      if (ranktot.eq.0) then
         call MPI_REDUCE(MPI_IN_PLACE,cv_pos,3*ncvatoms,MPI_REAL8&
         &,MPI_SUM,0,MPI_COMM_WORLD,ierr)
         call MPI_REDUCE(MPI_IN_PLACE,decv_tot,3*ncvatoms,MPI_REAL8&
         &,MPI_SUM,0,MPI_COMM_WORLD,ierr)
      else
         call MPI_REDUCE(cv_pos,cv_pos,3*ncvatoms,MPI_REAL8&
         &,MPI_SUM,0,MPI_COMM_WORLD,ierr)
         call MPI_REDUCE(decv_tot,decv_tot,3*ncvatoms,MPI_REAL8&
         &,MPI_SUM,0,MPI_COMM_WORLD,ierr)
      end if
      if (use_lambdadyn) then
         if (ranktot.eq.0) then
            call MPI_REDUCE(MPI_IN_PLACE,delambdav,1,MPI_REAL8&
            &,MPI_SUM,0,MPI_COMM_WORLD,ierr)
            call MPI_REDUCE(MPI_IN_PLACE,delambdae,1,MPI_REAL8&
            &,MPI_SUM,0,MPI_COMM_WORLD,ierr)
         else
            call MPI_REDUCE(delambdav,delambdav,1,MPI_REAL8&
            &,MPI_SUM,0,MPI_COMM_WORLD,ierr)
            call MPI_REDUCE(delambdae,delambdae,1,MPI_REAL8&
            &,MPI_SUM,0,MPI_COMM_WORLD,ierr)
         end if
      end if
      if (use_osrw) then
         if (ranktot.eq.0) then
            call MPI_REDUCE(MPI_IN_PLACE,d2edlambdav2,1,MPI_REAL8&
            &,MPI_SUM,0,MPI_COMM_WORLD,ierr)
            call MPI_REDUCE(MPI_IN_PLACE,d2edlambdae2,1,MPI_REAL8&
            &,MPI_SUM,0,MPI_COMM_WORLD,ierr)
         else
            call MPI_REDUCE(d2edlambdav2,d2edlambdav2,1,MPI_REAL8&
            &,MPI_SUM,0,MPI_COMM_WORLD,ierr)
            call MPI_REDUCE(d2edlambdae2,d2edlambdae2,1,MPI_REAL8&
            &,MPI_SUM,0,MPI_COMM_WORLD,ierr)
         end if
      end if
   end subroutine

!> @brief Broadcast the Colvars gradient decv and add it to the centroid
!> forces, with its virial in virpi.
!>
!> With lambda dynamics, lambda is broadcast and def_lambdadyn called; with
!> OSRW the bias force flambdabias times dxdelambda (dxdelambdae*dlambdaelambda
!> + dxdelambdav*dlambdavlambda) is applied to the centroid of the atoms of
!> this process's slice too. Collective over MPI_COMM_WORLD.
!> @param[in,out] polymer ring polymer, centroid eigforces updated
!> @ingroup nqe
   subroutine distrib_colvars_pi(polymer)
      use atoms
      use beads
      use colvars
      use deriv
      use domdec
      use mpi
      use mutant
      use potent
      use virial
      implicit none
      type(POLYMER_COMM_TYPE), intent(inout) :: polymer
      integer :: ibeadbeg,ibeadend,nbeadsproc,iproc
      integer :: maxloc,nbeadslocmax,nlocproc
      real*8 vxx,vxy,vxz,vyy,vyz,vzz
      integer   i,j,iglob,iloc,ierr

      ibeadbeg=polymer%ibead_beg(rank_polymer+1)
      ibeadend=polymer%ibead_end(rank_polymer+1)
      nbeadsproc = ibeadend-ibeadbeg+1

      maxloc=nlocpis(nproc_polymer)
      nbeadslocmax=polymer%nbeadsloc(nproc_polymer)
      nlocproc=max(1,nloc/nproc_polymer)
!
      call MPI_BCAST(decv,3*ncvatoms,MPI_REAL8,0,MPI_COMM_WORLD,ierr)

      if (use_lambdadyn) then
         call MPI_BCAST(lambda,1,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
         call def_lambdadyn(ranktot)
         if (use_osrw) then
            call MPI_BCAST(flambdabias,1,MPI_REAL8,0&
            &,MPI_COMM_WORLD,ierr)
!
!           bias on the centroid of the atoms of this process's slice
!           (eigforces is indexed by global atom), as in distrib_colvars
!
            do iloc = ilocpi_beg(rank_polymer+1), ilocpi_end(rank_polymer+1)
               iglob = glob(iloc)
               dxdelambda(:,iloc) = dxdelambdae(:,iloc)*dlambdaelambda +&
               &dxdelambdav(:,iloc)*dlambdavlambda
               polymer%eigforces(:,iglob,1) = polymer%eigforces(:,iglob,1)&
               &- flambdabias*dxdelambda(:,iloc)
            end do
         end if
      end if
!

      do i = 1, ncvatoms
         iglob = cvatoms_ids(i)
         iloc = loc(iglob)
         if (repart(iglob) /= rank) cycle
         iproc=min(nproc_polymer,int((iloc-1)/nlocproc)+1)
         if (rank_polymer/=iproc-1) cycle

         do j=1,3
            polymer%eigforces(j,iglob,1) = polymer%eigforces(j,iglob,1)&
            &- decv(j,i)
         enddo
!
!         add virial contribution from colvars
!
         vxx =  polymer%eigpos(1,iglob,1)*decv(1,i)
         vxy =  polymer%eigpos(2,iglob,1)*decv(1,i)
         vxz =  polymer%eigpos(3,iglob,1)*decv(1,i)
         vyy =  polymer%eigpos(2,iglob,1)*decv(2,i)
         vyz =  polymer%eigpos(3,iglob,1)*decv(2,i)
         vzz =  polymer%eigpos(3,iglob,1)*decv(3,i)
         virpi(1,1) = virpi(1,1) + vxx
         virpi(2,1) = virpi(2,1) + vxy
         virpi(3,1) = virpi(3,1) + vxz
         virpi(1,2) = virpi(1,2) + vxy
         virpi(2,2) = virpi(2,2) + vyy
         virpi(3,2) = virpi(3,2) + vyz
         virpi(1,3) = virpi(1,3) + vxz
         virpi(2,3) = virpi(2,3) + vyz
         virpi(3,3) = virpi(3,3) + vzz
      end do
   end subroutine
#endif

!-----------------------------------------------------------------------
!     BAROSTAT SUBROUTINES

!> @brief One block of the Langevin piston barostat for path integral
!> dynamics.
!>
!> 'B' kicks the piston velocities (vpiston) with the pressure presvir and
!> the stress tensor stresspi (piston_kick), 'O' applies the
!> Ornstein-Uhlenbeck update (gammapiston) and sets temppiston, both on
!> rank 0 only; 'A' broadcasts the deformation M of the positions and
!> M^{-T} of the velocities (piston_propagator), deforms the box
!> (deform_box) and transforms the centroid positions and velocities. Any
!> other block is a fatal error. 'A' is collective over MPI_COMM_WORLD.
!> @param[in,out] polymer ring polymer, centroid eigpos and eigvel scaled
!>                        in block 'A'
!> @param[in] dt time step (ps)
!> @param[in] istep step number passed to deform_box
!> @param[in] bloc block to apply: 'B', 'O' or 'A'
!> @ingroup nqe
   subroutine plangevinpi(polymer,dt,istep,bloc)
      use boxes
      use bath
      use beads
      use langevin
      use domdec
      use mpi
      use units
      implicit none
      TYPE(POLYMER_COMM_TYPE), intent(inout) :: polymer
      REAL*8, intent(in) :: dt
      integer, intent(in) :: istep
      character, intent(in) :: bloc
      integer :: iloc,ierr,i,k
      real*8 :: a1p,a2p,mats(3,3,3)
      real*8 :: normal

      SELECT CASE(bloc)
       CASE('B')
         if(ranktot>0) return
         call piston_kick(dt,presvir,stresspi)
       CASE('O')
         if(ranktot>0) return
         a1p = exp(-gammapiston*dt)
         a2p = sqrt((1-a1p**2)*boltzmann*kelvin/masspiston)
         do k = 1, npiston
            vpiston(k) = a1p*vpiston(k) + a2p*normal()
         end do
         temppiston = masspiston*sum(vpiston(1:npiston)**2)&
         &/(npiston*boltzmann)
       CASE('A')
!        mats: the deformation M, the drift (unused) and M^{-T}
         if(ranktot==0) call piston_propagator(dt,mats(:,:,1)&
         &,mats(:,:,2),mats(:,:,3))
         call MPI_BCAST(mats,27,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
         extvol = extvol*mats(1,1,1)*mats(2,2,1)*mats(3,3,1)
         call deform_box(istep,mats(:,:,1))
         DO iloc=1,nloc
            i=glob(iloc)
            polymer%eigpos(:,i,1)=matmul(mats(:,:,1),polymer%eigpos(:,i,1))
            polymer%eigvel(:,i,1)=matmul(mats(:,:,3),polymer%eigvel(:,i,1))
         ENDDO
       CASE DEFAULT
         if(ranktot==0) then
            write(*,*) 'ERROR: unknown block in plangevinpi'
            write(*,*) 'bloc = ',bloc
            call fatal
         endif
      END SELECT


   end subroutine plangevinpi

!> @brief Berendsen barostat for path integral dynamics: isotropic scaling
!> of the box and of the centroid positions and velocities.
!>
!> The scale factor is \f$ (1 + dt\,\kappa/\tau_P\,(P - P_0))^{1/3} \f$
!> with compress, taupres, presvir (broadcast from rank 0, collective over
!> MPI_COMM_WORLD) and atmsph; lattice and ddpme3dnpt follow the new box.
!> @param[in,out] polymer ring polymer, centroid eigpos and eigvel scaled
!> @param[in] dt time step (ps)
!> @param[in] istep step number passed to ddpme3dnpt
!> @ingroup nqe
   subroutine pscalepi (polymer,dt,istep)
      use atoms
      use bath
      use boxes
      use domdec
      use math
      use usage
      use beads
      use mpi
      implicit none
      TYPE(POLYMER_COMM_TYPE), intent(inout) :: polymer
      REAL*8, intent(in) :: dt
      integer, intent(in) :: istep
      integer i,iloc,ierr
      real*8 scale,third
      parameter(third = 1.0d0 / 3.0d0)
!
!     find the isotropic scale factor for constant pressure
!
      if(nproctot>1) then
         call MPI_BCAST(presvir,1,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
      endif
      scale = (1.0d0 + (dt*compress/taupres)&
      &*(presvir-atmsph))**third
!
!     modify the current periodic box dimension values
!
      xbox = xbox * scale
      ybox = ybox * scale
      zbox = zbox * scale
!
!     propagate the new box dimensions to other lattice values
!
      call lattice
!
!     couple to pressure bath via atom scaling in Cartesian space
!
      DO iloc=1,nloc
         i=glob(iloc)
         polymer%eigpos(:,i,1)=polymer%eigpos(:,i,1)*scale
         polymer%eigvel(:,i,1)=polymer%eigvel(:,i,1)/scale
      ENDDO
!
!   also rescale xbegproc, xendproc...
!
      call ddpme3dnpt(scale,istep)
!
   end subroutine pscalepi

end module utilbaoabpi

