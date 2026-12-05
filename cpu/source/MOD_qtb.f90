!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ########################################################################
!     ##                                                                    ##
!     ##  module QTB  --  parameters and arrays for Quantum Thermal Bath    ##
!     ##                                                                    ##
!     ########################################################################
!
!> @file MOD_qtb.f90
!> @brief Quantum Thermal Bath (QTB) and adaptive QTB thermostats: colored noise and adaptation.
!
!> @brief Quantum Thermal Bath thermostat, its adaptive variant (adQTB) and the
!> path integral QTB (PIQTB): colored random forces, velocity and force
!> spectra, adaptation of the frictions per atom type.
!>
!> The random force of each atom is generated segment by segment (nseg steps,
!> frequency grid omegacut and domega of module spectra) as the convolution of
!> a white noise with the kernel Htilde. The adaptive QTB (thermostat
!> ADQTB, flag adaptive_qtb) adapts the frequency dependent friction
!> of each atom type to cancel the violation of the fluctuation-dissipation
!> theorem (dFDR, from the spectra Cvv and Cvf).
!>
!> Literature references:
!> J-L Barrat and D. Rodney, J. Stat. Phys. (2011);
!> H. Dammak et al., Phys. Rev. Lett. 103, 190601 (2009).
!> @ingroup nqe
module qtb
   use spectra, only: compteur_type
   implicit none
   integer :: skipseg !< number of segments skipped (system not yet thermalized) before the
                      !< spectra are used (keyword SKIPSEG; 1 on an adQTB restart)
   real*8 :: omegasmear !< width of the smearing window of the noise kernel near omegacut
   real*8 :: gammar_min !< lower bound of the adapted frictions (gamma/10)
   real*8, allocatable :: Htilde(:,:,:) !< noise kernel in frequency space, (3*nseg,ntype,nbeads)
   real*8, allocatable :: corr_pot_ratio(:,:) !< relative correction of the kernel for the
                                              !< potential (deconvolution), (nad,nbeads)
   logical :: noQTB !< classical colored noise instead of the quantum kernel (keyword NOQTB)
   logical :: corr_pot !< correct the kernel with corr_pot_ratio (off with keyword NO_CORR_POT)
   logical :: register_spectra !< store the velocities and compute the Cvv and Cvf spectra
   logical :: qtb_thermostat=.FALSE. !< the QTB or adQTB thermostat is used (keyword THERMOSTAT)
   type(compteur_type) :: compteur !< counter of the steps in a noise segment
   type(compteur_type) :: compteur_bis !< counter of the segments between two adaptations
                                       !< (adqtb_avg_adapt)
   integer :: plan_qtb !< unused
   integer :: nloc_plan=-1 !< unused
   logical :: QTB_verbose=.FALSE. !< print QTB progress messages (keyword QTB_VERBOSE)
   logical :: piqtb !< path integral QTB (more than one bead)
!
!     adQTB specific variables
!
   character*11 :: adqtb_optimizer !< default adQTB optimizer, SIMPLE or RATIO (keyword
                                   !< ADQTB_OPTIMIZER)
   character*11,allocatable :: adqtb_optimizer_type(:) !< adQTB optimizer of each atom type
                                                      !< (keyword ADQTB_MODIFIER)

   integer :: adqtb_avg_adapt=1 !< number of segments averaged between two adaptations
                                !< (keyword ADQTB_AVG_ADAPT)
   real*8 :: adqtb_tau_avg_default !< default averaging time of the RATIO optimizer (ps,
                                   !< keyword ADQTB_TAU_AVG; 10*Tseg when not positive)
   real*8 :: adqtb_tau_adapt !< relaxation time of the adapted frictions (ps, keyword
                             !< ADQTB_TAU_ADAPT; no relaxation when not positive)
   logical :: adqtb_correct_bias !< correct the bias of the exponential averages of the RATIO
                                 !< optimizer (keyword ADQTB_BIAS_CORR)
   logical :: adqtb_win_corr !< apply the window correction to the spectra before the
                             !< adaptation (keyword ADQTB_WIN_CORR)
   real*8, allocatable :: adqtb_tau_avg(:) !< averaging time of the RATIO optimizer for each
                                           !< atom type (ps)
   real*8, allocatable :: A_gamma(:) !< adaptation speed of the SIMPLE optimizer for each atom
                                     !< type

   logical adaptive_qtb !< adapt the frictions (adQTB, THERMOSTAT ADQTB)
   real*8 :: A_gamma_default !< default adaptation speed of the SIMPLE optimizer (keyword
                             !< A_GAMMA)
   real*8 :: corr_fact_qtb(3)=1.d0 !< kinetic energy correction factor along x, y and z
   logical :: use_corr_fact_qtb !< corr_fact_qtb is fixed (keyword CORR_FACT_QTB) and not
                                !< computed from the spectra
   logical :: corr_fact_converged=.FALSE. !< corr_fact_qtb has not changed for 10 segments
   logical :: corr_pot_corr_fact=.TRUE. !< include the potential correction in the
                                        !< computation of corr_fact_qtb (off with
                                        !< keyword CORR_FACT_NO_POT)
   real*8, allocatable :: gamma_type(:,:,:) !< friction of each frequency, atom type and bead,
                                            !< (nad,ntype,nbeads)
   real*8, allocatable :: gamma_type_init(:,:,:) !< initial frictions, (nad,ntype,nbeads)
   real*8, allocatable :: mCvv_average_type(:,:,:) !< accumulated mass weighted velocity spectra
                                                   !< per atom type, (nad,ntype,nbeads)
   real*8, allocatable :: mCvv_average_sum(:,:,:) !< accumulated mass weighted velocity spectra
                                                  !< averaged over the atoms, (nad,3,nbeads)
   real*8, allocatable :: Cvf_average_type(:,:,:) !< accumulated Cvf/gamma spectra per atom
                                                  !< type, (nad,ntype,nbeads)
   real*8, allocatable :: mCvv_mean(:,:,:) !< mean mCvv over the segments of the current
                                           !< adaptation, (nad,ntype,nbeads)
   real*8, allocatable :: Cvf_mean(:,:,:) !< mean Cvf over the segments of the current
                                          !< adaptation, (nad,ntype,nbeads)
   real*8, allocatable :: dFDR_mean(:,:,:) !< mean dFDR over the segments of the current
                                           !< adaptation, (nad,ntype,nbeads)
   real*8, allocatable :: dFDR_average_type(:,:,:) !< accumulated dFDR spectra per atom type,
                                                   !< (nad,ntype,nbeads)
   integer, allocatable :: adqtb_type(:) !< adQTB type of each atom (0 for the atoms without
                                         !< atom type or with atomic number 0)
   integer, allocatable :: n_of_type(:) !< number of atoms of each adQTB type
   character*3, allocatable :: adqtb_name(:) !< atom name of each adQTB type
   integer, allocatable :: adqtb_type_map(:) !< force field atom type of each adQTB type
   integer :: ntype !< number of different adQTB types
   logical :: save_gamma_history=.FALSE. !< append the frictions to gamma_history.out at each
                                         !< adaptation (keyword GAMMA_HISTORY)

   logical :: adqtb_start_classical=.FALSE. !< start the adQTB from classical frictions
                                            !< (keyword ADQTB_START_CL)

   real*8 :: adqtb_smooth_default !< default width of the smoothing window of the spectra
                                  !< (cm-1, keyword ADQTB_SMOOTH; no smoothing when negative)
   real*8, allocatable :: adqtb_smooth_type(:) !< smoothing width for each atom type
                                               !< (internal frequency units)

   abstract interface
!> @brief Interface of the adQTB optimizers, which update gamma_type for one atom type.
!> @param[in] itype adQTB type
!> @param[in] mCvv mass weighted velocity spectrum, (nad,nbeads)
!> @param[in] Cvf velocity-force cross spectrum, (nad,nbeads)
!> @param[in] dFDR deviation from the fluctuation-dissipation relation, (nad,nbeads)
!> @param[in] qtb_therm still in the thermalization segments
!> @ingroup nqe
      subroutine qtb_optimizer_type(itype,mCvv,Cvf,dFDR&
      &,qtb_therm)
         implicit none
         integer, intent(in) :: itype
         real*8, intent(in) :: dFDR(:,:)
         real*8, intent(in) :: mCvv(:,:),Cvf(:,:)
         logical,intent(in) :: qtb_therm
      end subroutine qtb_optimizer_type
   end interface


!> @brief QTB data of one atom: white noise, random force and stored velocities.
   type qtbdat_t
      real, allocatable :: noise(:,:,:) !< white noise of the last two segments, (3,2*nseg,nbeads)
      real, allocatable :: fad(:,:,:) !< colored random force of the current segment,
                                      !< (3,nseg,nbeads)
      real, allocatable :: vad(:,:,:) !< velocities of the current segment, with
                                      !< register_spectra, (3,nseg,nbeads)
!        logical, allocatable :: proc_has_data(:)
!        logical :: currently_loc
   end type

!> @brief Pointer to an adQTB optimizer.
   type qtbopt_t
      procedure(qtb_optimizer_type), pointer, nopass :: p !< the optimizer
   end type

   type(qtbdat_t), allocatable :: qtbdata(:) !< QTB data of each atom (global numbering)
   logical, allocatable :: qtbdata_allocated(:) !< qtbdata of the atom is allocated here
   type(qtbopt_t), allocatable :: adapt_gamma(:) !< optimizer of each adQTB type (rank 0)

   save
   private
   public :: qtbinit,qtbrandom&
   &,adaptive_qtb&
   &, A_gamma_default, noQTB, corr_pot, skipseg&
   &, corr_fact_qtb, register_spectra&
   &,save_gamma_history, qtb_thermostat&
   &,reassignqtb&
   &, use_corr_fact_qtb&
   &,adqtb_start_classical&
   &,adqtb_optimizer,adqtb_correct_bias&
   &,adqtb_tau_avg_default, adqtb_tau_adapt&
   &,adqtb_avg_adapt&
   &,adqtb_smooth_default&
   &,qtbdata, QTB_update_state&
   &,adqtb_win_corr,corr_pot_corr_fact&
   &,get_qtb_compteur, piqtb,QTB_verbose


contains
!> @brief Initializes the QTB: reads the keywords, the spectra grid, the adQTB types, the
!> potential correction, the frictions, the noise kernel and the first colored noise.
!>
!> Reads corr_pot.dat (or builds it with generate_corr_pot when it does not match the
!> current Tseg, gamma, omegacut, temperature and number of beads),
!> gamma_restart.out for an adQTB restart and corr_fact_qtb_restart.out. With PIQTB
!> the frictions of the internal modes are \f$ \sqrt{\gamma^2+(\lambda\,\omega_k)^2} \f$
!> (lambda_trpmd). The piston of the barostat is switched off until corr_fact_qtb has
!> been computed once. Stops when omegacut is not below \f$ \pi/dt \f$.
!> @param[in] dt_inner innermost integration time step (ps): dt/dinter/dshort for the
!>                     multi-timestep integrators, used for the noise and the spectra
!> @ingroup nqe
   subroutine qtbinit(dt_inner)
      use spectra
      use atmtyp
      use atoms
      use bath
      use beads
      use domdec
      use langevin
      use math
      use moldyn
      use sizes
      use usage
      use units
      use iounit
      use mpi
      implicit none
      real*8, intent(in) :: dt_inner
      integer i,j,k,iglob,ibead,uu,nword,ierr
      character*1024 :: header
      real*8 :: freq
      logical :: adqtb_restart,corr_pot_found
      real*8 :: Tseg_file, gamma_file, omegacut_file,omega,kelvin_file
      integer :: nbeads_file
      integer, allocatable :: tmp(:)
      character :: bufchar
      logical :: corr_fact_restart
      character*11 :: opttype

      interface
         !> @brief Normal deviate (interface to the external function normal of random.f90).
         !> @return random number of zero mean and unit variance
         !> @ingroup utils
         function normal ()
            real*8 normal
         end function
      end interface

      call read_qtb_keys()

!
!     the adaptation and the estimate of the kinetic energy correction
!     (unless CORR_FACT_QTB sets it; 1 with NOQTB and with PI-QTB) use the
!     spectra of the velocities
!
      if (adaptive_qtb) register_spectra=.TRUE.
      if (.not.(use_corr_fact_qtb .or. noQTB .or. nbeads.gt.1))&
      &register_spectra=.TRUE.
      call initialize_spectra(dt_inner)
!
!     the kernel and the spectra are sampled up to omegacut, which
!     has to stay below the Nyquist frequency of the noise
!
      if (omegacut.ge.pi/dt_spec) then
         if (ranktot.eq.0) write(iout,'(a,f9.1,a,f9.1,a)')&
         &' QTB: omegacut (',omegacut*cm1,' cm-1) must be below'&
         &//' pi/dt (',pi/dt_spec*cm1,' cm-1)'
         call fatal_all
      end if

      if(allocated(gamma_friction)) then
         deallocate(gamma_friction)
      endif
      allocate(gamma_friction(nbeads))
      gamma_friction(:)=gamma


      piqtb=nbeads>1
      call set_kubo(piqtb)
      if(noQTB) kubo=.FALSE.
      if(piqtb) then
         adqtb_start_classical=.FALSE.
         if(ranktot==0 .and. omegacut <= 1.5*omkpi(nbeads)) then
            write(*,*) "Warning: omegacut should be larger than",&
            &" 1.5*omkpi(nbeads)=",1.5*omkpi(nbeads)*cm1," cm-1"
         endif
         if(default_lambda_trpmd) lambda_trpmd=0.2d0
         do k=2,nbeads
            gamma_friction(k)=sqrt(gamma**2 + (lambda_trpmd*omkpi(k))**2)
         enddo
      endif

      call compteur%initialize(nseg,startsavespec)
      call compteur_bis%initialize(adqtb_avg_adapt,1)

      if(ranktot==0) write(*,'(A,I6,A,f5.3,A)')&
      &"Initializing QTB with nseg=",nseg&
      &," , dt=",dt_spec*1000.d0," fs"
      omegasmear = pi/dt_inner/100.
      if(adqtb_tau_avg_default<=0) then
         adqtb_tau_avg_default=10*Tseg
      endif
!
!     perform dynamic allocation of some pointer arrays
!
      allocate(qtbdata(n))
      allocate(qtbdata_allocated(n))
      do i=1,n
         qtbdata_allocated(i)=.FALSE.
!        qtbdata(i)%currently_loc=.FALSE.
      enddo

      do i=1,nloc
         iglob=glob(i)
         call allocate_qtbdata(iglob)
!        qtbdata(iglob)%currently_loc=.TRUE.
      enddo


!      if (allocated(repartnoise)) deallocate (repartnoise)
!      allocate(repartnoise(n))

!
!     Order the atom type for the adQTB
!
      allocate(n_of_type(maxtyp))
      allocate(adqtb_type(n))
      adqtb_type(:)=0
      n_of_type(:)=0
      do i=1,n
         k=type(i)
         if((k.gt.0).and.(atomic(i)/=0)) then
            n_of_type(k)=n_of_type(k)+1
         endif
      enddo
      allocate(tmp(maxtyp))
      ntype=0
      do k=1,maxtyp
         if((n_of_type(k)>0)) then
            ntype=ntype+1
            tmp(k)=ntype
         endif
      enddo
      allocate(adqtb_name(ntype))
      allocate(adqtb_type_map(ntype))
      deallocate(n_of_type)
      allocate(n_of_type(ntype))
      adqtb_name(:) = '   '
      adqtb_type_map = -1
      n_of_type(:) = 0
      do i=1,n
         k = type(i)
         if((k.gt.0).and.(atomic(i)/=0)) then
            adqtb_type(i)=tmp(k)
            adqtb_type_map(tmp(k))=type(i)
            adqtb_name(tmp(k))=name(i)
            n_of_type(tmp(k))=n_of_type(tmp(k))+1
         endif
      enddo
      if(ranktot==0)&
      &write(0,*) "Number of adQTB types:",ntype

      if(ranktot==0 .AND. use_corr_fact_qtb) then
         write(*,*) 'WARNING - Using Kinetic correction'
         write(*,*) 'corr_fact_qtb=', corr_fact_qtb(1)
      endif
!
!
!         Potential correction
!
      allocate(corr_pot_ratio(nad,nbeads))
      corr_pot_ratio(:,:)=0d0
      if(corr_pot) then
         if(ranktot==0) write(*,*)&
         &'WARNING -  Using potential correction'
         inquire (file='corr_pot.dat', exist=corr_pot_found)
         if (corr_pot_found) then
!
!           the correction depends on the segment length, the
!           friction, the cutoff frequency, the temperature and the
!           number of beads (files without the last two are rebuilt)
!
            open(newunit=uu,file='corr_pot.dat')
            read(uu,*,err=5,end=5) bufchar,Tseg_file,gamma_file&
            &,omegacut_file,kelvin_file,nbeads_file
            goto 6
5           corr_pot_found=.FALSE.
6           continue
            if (corr_pot_found) corr_pot_found =&
            &same(Tseg_file,Tseg) .and. same(gamma_file,gamma)&
            &.and. same(omegacut_file,omegacut)&
            &.and. same(kelvin_file,kelvin) .and. nbeads_file.eq.nbeads
            if (corr_pot_found) then
               do i=1,nad
                  read(uu,*) omega,corr_pot_ratio(i,:)
               enddo
            endif
            close(uu)
         endif
!        every process has read the file before it is rewritten
         call MPI_BARRIER(comm_universe,ierr)
         if(.NOT.corr_pot_found) then
            call generate_corr_pot()
         endif
      endif
!
!     Initialize gammar
!
      allocate(gamma_type(nad,ntype,nbeads))
      allocate(gamma_type_init(nad,ntype,nbeads))
!
!     only the adaptive QTB restarts from the adapted frictions
!
      adqtb_restart=.false.
      if (adaptive_qtb) inquire (file='gamma_restart.out'&
      &, exist=adqtb_restart)
      if (adqtb_restart) then
         if(ranktot==0)&
         &write(*,*) "Using gamma_restart.out to initialize QTB"
         ! read gamma restart file
         open(newunit=uu, file='gamma_restart.out')
         read(uu,'(a)',err=10,end=10) header
         nword=0
         do i=1,len_trim(header)
            if (header(i:i).ne.' ' .and. (i.eq.1 .or.&
            &header(max(1,i-1):max(1,i-1)).eq.' ')) nword=nword+1
         enddo
         if (nword.ne.1+ntype*nbeads) goto 10
         do j=1,nad
            read(uu,*,err=10,end=10) freq,gamma_type_init(j,:,:)
         enddo
         if (abs(freq-(nad-1)*domega*cm1).gt.1d-3*max(1d0,freq)) goto 10
!        and no more frequencies
         read(uu,*,err=15,end=15) freq
         goto 10
15       close(uu)
      else
         ! initialize gamma_type to gamma
         do k=1,nbeads
            gamma_type_init(:,:,k)=gamma_friction(k)
         enddo
         if(adqtb_start_classical .and. (.not. noQTB)) then
            if(ranktot==0)&
            &write(*,*) "adQTB start classical"
            do i=1,nad
               gamma_type_init(i,:,:)=gamma_type_init(i,:,:)*kubo_fact(i)
            enddo
         endif
      endif
      gamma_type = gamma_type_init
      goto 20
10    if (ranktot.eq.0) write(iout,'(a,i6,a,i4,a)') ' QTB:'&
      &//' gamma_restart.out does not hold the frictions of',nad&
      &,' frequencies up to omegacut for',ntype,' types'
      call fatal_all
20    continue

      if (piqtb) then
         !!! TEMPORARY
         use_corr_fact_qtb=.TRUE.
         corr_fact_qtb(:)=1.d0
         corr_fact_converged=.TRUE.
      endif
      if(.not.use_corr_fact_qtb) then
         inquire (file='corr_fact_qtb_restart.out'&
         &, exist=corr_fact_restart)
         if (corr_fact_restart) then
            open(newunit=uu, file='corr_fact_qtb_restart.out')
            read(uu,*) corr_fact_qtb, corr_fact_converged
            close(uu)
         endif
      endif

!
!     Kernel creation
!
      allocate(Htilde(3*nseg,ntype,nbeads))
      call adHnoise(.TRUE.)
!
!     Generate colored noise
!
      do i=1,nloc
         iglob = glob(i)
         do ibead=1,nbeads;do k=1,2*nseg; do j=1,3
                  qtbdata(iglob)%noise(j,k,ibead)=normal()
               enddo; enddo;enddo
      enddo
      call convolseg()
!
!     Initialisation for adQTB-r
!
      if (adaptive_qtb) then
         call initialize_adaptation_parameters()
         gammar_min = gamma/10.
         if (adqtb_restart) then
            skipseg=1
         endif

         if(rank==0) then
            allocate(adapt_gamma(ntype))
            do i=1,ntype
               opttype = adqtb_optimizer_type(adqtb_type_map(i))
               SELECT CASE(opttype)
                CASE("SIMPLE")
                  !write(0,*) "SIMPLE adQTB optimizer"
                  adapt_gamma(i)%p => adapt_gamma_simple
                CASE("RATIO")
                  adapt_gamma(i)%p => adapt_gamma_ratio
                CASE DEFAULT
                  write(0,*) "Error: unknown adqtb optimizer "&
                  &//opttype
                  call fatal
               END SELECT
            enddo
         endif
      endif

      if (register_spectra) then
         allocate(mCvv_average_type(nad,ntype,nbeads))
         allocate(mCvv_average_sum(nad,3,nbeads))
         allocate(Cvf_average_type(nad,ntype,nbeads))
         allocate(dFDR_average_type(nad,ntype,nbeads))
         allocate(mCvv_mean(nad,ntype,nbeads))
         allocate(Cvf_mean(nad,ntype,nbeads))
         allocate(dFDR_mean(nad,ntype,nbeads))
         mCvv_mean=0.d0
         Cvf_mean=0.d0
         dFDR_mean=0.d0
         if(skipseg>compteur%startsave) compteur%startsave=skipseg
      endif

      isobaric_save=isobaric
      use_piston_save=use_piston
      if(register_spectra .AND. (.NOT.&
      &(noQTB .OR. corr_fact_restart .OR.&
      &use_corr_fact_qtb .OR. corr_fact_converged ))) then
         ! WAIT FOR corr_fact_qtb TO BE COMPUTED TO ACTIVATE PISTON
         isobaric=.FALSE.
         use_piston=.FALSE.
         if(ranktot==0 .and. isobaric_save) then
            write(*,*) "Warning: QTB piston deactivated until "&
            &//"corr_fact_qtb is computed for the first time (at "&
            &,real(Tseg)," ps)"
         endif
      endif

   contains

!> @brief Tests whether two values are equal up to the precision of the corr_pot.dat format.
!> @param[in] a first value
!> @param[in] b second value
!> @return true when \f$ |a-b| \le 10^{-6} \max(|a|,|b|) \f$
!> @ingroup nqe
      logical function same(a,b)
      real*8, intent(in) :: a,b
      same = abs(a-b) .le. 1d-6*max(abs(a),abs(b))
      end function same

   end subroutine qtbinit

!> @brief Sets the default QTB options and reads the QTB and adQTB keywords of the keyfile.
!>
!> Keywords: A_GAMMA, SKIPSEG, NOQTB, GAMMA_HISTORY, QTB_VERBOSE, CORR_FACT_QTB,
!> CORR_FACT_NO_POT, NO_CORR_POT, REGISTER_SPECTRA, ADQTB_OPTIMIZER, ADQTB_START_CL,
!> ADQTB_TAU_AVG, ADQTB_TAU_ADAPT, ADQTB_BIAS_CORR, ADQTB_AVG_ADAPT, ADQTB_WIN_CORR,
!> ADQTB_SMOOTH, PIQTB_CL_CENTROID, PIQTB_BRIEUC. Prints a warning for a keyword whose
!> value cannot be read.
!> @ingroup nqe
   subroutine read_qtb_keys()
      use keys
      use domdec
      use spectra
      implicit none
      character*20  :: keyword
      character*240 :: record
      character*240 :: string
      character*240 :: xyzfile
      integer :: next,i, ios
      qtb_verbose=.FALSE.

      A_gamma_default=0.5
      adqtb_start_classical=.false.
      skipseg=3
      register_spectra=.false.
      save_gamma_history=.FALSE.

      piqtb_classical_centroid=.FALSE.
      brieuc_piqtb=.FALSE.

      noQTB=.FALSE.

      corr_pot=.true.
      corr_pot_corr_fact=.TRUE.
      corr_fact_qtb=1.0d0
      use_corr_fact_qtb=.FALSE.

      adqtb_optimizer="SIMPLE"
      adqtb_tau_avg_default=-1.
      adqtb_tau_adapt=-1.
      adqtb_correct_bias=.FALSE.
      adqtb_win_corr=.FALSE.
      adqtb_avg_adapt=1
      adqtb_smooth_default=-1

      do i = 1, nkey
         ios = 0
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         string = record(next:240)

         select case (trim(keyword))
          case ('A_GAMMA')
            read (string,*, iostat=ios) a_gamma_default
          case ('SKIPSEG')
            read (string,*, iostat=ios) skipseg
          case ('NOQTB')
            noQTB = .true.
          case ('GAMMA_HISTORY')
            save_gamma_history = .true.
          case ('QTB_VERBOSE')
            QTB_verbose=.TRUE.
          case ('CORR_FACT_QTB')
            read (string,*, iostat=ios) corr_fact_qtb(1)
            corr_fact_qtb(:)=corr_fact_qtb(1)
            use_corr_fact_qtb=.TRUE.
          case ('CORR_FACT_NO_POT')
            corr_pot_corr_fact=.FALSE.
          case ('NO_CORR_POT')
            corr_pot = .false.
          case ('REGISTER_SPECTRA')
            register_spectra = .true.
          case ('ADQTB_OPTIMIZER')
            call getword (record,adqtb_optimizer,next)
            call upcase (adqtb_optimizer)
          case ('ADQTB_START_CL')
            adqtb_start_classical = .true.
          case ('ADQTB_TAU_AVG')
            read (string,*, iostat=ios) adqtb_tau_avg_default
          case ('ADQTB_TAU_ADAPT')
            read (string,*, iostat=ios) adqtb_tau_adapt
          case ('ADQTB_BIAS_CORR')
            adqtb_correct_bias=.TRUE.
          case ('ADQTB_AVG_ADAPT')
            read (string,*, iostat=ios) adqtb_avg_adapt
          case ('ADQTB_WIN_CORR')
            adqtb_win_corr=.TRUE.
          case ('ADQTB_SMOOTH')
            read (string,*, iostat=ios) adqtb_smooth_default
          case ('PIQTB_CL_CENTROID')
            piqtb_classical_centroid=.TRUE.
          case ('PIQTB_BRIEUC')
            brieuc_piqtb=.TRUE.
         end select

         if (ios /= 0) then
            write(*,*) "Warning: keyword ",trim(keyword)&
            &," not correctly read!"
         endif
      end do

   end subroutine read_qtb_keys


!> @brief Sets the adQTB optimizer and its parameters for each atom type.
!>
!> Starts from the defaults (adqtb_optimizer, A_gamma_default, adqtb_tau_avg_default,
!> adqtb_smooth_default) and applies the keywords ADQTB_MODIFIER (atom type, optimizer
!> SIMPLE or RATIO, A_gamma or averaging time, smoothing width). The smoothing widths
!> are converted from cm-1. Stops on an unknown optimizer or a wrong keyword.
!> @ingroup nqe
   subroutine initialize_adaptation_parameters()
      use keys
      use units
      implicit none
      integer :: i,k
      character*20 keyword
      character*240 dynfile
      character*240 record
      character*240 string
      character*11 opttype
      real*8 :: tmp,smooth
      integer next,ios

      allocate(A_gamma(maxtyp))
      allocate(adqtb_tau_avg(maxtyp))
      allocate(adqtb_smooth_type(maxtyp))
      allocate(adqtb_optimizer_type(maxtyp))
      adqtb_smooth_type(:)=adqtb_smooth_default
      A_gamma(:)=A_gamma_default
      adqtb_tau_avg(:)=adqtb_tau_avg_default
      adqtb_optimizer_type(:)=adqtb_optimizer

      do i = 1, nkey
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         string = record(next:240)

         if (keyword(1:15) .eq. 'ADQTB_MODIFIER ') then
            smooth=-1
            tmp=-1
            read(string,*,iostat=ios) k,opttype,tmp,smooth

            if(ios/=0) then
               write(*,*) "Error: ADQTB_MODIFIER keyword is not",&
               &" properly defined"
               call fatal
            endif

            if (smooth<0.d0) smooth=adqtb_smooth_default

            call upcase(opttype)
            if (opttype=="RATIO") then
               if (tmp<0.d0) tmp=adqtb_tau_avg_default
               adqtb_tau_avg(k)=tmp
            elseif (opttype=="SIMPLE") then
               if (tmp<0.d0) tmp=A_gamma_default
               A_gamma(k)=tmp
            else
               write(*,*) "Error: unknown adqtb optimizer ",opttype
               call fatal
            endif
            adqtb_optimizer_type(k)=opttype

            write(*,*) "ADQTB_MODIFIER"&
            &,k,opttype,tmp,smooth
         endif

      enddo

      adqtb_smooth_type(:)=adqtb_smooth_type(:)/cm1

   end subroutine initialize_adaptation_parameters

!> @brief Allocates the QTB data (noise, random force and, with register_spectra,
!> velocities) of one atom.
!> @param[in] iglob global index of the atom
!> @ingroup nqe
   subroutine allocate_qtbdata(iglob)
      use domdec
      use spectra
      use beads
      implicit none
      integer, intent(in) :: iglob

      allocate(qtbdata(iglob)%noise(3,2*nseg,nbeads))
      allocate(qtbdata(iglob)%fad(3,nseg,nbeads))
      if(register_spectra) then
         allocate(qtbdata(iglob)%vad(3,nseg,nbeads))
         qtbdata(iglob)%vad(:,:,:)=0.
      endif
!        allocate(qtbdata(iglob)%proc_has_data(nproc))
!        qtbdata(iglob)%proc_has_data(:)=.FALSE.
!        qtbdata(iglob)%proc_has_data(rank+1)=.TRUE.
      qtbdata_allocated(iglob)=.TRUE.

   end subroutine allocate_qtbdata

!> @brief Deallocates the QTB data of one atom.
!> @param[in] iglob global index of the atom
!> @ingroup nqe
   subroutine deallocate_qtbdata(iglob)
      implicit none
      integer, intent(in) :: iglob

      if(register_spectra) then
         deallocate(qtbdata(iglob)%vad)
      endif
      deallocate(qtbdata(iglob)%noise)
      deallocate(qtbdata(iglob)%fad)
!        deallocate(qtbdata(iglob)%proc_has_data)
      qtbdata_allocated(iglob)=.FALSE.

   end subroutine deallocate_qtbdata

!> @brief Computes the kernel used to generate the colored noise (fills Htilde).
!>
!> With NOQTB the kernel is classical (equipartition of the energy); otherwise it is
!> the quantum kernel QTB_kernel times \f$ k_B T \f$, cut smoothly at omegacut by a
!> Fermi function of width omegasmear, scaled by gamma_type/gamma and by the potential
!> correction. Both include the correction of the BAOAB discretization of the O step.
!> @param[in] write_kernel write the PIQTB kernel to PIQTB_kernel.out (PIQTB only)
!> @ingroup nqe
   subroutine adHnoise(write_kernel)
      use spectra
      use atmtyp
      use atoms
      use bath
      use beads
      use domdec
      use langevin
      use math
      use mdstuf
      use moldyn
      use usage
      use units
      use mpi
      implicit none
      logical, intent(in) :: write_kernel
      integer :: i,k,ibead,uu
      real*8 :: C_omega   !sinus cardinal
      real*8 :: f_omega   !smooth cutoff (Fermi function)
      real*8 :: theta_tilde
      real*8 :: h
      real*8 :: omega
      real*8 :: t,u
      real*8 :: g_ratio, gammak

      if(noQTB) then
         !classical kernel (equipartition of energy), with the
         !correction of the BAOAB discretization of the O step
         do ibead=1,nbeads
            gammak=gamma_friction(ibead)
            do k=1,(3*nseg)/2
               omega=(k-1)*domega
               C_omega=(1-2*exp(-gammak*dt_spec)*cos(omega*dt_spec)&
               &+exp(-2*gammak*dt_spec)&
               &)/((gammak**2+omega**2)*dt_spec**2)
               Htilde(k,:,ibead)=sqrt(boltzmann*kelvin*C_omega)
               if (k.gt.1) Htilde(3*nseg-k+2,:,ibead)=Htilde(k,:,ibead)
            enddo
            Htilde((3*nseg)/2+1,:,ibead)=0.
         enddo
      else
         Htilde(:,:,:)=0.
         !quantum kernel (Energy propto Theta(omega,kT))
         do ibead=1,nbeads; do i=1,ntype
               !zero frequency term (theta = kT), with the same
               !corrections as the others
               gammak=gamma_friction(ibead)
               C_omega=(1-exp(-gammak*dt_spec))**2/(gammak*dt_spec)**2
               f_omega=1.0d0/(1.0d0+exp(-omegacut/omegasmear))
               Htilde(1,i,ibead)=sqrt(boltzmann*kelvin*f_omega*C_omega&
               &*gamma_type(1,i,ibead)/gammak&
               &*(1.0d0+corr_pot_ratio(1,ibead)))
               do k=2,(3*nseg)/2
                  omega=(k-1)*domega
                  theta_tilde=QTB_kernel(omega,piqtb,ibead)*boltzmann*kelvin
                  C_omega=(1-2*exp(-gammak*dt_spec)*cos(omega*dt_spec)&
                  &+exp(-2*gammak*dt_spec)&
                  &)/((gammak**2+omega**2)*dt_spec**2)
                  f_omega=1.0d0/(1.0d0+exp((omega-omegacut)/omegasmear))
                  g_ratio=1.d0
                  if(k.le.nad) then
                     g_ratio=gamma_type(k,i,ibead)/gammak&
                     &*(1.0d0+corr_pot_ratio(k,ibead))
                  endif
                  Htilde(k,i,ibead)=sqrt(abs(&
                  &theta_tilde*f_omega*C_omega*g_ratio))
                  Htilde(3*nseg-k+2,i,ibead)=Htilde(k,i,ibead)  !symmetrize kernel
               enddo
            enddo; enddo
      endif

      if (write_kernel) then
         if(piqtb) then
            open(newunit=uu,file="PIQTB_kernel.out")
            do k=2,nad
               omega=(k-1)*domega
               f_omega=1.0d0/(1.0d0+exp((omega-omegacut)/omegasmear))
               write(uu,'(f17.4)',advance="no") omega*cm1
               do ibead=1,nbeads
                  theta_tilde=QTB_kernel(omega,piqtb,ibead)
                  write(uu,'(f17.4)',advance="no") theta_tilde*f_omega
               enddo
               write(uu,*)
            enddo
            close(uu)
         endif
      endif


   end subroutine adHnoise

!> @brief Generates the colored random force of the next segment by a convolution
!> between the white noise and the kernel Htilde.
!>
!> The noise of the last segment is shifted, a fresh white noise segment is drawn, and
!> the product with Htilde is done in Fourier space. Atoms of adQTB type 0 get no
!> force. With PIQTB the forces are then exchanged by broadcast_piqtb_noise.
!> @ingroup nqe
   subroutine convolseg()
      use atmtyp
      use atoms
      use bath
      use beads
      use domdec
      use langevin
      use math
      use mdstuf
      use moldyn
      use usage
      use units
      use mpi
      use spectra
      implicit none
      integer :: i,j,k,nloc_,ibegbeg,iendend, ibead
      integer :: iglob
      complex(FFT1D_s), allocatable :: s_fft(:),workfft(:)
      interface
         !> @brief Normal deviate (interface to the external function normal of random.f90).
         !> @return random number of zero mean and unit variance
         !> @ingroup utils
         function normal ()
            real*8 normal
         end function
      end interface

      allocate(s_fft(3*nseg),workfft(3*nseg))

      if(ranktot==0 .and. QTB_verbose)&
      &write(*,*) "--- Generating new colored noise segment ---"

      if(piqtb) then
         ibegbeg=ilocpi_beg(rank_polymer+1)
         iendend=ilocpi_end(rank_polymer+1)
      else
         ibegbeg=1
         iendend=nloc
      endif


      do ibead=1,nbeads
         do i=ibegbeg,iendend; iglob=glob(i); do j=1,3
               do k=1,nseg
                  !COPY THE LAST SEGMENTS INTO TEMP ARRAY
                  s_fft(k)=cmplx(qtbdata(iglob)%noise(j,k,ibead)&
                  &,0.,kind=FFT1D_s)
                  s_fft(k+nseg)=cmplx(qtbdata(iglob)%noise(j,k+nseg,ibead)&
                  &,0.,kind=FFT1D_s)
                  !SHIFT THE LAST SEGMENT
                  qtbdata(iglob)%noise(j,k,ibead)&
                  &=qtbdata(iglob)%noise(j,k+nseg,ibead)
                  !GENERATE FRESH NOISE FOR THE NEXT SEGMENT
                  qtbdata(iglob)%noise(j,k+nseg,ibead)=normal()
                  !COPY THE NEW SEGMENT INTO TEMP ARRAY
                  s_fft(k+2*nseg)=cmplx(qtbdata(iglob)%noise(j,k+nseg,ibead)&
                  &,0.,kind=FFT1D_s)
               enddo
               !FOURIER TRANSFORM => to frequency
               call SPCFFT(s_fft,3*nseg,-1,workfft)
               !MULTIPLY THE NOISE BY THE KERNEL IN FOURIER SPACE
               !(NO NOISE ON THE ATOMS WITHOUT TYPE)
               if (adqtb_type(iglob).eq.0) then
                  qtbdata(iglob)%fad(j,:,ibead)=0.
                  cycle
               endif
               s_fft(:)=s_fft(:)*Htilde(:,adqtb_type(iglob),ibead)
               !INV FOURIER TRANSFORM => back to time
               call SPCFFT(s_fft,3*nseg,1,workfft)
               !STORE THE RANDOM FORCE
               qtbdata(iglob)%fad(j,:,ibead)=&
               &real(s_fft(nseg+1:2*nseg))/(3*nseg)&
               &*sqrt(2.d0*mass(iglob)*gamma_friction(ibead)/dt_spec)
            enddo ; enddo
      enddo

      deallocate(s_fft)

      if (piqtb) call broadcast_piqtb_noise()

!      !UPDATE NOISE REPARTITION
!      if(nproc>1) then
!        repartnoise(:) = 0
!        do i=1,nloc
!          repartnoise(glob(i)) = rank
!        enddo
!        call MPI_BARRIER(COMM_TINKER,ierr)
!        call MPI_ALLREDUCE(MPI_IN_PLACE,repartnoise,n,MPI_INT,MPI_SUM,
!     $   COMM_TINKER,ierr)
!      endif

   end subroutine convolseg


!> @brief Propagates the O block of BAOAB with the QTB random force.
!>
!> Stores the velocities for the spectra when register_spectra, skips the inactive
!> atoms and those without atom type, then calls QTB_update_state. Not implemented
!> for PIQTB (stops).
!> @ingroup nqe
   subroutine qtbrandom()
      use atmtyp
      use atoms
      use bath
      use domdec
      use langevin
      use math
      use mdstuf
      use moldyn
      use usage
      use units
      use mpi
      use spectra
      implicit none
      integer i,j,k
      integer iglob,inoise
      real*8 a1

      if(piqtb) then
         if (ranktot==0) write(*,*) "qtbrandom not implemented for piqtb"
         call fatal
      endif

      inoise=compteur%i
      a1 = exp(-gamma*dt_spec)
!
!     save velocity and random force if you need spectra
!
      if (register_spectra) then
         do i=1,nloc ; iglob=glob(i);  do j=1,3
               qtbdata(iglob)%vad(j,inoise,1) = sqrt(a1)*v(j,iglob)&
               &+0.5d0*dt_spec*qtbdata(iglob)%fad(j,inoise,1)/mass(iglob)
            enddo ;enddo
      end if

!
!     apply QTB random force (not to the inactive atoms, nor to those
!     without atom type, which have no noise)
!
      do i=1,nloc ; iglob=glob(i)
         if (.not.use(iglob) .or. adqtb_type(iglob).eq.0) cycle
         do j=1,3
            v(j,iglob)=a1*v(j,iglob)&
            &+dt_spec*qtbdata(iglob)%fad(j,inoise,1)/mass(iglob)
         enddo; enddo

      call QTB_update_state()

   end subroutine qtbrandom

!> @brief Current step in the QTB noise segment.
!> @return index of the current step in the segment (compteur%i)
!> @ingroup nqe
   function get_qtb_compteur() result(inoise)
      implicit none
      integer :: inoise
      inoise=compteur%i
   end function get_qtb_compteur

!> @brief Advances the QTB step counter; at the end of each segment computes the
!> spectra, adapts the frictions and generates new noise.
!>
!> The barostat piston, switched off in qtbinit, is reactivated once skipseg segments
!> have been completed.
!> @ingroup nqe
   subroutine QTB_update_state()
      use atmtyp
      use atoms
      use bath
      use domdec
      use langevin
      use math
      use mdstuf
      use moldyn
      use usage
      use units
      use mpi
      use spectra
      implicit none
!
!     At the end of each segment compute the the new gamma and generate
!     new noise
!
      call compteur%update()
      if (.not.compteur%reset_step) return

      if(register_spectra .AND. (compteur%i_avg >= skipseg)) then
         if(isobaric_save .AND. (.NOT. isobaric)) then
            isobaric=.TRUE.
            use_piston=.TRUE.
            if(ranktot==0 .and. QTB_verbose)&
            &write(*,*) "--- Activating QTB Piston ---"
         endif
         if(ranktot==0 .and. QTB_verbose)&
         &write(*,*) "--- Writing QTB spectra ---"
         call QTB_spectra_adaptation_gamma()
      endif

      call cleanup_qtbdata()
      call convolseg()

   end subroutine QTB_update_state

!> @brief Computes the Cvv and Cvf spectra and the deviation from the
!> fluctuation-dissipation theorem (dFDR), and adapts the frictions if adaptive_qtb.
!>
!> The spectra are summed over the processes onto rank 0, which writes the
!> QTB_spectra_*.out files, gamma_restart.out (and gamma_history.out) and broadcasts
!> the adapted gamma_type; the kernel is then recomputed. Finally updates
!> corr_fact_qtb with compute_corr_fact unless it is fixed or converged.
!> @ingroup nqe
   subroutine QTB_spectra_adaptation_gamma()
      use atmtyp
      use atoms
      use bath
      use beads
      use domdec
      use energi
      use freeze
      use katoms
      use langevin
      use math
      use mdstuf
      use moldyn
      use usage
      use units
      use mpi
      use spectra
      use ascii, only: int_to_str
      implicit none
      integer :: i,j,k,l,ierr,ierr1,ierr2,idof,ibead
      integer :: iglob, itype,uu,ibegbeg,iendend
      logical :: qtb_therm
      real*8,  allocatable :: mCvv_type(:,:,:,:), Cvf_type(:,:,:)
      real*8, allocatable :: dFDR_type(:,:,:),mCvv_sum(:,:,:)
      real*8 :: a1,fftfact,temp,mcvvsum_tmp,m
      complex(FFT1D_s), allocatable :: sv(:),sf(:),workfft(:)

!
!    reset averages if still in thermalization
!
      qtb_therm=compteur%i_avg .le. compteur%startsave
      if (qtb_therm) then
         mCvv_average_type(:,:,:)=0d0
         mCvv_average_sum(:,:,:)=0d0
         Cvf_average_type(:,:,:)=0d0
         dFDR_average_type(:,:,:)=0d0
      endif

      allocate(sv(3*nseg))
      allocate(sf(3*nseg))
      allocate(workfft(3*nseg))
      allocate(mCvv_type(3*nseg,ntype,3,nbeads))
      allocate(Cvf_type(3*nseg,ntype,nbeads))
      allocate(dFDR_type(nad,ntype,nbeads))
      allocate(mCvv_sum(nad,3,nbeads))
      mCvv_type=0.0d0
      Cvf_type=0.0d0

      if (piqtb) then
         call reduce_piqtb_vad()
         ibegbeg=ilocpi_beg(rank_polymer+1)
         iendend=ilocpi_end(rank_polymer+1)
      else
         ibegbeg=1
         iendend=nloc
      endif



      !call gather_vad()

      fftfact=dt_spec/real(3*nseg,8)
      do ibead=1,nbeads; do i=ibegbeg,iendend
            iglob=glob(i)
            itype=adqtb_type(iglob)
            if (itype.eq.0) cycle
            do j=1,3
               !PUT VELOCITIES AND FORCE IN TEMP ARRAY
               sv(1:nseg)=cmplx(qtbdata(iglob)%vad(j,:,ibead),0.,kind=FFT1D_s)
               sv(nseg+1:3*nseg)=cmplx(0.d0,0.d0,kind=FFT1D_s)
               sf(1:nseg)=cmplx(qtbdata(iglob)%fad(j,:,ibead),0.,kind=FFT1D_s)
               sf(nseg+1:3*nseg)=cmplx(0.d0,0.d0,kind=FFT1D_s)
               !FOURIER TRANSFORMS
               call SPCFFT(sv,3*nseg,-1,workfft)
               call SPCFFT(sf,3*nseg,-1,workfft)
               !COMPUTE Cvv AND Cvf FROM FOURIER TRANSFORMED TRAJECTORIES
               mCvv_type(:,itype,j,ibead)=mCvv_type(:, itype,j,ibead)&
               &+abs(sv(:))**2*mass(iglob)*fftfact
               Cvf_type(:,itype,ibead)=Cvf_type(:,itype,ibead)&
               &+real(sv(:)*conjg(sf(:)),8)*fftfact
            enddo
         enddo; enddo

      deallocate(sv,sf,workfft)

!
!     the master gets the sums of Cvv and Cvf contributions
!
      if(nproctot>1) then
         call reduce_qtb_spectrum(mCvv_type,nbeads*ntype*3*nseg*3&
         &,comm_universe,ranktot,.FALSE.)
         call reduce_qtb_spectrum(Cvf_type,nbeads*ntype*3*nseg&
         &,comm_universe,ranktot,.FALSE.)
      endif

      if (ranktot.eq.0) then
         ! Compute Delta FDR
         mCvv_sum(:,:,:)=0.d0
         do ibead=1,nbeads; do i=1,ntype;
               m=weight(adqtb_type_map(i))

               mCvv_type(:,i,:,ibead)=mCvv_type(:,i,:,ibead)/n_of_type(i)
               Cvf_type(:,i,ibead)=Cvf_type(:,i,ibead)/n_of_type(i)

               if(adqtb_win_corr) then
                  do j=1,3
                     call correct_window_spectrum(mCvv_type(:,i,j,ibead))
                  enddo
                  call correct_window_spectrum(Cvf_type(:,i,ibead))
               endif

               do k=1,nad
                  mcvvsum_tmp=SUM(mCvv_type(k,i,:,ibead))
                  !compute Delta FDR
                  dFDR_type(k,i,ibead)=mcvvsum_tmp*gamma_type(k,i,ibead)&
                  &-Cvf_type(k,i,ibead)
                  ! update intermediate averages for adaptation
                  temp=mcvvsum_tmp - mCvv_mean(k,i,ibead)
                  mCvv_mean(k,i,ibead) = mCvv_mean(k,i,ibead)&
                  &+ temp/compteur_bis%i
                  temp=Cvf_type(k,i,ibead) - Cvf_mean(k,i,ibead)
                  Cvf_mean(k,i,ibead) = Cvf_mean(k,i,ibead)&
                  &+ temp/compteur_bis%i
                  temp=dFDR_type(k,i,ibead) - dFDR_mean(k,i,ibead)
                  dFDR_mean(k,i,ibead) = dFDR_mean(k,i,ibead)&
                  &+ temp/compteur_bis%i
               enddo
            enddo; enddo

!
!      adapt gammar
!
         if(adaptive_qtb) then
            call compteur_bis%update()
            if (compteur_bis%reset_step) then
               if(ranktot.eq.0 .and. QTB_verbose) then
                  write(*,*) "--- Adapting gammar for adQTB ---"
               endif
               do i=1,ntype
                  call adapt_gamma(i)%p(i,mCvv_mean(:,i,:),Cvf_mean(:,i,:)&
                  &,dFDR_mean(:,i,:),qtb_therm)
               enddo
            endif
         endif

         if(.not.adqtb_win_corr) then
            ! apply window correction if not already done
            ! (just for printing, not for adaptation)
            do ibead=1,nbeads; do i=1,ntype
                  do j=1,3
                     call correct_window_spectrum(mCvv_type(:,i,j,ibead))
                  enddo
                  call correct_window_spectrum(Cvf_type(:,i,ibead))
                  do k=1,nad
                     !recompute Delta FDR after correction
                     dFDR_type(k,i,ibead)=SUM(mCvv_type(k,i,:,ibead))&
                     &*gamma_type(k,i,ibead) - Cvf_type(k,i,ibead)
                  enddo
               enddo; enddo
         endif

         ! update averages
         mCvv_sum(:,:,:)=0.d0
         do ibead=1,nbeads; do i=1,ntype; do k=1,nad
                  mCvv_sum(k,:,ibead)=mCvv_sum(k,:,ibead)&
                  &+mCvv_type(k,i,:,ibead)*n_of_type(i)
                  mCvv_average_type(k,i,ibead)=mCvv_average_type(k,i,ibead)&
                  &+SUM(mCvv_type(k,i,:,ibead))
                  Cvf_average_type(k,i,ibead)=Cvf_average_type(k,i,ibead)&
                  &+Cvf_type(k,i,ibead)/gamma_type(k,i,ibead)
                  dFDR_average_type(k,i,ibead)=dFdr_average_type(k,i,ibead)&
                  &+dFdr_type(k,i,ibead)
               enddo; enddo; enddo
         mCvv_sum=mCvv_sum/real(n,8)
         mCvv_average_sum=mCvv_average_sum+mCvv_sum
         mCvv_sum=mCvv_average_sum/compteur%nsample

!       WRITE SPECTRA AND GAMMAR
         do ibead=1,nbeads; do i=1,ntype
               m=weight(adqtb_type_map(i))
               if(piqtb) then
                  open(newunit=uu, file="QTB_spectra_"//trim(adqtb_name(i))&
                  &//"_"//int_to_str(adqtb_type_map(i))&
                  &//'_mode'//int_to_str(ibead,3)&
                  &//".out")
               else
                  open(newunit=uu, file="QTB_spectra_"//trim(adqtb_name(i))&
                  &//"_"//int_to_str(adqtb_type_map(i))&
                  &//".out")
               endif
               write(uu,'(A)')&
               &"#Frequency   mCvv   Cvf/gammar  dFDT  gammar"
               do l=1,nad
                  write(uu,'(5E16.8)') domega*(l-1)*cm1&
                  &,mCvv_average_type(l,i,ibead)/compteur%nsample&
                  &,Cvf_average_type(l,i,ibead)/compteur%nsample&
                  &,dFDR_average_type(l,i,ibead)/compteur%nsample&
                  &,gamma_type(l,i,ibead)
               enddo
               close(uu)
            enddo; enddo


         if(adaptive_qtb) then
            open(newunit=uu, file='gamma_restart.out')
            call write_frequency_type_header(uu)
            do l=1,nad
               write(uu,'('//int_to_str(1+ntype*nbeads)//'E16.8)')&
               &domega*(l-1)*cm1,gamma_type(l,:,:)
            enddo
            close(uu)

            if(save_gamma_history) then
               open(newunit=uu, file='gamma_history.out',access='append')
               call write_frequency_type_header(uu)
               do l=1,nad
                  write(uu,'('//int_to_str(1+ntype*nbeads)//'E16.8)')&
                  &domega*(l-1)*cm1,gamma_type(l,:,:)
               enddo
               close(uu)
            endif
         endif

      end if

      if(adaptive_qtb) then
!     the master sends the adapted gamma_r to everybody
         call MPI_BCAST(gamma_type,ntype*nad*nbeads,MPI_REAL8&
         &,0,comm_universe,ierr)
!     recompute the noise kernel with the new gamma
         call adHnoise(.FALSE.)
      endif

!
!       COMPUTE corr_fact_qtb from deconvolution
!
      if(use_corr_fact_qtb .OR. noQTB&
      &.OR. corr_fact_converged&
      &.OR. (adqtb_start_classical .AND. (.not. adaptive_qtb))&
      &) return

      ! TODO: corr_fact for piqtb
      call compute_corr_fact(mCvv_sum)

   end subroutine QTB_spectra_adaptation_gamma

!> @brief Writes the header line of the friction files (one column per adQTB type and bead).
!> @param[in] unit Fortran unit of the file
!> @ingroup nqe
   subroutine write_frequency_type_header(unit)
      use ascii, only: int_to_str
      use beads, only: nbeads
      implicit none
      integer, intent(in) :: unit
      integer :: i, ibead

      write(unit,'(A)',advance='no') '#Frequency'
      do ibead=1,nbeads; do i=1,ntype
            write(unit,'(6x,A)',advance='no')&
            &"Type_"//trim(adqtb_name(i))&
            &//"_"//int_to_str(adqtb_type_map(i))
         enddo; enddo
      write(unit,*)

   end subroutine write_frequency_type_header

!> @brief Sends the QTB data (random force, noise and velocities) of the atoms that
!> change domain to their new process during the reassignment.
!>
!> Allocates the data of the received atoms and deallocates that of the sent ones.
!> @param[in] nloc_save number of local atoms before the reassignment
!> @param[in] max_data_recv first dimension of iglob_recv
!> @param[in] nneig_recep number of processes atoms are received from
!> @param[in] n_data_recv number of atoms received from each of them
!> @param[in] iglob_recv global indices of the received atoms
!> @param[in] pneig_recep ranks of the processes atoms are received from
!> @param[in] nneig_send number of processes atoms are sent to
!> @param[in] n_data_send number of atoms sent to each of them
!> @param[in] iglob_send global indices of the sent atoms
!> @param[in] pneig_send ranks of the processes atoms are sent to
!> @param[in] max_atoms_recv maximum number of atoms received from one process
!> @param[in] max_atoms_send maximum number of atoms sent to one process
!> @ingroup nqe
   subroutine reassignqtb(nloc_save,max_data_recv&
   &,nneig_recep, n_data_recv, iglob_recv, pneig_recep&
   &,nneig_send , n_data_send, iglob_send, pneig_send&
   &,max_atoms_recv, max_atoms_send )
      use atoms
      use mpi
      use domdec, only: nproc,COMM_TINKER
      use spectra
      use beads
      implicit none
      integer, intent(in) :: nloc_save, max_data_recv
      integer,intent(in) :: nneig_recep, n_data_recv(nneig_recep)&
      &, iglob_recv(max_data_recv,nneig_recep)&
      &, pneig_recep(:)
      integer,intent(in) :: nneig_send, n_data_send(0:nneig_send)&
      &, iglob_send(1:nloc_save,0:nneig_send)&
      &, pneig_send(:)
      integer, intent(in) :: max_atoms_recv, max_atoms_send
      real, allocatable ::data_send(:,:,:,:,:),data_recv(:,:,:,:,:)
      integer :: nseg_comm,i,ineighbor,ierr,iseg,iglob
      integer :: req_data_send(nneig_send),req_data_recv(nneig_recep)
      integer :: pn,ii,jj,kk
!        integer :: n_data_s(nneig_send), n_data_r(nneig_recep)
!        integer :: iglob_s(max_atoms_send,nneig_send)
!        integer :: iglob_r(max_atoms_recv,nneig_recep)
!        integer :: max_atoms_s, max_atoms_r
      integer :: nneig_s,nneig_r
!        logical :: has_data_send(max_atoms_send,nneig_send)
!        logical :: has_data_recv(max_atoms_recv,nneig_recep)
!        integer :: n_ask_send(nneig_send), n_ask_recv(nneig_recep)
      logical :: was_allocated

      nseg_comm=3*nseg
      if (register_spectra) nseg_comm=4*nseg
      !nseg_comm=nseg
!        req_data_send (:) = MPI_REQUEST_NULL
!        req_data_recv (:) = MPI_REQUEST_NULL

!        !ASK IF NEIGHBORS HAVE DATA
!        n_ask_send(:)=0
!        ii=0
!        do ineighbor=1,nneig_send
!          pn=pneig_send(ineighbor)
!          do i=1,n_data_send(ineighbor)
!            iglob=iglob_send(i,ineighbor)
!            ! IF I THINK THAT pn DOES NOT HAVE DATA, IT MEANS WE NEVER COMMUNICATED (THIS ATOMS) DURING SEGMENT
!            ! => I SHOULD ASK THEM IF THEY HAVE DATA OR NOT
!            if(.not.qtbdata(iglob)%proc_has_data(pn+1)) then
!              n_ask_send(ineighbor)=n_ask_send(ineighbor) + 1
!            endif
!          enddo
!          if(n_ask_send(ineighbor)>0) then
!            ii=ii+1
!            call MPI_IRECV(has_data_send(1,ineighbor)
!     &      ,n_ask_send(ineighbor), MPI_LOGICAL, pn, 0
!     &      , COMM_TINKER, req_data_send(ii),ierr)
!          endif
!        enddo
!
!        n_ask_recv(:)=0
!        max_atoms_r=0
!        n_data_r(:)=0
!        jj=0
      do ineighbor=1,nneig_recep
         pn=pneig_recep(ineighbor)
         do i=1,n_data_recv(ineighbor)
            iglob=iglob_recv(i,ineighbor)
            was_allocated=qtbdata_allocated(iglob)
            if(.not.qtbdata_allocated(iglob)) then
               !allocate qtbdata for receiving atom for which I don't have data yet
!              n_data_r(ineighbor)=n_data_r(ineighbor)+1
!              iglob_r(n_data_r(ineighbor),ineighbor)=iglob
               call allocate_qtbdata(iglob)
            endif
!            ! IF I THINK THAT pn DOES NOT HAVE DATA, IT MEANS WE NEVER COMMUNICATED (THIS ATOMS) DURING SEGMENT
!            ! => I SHOULD TELL THEM IF I HAVE DATA OR NOT
!            if(.not.qtbdata(iglob)%proc_has_data(pn+1)) then
!              n_ask_recv(ineighbor)=n_ask_recv(ineighbor) + 1
!              has_data_recv(n_ask_recv(ineighbor),ineighbor)
!     &           =was_allocated
!              qtbdata(iglob)%proc_has_data(pn+1)=.TRUE.
!            endif
!            qtbdata(iglob)%currently_loc=.TRUE.
         enddo
!          if(n_data_r(ineighbor)>max_atoms_r)
!     &        max_atoms_r=n_data_r(ineighbor)
!          if(n_ask_recv(ineighbor)>0) then
!            jj=jj+1
!            call MPI_ISEND(has_data_recv(1,ineighbor)
!     &      ,n_ask_recv(ineighbor), MPI_LOGICAL, pn, 0
!     &      , COMM_TINKER, req_data_recv(jj),ierr)
!          endif
      enddo
!
!        call MPI_WAITALL(ii,req_data_send
!     &                  ,MPI_STATUSES_IGNORE, ierr)
!        call MPI_WAITALL(jj,req_data_recv
!     &                  ,MPI_STATUSES_IGNORE, ierr)


      !FILTER OUT THE PROCS WHO ALREADY HAVE DATA
!        max_atoms_s=0
!        n_data_s(:)=0
!        do ineighbor=1,nneig_send
!          !ii=0
!          pn=pneig_send(ineighbor)
!          do i=1,n_data_send(ineighbor)
!            iglob=iglob_send(i,ineighbor)
!            !if(.not.qtbdata(iglob)%proc_has_data(pn+1)) then
!            !  ii=ii+1
!            !  if(.not. has_data_send(ii,ineighbor)) then
!            !    !send data if neigh does not have data yet
!            !    n_data_s(ineighbor)=n_data_s(ineighbor)+1
!            !    iglob_s(n_data_s(ineighbor),ineighbor)=iglob
!            !  endif
!            !endif
!            qtbdata(iglob)%proc_has_data(pn+1)=.TRUE.
!            !mark atom as not local
!            qtbdata(iglob)%currently_loc=.FALSE.
!          enddo
!          if(n_data_s(ineighbor)>max_atoms_s)
!     &        max_atoms_s=n_data_s(ineighbor)
!        enddo

      req_data_send (:) = MPI_REQUEST_NULL
      req_data_recv (:) = MPI_REQUEST_NULL

      allocate(data_send(3,nseg_comm,nbeads&
      &,max_atoms_send,nneig_send))
      allocate(data_recv(3,nseg_comm,nbeads&
      &,max_atoms_recv,nneig_recep))
      do ineighbor=1,nneig_send
         do i=1,n_data_send(ineighbor)
            iglob=iglob_send(i,ineighbor)
            data_send(:,1:nseg,:,i,ineighbor)&
            &=qtbdata(iglob)%fad(:,:,:)
            data_send(:,nseg+1:3*nseg,:,i,ineighbor)&
            &=qtbdata(iglob)%noise(:,:,:)
            if (register_spectra)&
            &data_send(:,3*nseg+1:4*nseg,:,i,ineighbor)&
            &=qtbdata(iglob)%vad(:,:,:)
         enddo
      enddo

      nneig_r=0
      do ineighbor = 1, nneig_recep
         if(n_data_recv(ineighbor)>0) then
            nneig_r=nneig_r+1
            call MPI_Irecv(data_recv(1,1,1,1,ineighbor)&
            &,nseg_comm*3*n_data_recv(ineighbor)*nbeads&
            &,MPI_REAL4, pneig_recep(ineighbor), 2, COMM_TINKER&
            &,req_data_recv(nneig_r), ierr)
         endif
      end do

      nneig_s=0
      do ineighbor = 1, nneig_send
         if(n_data_send(ineighbor)>0) then
            nneig_s=nneig_s+1
            call MPI_Isend(data_send(1,1,1,1,ineighbor)&
            &,nseg_comm*3*n_data_send(ineighbor)*nbeads&
            &,MPI_REAL4, pneig_send(ineighbor), 2, COMM_TINKER&
            &,req_data_send(nneig_s), ierr)
         endif
      end do

      ! Wait all communications
      call MPI_Waitall(nneig_r,req_data_recv&
      &,MPI_STATUSES_IGNORE, ierr)
      call MPI_Waitall(nneig_s ,req_data_send&
      &,MPI_STATUSES_IGNORE, ierr)


      !put data received from buffer to qtbdata
      do ineighbor=1,nneig_recep
         do i=1,n_data_recv(ineighbor)
            iglob=iglob_recv(i,ineighbor)
            qtbdata(iglob)%fad(:,:,:)&
            &=data_recv(:,1:nseg,:,i,ineighbor)
            qtbdata(iglob)%noise(:,:,:)&
            &=data_recv(:,nseg+1:3*nseg,:,i,ineighbor)
            if (register_spectra)&
            &qtbdata(iglob)%vad(:,:,:)&
            &=data_recv(:,3*nseg+1:4*nseg,:,i,ineighbor)
         enddo
      enddo

      do ineighbor=1,nneig_send
         do i=1,n_data_send(ineighbor)
            iglob=iglob_send(i,ineighbor)
            call deallocate_qtbdata(iglob)
         enddo
      enddo

      deallocate(data_send,data_recv)

   end subroutine reassignqtb

!> @brief Sums a spectrum over the processes of a communicator, on rank 0 or on all.
!> @param[in,out] spectrum spectrum to sum
!> @param[in] size number of values
!> @param[in] comm MPI communicator
!> @param[in] rank rank of the process in comm
!> @param[in] allreduce sum on all the processes instead of rank 0 only
!> @ingroup nqe
   subroutine reduce_qtb_spectrum(spectrum,size,comm,rank,allreduce)
      use mpi
      implicit none
      integer, intent(in) :: size,comm,rank
      logical, intent(in) :: allreduce
      real*8, intent(inout) :: spectrum(*)
      integer :: ierr

      if (allreduce) then
         call MPI_ALLREDUCE(MPI_IN_PLACE,spectrum,&
         &size,MPI_REAL8,MPI_SUM,&
         &comm,ierr)
      else
         if (rank.eq.0) then
            call MPI_REDUCE(MPI_IN_PLACE,spectrum,&
            &size,MPI_REAL8,MPI_SUM,0,&
            &comm,ierr)
         else
            call MPI_REDUCE(spectrum,spectrum,&
            &size,MPI_REAL8,MPI_SUM,0,&
            &comm,ierr)
         end if
      endif

   end subroutine reduce_qtb_spectrum

!> @brief Resets the stored velocities of the local atoms at the end of a segment
!> (only with more than one process).
!> @ingroup nqe
   subroutine cleanup_qtbdata()
      use atoms
      use spectra
      use domdec
      implicit none
      integer :: i,k,iglob

      if(nproc==1) return

      if(register_spectra) then
         do i=1,nloc
            iglob=glob(i)
            qtbdata(iglob)%vad(:,:,:)=0.
         enddo
      endif

!      do i=1,n
!        if(qtbdata_allocated(i)) then
!          if(qtbdata(i)%currently_loc) then
!            qtbdata(i)%proc_has_data(:)=.FALSE.
!            qtbdata(i)%proc_has_data(rank+1)=.TRUE.
!          else
!            call deallocate_qtbdata(i)
!          endif
!        endif
!      enddo
!      do i=1,nloc
!        iglob=glob(i)
!        if(.not. qtbdata(iglob)%currently_loc) then
!          write(0,*) rank,"atom",iglob,"should be local"
!          call fatal
!        endif
!      enddo

   end subroutine cleanup_qtbdata

!> @brief Computes the potential correction of the kernel, corr_pot_ratio, by
!> deconvolution of the QTB kernel, and writes it to corr_pot.dat.
!>
!> Computed on rank 0 of each communicator and broadcast over COMM_TINKER.
!> @ingroup nqe
   subroutine generate_corr_pot()
      use deconvolution
      use domdec
      use spectra
      use mpi
      use units
      use bath
      use langevin
      use beads
      use ascii, only: int_to_str
      implicit none
      real*8, allocatable :: omsym(:),s0sym(:)
      real*8, allocatable :: sout(:),srec(:)
      real*8 :: f_omega,w
      integer :: k,ierr,ibead

      if(rank==0) then
         if(ranktot==0) write(*,*) "--- Generating corr_pot.dat ---"
         allocate(omsym(2*nad-1),s0sym(2*nad-1))
         allocate(sout(2*nad-1),srec(2*nad-1))
         do ibead=1,nbeads
            omsym(nad)=0.d0
            s0sym(nad)=1.d0
            do k=1,nad-1
               w=k*domega
               omsym(nad+k)=w
               omsym(nad-k)=-w
               f_omega=QTB_kernel(w,piqtb,ibead)&
               &/(1.0d0+exp((w-omegacut)/omegasmear))
               s0sym(nad+k)=f_omega !/kubo_fact(k)
               s0sym(nad-k)=f_omega !/kubo_fact(k)
            enddo
            call deconvolute_spectrum(s0sym,omsym&
            &,niter_deconvolution,.true.&
            &,1.0d-10,gamma_friction(ibead)&
            &,boltzmann*kelvin&
            &,kernel_lorentz_pot,sout,srec,verbose=.FALSE.)
            do k=1,nad
               corr_pot_ratio(k,ibead)=(sout(nad+k-1)-s0sym(nad+k-1))&
               &/s0sym(nad+k-1)
            enddo
         enddo

         if (ranktot==0) then
            open(315,file='corr_pot.dat')
            write(315,'(A,4E17.8,I6)') "# ",Tseg, gamma,omegacut&
            &,kelvin,nbeads
            do k=1,nad
               write(315,'('//int_to_str(1+nbeads)//'E17.8)')&
               &(k-1)*domega*cm1, corr_pot_ratio(k,:)
            enddo
            close(315)
         endif
      endif
      call MPI_BCAST(corr_pot_ratio,nbeads*nad,MPI_REAL8&
      &,0,COMM_TINKER,ierr)
   end subroutine generate_corr_pot

!> @brief Computes the kinetic energy correction factor corr_fact_qtb from the
!> deconvolution of the velocity spectrum.
!>
!> Per direction when the pressure control is not isotropic (prestyp).
!> Keeps the previous value when the reconvolution ratio is below 0.95; corr_fact_converged is set when the factor has not changed
!> (by more than 1e-4) for more than 10 segments. Writes corr_fact_qtb_restart.out.
!> Does nothing for PIQTB.
!> @param[in] mCvv_in mass weighted velocity spectrum averaged over the atoms,
!>                    (nad,3,nbeads)
!> @ingroup nqe
   subroutine compute_corr_fact(mCvv_in)
      use deconvolution
      use bath
      use langevin
      use spectra
      use mpi
      use domdec
      use units
      implicit none
      real*8, intent(in) :: mCvv_in(:,:,:)
      real*8 :: mCvv(size(mCvv_in,1),size(mCvv_in,2))
      real*8, allocatable :: s0sym(:),omsym(:),sdec(:),srec(:)
      real*8, allocatable :: corr(:)
      real*8 :: rec_ratio,rec_ratio_min
      integer :: k,ierr,jend,j
      integer, save :: isame=0
      real*8, save :: corr_fact_prev(3)=1.0d0
      real*8, parameter :: thr=1.d-4

      if (piqtb) return

      if(rank==0) then

         if (prestyp .ne. 'ISOTROPIC') then
            jend=3
            mCvv=mCvv_in(:,:,1)
         else
            mCvv(:,1)=sum(mCvv_in(:,1:3,1),dim=2)
            jend=1
         endif

         allocate(s0sym(2*nad-1))
         allocate(omsym(2*nad-1))
         allocate(sdec(2*nad-1))
         allocate(srec(2*nad-1))
         allocate(corr(nad))
         corr(:)=1.0d0
         if(corr_pot_corr_fact .and. corr_pot) then
            corr(1:nad) = 1.0d0+corr_pot_ratio(1:nad,1)
         endif
         rec_ratio_min=1.
         do j=1,jend
            omsym(nad)=0.d0
            s0sym(nad)=mCvv(1,j)/corr(1)
            do k=1,nad-1
               omsym(nad+k)=k*domega
               omsym(nad-k)=-k*domega
               s0sym(nad+k)=mCvv(k+1,j)*kubo_fact(k+1)/corr(k+1)
               s0sym(nad-k)=mCvv(k+1,j)*kubo_fact(k+1)/corr(k+1)
            enddo
            call deconvolute_spectrum(s0sym,omsym&
            &,niter_deconvolution,.false.,1.0d-10&
            &,gamma,boltzmann*kelvin,kernel_lorentz&
            &,sdec,srec,verbose=.FALSE.)
            s0sym(nad)=s0sym(nad)*corr(1)
            srec(nad)=srec(nad)*corr(1)
            do k=1,nad-1
               s0sym(nad+k)=s0sym(nad+k)/kubo_fact(k+1)*corr(k+1)
               s0sym(nad-k)=s0sym(nad-k)/kubo_fact(k+1)*corr(k+1)
               srec(nad+k)=srec(nad+k)/kubo_fact(k+1)*corr(k+1)
               srec(nad-k)=srec(nad-k)/kubo_fact(k+1)*corr(k+1)
               sdec(nad+k)=sdec(nad+k)/kubo_fact(k+1)
               sdec(nad-k)=sdec(nad-k)/kubo_fact(k+1)
            enddo
            rec_ratio=sum(s0sym)/sum(srec)
            corr_fact_qtb(j)=sum(s0sym)/sum(sdec)
            if (rec_ratio<rec_ratio_min) then
               rec_ratio_min=rec_ratio
            endif
         enddo
         if(rec_ratio_min<0.95) then
            write(*,*) "Warning: reconvolution error is too high"&
            &//", corr_fact_qtb was not updated"
            corr_fact_qtb=corr_fact_prev
         endif
         if (prestyp .eq. 'ISOTROPIC') corr_fact_qtb(1:3)=corr_fact_qtb(1)
         if (QTB_verbose) then
            write(*,'(A,3F7.3,A,1F5.3,A,1E14.7)') "corr_fact_qtb= "&
            &,corr_fact_qtb(:),"  reconv_ratio= ",rec_ratio_min&
            &,"  diff_to_prev",maxval(abs(corr_fact_qtb-corr_fact_prev))
         endif
      endif

      CALL MPI_BCAST(corr_fact_qtb,3,MPI_REAL8,0,COMM_TINKER,ierr)
      if(maxval(abs(corr_fact_qtb-corr_fact_prev))<thr) then
         isame=isame+1
      else
         isame=0
      endif
      if(isame>10) then
         if(rank==0 .and. QTB_verbose) write(*,*)&
         &"corr_fact_qtb is converged",&
         &" (it did not change for 10 consecutive segments)."
         corr_fact_converged=.TRUE.
      endif
      corr_fact_prev=corr_fact_qtb

      if(rank==0) then
         open(315,file='corr_fact_qtb_restart.out')
         write(315,'(3f15.6,1x,L1)') corr_fact_qtb(:),corr_fact_converged
         close(315)
      endif
   end subroutine compute_corr_fact

!-------------------------------------------------------------
!     adQTB OPTIMIZERS
!> @brief SIMPLE adQTB optimizer: moves the frictions of one atom type against the
!> (smoothed, exponentially averaged) deviation dFDR, with the speed A_gamma.
!>
!> The step is normalized by the running mean of the norm of dFDR; the frictions are
!> bounded below by gammar_min.
!> @param[in] itype adQTB type
!> @param[in] mCvv mass weighted velocity spectrum, (nad,nbeads) (unused)
!> @param[in] Cvf velocity-force cross spectrum, (nad,nbeads) (unused)
!> @param[in] dFDR deviation from the fluctuation-dissipation relation, (nad,nbeads)
!> @param[in] qtb_therm still in the thermalization segments (unused)
!> @ingroup nqe
   subroutine adapt_gamma_simple(itype,mCvv,Cvf,dFDR&
   &,qtb_therm)
      use ascii, only: int_to_str
      use spectra
      use bath
      use beads
      use units
      use langevin
      implicit none
      integer, intent(in) :: itype
      real*8, intent(in) :: dFDR(:,:)
      real*8, intent(in) :: mCvv(:,:),Cvf(:,:)
      logical,intent(in) :: qtb_therm
      real*8 :: a1,gamma_ref,norm,gamma_disp,normv(ntype)
      real*8, allocatable, save :: dfdr_m(:,:,:),dfdr_norm(:,:)
      real*8 :: b1,bias_correct1,smooth,dFDRs(nad,nbeads)
      integer, allocatable,save :: cnt_type(:)
      integer :: cnt
      integer :: j,l,ibead
      real*8 :: dfdr_norm_instant

      if(.not. allocated(dfdr_m)) then
         allocate(dfdr_m(nad,nbeads,ntype))
         dfdr_m(:,:,:)=0.d0
      endif
      if(.not. allocated(dfdr_norm)) then
         allocate(dfdr_norm(nbeads,ntype))
         dfdr_norm(:,:)=0
      endif
      if(.not. allocated(cnt_type)) then
         allocate(cnt_type(ntype))
         cnt_type(:)=0
      endif
      cnt_type(itype)=cnt_type(itype)+1
      cnt=cnt_type(itype)

      dFDRs(1:nad,:)=dFDR(1:nad,:)
      smooth=adqtb_smooth_type(adqtb_type_map(itype))
      if(smooth>0) then
         do ibead=1,nbeads
            call window_smooth_spectrum(dFDRs(:,ibead),smooth)
         enddo
      endif

      if(adqtb_tau_adapt>0) then
         b1 = exp(-Tseg*adqtb_avg_adapt/adqtb_tau_adapt)
      else
         b1=0.d0
      endif
      dfdr_m(:,:,itype)=b1*dfdr_m(:,:,itype) + (1.d0-b1)*dFDRs
      bias_correct1=1.d0 - b1**cnt

      do ibead=1,nbeads
         dfdr_norm_instant=NORM2(dfdr_m(:,ibead,itype)/bias_correct1)
         dfdr_norm(ibead,itype)=dfdr_norm(ibead,itype)&
         &+ (dfdr_norm_instant-dfdr_norm(ibead,itype))/cnt

         !a1=A_gamma*dt_spec*nseg/(boltzmann*kelvin)
         a1=dt_spec*nseg*gamma_friction(ibead)&
         &*A_gamma(adqtb_type_map(itype))&
         &/dfdr_norm(ibead,itype)
         do j=1,nad
            gamma_type(j,itype,ibead)=gamma_type(j,itype,ibead)& !*dFDR_type(j,i) )
            &-a1*dfdr_m(j,ibead,itype)/bias_correct1
         enddo
      enddo

      gamma_type = max(gammar_min,gamma_type)

   end subroutine adapt_gamma_simple

!> @brief RATIO adQTB optimizer: sets the frictions of one atom type to the ratio of the
!> averaged spectra Cvf/mCvv.
!>
!> The spectra are smoothed and averaged exponentially over adqtb_tau_avg; before that
!> time the new frictions are mixed with the initial ones. With adqtb_tau_adapt the
!> frictions relax towards the new values (time scaled by the square root of the
!> mass), with an optional bias correction. Bounded below by gammar_min.
!> @param[in] itype adQTB type
!> @param[in] mCvv mass weighted velocity spectrum, (nad,nbeads)
!> @param[in] Cvf velocity-force cross spectrum, (nad,nbeads)
!> @param[in] dFDR deviation from the fluctuation-dissipation relation (unused)
!> @param[in] qtb_therm still in the thermalization segments (unused)
!> @ingroup nqe
   subroutine adapt_gamma_ratio(itype,mCvv,Cvf,dFDR&
   &,qtb_therm)
      use spectra
      use atoms
      use langevin
      use ascii, only: int_to_str
      use katoms, only: weight
      use units
      use bath
      use beads
      implicit none
      integer, intent(in) :: itype
      real*8, intent(in) :: dFDR(:,:)
      real*8, intent(in) :: mCvv(:,:),Cvf(:,:)
      logical,intent(in) :: qtb_therm
      real*8 :: b1,tau,sqrtm,w,b_avg,avg_correct,a1
      real*8 :: avg_correct_prev
      real*8 :: adapt_correct
      real*8 :: gamma_new(nad),disp,smooth
      real*8, allocatable, save :: gamma_curr(:,:,:)
      real*8, allocatable, save :: Cvf_m(:,:,:)
      real*8, allocatable, save :: mcvv_m(:,:,:)
      integer, allocatable, save :: nadapt(:)
      integer :: ibead,j
      integer, allocatable, save :: cnt_type(:)
      real*8 :: mCvvs(nad,nbeads), Cvfs(nad,nbeads)
      integer :: cnt
      real*8 :: tau_avg

      if(.not. allocated(cnt_type)) then
         allocate(cnt_type(ntype))
         cnt_type(:)=0
         allocate(gamma_curr(nad,ntype,nbeads))
         allocate(mcvv_m(nad,nbeads,ntype))
         allocate(Cvf_m(nad,nbeads,ntype))
         allocate(nadapt(ntype))
         nadapt=0
         mcvv_m=0.d0
         Cvf_m=0.d0
         if(adqtb_correct_bias) then
            gamma_curr=0.d0
         else
            gamma_curr=gamma_type
         endif
      endif
      cnt_type(itype)=cnt_type(itype)+1
      cnt=cnt_type(itype)

      Cvfs(1:nad,:)=Cvf(1:nad,:)
      mCvvs(1:nad,:)=mCvv(1:nad,:)
      smooth=adqtb_smooth_type(adqtb_type_map(itype))
      if(smooth>0) then
         do ibead=1,nbeads
            call window_smooth_spectrum(Cvfs(:,ibead),smooth)
            call window_smooth_spectrum(mCvvs(:,ibead),smooth)
         enddo
      endif

      w=weight(adqtb_type_map(itype))
      sqrtm=merge(sqrt(w),1.d0,w>0)
      tau=adqtb_tau_avg(adqtb_type_map(itype))
      if(tau>0) then
         b_avg = exp(-Tseg*adqtb_avg_adapt/tau)
         avg_correct = 1.d0 - b_avg**cnt
         if(cnt>1) then
            avg_correct_prev = 1.d0&
            &- b_avg**(cnt-1)
         else
            avg_correct_prev=1.d0
         endif
      else
         tau=0.
         b_avg=0.d0
         avg_correct=1.d0
         avg_correct_prev=1.d0
      endif
      do ibead=1,nbeads
         do j=1,nad
            mCvv_m(j,ibead,itype)=mCvv_m(j,ibead,itype)*b_avg&
            &+ (1.d0-b_avg)*mCvvs(j,ibead)
            Cvf_m(j,ibead,itype)=b_avg*Cvf_m(j,ibead,itype)&
            &+ (1.d0-b_avg)*Cvfs(j,ibead)
         enddo

         !write(*,*) itype,Tseg*adqtb_avg_adapt*cnt,tau
!         if(Tseg*adqtb_avg_adapt*cnt>=tau) then
!           if(nadapt(itype)==0) then
!             write(*,*) "Started adapting Type_"
!     &         //trim(adqtb_name(itype))
!     &         //"_"//int_to_str(adqtb_type_map(itype))
!           endif

         gamma_new=Cvf_m(:,ibead,itype)/avg_correct&
         &/(mCvv_m(:,ibead,itype)/avg_correct+1.d-8)
         if(Tseg*adqtb_avg_adapt*cnt<tau) then
            b1 = Tseg*adqtb_avg_adapt*cnt/tau
            gamma_new = gamma_new*b1&
            &+gamma_type_init(:,itype,ibead)*(1.d0-b1)
         endif

         where(gamma_new<gammar_min)
            gamma_new=gammar_min
         endwhere
         if(adqtb_tau_adapt>0 .and.&
         &Tseg*adqtb_avg_adapt*cnt>=tau)&
         &then
            nadapt(itype)=nadapt(itype)+1
            tau=adqtb_tau_adapt *sqrtm
!     &           *real(n,8)/real(n_of_type(itype),8)
            b1 = exp(-Tseg*adqtb_avg_adapt/tau)
            if(adqtb_correct_bias) then
               adapt_correct = (1.d0 - b1**nadapt(itype))
            else
               adapt_correct = 1.d0
            endif
            !write(*,*) "adapt",itype," with tau=",tau,"ps"
         else
            b1=0.d0
            adapt_correct = 1.
         endif

         gamma_curr(:,itype,ibead) = b1*gamma_curr(:,itype,ibead)&
         &+ (1.d0 - b1)*gamma_new
         gamma_type(:,itype,ibead)=gamma_curr(:,itype,ibead)&
         &/adapt_correct
!         endif
      enddo

   end subroutine adapt_gamma_ratio

!> @brief Smooths a spectrum on the frequency grid with a compactly supported bump
!> window of half width dw.
!> @param[in,out] s spectrum, on the nad frequencies
!> @param[in] dw half width of the window (internal frequency units)
!> @ingroup nqe
   subroutine window_smooth_spectrum(s,dw)
      use spectra
      implicit none
      real*8, intent(inout) :: s(:)
      real*8, intent(in) :: dw
      integer :: i,j,jstart,jend
      real*8 :: w,w0,norm,b1
      real*8, allocatable :: s_in(:)

      allocate(s_in(size(s)))
      s_in(:)=s(:)
      do i=1,nad
         w0=(i-1)*domega
         jstart = max(1,int((w0-dw)/domega))
         jend = min(nad,1+int((w0+dw)/domega))
         norm=0
         s(i)=0.d0
         do j=jstart,jend
            !do j=1,nad
            w=((j-1)*domega-w0)/dw
            b1=merge(exp(-1.d0/(1+w)), 0.d0, 1+w>0)
            b1=merge(b1*exp(-1.d0/(1-w)), 0.d0, 1-w>0)
            norm=norm+b1
            s(i) = s(i) + s_in(j)*b1
         enddo
         s(i)=s(i)/norm
      enddo
      deallocate(s_in)

   end subroutine window_smooth_spectrum

!-------------------------------------------------------------
!> @brief Sends the noise and random forces of the slice of local atoms of each polymer
!> process to the other processes of COMM_POLYMER (PIQTB).
!> @ingroup nqe
   subroutine broadcast_piqtb_noise()
      use beads
      use mpi
      use beads
      use domdec
      use spectra
      implicit none
      integer :: i,iproc,maxsend,nsend,maxloc
      integer :: maxrecv,nproc_recv
      integer :: isend,ii,ierr,ns,nr,iloc,kk
      integer, parameter :: mptag_size=0,mptag_data=1
      integer :: reqs(2*nproc_polymer)
      integer :: nlocproc
      integer :: ilocend,ilocbeg
      integer :: nelt
      real(4), allocatable :: bufferpi_s(:,:,:,:)
      real(4), allocatable :: bufferpi_r(:,:,:,:,:)

      if(nproc_polymer==1 .or. nproc==1) return
      reqs(:)=MPI_REQUEST_NULL


      nelt=3*nseg

      maxloc=maxval(nlocpis)
      nlocproc=max(1,nloc/nproc_polymer)

      allocate(bufferpi_s(3,nelt,nbeads,maxloc))
      allocate(bufferpi_r(3,nelt,nbeads,maxloc&
      &,nproc_polymer))

!$    acc enter data create(bufferpi_r,bufferpi_s) async

      !PUT DATA INTO BUFFER ARRAYS

      ilocbeg=ilocpi_beg(rank_polymer+1)
      ilocend=ilocpi_end(rank_polymer+1)
DO iloc=1,ilocend-ilocbeg+1
         i=glob(ilocbeg+iloc-1)
         bufferpi_s(:,1:2*nseg,:,iloc)=qtbdata(i)%noise(:,:,:)
         bufferpi_s(:,2*nseg+1:3*nseg,:,iloc)=qtbdata(i)%fad(:,:,:)
      ENDDO

      ii=0
      DO iproc=1,nproc_polymer
         if(rank_polymer==iproc-1) CYCLE
         ii=ii+1
         call MPI_ISEND(bufferpi_s&
         &,3*nelt*(ilocend-ilocbeg+1)*nbeads&
         &,MPI_REAL4&
         &,iproc-1, mptag_data, COMM_POLYMER, reqs(ii),ierr)
      ENDDO

      DO iproc=1,nproc_polymer
         if(rank_polymer==iproc-1) CYCLE
         ii=ii+1
         ilocbeg=ilocpi_beg(iproc)
         ilocend=ilocpi_end(iproc)
         call MPI_IRECV(bufferpi_r(1,1,1,1,iproc)&
         &,3*nelt*(ilocend-ilocbeg+1)*nbeads&
         &,MPI_REAL4,iproc-1,mptag_data, COMM_POLYMER&
         &,reqs(ii),ierr)
      ENDDO

      call MPI_WAITALL(ii,reqs,MPI_STATUSES_IGNORE,ierr)

      DO iloc=1,nloc
         iproc=min(nproc_polymer,int((iloc-1)/nlocproc)+1)
         if(rank_polymer==iproc-1) CYCLE
         ilocbeg=ilocpi_beg(iproc)
         ilocend=ilocpi_end(iproc)
         i=glob(iloc)
         kk=iloc-ilocbeg +1
         qtbdata(i)%noise(:,:,:)=bufferpi_r(:,1:2*nseg,:,kk,iproc)
         qtbdata(i)%fad(:,:,:)=bufferpi_r(:,2*nseg+1:3*nseg,:,kk,iproc)
      ENDDO

      deallocate(bufferpi_s,bufferpi_r)

   end subroutine broadcast_piqtb_noise

!> @brief Sums the stored velocities of the local atoms over the processes of
!> COMM_POLYMER (PIQTB).
!> @ingroup nqe
   subroutine reduce_piqtb_vad()
      use mpi
      use beads
      use domdec
      use spectra
      implicit none
      integer :: k,i,j,iglob,iproc,maxsend,nsend,maxloc
      integer :: maxrecv,nproc_recv
      integer :: isend,ii,ierr,ns,nr,kk,l
      integer, parameter :: mptag_size=0,mptag_data=1
      integer :: reqs(2*nproc_polymer)
      integer :: nlocproc
      integer :: ilocend,ilocbeg
      integer :: nelt,ineighbor
      real(4), allocatable :: buffer(:,:,:,:)

      if(nproc_polymer==1 .or. nproc==1) return
      reqs(:)=MPI_REQUEST_NULL

      nelt=nseg

      maxloc=maxval(nlocpis)
      nlocproc=max(1,nloc/nproc_polymer)

      allocate(buffer(3,nelt,nloc,nbeads))

      !PUT DATA INTO BUFFER ARRAYS

      ilocbeg=ilocpi_beg(rank_polymer+1)
      ilocend=ilocpi_end(rank_polymer+1)

      do k=1,nbeads; do i=1,nloc; do l=1,nseg; do j=1,3
                  iglob=glob(i)
                  buffer(j,l,i,k)=qtbdata(iglob)%vad(j,l,k)
               enddo; enddo; enddo; enddo

      call MPI_ALLREDUCE(MPI_IN_PLACE,buffer&
      &,3*nelt*nbeads*nloc&
      &,MPI_REAL4,MPI_SUM&
      &,COMM_POLYMER,ierr)

      do k=1,nbeads; do i=1,nloc; do l=1,nseg; do j=1,3
                  iglob=glob(i)
                  qtbdata(iglob)%vad(j,l,k)=buffer(j,l,i,k)
               enddo; enddo; enddo; enddo

      deallocate(buffer)

   end subroutine reduce_piqtb_vad

end module qtb
