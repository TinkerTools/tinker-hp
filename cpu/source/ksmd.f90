!
!          ###    ##    ##    ###
!         #       # #  # #    #  ##
!        #        #  ##  #    #    #
!         ###     #      #    #    #
!           #     #      #    #    #
!          #      #      #    #  ##
!       ###       #      #    ###
!
!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine ksmd  --  initialize smd procedure            ##
!     ##                                                           ##
!     ###############################################################
!
!
!> @file ksmd.f90
!> @brief Steered molecular dynamics (SMD) setup and SMD atom bookkeeping.
!
!> @brief Checks the SMD activation and assigns the necessary parameters
!> entered in the key file.
!>
!> At initialization, reads the CVSMD (constant velocity) or CFSMD
!> (constant force) activation keywords and then SMDK, SMDK2, SMDVEL,
!> SMDFOR, SMDDT (the time step, the outer one with the RESPA type
!> integrators, which compute the bias with the slow forces only), SMDATOMS
!> (atoms listed one by one, or as a range), MANUALCOM, SMDDIR, SMDFOL,
!> SMDOUTPUTFREQ and RESTART-SMD; checks the values (promosmd on error),
!> writes a summary to the SMD output file, allocates nsmdglob and the
!> SMD force arrays dedx, dedy, dedz, computes the initial center of mass
!> of the SMD atoms (unless given by MANUALCOM), normalizes the direction
!> vector and opens the per-atom SMD output files of SMDFOL.
!> At every call after the initialization (collective over COMM_TINKER),
!> builds the list nsmdglob of the SMD atoms of this process (nsmdloc),
!> sends to rank 0 the rank holding the first SMD atom (smdprocprint;
!> point-to-point over COMM_TINKER) and computes the current center of
!> mass of the SMD atoms (cur_xcom, cur_ycom, cur_zcom) from the positions
!> of their owners (MPI_ALLREDUCE).
!> @param[in] init true for the initialization from the keywords, false
!>                 for the update after a domain decomposition change
!> @ingroup params
subroutine ksmd(init)
   use potent
   use sizes
   use keys
   use msmd
   use deriv
   use energi
   use atoms
   use atmtyp
   use inform
   use iounit
   use mdstuf
   use bond
   use angle
   use tors
   use improp
   use bitor
   use domdec
   use mpi
   implicit none


   character(len=100)::file_name1
   character(len=1)::num1
   character(len=2)::num2
   character(len=3)::num3
   character(len=4)::num4
   character(len=5)::num5
   character(len=6)::num6
   character(len=7)::num7
   integer i,j,k,cpt1
   integer ii, jj
   integer next
   integer, allocatable :: reqrec(:)
   logical, allocatable :: smdproc(:)
   integer :: reqsend,ierr,status(MPI_STATUS_SIZE),tagmpi
   real r
   real*8 comsum(4)
   logical init, quit
   logical calccom, manualcom
   logical warning

   character*20 keyword
   character*240 record
   character*240 string
!
   if (deb_Path) write(iout,*), 'ksmd '
!
!
!     Check if initialization or not (LOOP1)
!
   if (init) then
!
!     Initialisation parameters
!
      use_smd_velconst = .false.
      use_smd_forconst = .false.
      use_smdk2 = .false.
      use_atfol = .false.
      calccom = .true.
      manualcom = .false.
      warning = .false.
      smdprocprint = -1
      quit = .true.
      SMDk = 0.0d0
      SMDk2 = 0.0d0
      SMDVel = 0.0d0
      SMDFor = 0.0d0
      SMDoutputFreq = 1
      stock_dedx = 0.0d0
      stock_dedy = 0.0d0
      stock_dedz = 0.0d0
      stock_ensmd = 0.0d0
      atfol = 0
      xcom = 0.0d0
      ycom = 0.0d0
      zcom = 0.0d0
      xdir = 0.0d0
      ydir = 0.0d0
      zdir = 0.0d0
      mtotcom = 0.0d0
      ensmd = 0.0d0
      tsmd = 0.0d0
      SMDdt = 0.001
      tpass = 0
!
!######################################################################
!
!     Check the smd key activation for constant velocity SMD
!
      do i = 1, nkey
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         string = record(next:240)
         if (keyword(1:6) .eq. 'CVSMD ') then
            use_smd_velconst = .true.
            ismdout = 3
            if (rank.eq.0) then
               open (ismdout,file='SMD_output.dat',action="write")
               call promosmd(1)
            end if
         end if
      end do
!
!     Check the smd key activation for constant force SMD
!
      do i = 1, nkey
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         string = record(next:240)
         if (keyword(1:6) .eq. 'CFSMD ') then
            use_smd_forconst = .true.
            ismdout = 3
            if (rank.eq.0) then
               open (ismdout,file='SMD_output.dat',action="write")
               call promosmd(1)
            end if
         end if
      end do
!
!######################################################################
!
!     Assign the desired parameters for the SMD (LOOP2)
!
      if (use_smd_velconst .or. use_smd_forconst) then
!
!     Elastic constant asignment SMDk (own to the both SMD)
!
         if (use_smd_velconst) then
            do i = 1, nkey
               next = 1
               record = keyline(i)
               call gettext (record,keyword,next)
               call upcase (keyword)
               string = record(next:240)
               if (keyword(1:5) .eq. 'SMDK ') then
                  read (string,*,err=10) SMDk
               endif
            end do
         end if
!
!    Transverse elastic constant SMDk2 (own to the both SMD)
!
         if (use_smd_velconst) then
            do i = 1, nkey
               next = 1
               record = keyline(i)
               call gettext (record,keyword,next)
               call upcase (keyword)
               string = record(next:240)
               if (keyword(1:6) .eq. 'SMDK2 ') then
                  use_smdk2 = .true.
                  read (string,*,err=10) SMDk2
               endif
            end do
         end if
!
!    Constant velocity (only own to the constant velocity SMD)
!
         if (use_smd_velconst) then
            do i = 1, nkey
               next = 1
               record = keyline(i)
               call gettext (record,keyword,next)
               call upcase (keyword)
               string = record(next:240)
               if (keyword(1:7) .eq. 'SMDVEL ') then
                  read (string,*,err=10) SMDVel
               endif
            end do
         end if
!
!    Constant force (only own to the constant force SMD)
!
         if (use_smd_forconst) then
            do i = 1, nkey
               next = 1
               record = keyline(i)
               call gettext (record,keyword,next)
               call upcase (keyword)
               string = record(next:240)
               if (keyword(1:7) .eq. 'SMDFOR ') then
                  read (string,*,err=10) SMDFor
               endif
            end do
         end if
!
!    Time step of the SMD force
!
         do i = 1, nkey
            next = 1
            record = keyline(i)
            call gettext (record,keyword,next)
            call upcase (keyword)
            string = record(next:240)
            if (keyword(1:6) .eq. 'SMDDT ') then
               read (string,*,err=10) SMDdt
            endif
         end do
!
!    No rescaling of SMDdt and SMDOUTPUTFREQ with the multiple time step
!    integrators: the SMD bias is only computed with the slow forces
!    (gradfast, gradfast1 and gradint1 switch it off), so esmd1 is called
!    once per (outer) time step and SMDdt is that time step. The
!    integrator is only read for the summary of the SMD output file.
!
         do j = 1, nkey
            next = 1
            record = keyline(j)
            call gettext (record,keyword,next)
            call upcase (keyword)
            string = record(next:240)
            if (keyword(1:11) .eq. 'INTEGRATOR ') then
               call getword (record,integrate,next)
               call upcase (integrate)
            end if
         end do
!
!    Number of atoms assigned to the center of mass (only to the
!    constant velocity SMD) or number of atoms assigned to the
!    constant force (only to the constant force SMD)
!
!    set defaults for the numbers and lists of SMD atoms
!
         ncsmd = -1000
         cpt1 = 1
         allocate (tcsmd(n))
         do i = 1, n
            tcsmd(i) = 0
         end do
         do i = 1, nkey
            next = 1
            record = keyline(i)
            call gettext (record,keyword,next)
            call upcase (keyword)
            string = record(next:240)
            if (keyword(1:9) .eq. 'SMDATOMS ') then
               read (string,*,err=10) ncsmd, j
            end if
         end do
!
!      1st case: SMD atoms are depicted one by one
!
         if (j .gt. 0) then
            do i = 1, nkey
               next = 1
               record = keyline(i)
               call gettext (record,keyword,next)
               call upcase (keyword)
               string = record(next:240)
               if (keyword(1:9) .eq. 'SMDATOMS ') then
                  read (string,*,err=10) ncsmd, (tcsmd(j), j=1,ncsmd)
               end if
            end do
         end if
!
!      2nd case: SMD atoms are depicted like a group: -1 100
!      => Useful to use it for a large number of SMD atoms
!
         if (j .lt. 0) then
            do i = 1, nkey
               next = 1
               record = keyline(i)
               call gettext (record,keyword,next)
               call upcase (keyword)
               string = record(next:240)
               if (keyword(1:9) .eq. 'SMDATOMS ') then
                  read (string,*,err=10) ncsmd, j, k
               end if
            end do
            jj = -j
            ii = 1
            do i = jj, k
               tcsmd(ii) = i
               ii = ii + 1
            end do
         end if
!
!    Manual parametrization of the center of mass (only for the constant
!    velocity SMD
!
         if (use_smd_velconst) then
            do i = 1, nkey
               next = 1
               record = keyline(i)
               call gettext (record,keyword,next)
               call upcase (keyword)
               string = record(next:240)
               if (keyword(1:10) .eq. 'MANUALCOM ') then
                  read (string,*,err=10) xcom, ycom, zcom
                  calccom = .false.
                  manualcom = .true.
               end if
            end do
         end if
!
!    Direction of the steered motion (own to the both SMDs)
!
         do i = 1, nkey
            next = 1
            record = keyline(i)
            call gettext (record,keyword,next)
            call upcase (keyword)
            string = record(next:240)
            if (keyword(1:7) .eq. 'SMDDIR ') then
               read (string,*,err=10) xdir, ydir, zdir
            endif
         end do
!
!    Atom to print in a specific file during the simulation (own to the both SMDs)
!
         do i = 1, nkey
            next = 1
            record = keyline(i)
            call gettext (record,keyword,next)
            call upcase (keyword)
            string = record(next:240)
            if (keyword(1:7) .eq. 'SMDFOL ') then
               if (associated(tabatfol)) deallocate(tabatfol)
               allocate(tabatfol(n))
               use_atfol = .true.
            endif
         end do
         if (use_atfol) then
            do i = 1, ncsmd
               tabatfol(i) = tcsmd(i)
            end do
            atfol = ncsmd
         else
            use_atfol = .false.
         end if
!
!    Assign the frequency output of the data (own to the both SMDs)
!
         do i = 1, nkey
            next = 1
            record = keyline(i)
            call gettext (record,keyword,next)
            call upcase (keyword)
            string = record(next:240)
            if (keyword(1:14) .eq. 'SMDOUTPUTFREQ ') then
               read (string,*,err=10) SMDoutputFreq
            endif
         end do
!
!    Restart process of the SMD procedure
!
         do i = 1, nkey
            next = 1
            record = keyline(i)
            call gettext (record,keyword,next)
            call upcase (keyword)
            string = record(next:240)
            if (keyword(1:12) .eq. 'RESTART-SMD ') then
               read (string,*,err=10) tsmd
            endif
         end do
!
!######################################################################
!
!    Check the validity of the SMD parameters
!
         quit = .false.
10       continue
! #### Check here if any problem of lectures in key file ####
         if (quit) then
            if (rank.eq.0) then
               write(ismdout,11)
11             format(/,'SMDinfo: Error in the lecture of the SMD values!'&
               &,/)
               call promosmd(3)
               call fatal
            end if
         end if
!
! #### Check the validity of mandatory variables ####
!
! Titantron
!
         if (rank.eq.0) write (ismdout,110)
110      format(/,3x,'*************** WARNING ISSUES ***************')
!
! CVSMD case
!
         if (use_smd_velconst) then
            if (SMDk .lt. 0.0d0 .and. rank.eq.0) then
               write (ismdout,21)
21             format(3x,'Problem with SMDk; Negative ',&
               &3x,'Value => has to be a positive real or nul !')
               call promosmd(3)
               call fatal
            end if
            if (SMDk == 0.0d0 .and. rank.eq.0) then
               write (ismdout,22)
22             format(3x,'Problem with SMDk: equal to 0',&
               &/,3x,'=> Check the key file !')
               call promosmd(3)
               call fatal
            end if
            if (SMDVel == 0.0d0 .and. rank.eq.0) then
               write (ismdout,23)
23             format(3x,'WARNING about SMDVel:',&
               &'equal to 0',/,3x,'=> COM will not move !',&
               &/,3x,'Note that : ',/,5x,'1/ If only k1, so it has no sens ...',&
               &/,5x,'2/ If k1 AND k2, it corresponds to',/,5x,&
               &'a restrain-position on the COM')
               warning = .true.
! => We find here a single position restrain !
            end if
            if (SMDVel .lt. 0.0d0 .and. rank.eq.0) then
               write (ismdout,24)
24             format(3x,'Problem with SMDVel: Negative ',&
               &/,3x,'Value => has to be a positive real or nul !')
               call promosmd(3)
               call fatal
            end if
         end if
! CFSMD case
         if (use_smd_forconst) then
            if (SMDFor == 0.0d0 .and. rank.eq.0) then
               write (ismdout,25)
25             format(3x,'Problem with SMDFor : ',&
               &'equal to 0',/,3x,'=> Check the key file !')
               call promosmd(3)
               call fatal
            end if
            if (SMDFor .lt. 0.0d0 .and. rank.eq.0) then
               write (ismdout,20)
20             format(3x,'Problem with SMDFor : ',&
               &'has to be upper than 0',/,3x,'=> Check the key file !')
               call promosmd(3)
               call fatal
            end if
         end if
! CVSMD and CFSMD both cases

         if (ncsmd .eq. -1000 .and. rank.eq.0) then
            write (ismdout,26)
26          format(3x,'Problem with SMDatoms :',/,3x,&
            &'Missing keyword in the key file !',/,3x,&
            &'=> Check the key file !')
            call promosmd(3)
            call fatal
         end if
         if (ncsmd .le. 0 .and. rank.eq.0) then
            write (ismdout,27)
27          format(3x,'Problem with SMDatoms :',/,3x,&
            &'the first number has to be strictely positive !',/,3x,&
            &'=> Check the key file !')
            call promosmd(3)
            call fatal
         end if
         do i = 1, ncsmd
            if (tcsmd(i) .le. 0 .and. rank.eq.0) then
               write (ismdout,28)
28             format(3x,'Problem with the SMDatoms : ',/,3x,&
               &'bad number of atoms',/,3x,'=> Check the key file !')
               call promosmd(3)
               call fatal
            end if
         end do
!
! #### Check the validity of optional variables ####
! CVSMD case
         if (use_smdk2) then
            if (SMDk2 .lt. 0.0d0 .and. rank.eq.0) then
               write (ismdout,200)
200            format(3x,'Problem with SMDk2 : has to be',&
               &'positive',/,3x,'=> Check the key file !')
               call promosmd(3)
               call fatal
            end if
         end if
         if (tsmd .lt. 0 .and. rank.eq.0) then
            write (ismdout,201)
201         format(3x,'Problem with Restart-SMD: '/,3x,'has to be&
            & strictely positive',/,3x,'=> Check the key file !')
            call promosmd(3)
            call fatal
         end if
! CVSMD and CFSMD both cases
         if (SMDdt .le. 0 .and. rank.eq.0) then
            write (ismdout,202)
202         format(3x,'Problem with SMDdt: '/,3x,'has to be&
            & strictely positive',/,3x,'=> Check the key file !')
            call promosmd(3)
            call fatal
         end if
         if (SMDoutputFreq .le. 0 .and. rank.eq.0) then
            write (ismdout,203)
203         format(3x,'Problem with SMDoutputFreq : ',/,3x,'has to be&
            & strictely positive',/,3x,'=> Check the key file !')
            call promosmd(3)
            call fatal
         end if
!
!  End of the check point
!
         if ((warning .eqv. .false.) .and. (rank .eq. 0)) then
            write (ismdout,207)
207         format(3x,'No WARNING was observed',/,3x,&
            &'=> all parameters seem to be good :D')
            call promosmd(2)
         end if
         if (rank.eq.0) write (ismdout,208)
208      format(3x,46('*'),/,/)
!
!#############################################################
!    Sum of the used parameters within the smd output file
!#############################################################
!
         if (rank.eq.0) then
            write (ismdout,500)
500         format(3x,44('*'),/,&
            &3x,10('*'),' Initial SMD parameters ',10('*'),/,&
            &3x,44('*'),/)
!
!    Type of SMD used (CVSMD or CFSMD)
!
            if (use_smd_velconst) write (ismdout,501)
501         format(/,3x,'Type of SMD used : Constant velocity SMD')
            if (use_smd_forconst) write (ismdout,502)
502         format(/,3x,'Type of SMD used : Constant force SMD')
!
!    Type of integrator used
!
            write (ismdout,503) integrate
503         format(/,3x,'Integrator used : ', a)
!
!    Restart process
!
            if(tsmd .ne. 0.0d0) write (ismdout,5070) tsmd
5070        format(/,3x,10('*'),'SMD Restart process activated !',10('*'),&
            &/,3x,'Time step considered : ',f15.5,' ps')
!
!    Periodicity of the printage in the output file
!
            write (ismdout,5071) SMDoutputFreq
5071        format(/,3x,'Frequency for the printing : ', i10)
!
!    Parameters for the CVSMD
!
            if (use_smd_velconst) then
               write (ismdout,508) SMDk
508            format(/,3x,'k = ', f6.3, ' kcal/mol.A^2')
               if (use_smdk2) write (ismdout,509) SMDk2
509            format(3x,'Additional transverse spring added k2 = ', f6.3,&
               &' kcal/mol.A^2')
               write (ismdout,510) SMDVel
510            format(3x,'Velocity of the pulling SMDVel = ', f12.6,&
               &' A/ps')
               write (ismdout,511) SMDdt
511            format(3x,'Time step SMDdt of the SMD = ', f12.6, ' ps')
               write (ismdout,512) SMDVel*SMDdt*10**6
512            format(3x,'Total predicted stretching distance: ',&
               &f12.6, ' Angstrom/ns')
            end if
!
!    Parameters for the CFSMD
!
            if (use_smd_forconst) write (ismdout,513) SMDFor
513         format(3x,'SMDFor = ', f6.3, ' kcal/mol/A')
!
!    Parameters for the COM and fixed atom
!
            if (use_smd_velconst) then
               write (ismdout,516)
516            format(/,3x,'************* COM AND DIRECTION VECTOR ',&
               &'DEFINITION *************')
               if(.not. calccom) write(ismdout,517)
517            format(3x,'COM has been defined manually !')
               if(.not. calccom) write(ismdout,518) xcom, ycom, zcom
518            format(3x,'Manual coordinates read :',/,3x,3f8.3)
               write (ismdout,519) ncsmd
519            format(3x,'Number of SMD atoms considered : ', i6)
               cpt1 = 1
               do i = 1, ncsmd
                  write (ismdout,520) tcsmd(cpt1)
520               format(3x,'Atoms ID : ', i6)
                  cpt1 = cpt1 + 1
               end do
            end if
            if (use_smd_forconst) then
               write (ismdout,516)
               write (ismdout,521)
521            format(3x,'Number of SMD atoms considered : ', i6)
               cpt1 = 1
               do i = 1, ncsmd
                  write (ismdout,522) tcsmd(cpt1)
522               format(3x,'Atoms ID : ', i6)
                  cpt1 = cpt1 + 1
               end do
            end if
            write (ismdout,523) xdir, ydir, zdir
523         format(3x,'Initial direction vector read for the SMD : ',&
            &/,3x,3f8.3)
            if (xdir.eq.0 .and. ydir.eq.0 .and. zdir.eq.0) then
               write (ismdout,524)
524            format(3x,'WARNING about the direction vector !',/,3x,&
               &'=> Is equal to 0, so your COM will be restrain at its',&
               &/,3x,'initial position !')
            end if
            write (ismdout,525)
525         format(3x,63('*'))
!
!    ATFOL procedure sum up
!
            if (use_smd_velconst) then
               write (ismdout,526)
526            format(/,3x,'*************** SMDfol ',&
               &'procedure ****************')
               if (.not. use_atfol) then
                  write(ismdout,530)
530               format(3x,'No SMDatfol keyword has been recognized !')
               end if
               if (use_atfol) then
                  write(ismdout,531) ncsmd
531               format(3x,'Number of selected SMDatfol: ', i6)
                  do i = 1, ncsmd
                     write(ismdout,532) tabatfol(i)
532                  format(3x,'Atoms ID: ', i6)
                  end do
               end if
               write (ismdout,536)
536            format(3x,49('*'),/)
            end if
         end if ! End rank 0 for writting outputfile
!
!    End of the init condition (LOOP2)
!
      end if
!
!    End of the init condition (LOOP1)
!
   end if
!
!######################################################################
!
!    Assignation of the corresponded atoms to the right processor
!
!######################################################################
!
!    Allocation and deallocation of tables
!
   if (init) then ! LOOP1
      if (use_smd_velconst .or. use_smd_forconst) then ! LOOP2
         if (associated(nsmdglob)) deallocate(nsmdglob)
         if (associated(dedx)) deallocate(dedx)
         if (associated(dedy)) deallocate(dedy)
         if (associated(dedz)) deallocate(dedz)
         allocate(nsmdglob(ncsmd))
         allocate(dedx(n),dedy(n),dedz(n))
!
!    Initialization of the tables
!
         do i = 1, n
            dedx(i) = 0.0d0
            dedy(i) = 0.0d0
            dedz(i) = 0.0d0
         end do
      end if ! LOOP2
   end if ! LOOP1
!
!    => FROM HERE, PART WHICH IS UPLOADED EVERY STEP
!       OF THE DYNAMIC PROCEDURE
!       (not at the initialization, which comes before the domain
!       decomposition: mechanic_init_para or mechanic_up_para call
!       ksmd(.false.) before the first gradient)
!
!###############################################
!################ MPI PROCEDURE ################
!###############################################
!
!    SMD atoms
!
   if ((use_smd_velconst .or. use_smd_forconst) .and. .not.init) then ! LOOP1
      smdprocprint = -1
      nsmdloc = 0
      do i = 1, ncsmd
         ismd = tcsmd(i)
         if (repart(ismd).eq.rank) then
            nsmdloc = nsmdloc + 1
            nsmdglob(nsmdloc) = ismd
            if (i==1) then
               smdprocprint = rank
            end if
         end if
      end do
!
!     the rank of the process that will compute the com data is sent to the master
!
      if (rank.eq.0) then
!
         allocate(reqrec(nproc))
         allocate(smdproc(nproc))
         smdproc = .false.
         do i = 1, nproc-1
            tagmpi = i + 1
            call MPI_IRECV(smdproc(i),1,MPI_LOGICAL,i,tagmpi,&
            &COMM_TINKER,reqrec(i),ierr)
         end do
         do i = 1, nproc-1
            tagmpi = i + 1
            call MPI_WAIT(reqrec(i),status,ierr)
         end do
!
         do i = 1, nproc-1
            if (smdproc(i)) then
               smdprocprint = i
            end if
         end do
!
         deallocate(reqrec,smdproc)
!
      else
         tagmpi = rank+1
         call MPI_ISEND((smdprocprint.eq.rank),1,MPI_LOGICAL,0,tagmpi,&
         &COMM_TINKER,reqsend,ierr)
         call MPI_WAIT(reqsend,status,ierr)
      end if
   end if ! LOOP1
!
!#####################################################
!### Current COM calculation for the SMD procedure ###
!#####################################################
!
!    each process sums its own SMD atoms (only their positions are
!    current on it), then the sums are reduced over all the processes
!
   if ((use_smd_velconst .or. use_smd_forconst) .and. .not.init) then ! LOOP1
      cur_xcom = 0.0d0
      cur_ycom = 0.0d0
      cur_zcom = 0.0d0
      curmtotcom = 0.0d0
      do i = 1, ncsmd
         j = tcsmd(i)
         if (repart(j).ne.rank) cycle
         cur_xcom = cur_xcom + x(j)*mass(j)
         cur_ycom = cur_ycom + y(j)*mass(j)
         cur_zcom = cur_zcom + z(j)*mass(j)
         curmtotcom = curmtotcom + mass(j)
      end do
      if (nproc.gt.1) then
         comsum(1) = cur_xcom
         comsum(2) = cur_ycom
         comsum(3) = cur_zcom
         comsum(4) = curmtotcom
         call MPI_ALLREDUCE(MPI_IN_PLACE,comsum,4,MPI_REAL8,MPI_SUM,&
         &COMM_TINKER,ierr)
         cur_xcom = comsum(1)
         cur_ycom = comsum(2)
         cur_zcom = comsum(3)
         curmtotcom = comsum(4)
      end if
      cur_xcom = cur_xcom/curmtotcom
      cur_ycom = cur_ycom/curmtotcom
      cur_zcom = cur_zcom/curmtotcom
   end if ! LOOP1
!
!    => HERE IS THE END OF THE UPLOADED PROCEDURE !
!
!######################################################################
!
!    Calculation of the initial center of mass coordinates
!
!######################################################################
!
!    Initial center of mass coordinates
!
   if (init) then ! LOOP1
      if (use_smd_velconst .and. calccom) then ! LOOP2
         xcom = 0.d0
         ycom = 0.d0
         zcom = 0.d0
         mtotcom = 0.d0
         do i = 1, ncsmd
            j = tcsmd(i)
            xcom = xcom + x(j)*mass(j)
            ycom = ycom + y(j)*mass(j)
            zcom = zcom + z(j)*mass(j)
            mtotcom = mtotcom + mass(j)
         end do
         xcom = xcom/mtotcom
         ycom = ycom/mtotcom
         zcom = zcom/mtotcom
!
!    Update the coordinates within the smd outputfile
!
         if (rank.eq.0) then
            write (ismdout,525)
            write (ismdout,1000) xcom, ycom, zcom
1000        format(3x,'No manual COM has been specified.',&
            &/,3x,'An automatic COM is generated according to the COM of',&
            &' each'/,3x,'SMD atoms considered.',&
            &/,3x,'Automatic coordinates of the SMD COM : ',/,5x,&
            &3f12.3)
            write (ismdout,525)
         end if
      end if ! LOOP2
      if (use_smd_velconst .and. .not. calccom) then ! LOOP2
         do i = 1, ncsmd
            j = tcsmd(i)
            mtotcom = mtotcom + mass(j)
         end do
      end if ! LOOP2
   end if ! LOOP1
!
!    Normalisation of the steered motion vector
!
   if (init) then ! LOOP1
      if (    use_smd_velconst&
      &.or.use_smd_forconst .and. calccom) then ! LOOP2
         r = sqrt(xdir*xdir + ydir*ydir + zdir*zdir)
         if (r .ne. 1 .and. r .ne. 0) then ! LOOP3
            xdir = xdir/r
            ydir = ydir/r
            zdir = zdir/r
            if (rank.eq.0) then
               write (ismdout,1001)
1001           format(/,3x,'********** NORMALISATION OF THE SMD ',&
               &'VECTOR **********')
               write (ismdout,1002) 1.0/sqrt(r)
1002           format(3x,'Normalization of the motion directory ',&
               &'vector done, factor = ',f6.3)
               write (ismdout,1003) xdir, ydir, zdir
1003           format(3x,'Normalized motion directory vector: ',/,5x,&
               &3g16.9)
               write (ismdout,1004)
1004           format(3x,'***************************************',&
               &'**************')
            end if
         else
            if (rank.eq.0) then
               write (ismdout,1001)
               write (ismdout,1005)
               write (ismdout,1004)
1005           format(3x,'No normalization of the direction vector',&
               &' is needed !')
            end if
         end if ! LOOP3
!
!    End of the conditional loop and the initializationn
!
      end if ! LOOP2
!
!    Initialization of the main SMD output file
!
      if (use_smd_velconst .and. rank.eq.0) then
         write (ismdout,2000)
2000     format (/,'SMDinfo',3x,'Step',9x,'xCOM',6x,'yCOM',6x,&
         &'zCOM',8x,'Fx',8x,'Fy',8x,'Fz')
      end if
      if (use_smd_forconst .and. rank.eq.0) then
         write (ismdout,2001)
2001     format (/,'SMDinfo',3x,'Step',9x,'xCOM',6x,'yCOM',6x,&
         &'zCOM')
      end if
!
!    Initialization of SMD output files for atoms
!
      if (use_smd_velconst .and. use_atfol .and. rank.eq.0) then
         do i = 1, atfol
            if (tabatfol(i) .lt. 10) then
               write(num1,'(i1)') tabatfol(i)
               file_name1 = "SMD"//num1//".dat"
               open(1000+tabatfol(i),file=file_name1,action='write')
               write (1000+tabatfol(i),*)&
               &'Index file of atom ', tabatfol(i)
               if (use_smd_velconst) write (1000+tabatfol(i),1006)
               close (1000+tabatfol(i))
1006           format(/,2x,'IATOM',2x,'TIMESTEP',2x,11x,&
               &'X',4x,7x,'Y',4x,7x,'Z',4x,6x,'FX',4x,6x,'FY',4x,6x,'FZ',4x,/)
            end if
            if (tabatfol(i) .ge. 10 .and. tabatfol(i) .lt. 100) then
               write(num2,'(i2)') tabatfol(i)
               file_name1 = "SMD"//num2//".dat"
               open(1000+tabatfol(i),file=file_name1,action='write')
               write (1000+tabatfol(i),*)&
               &'Index file of atom ', tabatfol(i)
               if (use_smd_velconst) write (1000+tabatfol(i),1006)
               close (1000+tabatfol(i))
            end if
            if (tabatfol(i) .ge. 100 .and. tabatfol(i) .lt. 1000) then
               write(num3,'(i3)') tabatfol(i)
               file_name1 = "SMD"//num3//".dat"
               open(1000+tabatfol(i),file=file_name1,action='write')
               write (1000+tabatfol(i),*)&
               &'Index file of atom ', tabatfol(i)
               if (use_smd_velconst) write (1000+tabatfol(i),1006)
               close (1000+tabatfol(i))
            end if
            if (tabatfol(i) .ge. 1000 .and. tabatfol(i) .lt. 10000) then
               write(num4,'(i4)') tabatfol(i)
               file_name1 = "SMD"//num4//".dat"
               open(1000+tabatfol(i),file=file_name1,action='write')
               write (1000+tabatfol(i),*)&
               &'Index file of atom ', tabatfol(i)
               if (use_smd_velconst) write (1000+tabatfol(i),1006)
               close (1000+tabatfol(i))
            end if
            if (tabatfol(i) .ge. 10000 .and. tabatfol(i)&
            &.lt. 100000) then
               write(num5,'(i5)') tabatfol(i)
               file_name1 = "SMD"//num5//".dat"
               open(1000+tabatfol(i),file=file_name1,action='write')
               write (1000+tabatfol(i),*)&
               &'Index file of atom ', tabatfol(i)
               if (use_smd_velconst) write (1000+tabatfol(i),1006)
               close (1000+tabatfol(i))
            end if
            if (tabatfol(i) .ge. 100000 .and. tabatfol(i)&
            &.lt. 1000000) then
               write(num6,'(i6)') tabatfol(i)
               file_name1 = "SMD"//num6//".dat"
               open(1000+tabatfol(i),file=file_name1,action='write')
               write (1000+tabatfol(i),*)&
               &'Index file of atom ', tabatfol(i)
               if (use_smd_velconst) write (1000+tabatfol(i),1006)
               close (1000+tabatfol(i))
            end if
            if (tabatfol(i) .ge. 1000000 .and. tabatfol(i)&
            &.lt. 10000000) then
               write(num7,'(i7)') tabatfol(i)
               file_name1 = "SMD"//num7//".dat"
               open(1000+tabatfol(i),file=file_name1,action='write')
               write (1000+tabatfol(i),*)&
               &'Index file of atom ', tabatfol(i)
               if (use_smd_velconst) write (1000+tabatfol(i),1006)
               close (1000+tabatfol(i))
            end if
         end do
      end if
   end if ! LOOP1
   return
end
