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
!     "ksmd" checks the smd activation and assign the necessary
!     parameters enters in the key file
!
!
#include "tinker_macro.h"
subroutine ksmd(init)
   use angle
   use atomsMirror
   use atmtyp
   use bitor
   use bond
   use deriv
   use domdec
   use parallel, only: get_domain_comm
   use energi
   use config, only: fetch_key, has_key
   use iounit
   use improp
   use inform ,only:deb_path
   use mdstuf
   use msmd
   use mpi
   use potent
   use sizes
   use status, only: clear_status, failed, status_t
   use tinheader
   use tors
   implicit none


   character(len=100)::file_name1
   character(len=1)::num1
   character(len=2)::num2
   character(len=3)::num3
   character(len=4)::num4
   character(len=5)::num5
   character(len=6)::num6
   character(len=7)::num7
   integer i,j,cpt1
   integer nsmdcap
   integer ismd !temporary SMD atom number during the processors distrubution
   integer, allocatable :: reqrec(:)
   logical, allocatable :: smdproc(:)
   integer :: reqsend,ierr,mpi_state(MPI_STATUS_SIZE),tagmpi
   real r
   logical init, quit
   logical calccom, manualcom
   logical warning

   type(status_t) key_status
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
      calccom   = .true.
      manualcom = .false.
      warning   = .false.
      smdprocprint = -1
      quit      = .true.
      SMDk      = 0.0_ti_p
      SMDk2     = 0.0_ti_p
      SMDVel    = 0.0_ti_p
      SMDFor    = 0.0_ti_p
      SMDoutputFreq = 1
      stock_dedx    = 0.0_ti_p
      stock_dedy    = 0.0_ti_p
      stock_dedz    = 0.0_ti_p
      stock_ensmd   = 0.0_ti_p
      atfol   = 0
      xcom = 0.0_ti_p
      ycom = 0.0_ti_p
      zcom = 0.0_ti_p
      xdir = 0.0_ti_p
      ydir = 0.0_ti_p
      zdir = 0.0_ti_p
      mtotcom = 0.0_ti_p
      ensmd   = 0.0_ti_p
      tsmd    = 0.0_ti_p
      SMDdt   = 0.001
      tpass   = 0

      if (deb_path) print*,'ksmd'
!
!######################################################################
!
!     Check the smd key activation for constant velocity SMD
!
      if (has_key('CVSMD')) then
         use_smd_velconst = .true.
         ismdout = 3
         if (rank.eq.0) then
            open (ismdout,file='SMD_output.dat',action="write")
            call promosmd(1)
         end if
      end if
!
!     Check the smd key activation for constant force SMD
!
      if (has_key('CFSMD')) then
         use_smd_forconst = .true.
         ismdout = 3
         if (rank.eq.0) then
            open (ismdout,file='SMD_output.dat',action="write")
            call promosmd(1)
         end if
      end if
!
!######################################################################
!
!     Assign the desired parameters for the SMD (LOOP2)
!
      if (use_smd_velconst .or. use_smd_forconst) then
         call read_smd_keys(key_status)
!
!######################################################################
!
!    Check the validity of the SMD parameters
!
         quit = failed(key_status)
! #### Check here if any problem of lectures in key file ####
         if (quit) then
            if (rank.eq.0) then
               write(ismdout,11)
11             format(/,'SMDinfo: Error in the lecture of the SMD values!'&
                  &,/)
               write(ismdout,'(a,/)') trim(key_status%message)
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
            if (SMDk .lt. 0.0_ti_p .and. rank.eq.0) then
               write (ismdout,21)
21             format(3x,'Problem with SMDk; Negative ',&
                  &3x,'Value => has to be a positive real or nul !')
               call promosmd(3)
               call fatal
            end if
            if (SMDk == 0.0_ti_p .and. rank.eq.0) then
               write (ismdout,22)
22             format(3x,'Problem with SMDk: equal to 0',&
                  &/,3x,'=> Check the key file !')
               call promosmd(3)
               call fatal
            end if
            if (SMDVel == 0.0_ti_p .and. rank.eq.0) then
               write (ismdout,23)
23             format(3x,'WARNING about SMDVel:',&
                  &'equal to 0',/,3x,'=> COM will not move !',&
                  &/,3x,'Note that : ',/,5x,'1/ If only k1, so it has no sens ...',&
                  &/,5x,'2/ If k1 AND k2, it corresponds to',/,5x,&
                  &'a restrain-position on the COM')
               warning = .true.
! => We find here a single position restrain !
            end if
            if (SMDVel .lt. 0.0_ti_p .and. rank.eq.0) then
               write (ismdout,24)
24             format(3x,'Problem with SMDVel: Negative ',&
                  &/,3x,'Value => has to be a positive real or nul !')
               call promosmd(3)
               call fatal
            end if
         end if
! CFSMD case
         if (use_smd_forconst) then
            if (SMDFor == 0.0_ti_p .and. rank.eq.0) then
               write (ismdout,25)
25             format(3x,'Problem with SMDFor : ',&
                  &'equal to 0',/,3x,'=> Check the key file !')
               call promosmd(3)
               call fatal
            end if
            if (SMDFor .lt. 0.0_ti_p .and. rank.eq.0) then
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
            if (SMDk2 .lt. 0.0_ti_p .and. rank.eq.0) then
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
            if(tsmd .ne. 0.0_ti_p) write (ismdout,5070) tsmd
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
!$acc update device(tcsmd)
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
!$acc enter data create(nsmdglob)
!
!      Initialization of the tables
!
         do i = 1, n
            dedx(i) = 0.0_re_p
            dedy(i) = 0.0_re_p
            dedz(i) = 0.0_re_p
         end do
      end if ! LOOP2
   end if ! LOOP1
!
!    => FROM HERE, PART WHICH IS UPLOADED EVERY STEP
!       OF THE DYNAMIC PROCEDURE
!
!###############################################
!################ MPI PROCEDURE ################
!###############################################
!
!    SMD atoms
!
   if (use_smd_velconst .or. use_smd_forconst) then ! LOOP1
      smdprocprint = -1
      nsmdloc = 0
!$acc parallel loop async default(present) &
!$acc         copy(nsmdloc)
      do i = 1, ncsmd
         ismd = tcsmd(i)
         if (repart(ismd).eq.rank) then
!$acc atomic capture
            nsmdloc = nsmdloc + 1
            nsmdcap = nsmdloc
!$acc end atomic
            nsmdglob(nsmdcap) = ismd
         end if
      end do
      if (ncsmd.gt.0) then
         smdprocprint = rank
      end if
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
               &get_domain_comm(),reqrec(i),ierr)
         end do
         do i = 1, nproc-1
            tagmpi = i + 1
            call MPI_WAIT(reqrec(i),mpi_state,ierr)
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
            &get_domain_comm(),reqsend,ierr)
         call MPI_WAIT(reqsend,mpi_state,ierr)
      end if
   end if ! LOOP1
!
!#####################################################
!### Current COM calculation for the SMD procedure ###
!#####################################################
!
   if (use_smd_velconst .or. use_smd_forconst) then ! LOOP1
      cur_xcom = 0.0_ti_p
      cur_ycom = 0.0_ti_p
      cur_zcom = 0.0_ti_p
      curmtotcom = 0.0_ti_p
!$acc parallel loop default(present) async &
!$acc    reduction(+:cur_xcom,cur_ycom,cur_zcom,curmtotcom)
      do i = 1, ncsmd
         j = tcsmd(i)
         cur_xcom   = cur_xcom + x(j)*mass(j)
         cur_ycom   = cur_ycom + y(j)*mass(j)
         cur_zcom   = cur_zcom + z(j)*mass(j)
         curmtotcom = curmtotcom + mass(j)
      end do
!$acc wait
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
         xcom = 0._ti_p
         ycom = 0._ti_p
         zcom = 0._ti_p
         mtotcom = 0._ti_p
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
   end if ! LOOP1
   return
contains

   ! Reads the SMD keywords; the first malformed value ends the read.
   subroutine read_smd_keys(key_status)
      type(status_t), intent(out) :: key_status
      integer i,j,k,ii,next
      integer head2(2),head3(3)
      integer, allocatable :: atom_list(:)
      real(r_p) vec3(3)
      character*240 string

      call clear_status(key_status)
!
!    Number of atoms assigned to the center of mass (only to the
!    constant velocity SMD) or number of atoms assigned to the
!    constant force (only to the constant force SMD)
!
!    set defaults for the numbers and lists of SMD atoms
!
      ncsmd = -1000
      allocate (tcsmd(n))
!$acc enter data create(tcsmd)
      do i = 1, n
         tcsmd(i) = 0
      end do
!
!    Elastic constant SMDk (own to the constant velocity SMD), transverse
!    elastic constant SMDk2 and constant velocity
!
      if (use_smd_velconst) then
         call fetch_key('SMDK',SMDk,key_status)
         if (failed(key_status)) return
         if (has_key('SMDK2')) then
            use_smdk2 = .true.
            call fetch_key('SMDK2',SMDk2,key_status)
            if (failed(key_status)) return
         end if
         call fetch_key('SMDVEL',SMDVel,key_status)
         if (failed(key_status)) return
      end if
!
!    Constant force (only own to the constant force SMD)
!
      if (use_smd_forconst) then
         call fetch_key('SMDFOR',SMDFor,key_status)
         if (failed(key_status)) return
      end if
!
!    Time step of the SMD force. No rescaling with the multiple time step
!    integrators: their fast and intermediate forces switch the SMD bias
!    off (gradfast, gradient_helper), so esmd1 runs once per (outer) time
!    step and SMDdt is that time step.
!
      if (has_key('SMDDT')) then
         call fetch_key('SMDDT',SMDdt,key_status)
         if (failed(key_status)) return
         string = integrate
         call fetch_key('INTEGRATOR',string,key_status)
         if (failed(key_status)) return
         next = 1
         call getword (string,integrate,next)
         call upcase (integrate)
      end if
!
!      1st case: SMD atoms are depicted one by one
!
!      2nd case: SMD atoms are depicted like a group: -1 100
!      => Useful to use it for a large number of SMD atoms
!
      j = 0
      if (has_key('SMDATOMS')) then
         call fetch_key('SMDATOMS',head2,key_status)
         if (failed(key_status)) return
         ncsmd = head2(1)
         j = head2(2)
      end if
      if (j .gt. 0) then
         allocate (atom_list(ncsmd+1))
         call fetch_key('SMDATOMS',atom_list,key_status)
         if (failed(key_status)) return
         tcsmd(1:ncsmd) = atom_list(2:ncsmd+1)
      else if (j .lt. 0) then
         call fetch_key('SMDATOMS',head3,key_status)
         if (failed(key_status)) return
         ncsmd = head3(1)
         k = head3(3)
         ii = 1
         do i = -head3(2), k
            tcsmd(ii) = i
            ii = ii + 1
         end do
      end if
!
!    Manual parametrization of the center of mass (only for the constant
!    velocity SMD
!
      if (use_smd_velconst .and. has_key('MANUALCOM')) then
         vec3 = [xcom,ycom,zcom]
         call fetch_key('MANUALCOM',vec3,key_status)
         if (failed(key_status)) return
         xcom = vec3(1)
         ycom = vec3(2)
         zcom = vec3(3)
         calccom = .false.
         manualcom = .true.
      end if
!
!    Direction of the steered motion (own to the both SMDs)
!
      vec3 = [xdir,ydir,zdir]
      call fetch_key('SMDDIR',vec3,key_status)
      if (failed(key_status)) return
      xdir = vec3(1)
      ydir = vec3(2)
      zdir = vec3(3)
!
!    Atom to print in a specific file during the simulation (own to the both SMDs)
!
      if (has_key('SMDFOL')) then
         if (associated(tabatfol)) deallocate(tabatfol)
         allocate(tabatfol(n))
         use_atfol = .true.
      endif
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
      call fetch_key('SMDOUTPUTFREQ',SMDoutputFreq,key_status)
      if (failed(key_status)) return
!
!    Restart process of the SMD procedure
!
      call fetch_key('RESTART-SMD',tsmd,key_status)
   end subroutine read_smd_keys
end

subroutine ksmd_recom
   use atoms    ,only:x,y,z
   use atmtyp   ,only:mass
   use tinheader,only:ti_p,re_p
   use potent   ,only:use_smd_velconst,use_smd_forconst
   use msmd
   implicit none
   integer i,j
!
!#####################################################
!### Current COM calculation for the SMD procedure ###
!#####################################################
!
   if (use_smd_velconst .or. use_smd_forconst) then ! LOOP1
      cur_xcom   = 0.0_re_p
      cur_ycom   = 0.0_re_p
      cur_zcom   = 0.0_re_p
      curmtotcom = 0.0_re_p
!$acc parallel loop default(present) async &
!$acc    reduction(+:cur_xcom,cur_ycom,cur_zcom,curmtotcom)
      do i = 1, ncsmd
         j = tcsmd(i)
         cur_xcom   = cur_xcom + x(j)*mass(j)
         cur_ycom   = cur_ycom + y(j)*mass(j)
         cur_zcom   = cur_zcom + z(j)*mass(j)
         curmtotcom = curmtotcom + mass(j)
      end do
!$acc wait
      cur_xcom = cur_xcom/curmtotcom
      cur_ycom = cur_ycom/curmtotcom
      cur_zcom = cur_zcom/curmtotcom
   end if ! LOOP1
end
