!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #############################################################
!     ##                                                         ##
!     ##  program analyze  --  energy partitioning and analysis  ##
!     ##                                                         ##
!     #############################################################
!
!> @file analyze.f90
!> @brief The analyze program: energy components and dipole moments of each frame.
!
!> @brief Computes and displays the total potential energy and its
!> components, the total dipole moment or the molecular dipole moments.
!>
!> Initializes and finalizes MPI around analyze_bis.
!> @ingroup programs
program analyze
   use mpi
   implicit none
   integer ierr
   call MPI_INIT(ierr)
   call analyze_bis
   call MPI_BARRIER(MPI_COMM_WORLD,ierr)
   call MPI_FINALIZE(ierr)
end
!
!> @brief Driver of the analyze program: sets up the system and runs the
!> requested analyses on every structure of the xyz archive or dcd file.
!>
!> The analysis types come from the next command line argument: E (energy
!> and its components, enrgyze and partyze), D (total dipole moment,
!> totaldipole) and M (molecular dipole moments, dipolemol); any other letter
!> is fatal. Collective over COMM_TINKER.
!> @ingroup programs
subroutine analyze_bis
   use dcdmod
   use domdec
   use files
   use inform
   use iounit
   use mpi
   use potent
   implicit none
   integer i,ixyz,ierr
   integer frame
   integer freeunit
   integer trimtext
   real*8 energy
   logical doenergy,dodipoltot,dodipolmol
   logical exist
   character*1 letter
   character*240 string
   character*240 xyzfile
   character*240 dcdfile
   type(dcdinfo_t) :: dcdinfo
!
   ! Sign running program
   app_id = analyze_a
!
!     initializing use_grad
!
   use_grad = .false.
!
!     set up the structure and mechanics calculation
!
   call initial
   call getxyz
   nproc = nproctot
   call initmpi
   call unitcell
   call cutoffs
   call lattice
!
!     get parameters
!
   call mechanic
!
!     setup for MPI
!
   call drivermpi
   call kewald_2
!
!     get the desired types of analysis to be performed
!
   call nextarg (string,exist)
   if (.not. exist) then
      if (rank.eq.0) write (iout,10)
10    format (/,' The TINKER Analysis Facility can Provide :',&
      &/,' Total Potential Energy and its Components [E]',&
      &/,' Total Dipolar Moment [D]',&
      &/,' Molecular Dipolar Moments [M]')
20    continue
      if (ranktot.eq.0) write (iout,30)
30    format (/,' You Need To Enter the Desired Analysis Types',&
      &' [E,D,M] ')
      call MPI_BARRIER(COMM_TINKER,ierr)
      call fatal
!30    format (/,' Enter the Desired Analysis Types',&
!      &' [E,D,M] :  ',$)
!      read (input,40,err=20)  string
!40    format (a240)
   end if
!
!     set option control flags based desired analysis types
!
   doenergy = .false.
   dodipoltot = .false.
   dodipolmol = .false.
   call upcase (string)
   do i = 1, trimtext(string)
      letter = string(i:i)
      if (letter .eq. 'E')  then
        doenergy = .true.
      else if (letter .eq. 'D')  then
        dodipoltot = .true.
      else if (letter .eq. 'M')  then
        dodipolmol = .true.
      else
        if (ranktot.eq.0) write (iout,30)
        call MPI_BARRIER(COMM_TINKER,ierr)
        call fatal
      end if
   end do
!
!     reopen the coordinates file and read the first structure
!
   frame = 0
   if (dcdio) then
      dcdfile = filename(1:leng)//'.dcd'
      call dcdfile_open(dcdinfo,dcdfile)
      call dcdfile_read_header(dcdinfo,.false.)
      call dcdfile_read_next(dcdinfo)
      call dcdfile_skip_next(dcdinfo,0)
   else
      ixyz = freeunit ()
      xyzfile = filename
      call suffix (xyzfile,'xyz','old')
      open (unit=ixyz,file=xyzfile,status ='old')
      rewind (unit=ixyz)
      call readxyz (ixyz)
   end if
!
!     perform analysis for each successive coordinate structure
!
   do while (.not. abort)
      frame = frame + 1
      if (frame .gt. 1) then
         if (rank.eq.0) write (iout,90)  frame
90       format (/,' Analysis for Archive Structure :',8x,i8)
      end if
!
!        the box shape can change between frames
!
      call lattice
!
!       setup for MPI
!
      call ddpme3d
      call reassignpme(.true.)
      call reinitnl(0)
      call mechanic_up_para(0)
      call nblist(0)
!
!     make the call to compute the potential energy
!
      if (doenergy)  call enrgyze
!
!     make the call to compute the induced dipoles and the total dipolar moments
!
      if (dodipoltot)  then
         call analysis(energy)
         call totaldipole
      end if
      if (dodipolmol)  then
         call analysis(energy)
         call dipolemol
      end if
!
!     energy partitioning by potential energy components
!
      if (doenergy) then
         if (rank.eq.0) call partyze
      end if
!
!     attempt to read next structure from the coordinate file
!
      if (.not.dcdio) then
         call readxyz (ixyz)
      else
         call dcdfile_read_next(dcdinfo)
         call dcdfile_skip_next(dcdinfo,0)
      end if
   end do
!
!     perform any final tasks before program exit
!
   if (dcdio) then
      call dcdfile_close(dcdinfo)
   else
      close (unit=ixyz)
   end if
   call final
   return
end
!
