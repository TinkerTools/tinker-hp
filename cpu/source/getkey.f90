!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine getkey  --  find and store contents of keyfile  ##
!     ##                                                             ##
!     #################################################################
!
!> @file getkey.f90
!> @brief Reading of the keyfile and first parsing of the command line.
!
!> @brief Finds a valid keyfile and stores its contents as line images for subsequent
!> keyword parameter searching.
!>
!> The keyfile is the one given with -k on the command line (the first -k after the
!> argument naming the current coordinate file, else the last -k), else the base
!> name of the system with .key, else tinker.key; through the Python interface, filename_ext
!> and the keywords given through the C interface (append_python_keywords). Fills
!> nkey and keyline, echoes the ECHO lines, and reads the keywords needed before the
!> setup: PME-PROCS (nrec, use_pmecore), DCDIO (dcdio) and REPLICAS (nreps, use_reps).
!> @ingroup setup
subroutine getkey
   use argue
   use dcdmod
   use domdec
   use files
   use keys
   use inform
   use iounit
   use potent
   use pyoverride, only: append_python_keywords
   use replicas
   implicit none
   integer i,ikey,karg
   integer next,length
   integer freeunit
   integer trimtext

   logical exist,header
   character*20 keyword
   character*240 keyfile
   character*240 comment
   character*240 record
   character*240 string
!
!
!     check for a keyfile specified on the command line: the first -k
!     after the current coordinate file (bar reads two systems, each
!     followed by its own -k), else the last one
!
   exist = .false.
   karg = 0
   do i = 1, narg-1
      string = arg(i)
      call upcase (string)
      if (string(1:2) .eq. '-K') then
         if (karg.gt.xyzarg .and. xyzarg.gt.0) cycle
         karg = i
      end if
   end do
   if (karg .gt. 0) then
      keyfile = arg(karg+1)
      call suffix (keyfile,'key','old')
      inquire (file=keyfile,exist=exist)
      if (.not. exist) then
         write (iout,10)
10       format (/,' GETKEY  --  Keyfile Specified',&
         &' on Command Line was not Found')
         call fatal
      end if
   end if
!
!     try to get keyfile from base name of current system
!
   if (.not. exist) then
      keyfile = filename(1:leng)//'.key'
      call version (keyfile,'old')
      inquire (file=keyfile,exist=exist)
   end if
!
!     check for the existence of a generic keyfile
!
   if (.not. exist) then
      if (ldir .eq. 0) then
         keyfile = 'tinker.key'
      else
         keyfile = filename(1:ldir)//'tinker.key'
      end if
      call version (keyfile,'old')
      inquire (file=keyfile,exist=exist)
   end if


!
!     read the keyfile and store it for latter use
!
   nkey = 0
   if (exist) then
      ikey = freeunit ()
      open (unit=ikey,file=keyfile,status='old')
      rewind (unit=ikey)
      do while (.true.)
         read (ikey,20,err=40,end=40)  record
20       format (a240)
         nkey = nkey + 1
         keyline(nkey) = record
         if (nkey .ge. maxkey) then
            write (iout,30)
30          format (/,' GETKEY  --  Keyfile Too Large;',&
            &' Increase MAXKEY')
            call fatal
         end if
      end do
40    continue
      close (unit=ikey)
   end if
!
!     keyword lines given through the C interface (thp_load), read as if
!     they ended the keyfile
!
   call append_python_keywords
!
!     check for comment lines to be echoed to the output
!
   header = .true.
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:5) .eq. 'ECHO ') then
         comment = record(next:240)
         length = trimtext (comment)
         if (header) then
            header = .false.
            write (iout,50)
50          format ()
         end if
         if (length .eq. 0) then
            write (iout,60)
60          format ()
         else
            write (iout,70)  comment(1:length)
70          format (a)
         end if
      end if
   end do
!c
!c     set number of threads for OpenMP parallelization
!c
!      do i = 1, nkey
!         next = 1
!         record = keyline(i)
!         call upcase (record)
!         call gettext (record,keyword,next)
!         string = record(next:240)
!c        if (keyword(1:15) .eq. 'OPENMP-THREADS ') then
!c           read (string,*,err=80,end=80)  nthread
!c           call omp_set_num_threads (nthread)
!c        end if
!   80    continue
!      end do
!
!     separate group of MPI process for PME reciprocal space
!     set number of MPI process for PME reciprocal space
!
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call upcase (record)
      call gettext (record,keyword,next)
      string = record(next:240)
      if (keyword(1:15) .eq. 'PME-PROCS ') then
         nrec = 0
         use_pmecore = .true.
         read (string,*,err=90,end=90)  nrec
90       continue
         if (nrec.eq.0) then
            if (ranktot.eq.0) write (iout,*)&
            &'no procs for PME, quitting'
            call fatal
         end if
         if (ranktot.eq.0) then
100         format(/, I10,' Separate MPI processes for PME')
            write(iout,100) nrec
         end if
      end if
   end do
!
!     write/read trajectory in the dcd format
!
   dcdio = .false.
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call upcase (record)
      call gettext (record,keyword,next)
      string = record(next:240)
      if (keyword(1:6) .eq. 'DCDIO ' .or. keyword(1:12) .eq. 'DCD-ARCHIVE ') then
         dcdio = .true.
      end if
   end do
!
!     read number of replicas in multiple replicas run
!
   use_reps=.false.
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call upcase (record)
      call gettext (record,keyword,next)
      string = record(next:240)
      if (keyword(1:9) .eq. 'REPLICAS ') then
         read (string,*,err=110,end=110)  nreps
         use_reps=.true.
110      continue
      end if
   end do
!
   return
end

!
!> @brief First parsing of the command line: finds the coordinate file and sets the
!> base file name of the system.
!>
!> Stops (barrier over comm_universe, then fatal) when no coordinate file is found;
!> sets keys_already_read.
!> @ingroup setup
subroutine init_keys()
   use argue
   use domdec
   use inform
   use iounit
   use files
   use mpi
   implicit none
   logical exist
   integer ierr
   character*240 xyzfile
!
!
!     try to get a filename from the command line arguments
!
   xyzarg = 0
   call nextarg (xyzfile,exist)
   if (exist) then
      xyzarg = lastarg
      call basefile (xyzfile)
      call suffix (xyzfile,'xyz','old')
      inquire (file=xyzfile,exist=exist)
   end if
!
!     ask for the user specified input structure filename
!
   if (.not.exist) then
     if (ranktot.eq.0) write (iout,*) 'You Need To Enter a Cartesian Coordinate File Name'
     call MPI_BARRIER(comm_universe,ierr)
     call fatal
   end if
!   do while (.not. exist)
!10    format(/,' Enter Cartesian Coordinate File Name :  ',$)
!20    format (a240)
!      write (iout,10)
!      read (input,20) xyzfile
!      call basefile (xyzfile)
!      call suffix (xyzfile,'xyz','old')
!      inquire (file=xyzfile,exist=exist)
!   end do

   keys_already_read = .true.

end subroutine init_keys
