!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ######################################################################
!     ##                                                                  ##
!     ##  subroutine mdsavebeads  --  save trajectory and restart files   ##
!     ##                                                                  ##
!     ######################################################################
!
!
!> @file mdsavebeads.f90
!> @brief Output of the PIMD trajectory snapshots and restart files, bead by bead.
!
!> @brief Writes path integral molecular dynamics trajectory snapshots and
!> auxiliary files with velocity or force data; also checks for user
!> requested termination of a simulation.
!>
!> Acts every iwrite steps. Depending on save_beads, all the beads (ALL,
!> default), one random bead (RANDOM) or the first one (ONE) are written.
!> The beads are distributed over min(nproctot,nbeads) writing processes
!> (comm_for_write_pi), wrapped in the box if periodic, and each writing
!> process writes the restart files (prtdynbeads) and the archive (.arc,
!> numbered .xyz or .dcd), .vel and .frc files of its beads, suffixed
!> _beadsNNN when all beads are saved. Collective over all the MPI
!> processes (MPI_COMM_WORLD).
!> @param[in] istep index of the current time step
!> @param[in,out] polymer ring polymer whose bead positions, velocities and
!>                        forces are written
!> @ingroup nqe
subroutine mdsavebeads (istep,polymer)
   use atmtyp
   use atoms
   use beads
   use bound
   use boxes
   use domdec
   use files
   use group
   use inform
   use iounit
   use mdstuf
   use moldyn
   use mpole
   use output
   use polar
   use potent
   use titles
   use units
   use mpi
   use dcdmod
   implicit none
   integer, intent(in) :: istep
   type(POLYMER_COMM_TYPE), intent(inout) :: polymer
   integer i,j,ierr
   integer ixyz
   integer ivel,ifrc
   integer idump,lext
   integer freeunit,trimtext
   integer moddump
   real*8 shift(3)
   real*8 pico,r
   integer ibead,ibead_save
   logical exist
   character*7 ext
   character*240 xyzfile
   character*240 velfile
   character*240 frcfile
   character*240 exten
   character*3 numberbeads
   integer :: nproc_write,ibead_beg,ibead_end
   logical :: save_all

   interface
      !> @brief Interface of boundspi (wraps the beads of a range into the periodic box).
      !> @param[in,out] polymer ring polymer
      !> @param[in] ibead_beg first bead to wrap
      !> @param[in] ibead_end last bead to wrap
      !> @ingroup nqe
      subroutine boundspi(polymer,ibead_beg,ibead_end)
         use beads
         type(POLYMER_COMM_TYPE), intent(inout) :: polymer
         integer, intent(in) :: ibead_beg,ibead_end
      end subroutine boundspi

      !> @brief Interface of the random function (uniform random number).
      !> @return random number uniformly distributed between 0 and 1
      !> @ingroup utils
      real*8 function random()
      end function random
   end interface
!
   if (deb_Path) write(iout,*), 'mdsavebeads '
!
!
   moddump = mod(istep,iwrite)
   if (moddump .ne. 0)  return

   call update_direct_space_pi(polymer)

   SELECT CASE(trim(save_beads))
    CASE('ALL')
      save_all=.true.
    CASE('RANDOM')
      save_all=.false.
      if(ranktot==0) then
         r=random()
         ibead_save=floor(r*nbeads)+1
      endif
      call MPI_BCAST(ibead_save,1,MPI_INT,0,MPI_COMM_WORLD,ierr)
      write(*,*) "saving bead ",ibead_save
    CASE('ONE')
      save_all=.false.
      ibead_save=1
    CASE DEFAULT
      save_all=.true.
   END SELECT

   nproc_write=min(nproctot,polymer%nbeads)
   if(nproctot==1) then
      ibead_beg=1
      ibead_end=polymer%nbeads
   else
      !COMMUNICATE FOR WRITING
      call comm_for_write_pi(polymer,nproc_write&
      &,ibead_beg,ibead_end)
   endif

   if (use_bounds) then
      if(ranktot+1<=nproc_write) then
         call boundspi(polymer,ibead_beg,ibead_end)
      endif
      if (nproctot>1) then
         call comm_after_boundspi(polymer,nproc_write)
      endif
   endif

   if(ranktot+1>nproc_write) then
      call check_endfile()
      return
   endif
!
!     get the sequence number of the current trajectory frame
!
   idump = nprior + istep/iwrite
   lext = 3
   call numeral (idump,ext,lext)
!
!     print header for the instantaneous values at current step
!
   if (ranktot==0) then
      pico = dble(istep) * dt
      write (iout,10)  istep
10    format (/,' Instantaneous Values for Frame saved at',&
      &i10,' Dynamics Steps')
      write (iout,20)  pico
20    format (/,' Current Time',8x,f15.4,' Picosecond')
      write (iout,30)  epotpi
30    format (' Current Potential',3x,f15.4,' Kcal/mole')
      if (use_bounds) then
         write (iout,40)  xbox,ybox,zbox
40       format (' Lattice Lengths',6x,3f14.6)
         write (iout,50)  alpha,beta,gamma
50       format (' Lattice Angles',7x,3f14.6)
      end if
      write (iout,60)  idump
60    format (' Frame Number',13x,i10)
   endif
!
!     update the information needed to restart the trajectory
!
   call prtdynbeads(polymer,ibead_beg,ibead_end)

   if(dcdio) then
      if(.not. allocated(polymer%dcdinfo)) then
         allocate(polymer%dcdinfo(polymer%nbeads))
      endif
   endif

   if(.NOT. save_all) then
      if(ibead_save < ibead_beg&
      &.or. ibead_save > ibead_end) then
         call check_endfile()
         return
      endif
      ibead_beg=ibead_save
      ibead_end=ibead_save
      exten=''
   endif
!
!     save coordinates to an archive or numbered structure file
!
   do ibead = ibead_beg,ibead_end
      if (pbcunwrap) then
         do i=1,n
            call wrap_index_shift(pbcwrapindex(:,i),shift)
            xwrite(i)=polymer%pos(1,i,ibead) + shift(1)
            ywrite(i)=polymer%pos(2,i,ibead) + shift(2)
            zwrite(i)=polymer%pos(3,i,ibead) + shift(3)
         enddo
      else
         do i=1,n
            xwrite(i)=polymer%pos(1,i,ibead)
            ywrite(i)=polymer%pos(2,i,ibead)
            zwrite(i)=polymer%pos(3,i,ibead)
         enddo
      endif
!
!     save coordinates to an archive or numbered structure file
!
      if(save_all) then
         write(numberbeads, '(i3.3)') ibead
         exten='_beads'//numberbeads
      endif
      !write(*,*) 'globead=' ,globbead(ibeadsloc), 'ranktot=',ranktot
      if (dcdio) then
         if(save_all) then
            call dcdio_write(polymer%dcdinfo(ibead),istep,trim(exten))
         else
            call dcdio_write(polymer%dcdinfo(1),istep,trim(exten))
         endif
      else
         ixyz = freeunit ()
         if (archive) then
            xyzfile = filename(1:leng)//trim(exten)
            call suffix (xyzfile,'arc','old')
            inquire (file=xyzfile,exist=exist)
            if (exist) then
               call openend (ixyz,xyzfile)
            else
               open (unit=ixyz,file=xyzfile,status='new')
            end if
         else
            xyzfile = filename(1:leng)//trim(exten)&
            &//'.'//ext(1:lext)
            call version (xyzfile,'new')
            open (unit=ixyz,file=xyzfile,status='new')
         end if
         call prtxyz (ixyz)
         close (unit=ixyz)
!         write (iout,70)  xyzfile(1:trimtext(xyzfile))
!   70   format (' Coordinate File',12x,a)
      endif
!
!       save the velocity vector components at the current step
!
      if (velsave) then
         ivel = freeunit ()
         if (archive) then
            velfile = filename(1:leng)//trim(exten)
            call suffix (velfile,'vel','old')
            inquire (file=velfile,exist=exist)
            if (exist) then
               call openend (ivel,velfile)
            else
               open (unit=ivel,file=velfile,status='new')
            end if
         else
            velfile = filename(1:leng)//trim(exten)//&
            &'.'//ext(1:lext)//'v'
            call version (velfile,'new')
            open (unit=ivel,file=velfile,status='new')
         end if
         write (ivel,110)  n,title(1:ltitle)
110      format (i6,2x,a)
         do i = 1, n
            write (ivel,120)  i,name(i),(polymer%vel(j,i,ibead),j=1,3)
120         format (i6,2x,a3,3x,d13.6,3x,d13.6,3x,d13.6)
         end do
         close (unit=ivel)
         write (iout,130)  velfile(1:trimtext(velfile))
130      format (' Velocity File',15x,a)
      end if
!
!       save the force vector components for the current step
!
      if (frcsave) then
         ifrc = freeunit ()
         if (archive) then
            frcfile = filename(1:leng)//trim(exten)
            call suffix (frcfile,'frc','old')
            inquire (file=frcfile,exist=exist)
            if (exist) then
               call openend (ifrc,frcfile)
            else
               open (unit=ifrc,file=frcfile,status='new')
            end if
         else
            frcfile = filename(1:leng)//trim(exten)//&
            &'.'//ext(1:lext)//'f'
            call version (frcfile,'new')
            open (unit=ifrc,file=frcfile,status='new')
         end if
         write (ifrc,140)  n,title(1:ltitle)
140      format (i6,2x,a)
         do i = 1, n
            write (ifrc,150)  i,name(i),&
            &(polymer%forces(j,i,ibead),j=1,3)
150         format (i6,2x,a3,3x,d13.6,3x,d13.6,3x,d13.6)
         end do
         close (unit=ifrc)
         write (iout,160)  frcfile(1:trimtext(frcfile))
160      format (' Force Vector File',11x,a)
      end if

   enddo

   call check_endfile()
   return
end

!> @brief Stops the dynamics if the user requested it with a tinker.end or
!> filename.end file (the latter is deleted).
!>
!> Only the master process looks for the file and broadcasts the result, so
!> that all the processes stop together. Collective over MPI_COMM_WORLD:
!> every process calls it once per mdsavebeads frame.
!> @ingroup io
subroutine check_endfile()
   use domdec
   use files
   use iounit
   use mpi
   implicit none
   integer :: ierr,iend1
   logical :: exist
   character*240 :: endfile
   integer freeunit
!
!     test for requested termination of the dynamics calculation
!
   exist = .false.
   if (ranktot.eq.0) then
      endfile = 'tinker.end'
      inquire (file=endfile,exist=exist)
      if (.not. exist) then
         endfile = filename(1:leng)//'.end'
         inquire (file=endfile,exist=exist)
         if (exist) then
            iend1 = freeunit ()
            open (unit=iend1,file=endfile,status='old')
            close (unit=iend1,status='delete')
         end if
      end if
   end if
   if (nproctot.gt.1) then
      call MPI_BCAST(exist,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
   end if
   if (exist) then
      if(ranktot==0) then
         write (iout,200)
200      format (/,' MDSAVE  --  Dynamics Calculation Ending',&
         &' due to User Request')
      endif
      call fatal_all
   end if

end subroutine check_endfile


!> @brief Sends the beads to the processes that write them for the output of
!> a PIMD simulation.
!>
!> The first nproc_write processes each write a contiguous range of
!> nbeads/nproc_write beads (the last one takes the remainder). Every
!> process sends to each writer the centroid positions (eigpos of the first
!> normal mode) and the positions, velocities, forces and slow forces of
!> the beads of that writer, for its atoms; the writers store them in the
!> polymer arrays. Collective over MPI_COMM_WORLD.
!> @param[in,out] polymer ring polymer, filled on the writing processes
!> @param[in] nproc_write number of writing processes
!> @param[out] ibead_beg_r first bead written by this process
!> @param[out] ibead_end_r last bead written by this process
!> @ingroup nqe
subroutine comm_for_write_pi(polymer,nproc_write&
&,ibead_beg_r,ibead_end_r)
   use atoms
   use beads
   use mpi
   use domdec
   implicit none
   type(POLYMER_COMM_TYPE), intent(inout) :: polymer
   integer, intent(in) :: nproc_write
   integer, intent(out) :: ibead_beg_r,ibead_end_r
   integer :: nbeads_write,nbeads_write_max
   integer :: natpi_max,iproc
   integer :: ibead_beg_s,ibead_end_s
   integer :: cs,cr,nsend
   integer i,j,k,ii,kk,ierr
   integer, allocatable :: nlocr(:)
   real*8, allocatable :: buffers(:,:,:),buffer(:,:,:)
   integer, allocatable :: reqr(:),reqs(:),reqsize(:)


   nbeads_write=polymer%nbeads/nproc_write
   ibead_beg_r=ranktot*nbeads_write+1
   ibead_end_r=(ranktot+1)*nbeads_write
   if(ranktot==nproc_write-1) ibead_end_r=polymer%nbeads

   nbeads_write_max=polymer%nbeads-(nproc_write-1)*nbeads_write

   !SEND DATA
   allocate(buffers(13,nlocpi*(nbeads_write_max+1)&
   &,nproc_write))
   allocate(reqs(nproc_write))
   allocate(reqsize(nproc_write))
   reqs(:)=MPI_REQUEST_NULL
   cs=0
   do iproc=1,nproc_write
      if(iproc-1==ranktot) CYCLE
      cs=cs+1
      ibead_beg_s=(iproc-1)*nbeads_write+1
      ibead_end_s=iproc*nbeads_write
      if(iproc==nproc_write) ibead_end_s=polymer%nbeads
      ! send centroid positions to every proc that writes
      do i=1,nlocpi
         ii=glob(i-1+ilocpi_beg(rank_polymer+1))
         buffers(1,i,iproc)=real(ii,8)
         do j=1,3
            buffers(1+j,i,iproc)&
            &=polymer%eigpos(j,ii,1)
         enddo
      enddo
      ! send positions, velocities and forces of the beads
      !  that iproc will write
      do k=1,ibead_end_s-ibead_beg_s+1
         kk=ibead_beg_s+k-1
         do i=1,nlocpi
            ii=glob(i-1+ilocpi_beg(rank_polymer+1))
            buffers(1,i+nlocpi*k,iproc)=real(ii,8)
            do j=1,3
               buffers(1+j,i+nlocpi*k,iproc)&
               &=polymer%pos(j,ii,kk)
               buffers(1+j+3,i+nlocpi*k,iproc)&
               &=polymer%vel(j,ii,kk)
               buffers(1+j+6,i+nlocpi*k,iproc)&
               &=polymer%forces(j,ii,kk)
               buffers(1+j+9,i+nlocpi*k,iproc)&
               &=polymer%forces_slow(j,ii,kk)
            enddo
         enddo
      enddo
      nsend=13*nlocpi*(ibead_end_s-ibead_beg_s+2)
!          write(0,*) ranktot,iproc-1,nbeads_write
!     &       ,(ibead_end_s-ibead_beg_s+1)

      call MPI_ISEND(nlocpi,1, MPI_INT&
      &,iproc-1,1,MPI_COMM_WORLD,reqsize(cs),ierr)
      call MPI_ISEND(buffers(1,1,iproc),nsend, MPI_REAL8&
      &,iproc-1,0,MPI_COMM_WORLD,reqs(cs),ierr)
   enddo

   !RECEIVE SIZES
   if(ranktot<nproc_write) then
      allocate(reqr(nproctot))
      allocate(nlocr(nproctot))
      nlocr=0
      reqr(:)=MPI_REQUEST_NULL
      cr=0
      do iproc=1,nproctot
         if(iproc-1==ranktot) CYCLE
         cr=cr+1
         call MPI_IRECV(nlocr(iproc),1, MPI_INT&
         &,iproc-1,1,MPI_COMM_WORLD,reqr(cr),ierr)
      enddo
   endif

   !WAIT FOR SIZES
   call MPI_WAITALL(cs,reqsize&
   &,MPI_STATUSES_IGNORE,ierr)
   deallocate(reqsize)
   if(ranktot<nproc_write) then
      call MPI_WAITALL(cr,reqr&
      &,MPI_STATUSES_IGNORE,ierr)
   endif

   !RECEIVE DATA
   if(ranktot<nproc_write) then
      natpi_max=maxval(nlocr)
      allocate(buffer(13,natpi_max*(ibead_end_r-ibead_beg_r+2)&
      &,nproctot))
      reqr(:)=MPI_REQUEST_NULL
      cr=0
      do iproc=1,nproctot
         if(iproc-1==ranktot) CYCLE
         cr=cr+1
         nsend=13*nlocr(iproc)*(ibead_end_r-ibead_beg_r+2)
         call MPI_IRECV(buffer(1,1,iproc),nsend, MPI_REAL8&
         &,iproc-1,0,MPI_COMM_WORLD,reqr(cr),ierr)
      enddo
   endif

   !WAIT FOR DATA
   call MPI_WAITALL(cs,reqs&
   &,MPI_STATUSES_IGNORE,ierr)
   deallocate(buffers,reqs)
   if(ranktot<nproc_write) then
      call MPI_WAITALL(cr,reqr&
      &,MPI_STATUSES_IGNORE,ierr)
      deallocate(reqr)
   endif

   !rearrange data
   if(ranktot<nproc_write) then
      do iproc=1,nproctot
         if(iproc-1==ranktot) CYCLE
         do i=1,nlocr(iproc)
            ii=nint(buffer(1,i,iproc))
            do j=1,3
               polymer%eigpos(j,ii,1)&
               &=buffer(1+j,i,iproc)
            enddo
         enddo
         do k=1,ibead_end_r-ibead_beg_r+1
            kk=ibead_beg_r+k-1
            do i=1,nlocr(iproc);
               ii=nint(buffer(1,i+nlocr(iproc)*k,iproc))
               do j=1,3
                  polymer%pos(j,ii,kk)&
                  &=buffer(1+j,i+nlocr(iproc)*k,iproc)
                  polymer%vel(j,ii,kk)&
                  &=buffer(1+j+3,i+nlocr(iproc)*k,iproc)
                  polymer%forces(j,ii,kk)&
                  &=buffer(1+j+6,i+nlocr(iproc)*k,iproc)
                  polymer%forces_slow(j,ii,kk)&
                  &=buffer(1+j+9,i+nlocr(iproc)*k,iproc)
               enddo
            enddo
         enddo
      enddo
      deallocate(buffer)
   endif


end subroutine comm_for_write_pi


!> @brief Broadcasts the centroid positions and pbcwrapindex from process 0
!> after the wrapping of the beads in the box by boundspi.
!>
!> Does nothing when every process is a writer (nproctot not larger than
!> nproc_write). Collective over MPI_COMM_WORLD.
!> @param[in,out] polymer ring polymer whose centroid (eigpos) is broadcast
!> @param[in] nproc_write number of writing processes
!> @ingroup nqe
subroutine comm_after_boundspi(polymer,nproc_write)
   use atoms
   use beads
   use mpi
   use domdec
   implicit none
   type(POLYMER_COMM_TYPE), intent(inout) :: polymer
   integer, intent(in) :: nproc_write
   integer ierr
   integer reqr(2)


   ! BROADCAST NEW CENTROID AFTER BOUNDARY WRAP
   ! (every proc that has written already has it
   !   , we choose ranktot=0 to broadcast)
   if(nproctot <= nproc_write) return

!        if (ranktot==0) then
!          count=0
!          do iproc=nproc_write+1,nproctot
!            count=count+1
!            call MPI_ISEND(polymer%eigpos(1,1,1),3*n,MPI_REAL8
!     &         ,iproc-1,0,MPI_COMM_WORLD,reqs(count),ierr)
!            count=count+1
!            call MPI_ISEND(pbcwrapindex,3*n,MPI_INT
!     &         ,iproc-1,1,MPI_COMM_WORLD,reqs(count),ierr)
!          enddo
!          call MPI_WAITALL(count,reqs,MPI_STATUSES_IGNORE,ierr)
!
!        elseif(ranktot>nproc_write) then
!          call MPI_IRECV(polymer%eigpos(1,1,1),3*n,MPI_REAL8
!     &          ,0,0,MPI_COMM_WORLD,reqr(1),ierr)
!          call MPI_IRECV(pbcwrapindex,3*n,MPI_INT
!     &          ,0,1,MPI_COMM_WORLD,reqr(2),ierr)
!          call MPI_WAITALL(2,reqr,MPI_STATUS_IGNORE,ierr)
!
!        endif


   call MPI_IBCAST(polymer%eigpos(1,1,1),3*n,MPI_REAL8,0&
   &,MPI_COMM_WORLD,reqr(1),ierr)
   call MPI_IBCAST(pbcwrapindex,3*n,MPI_INT,0&
   &,MPI_COMM_WORLD,reqr(2),ierr)

   call MPI_WAITALL(2,reqr,MPI_STATUSES_IGNORE,ierr)

end subroutine comm_after_boundspi
