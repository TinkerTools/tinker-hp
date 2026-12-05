!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine mdsave  --  save trajectory and restart files  ##
!     ##                                                            ##
!     ################################################################
!
!
!> @file mdsave.f90
!> @brief Output of the molecular dynamics trajectory snapshots and restart files.
!
!> @brief Writes molecular dynamics trajectory snapshots and auxiliary
!> files with velocity, force or induced dipole data; also checks for
!> user requested termination of a simulation.
!>
!> Acts every iwrite steps. The positions, velocities, accelerations
!> (and forces, induced dipoles if requested) are gathered on the master
!> process, which writes the restart (.dyn, through prtdyn), the archive
!> (.arc or numbered .xyz, or .dcd), and the .vel, .frc and .uind files;
!> the trajectory outputs are numbered per replica with multiple
!> replicas. Stops the run if a tinker.end or filename.end file exists.
!> With PLUMED, it first agrees on a stop request (plumed_check_stop) and
!> also saves the step at which PLUMED stops the run, unless the output of
!> frames is disabled (iwrite = huge, from the C interface).
!> The force output is only correct for single time step Cartesian
!> integrators. Collective over the MPI processes.
!> @param[in] istep index of the current time step
!> @param[in] epot potential energy (kcal/mol), printed in the header
!> @param[in] derivs gradient of the potential energy on the local atoms
!>                   (kcal/mol/Angstrom), written when frcsave
!> @ingroup io
subroutine mdsave (istep,epot,derivs)
   use atmtyp
   use atmlst
   use atoms
   use bound
   use boxes
   use dcdmod
   use deriv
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
   use replicas
   use titles
   use units
   use mpi
#ifdef PLUMED
   use plumed, only: pl_stop_step, plumed_check_stop
#endif
   implicit none
   integer i,j,k,istep,iloc
   integer nprocloc,count
   integer ixyz,iind
   integer ivel,ifrc
   integer iend1,idump,lext
   integer freeunit,trimtext
   integer moddump
   real*8 epot,pico
   real*8 shift(3)
   real*8, allocatable :: vtemp(:,:),postemp(:,:),atemp(:,:)
   real*8, allocatable :: aalttemp(:,:),derivstemp(:,:)
   real*8, allocatable :: derivstemp2(:,:)
   real*8, allocatable :: uindtemp(:,:)
   real*8 :: derivs(3,*)
   !integer, allocatable :: pbcwrapindextemp(:,:)
   integer, allocatable :: bufbegsave(:),globsave(:)
   integer, allocatable :: bufbegpolesave(:),globpolesave(:)
   integer req(nproc),reqr(4)!,reqs(3*(nproc-1))
   integer iproc,ierr
   integer tagmpi,iglob,status(MPI_STATUS_SIZE)
   logical exist,stop_save
   character*7 ext
   character*240 endfile
   character*240 xyzfile
   character*240 velfile
   character*240 frcfile
   character*240 indfile
   character*3 numberreps
   character*240 exten
   type(dcdinfo_t), save :: dcdinfo
!
   if (deb_Path) write(iout,*), 'mdsave '
!
!
   if (iwrite.eq.-1) then
     if (ranktot.eq.0) then
        write(iout,*) 'You need to initialize the frequency of output of frames'
     end if 
     call fatal
   end if
   moddump = mod(istep,iwrite)
!
!     PLUMED stops the run at this step (COMMITTOR): save it in any case
!
   stop_save = .false.
#ifdef PLUMED
   call plumed_check_stop(istep)
   stop_save = pl_stop_step.ne.0 .and. pl_stop_step.eq.istep&
      &.and. iwrite.ne.huge(iwrite)
#endif
   if (moddump .ne. 0 .and. .not.stop_save)  return
!
!     Send positions,velocities and accelerations to the master
!
!
!     wrap coordinates in unit cell
!
   !call molecule(.false.)
   !if (use_bounds) call bounds
!
!      allocate temporary arrays
!
   if (rank.ne.0) then
      allocate (postemp(3,nloc))
      postemp = 0d0
      allocate (vtemp(3,nloc))
      vtemp = 0d0
      allocate (atemp(3,nloc))
      atemp = 0d0
      allocate (aalttemp(3,nloc))
      aalttemp = 0d0
      if (uindsave .and. use_polar) then
         allocate (uindtemp(3,nloc))
         uindtemp = 0d0
      end if
      !if (pbcunwrap) then
      !  allocate (pbcwrapindextemp(3,nloc))
      !  pbcwrapindextemp = 0
      !end if
   else
      allocate (postemp(3,n))
      postemp = 0d0
      allocate (vtemp(3,n))
      vtemp = 0d0
      allocate (atemp(3,n))
      atemp = 0d0
      allocate (aalttemp(3,n))
      aalttemp = 0d0
      if (uindsave .and. use_polar) then
         allocate (uindtemp(3,n))
         uindtemp = 0d0
         allocate (bufbegpolesave(nproc))
         bufbegpolesave = 0
         allocate (globpolesave(n))
         globpolesave = 0
      end if
      if (frcsave) then
         allocate (derivstemp(3,n))
         derivstemp = 0d0
         allocate (derivstemp2(3,n))
         derivstemp2 = 0d0
      end if
      !if (pbcunwrap) then
      !  allocate (pbcwrapindextemp(3,n))
      !  pbcwrapindextemp = 0
      !end if
      allocate (bufbegsave(nproc))
      bufbegsave = 0
      allocate (globsave(n))
      globsave = 0
   end if
!
!     put the arrays to be sent in the right order
!
   if (rank.ne.0) then
      do i = 1, nloc
         iglob = glob(i)
         postemp(1,i) = x(iglob)
         postemp(2,i) = y(iglob)
         postemp(3,i) = z(iglob)
         vtemp(1,i) = v(1,iglob)
         vtemp(2,i) = v(2,iglob)
         vtemp(3,i) = v(3,iglob)
         atemp(1,i) = a(1,iglob)
         atemp(2,i) = a(2,iglob)
         atemp(3,i) = a(3,iglob)
         aalttemp(1,i) = aalt(1,iglob)
         aalttemp(2,i) = aalt(2,iglob)
         aalttemp(3,i) = aalt(3,iglob)
      end do
      if (uindsave .and. use_polar) then
         do i = 1, npoleloc
            iglob = poleglob(i)
            uindtemp(1,i) = uind(1,iglob)
            uindtemp(2,i) = uind(2,iglob)
            uindtemp(3,i) = uind(3,iglob)
         end do
      end if
      !if (pbcunwrap) then
      !  do i = 1, nloc
      !    iglob = glob(i)
      !    pbcwrapindextemp(:,i) = pbcwrapindex(:,iglob)
      !  end do
      !end if
   else if (frcsave) then
      do i = 1, nloc
         iglob = glob(i)
         derivstemp2(1,iglob) = derivs(1,i)
         derivstemp2(2,iglob) = derivs(2,i)
         derivstemp2(3,iglob) = derivs(3,i)
      end do
   end if
!
!    master get size of all domains
!
   if (rank.eq.0) then
      do iproc = 1, nproc-1
         tagmpi = iproc + 1
         call MPI_IRECV(domlen(iproc+1),1,MPI_INT,iproc,tagmpi,&
         &COMM_TINKER,req(tagmpi),ierr)
      end do
      do iproc = 1, nproc-1
         tagmpi = iproc + 1
         call MPI_WAIT(req(tagmpi),status,ierr)
      end do
   else
      tagmpi = rank + 1
      call MPI_ISEND(domlen(rank+1),1,MPI_INT,0,tagmpi,&
      &COMM_TINKER,req(tagmpi),ierr)
      call MPI_WAIT(req(tagmpi),status,ierr)
   end if

   if (uindsave .and. use_polar) then
      if (rank.eq.0) then
         do iproc = 1, nproc-1
            tagmpi = iproc + 1
            call MPI_IRECV(domlenpole(iproc+1),1,MPI_INT,iproc,tagmpi,&
            &COMM_TINKER,req(tagmpi),ierr)
         end do
         do iproc = 1, nproc-1
            tagmpi = iproc + 1
            call MPI_WAIT(req(tagmpi),status,ierr)
         end do
      else
         tagmpi = rank + 1
         call MPI_ISEND(domlenpole(rank+1),1,MPI_INT,0,tagmpi,&
         &COMM_TINKER,req(tagmpi),ierr)
         call MPI_WAIT(req(tagmpi),status,ierr)
      end if
   end if
!
!     master get all the indexes
!
   if (rank.eq.0) then
      count = domlen(rank+1)
      do iproc = 1, nproc-1
         if (domlen(iproc+1).ne.0) then
            bufbegsave(iproc+1) = count + 1
            count = count + domlen(iproc+1)
         else
            bufbegsave(iproc+1) = 1
         end if
      end do
!
      do iproc = 1, nproc-1
         tagmpi = iproc + 1
         call MPI_IRECV(globsave(bufbegsave(iproc+1)),domlen(iproc+1),&
         &MPI_INT,iproc,tagmpi,COMM_TINKER,req(tagmpi),ierr)
      end do
      do iproc = 1, nproc-1
         tagmpi = nproc*rank + iproc + 1
         call MPI_WAIT(req(tagmpi),status,ierr)
      end do
   else
      tagmpi = rank + 1
      call MPI_ISEND(glob,domlen(rank+1),MPI_INT,0,&
      &tagmpi,COMM_TINKER,req(tagmpi),ierr)
      call MPI_WAIT(req(tagmpi),status,ierr)
   end if

   if (uindsave .and. use_polar) then
      if (rank.eq.0) then
         count = domlenpole(rank+1)
         do iproc = 1, nproc-1
            if (domlenpole(iproc+1).ne.0) then
               bufbegpolesave(iproc+1) = count + 1
               count = count + domlenpole(iproc+1)
            else
               bufbegpolesave(iproc+1) = 1
            end if
         end do
!
         do iproc = 1, nproc-1
            tagmpi = iproc + 1
            call MPI_IRECV(globpolesave(bufbegpolesave(iproc+1)),&
            &domlenpole(iproc+1),MPI_INT,iproc,tagmpi,COMM_TINKER,&
            &req(tagmpi),ierr)
         end do
         do iproc = 1, nproc-1
            tagmpi = nproc*rank + iproc + 1
            call MPI_WAIT(req(tagmpi),status,ierr)
         end do
      else
         tagmpi = rank + 1
         call MPI_ISEND(poleglob,domlenpole(rank+1),MPI_INT,0,&
         &tagmpi,COMM_TINKER,req(tagmpi),ierr)
         call MPI_WAIT(req(tagmpi),status,ierr)
      end if
   end if
!
!    send them to the master
!
!
!     positions
!
   if (rank.eq.0) then
      do iproc = 1, nproc-1
         tagmpi = iproc + 1
         call MPI_IRECV(postemp(1,bufbegsave(iproc+1)),&
         &3*domlen(iproc+1),&
         &MPI_REAL8,iproc,tagmpi,COMM_TINKER,req(tagmpi),ierr)
      end do
   else
      tagmpi = rank + 1
      call MPI_ISEND(postemp,3*nloc,MPI_REAL8,0,tagmpi,&
      &COMM_TINKER,req(tagmpi),ierr)
   end if
   if (rank.eq.0) then
      do iproc = 1, nproc-1
         tagmpi = iproc + 1
         call MPI_WAIT(req(tagmpi),status,ierr)
      end do
   else
      tagmpi = rank + 1
      call MPI_WAIT(req(tagmpi),status,ierr)
   end if
!
!     velocities
!
   if (rank.eq.0) then
      do iproc = 1, nproc-1
         tagmpi = iproc + 1
         call MPI_IRECV(vtemp(1,bufbegsave(iproc+1)),3*domlen(iproc+1),&
         &MPI_REAL8,iproc,tagmpi,COMM_TINKER,req(tagmpi),ierr)
      end do
   else
      tagmpi = rank + 1
      call MPI_ISEND(vtemp,3*nloc,MPI_REAL8,0,tagmpi,COMM_TINKER,&
      &req(tagmpi),ierr)
   end if
   if (rank.eq.0) then
      do iproc = 1, nproc-1
         tagmpi = iproc + 1
         call MPI_WAIT(req(tagmpi),status,ierr)
      end do
   else
      tagmpi = rank + 1
      call MPI_WAIT(req(tagmpi),status,ierr)
   end if
!
!     accelerations
!
   if (rank.eq.0) then
      do iproc = 1, nproc-1
         tagmpi = iproc + 1
         call MPI_IRECV(atemp(1,bufbegsave(iproc+1)),3*domlen(iproc+1),&
         &MPI_REAL8,iproc,tagmpi,COMM_TINKER,req(tagmpi),ierr)
      end do
   else
      tagmpi = rank + 1
      call MPI_ISEND(atemp,3*nloc,MPI_REAL8,0,tagmpi,COMM_TINKER,&
      &req(tagmpi),ierr)
   end if
   if (rank.eq.0) then
      do iproc = 1, nproc-1
         tagmpi = iproc + 1
         call MPI_WAIT(req(tagmpi),status,ierr)
      end do
   else
      tagmpi = rank + 1
      call MPI_WAIT(req(tagmpi),status,ierr)
   end if
!
!     alternate accelerations
!
   if (rank.eq.0) then
      do iproc = 1, nproc-1
         tagmpi = iproc + 1
         call MPI_IRECV(aalttemp(1,bufbegsave(iproc+1)),&
         &3*domlen(iproc+1)&
         &,MPI_REAL8,iproc,tagmpi,COMM_TINKER,req(tagmpi),ierr)
      end do
   else
      tagmpi = rank + 1
      call MPI_ISEND(aalttemp,3*nloc,MPI_REAL8,0,tagmpi,&
      &COMM_TINKER,req(tagmpi),ierr)
   end if
   if (rank.eq.0) then
      do iproc = 1, nproc-1
         tagmpi = iproc + 1
         call MPI_WAIT(req(tagmpi),status,ierr)
      end do
   else
      tagmpi = rank + 1
      call MPI_WAIT(req(tagmpi),status,ierr)
   end if
!
!     forces
!
   if (frcsave) then
      if (rank.eq.0) then
         do iproc = 1, nproc-1
            tagmpi = iproc + 1
            call MPI_IRECV(derivstemp(1,bufbegsave(iproc+1)),&
            &3*domlen(iproc+1)&
            &,MPI_REAL8,iproc,tagmpi,COMM_TINKER,req(tagmpi),ierr)
         end do
      else
         tagmpi = rank + 1
         call MPI_ISEND(derivs,3*nloc,MPI_REAL8,0,tagmpi,&
         &COMM_TINKER,req(tagmpi),ierr)
      end if
      if (rank.eq.0) then
         do iproc = 1, nproc-1
            tagmpi = iproc + 1
            call MPI_WAIT(req(tagmpi),status,ierr)
         end do
      else
         tagmpi = rank + 1
         call MPI_WAIT(req(tagmpi),status,ierr)
      end if
   end if
!
!     induced dipoles
!
   if (uindsave .and. use_polar) then
      if (rank.eq.0) then
         do iproc = 1, nproc-1
            tagmpi = iproc + 1
            call MPI_IRECV(uindtemp(1,bufbegpolesave(iproc+1)),&
            &3*domlenpole(iproc+1),&
            &MPI_REAL8,iproc,tagmpi,COMM_TINKER,req(tagmpi),ierr)
         end do
      else
         tagmpi = rank + 1
         call MPI_ISEND(uindtemp,3*npoleloc,MPI_REAL8,0,tagmpi,&
         &COMM_TINKER,req(tagmpi),ierr)
      end if
      if (rank.eq.0) then
         do iproc = 1, nproc-1
            tagmpi = iproc + 1
            call MPI_WAIT(req(tagmpi),status,ierr)
         end do
      else
         tagmpi = rank + 1
         call MPI_WAIT(req(tagmpi),status,ierr)
      end if
   end if
!
!     pbcwrap indexes
!
!      if (pbcunwrap) then
!        if (rank.eq.0) then
!          do iproc = 1, nproc-1
!            tagmpi = iproc + 1
!            call MPI_IRECV(pbcwrapindextemp(1,bufbegsave(iproc+1)),
!     $       3*domlen(iproc+1)
!     $       ,MPI_INT,iproc,tagmpi,COMM_TINKER,req(tagmpi),ierr)
!          end do
!        else
!          tagmpi = rank + 1
!          call MPI_ISEND(pbcwrapindextemp,3*nloc,MPI_INT,0,tagmpi,
!     $     COMM_TINKER,req(tagmpi),ierr)
!        end if
!        if (rank.eq.0) then
!          do iproc = 1, nproc-1
!            tagmpi = iproc + 1
!            call MPI_WAIT(req(tagmpi),status,ierr)
!          end do
!        else
!          tagmpi = rank + 1
!          call MPI_WAIT(req(tagmpi),status,ierr)
!        end if
!      end if
!
!     put the array in global order to be written
!
   if (rank.eq.0) then
      if (use_pmecore) then
         nprocloc = ndir
      else
         nprocloc = nproc
      end if
      do iproc = 1, nprocloc-1
         do i = 1, domlen(iproc+1)
            if (domlen(iproc+1).ne.0) then
               iloc = bufbegsave(iproc+1)+i-1
               iglob = globsave(iloc)
               x(iglob) = postemp(1,iloc)
               y(iglob) = postemp(2,iloc)
               z(iglob) = postemp(3,iloc)
               v(1,iglob) = vtemp(1,iloc)
               v(2,iglob) = vtemp(2,iloc)
               v(3,iglob) = vtemp(3,iloc)
               a(1,iglob) = atemp(1,iloc)
               a(2,iglob) = atemp(2,iloc)
               a(3,iglob) = atemp(3,iloc)
               aalt(1,iglob) = aalttemp(1,iloc)
               aalt(2,iglob) = aalttemp(2,iloc)
               aalt(3,iglob) = aalttemp(3,iloc)
            end if
         end do
         if (uindsave .and. use_polar) then
            do i = 1, domlenpole(iproc+1)
               if (domlenpole(iproc+1).ne.0) then
                  iloc = bufbegpolesave(iproc+1)+i-1
                  iglob = globpolesave(iloc)
                  uind(1,iglob) = uindtemp(1,iloc)
                  uind(2,iglob) = uindtemp(2,iloc)
                  uind(3,iglob) = uindtemp(3,iloc)
               end if
            end do
         end if
         if (frcsave) then
            do i = 1, domlen(iproc+1)
               if (domlen(iproc+1).ne.0) then
                  iloc = bufbegsave(iproc+1)+i-1
                  iglob = globsave(iloc)
                  derivstemp2(1,iglob) = derivstemp(1,iloc)
                  derivstemp2(2,iglob) = derivstemp(2,iloc)
                  derivstemp2(3,iglob) = derivstemp(3,iloc)
               end if
            end do
         end if
         !if (pbcunwrap) then
         !  do i = 1, domlen(iproc+1)
         !    if (domlen(iproc+1).ne.0) then
         !      iloc = bufbegsave(iproc+1)+i-1
         !      iglob = globsave(iloc)
         !      pbcwrapindex(1,iglob) = pbcwrapindextemp(1,iloc)
         !      pbcwrapindex(2,iglob) = pbcwrapindextemp(2,iloc)
         !      pbcwrapindex(3,iglob) = pbcwrapindextemp(3,iloc)
         !    end if
         !  end do
         !end if
      end do
      if (use_bounds) call bounds
   end if
   deallocate (postemp)

   if (use_bounds .and. nproc>1) then
!
!     The master broadcasts the system (back in the unit cell)
!
      call MPI_IBCAST(x,n,MPI_REAL8,0,COMM_TINKER,reqr(1),ierr)
      call MPI_IBCAST(y,n,MPI_REAL8,0,COMM_TINKER,reqr(2),ierr)
      call MPI_IBCAST(z,n,MPI_REAL8,0,COMM_TINKER,reqr(3),ierr)
      call MPI_IBCAST(pbcwrapindex,3*n,MPI_INT,0,COMM_TINKER&
      &,reqr(4),ierr)
      call MPI_WAITALL(4,reqr,MPI_STATUSES_IGNORE,ierr)
   end if

!
!     Put the proper coordinates (potentially unwrapped) in xwrite,ywrite and zwrite
!
   if (rank.eq.0) then
      if (pbcunwrap) then
         do i = 1, n
            call wrap_index_shift(pbcwrapindex(:,i),shift)
            xwrite(i) = x(i) + shift(1)
            ywrite(i) = y(i) + shift(2)
            zwrite(i) = z(i) + shift(3)
         end do
      else
         do i = 1, n
            xwrite(i) = x(i)
            ywrite(i) = y(i)
            zwrite(i) = z(i)
         end do
      end if
   end if
!
   deallocate (vtemp)
   deallocate (atemp)
   deallocate (aalttemp)
   if (uindsave .and. use_polar) deallocate (uindtemp)
   if (rank.eq.0 .and. frcsave) then
      deallocate (derivstemp)
   end if
   if (rank.ne.0) return
!
!     get the sequence number of the current trajectory frame
!
   idump = nprior + istep/iwrite
!  a stopping step between two saves takes the next frame number
   if (moddump.ne.0) idump = idump + 1
   lext = 3
   call numeral (idump,ext,lext)
!
!     print header for the instantaneous values at current step
!
   pico = dble(istep) * dt
   write (iout,10)  istep
10 format (/,' Instantaneous Values for Frame saved at',&
   &i10,' Dynamics Steps')
   write (iout,20)  pico
20 format (/,' Current Time',8x,f15.4,' Picosecond')
   write (iout,30)  epot
30 format (' Current Potential',3x,f15.4,' Kcal/mole')
   if (use_bounds) then
      write (iout,40)  xbox,ybox,zbox
40    format (' Lattice Lengths',6x,3f14.6)
      write (iout,50)  alpha,beta,gamma
50    format (' Lattice Angles',7x,3f14.6)
   end if
   write (iout,60)  idump
60 format (' Frame Number',13x,i10)

!
!     if multiple replicas, then number the traj outputs
!
   exten=''
   if (use_reps) then
      write(numberreps, '(i3.3)') rank_reploc
      exten='_reps'//numberreps
   end if
!
!     update the information needed to restart the trajectory
!
   call prtdyn(exten)
!
!     save coordinates to an archived, numbered structure file, or dcd file
!
   if (dcdio) then
      call dcdio_write(dcdinfo,istep,exten)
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
      write (iout,70)  xyzfile(1:trimtext(xyzfile))
70    format (' Coordinate File',12x,a)
   end if
!
!     save the velocity vector components at the current step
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
         velfile = filename(1:leng)//trim(exten)&
         &//'.'//ext(1:lext)//'v'
         call version (velfile,'new')
         open (unit=ivel,file=velfile,status='new')
      end if
      write (ivel,110)  n,title(1:ltitle)
110   format (i6,2x,a)
      do i = 1, n
         write (ivel,120)  i,name(i),(v(j,i),j=1,3)
120      format (i6,2x,a3,3x,d13.6,3x,d13.6,3x,d13.6)
      end do
      close (unit=ivel)
      write (iout,130)  velfile(1:trimtext(velfile))
130   format (' Velocity File',15x,a)
   end if
!
!     save the force vector components for the current step
!     only correct for single time step Cartesian integrators
!
   if (frcsave .and. integrate.ne.'RESPA' .and.&
   &integrate.ne.'RESPA1' .and. integrate.ne.'BAOABRESPA'&
   &.and. integrate.ne.'BAOABRESPA1') then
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
         frcfile = filename(1:leng)//trim(exten)&
         &//'.'//ext(1:lext)//'f'
         call version (frcfile,'new')
         open (unit=ifrc,file=frcfile,status='new')
      end if
      write (ifrc,140)  n,title(1:ltitle)
140   format (i6,2x,a)
      do i = 1, n
!            wt = mass(i) / convert
!            write (ifrc,150)  i,name(i),(wt*a(j,i),j=1,3)
         write (ifrc,150)  i,name(i),(-derivstemp2(j,i),j=1,3)
150      format (i6,2x,a3,3x,d13.6,3x,d13.6,3x,d13.6)
      end do
      close (unit=ifrc)
      write (iout,160)  frcfile(1:trimtext(frcfile))
160   format (' Force Vector File',11x,a)
   end if
!
!     save the current induced dipole moment at each site
!
   if (uindsave .and. use_polar) then
      iind = freeunit ()
      if (archive) then
         indfile = filename(1:leng)//trim(exten)
         call suffix (indfile,'uind','old')
         inquire (file=indfile,exist=exist)
         if (exist) then
            call openend (iind,indfile)
         else
            open (unit=iind,file=indfile,status='new')
         end if
      else
         indfile = filename(1:leng)//trim(exten)&
         &//'.'//ext(1:lext)//'u'
         call version (indfile,'new')
         open (unit=iind,file=indfile,status='new')
      end if
      write (iind,170)  n,title(1:ltitle)
170   format (i6,2x,a)
      do i = 1, npole
         if (polarity(i) .ne. 0.0d0) then
            k = ipole(i)
            write (iind,180)  k,name(k),(debye*uind(j,i),j=1,3)
180         format (i6,2x,a3,3f12.6)
         end if
      end do
      close (unit=iind)
      write (iout,190)  indfile(1:trimtext(indfile))
190   format (' Induced Dipole File',10x,a)
   end if
!
!     test for requested termination of the dynamics calculation
!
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
   if (exist) then
      write (iout,200)
200   format (/,' MDSAVE  --  Dynamics Calculation Ending',&
      &' due to User Request')
      call fatal
   end if
!
!     skip an extra line to keep the output formating neat
!
   moddump = mod(istep,iprint)
   if (verbose .and. moddump.ne.0) then
      write (iout,210)
210   format ()
   end if
   return
end
