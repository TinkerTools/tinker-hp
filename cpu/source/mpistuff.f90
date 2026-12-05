!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  mpistuff  --  MPI communications of the domain              ##
!     ##  decomposition: positions, forces, energies, fields, halo    ##
!     ##                                                              ##
!     ##################################################################
!
!> @file mpistuff.f90
!> @brief MPI communications of the domain decomposition: positions,
!> forces, energies, fields, dipoles and the halo lists.
!
!> @brief Communicates the positions needed by the reciprocal space
!> (PME) processes.
!>
!> First the direct space processes send the positions of their local
!> atoms to the coupled reciprocal space processes (precdir_send2,
!> precdir_recep2), then the reciprocal space processes exchange the
!> positions of their atoms with their reciprocal neighbors (prec_send,
!> prec_recep, over comm_rec with use_pmecore). Updates x, y, z.
!> Collective over the coupled processes.
!> @ingroup parallel
subroutine commposrec
   use atoms
   use domdec
   use inform
   use iounit
   use potent
   use mpi
   implicit none
   integer i,iproc
   integer iglob,iloc
   integer, allocatable :: reqsend(:),reqrec(:)
   real*8, allocatable :: buffer(:,:),buffer2(:,:)
   real*8, allocatable :: buffers(:,:),buffers2(:,:)
   integer status(MPI_STATUS_SIZE)
   integer tag,ierr
   integer rankloc,commloc,nprocloc
!
   if (deb_Path) write(iout,*), 'commposrec '
!
   if (use_pmecore) then
      nprocloc = nrec
      commloc  = comm_rec
      rankloc  = rank_bis
   else
      nprocloc = nproc
      commloc  = COMM_TINKER
      rankloc  = rank
   end if
!
!     allocate some arrays
!
   allocate (reqsend(nproc))
   allocate (reqrec(nproc))
   allocate (buffer(3,nblocrecdir))
   buffer = 0d0
   allocate (buffer2(3,nlocrec2))
   buffer2 = 0d0
   allocate (buffers(3,nloc))
   buffers = 0d0
   allocate (buffers2(3,nlocrec))
   buffers2 = 0d0
!
!     first do dir rec communications
!
!     MPI : begin reception in buffer
!

   do i = 1, nrecdir_recep2
      if (precdir_recep2(i).ne.rank) then
         tag = 1
         call MPI_IRECV(buffer(1,bufbeg(precdir_recep2(i)+1)),&
         &3*domlen(precdir_recep2(i)+1),&
         &MPI_REAL8,precdir_recep2(i),tag,COMM_TINKER,reqrec(i),ierr)
      end if
   end do
!
!     MPI : move in buffer
!
   do i = 1, nloc
      iglob = glob(i)
      buffers(1,i) = x(iglob)
      buffers(2,i) = y(iglob)
      buffers(3,i) = z(iglob)
   end do
!
!     MPI : begin sending
!
   do i = 1, nrecdir_send2
      if (precdir_send2(i).ne.rank) then
         tag = 1
         call MPI_ISEND(buffers,3*nloc,&
         &MPI_REAL8,precdir_send2(i),tag,COMM_TINKER,&
         &reqsend(i),ierr)
      end if
   end do
!
   do i = 1, nrecdir_recep2
      if (precdir_recep2(i).ne.rank) then
         call MPI_WAIT(reqrec(i),status,ierr)
      end if
   end do
   do i = 1, nrecdir_send2
      if (precdir_send2(i).ne.rank) then
         call MPI_WAIT(reqsend(i),status,ierr)
      end if
   end do
!
!     MPI : move in global arrays
!
   do iproc = 1, nrecdir_recep2
      if (precdir_recep2(iproc).ne.rank) then
         do i = 1, domlen(precdir_recep2(iproc)+1)
            iloc = bufbeg(precdir_recep2(iproc)+1)+i-1
            iglob = glob(iloc)
            x(iglob) = buffer(1,iloc)
            y(iglob) = buffer(2,iloc)
            z(iglob) = buffer(3,iloc)
         end do
      end if
   end do
!
!     then do rec rec communications
!
!
!     MPI : begin reception in buffer
!
   do i = 1, nrec_recep
      tag = 1
      call MPI_IRECV(buffer2(1,bufbegrec(prec_recep(i)+1)),&
      &3*domlenrec(prec_recep(i)+1),&
      &MPI_REAL8,prec_recep(i),tag,commloc,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   do i = 1, nlocrec
      iglob = globrec(i)
      buffers2(1,i) = x(iglob)
      buffers2(2,i) = y(iglob)
      buffers2(3,i) = z(iglob)
   end do
!
!     MPI : begin sending
!
   do i = 1, nrec_send
      tag = 1
      call MPI_ISEND(buffers2,3*nlocrec,&
      &MPI_REAL8,prec_send(i),tag,commloc,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nrec_recep
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nrec_send
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do iproc = 1, nrec_recep
      do i = 1, domlenrec(prec_recep(iproc)+1)
         iloc = bufbegrec(prec_recep(iproc)+1)+i-1
         iglob = globrec(iloc)
         x(iglob) = buffer2(1,iloc)
         y(iglob) = buffer2(2,iloc)
         z(iglob) = buffer2(3,iloc)
      end do
   end do
!
   deallocate (reqsend)
   deallocate (reqrec)
   deallocate (buffer)
   deallocate (buffers)
   deallocate (buffer2)
   deallocate (buffers2)
   return
end
!
!> @brief Communicates the positions of the halo atoms from the
!> neighboring processes (pbig lists, through halo_pos).
!>
!> Updates x, y, z of the atoms held from the pbig_recep processes.
!> Reciprocal-only processes (use_pmecore) return at once.
!> @ingroup parallel
subroutine commpos
   use atoms
   use domdec
   use freeze
   use inform
   use iounit
   use potent
   use mpi
   implicit none
   integer i,tag,ierr,iproc
   integer iloc,iglob
   integer, allocatable :: reqrec(:),reqsend(:)
   real*8, allocatable :: buffer(:,:)
   real*8, allocatable :: buffers(:,:)
   integer status(MPI_STATUS_SIZE)
!
   if (deb_Path) write(iout,*), 'commpos '
!
!
   if ((use_pmecore).and.(rank.gt.ndir-1)) return
!
   call halo_pos(nbig_recep,pbig_recep,nbig_send,pbig_send)
   return
end
!
!> @brief Communicates the positions of the halo atoms from the short
!> range neighboring processes (pbigshort lists, through halo_pos).
!>
!> Reciprocal-only processes (use_pmecore) return at once.
!> @ingroup parallel
subroutine commposshort
   use atoms
   use domdec
   use freeze
   use inform
   use iounit
   use potent
   use mpi
   implicit none
   integer i,tag,ierr,iproc
   integer iloc,iglob
   integer, allocatable :: reqrec(:),reqsend(:)
   real*8, allocatable :: buffer(:,:)
   real*8, allocatable :: buffers(:,:)
   integer status(MPI_STATUS_SIZE)
!
   if (deb_Path) write(iout,*), 'commposshort '
!
   if ((use_pmecore).and.(rank.gt.ndir-1)) return
!
   call halo_pos(nbigshort_recep,pbigshort_recep,nbigshort_send,&
   &pbigshort_send)
   return
end
!
!> @brief Moves the atoms that changed of domain between two time steps
!> to their new process.
!>
!> Each local atom whose fractional coordinates fall in another domain
!> is sent to its new process (one of the pneig_send processes) with its
!> position, velocity and acceleration, its old position (xold, yold,
!> zold) with RATTLE, aalt and aalt2 with multiple time steps and
!> Colvars, and its QTB data (reassignqtb). The local list (glob, loc,
!> repart, nloc, domlen) is then rebuilt and orderbuffer(.false.)
!> refreshes the halo. Collective over the processes of the
!> decomposition; nothing is done with a single process.
!> @ingroup parallel
subroutine reassign
   use atoms
   use bound
   use boxes
   use cell
#ifdef COLVARS
   use colvars
#endif
   use domdec
   use freeze
   use mdstuf
   use inform
   use iounit
   use moldyn
   use neigh
   use potent
   use mpi
   use qtb, only: qtb_thermostat, reassignqtb
   implicit none
   integer i,iproc,ierr,iglob
   real*8 xr,yr,zr,ar,br,cr,eps1,eps2
   integer tag,status(MPI_STATUS_SIZE)
   integer, allocatable :: reqsend(:),reqrec(:)
   integer, allocatable :: count2(:)
   integer, allocatable :: buf3(:), buflen3(:), bufbeg3(:)
   integer, allocatable :: buflen4(:),bufbeg4(:)
   real*8, allocatable :: buffers(:,:),buffer(:,:)
   real*8, allocatable :: buffers1(:,:),buffer1(:,:)
   integer, allocatable :: buf3bis(:,:)
   integer, allocatable :: glob1(:)
   logical, allocatable :: leaves(:)
   integer rankloc,commloc,nprocloc,proc,j,jglob
   integer nloc1
   integer max_atoms_recv,max_atoms_send
   integer, allocatable :: iglob_send(:,:), iglob_recv(:,:)
   integer, allocatable :: n_data_send(:), n_data_recv(:)
   integer :: n_ar,n_br,n_cr
!
   if (deb_Path) write(iout,*), 'reassign '
!
   eps1 = 1.0d-10
   eps2 = 1.0d-8
!
   if (use_pmecore) then
      nprocloc = ndir
      commloc  = comm_dir
      rankloc  = rank_bis
   else
      nprocloc = nproc
      commloc  = COMM_TINKER
      rankloc  = rank
   end if
   allocate (leaves(max(1,nloc)))
!
   allocate (reqsend(nproc))
   allocate (reqrec(nproc))
!
   allocate (count2(nproc))
   allocate (buflen3(nprocloc))
   allocate (bufbeg3(nprocloc))
   allocate (buf3bis(nloc,nprocloc))
   count2 = 0
   buflen3 = 0
   bufbeg3 = 0
!
   na_box = xbox/nxdd
   nb_box = ybox/nydd
   nc_box = zbox/nzdd
!
!     get particules that changed of domain
!
   do i = 1, nloc
      iglob = glob(i)
      xr = x(iglob)
      yr = y(iglob)
      zr = z(iglob)
!
!       get fractional coordinates
!
      call ctfvec(xr,yr,zr,ar,br,cr)
      call imagefrac(ar,br,cr)
      if (abs(ar-xbox2).lt.eps1) ar = ar-eps2
      if (abs(br-ybox2).lt.eps1) br = br-eps2
      if (abs(cr-zbox2).lt.eps1) cr = cr-eps2
      n_ar = int((ar+xbox2)/na_box)
      n_br = int((br+ybox2)/nb_box)
      n_cr = int((cr+zbox2)/nc_box)
      iproc = n_ar + n_br*nxdd + n_cr*nydd*nxdd
      leaves(i) = iproc.ne.rankloc
      if (iproc.ne.rankloc) then
            buflen3(iproc+1) = buflen3(iproc+1)+1
            buf3bis(buflen3(iproc+1),iproc+1) = iglob
      end if
   end do
   bufbeg3(1) = 1
   do iproc = 1, nprocloc-1
      bufbeg3(iproc+1) = bufbeg3(iproc)+buflen3(iproc)
   end do
!
   allocate (buf3(bufbeg3(nprocloc)+buflen3(nprocloc)))
   buf3 = 0
!
   do iproc = 1, nprocloc
      buf3(bufbeg3(iproc):(bufbeg3(iproc)+buflen3(iproc)-1)) =&
      &buf3bis(1:buflen3(iproc),iproc)
   end do
!
   if (nprocloc.eq.1) return
!
   if ((use_pmecore).and.(rank.ge.ndir)) goto 20
!
!     get size of buffers
!
   allocate (buflen4(nprocloc))
   buflen4 = 0
   allocate (bufbeg4(nprocloc))
   bufbeg4 = 0
   allocate(n_data_send(0:nneig_send))
   n_data_send(:)=0
   allocate(n_data_recv(nneig_recep))
   n_data_recv(:)=0
!
   do iproc = 1, nneig_recep
      proc = pneig_recep(iproc)
      tag = 1
      call MPI_IRECV(buflen4(proc+1),1,MPI_INT,&
      &proc,tag,commloc,reqrec(iproc),ierr)
   end do
   do iproc = 1, nneig_send
      proc = pneig_send(iproc)
      tag = 1
      call MPI_ISEND(buflen3(proc+1),1,MPI_INT,&
      &proc,tag,commloc,reqsend(iproc),ierr)
   end do
!
   do iproc = 1, nneig_recep
      proc = pneig_recep(iproc)
      call MPI_WAIT(reqrec(iproc),status,ierr)
      n_data_recv(iproc)=buflen4(proc+1)
   end do
   do iproc = 1, nneig_send
      proc = pneig_send(iproc)
      call MPI_WAIT(reqsend(iproc),status,ierr)
      n_data_send(iproc)=buflen3(proc+1)
   end do
!
   bufbeg4(pneig_recep(1)+1) = 1
   do iproc = 2, nneig_recep
      bufbeg4(pneig_recep(iproc)+1) = bufbeg4(pneig_recep(iproc-1)+1)&
      &+buflen4(pneig_recep(iproc-1)+1)
   end do
!
!     communicate the corresponding indexes, positions, speed and accelerations
!
   proc = pneig_send(nneig_send)
   allocate (buffers(10,bufbeg3(proc+1)+buflen3(proc+1)))
   proc = pneig_recep(nneig_recep)
   allocate (buffer(10,bufbeg4(proc+1)+buflen4(proc+1)))
!
!     Begin reception
!
   do i = 1, nneig_recep
      proc = pneig_recep(i)
      tag = 1
      call MPI_IRECV(buffer(1,bufbeg4(proc+1)),10*buflen4(proc+1),&
      &MPI_REAL8,proc,tag,COMM_TINKER,reqrec(i),ierr)
   end do

   max_atoms_send=maxval(n_data_send)
   allocate(iglob_send(nloc,0:nneig_send))
   iglob_send(:,:)=0
   do i = 1, nneig_send
      proc = pneig_send(i)
      do j = 0, buflen3(proc+1)-1
         jglob = buf3(bufbeg3(proc+1)+j)
         iglob_send(j+1,i)=jglob
         buffers(1,bufbeg3(proc+1)+j) = x(jglob)
         buffers(2,bufbeg3(proc+1)+j) = y(jglob)
         buffers(3,bufbeg3(proc+1)+j) = z(jglob)
         buffers(4,bufbeg3(proc+1)+j) = v(1,jglob)
         buffers(5,bufbeg3(proc+1)+j) = v(2,jglob)
         buffers(6,bufbeg3(proc+1)+j) = v(3,jglob)
         buffers(7,bufbeg3(proc+1)+j) = a(1,jglob)
         buffers(8,bufbeg3(proc+1)+j) = a(2,jglob)
         buffers(9,bufbeg3(proc+1)+j) = a(3,jglob)
         buffers(10,bufbeg3(proc+1)+j) = jglob
      end do
   end do
!
!     send the positions, the velocities and the accelerations
!
   do i = 1, nneig_send
      proc = pneig_send(i)
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg3(proc+1)),10*buflen3(proc+1),&
      &MPI_REAL8,proc,tag,COMM_TINKER,reqsend(i),ierr)
   end do
   do i = 1, nneig_send
      proc = pneig_send(i)
      call MPI_WAIT(reqsend(i),status,ierr)
   end do

   max_atoms_recv=maxval(n_data_recv)
   allocate(iglob_recv(max_atoms_recv,nneig_recep))
   iglob_recv(:,:)=0
   do i = 1, nneig_recep
      proc = pneig_recep(i)
      call MPI_WAIT(reqrec(i),status,ierr)
      do j = 0, buflen4(proc+1)-1
         iglob = int(buffer(10,bufbeg4(proc+1)+j))
         iglob_recv(j+1,i)=iglob
         x(iglob) = buffer(1,bufbeg4(proc+1)+j)
         y(iglob) = buffer(2,bufbeg4(proc+1)+j)
         z(iglob) = buffer(3,bufbeg4(proc+1)+j)
         v(1,iglob) = buffer(4,bufbeg4(proc+1)+j)
         v(2,iglob) = buffer(5,bufbeg4(proc+1)+j)
         v(3,iglob) = buffer(6,bufbeg4(proc+1)+j)
         a(1,iglob) = buffer(7,bufbeg4(proc+1)+j)
         a(2,iglob) = buffer(8,bufbeg4(proc+1)+j)
         a(3,iglob) = buffer(9,bufbeg4(proc+1)+j)
      end do
   end do
!
!     also send the pbcwrap indexes
!     (unnecessary since it is synchronized globally in mdsave)
!      call commpbcwrapindex(bufbeg3,buf3,buflen3,bufbeg4,buflen4)
!
!     if rattle is used, also send the old coordinates
!
   if (use_rattle) then

      proc = pneig_send(nneig_send)
      allocate (buffers1(4,bufbeg3(proc+1)+buflen3(proc+1)))
      proc = pneig_recep(nneig_recep)
      allocate (buffer1(4,bufbeg4(proc+1)+buflen4(proc+1)))
!
!     Begin reception
!
      do i = 1, nneig_recep
         proc = pneig_recep(i)
         tag = 1
         call MPI_IRECV(buffer1(1,bufbeg4(proc+1)),4*buflen4(proc+1),&
         &MPI_REAL8,proc,tag,COMM_TINKER,reqrec(i),ierr)
      end do
      do i = 1, nneig_send
         proc = pneig_send(i)
         do j = 0, buflen3(proc+1)-1
            jglob = buf3(bufbeg3(proc+1)+j)
            buffers1(1,bufbeg3(proc+1)+j) = jglob
            buffers1(2,bufbeg3(proc+1)+j) = xold(jglob)
            buffers1(3,bufbeg3(proc+1)+j) = yold(jglob)
            buffers1(4,bufbeg3(proc+1)+j) = zold(jglob)
         end do
      end do
!
!       send the old positions
!
      do i = 1, nneig_send
         proc = pneig_send(i)
         tag = 1
         call MPI_ISEND(buffers1(1,bufbeg3(proc+1)),4*buflen3(proc+1),&
         &MPI_REAL8,proc,tag,COMM_TINKER,reqsend(i),ierr)
      end do
      do i = 1, nneig_send
         proc = pneig_send(i)
         call MPI_WAIT(reqsend(i),status,ierr)
      end do
      do i = 1, nneig_recep
         proc = pneig_recep(i)
         call MPI_WAIT(reqrec(i),status,ierr)
         do j = 0, buflen4(proc+1)-1
            iglob = int(buffer1(1,bufbeg4(proc+1)+j))
            xold(iglob) = buffer1(2,bufbeg4(proc+1)+j)
            yold(iglob) = buffer1(3,bufbeg4(proc+1)+j)
            zold(iglob) = buffer1(4,bufbeg4(proc+1)+j)
         end do
      end do
      deallocate (buffer1)
      deallocate (buffers1)
   end if

#ifdef COLVARS
!
!     if mts+colvars is used, also send aalt and aalt2 values
!
   if (mts.and.use_colvars) then

      proc = pneig_send(nneig_send)
      allocate (buffers1(7,bufbeg3(proc+1)+buflen3(proc+1)))
      proc = pneig_recep(nneig_recep)
      allocate (buffer1(7,bufbeg4(proc+1)+buflen4(proc+1)))
!
!     Begin reception
!
      do i = 1, nneig_recep
         proc = pneig_recep(i)
         tag = 1
         call MPI_IRECV(buffer1(1,bufbeg4(proc+1)),7*buflen4(proc+1),&
         &MPI_REAL8,proc,tag,COMM_TINKER,reqrec(i),ierr)
      end do
      do i = 1, nneig_send
         proc = pneig_send(i)
         do j = 0, buflen3(proc+1)-1
            jglob = buf3(bufbeg3(proc+1)+j)
            buffers1(1,bufbeg3(proc+1)+j) = jglob
            buffers1(2,bufbeg3(proc+1)+j) = aalt(1,jglob)
            buffers1(3,bufbeg3(proc+1)+j) = aalt(2,jglob)
            buffers1(4,bufbeg3(proc+1)+j) = aalt(3,jglob)
            buffers1(5,bufbeg3(proc+1)+j) = aalt2(1,jglob)
            buffers1(6,bufbeg3(proc+1)+j) = aalt2(2,jglob)
            buffers1(7,bufbeg3(proc+1)+j) = aalt2(3,jglob)
         end do
      end do
!
!       send the aalt and aaalt2
!
      do i = 1, nneig_send
         proc = pneig_send(i)
         tag = 1
         call MPI_ISEND(buffers1(1,bufbeg3(proc+1)),7*buflen3(proc+1),&
         &MPI_REAL8,proc,tag,COMM_TINKER,reqsend(i),ierr)
      end do
      do i = 1, nneig_send
         proc = pneig_send(i)
         call MPI_WAIT(reqsend(i),status,ierr)
      end do
      do i = 1, nneig_recep
         proc = pneig_recep(i)
         call MPI_WAIT(reqrec(i),status,ierr)
         do j = 0, buflen4(proc+1)-1
            iglob = int(buffer1(1,bufbeg4(proc+1)+j))
            aalt(1,iglob) = buffer1(2,bufbeg4(proc+1)+j)
            aalt(2,iglob) = buffer1(3,bufbeg4(proc+1)+j)
            aalt(3,iglob) = buffer1(4,bufbeg4(proc+1)+j)
            aalt2(1,iglob) = buffer1(5,bufbeg4(proc+1)+j)
            aalt2(2,iglob) = buffer1(6,bufbeg4(proc+1)+j)
            aalt2(3,iglob) = buffer1(7,bufbeg4(proc+1)+j)
         end do
      end do
      deallocate (buffer1)
      deallocate (buffers1)
   end if
#endif

!
!     reorder indexes accordingly (orderbuffer sets loc and repart):
!     remove the atoms that left the domain, add those that entered it
!
   proc = pneig_recep(nneig_recep)+1
   allocate (glob1(nloc+bufbeg4(proc)+buflen4(proc)-1))
   nloc1 = 0
   do i = 1, nloc
      if (leaves(i)) cycle
      iglob = glob(i)
      nloc1 = nloc1 + 1
      glob1(nloc1) = iglob
      loc(iglob) = nloc1
      repart(iglob) = rank
   end do
   do j = 1, bufbeg4(proc)+buflen4(proc)-1
      jglob = int(buffer(10,j))
      nloc1 = nloc1 + 1
      glob1(nloc1) = jglob
      loc(jglob) = nloc1
      repart(jglob) = rank
   end do
   deallocate (buffer)
   deallocate (buffers)

   if(qtb_thermostat) call reassignqtb(nloc,max_atoms_recv&
   &,nneig_recep, n_data_recv, iglob_recv, pneig_recep&
   &,nneig_send , n_data_send, iglob_send, pneig_send&
   &,max_atoms_recv, max_atoms_send)
!
   nloc = nloc1
   domlen(rank+1) = nloc
   glob(1:nloc) = glob1(1:nloc)
!
20 call orderbuffer(.false.)
!
   deallocate (buf3bis)
   if (allocated(glob1)) deallocate (glob1)
   deallocate (leaves)
   deallocate (count2)
   deallocate (buf3)
   deallocate (buflen3)
   deallocate (bufbeg3)
   deallocate (reqsend)
   deallocate (reqrec)
   return
end
!
!> @brief Gives every process the positions, velocities and
!> accelerations of all the atoms.
!>
!> Exchanges domlen and the glob indexes of every domain (overwriting
!> bufbeg and the glob entries after the local atoms), then x, y, z, v
!> and a. Collective over COMM_TINKER.
!> @ingroup parallel
subroutine sendall
   use atoms
   use domdec
   use inform
   use iounit
   use moldyn
   use mpi
   implicit none
   integer i,iglob,iloc,iproc,tag,ierr
   integer status(MPI_STATUS_SIZE),count
   integer, allocatable :: reqsend(:),reqrec(:)
   real*8, allocatable :: postemp(:,:)
!
   if (deb_Path) write(iout,*), 'sendall '
!
!
   allocate (reqsend(nproc))
   allocate (reqrec(nproc))
   allocate (postemp(9,n))
   postemp = 0d0
!
!     put the arrays to be sent in the right order
!
   do i = 1, nloc
      iglob = glob(i)
      postemp(1,i) = x(iglob)
      postemp(2,i) = y(iglob)
      postemp(3,i) = z(iglob)
      postemp(4,i) = v(1,iglob)
      postemp(5,i) = v(2,iglob)
      postemp(6,i) = v(3,iglob)
      postemp(7,i) = a(1,iglob)
      postemp(8,i) = a(2,iglob)
      postemp(9,i) = a(3,iglob)
   end do
!
!     get the sizes of the domains
!
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_IRECV(domlen(iproc+1),1,MPI_INT,iproc,tag,&
         &COMM_TINKER,reqrec(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_ISEND(domlen(rank+1),1,MPI_INT,iproc,tag,&
         &COMM_TINKER,reqsend(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         call MPI_WAIT(reqrec(iproc+1),status,ierr)
         call MPI_WAIT(reqsend(iproc+1),status,ierr)
      end if
   end do
!
   bufbeg(rank+1) = 1
   count = domlen(rank+1)
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         bufbeg(iproc+1) = count + 1
         count = count + domlen(iproc+1)
      end if
   end do
!
!     get the indexes
!
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_IRECV(glob(bufbeg(iproc+1)),domlen(iproc+1),MPI_INT,&
         &iproc,tag,COMM_TINKER,reqrec(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_ISEND(glob,domlen(rank+1),MPI_INT,iproc,tag,&
         &COMM_TINKER,reqsend(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         call MPI_WAIT(reqsend(iproc+1),status,ierr)
         call MPI_WAIT(reqrec(iproc+1),status,ierr)
      end if
   end do
!
!     get the positions
!
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_IRECV(postemp(1,bufbeg(iproc+1)),9*domlen(iproc+1),&
         &MPI_REAL8,iproc,tag,COMM_TINKER,reqrec(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_ISEND(postemp,9*nloc,MPI_REAL8,iproc,tag,&
         &COMM_TINKER,reqsend(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         call MPI_WAIT(reqsend(iproc+1),status,ierr)
         call MPI_WAIT(reqrec(iproc+1),status,ierr)
      end if
   end do
!
!     put it back in the global arrays
!
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         do i = 1, domlen(iproc+1)
            iloc = bufbeg(iproc+1)+i-1
            iglob = glob(iloc)
            x(iglob) = postemp(1,iloc)
            y(iglob) = postemp(2,iloc)
            z(iglob) = postemp(3,iloc)
            v(1,iglob) = postemp(4,iloc)
            v(2,iglob) = postemp(5,iloc)
            v(3,iglob) = postemp(6,iloc)
            a(1,iglob) = postemp(7,iloc)
            a(2,iglob) = postemp(8,iloc)
            a(3,iglob) = postemp(9,iloc)
         end do
      end if
   end do
!
   deallocate (reqsend)
   deallocate (reqrec)
   deallocate (postemp)
   return
end
!
!> @brief Moves the atoms that changed of domain (reassign), only at the
!> last inner step of a multiple time step integrator.
!> @param[in] ialt index of the current inner step
!> @param[in] naltloc number of inner steps
!> @ingroup parallel
subroutine reassignrespa(ialt,naltloc)
   use atoms
   use bound
   use cell
   use domdec
   use moldyn
   use neigh
   use potent
   use mpi
   implicit none
   integer, intent(in) :: ialt,naltloc
   if (ialt.ne.naltloc) return
   call reassign
end
!
!> @brief Communicates the positions of the halo atoms within a multiple
!> time step integrator.
!>
!> For the fast steps, the bonded halo is used when possible
!> (bonded_halo_used, commposbonded), otherwise the pneig neighbor
!> lists; for the slow steps the pbig lists (halo_pos).
!> Reciprocal-only processes (use_pmecore) return at once.
!> @param[in] fast true for the fast (bonded) forces, false for the slow
!>                 ones
!> @ingroup parallel
subroutine commposrespa(fast)
   use atoms
   use domdec
   use inform
   use iounit
   use potent
   use mpi
   implicit none
   integer i,tag,ierr,iproc
   integer iloc,iglob
   integer, allocatable :: reqsend(:),reqrec(:)
   real*8, allocatable :: buffer(:,:)
   real*8, allocatable :: buffers(:,:)
   integer status(MPI_STATUS_SIZE)
   integer, allocatable :: ptemp_recep(:),ptemp_send(:)
   integer ntemp_recep,ntemp_send
   logical fast
   logical bonded_halo_used
!
   if (deb_Path) write(iout,*), 'commposrespa '
!
!
   if ((use_pmecore).and.(rank.gt.ndir-1)) return
   if (fast .and. bonded_halo_used()) then
      call commposbonded
      return
   end if
!
   allocate (ptemp_recep(nproc))
   allocate (ptemp_send(nproc))
!

   if (fast) then
      ptemp_recep = pneig_recep
      ptemp_send = pneig_send
      ntemp_recep = nneig_recep
      ntemp_send = nneig_send
   else
      ptemp_recep = pbig_recep
      ptemp_send = pbig_send
      ntemp_recep = nbig_recep
      ntemp_send = nbig_send
   end if
!
   call halo_pos(ntemp_recep,ptemp_recep,ntemp_send,ptemp_send)
   deallocate (ptemp_recep)
   deallocate (ptemp_send)
   return
end
!
!> @brief Gives every process the positions of all the atoms.
!>
!> Exchanges domlen and the glob indexes of every domain (overwriting
!> bufbeg and the glob entries after the local atoms), then x, y, z.
!> The halo layout is then invalid until orderbuffer rebuilds it (as
!> ddpme3d does right after it in minimize): not for use within a step.
!> Collective over COMM_TINKER.
!> @ingroup parallel
subroutine sendallpos
   use atoms
   use domdec
   use inform
   use iounit
   use mpi
   implicit none
   integer i,iglob,iloc,iproc,tag,ierr
   integer status(MPI_STATUS_SIZE),count
   integer, allocatable :: reqsend(:),reqrec(:)
   real*8, allocatable :: postemp(:,:)
!
   if (deb_Path) write(iout,*), 'sendallpos '
!
!
   allocate (reqsend(nproc))
   allocate (reqrec(nproc))
   allocate (postemp(3,n))
   postemp = 0d0
!
!     put the arrays to be sent in the right order
!
   do i = 1, nloc
      iglob = glob(i)
      postemp(1,i) = x(iglob)
      postemp(2,i) = y(iglob)
      postemp(3,i) = z(iglob)
   end do
!
!     get the sizes of the domains
!
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_IRECV(domlen(iproc+1),1,MPI_INT,iproc,tag,&
         &COMM_TINKER,reqrec(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_ISEND(domlen(rank+1),1,MPI_INT,iproc,tag,&
         &COMM_TINKER,reqsend(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         call MPI_WAIT(reqsend(iproc+1),status,ierr)
         call MPI_WAIT(reqrec(iproc+1),status,ierr)
      end if
   end do
!
   bufbeg(rank+1) = 1
   count = domlen(rank+1)
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         if (domlen(iproc+1).eq.0) then
            bufbeg(iproc+1) = 1
         else
            bufbeg(iproc+1) = count + 1
         end if
         count = count + domlen(iproc+1)
      end if
   end do
!
!     get the indexes
!
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_IRECV(glob(bufbeg(iproc+1)),domlen(iproc+1),MPI_INT,&
         &iproc,tag,COMM_TINKER,reqrec(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_ISEND(glob,domlen(rank+1),MPI_INT,iproc,tag,&
         &COMM_TINKER,reqsend(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         call MPI_WAIT(reqsend(iproc+1),status,ierr)
         call MPI_WAIT(reqrec(iproc+1),status,ierr)
      end if
   end do
!
!     get the positions
!
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_IRECV(postemp(1,bufbeg(iproc+1)),3*domlen(iproc+1),&
         &MPI_REAL8,iproc,tag,COMM_TINKER,reqrec(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_ISEND(postemp,3*nloc,MPI_REAL8,iproc,tag,&
         &COMM_TINKER,reqsend(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         call MPI_WAIT(reqsend(iproc+1),status,ierr)
         call MPI_WAIT(reqrec(iproc+1),status,ierr)
      end if
   end do
!
!     put it back in the global arrays
!
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         do i = 1, domlen(iproc+1)
            iloc = bufbeg(iproc+1)+i-1
            iglob = glob(iloc)
            x(iglob) = postemp(1,iloc)
            y(iglob) = postemp(2,iloc)
            z(iglob) = postemp(3,iloc)
         end do
      end if
   end do
!
   deallocate (reqsend)
   deallocate (reqrec)
   deallocate (postemp)
   return
end


!
!> @brief Gives every process the values of a vector over all the atoms
!> during a minimization.
!>
!> Each process sends the entries of its local atoms and receives those
!> of the others; domlen, bufbeg and glob are exchanged as in
!> sendallpos. Collective over COMM_TINKER.
!> @param[in,out] xx vector of 3*n values, three per atom in global order
!> @ingroup parallel
subroutine sendvecmin(xx)
   use atoms
   use domdec
   use inform
   use iounit
   use mpi
   implicit none
   integer i,iglob,iloc,iproc,tag,ierr,j
   integer status(MPI_STATUS_SIZE),count
   integer, allocatable :: reqsend(:),reqrec(:)
   real*8, allocatable :: temp(:,:)
   real*8 xx(3*n)
!
   if (deb_Path) write(iout,*), 'sendvecmin '
!
   allocate (reqrec(nproc))
   allocate (reqsend(nproc))
   allocate (temp(3,n))
   temp = 0d0
!
!     put the arrays to be sent in the right order
!
   do i = 1, nloc
      iglob = glob(i)
      do j = 1, 3
         temp(j,i) = xx(3*(iglob-1)+j)
      end do
   end do
!
!     get the sizes of the domains
!
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_IRECV(domlen(iproc+1),1,MPI_INT,iproc,tag,&
         &COMM_TINKER,reqrec(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_ISEND(domlen(rank+1),1,MPI_INT,iproc,tag,&
         &COMM_TINKER,reqsend(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         call MPI_WAIT(reqsend(iproc+1),status,ierr)
         call MPI_WAIT(reqrec(iproc+1),status,ierr)
      end if
   end do
!
   bufbeg(rank+1) = 1
   count = domlen(rank+1)
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         if (domlen(iproc+1).eq.0) then
            bufbeg(iproc+1) = 1
         else
            bufbeg(iproc+1) = count + 1
         end if
         count = count + domlen(iproc+1)
      end if
   end do
!
!     get the indexes
!
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_IRECV(glob(bufbeg(iproc+1)),domlen(iproc+1),MPI_INT,&
         &iproc,tag,COMM_TINKER,reqrec(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_ISEND(glob,domlen(rank+1),MPI_INT,iproc,tag,&
         &COMM_TINKER,reqsend(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         call MPI_WAIT(reqsend(iproc+1),status,ierr)
         call MPI_WAIT(reqrec(iproc+1),status,ierr)
      end if
   end do
!
!     get the values of xx
!
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_IRECV(temp(1,bufbeg(iproc+1)),3*domlen(iproc+1),&
         &MPI_REAL8,iproc,tag,COMM_TINKER,reqrec(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         tag = 1
         call MPI_ISEND(temp,3*nloc,MPI_REAL8,iproc,tag,&
         &COMM_TINKER,reqsend(iproc+1),ierr)
      end if
   end do
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         call MPI_WAIT(reqsend(iproc+1),status,ierr)
         call MPI_WAIT(reqrec(iproc+1),status,ierr)
      end if
   end do
!
!     put it back in the global arrays
!
   do iproc = 0, nproc-1
      if (iproc.ne.rank) then
         do i = 1, domlen(iproc+1)
            iloc = bufbeg(iproc+1)+i-1
            iglob = glob(iloc)
            xx(3*(iglob-1)+1) = temp(1,iloc)
            xx(3*(iglob-1)+2) = temp(2,iloc)
            xx(3*(iglob-1)+3) = temp(3,iloc)
         end do
      end if
   end do
!
   deallocate (reqrec)
   deallocate (reqsend)
   deallocate (temp)
   return
end
!
!> @brief Sums on their owners the forces computed on atoms of other
!> processes: reciprocal space part (commforcesrec) then halo part
!> (commforcesbloc).
!>
!> The times are added to timecommforcesrec and timecommforcesreal.
!> @param[in,out] derivs gradient of the local atoms (3, nbloc), to which
!>                       the contributions of the other processes are
!>                       added
!> @ingroup parallel
subroutine commforces(derivs)
   use inform
   use iounit
   use timestat
   use mpi
   implicit none
   real*8 derivs(3,*)
   real*8 time0,time1
!
   if (deb_Path) write(iout,*), 'commforces '
!
!
   time0 = mpi_wtime()
   call commforcesrec(derivs)
   time1 = mpi_wtime()
   timecommforcesrec = timecommforcesrec + time1-time0
   time0 = mpi_wtime()
   call commforcesbloc(derivs)
   time1 = mpi_wtime()
   timecommforcesreal = timecommforcesreal + time1-time0
   return
end
!
!> @brief Sums on their owners the forces computed on atoms of other
!> processes, within the RESPA integrator.
!>
!> Fast forces: commforcesbonded; slow forces: commforcesrec and
!> commforcesbloc. The times are added to timecommforcesreal and
!> timecommforcesrec.
!> @param[in,out] derivs gradient of the local atoms, to which the
!>                       contributions of the other processes are added
!> @param[in] fast true for the fast forces, false for the slow ones
!> @ingroup parallel
subroutine commforcesrespa(derivs,fast)
   use inform
   use iounit
   use timestat
   use mpi
   implicit none
   real*8 derivs(3,*)
   real*8 time0,time1
   logical fast
!
   if (deb_Path) write(iout,*), 'commforcesrespa '
!
!
   if (fast) then
      time0 = mpi_wtime()
      call commforcesbonded(derivs)
      time1 = mpi_wtime()
      timecommforcesreal = timecommforcesreal + time1-time0
   else
      time0 = mpi_wtime()
      call commforcesrec(derivs)
      time1 = mpi_wtime()
      timecommforcesrec = timecommforcesrec + time1-time0
      time0 = mpi_wtime()
      call commforcesbloc(derivs)
      time1 = mpi_wtime()
      timecommforcesreal = timecommforcesreal + time1-time0
   end if
   return
end
!
!> @brief Sums on their owners the forces computed on atoms of other
!> processes, within the RESPA1 integrator.
!>
!> rule 0 (fast forces): commforcesbonded; rule 1 (intermediate forces):
!> commforcesshortbloc; rule 2 (slow forces): commforcesrec and
!> commforcesbloc. Any other rule prints an error message on rank 0.
!> @param[in,out] derivs gradient of the local atoms, to which the
!>                       contributions of the other processes are added
!> @param[in] rule 0, 1 or 2 for the fast, intermediate or slow forces
!> @ingroup parallel
subroutine commforcesrespa1(derivs,rule)
   use domdec
   use inform
   use iounit
   use timestat
   use mpi
   implicit none
   integer rule
   real*8 derivs(3,*)
   real*8 time0,time1
1000 format(' illegal rule in commforcesrespa1.')
!
!     rule = 0: fast part of the forces
!     rule = 1: intermediate part of the forces
!     rule = 2: slow part of the forces
!
   if (deb_Path) write(iout,*), 'commforcesrespa1 '
!
   if (rule.eq.0) then
      time0 = mpi_wtime()
      call commforcesbonded(derivs)
      time1 = mpi_wtime()
      timecommforcesreal = timecommforcesreal + time1-time0
   else if (rule.eq.1) then
      time0 = mpi_wtime()
      call commforcesshortbloc(derivs)
      time1 = mpi_wtime()
      timecommforcesreal = timecommforcesreal + time1-time0
   else if (rule.eq.2) then
      time0 = mpi_wtime()
      call commforcesrec(derivs)
      time1 = mpi_wtime()
      timecommforcesrec = timecommforcesrec + time1-time0
      time0 = mpi_wtime()
      call commforcesbloc(derivs)
      time1 = mpi_wtime()
      timecommforcesreal = timecommforcesreal + time1-time0
   else
      if (rank.eq.0) write(iout,1000)
   end if
   return
end
!
!> @brief Sums the energy components over the processes, on rank 0.
!>
!> ec, em, ep, epot, esum, einter (and edsp with dispersion PME) are
!> reduced over COMM_TINKER, the virial vir is summed on every process,
!> then the other terms (bonded, vdW, repulsion, charge transfer,
!> restraints, extra, and edsp without dispersion PME) are reduced over
!> comm_dir with use_pmecore, COMM_TINKER otherwise; reciprocal-only
!> processes skip this last part. Collective.
!> @param[in,out] epot potential energy (kcal/mol), summed on rank 0
!> @ingroup parallel
subroutine reduceen(epot)
   use domdec
   use energi
   use inform
   use iounit
   use inter
   use potent
   use virial
   use mpi
   implicit none
   integer ierr,commloc
   real*8 epot
   real*8 buffer1(7),buffer2(20)
!
   if (deb_Path) write(iout,*), 'reduceen '
!
!
   if (use_pmecore) then
      commloc = comm_dir
   else
      commloc = COMM_TINKER
   end if
!
   buffer1(1) = ec
   buffer1(2) = em
   buffer1(3) = ep
   buffer1(4) = epot
   buffer1(5) = esum
   buffer1(6) = einter
   if (use_dewald) then
      buffer1(7) = edsp
   else
      buffer1(7) = 0d0
   end if
!
   if (rank.eq.0) then
      call MPI_REDUCE(MPI_IN_PLACE,buffer1,7,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
   else
      call MPI_REDUCE(buffer1,buffer1,7,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
   end if
   ec = buffer1(1)
   em = buffer1(2)
   ep = buffer1(3)
   epot = buffer1(4)
   esum = buffer1(5)
   einter = buffer1(6)
   if (use_dewald) edsp = buffer1(7)
!
!   MPI: get virial
!
   call MPI_ALLREDUCE(MPI_IN_PLACE,vir,9,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
!
   if ((use_pmecore).and.(rank.gt.(ndir-1))) return
!
   buffer2(1) = eba
   buffer2(2) = ea
   buffer2(3) = eb
   buffer2(4) = ev
   buffer2(5) = eub
   buffer2(6) = eaa
   buffer2(7) = eopb
   buffer2(8) = eopd
   buffer2(9) = eid
   buffer2(10) = eit
   buffer2(11) = et
   buffer2(12) = ept
   buffer2(13) = ebt
   buffer2(14) = ett
   buffer2(15) = eg
   buffer2(16) = ex
   buffer2(17) = er
   buffer2(18) = ect
   buffer2(19) = eat
   if (.not.use_dewald) then
      buffer2(20) = edsp
   else
      buffer2(20) = 0d0
   end if
!
   if (rank.eq.0) then
      call MPI_REDUCE(MPI_IN_PLACE,buffer2,20,MPI_REAL8,MPI_SUM,0,&
      &commloc,ierr)
   else
      call MPI_REDUCE(buffer2,buffer2,20,MPI_REAL8,MPI_SUM,0,&
      &commloc,ierr)
   end if
!
   eba  = buffer2(1)
   ea   = buffer2(2)
   eb   = buffer2(3)
   ev   = buffer2(4)
   eub  = buffer2(5)
   eaa  = buffer2(6)
   eopb = buffer2(7)
   eopd = buffer2(8)
   eid  = buffer2(9)
   eit  = buffer2(10)
   et   = buffer2(11)
   ept  = buffer2(12)
   ebt  = buffer2(13)
   ett  = buffer2(14)
   eg   = buffer2(15)
   ex   = buffer2(16)
   er   = buffer2(17)
   ect  = buffer2(18)
   eat  = buffer2(19)
   if (.not.use_dewald) edsp = buffer2(20)
!
   return
end

!
!> @brief Sums over the processes the potential energy and the virial of
!> the inner steps of the multiple time step integrators.
!>
!> One reduction after the inner steps instead of one per inner step
!> (the components of the energy are summed by reduceen at the end of
!> the step). Collective over COMM_TINKER (MPI_ALLREDUCE).
!> @param[in,out] ealt potential energy of the inner terms (kcal/mol)
!> @param[in,out] viralt virial of the inner terms (3,3)
!> @ingroup parallel
subroutine reducefast(ealt,viralt)
   use domdec
   use mpi
   implicit none
   integer ierr
   real*8 ealt,viralt(3,3)
   real*8 buffer(10)
!
   buffer(1) = ealt
   buffer(2:10) = reshape(viralt,(/9/))
   call MPI_ALLREDUCE(MPI_IN_PLACE,buffer,10,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   ealt = buffer(1)
   viralt = reshape(buffer(2:10),(/3,3/))
   return
end
!
!> @brief Sums on their owners the bonded forces (debond) computed on
!> atoms of the neighboring processes (pneig lists).
!>
!> Uses the bonded halo (commforcesbondedhalo) when bonded_halo_used is
!> true; otherwise the whole blocks of the pneig_recep processes are
!> sent back. Reciprocal-only processes (use_pmecore) return at once.
!> An original comment asks whether this should use nlocnl.
!> @param[in,out] derivs gradient (3, nbloc), to which the contributions
!>                       received for the local atoms are added
!> @ingroup parallel
subroutine commforcesbonded(derivs)
   use sizes
   use atoms
   use deriv
   use domdec
   use inform
   use iounit
   use potent
   use mpi
   implicit none
   integer i,j,tag,ierr,iproc
   integer iloc
   integer, allocatable :: reqsend(:),reqrec(:)
   real*8, allocatable :: buffer(:,:,:)
   real*8, allocatable :: buffers(:,:)
   real*8 derivs(3,nbloc)
   integer status(MPI_STATUS_SIZE)
   logical bonded_halo_used
!
   if (deb_Path) write(iout,*), 'commforcesbonded '
!
!
   if ((use_pmecore).and.(rank.gt.ndir-1)) return
   if (bonded_halo_used()) then
      call commforcesbondedhalo(derivs)
      return
   end if
!
!     allocate some arrays
!
   allocate (reqsend(nproc))
   allocate (reqrec(nproc))
   allocate (buffer(3,max(1,nloc),nneig_send))
   allocate (buffers(3,nbloc))
!      buffer = 0d0
!
!     communicate forces
!
!     MPI : begin reception in buffer
!
   do i = 1, nneig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pneig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   do iproc = 1, nneig_recep
      do i = 1, domlen(pneig_recep(iproc)+1)
         iloc = bufbeg(pneig_recep(iproc)+1)+i-1
         buffers(1,iloc) = debond(1,iloc)
         buffers(2,iloc) = debond(2,iloc)
         buffers(3,iloc) = debond(3,iloc)
      end do
   end do
!
!     MPI : begin sending
!
   do i = 1, nneig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pneig_recep(i)+1)),&
      &3*domlen(pneig_recep(i)+1),&
      &MPI_REAL8,pneig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nneig_send
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nneig_recep
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nneig_send
      do j = 1, nloc
         derivs(1,j) = derivs(1,j) + buffer(1,j,i)
         derivs(2,j) = derivs(2,j) + buffer(2,j,i)
         derivs(3,j) = derivs(3,j) + buffer(3,j,i)
      end do
   end do
!
   deallocate (reqsend)
   deallocate (reqrec)
   deallocate (buffer)
   deallocate (buffers)
   return
end
!
!> @brief Sums on their owners the forces of the halo atoms (pbig lists,
!> through halo_sum_l).
!>
!> The values sent are those of desum, whatever derivs; what comes back
!> is added to derivs. Reciprocal-only processes (use_pmecore) return at
!> once.
!> @param[in,out] derivs gradient (3, nbloc), to which the contributions
!>                       received for the local atoms are added
!> @ingroup parallel
subroutine commforcesbloc(derivs)
   use sizes
   use atoms
   use deriv
   use domdec
   use inform
   use iounit
   use potent
   use mpi
   implicit none
   integer i,tag,ierr
   integer, allocatable :: reqsend(:),reqrec(:)
   real*8, allocatable :: buffer(:,:,:)
   real*8, allocatable :: buffers(:,:)
   real*8 derivs(3,nbloc)
   integer status(MPI_STATUS_SIZE)
!
   if (deb_Path) write(iout,*), 'commforcesbloc '
!
!
   if ((use_pmecore).and.(rank.gt.ndir-1)) return
!
   call halo_sum_l(3,desum,derivs,nbig_recep,pbig_recep,nbig_send,&
   &pbig_send)
   return
end
!
!> @brief Sums on their owners the short range forces of the halo atoms
!> (pbigshort lists, through halo_sum_l).
!>
!> The values sent are those of desum, whatever derivs; what comes back
!> is added to derivs. Reciprocal-only processes (use_pmecore) return at
!> once.
!> @param[in,out] derivs gradient (3, nbloc), to which the contributions
!>                       received for the local atoms are added
!> @ingroup parallel
subroutine commforcesshortbloc(derivs)
   use sizes
   use atoms
   use deriv
   use domdec
   use inform
   use iounit
   use potent
   use mpi
   implicit none
   integer i,tag,ierr
   integer, allocatable :: reqsend(:),reqrec(:)
   real*8, allocatable :: buffer(:,:,:)
   real*8, allocatable :: buffers(:,:)
   real*8 derivs(3,nbloc)
   integer status(MPI_STATUS_SIZE)
!
   if (deb_Path) write(iout,*), 'commforcesshortbloc '
!
!
   if ((use_pmecore).and.(rank.gt.ndir-1)) return
!
   call halo_sum_l(3,desum,derivs,nbigshort_recep,pbigshort_recep,&
   &nbigshort_send,pbigshort_send)
   return
end
!
!> @brief Sums on their owners the reciprocal space forces
!> (demrec + deprec + decrec + dedsprec).
!>
!> The reciprocal space processes first sum the contributions of their
!> reciprocal neighbors (prec lists), then send them to the direct space
!> processes owning the atoms (precdir lists), which add them to derivs.
!> With dotstgrad the four terms are also communicated separately and
!> added to dem, dep, dec and dedsp.
!> @param[in,out] derivs gradient of the local atoms, to which the
!>                       reciprocal space forces are added
!> @ingroup parallel
subroutine commforcesrec(derivs)
   use sizes
   use deriv
   use domdec
   use inform
   use iounit
   use potent
   use mpi
   implicit none
   integer i,j,tag,ierr,iproc,iglob,iloc
   integer jloc,jglob,jlocrec
   integer rankloc,commloc,nprocloc
   integer, allocatable :: reqsend(:),reqrec(:)
   real*8, allocatable :: buffer(:,:,:),buffer2(:,:,:)
   real*8, allocatable :: buffers(:,:),buffers2(:,:)
   real*8, allocatable :: temprec(:,:)
   real*8 derivs(3,*)
   integer status(MPI_STATUS_SIZE)
!
   if (deb_Path) write(iout,*), 'commforcesrec '
!

   if (use_pmecore) then
      nprocloc = nrec
      commloc  = comm_rec
      rankloc  = rank_bis
   else
      nprocloc = nproc
      commloc  = COMM_TINKER
      rankloc  = rank
   end if
!
!     allocate some arrays
!
   allocate (reqsend(nproc))
   allocate (reqrec(nproc))
   allocate (buffer(3,max(1,nloc),nrecdir_send1))
   allocate (buffers(3,max(1,nblocrecdir)))
   allocate (buffer2(3,nlocrec2,nrec_send))
   allocate (buffers2(3,max(1,nlocrec2)))
   allocate (temprec(3,nlocrec2))
!
!     first do rec rec communications
!
!
!     MPI : begin reception in buffer
!
   do i = 1, nrec_send
      tag = 1
      call MPI_IRECV(buffer2(1,1,i),3*nlocrec,&
      &MPI_REAL8,prec_send(i),tag,commloc,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers2(:,(nlocrec+1):nlocrec2)= demrec(:,(nlocrec+1):nlocrec2)+&
   &deprec(:,(nlocrec+1):nlocrec2)+ decrec(:,(nlocrec+1):nlocrec2)+&
   &dedsprec(:,(nlocrec+1):nlocrec2)
!
   do i = 1, nrec_recep
      tag = 1
      call MPI_ISEND(buffers2(1,bufbegrec(prec_recep(i)+1)),&
      &3*domlenrec(prec_recep(i)+1),&
      &MPI_REAL8,prec_recep(i),tag,commloc,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nrec_send
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nrec_recep
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   temprec = demrec + deprec + decrec + dedsprec
   do i = 1, nrec_send
      do j = 1, nlocrec
         temprec(1,j) = temprec(1,j) + buffer2(1,j,i)
         temprec(2,j) = temprec(2,j) + buffer2(2,j,i)
         temprec(3,j) = temprec(3,j) + buffer2(3,j,i)
      end do
   end do

!
!     then do rec dir communications
!
!     MPI : begin reception in buffer
!
   do i = 1, nrecdir_send1
      if (precdir_send1(i).ne.rank) then
         tag = 1
         call MPI_IRECV(buffer(1,1,i),3*nloc,&
         &MPI_REAL8,precdir_send1(i),tag,COMM_TINKER,reqrec(i),ierr)
      end if
   end do
!
!     Move in array
!
   do i = 1, nrecdir_recep1
      if (precdir_recep1(i).ne.rank) then
         do j = 1, domlen(precdir_recep1(i)+1)
            jloc = bufbeg(precdir_recep1(i)+1)+j-1
            jglob = glob(jloc)
            if (repartrec(jglob).eq.rankloc) then
               jlocrec = locrec(jglob)
               buffers(1,jloc) = temprec(1,jlocrec)
               buffers(2,jloc) = temprec(2,jlocrec)
               buffers(3,jloc) = temprec(3,jlocrec)
            else
               buffers(1,jloc) = 0d0
               buffers(2,jloc) = 0d0
               buffers(3,jloc) = 0d0
            end if
         end do
      end if
   end do
!
   do i = 1, nrecdir_recep1
      if (precdir_recep1(i).ne.rank) then
         tag = 1
         call MPI_ISEND(buffers(1,bufbeg(precdir_recep1(i)+1)),&
         &3*domlen(precdir_recep1(i)+1),&
         &MPI_REAL8,precdir_recep1(i),tag,COMM_TINKER,reqsend(i),ierr)
      end if
   end do
!
   do i = 1, nrecdir_send1
      if (precdir_send1(i).ne.rank) then
         call MPI_WAIT(reqrec(i),status,ierr)
      end if
   end do
   do i = 1, nrecdir_recep1
      if (precdir_recep1(i).ne.rank) then
         call MPI_WAIT(reqsend(i),status,ierr)
      end if
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nrecdir_send1
      if (precdir_send1(i).ne.rank) then
         do j = 1, nloc
            derivs(1,j) = derivs(1,j) + buffer(1,j,i)
            derivs(2,j) = derivs(2,j) + buffer(2,j,i)
            derivs(3,j) = derivs(3,j) + buffer(3,j,i)
         end do
      else
         do j = 1, nlocrec
            iglob = globrec(j)
            iloc = loc(iglob)
            if (repart(iglob).eq.rank) then
               derivs(1,iloc) = derivs(1,iloc) + temprec(1,j)
               derivs(2,iloc) = derivs(2,iloc) + temprec(2,j)
               derivs(3,iloc) = derivs(3,iloc) + temprec(3,j)
            end if
         end do
      end if
   end do
!
!    Communicate separately the direct and reciprocal torques if testgrad is
!    being used
!
   if (dotstgrad) then
!
!     first do rec rec communications
!
!     MPI : begin reception in buffer
!
      do i = 1, nrec_send
         tag = 1
         call MPI_IRECV(buffer2(1,1,i),3*nlocrec,&
         &MPI_REAL8,prec_send(i),tag,commloc,reqrec(i),ierr)
      end do
!
!     MPI : move in buffer
!
      buffers2(:,(nlocrec+1):nlocrec2)=demrec(:,(nlocrec+1):nlocrec2)
!
      do i = 1, nrec_recep
         tag = 1
         call MPI_ISEND(buffers2(1,bufbegrec(prec_recep(i)+1)),&
         &3*domlenrec(prec_recep(i)+1),&
         &MPI_REAL8,prec_recep(i),tag,commloc,&
         &reqsend(i),ierr)
      end do
!
      do i = 1, nrec_send
         call MPI_WAIT(reqrec(i),status,ierr)
      end do
      do i = 1, nrec_recep
         call MPI_WAIT(reqsend(i),status,ierr)
      end do
!
!     MPI : move in global arrays
!
      temprec = demrec

      do i = 1, nrec_send
         do j = 1, nlocrec
            temprec(1,j) = temprec(1,j) + buffer2(1,j,i)
            temprec(2,j) = temprec(2,j) + buffer2(2,j,i)
            temprec(3,j) = temprec(3,j) + buffer2(3,j,i)
         end do
      end do
!
!     MPI : begin reception in buffer
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            tag = 1
            call MPI_IRECV(buffer(1,1,i),3*nloc,&
            &MPI_REAL8,precdir_send1(i),tag,COMM_TINKER,reqrec(i),ierr)
         end if
      end do
!
!       MPI : move in buffer
!
      do iproc = 1, nrecdir_recep1
         if (precdir_recep1(iproc).ne.rank) then
            do i = 1, domlen(precdir_recep1(iproc)+1)
               jloc = bufbeg(precdir_recep1(iproc)+1)+i-1
               jglob = glob(jloc)
               if (repartrec(jglob).eq.rankloc) then
                  jlocrec = locrec(jglob)
                  buffers(1,jloc) = temprec(1,jlocrec)
                  buffers(2,jloc) = temprec(2,jlocrec)
                  buffers(3,jloc) = temprec(3,jlocrec)
               else
                  buffers(1,jloc) = 0d0
                  buffers(2,jloc) = 0d0
                  buffers(3,jloc) = 0d0
               end if
            end do
         end if
      end do
!
      do i = 1, nrecdir_recep1
         if (precdir_recep1(i).ne.rank) then
            tag = 1
            call MPI_ISEND(buffers(1,bufbeg(precdir_recep1(i)+1)),&
            &3*domlen(precdir_recep1(i)+1),&
            &MPI_REAL8,precdir_recep1(i),tag,COMM_TINKER,&
            &reqsend(i),ierr)
         end if
      end do
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            call MPI_WAIT(reqrec(i),status,ierr)
         end if
      end do
      do i = 1, nrecdir_recep1
         if (precdir_recep1(i).ne.rank) then
            call MPI_WAIT(reqsend(i),status,ierr)
         end if
      end do
!
!       MPI : move in global arrays
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            do j = 1, nloc
               iglob = glob(j)
               dem(1,j) = dem(1,j) + buffer(1,j,i)
               dem(2,j) = dem(2,j) + buffer(2,j,i)
               dem(3,j) = dem(3,j) + buffer(3,j,i)
            end do
         else
            do j = 1, nlocrec
               iglob = globrec(j)
               iloc = loc(iglob)
               if (repart(iglob).eq.rank) then
                  dem(1,iloc) = dem(1,iloc)+temprec(1,j)
                  dem(2,iloc) = dem(2,iloc)+temprec(2,j)
                  dem(3,iloc) = dem(3,iloc)+temprec(3,j)
               end if
            end do
         end if
      end do
!
!
!     first do rec rec communications
!
!     MPI : begin reception in buffer
!
      do i = 1, nrec_send
         tag = 1
         call MPI_IRECV(buffer2(1,1,i),3*nlocrec,&
         &MPI_REAL8,prec_send(i),tag,commloc,reqrec(i),ierr)
      end do
!
!     MPI : move in buffer
!
      buffers2(:,(nlocrec+1):nlocrec2)=deprec(:,(nlocrec+1):nlocrec2)
!
      do i = 1, nrec_recep
         tag = 1
         call MPI_ISEND(buffers2(1,bufbegrec(prec_recep(i)+1)),&
         &3*domlenrec(prec_recep(i)+1),&
         &MPI_REAL8,prec_recep(i),tag,commloc,&
         &reqsend(i),ierr)
      end do
!
      do i = 1, nrec_send
         call MPI_WAIT(reqrec(i),status,ierr)
      end do
      do i = 1, nrec_recep
         call MPI_WAIT(reqsend(i),status,ierr)
      end do
!
!     MPI : move in global arrays
!
      temprec = deprec

      do i = 1, nrec_send
         do j = 1, nlocrec
            temprec(1,j) = temprec(1,j) + buffer2(1,j,i)
            temprec(2,j) = temprec(2,j) + buffer2(2,j,i)
            temprec(3,j) = temprec(3,j) + buffer2(3,j,i)
         end do
      end do
!
!     MPI : begin reception in buffer
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            tag = 1
            call MPI_IRECV(buffer(1,1,i),3*nloc,&
            &MPI_REAL8,precdir_send1(i),tag,COMM_TINKER,reqrec(i),ierr)
         end if
      end do
!
!       MPI : move in buffer
!
      do iproc = 1, nrecdir_recep1
         if (precdir_recep1(iproc).ne.rank) then
            do i = 1, domlen(precdir_recep1(iproc)+1)
               jloc = bufbeg(precdir_recep1(iproc)+1)+i-1
               jglob = glob(jloc)
               if (repartrec(jglob).eq.rankloc) then
                  jlocrec = locrec(jglob)
                  buffers(1,jloc) = temprec(1,jlocrec)
                  buffers(2,jloc) = temprec(2,jlocrec)
                  buffers(3,jloc) = temprec(3,jlocrec)
               else
                  buffers(1,jloc) = 0d0
                  buffers(2,jloc) = 0d0
                  buffers(3,jloc) = 0d0
               end if
            end do
         end if
      end do
!
      do i = 1, nrecdir_recep1
         if (precdir_recep1(i).ne.rank) then
            tag = 1
            call MPI_ISEND(buffers(1,bufbeg(precdir_recep1(i)+1)),&
            &3*domlen(precdir_recep1(i)+1),&
            &MPI_REAL8,precdir_recep1(i),tag,COMM_TINKER,&
            &reqsend(i),ierr)
         end if
      end do
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            call MPI_WAIT(reqrec(i),status,ierr)
         end if
      end do
      do i = 1, nrecdir_recep1
         if (precdir_recep1(i).ne.rank) then
            call MPI_WAIT(reqsend(i),status,ierr)
         end if
      end do
!
!       MPI : move in global arrays
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            do j = 1, nloc
               iglob = glob(j)
               dep(1,j) = dep(1,j) + buffer(1,j,i)
               dep(2,j) = dep(2,j) + buffer(2,j,i)
               dep(3,j) = dep(3,j) + buffer(3,j,i)
            end do
         else
            do j = 1, nlocrec
               iglob = globrec(j)
               iloc = loc(iglob)
               if (repart(iglob).eq.rank) then
                  dep(1,iloc) = dep(1,iloc)+temprec(1,j)
                  dep(2,iloc) = dep(2,iloc)+temprec(2,j)
                  dep(3,iloc) = dep(3,iloc)+temprec(3,j)
               end if
            end do
         end if
      end do
!
!     first do rec rec communications
!
!     MPI : begin reception in buffer
!
      do i = 1, nrec_send
         tag = 1
         call MPI_IRECV(buffer2(1,1,i),3*nlocrec,&
         &MPI_REAL8,prec_send(i),tag,commloc,reqrec(i),ierr)
      end do
!
!     MPI : move in buffer
!
      buffers2(:,(nlocrec+1):nlocrec2)=decrec(:,(nlocrec+1):nlocrec2)
!
      do i = 1, nrec_recep
         tag = 1
         call MPI_ISEND(buffers2(1,bufbegrec(prec_recep(i)+1)),&
         &3*domlenrec(prec_recep(i)+1),&
         &MPI_REAL8,prec_recep(i),tag,commloc,&
         &reqsend(i),ierr)
      end do
!
      do i = 1, nrec_send
         call MPI_WAIT(reqrec(i),status,ierr)
      end do
      do i = 1, nrec_recep
         call MPI_WAIT(reqsend(i),status,ierr)
      end do
!
!     MPI : move in global arrays
!
      temprec = decrec
      do i = 1, nrec_send
         do j = 1, nlocrec
            temprec(1,j) = temprec(1,j) + buffer2(1,j,i)
            temprec(2,j) = temprec(2,j) + buffer2(2,j,i)
            temprec(3,j) = temprec(3,j) + buffer2(3,j,i)
         end do
      end do
!
!     MPI : begin reception in buffer
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            tag = 1
            call MPI_IRECV(buffer(1,1,i),3*nloc,&
            &MPI_REAL8,precdir_send1(i),tag,COMM_TINKER,reqrec(i),ierr)
         end if
      end do
!
!       MPI : move in buffer
!
      do iproc = 1, nrecdir_recep1
         if (precdir_recep1(iproc).ne.rank) then
            do i = 1, domlen(precdir_recep1(iproc)+1)
               jloc = bufbeg(precdir_recep1(iproc)+1)+i-1
               jglob = glob(jloc)
               if (repartrec(jglob).eq.rankloc) then
                  jlocrec = locrec(jglob)
                  buffers(1,jloc) = temprec(1,jlocrec)
                  buffers(2,jloc) = temprec(2,jlocrec)
                  buffers(3,jloc) = temprec(3,jlocrec)
               else
                  buffers(1,jloc) = 0d0
                  buffers(2,jloc) = 0d0
                  buffers(3,jloc) = 0d0
               end if
            end do
         end if
      end do
!
      do i = 1, nrecdir_recep1
         if (precdir_recep1(i).ne.rank) then
            tag = 1
            call MPI_ISEND(buffers(1,bufbeg(precdir_recep1(i)+1)),&
            &3*domlen(precdir_recep1(i)+1),&
            &MPI_REAL8,precdir_recep1(i),tag,COMM_TINKER,&
            &reqsend(i),ierr)
         end if
      end do
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            call MPI_WAIT(reqrec(i),status,ierr)
         end if
      end do
      do i = 1, nrecdir_recep1
         if (precdir_recep1(i).ne.rank) then
            call MPI_WAIT(reqsend(i),status,ierr)
         end if
      end do
!
!       MPI : move in global arrays
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            do j = 1, nloc
               iglob = glob(j)
               dec(1,j) = dec(1,j) + buffer(1,j,i)
               dec(2,j) = dec(2,j) + buffer(2,j,i)
               dec(3,j) = dec(3,j) + buffer(3,j,i)
            end do
         else
            do j = 1, nlocrec
               iglob = globrec(j)
               iloc = loc(iglob)
               if (repart(iglob).eq.rank) then
                  dec(1,iloc) = dec(1,iloc)+temprec(1,j)
                  dec(2,iloc) = dec(2,iloc)+temprec(2,j)
                  dec(3,iloc) = dec(3,iloc)+temprec(3,j)
               end if
            end do
         end if
      end do
!
!     first do rec rec communications
!
!     MPI : begin reception in buffer
!
      do i = 1, nrec_send
         tag = 1
         call MPI_IRECV(buffer2(1,1,i),3*nlocrec,&
         &MPI_REAL8,prec_send(i),tag,commloc,reqrec(i),ierr)
      end do
!
!     MPI : move in buffer
!
      buffers2(:,(nlocrec+1):nlocrec2)=dedsprec(:,(nlocrec+1):&
      &nlocrec2)
!
      do i = 1, nrec_recep
         tag = 1
         call MPI_ISEND(buffers2(1,bufbegrec(prec_recep(i)+1)),&
         &3*domlenrec(prec_recep(i)+1),&
         &MPI_REAL8,prec_recep(i),tag,commloc,&
         &reqsend(i),ierr)
      end do
!
      do i = 1, nrec_send
         call MPI_WAIT(reqrec(i),status,ierr)
      end do
      do i = 1, nrec_recep
         call MPI_WAIT(reqsend(i),status,ierr)
      end do
!
!     MPI : move in global arrays
!
      temprec = dedsprec

      do i = 1, nrec_send
         do j = 1, nlocrec
            temprec(1,j) = temprec(1,j) + buffer2(1,j,i)
            temprec(2,j) = temprec(2,j) + buffer2(2,j,i)
            temprec(3,j) = temprec(3,j) + buffer2(3,j,i)
         end do
      end do
!
!     MPI : begin reception in buffer
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            tag = 1
            call MPI_IRECV(buffer(1,1,i),3*nloc,&
            &MPI_REAL8,precdir_send1(i),tag,COMM_TINKER,reqrec(i),ierr)
         end if
      end do
!
!       MPI : move in buffer
!
      do iproc = 1, nrecdir_recep1
         if (precdir_recep1(iproc).ne.rank) then
            do i = 1, domlen(precdir_recep1(iproc)+1)
               jloc = bufbeg(precdir_recep1(iproc)+1)+i-1
               jglob = glob(jloc)
               if (repartrec(jglob).eq.rankloc) then
                  jlocrec = locrec(jglob)
                  buffers(1,jloc) = temprec(1,jlocrec)
                  buffers(2,jloc) = temprec(2,jlocrec)
                  buffers(3,jloc) = temprec(3,jlocrec)
               else
                  buffers(1,jloc) = 0d0
                  buffers(2,jloc) = 0d0
                  buffers(3,jloc) = 0d0
               end if
            end do
         end if
      end do
!
      do i = 1, nrecdir_recep1
         if (precdir_recep1(i).ne.rank) then
            tag = 1
            call MPI_ISEND(buffers(1,bufbeg(precdir_recep1(i)+1)),&
            &3*domlen(precdir_recep1(i)+1),&
            &MPI_REAL8,precdir_recep1(i),tag,COMM_TINKER,&
            &reqsend(i),ierr)
         end if
      end do
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            call MPI_WAIT(reqrec(i),status,ierr)
         end if
      end do
      do i = 1, nrecdir_recep1
         if (precdir_recep1(i).ne.rank) then
            call MPI_WAIT(reqsend(i),status,ierr)
         end if
      end do
!
!       MPI : move in global arrays
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            do j = 1, nloc
               iglob = glob(j)
               dedsp(1,j) = dedsp(1,j) + buffer(1,j,i)
               dedsp(2,j) = dedsp(2,j) + buffer(2,j,i)
               dedsp(3,j) = dedsp(3,j) + buffer(3,j,i)
            end do
         else
            do j = 1, nlocrec
               iglob = globrec(j)
               iloc = loc(iglob)
               if (repart(iglob).eq.rank) then
                  dedsp(1,iloc) = dedsp(1,iloc)+temprec(1,j)
                  dedsp(2,iloc) = dedsp(2,iloc)+temprec(2,j)
                  dedsp(3,iloc) = dedsp(3,iloc)+temprec(3,j)
               end if
            end do
         end if
      end do
   end  if

   deallocate (temprec)
   deallocate (reqsend)
   deallocate (reqrec)
   deallocate (buffer)
   deallocate (buffers)
   deallocate (buffer2)
   deallocate (buffers2)
   return
end
!
!> @brief Sums on their owners the forces of the halo atoms term by term,
!> for the gradient test.
!>
!> For each term (deb, dea, deba, deub, deaa, deopb, deopd, deid, deit,
!> det, dept, debt, deat, dett, dev, der, dedsp, dect, deg, dex, dec,
!> dem, dep), the halo blocks are sent to the pbig_recep processes and
!> what the pbig_send processes send back is added both to the term and
!> to detot.
!> @param[in,out] detot total gradient of the local atoms
!> @ingroup parallel
subroutine commforceststgrad(detot)
   use sizes
   use deriv
   use domdec
   use inform
   use iounit
   use mpi
   implicit none
   integer i,j,tag,ierr
   integer, allocatable :: reqsend(:),reqrec(:)
   real*8, allocatable :: buffer(:,:,:)
   real*8, allocatable :: buffers(:,:)
   real*8 detot(3,*)
   integer status(MPI_STATUS_SIZE)
!
   if (deb_Path) write(iout,*), 'commforceststgrad '
!
!
!     allocate some arrays
!
   allocate (reqsend(nproc))
   allocate (reqrec(nproc))
!
   allocate (buffer(3,max(1,nloc),nbig_send))
   buffer = 0d0
   allocate (buffers(3,nbloc))
   buffers = 0d0
!
!     communicate forces
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = deb(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         deb(1,j) = deb(1,j) + buffer(1,j,i)
         deb(2,j) = deb(2,j) + buffer(2,j,i)
         deb(3,j) = deb(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = dea(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         dea(1,j) = dea(1,j) + buffer(1,j,i)
         dea(2,j) = dea(2,j) + buffer(2,j,i)
         dea(3,j) = dea(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = deba(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         deba(1,j) = deba(1,j) + buffer(1,j,i)
         deba(2,j) = deba(2,j) + buffer(2,j,i)
         deba(3,j) = deba(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = deub(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         deub(1,j) = deub(1,j) + buffer(1,j,i)
         deub(2,j) = deub(2,j) + buffer(2,j,i)
         deub(3,j) = deub(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = deaa(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         deaa(1,j) = deaa(1,j) + buffer(1,j,i)
         deaa(2,j) = deaa(2,j) + buffer(2,j,i)
         deaa(3,j) = deaa(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = deopb(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         deopb(1,j) = deopb(1,j) + buffer(1,j,i)
         deopb(2,j) = deopb(2,j) + buffer(2,j,i)
         deopb(3,j) = deopb(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = deopd(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         deopd(1,j) = deopd(1,j) + buffer(1,j,i)
         deopd(2,j) = deopd(2,j) + buffer(2,j,i)
         deopd(3,j) = deopd(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = deid(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         deid(1,j) = deid(1,j) + buffer(1,j,i)
         deid(2,j) = deid(2,j) + buffer(2,j,i)
         deid(3,j) = deid(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = deit(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         deit(1,j) = deit(1,j) + buffer(1,j,i)
         deit(2,j) = deit(2,j) + buffer(2,j,i)
         deit(3,j) = deit(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = det(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         det(1,j) = det(1,j) + buffer(1,j,i)
         det(2,j) = det(2,j) + buffer(2,j,i)
         det(3,j) = det(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = dept(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         dept(1,j) = dept(1,j) + buffer(1,j,i)
         dept(2,j) = dept(2,j) + buffer(2,j,i)
         dept(3,j) = dept(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = debt(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         debt(1,j) = debt(1,j) + buffer(1,j,i)
         debt(2,j) = debt(2,j) + buffer(2,j,i)
         debt(3,j) = debt(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = deat(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         deat(1,j) = deat(1,j) + buffer(1,j,i)
         deat(2,j) = deat(2,j) + buffer(2,j,i)
         deat(3,j) = deat(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = dett(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         dett(1,j) = dett(1,j) + buffer(1,j,i)
         dett(2,j) = dett(2,j) + buffer(2,j,i)
         dett(3,j) = dett(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = dev(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         dev(1,j) = dev(1,j) + buffer(1,j,i)
         dev(2,j) = dev(2,j) + buffer(2,j,i)
         dev(3,j) = dev(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = der(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         der(1,j) = der(1,j) + buffer(1,j,i)
         der(2,j) = der(2,j) + buffer(2,j,i)
         der(3,j) = der(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = dedsp(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         dedsp(1,j) = dedsp(1,j) + buffer(1,j,i)
         dedsp(2,j) = dedsp(2,j) + buffer(2,j,i)
         dedsp(3,j) = dedsp(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = dect(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         dect(1,j) = dect(1,j) + buffer(1,j,i)
         dect(2,j) = dect(2,j) + buffer(2,j,i)
         dect(3,j) = dect(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = deg(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         deg(1,j) = deg(1,j) + buffer(1,j,i)
         deg(2,j) = deg(2,j) + buffer(2,j,i)
         deg(3,j) = deg(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = dex(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         dex(1,j) = dex(1,j) + buffer(1,j,i)
         dex(2,j) = dex(2,j) + buffer(2,j,i)
         dex(3,j) = dex(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = dec(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         dec(1,j) = dec(1,j) + buffer(1,j,i)
         dec(2,j) = dec(2,j) + buffer(2,j,i)
         dec(3,j) = dec(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = dem(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         dem(1,j) = dem(1,j) + buffer(1,j,i)
         dem(2,j) = dem(2,j) + buffer(2,j,i)
         dem(3,j) = dem(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
!
!     MPI : begin reception in buffer
!
   do i = 1, nbig_send
      tag = 1
      call MPI_IRECV(buffer(1,1,i),3*nloc,&
      &MPI_REAL8,pbig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : move in buffer
!
   buffers(:,(nloc+1):nbloc) = dep(:,(nloc+1):nbloc)
!
   do i = 1, nbig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg(pbig_recep(i)+1)),&
      &3*domlen(pbig_recep(i)+1),&
      &MPI_REAL8,pbig_recep(i),tag,COMM_TINKER,&
      &reqsend(i),ierr)
   end do
!
   do i = 1, nbig_send
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nbig_recep
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nbig_send
      do j = 1, nloc
         dep(1,j) = dep(1,j) + buffer(1,j,i)
         dep(2,j) = dep(2,j) + buffer(2,j,i)
         dep(3,j) = dep(3,j) + buffer(3,j,i)
         detot(1,j) = detot(1,j) + buffer(1,j,i)
         detot(2,j) = detot(2,j) + buffer(2,j,i)
         detot(3,j) = detot(3,j) + buffer(3,j,i)
      end do
   end do
   deallocate (reqrec)
   deallocate (reqsend)
   deallocate (buffer)
   deallocate (buffers)
   return
end
!
!> @brief Sums the energy components over all the processes and gives
!> the result to every process.
!>
!> eba, ea, eb, ec, em, ep, ev, er, edsp, ect, eub, eaa, eopb, eopd, eid,
!> eit, et, ept, ebt, eat, ett, esum, epot, eg, ex and einter are summed
!> with MPI_ALLREDUCE over COMM_TINKER. Collective.
!> @param[in,out] epot potential energy (kcal/mol)
!> @ingroup parallel
subroutine allreduceen(epot)
   use domdec
   use energi
   use inform
   use iounit
   use inter
   use mpi
   implicit none
   integer ierr
   real*8 epot
!
   if (deb_Path) write(iout,*), 'allreduceen '
!
!
   call MPI_ALLREDUCE(MPI_IN_PLACE,eba,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,ea,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,eb,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,ec,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,em,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,ep,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,ev,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,er,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,edsp,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,ect,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,eub,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,eaa,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,eopb,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,eopd,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,eid,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,eit,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,et,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,ept,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,ebt,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,eat,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,ett,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,esum,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,epot,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,eg,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,ex,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,einter,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   return
end
!
!> @brief Gets the indexes of the atoms of the neighboring processes and
!> builds the local numbering of the atoms held.
!>
!> Exchanges domlen and the halo block lengths (hlen, from the lists of
!> halo_send_lists) with the pbig processes and domlen with the precdir
!> processes, resets loc and repart of the atoms held before, and fills
!> bufbeg, nbloc, nblocrecdir, glob, loc and repart for the halo atoms and
!> the atoms of the coupled direct-reciprocal processes; also sets nheld,
!> globheld and invalidates the bonded halo (bhalo_ok). Collective over
!> the coupled processes.
!> @param[in] init first call: the local atoms (glob, loc) are built from
!>                 repart of all the atoms
!> @ingroup parallel
subroutine orderbuffer(init)
   use sizes
   use atoms
   use cutoff
   use domdec
   use inform
   use iounit
   use mpi
   implicit none
   integer, allocatable :: counttemp(:),ind1temp(:)
   integer count
   integer i,k,iproc,iproc1,tag,ierr

   integer, allocatable :: reqsend(:),reqrec(:),gbuf(:)
   integer status(MPI_STATUS_SIZE)
   logical init
!
   if (deb_Path) write(iout,*), 'orderbuffer '
!
!
   allocate (counttemp(nproc))
   allocate (ind1temp(n))
   allocate (reqsend(nproc))
   allocate (reqrec(nproc))
!
!      ind1temp = 0
   counttemp = 0
!
!     get the domlen values of the coupled real space processes
!
   do iproc = 1, nbig_recep
      tag = 1
      call MPI_IRECV(domlen(pbig_recep(iproc)+1),1,MPI_INT,&
      &pbig_recep(iproc),tag,COMM_TINKER,reqrec(iproc),ierr)
   end do
   do iproc = 1, nbig_send
      tag = 1
      call MPI_ISEND(domlen(rank+1),1,MPI_INT,pbig_send(iproc),tag,&
      &COMM_TINKER,reqsend(iproc),ierr)
   end do
   do iproc = 1, nbig_recep
      call MPI_WAIT(reqrec(iproc),status,ierr)
   end do
   do iproc = 1, nbig_send
      call MPI_WAIT(reqsend(iproc),status,ierr)
   end do
!
!     the atoms sent to each pbig_send process (all of them without
!     halo_trim), and the lengths of the blocks received
!
   call halo_send_lists
   hlen = 0
   do iproc = 1, nbig_recep
      tag = 1
      call MPI_IRECV(hlen(pbig_recep(iproc)+1),1,MPI_INT,&
      &pbig_recep(iproc),tag,COMM_TINKER,reqrec(iproc),ierr)
   end do
   do iproc = 1, nbig_send
      tag = 1
      call MPI_ISEND(hscnt(pbig_send(iproc)+1),1,MPI_INT,pbig_send(iproc),&
      &tag,COMM_TINKER,reqsend(iproc),ierr)
   end do
   do iproc = 1, nbig_recep
      call MPI_WAIT(reqrec(iproc),status,ierr)
   end do
   do iproc = 1, nbig_send
      call MPI_WAIT(reqsend(iproc),status,ierr)
   end do
!
!     get the domlen values of the coupled real space processes (dir-recip neighbors but not present in the previous list)
!
   do iproc = 1, nrecdir_recep2
      if (precdir_recep2(iproc).ne.rank) then
         tag = 1
         call MPI_IRECV(domlen(precdir_recep2(iproc)+1),1,MPI_INT,&
         &precdir_recep2(iproc),tag,COMM_TINKER,reqrec(iproc),ierr)
      end if
   end do
   do iproc = 1, nrecdir_send2
      if (precdir_send2(iproc).ne.rank) then
         tag = 1
         call MPI_ISEND(domlen(rank+1),1,MPI_INT,precdir_send2(iproc),&
         &tag,COMM_TINKER,reqsend(iproc),ierr)
      end if
   end do
   do iproc = 1, nrecdir_recep2
      if (precdir_recep2(iproc).ne.rank) then
         call MPI_WAIT(reqrec(iproc),status,ierr)
      end if
   end do
   do iproc = 1, nrecdir_send2
      if (precdir_send2(iproc).ne.rank) then
         call MPI_WAIT(reqsend(iproc),status,ierr)
      end if
   end do
!
!     forget the local indexes and domains of the atoms held so far: an
!     atom that leaves the halo must not keep the index of a slot that
!     another atom now uses (the kernels skip the sites with loc 0), nor
!     appear to belong to this process (repart)
!
   if (.not.allocated(globheld)) allocate (globheld(n))
   do i = 1, nheld
      loc(globheld(i)) = 0
      repart(globheld(i)) = -1
   end do
   if (.not.init) then
      do i = 1, nloc
         loc(glob(i)) = i
         repart(glob(i)) = rank
      end do
   end if
!
   if (init) then
      do i = 1, n
!
!       check if atom is in the domain or in one of the neighboring domains
!
         counttemp(repart(i)+1) = counttemp(repart(i)+1) + 1
         ind1temp(i) = counttemp(repart(i)+1)
         if (repart(i).eq.rank) then
            glob(ind1temp(i)) = i
            loc(i) = ind1temp(i)
         end if
      end do
   end if
!
   bufbeg(rank+1) = 1
   count = domlen(rank+1)
   do iproc = 1, nbig_recep
      if (hlen(pbig_recep(iproc)+1).ne.0) then
         bufbeg(pbig_recep(iproc)+1) = count + 1
      else
         bufbeg(pbig_recep(iproc)+1) = 1
      end if
      count = count + hlen(pbig_recep(iproc)+1)
   end do
   nbloc = count
   nblocrecdir = count
   call halo_stat
   do iproc = 1, nrecdir_recep1
      if (precdir_recep1(iproc).eq.rank) goto 10
      do iproc1 = 1, nbig_recep
         if (pbig_recep(iproc1).eq.precdir_recep1(iproc)) goto 10
      end do
      if (domlen(precdir_recep1(iproc)+1).ne.0) then
         bufbeg(precdir_recep1(iproc)+1) = count + 1
      else
         bufbeg(precdir_recep1(iproc)+1) = 1
      end if
      count = count + domlen(precdir_recep1(iproc)+1)
10    continue
   end do
   nblocrecdir = count
!
!     send and receive the indexes of the atoms of the blocks
!
   allocate (gbuf(max(1,nhsidx)))
   do k = 1, nhsidx
      gbuf(k) = glob(hsidx(k))
   end do
   do iproc = 1, nbig_recep
      tag = 1
      call MPI_IRECV(glob(bufbeg(pbig_recep(iproc)+1)),&
      &hlen(pbig_recep(iproc)+1),MPI_INT,pbig_recep(iproc),tag,&
      &COMM_TINKER,reqrec(iproc),ierr)
   end do
   do iproc = 1, nbig_send
      tag = 1
      call MPI_ISEND(gbuf(hsbeg(pbig_send(iproc)+1)),&
      &hscnt(pbig_send(iproc)+1),MPI_INT,pbig_send(iproc),&
      &tag,COMM_TINKER,reqsend(iproc),ierr)
   end do
   do iproc = 1, nbig_recep
      call MPI_WAIT(reqrec(iproc),status,ierr)
   end do
   do iproc = 1, nbig_send
      call MPI_WAIT(reqsend(iproc),status,ierr)
   end do
   deallocate (gbuf)
!
   do iproc = 1, nbig_recep
      do i = 1, hlen(pbig_recep(iproc)+1)
         loc(glob(bufbeg(pbig_recep(iproc)+1)+i-1)) =&
         &bufbeg(pbig_recep(iproc)+1)+i-1
         repart(glob(bufbeg(pbig_recep(iproc)+1)+i-1)) =&
         &pbig_recep(iproc)
      end do
   end do
!
!     also get the indexes of recdir neighboring processes
!
   do iproc = 1, nrecdir_recep2
      if (precdir_recep2(iproc).ne.rank) then
         tag = 1
         call MPI_IRECV(glob(bufbeg(precdir_recep2(iproc)+1)),&
         &domlen(precdir_recep2(iproc)+1),MPI_INT,&
         &precdir_recep2(iproc),tag,COMM_TINKER,reqrec(iproc),ierr)
      end if
   end do
   do iproc = 1, nrecdir_send2
      if (precdir_send2(iproc).ne.rank) then
         tag = 1
         call MPI_ISEND(glob,domlen(rank+1),MPI_INT,&
         &precdir_send2(iproc),tag,COMM_TINKER,reqsend(iproc),ierr)
      end if
   end do
   do iproc = 1, nrecdir_recep2
      if (precdir_recep2(iproc).ne.rank) then
         call MPI_WAIT(reqrec(iproc),status,ierr)
      end if
   end do
   do iproc = 1, nrecdir_send2
      if (precdir_send2(iproc).ne.rank) then
         call MPI_WAIT(reqsend(iproc),status,ierr)
      end if
   end do
!
   do iproc = 1, nrecdir_recep2
      if (precdir_recep2(iproc).ne.rank) then
         do i = 1, domlen(precdir_recep2(iproc)+1)
            loc(glob(bufbeg(precdir_recep2(iproc)+1)+i-1)) =&
            &bufbeg(precdir_recep2(iproc)+1)+i-1
            repart(glob(bufbeg(precdir_recep2(iproc)+1)+i-1)) =&
            &precdir_recep2(iproc)
         end do
      end if
   end do
!
   nheld = nblocrecdir
   globheld(1:nheld) = glob(1:nheld)
   bhalo_ok = .false.
!
   deallocate (reqsend)
   deallocate (reqrec)
   deallocate (ind1temp)
   deallocate (counttemp)
   return
end
!
!> @brief Gets the indexes of the atoms of the reciprocal space
!> neighboring processes and builds the reciprocal local numbering.
!>
!> Fills domlenrec, nlocrec, nlocrec2, bufbegrec, globrec, locrec and
!> repartrec, and reallocates the B-spline arrays thetai1, thetai2 and
!> thetai3 for the nlocrec reciprocal atoms. Collective over the
!> reciprocal processes (comm_rec with use_pmecore).
!> @ingroup parallel
subroutine orderbufferrec
   use atoms
   use domdec
   use inform
   use iounit
   use potent
   use mpi
   use pme
   implicit none
   integer, allocatable :: counttemp(:),ind1temp(:)
   integer count,rankloc,nprocloc,commloc
   integer i,iproc
   integer iloc,iglob,ierr,tag,status(MPI_STATUS_SIZE)
   integer, allocatable :: reqsend(:),reqrec(:)
!
   if (deb_Path) write(iout,*), 'orderbufferrec '
!
!
   allocate (counttemp(nproc))
   allocate (ind1temp(n))
   allocate (reqsend(nproc))
   allocate (reqrec(nproc))
!
   if (use_pmecore) then
      nprocloc = nrec
      rankloc = rank_bis
      commloc = comm_rec
   else
      nprocloc = nproc
      rankloc = rank
      commloc = COMM_TINKER
   end if
!
!     forget the reciprocal indexes of the atoms held so far (see
!     orderbuffer)
!
   do i = 1, nlocrec2
      locrec(globrec(i)) = 0
   end do
!
!      ind1temp = 0
   counttemp = 0
   domlenrec = 0
!
   if ((.not.(use_pmecore)).or.((use_pmecore).and.(rank.gt.ndir-1)))&
   &then
      do iproc = 1, nrecdir_recep1
         do i = 1, domlen(precdir_recep1(iproc)+1)
            iloc = bufbeg(precdir_recep1(iproc)+1)+i-1
            iglob = glob(iloc)
!
!       check if atom is in the domain or in one of the neighboring domains
!
            counttemp(repartrec(iglob)+1) =&
            &counttemp(repartrec(iglob)+1) + 1
            ind1temp(iglob) = counttemp(repartrec(iglob)+1)
            domlenrec(repartrec(iglob)+1)=&
            &domlenrec(repartrec(iglob)+1) + 1
            if (repartrec(iglob).eq.rankloc) then
               globrec(ind1temp(iglob)) = iglob
               locrec(iglob) = ind1temp(iglob)
            end if
         end do
      end do
   end if
!
   if (use_pmecore) then
      nlocrec = domlenrec(rank_bis+1)
   else
      nlocrec = domlenrec(rank+1)
   end if
!
!     get the domlen values of the coupled reciprocal space processes
!
   do iproc = 1, nrec_recep
      tag = 1
      call MPI_IRECV(domlenrec(prec_recep(iproc)+1),1,MPI_INT,&
      &prec_recep(iproc),tag,commloc,reqrec(iproc),ierr)
   end do
   do iproc = 1, nrec_send
      tag = 1
      call MPI_ISEND(nlocrec,1,MPI_INT,prec_send(iproc),tag,&
      &commloc,reqsend(iproc),ierr)
   end do
   do iproc = 1, nrec_recep
      call MPI_WAIT(reqrec(iproc),status,ierr)
   end do
   do iproc = 1, nrec_send
      call MPI_WAIT(reqsend(iproc),status,ierr)
   end do
!
   bufbegrec(rankloc+1) = 1
   count = nlocrec

   nlocrec2 = count
   count = nlocrec2

   do iproc = 1, nrec_recep
      if (domlenrec(prec_recep(iproc)+1).ne.0) then
         bufbegrec(prec_recep(iproc)+1) = count + 1
      else
         bufbegrec(prec_recep(iproc)+1) = 1
      end if
      count = count + domlenrec(prec_recep(iproc)+1)
10    continue
   end do
   nlocrec2 = count
!
!     send and receive the indexes of the neighboring reciprocal processes
!

   do iproc = 1, nrec_recep
      tag = 1
      call MPI_IRECV(globrec(bufbegrec(prec_recep(iproc)+1)),&
      &domlenrec(prec_recep(iproc)+1),MPI_INT,prec_recep(iproc),tag,&
      &commloc,reqrec(iproc),ierr)
   end do
   do iproc = 1, nrec_send
      tag = 1
      call MPI_ISEND(globrec,domlenrec(rankloc+1),MPI_INT,&
      &prec_send(iproc),&
      &tag,commloc,reqsend(iproc),ierr)
   end do
   do iproc = 1, nrec_recep
      call MPI_WAIT(reqrec(iproc),status,ierr)
   end do
   do iproc = 1, nrec_send
      call MPI_WAIT(reqsend(iproc),status,ierr)
   end do
!
   do iproc = 1, nrec_recep
      do i = 1, domlenrec(prec_recep(iproc)+1)
         locrec(globrec(bufbegrec(prec_recep(iproc)+1)+i-1)) =&
         &bufbegrec(prec_recep(iproc)+1)+i-1
         repartrec(globrec(bufbegrec(prec_recep(iproc)+1)+i-1)) =&
         &prec_recep(iproc)
      end do
   end do

   deallocate (ind1temp)
   deallocate (counttemp)
   deallocate (reqsend)
   deallocate (reqrec)
!
!     also allocate spline arrays
!
   if (allocated(thetai1))  deallocate (thetai1)
   if (allocated(thetai2))  deallocate (thetai2)
   if (allocated(thetai3))  deallocate (thetai3)
   allocate (thetai1(4,bsorder,nlocrec))
   allocate (thetai2(4,bsorder,nlocrec))
   allocate (thetai3(4,bsorder,nlocrec))

   return
end
!
!> @brief Sends the dipoles of the local sites to the neighboring
!> processes that use them (the sites of pol_halo_setup).
!>
!> Received dipoles overwrite those of the halo sites of mu.
!> @param[in] nrhs number of right hand sides
!> @param[in,out] mu induced dipoles (3, nrhs, sites)
!> @ingroup parallel
subroutine commdirdir(nrhs,mu)
   use domdec
   use inform
   use iounit
   use mpole
   use tmatcache
   use mpi
   implicit none
   integer nrhs,i,k,nk,tag,ierr
   integer, allocatable :: reqrec(:),reqsend(:)
   real*8 mu(3,nrhs,*)
   real*8, allocatable :: bufr(:,:,:),bufs(:,:,:)
!
   if (deb_Path) write(iout,*), 'commdirdir '
!
   call pol_halo_setup
   allocate (reqrec(max(1,n_recep1)),reqsend(max(1,n_send1)))
   allocate (bufr(3,nrhs,max(1,tmc_rcvbeg(n_recep1+1)-1)))
   allocate (bufs(3,nrhs,max(1,tmc_sndbeg(n_send1+1)-1)))
   reqrec = MPI_REQUEST_NULL
   reqsend = MPI_REQUEST_NULL
!
!     MPI : begin reception
!
   do i = 1, n_recep1
      k = tmc_rcvbeg(i)
      nk = tmc_rcvbeg(i+1) - k
      if (nk.eq.0) cycle
      tag = 1
      call MPI_IRECV(bufr(1,1,k),3*nrhs*nk,MPI_REAL8,p_recep1(i),tag,&
      &COMM_TINKER,reqrec(i),ierr)
   end do
!
!     MPI : begin sending
!
   do i = 1, n_send1
      k = tmc_sndbeg(i)
      nk = tmc_sndbeg(i+1) - k
      if (nk.eq.0) cycle
      do k = tmc_sndbeg(i), tmc_sndbeg(i+1)-1
         bufs(:,:,k) = mu(:,:,tmc_snd(k))
      end do
      k = tmc_sndbeg(i)
      tag = 1
      call MPI_ISEND(bufs(1,1,k),3*nrhs*nk,MPI_REAL8,p_send1(i),tag,&
      &COMM_TINKER,reqsend(i),ierr)
   end do
!
   call MPI_WAITALL(n_recep1,reqrec,MPI_STATUSES_IGNORE,ierr)
   do k = 1, tmc_rcvbeg(n_recep1+1)-1
      mu(:,:,tmc_rcv(k)) = bufr(:,:,k)
   end do
   call MPI_WAITALL(n_send1,reqsend,MPI_STATUSES_IGNORE,ierr)
   deallocate (reqrec,reqsend,bufr,bufs)
   return
end
!
!> @brief Communicates the dipoles of the halo sites with the short range
!> neighboring processes, in three non-blocking stages.
!>
!> rule 0 starts the receptions into the blocks of mu (bufbegpole,
!> domlenpole) from the p_recepshort1 processes; rule 1 sends to each
!> p_sendshort1 process the dipoles of its list (halo_pole_lists);
!> rule 2 waits for the communications. Any other rule is fatal.
!> @param[in] nrhs number of right hand sides
!> @param[in] rule 0, 1 or 2: start receptions, start sendings, wait
!> @param[in,out] mu induced dipoles (3, nrhs, npolebloc)
!> @param[in,out] reqrec MPI requests of the receptions
!> @param[in,out] reqsend MPI requests of the sendings
!> @ingroup parallel
subroutine commdirdirshort(nrhs,rule,mu,reqrec,reqsend)
   use domdec
   use inform
   use iounit
   use mpole
   use mpi
   implicit none
   integer q,k
   real*8, allocatable, save :: ddsbuf(:,:,:)
   integer nrhs,rule,ierr,status(MPI_STATUS_SIZE),tag,i
   integer :: reqrec(nproc),reqsend(nproc)
   real*8 mu(3,nrhs,npolebloc)
1000 format(' illegal rule in commdirdir.')
!
   if (deb_Path) write(iout,*), 'commdirdirshort '
!
!
   if (rule.eq.0) then
!
!     MPI : begin reception
!
      do i = 1, n_recepshort1
         tag = 1
         if (domlenpole(p_recepshort1(i)+1).eq.0) cycle
         call MPI_IRECV(mu(1,1,bufbegpole(p_recepshort1(i)+1)),&
         &3*nrhs*domlenpole(p_recepshort1(i)+1),MPI_REAL8,p_recepshort1(i),&
         &tag,COMM_TINKER,reqrec(i),ierr)
      end do
   else if (rule.eq.1) then
!
!     MPI : begin sending
!
      call halo_pole_lists
      if (allocated(ddsbuf)) deallocate (ddsbuf)
      allocate (ddsbuf(3,nrhs,max(1,nhpidx)))
      do i = 1, n_sendshort1
         q = p_sendshort1(i)
         call halo_check(q)
         do k = hpbeg(q+1), hpbeg(q+1)+hpcnt(q+1)-1
            ddsbuf(:,:,k) = mu(:,:,hpidx(k))
         end do
         if (hpcnt(q+1).eq.0) cycle
         tag = 1
         call MPI_ISEND(ddsbuf(1,1,hpbeg(q+1)),3*nrhs*hpcnt(q+1),&
         &MPI_REAL8,q,tag,COMM_TINKER,&
         &reqsend(i),ierr)
      end do
   else if (rule.eq.2) then
      do i = 1, n_recepshort1
         if (domlenpole(p_recepshort1(i)+1).eq.0) cycle
         call MPI_WAIT(reqrec(i),status,ierr)
      end do
      do i = 1, n_sendshort1
         if (hpcnt(p_sendshort1(i)+1).eq.0) cycle
         call MPI_WAIT(reqsend(i),status,ierr)
      end do
      if (allocated(ddsbuf)) deallocate (ddsbuf)
   else
      if (rank.eq.0) write(iout,1000)
      call fatal
   end if
   return
end
!
!> @brief Sends the reciprocal space fields from the reciprocal space
!> processes to the direct space processes owning the sites, in three
!> non-blocking stages.
!>
!> rule 0 starts the receptions from the precdir_send1 processes; rule 1
!> packs efrec and sends it to the precdir_recep1 processes; rule 2 waits
!> and copies the received values into ef. Any other rule is fatal.
!> @param[in] rule 0, 1 or 2: start receptions, start sendings, wait
!> @param[in] efrec reciprocal space values (10 per site) on the
!>                  reciprocal sites
!> @param[in,out] ef values (10 per site) on the local sites, overwritten
!>                   for the received sites
!> @param[in,out] buffermpi1 reception buffer
!> @param[in,out] buffermpi2 sending buffer
!> @param[in,out] reqrecdirrec MPI requests of the receptions
!> @param[in,out] reqrecdirsend MPI requests of the sendings
!> @ingroup parallel
subroutine commrecdirfields(rule,efrec,ef,buffermpi1,buffermpi2,&
&reqrecdirrec,reqrecdirsend)
   use domdec
   use inform
   use iounit
   use mpole
   use mpi
   implicit none
   integer rule,ierr,status(MPI_STATUS_SIZE),tag,i,j,proc
   integer :: reqrecdirrec(nproc),reqrecdirsend(nproc)
   real*8 efrec(10,max(1,npolerecloc))
   real*8 ef(10,max(1,npoleloc))
   real*8 buffermpi1(10,max(npoleloc,1))
   real*8 buffermpi2(10,max(1,npolerecloc))
1000 format(' illegal rule in commrecdirfields.')
!
   if (deb_Path) write(iout,*), 'commrecdirfields '
!
!
   if (rule.eq.0) then
!
!     Begin the reception of the reciprocal fields
!
      do i = 1, nrecdir_send1
         proc = precdir_send1(i)
         if (proc.ne.rank) then
            tag = 1
            call MPI_IRECV(buffermpi1(1,bufbeg1(proc+1)),&
            &10*buflen1(proc+1),&
            &MPI_REAL8,proc,tag,COMM_TINKER,reqrecdirrec(i),ierr)
         end if
      end do
   else if (rule.eq.1) then
      do i = 1, nrecdir_recep1
         proc = precdir_recep1(i)
         if (proc.ne.rank) then
            do j = 0, buflen2(proc+1)-1
               call amove(10,efrec(1,polerecloc(&
               &buf2(bufbeg2(proc+1)+j))),buffermpi2(1,bufbeg2(proc+1)+j))
            end do
         end if
      end do
      do i = 1, nrecdir_recep1
         proc = precdir_recep1(i)
         if (proc.ne.rank) then
            tag = 1
            call MPI_ISEND(buffermpi2(1,bufbeg2(proc+1)),&
            &10*buflen2(proc+1),MPI_REAL8,proc,tag,COMM_TINKER,&
            &reqrecdirsend(i),ierr)
         end if
      end do
   else if (rule.eq.2) then
      do i = 1, nrecdir_recep1
         proc = precdir_recep1(i)
         if (proc.ne.rank) then
            call MPI_WAIT(reqrecdirsend(i),status,ierr)
         end if
      end do
      do i = 1, nrecdir_send1
         proc = precdir_send1(i)
         if (proc.ne.rank) then
            call MPI_WAIT(reqrecdirrec(i),status,ierr)
            do j = 0, buflen1(proc+1)-1
               call amove(10,buffermpi1(1,bufbeg1(proc+1)+j),&
               &ef(1,poleloc(buf1(bufbeg1(proc+1)+j))))
            end do
         end if
      end do
   else
      if (rank.eq.0) write(iout,1000)
      call fatal
   end if
   return
end
!
!> @brief Sends the reciprocal space fields of the dipoles from the
!> reciprocal space processes to the direct space processes owning the
!> sites, in the polarization solver, in three non-blocking stages.
!>
!> rule 0 starts the receptions from the precdir_send1 processes; rule 1
!> packs dipfieldbis and sends it to the precdir_recep1 processes; rule
!> 2 waits and copies the received values into dipfield. Any other rule
!> is fatal (with a message naming commrecdirdip).
!> @param[in] nrhs number of right hand sides
!> @param[in] rule 0, 1 or 2: start receptions, start sendings, wait
!> @param[in] dipfieldbis fields (3, nrhs) on the reciprocal sites
!> @param[in,out] dipfield fields (3, nrhs) on the local sites,
!>                         overwritten for the received sites
!> @param[in,out] buffermpi1 reception buffer
!> @param[in,out] buffermpi2 sending buffer
!> @param[in,out] reqrecdirrec MPI requests of the receptions
!> @param[in,out] reqrecdirsend MPI requests of the sendings
!> @ingroup parallel
subroutine commrecdirsolv(nrhs,rule,dipfieldbis,dipfield,&
&buffermpi1,buffermpi2,reqrecdirrec,reqrecdirsend)
   use domdec
   use inform
   use iounit
   use mpole
   use mpi
   implicit none
   integer nrhs,rule,ierr,status(MPI_STATUS_SIZE),tag,i,j,proc
   integer :: reqrecdirrec(nproc),reqrecdirsend(nproc)
   real*8 dipfield(3,nrhs,max(1,npoleloc))
   real*8 dipfieldbis(3,nrhs,max(1,npolerecloc))
   real*8 buffermpi1(3,nrhs,max(npoleloc,1))
   real*8 buffermpi2(3,nrhs,max(1,npolerecloc))
1000 format(' illegal rule in commrecdirdip.')
!
   if (deb_Path) write(iout,*), 'commrecdirsolv '
!
!
   if (rule.eq.0) then
      do i = 1, nrecdir_send1
         proc = precdir_send1(i)
         if (proc.ne.rank) then
            tag = 1
            call MPI_IRECV(buffermpi1(1,1,bufbeg1(proc+1)),&
            &3*nrhs*buflen1(proc+1),&
            &MPI_REAL8,proc,tag,COMM_TINKER,reqrecdirrec(i),ierr)
         end if
      end do
   else if (rule.eq.1) then
      do i = 1, nrecdir_recep1
         proc = precdir_recep1(i)
         if (proc.ne.rank) then
            do j = 0, buflen2(proc+1)-1
               call amove(3*nrhs,dipfieldbis(1,1,polerecloc(&
               &buf2(bufbeg2(proc+1)+j))),&
               &buffermpi2(1,1,bufbeg2(proc+1)+j))
            end do
         end if
      end do
!
      do i = 1, nrecdir_recep1
         proc = precdir_recep1(i)
         if (proc.ne.rank) then
            tag = 1
            call MPI_ISEND(buffermpi2(1,1,bufbeg2(proc+1)),&
            &3*nrhs*buflen2(proc+1),&
            &MPI_REAL8,proc,tag,COMM_TINKER,reqrecdirsend(i),ierr)
         end if
      end do
   else if (rule.eq.2) then
      do i = 1, nrecdir_recep1
         proc = precdir_recep1(i)
         if (proc.ne.rank) then
            call MPI_WAIT(reqrecdirsend(i),status,ierr)
         end if
      end do
      do i = 1, nrecdir_send1
         proc = precdir_send1(i)
         if (proc.ne.rank) then
            call MPI_WAIT(reqrecdirrec(i),status,ierr)
            do j = 0, buflen1(proc+1)-1
               call amove(3*nrhs,buffermpi1(1,1,bufbeg1(proc+1)+j),&
               &dipfield(1,1,poleloc(buf1(bufbeg1(proc+1)+j))))
            end do
         end if
      end do
   else
      if (rank.eq.0) write(iout,1000)
      call fatal
   end if
   return
end
!
!> @brief Sends the dipoles of the local sites to the reciprocal space
!> processes that need them for PME, in three non-blocking stages.
!>
!> rule 0 starts the receptions from the precdir_recep1 processes; rule
!> 1 packs dip and sends it to the precdir_send1 processes; rule 2 waits
!> and copies the received dipoles into diprec. Any other rule is fatal.
!> @param[in] nrhs number of right hand sides
!> @param[in] rule 0, 1 or 2: start receptions, start sendings, wait
!> @param[in,out] diprec dipoles (3, nrhs) on the reciprocal sites,
!>                       overwritten for the received sites
!> @param[in] dip dipoles (3, nrhs) on the local sites
!> @param[in,out] buffermpimu1 sending buffer
!> @param[in,out] buffermpimu2 reception buffer
!> @param[in,out] req2rec MPI requests of the receptions
!> @param[in,out] req2send MPI requests of the sendings
!> @ingroup parallel
subroutine commrecdirdip(nrhs,rule,diprec,dip,buffermpimu1,&
&buffermpimu2,req2rec,req2send)
   use domdec
   use inform
   use iounit
   use mpole
   use mpi
   implicit none
   integer nrhs,rule,ierr,status(MPI_STATUS_SIZE),tag,i,j,proc
   integer :: req2rec(nproc),req2send(nproc)
   real*8 dip(3,nrhs,max(1,npoleloc))
   real*8 diprec(3,nrhs,max(1,npolerecloc))
!      real*8 buffermpimu1(3,nrhs,max(npoleloc,1))
!      real*8 buffermpimu2(3,nrhs,max(1,npolerecloc))
   real*8 buffermpimu1(3,nrhs,*)
   real*8 buffermpimu2(3,nrhs,*)
1000 format(' illegal rule in commrecdirdip.')
!
   if (deb_Path) write(iout,*), 'commrecdirdip '
!
!
   if (rule.eq.0) then
      do i = 1, nrecdir_recep1
         proc = precdir_recep1(i)
         if (proc.ne.rank) then
            tag = 1
            call MPI_IRECV(buffermpimu2(1,1,bufbeg2(proc+1)),3*nrhs*&
            &buflen2(proc+1),MPI_REAL8,proc,tag,COMM_TINKER,&
            &req2rec(i),ierr)
         end if
      end do
   else if (rule.eq.1) then
      do i = 1, nrecdir_send1
         proc = precdir_send1(i)
         if (proc.ne.rank) then
            do j = 0, buflen1(proc+1)-1
               call amove(3*nrhs,dip(1,1,poleloc(&
               &buf1(bufbeg1(proc+1)+j))),&
               &buffermpimu1(1,1,bufbeg1(proc+1)+j))
            end do
         end if
      end do
      do i = 1, nrecdir_send1
         proc = precdir_send1(i)
         if (proc.ne.rank) then
            tag = 1
            call MPI_ISEND(buffermpimu1(1,1,bufbeg1(proc+1)),3*nrhs*&
            &buflen1(proc+1),MPI_REAL8,proc,tag,COMM_TINKER,&
            &req2send(i),ierr)
         end if
      end do
   else if (rule.eq.2) then
      do i = 1, nrecdir_send1
         proc = precdir_send1(i)
         if (proc.ne.rank) then
            call MPI_WAIT(req2send(i),status,ierr)
         end if
      end do
      do i = 1, nrecdir_recep1
         proc = precdir_recep1(i)
         if (proc.ne.rank) then
            call MPI_WAIT(req2rec(i),status,ierr)
            do j = 0, buflen2(proc+1)-1
               call amove(3*nrhs,buffermpimu2(1,1,bufbeg2(proc+1)+j),&
               &diprec(1,1,polerecloc(buf2(bufbeg2(proc+1)+j))))
            end do
         end if
      end do
   else
      if (rank.eq.0) write(iout,1000)
      call fatal
   end if
   return
end
!
!> @brief Sums on their owners the direct fields computed on halo sites
!> (Newton's third law), the reverse of commdirdir.
!>
!> The neighbors send the fields of the local sites they use (the sites
!> this process sends them in commdirdir), which are added to ef.
!> @param[in] nrhs number of right hand sides
!> @param[in,out] ef electric fields (3, nrhs, sites)
!> @ingroup parallel
subroutine commfield(nrhs,ef)
   use domdec
   use inform
   use iounit
   use mpole
   use potent
   use tmatcache
   use mpi
   implicit none
   integer nrhs,i,k,nk,tag,ierr,commloc
   integer, allocatable :: reqrec(:),reqsend(:)
   real*8 ef(3,nrhs,*)
   real*8, allocatable :: bufr(:,:,:),bufs(:,:,:)
!
   if (deb_Path) write(iout,*), 'commfield '
!
   if (use_pmecore) then
      commloc = comm_dir
   else
      commloc = COMM_TINKER
   end if
!
!     the neighbours send the fields of the local sites they use, the
!     sites this process sends them in commdirdir
!
   call pol_halo_setup
   allocate (reqrec(max(1,n_send1)),reqsend(max(1,n_recep1)))
   allocate (bufr(3,nrhs,max(1,tmc_sndbeg(n_send1+1)-1)))
   allocate (bufs(3,nrhs,max(1,tmc_rcvbeg(n_recep1+1)-1)))
   reqrec = MPI_REQUEST_NULL
   reqsend = MPI_REQUEST_NULL
!
   do i = 1, n_send1
      k = tmc_sndbeg(i)
      nk = tmc_sndbeg(i+1) - k
      if (nk.eq.0) cycle
      tag = 1
      call MPI_IRECV(bufr(1,1,k),3*nrhs*nk,MPI_REAL8,p_send1(i),tag,&
      &commloc,reqrec(i),ierr)
   end do
!
   do i = 1, n_recep1
      k = tmc_rcvbeg(i)
      nk = tmc_rcvbeg(i+1) - k
      if (nk.eq.0) cycle
      do k = tmc_rcvbeg(i), tmc_rcvbeg(i+1)-1
         bufs(:,:,k) = ef(:,:,tmc_rcv(k))
      end do
      k = tmc_rcvbeg(i)
      tag = 1
      call MPI_ISEND(bufs(1,1,k),3*nrhs*nk,MPI_REAL8,p_recep1(i),tag,&
      &commloc,reqsend(i),ierr)
   end do
!
   call MPI_WAITALL(n_send1,reqrec,MPI_STATUSES_IGNORE,ierr)
   do k = 1, tmc_sndbeg(n_send1+1)-1
      ef(:,:,tmc_snd(k)) = ef(:,:,tmc_snd(k)) + bufr(:,:,k)
   end do
   call MPI_WAITALL(n_recep1,reqsend,MPI_STATUSES_IGNORE,ierr)
   deallocate (reqrec,reqsend,bufr,bufs)
   return
end
!
!> @brief Sums on their owners the short range direct fields computed on
!> halo sites (Newton's third law).
!>
!> The blocks of ef of the p_recepshort1 processes are sent to them, and
!> what the p_sendshort1 processes send back is added to the sites of
!> their lists (halo_pole_lists).
!> @param[in] nrhs number of right hand sides
!> @param[in,out] ef electric fields (3, nrhs, sites)
!> @ingroup parallel
subroutine commfieldshort(nrhs,ef)
   use atoms
   use domdec
   use inform
   use iounit
   use mpole
   use potent
   use mpi
   implicit none
   integer q,m
   integer nrhs,i,j,k,tag,status(MPI_STATUS_SIZE)
   integer ierr,commloc
   integer, allocatable :: reqrec(:), reqsend(:)
   real*8 ef(3,nrhs,*)
   real*8, allocatable :: buffer(:,:,:,:)
!
   if (deb_Path) write(iout,*), 'commfieldshort '
!
!
   if (use_pmecore) then
      commloc = comm_dir
   else
      commloc = COMM_TINKER
   end if
!
   call halo_pole_lists
   allocate (buffer(3,nrhs,max(nhpidx,1),1))
   allocate (reqrec(nproc))
   allocate (reqsend(nproc))
   reqrec = MPI_REQUEST_NULL
   reqsend = MPI_REQUEST_NULL
!
   do i = 1, n_sendshort1
      q = p_sendshort1(i)
      call halo_check(q)
      if (hpcnt(q+1).eq.0) cycle
      tag = 1
      call MPI_IRECV(buffer(1,1,hpbeg(q+1),1),3*nrhs*hpcnt(q+1),MPI_REAL8,&
      &q,tag,commloc,reqrec(i),ierr)
   end do
!
   do i = 1, n_recepshort1
      if (domlenpole(p_recepshort1(i)+1).eq.0) cycle
      tag = 1
      call MPI_ISEND(ef(1,1,bufbegpole(p_recepshort1(i)+1)),&
      &3*nrhs*domlenpole(p_recepshort1(i)+1),MPI_REAL8,&
      &p_recepshort1(i),tag,commloc,reqsend(i),ierr)
   end do
!
   call MPI_WAITALL(n_sendshort1,reqrec,MPI_STATUSES_IGNORE,ierr)
   call MPI_WAITALL(n_recepshort1,reqsend,MPI_STATUSES_IGNORE,ierr)
!
   do i = 1, n_sendshort1
      q = p_sendshort1(i)
      do m = hpbeg(q+1), hpbeg(q+1)+hpcnt(q+1)-1
         j = hpidx(m)
         do k = 1, nrhs
            ef(1,k,j) = ef(1,k,j) + buffer(1,k,m,1)
            ef(2,k,j) = ef(2,k,j) + buffer(2,k,m,1)
            ef(3,k,j) = ef(3,k,j) + buffer(3,k,m,1)
         end do
      end do
   end do
!
   deallocate (buffer)
   deallocate (reqrec)
   deallocate (reqsend)
   return
end
!
!> @brief Sums on their owners the charge flux increments computed on
!> halo atoms, then sends the totals back to the halos (pbig lists).
!> @param[in,out] pdelta charge increments, indexed by global atom
!> @ingroup parallel
subroutine commchgflx(pdelta)
   use atmlst
   use atoms
   use charge
   use domdec
   use inform
   use iounit
   use mpole
   use mpi
   use potent
   implicit none
   integer i,tag,ierr,iproc
   integer iloc,iglob,j
   integer, allocatable :: reqrec(:),reqsend(:)
   real*8, allocatable :: buffer(:,:),buffer2(:)
   real*8, allocatable :: buffers(:)
   real*8 pdelta(*)
   integer status(MPI_STATUS_SIZE)
!
   if (deb_Path) write(iout,*), 'commchgflx '
!
!
!     allocate some arrays
!
   call halo_sum_g(1,pdelta,nbig_recep,pbig_recep,nbig_send,pbig_send)
   call halo_copy_g(1,pdelta,nbig_recep,pbig_recep,nbig_send,pbig_send)
   return
end
!
!> @brief Sends the potential of the local atoms to the neighboring
!> processes that hold them in their halo (charge flux).
!>
!> rule 0 uses the pbig lists, rule 1 the pneig lists; any other rule
!> only prints an error message on rank 0.
!> @param[in,out] pot potential on the local slots, filled for the halo
!> @param[in] rule 0 or 1: pbig or pneig lists of processes
!> @ingroup parallel
subroutine commpot(pot,rule)
   use atmlst
   use atoms
   use charge
   use domdec
   use inform
   use iounit
   use mpole
   use mpi
   implicit none
   integer i,tag,ierr,iproc
   integer iloc
   integer rule
   integer, allocatable :: reqrec(:),reqsend(:)
   integer :: n_recep, n_send
   integer, allocatable :: p_send(:),p_recep(:)
   real*8, allocatable :: buffer(:)
   real*8, allocatable :: buffers(:)
   real*8 pot(*)
   integer status(MPI_STATUS_SIZE)
1000 format(' illegal rule in commpot.')
!
   if (deb_Path) write(iout,*), 'commpot '
!
!
   allocate (p_send(nproc))
   allocate (p_recep(nproc))
!
   if (rule.eq.0) then
      n_recep = nbig_recep
      n_send  = nbig_send
      p_send  = pbig_send
      p_recep = pbig_recep
   else if (rule.eq.1) then
      n_recep = nneig_recep
      n_send  = nneig_send
      p_send  = pneig_send
      p_recep = pneig_recep
   else
      if (rank.eq.0) write(iout,1000)
   end if

!
!     allocate some arrays
!
   call halo_copy_l(1,pot,n_recep,p_recep,n_send,p_send)
   deallocate (p_send)
   deallocate (p_recep)
   return
end
!
!> @brief Sums on their owners the potential computed on halo atoms
!> (charge flux).
!>
!> rule 0 uses the pbig lists, rule 1 the pneig lists; any other rule
!> only prints an error message on rank 0.
!> @param[in,out] pot potential on the local slots
!> @param[in] rule 0 or 1: pbig or pneig lists of processes
!> @ingroup parallel
subroutine commpotsum(pot,rule)
   use atmlst
   use atoms
   use charge
   use domdec
   use inform
   use iounit
   use mpole
   use mpi
   implicit none
   integer i,tag,ierr
   integer rule
   integer, allocatable :: reqrec(:),reqsend(:)
   integer :: n_recep, n_send
   integer, allocatable :: p_send(:),p_recep(:)
   real*8, allocatable :: buffer(:,:)
   real*8, allocatable :: buffers(:)
   real*8, allocatable :: potsrc(:)
   real*8 pot(*)
   integer status(MPI_STATUS_SIZE)
1000 format(' illegal rule in commpot.')
!
   if (deb_Path) write(iout,*), 'commpotsum '
!
!
   allocate (p_send(nproc))
   allocate (p_recep(nproc))
!
   if (rule.eq.0) then
      n_recep = nbig_recep
      n_send  = nbig_send
      p_send  = pbig_send
      p_recep = pbig_recep
   else if (rule.eq.1) then
      n_recep = nneig_recep
      n_send  = nneig_send
      p_send  = pneig_send
      p_recep = pneig_recep
   else
      if (rank.eq.0) write(iout,1000)
   end if

!
!     allocate some arrays
!
   allocate (potsrc(max(1,nbloc)))
   potsrc(1:nbloc) = pot(1:nbloc)
   call halo_sum_l(1,potsrc,pot,n_recep,p_recep,n_send,p_send)
   deallocate (potsrc)
   deallocate (p_send)
   deallocate (p_recep)
   return
end
!
!> @brief Adds the reciprocal space potential to the potential of the
!> local atoms, from the reciprocal space processes.
!> @param[in,out] pot potential of the local atoms
!> @param[in] potrec reciprocal space potential of the reciprocal atoms
!> @ingroup parallel
subroutine commpotrec(pot,potrec)
   use sizes
   use deriv
   use domdec
   use inform
   use iounit
   use potent
   use mpi
   implicit none
   integer i,j,tag,ierr
   integer jloc,jglob,jlocrec,rankloc
   integer, allocatable :: reqsend(:),reqrec(:)
   real*8, allocatable :: buffer(:,:)
   real*8, allocatable :: buffers(:)
   real*8 pot(*),potrec(*)
   integer status(MPI_STATUS_SIZE)
!
   if (deb_Path) write(iout,*), 'commpotrec '
!
!     rank in the group of the reciprocal space processes
!
   if (use_pmecore) then
      rankloc = rank_bis
   else
      rankloc = rank
   end if
!
!
!     allocate some arrays
!
   allocate (reqsend(nproc))
   allocate (reqrec(nproc))
   allocate (buffer(max(1,nloc),nrecdir_send1))
   buffer = 0d0
   allocate (buffers(max(1,nblocrecdir)))
   buffers = 0d0
!
!     do rec dir communications
!
!     MPI : begin reception in buffer
!
   do i = 1, nrecdir_send1
      tag = 1
      call MPI_IRECV(buffer(1,i),nloc,&
      &MPI_REAL8,precdir_send1(i),tag,COMM_TINKER,reqrec(i),ierr)
   end do
!
!     Move in array
!
   do i = 1, nrecdir_recep1
      do j = 1, domlen(precdir_recep1(i)+1)
         jloc = bufbeg(precdir_recep1(i)+1)+j-1
         jglob = glob(jloc)
         if (repartrec(jglob).eq.rankloc) then
            jlocrec = locrec(jglob)
            buffers(jloc) = potrec(jlocrec)
         end if
      end do
   end do
!
   do i = 1, nrecdir_recep1
      tag = 1
      call MPI_ISEND(buffers(bufbeg(precdir_recep1(i)+1)),&
      &domlen(precdir_recep1(i)+1),&
      &MPI_REAL8,precdir_recep1(i),tag,COMM_TINKER,reqsend(i),ierr)
   end do
!
   do i = 1, nrecdir_send1
      call MPI_WAIT(reqrec(i),status,ierr)
   end do
   do i = 1, nrecdir_recep1
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
!
!     MPI : move in global arrays
!
   do i = 1, nrecdir_send1
      do j = 1, nloc
         pot(j) = pot(j) + buffer(j,i)
      end do
   end do

   return
end
!
!> @brief Sends the pbcwrapindex of the atoms changing of domain to their
!> new process during reassign.
!>
!> Not called at the moment: reassign notes that the indexes are
!> synchronized globally in mdsave.
!> @param[in] bufbeg3 start in buf3 of the atoms sent to each process
!> @param[in] buf3 global indexes of the atoms sent
!> @param[in] buflen3 number of atoms sent to each process
!> @param[in] bufbeg4 start of the atoms received from each process
!> @param[in] buflen4 number of atoms received from each process
!> @ingroup parallel
subroutine commpbcwrapindex(bufbeg3,buf3,buflen3,bufbeg4,&
&buflen4)
   use atoms
   use domdec
   use inform
   use iounit
   use mpi
   use potent
   implicit none
   integer tag,status(MPI_STATUS_SIZE),i,j,proc
   integer nprocloc,rankloc,commloc
   integer iglob,jglob,ierr
   integer, allocatable :: reqsend(:),reqrec(:)
   integer, dimension (*) :: buflen3,bufbeg3,buflen4,bufbeg4
   integer, dimension (*) :: buf3
   integer, allocatable :: buffers(:,:),buffer(:,:)
!
   if (deb_Path) write(iout,*), 'commpbcwrapindex '
!
!
   if (use_pmecore) then
      nprocloc = ndir
      commloc  = comm_dir
      rankloc  = rank_bis
   else
      nprocloc = nproc
      commloc  = COMM_TINKER
      rankloc  = rank
   end if
!
   allocate (reqsend(nproc))
   allocate (reqrec(nproc))
!
!
!     communicate the corresponding indexes
!
   proc = pneig_send(nneig_send)
   allocate (buffers(4,bufbeg3(proc+1)+buflen3(proc+1)))
   proc = pneig_recep(nneig_recep)
   allocate (buffer(4,bufbeg4(proc+1)+buflen4(proc+1)))
!
!     Begin reception
!
   do i = 1, nneig_recep
      proc = pneig_recep(i)
      tag = 1
      call MPI_IRECV(buffer(1,bufbeg4(proc+1)),4*buflen4(proc+1),&
      &MPI_INT,proc,tag,COMM_TINKER,reqrec(i),ierr)
   end do
   do i = 1, nneig_send
      proc = pneig_send(i)
      do j = 0, buflen3(proc+1)-1
         jglob = buf3(bufbeg3(proc+1)+j)
         buffers(1,bufbeg3(proc+1)+j) = pbcwrapindex(1,jglob)
         buffers(2,bufbeg3(proc+1)+j) = pbcwrapindex(2,jglob)
         buffers(3,bufbeg3(proc+1)+j) = pbcwrapindex(3,jglob)
         buffers(4,bufbeg3(proc+1)+j) = jglob
      end do
   end do
!
!     send the pbc indexes
!
   do i = 1, nneig_send
      proc = pneig_send(i)
      tag = 1
      call MPI_ISEND(buffers(1,bufbeg3(proc+1)),4*buflen3(proc+1),&
      &MPI_INT,proc,tag,COMM_TINKER,reqsend(i),ierr)
   end do
   do i = 1, nneig_send
      proc = pneig_send(i)
      call MPI_WAIT(reqsend(i),status,ierr)
   end do
   do i = 1, nneig_recep
      proc = pneig_recep(i)
      call MPI_WAIT(reqrec(i),status,ierr)
      do j = 0, buflen4(proc+1)-1
         iglob = int(buffer(4,bufbeg4(proc+1)+j))
         pbcwrapindex(1,iglob) = buffer(1,bufbeg4(proc+1)+j)
         pbcwrapindex(2,iglob) = buffer(2,bufbeg4(proc+1)+j)
         pbcwrapindex(3,iglob) = buffer(3,bufbeg4(proc+1)+j)
      end do
   end do
   return
end
!
!> @brief Sums on their owners the forces computed on halo atoms, for
!> the force debugging.
!>
!> The blocks of derivs of the receiving processes are sent back and
!> added to the local atoms. The option is meant to select the pneig
!> (cBond), pbigshort (cSNBond) or pbig (cNBond) lists, but the code
!> always uses cNBond.
!> @param[in,out] derivs gradient (3, nbloc)
!> @param[in] opt list of processes (cBond, cSNBond or cNBond), optional
!> @ingroup parallel
subroutine comm_forces_dd(derivs,opt)
   use deriv
   use domdec
   use inform
   use iounit
   use mpi
   use potent
   implicit none
   real*8 derivs(3,*)
   integer, optional:: opt
   integer i,j,k,tag,ierr,siz,opt_
   integer nsend,nrecv,psend,precv,pbeg,dlen
   integer commloc,reqsend(nproc),reqrecv(nproc)
   integer status(MPI_STATUS_SIZE)
   parameter(tag=0)

   integer  ,pointer:: p_send(:),p_recv(:),p_beg(:),d_len(:)
   real*8, allocatable :: buffer(:,:,:)
!
   if (nproc.eq.1.or.((use_pmecore).and.(rank.gt.ndir-1))) return
!
   opt_ = cNBond
!
   commloc = COMM_TINKER
   if      (opt_.eq.cBond) then
      nsend     =  nneig_send
      nrecv     =  nneig_recep
      p_send(1:nproc) => pneig_send (:)
      p_recv(1:nproc) => pneig_recep(:)
      p_beg (1:nproc) => bufbeg(:)
      d_len (1:nproc) => domlen(:)
   else if (opt_.eq.cSNBond) then
      nsend     =  nbigshort_send
      nrecv     =  nbigshort_recep
      p_send(1:nproc) => pbigshort_send (:)
      p_recv(1:nproc) => pbigshort_recep(:)
      p_beg (1:nproc) => bufbeg(:)
      d_len (1:nproc) => domlen(:)
   else if (opt_.eq.cNBond) then
      nsend     =  nbig_send
      nrecv     =  nbig_recep
      p_send(1:nproc) => pbig_send (:)
      p_recv(1:nproc) => pbig_recep(:)
      p_beg (1:nproc) => bufbeg(:)
      d_len (1:nproc) => domlen(:)
   else
16    format(' ERROR! routine comm_forces_dd'&
      &,/,' --- Available options ',3I3&
      &,/,' ---   UNKNOWN OPTION  ',I3   )
      write(0,16) 0,1,2,opt
      call fatal
   end if
!
   if (nsend.eq.0.and.nrecv.eq.0) return
!
   if (deb_Path) write(iout,*) '   >> comm_forces_dd',opt
!
   ! Create exchange buffer
   siz = 3*max(1,nloc)*nsend
   allocate (buffer(3,max(1,nloc),nsend))
!
   !MPI : Start reception in buffer
   do i = 1, nsend
      psend = p_send(i)
      dlen  = 3*nloc
      call MPI_IRECV(buffer(1,1,i),dlen,MPI_REAL8,psend,tag&
      &,COMM_TINKER,reqrecv(i),ierr)
   end do
!
   !MPI : Start sending
   do i = 1, nrecv
      precv = p_recv(i)
      pbeg  = p_beg ( precv+1 )
      dlen  = d_len ( precv+1 )*3
      call MPI_ISEND(derivs(1,pbeg),dlen,MPI_REAL8,precv,tag&
      &,COMM_TINKER,reqsend(i),ierr)
   end do
!
   ! Wait for Exchanges to end
   do i = 1,nsend; call MPI_WAIT(reqrecv(i),status,ierr); end do;
   do i = 1,nrecv; call MPI_WAIT(reqsend(i),status,ierr); end do;
!
!     MPI : move in global arrays
!
   do j = 1, nloc; do k = 1, 3; do i = 1, nsend;
            derivs(k,j) = derivs(k,j) + buffer(k,j,i)
         end do; end do; end do
!

   if (deb_Path) write(iout,*) '   << comm_forces_dd',opt
20 continue
   deallocate (buffer)
end subroutine comm_forces_dd
!
!> @brief Sums on their owners the reciprocal space forces of one term.
!>
!> The reciprocal space processes sum the contributions of their
!> reciprocal neighbors, then send them to the direct space processes
!> owning the atoms, which add them to the gradient of the term.
!> @param[in] rule term: 1 multipoles (demrec into dem), 2 polarization
!>                 (deprec into dep), 3 charges (decrec into dec),
!>                 4 dispersion (dedsprec into dedsp)
!> @ingroup parallel
subroutine commforcesrec1(rule)
   use sizes
   use deriv
   use domdec
   use inform
   use iounit
   use potent
   use mpi
   implicit none
   integer i,j,tag,ierr,iproc,iglob,iloc
   integer jloc,jglob,jlocrec
   integer rankloc,commloc,nprocloc
   integer rule
   integer, allocatable :: reqsend(:),reqrec(:)
   real*8, allocatable :: buffer(:,:,:),buffer2(:,:,:)
   real*8, allocatable :: buffers(:,:),buffers2(:,:)
   real*8, allocatable :: temprec(:,:)
   integer status(MPI_STATUS_SIZE)
!
   if (deb_Path) write(iout,*), 'commforcesrec '
!

   if (use_pmecore) then
      nprocloc = nrec
      commloc  = comm_rec
      rankloc  = rank_bis
   else
      nprocloc = nproc
      commloc  = COMM_TINKER
      rankloc  = rank
   end if
!
!     allocate some arrays
!
   allocate (reqsend(nproc))
   allocate (reqrec(nproc))
   allocate (buffer(3,max(1,nloc),nrecdir_send1))
   allocate (buffers(3,max(1,nblocrecdir)))
   allocate (buffer2(3,nlocrec2,nrec_send))
   allocate (buffers2(3,max(1,nlocrec2)))
   allocate (temprec(3,nlocrec2))
!
!     first do rec rec communications
   if (rule.eq.1) then
!
!     MPI : begin reception in buffer
!
      do i = 1, nrec_send
         tag = 1
         call MPI_IRECV(buffer2(1,1,i),3*nlocrec,&
         &MPI_REAL8,prec_send(i),tag,commloc,reqrec(i),ierr)
      end do
!
!     MPI : move in buffer
!
      buffers2(:,(nlocrec+1):nlocrec2)=demrec(:,(nlocrec+1):nlocrec2)
!
      do i = 1, nrec_recep
         tag = 1
         call MPI_ISEND(buffers2(1,bufbegrec(prec_recep(i)+1)),&
         &3*domlenrec(prec_recep(i)+1),&
         &MPI_REAL8,prec_recep(i),tag,commloc,&
         &reqsend(i),ierr)
      end do
!
      do i = 1, nrec_send
         call MPI_WAIT(reqrec(i),status,ierr)
      end do
      do i = 1, nrec_recep
         call MPI_WAIT(reqsend(i),status,ierr)
      end do
!
!     MPI : move in global arrays
!
      temprec = demrec

      do i = 1, nrec_send
         do j = 1, nlocrec
            temprec(1,j) = temprec(1,j) + buffer2(1,j,i)
            temprec(2,j) = temprec(2,j) + buffer2(2,j,i)
            temprec(3,j) = temprec(3,j) + buffer2(3,j,i)
         end do
      end do
!
!     MPI : begin reception in buffer
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            tag = 1
            call MPI_IRECV(buffer(1,1,i),3*nloc,&
            &MPI_REAL8,precdir_send1(i),tag,COMM_TINKER,reqrec(i),ierr)
         end if
      end do
!
!       MPI : move in buffer
!
      do iproc = 1, nrecdir_recep1
         if (precdir_recep1(iproc).ne.rank) then
            do i = 1, domlen(precdir_recep1(iproc)+1)
               jloc = bufbeg(precdir_recep1(iproc)+1)+i-1
               jglob = glob(jloc)
               if (repartrec(jglob).eq.rankloc) then
                  jlocrec = locrec(jglob)
                  buffers(1,jloc) = temprec(1,jlocrec)
                  buffers(2,jloc) = temprec(2,jlocrec)
                  buffers(3,jloc) = temprec(3,jlocrec)
               else
                  buffers(1,jloc) = 0d0
                  buffers(2,jloc) = 0d0
                  buffers(3,jloc) = 0d0
               end if
            end do
         end if
      end do
!
      do i = 1, nrecdir_recep1
         if (precdir_recep1(i).ne.rank) then
            tag = 1
            call MPI_ISEND(buffers(1,bufbeg(precdir_recep1(i)+1)),&
            &3*domlen(precdir_recep1(i)+1),&
            &MPI_REAL8,precdir_recep1(i),tag,COMM_TINKER,&
            &reqsend(i),ierr)
         end if
      end do
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            call MPI_WAIT(reqrec(i),status,ierr)
         end if
      end do
      do i = 1, nrecdir_recep1
         if (precdir_recep1(i).ne.rank) then
            call MPI_WAIT(reqsend(i),status,ierr)
         end if
      end do
!
!       MPI : move in global arrays
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            do j = 1, nloc
               iglob = glob(j)
               dem(1,j) = dem(1,j) + buffer(1,j,i)
               dem(2,j) = dem(2,j) + buffer(2,j,i)
               dem(3,j) = dem(3,j) + buffer(3,j,i)
            end do
         else
            do j = 1, nlocrec
               iglob = globrec(j)
               iloc = loc(iglob)
               if (repart(iglob).eq.rank) then
                  dem(1,iloc) = dem(1,iloc)+temprec(1,j)
                  dem(2,iloc) = dem(2,iloc)+temprec(2,j)
                  dem(3,iloc) = dem(3,iloc)+temprec(3,j)
               end if
            end do
         end if
      end do
   end if
!
   if (rule.eq.2) then
!
!     first do rec rec communications
!
!     MPI : begin reception in buffer
!
      do i = 1, nrec_send
         tag = 1
         call MPI_IRECV(buffer2(1,1,i),3*nlocrec,&
         &MPI_REAL8,prec_send(i),tag,commloc,reqrec(i),ierr)
      end do
!
!     MPI : move in buffer
!
      buffers2(:,(nlocrec+1):nlocrec2)=deprec(:,(nlocrec+1):nlocrec2)
!
      do i = 1, nrec_recep
         tag = 1
         call MPI_ISEND(buffers2(1,bufbegrec(prec_recep(i)+1)),&
         &3*domlenrec(prec_recep(i)+1),&
         &MPI_REAL8,prec_recep(i),tag,commloc,&
         &reqsend(i),ierr)
      end do
!
      do i = 1, nrec_send
         call MPI_WAIT(reqrec(i),status,ierr)
      end do
      do i = 1, nrec_recep
         call MPI_WAIT(reqsend(i),status,ierr)
      end do
!
!     MPI : move in global arrays
!
      temprec = deprec

      do i = 1, nrec_send
         do j = 1, nlocrec
            temprec(1,j) = temprec(1,j) + buffer2(1,j,i)
            temprec(2,j) = temprec(2,j) + buffer2(2,j,i)
            temprec(3,j) = temprec(3,j) + buffer2(3,j,i)
         end do
      end do
!
!     MPI : begin reception in buffer
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            tag = 1
            call MPI_IRECV(buffer(1,1,i),3*nloc,&
            &MPI_REAL8,precdir_send1(i),tag,COMM_TINKER,reqrec(i),ierr)
         end if
      end do
!
!       MPI : move in buffer
!
      do iproc = 1, nrecdir_recep1
         if (precdir_recep1(iproc).ne.rank) then
            do i = 1, domlen(precdir_recep1(iproc)+1)
               jloc = bufbeg(precdir_recep1(iproc)+1)+i-1
               jglob = glob(jloc)
               if (repartrec(jglob).eq.rankloc) then
                  jlocrec = locrec(jglob)
                  buffers(1,jloc) = temprec(1,jlocrec)
                  buffers(2,jloc) = temprec(2,jlocrec)
                  buffers(3,jloc) = temprec(3,jlocrec)
               else
                  buffers(1,jloc) = 0d0
                  buffers(2,jloc) = 0d0
                  buffers(3,jloc) = 0d0
               end if
            end do
         end if
      end do
!
      do i = 1, nrecdir_recep1
         if (precdir_recep1(i).ne.rank) then
            tag = 1
            call MPI_ISEND(buffers(1,bufbeg(precdir_recep1(i)+1)),&
            &3*domlen(precdir_recep1(i)+1),&
            &MPI_REAL8,precdir_recep1(i),tag,COMM_TINKER,&
            &reqsend(i),ierr)
         end if
      end do
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            call MPI_WAIT(reqrec(i),status,ierr)
         end if
      end do
      do i = 1, nrecdir_recep1
         if (precdir_recep1(i).ne.rank) then
            call MPI_WAIT(reqsend(i),status,ierr)
         end if
      end do
!
!       MPI : move in global arrays
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            do j = 1, nloc
               iglob = glob(j)
               dep(1,j) = dep(1,j) + buffer(1,j,i)
               dep(2,j) = dep(2,j) + buffer(2,j,i)
               dep(3,j) = dep(3,j) + buffer(3,j,i)
            end do
         else
            do j = 1, nlocrec
               iglob = globrec(j)
               iloc = loc(iglob)
               if (repart(iglob).eq.rank) then
                  dep(1,iloc) = dep(1,iloc)+temprec(1,j)
                  dep(2,iloc) = dep(2,iloc)+temprec(2,j)
                  dep(3,iloc) = dep(3,iloc)+temprec(3,j)
               end if
            end do
         end if
      end do
   end if

   if (rule.eq.3) then
!
!     first do rec rec communications
!
!     MPI : begin reception in buffer
!
      do i = 1, nrec_send
         tag = 1
         call MPI_IRECV(buffer2(1,1,i),3*nlocrec,&
         &MPI_REAL8,prec_send(i),tag,commloc,reqrec(i),ierr)
      end do
!
!     MPI : move in buffer
!
      buffers2(:,(nlocrec+1):nlocrec2)=decrec(:,(nlocrec+1):nlocrec2)
!
      do i = 1, nrec_recep
         tag = 1
         call MPI_ISEND(buffers2(1,bufbegrec(prec_recep(i)+1)),&
         &3*domlenrec(prec_recep(i)+1),&
         &MPI_REAL8,prec_recep(i),tag,commloc,&
         &reqsend(i),ierr)
      end do
!
      do i = 1, nrec_send
         call MPI_WAIT(reqrec(i),status,ierr)
      end do
      do i = 1, nrec_recep
         call MPI_WAIT(reqsend(i),status,ierr)
      end do
!
!     MPI : move in global arrays
!
      temprec = decrec
      do i = 1, nrec_send
         do j = 1, nlocrec
            temprec(1,j) = temprec(1,j) + buffer2(1,j,i)
            temprec(2,j) = temprec(2,j) + buffer2(2,j,i)
            temprec(3,j) = temprec(3,j) + buffer2(3,j,i)
         end do
      end do
!
!     MPI : begin reception in buffer
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            tag = 1
            call MPI_IRECV(buffer(1,1,i),3*nloc,&
            &MPI_REAL8,precdir_send1(i),tag,COMM_TINKER,reqrec(i),ierr)
         end if
      end do
!
!       MPI : move in buffer
!
      do iproc = 1, nrecdir_recep1
         if (precdir_recep1(iproc).ne.rank) then
            do i = 1, domlen(precdir_recep1(iproc)+1)
               jloc = bufbeg(precdir_recep1(iproc)+1)+i-1
               jglob = glob(jloc)
               if (repartrec(jglob).eq.rankloc) then
                  jlocrec = locrec(jglob)
                  buffers(1,jloc) = temprec(1,jlocrec)
                  buffers(2,jloc) = temprec(2,jlocrec)
                  buffers(3,jloc) = temprec(3,jlocrec)
               else
                  buffers(1,jloc) = 0d0
                  buffers(2,jloc) = 0d0
                  buffers(3,jloc) = 0d0
               end if
            end do
         end if
      end do
!
      do i = 1, nrecdir_recep1
         if (precdir_recep1(i).ne.rank) then
            tag = 1
            call MPI_ISEND(buffers(1,bufbeg(precdir_recep1(i)+1)),&
            &3*domlen(precdir_recep1(i)+1),&
            &MPI_REAL8,precdir_recep1(i),tag,COMM_TINKER,&
            &reqsend(i),ierr)
         end if
      end do
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            call MPI_WAIT(reqrec(i),status,ierr)
         end if
      end do
      do i = 1, nrecdir_recep1
         if (precdir_recep1(i).ne.rank) then
            call MPI_WAIT(reqsend(i),status,ierr)
         end if
      end do
!
!       MPI : move in global arrays
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            do j = 1, nloc
               iglob = glob(j)
               dec(1,j) = dec(1,j) + buffer(1,j,i)
               dec(2,j) = dec(2,j) + buffer(2,j,i)
               dec(3,j) = dec(3,j) + buffer(3,j,i)
            end do
         else
            do j = 1, nlocrec
               iglob = globrec(j)
               iloc = loc(iglob)
               if (repart(iglob).eq.rank) then
                  dec(1,iloc) = dec(1,iloc)+temprec(1,j)
                  dec(2,iloc) = dec(2,iloc)+temprec(2,j)
                  dec(3,iloc) = dec(3,iloc)+temprec(3,j)
               end if
            end do
         end if
      end do
   end if

   if (rule.eq.4) then
!
!     first do rec rec communications
!
!     MPI : begin reception in buffer
!
      do i = 1, nrec_send
         tag = 1
         call MPI_IRECV(buffer2(1,1,i),3*nlocrec,&
         &MPI_REAL8,prec_send(i),tag,commloc,reqrec(i),ierr)
      end do
!
!     MPI : move in buffer
!
      buffers2(:,(nlocrec+1):nlocrec2)=dedsprec(:,(nlocrec+1):&
      &nlocrec2)
!
      do i = 1, nrec_recep
         tag = 1
         call MPI_ISEND(buffers2(1,bufbegrec(prec_recep(i)+1)),&
         &3*domlenrec(prec_recep(i)+1),&
         &MPI_REAL8,prec_recep(i),tag,commloc,&
         &reqsend(i),ierr)
      end do
!
      do i = 1, nrec_send
         call MPI_WAIT(reqrec(i),status,ierr)
      end do
      do i = 1, nrec_recep
         call MPI_WAIT(reqsend(i),status,ierr)
      end do
!
!     MPI : move in global arrays
!
      temprec = dedsprec

      do i = 1, nrec_send
         do j = 1, nlocrec
            temprec(1,j) = temprec(1,j) + buffer2(1,j,i)
            temprec(2,j) = temprec(2,j) + buffer2(2,j,i)
            temprec(3,j) = temprec(3,j) + buffer2(3,j,i)
         end do
      end do
!
!     MPI : begin reception in buffer
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            tag = 1
            call MPI_IRECV(buffer(1,1,i),3*nloc,&
            &MPI_REAL8,precdir_send1(i),tag,COMM_TINKER,reqrec(i),ierr)
         end if
      end do
!
!       MPI : move in buffer
!
      do iproc = 1, nrecdir_recep1
         if (precdir_recep1(iproc).ne.rank) then
            do i = 1, domlen(precdir_recep1(iproc)+1)
               jloc = bufbeg(precdir_recep1(iproc)+1)+i-1
               jglob = glob(jloc)
               if (repartrec(jglob).eq.rankloc) then
                  jlocrec = locrec(jglob)
                  buffers(1,jloc) = temprec(1,jlocrec)
                  buffers(2,jloc) = temprec(2,jlocrec)
                  buffers(3,jloc) = temprec(3,jlocrec)
               else
                  buffers(1,jloc) = 0d0
                  buffers(2,jloc) = 0d0
                  buffers(3,jloc) = 0d0
               end if
            end do
         end if
      end do
!
      do i = 1, nrecdir_recep1
         if (precdir_recep1(i).ne.rank) then
            tag = 1
            call MPI_ISEND(buffers(1,bufbeg(precdir_recep1(i)+1)),&
            &3*domlen(precdir_recep1(i)+1),&
            &MPI_REAL8,precdir_recep1(i),tag,COMM_TINKER,&
            &reqsend(i),ierr)
         end if
      end do
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            call MPI_WAIT(reqrec(i),status,ierr)
         end if
      end do
      do i = 1, nrecdir_recep1
         if (precdir_recep1(i).ne.rank) then
            call MPI_WAIT(reqsend(i),status,ierr)
         end if
      end do
!
!       MPI : move in global arrays
!
      do i = 1, nrecdir_send1
         if (precdir_send1(i).ne.rank) then
            do j = 1, nloc
               iglob = glob(j)
               dedsp(1,j) = dedsp(1,j) + buffer(1,j,i)
               dedsp(2,j) = dedsp(2,j) + buffer(2,j,i)
               dedsp(3,j) = dedsp(3,j) + buffer(3,j,i)
            end do
         else
            do j = 1, nlocrec
               iglob = globrec(j)
               iloc = loc(iglob)
               if (repart(iglob).eq.rank) then
                  dedsp(1,iloc) = dedsp(1,iloc)+temprec(1,j)
                  dedsp(2,iloc) = dedsp(2,iloc)+temprec(2,j)
                  dedsp(3,iloc) = dedsp(3,iloc)+temprec(3,j)
               end if
            end do
         end if
      end do
   end  if

   deallocate (temprec)
   deallocate (reqsend)
   deallocate (reqrec)
   deallocate (buffer)
   deallocate (buffers)
   deallocate (buffer2)
   deallocate (buffers2)
   return
end
!
!> @brief Tells whether the fast RESPA exchanges can be restricted to the
!> bonded halo.
!>
!> The restraints, steered MD and holonomic constraints can involve atoms
!> further away (the extra term, empty in the distribution, is left to
!> whoever fills it).
!> @return true unless use_geom, use_rattle, use_smd_velconst or
!>         use_smd_forconst
!> @ingroup parallel
logical function bonded_halo_used()
   use freeze
   use potent
   implicit none
   bonded_halo_used = .not.(use_geom .or. use_rattle .or.&
   &use_smd_velconst .or. use_smd_forconst)
end
!
!> @brief Lists the atoms whose positions and bonded forces the fast
!> RESPA steps exchange with each neighboring process of the bonded
!> terms.
!>
!> Every bonded term is computed by a process holding one of its atoms,
!> and its other atoms are 1-2 or 1-3 neighbors of that one: a process
!> only needs the halo atoms within two bonds of its own atoms. It sends
!> to process q its atoms that are 1-2 or 1-3 neighbors of an atom of q,
!> and receives from q the atoms of q that are 1-2 or 1-3 neighbors of
!> its own: both sides find the same atoms from the topology and the
!> owners of the atoms they hold, and sort them by global index. Fills
!> bh_snd, bh_sndbeg, bh_rcv, bh_rcvbeg and sets bhalo_ok.
!> @ingroup parallel
subroutine bonded_halo_setup
   use atoms
   use couple
   use domdec
   implicit none
   integer i,j,m,ip,pass,iglob,kglob,kloc,nadd
   integer, allocatable :: pidxs(:),pidxr(:),cnts(:),cntr(:),added(:)
!
   allocate (pidxs(0:nproc-1),pidxr(0:nproc-1))
   allocate (cnts(nneig_send+1),cntr(nneig_recep+1))
   allocate (added(max(1,nneig_send)))
   pidxs = 0
   pidxr = 0
   do ip = 1, nneig_send
      pidxs(pneig_send(ip)) = ip
   end do
   do ip = 1, nneig_recep
      pidxr(pneig_recep(ip)) = ip
   end do
   if (.not.allocated(bh_mark)) then
      allocate (bh_mark(n))
      bh_mark = 0
   end if
   if (allocated(bh_sndbeg)) deallocate (bh_sndbeg,bh_snd,bh_rcvbeg,bh_rcv)
   allocate (bh_sndbeg(nneig_send+1),bh_rcvbeg(nneig_recep+1))
!
!     count, then list: each atom sent once to each process, each atom
!     received once
!
   do pass = 1, 2
      cnts = 0
      cntr = 0
      bh_stamp = bh_stamp + 1
      do i = 1, nloc
         iglob = glob(i)
         nadd = 0
         do j = 1, n12(iglob)+n13(iglob)
            if (j .le. n12(iglob)) then
               kglob = i12(j,iglob)
            else
               kglob = i13(j-n12(iglob),iglob)
            end if
            kloc = loc(kglob)
            if (kloc.le.nloc .or. kloc.gt.nbloc) cycle
!
!     iglob goes to the process of kglob
!
            ip = pidxs(repart(kglob))
            if (ip .ne. 0) then
               if (all(added(1:nadd) .ne. ip)) then
                  nadd = nadd + 1
                  added(nadd) = ip
                  cnts(ip) = cnts(ip) + 1
                  if (pass .eq. 2)  bh_snd(bh_sndbeg(ip)+cnts(ip)-1) = iglob
               end if
            end if
!
!     kglob comes from its process
!
            if (bh_mark(kglob) .ne. bh_stamp) then
               bh_mark(kglob) = bh_stamp
               ip = pidxr(repart(kglob))
               if (ip .ne. 0) then
                  cntr(ip) = cntr(ip) + 1
                  if (pass .eq. 2)  bh_rcv(bh_rcvbeg(ip)+cntr(ip)-1) = kglob
               end if
            end if
         end do
      end do
      if (pass .eq. 1) then
         bh_sndbeg(1) = 1
         do ip = 1, nneig_send
            bh_sndbeg(ip+1) = bh_sndbeg(ip) + cnts(ip)
         end do
         bh_rcvbeg(1) = 1
         do ip = 1, nneig_recep
            bh_rcvbeg(ip+1) = bh_rcvbeg(ip) + cntr(ip)
         end do
         allocate (bh_snd(max(1,bh_sndbeg(nneig_send+1)-1)))
         allocate (bh_rcv(max(1,bh_rcvbeg(nneig_recep+1)-1)))
      end if
   end do
   do ip = 1, nneig_send
      m = bh_sndbeg(ip+1) - bh_sndbeg(ip)
      if (m .gt. 1)  call sort (m,bh_snd(bh_sndbeg(ip)))
   end do
   do ip = 1, nneig_recep
      m = bh_rcvbeg(ip+1) - bh_rcvbeg(ip)
      if (m .gt. 1)  call sort (m,bh_rcv(bh_rcvbeg(ip)))
   end do
   bhalo_ok = .true.
   deallocate (pidxs,pidxr,cnts,cntr,added)
end
!
!> @brief Lists the rows of the fast RESPA gradient (nsub, isub): the
!> atoms of the process and of its bonded halo, the only ones the bonded
!> terms of the process act on and whose forces the fast steps exchange.
!> @ingroup parallel
subroutine grad_sub_rows
   use deriv, only: nsub,isub
   use domdec
   implicit none
   integer i,m,nr
!
   if (.not.bhalo_ok)  call bonded_halo_setup
   nr = bh_rcvbeg(nneig_recep+1) - 1
   if (allocated(isub)) then
      if (size(isub).lt.nloc+nr) deallocate (isub)
   end if
   if (.not.allocated(isub)) allocate (isub(max(1,nloc+nr)))
   do i = 1, nloc
      isub(i) = i
   end do
   do m = 1, nr
      isub(nloc+m) = loc(bh_rcv(m))
   end do
   nsub = nloc + nr
end
!
!> @brief Sends the positions of the bonded halo listed by
!> bonded_halo_setup, for the fast RESPA steps.
!> @ingroup parallel
subroutine commposbonded
   use atoms
   use domdec
   use mpi
   implicit none
   integer i,ip,m,tag,ierr,nr,ns
   integer, allocatable :: reqsend(:),reqrec(:)
   real*8, allocatable :: buffer(:,:),buffers(:,:)
!
   if (.not.bhalo_ok)  call bonded_halo_setup
   nr = bh_rcvbeg(nneig_recep+1) - 1
   ns = bh_sndbeg(nneig_send+1) - 1
   allocate (reqsend(max(1,nneig_send)),reqrec(max(1,nneig_recep)))
   allocate (buffer(3,max(1,nr)),buffers(3,max(1,ns)))
   do ip = 1, nneig_recep
      tag = 1
      call MPI_IRECV(buffer(1,bh_rcvbeg(ip)),&
      &3*(bh_rcvbeg(ip+1)-bh_rcvbeg(ip)),MPI_REAL8,pneig_recep(ip),&
      &tag,COMM_TINKER,reqrec(ip),ierr)
   end do
   do m = 1, ns
      i = bh_snd(m)
      buffers(1,m) = x(i)
      buffers(2,m) = y(i)
      buffers(3,m) = z(i)
   end do
   do ip = 1, nneig_send
      tag = 1
      call MPI_ISEND(buffers(1,bh_sndbeg(ip)),&
      &3*(bh_sndbeg(ip+1)-bh_sndbeg(ip)),MPI_REAL8,pneig_send(ip),&
      &tag,COMM_TINKER,reqsend(ip),ierr)
   end do
   call MPI_WAITALL(nneig_recep,reqrec,MPI_STATUSES_IGNORE,ierr)
   call MPI_WAITALL(nneig_send,reqsend,MPI_STATUSES_IGNORE,ierr)
   do m = 1, nr
      i = bh_rcv(m)
      x(i) = buffer(1,m)
      y(i) = buffer(2,m)
      z(i) = buffer(3,m)
   end do
   deallocate (reqsend,reqrec,buffer,buffers)
end
!
!> @brief Sends the bonded forces (debond) of the bonded halo back to the
!> processes of its atoms, which add them in the order of the processes,
!> as commforcesbonded did.
!> @param[in,out] derivs gradient, to which the forces received for the
!>                       local atoms are added
!> @ingroup parallel
subroutine commforcesbondedhalo(derivs)
   use deriv
   use domdec
   use mpi
   implicit none
   real*8 derivs(3,*)
   integer i,ip,m,tag,ierr,nr,ns
   integer, allocatable :: reqsend(:),reqrec(:)
   real*8, allocatable :: buffer(:,:),buffers(:,:)
!
   if (.not.bhalo_ok)  call bonded_halo_setup
   nr = bh_rcvbeg(nneig_recep+1) - 1
   ns = bh_sndbeg(nneig_send+1) - 1
   allocate (reqsend(max(1,nneig_recep)),reqrec(max(1,nneig_send)))
   allocate (buffer(3,max(1,ns)),buffers(3,max(1,nr)))
   do ip = 1, nneig_send
      tag = 1
      call MPI_IRECV(buffer(1,bh_sndbeg(ip)),&
      &3*(bh_sndbeg(ip+1)-bh_sndbeg(ip)),MPI_REAL8,pneig_send(ip),&
      &tag,COMM_TINKER,reqrec(ip),ierr)
   end do
   do m = 1, nr
      i = loc(bh_rcv(m))
      buffers(1,m) = debond(1,i)
      buffers(2,m) = debond(2,i)
      buffers(3,m) = debond(3,i)
   end do
   do ip = 1, nneig_recep
      tag = 1
      call MPI_ISEND(buffers(1,bh_rcvbeg(ip)),&
      &3*(bh_rcvbeg(ip+1)-bh_rcvbeg(ip)),MPI_REAL8,pneig_recep(ip),&
      &tag,COMM_TINKER,reqsend(ip),ierr)
   end do
   call MPI_WAITALL(nneig_send,reqrec,MPI_STATUSES_IGNORE,ierr)
   call MPI_WAITALL(nneig_recep,reqsend,MPI_STATUSES_IGNORE,ierr)
   do m = 1, ns
      i = loc(bh_snd(m))
      derivs(1,i) = derivs(1,i) + buffer(1,m)
      derivs(2,i) = derivs(2,i) + buffer(2,m)
      derivs(3,i) = derivs(3,i) + buffer(3,m)
   end do
   deallocate (reqsend,reqrec,buffer,buffers)
end

!
!     ##################################################################
!     ##                                                              ##
!     ##  trimmed halo: lists of the atoms sent to each process       ##
!     ##                                                              ##
!     ##################################################################
!
!     A process holds, from each pbig_recep process p, a block of hlen(p)
!     atoms starting at bufbeg(p): the atoms of p within halo_w of its
!     domain, in the order of the list p keeps for it, or all the atoms
!     of p (in their local order) when p also sends it atoms for the
!     reciprocal space (the blocks then serve both), or without halo_trim.
!     For each pbig_send process q, it keeps the local indexes of the
!     atoms it sends: hsidx(hsbeg(q):hsbeg(q)+hscnt(q)-1). Forward
!     exchanges send these atoms; the reverse ones add what comes back
!     to them, process after process.
!
!     The width covers the pairs of the lists built at the last update
!     (their atoms are within bigbuf/2 of the domain), the moves of the
!     atoms since then (lbuffer/2) and the torque frames of the sites.
!
!> @brief Lists the local atoms sent to each pbig_send process (called by
!> orderbuffer).
!>
!> Sets the halo width halo_w and fills hsidx, hsbeg, hscnt and nhsidx:
!> all the local atoms without halo_trim or for a process that is also a
!> reciprocal space partner (precdir_send1), otherwise those within
!> halo_w of the domain of the process (pol_near). Increments halo_stamp.
!> @ingroup parallel
subroutine halo_send_lists
   use atoms
   use cutoff
   use domdec
   use neigh
   use potent
   implicit none
   integer i, j, q, k
   real*8 vbuf, mbuf, bigbuf
   logical full, pol_near
!
   vbuf = sqrt(vbuf2) + 2.0d0
   mbuf = sqrt(mbuf2) + 2.0d0
   if (use_disp) vbuf = max(vbuf, sqrt(dbuf2)+2.0d0)
   bigbuf = max(mbuf, vbuf, ddcut)
   halo_w = 0.5d0*bigbuf + 0.5d0*lbuffer + 2.0d0
   if (allocated(hsidx)) then
      if (size(hsidx).lt.max(1,nbig_send*nloc)) deallocate (hsidx)
   end if
   if (.not.allocated(hsidx)) allocate (hsidx(max(1,nbig_send*nloc)))
   hscnt = -1
   nhsidx = 0
   do i = 1, nbig_send
      q = pbig_send(i)
      hsbeg(q+1) = nhsidx + 1
      full = .not.halo_trim
      do k = 1, nrecdir_send1
         if (precdir_send1(k).eq.q) full = .true.
      end do
      do j = 1, nloc
         if (full) then
            nhsidx = nhsidx + 1
            hsidx(nhsidx) = j
         else if (pol_near(glob(j), q, halo_w)) then
            nhsidx = nhsidx + 1
            hsidx(nhsidx) = j
         end if
      end do
      hscnt(q+1) = nhsidx - hsbeg(q+1) + 1
   end do
   halo_stamp = halo_stamp + 1
end
!
!> @brief Lists the local multipoles sent to each pbig_send process:
!> those of the atoms of hsidx, in the same order.
!>
!> The receiver builds its block of multipoles from the block of atoms
!> with the same test (kpolar_update). Fills hpidx, hpbeg, hpcnt and
!> nhpidx, only when halo_stamp or pole_stamp changed.
!> @ingroup parallel
subroutine halo_pole_lists
   use atmlst
   use atoms
   use domdec
   use mpole
   implicit none
   integer i, k, q, iglob, ip, j
!
   if (.not.allocated(hsidx)) return
   if (hp_stamps(1).eq.halo_stamp .and. hp_stamps(2).eq.pole_stamp) return
   hp_stamps(1) = halo_stamp
   hp_stamps(2) = pole_stamp
   if (.not.allocated(hpidx)) allocate (hpidx(max(1,nhsidx)))
   if (size(hpidx).lt.max(1,nhsidx)) then
      deallocate (hpidx)
      allocate (hpidx(max(1,nhsidx)))
   end if
   hpcnt = -1
   nhpidx = 0
   do i = 1, nbig_send
      q = pbig_send(i)
      hpbeg(q+1) = nhpidx + 1
      do k = hsbeg(q+1), hsbeg(q+1)+hscnt(q+1)-1
         iglob = glob(hsidx(k))
         if (pollist(iglob).eq.0) cycle
         ip = nbpole(iglob) + 1
         j = poleloc(ip)
         if (j.lt.1 .or. j.gt.npoleloc) cycle
         if (poleglob(j).ne.ip) cycle
         nhpidx = nhpidx + 1
         hpidx(nhpidx) = j
      end do
      hpcnt(q+1) = nhpidx - hpbeg(q+1) + 1
   end do
end
!
!> @brief Stops if q is not a pbig_send process (no list of atoms for
!> it).
!> @param[in] q rank of the process
!> @ingroup parallel
subroutine halo_check(q)
   use domdec
   use iounit
   implicit none
   integer q
   if (hscnt(q+1).lt.0) then
      write(iout,'(a,i6,a,i6)') ' halo: no list of atoms of process',&
      &rank,' for process',q
      call fatal
   end if
end
!
!> @brief Exchanges positions: receives the blocks of the processes pr,
!> sends their lists to the processes ps.
!> @param[in] nr number of processes to receive from
!> @param[in] pr ranks of the processes to receive from
!> @param[in] ns number of processes to send to
!> @param[in] ps ranks of the processes to send to
!> @ingroup parallel
subroutine halo_pos(nr, pr, ns, ps)
   use atoms
   use domdec
   use mpi
   implicit none
   integer nr, ns, pr(*), ps(*)
   integer i, k, q, iloc, iglob, ierr, nsb
   integer, allocatable :: req(:)
   real*8, allocatable :: rbuf(:,:), sbuf(:,:)
!
   allocate (req(nr+ns+1))
   allocate (rbuf(3,max(1,nbloc)))
   nsb = 0
   do i = 1, ns
      call halo_check(ps(i))
      nsb = max(nsb, hsbeg(ps(i)+1)+hscnt(ps(i)+1)-1)
   end do
   allocate (sbuf(3,max(1,nsb)))
   req = MPI_REQUEST_NULL
   do i = 1, nr
      if (hlen(pr(i)+1).eq.0) cycle
      call MPI_IRECV(rbuf(1,bufbeg(pr(i)+1)),3*hlen(pr(i)+1),MPI_REAL8,&
      &pr(i),1,COMM_TINKER,req(i),ierr)
   end do
   do i = 1, ns
      q = ps(i)
      do k = hsbeg(q+1), hsbeg(q+1)+hscnt(q+1)-1
         iglob = glob(hsidx(k))
         sbuf(1,k) = x(iglob)
         sbuf(2,k) = y(iglob)
         sbuf(3,k) = z(iglob)
      end do
      if (hscnt(q+1).eq.0) cycle
      call MPI_ISEND(sbuf(1,hsbeg(q+1)),3*hscnt(q+1),MPI_REAL8,q,1,&
      &COMM_TINKER,req(nr+i),ierr)
   end do
   call MPI_WAITALL(nr+ns,req,MPI_STATUSES_IGNORE,ierr)
   do i = 1, nr
      do k = 1, hlen(pr(i)+1)
         iloc = bufbeg(pr(i)+1) + k - 1
         iglob = glob(iloc)
         x(iglob) = rbuf(1,iloc)
         y(iglob) = rbuf(2,iloc)
         z(iglob) = rbuf(3,iloc)
      end do
   end do
   deallocate (req, rbuf, sbuf)
end
!
!> @brief Forward exchange of an array indexed by local slots: the
!> processes ps get the values of their lists, the blocks of the
!> processes pr are received.
!> @param[in] nc number of values per atom
!> @param[in,out] a values (nc, local slots)
!> @param[in] nr number of processes to receive from
!> @param[in] pr ranks of the processes to receive from
!> @param[in] ns number of processes to send to
!> @param[in] ps ranks of the processes to send to
!> @ingroup parallel
subroutine halo_copy_l(nc, a, nr, pr, ns, ps)
   use domdec
   use mpi
   implicit none
   integer nc, nr, ns, pr(*), ps(*)
   real*8 a(nc,*)
   integer i, k, q, ierr, nsb
   integer, allocatable :: req(:)
   real*8, allocatable :: sbuf(:,:)
!
   allocate (req(nr+ns+1))
   nsb = 0
   do i = 1, ns
      call halo_check(ps(i))
      nsb = max(nsb, hsbeg(ps(i)+1)+hscnt(ps(i)+1)-1)
   end do
   allocate (sbuf(nc,max(1,nsb)))
   req = MPI_REQUEST_NULL
   do i = 1, nr
      if (hlen(pr(i)+1).eq.0) cycle
      call MPI_IRECV(a(1,bufbeg(pr(i)+1)),nc*hlen(pr(i)+1),MPI_REAL8,&
      &pr(i),1,COMM_TINKER,req(i),ierr)
   end do
   do i = 1, ns
      q = ps(i)
      do k = hsbeg(q+1), hsbeg(q+1)+hscnt(q+1)-1
         sbuf(:,k) = a(:,hsidx(k))
      end do
      if (hscnt(q+1).eq.0) cycle
      call MPI_ISEND(sbuf(1,hsbeg(q+1)),nc*hscnt(q+1),MPI_REAL8,q,1,&
      &COMM_TINKER,req(nr+i),ierr)
   end do
   call MPI_WAITALL(nr+ns,req,MPI_STATUSES_IGNORE,ierr)
   deallocate (req, sbuf)
end
!
!> @brief Reverse sum on local slots: the blocks of src held for the
!> processes pr are sent to them, and what the processes ps send back for
!> the atoms of their lists is added to dst, process after process.
!> @param[in] nc number of values per atom
!> @param[in] src values (nc, local slots) whose halo blocks are sent
!> @param[in,out] dst values (nc, local slots) to which the received
!>                    values are added
!> @param[in] nr number of processes whose blocks are sent back
!> @param[in] pr ranks of these processes
!> @param[in] ns number of processes to receive from
!> @param[in] ps ranks of these processes
!> @ingroup parallel
subroutine halo_sum_l(nc, src, dst, nr, pr, ns, ps)
   use domdec
   use mpi
   implicit none
   integer nc, nr, ns, pr(*), ps(*)
   real*8 src(nc,*), dst(nc,*)
   integer i, k, q, ierr, nrb
   integer, allocatable :: req(:)
   real*8, allocatable :: rbuf(:,:), sbuf(:,:)
!
   allocate (req(nr+ns+1))
   nrb = 0
   do i = 1, ns
      call halo_check(ps(i))
      nrb = max(nrb, hsbeg(ps(i)+1)+hscnt(ps(i)+1)-1)
   end do
   allocate (rbuf(nc,max(1,nrb)))
   allocate (sbuf(nc,max(1,nbloc)))
   req = MPI_REQUEST_NULL
   do i = 1, ns
      q = ps(i)
      if (hscnt(q+1).eq.0) cycle
      call MPI_IRECV(rbuf(1,hsbeg(q+1)),nc*hscnt(q+1),MPI_REAL8,q,1,&
      &COMM_TINKER,req(i),ierr)
   end do
   do i = 1, nr
      if (hlen(pr(i)+1).eq.0) cycle
      do k = bufbeg(pr(i)+1), bufbeg(pr(i)+1)+hlen(pr(i)+1)-1
         sbuf(:,k) = src(:,k)
      end do
      call MPI_ISEND(sbuf(1,bufbeg(pr(i)+1)),nc*hlen(pr(i)+1),MPI_REAL8,&
      &pr(i),1,COMM_TINKER,req(ns+i),ierr)
   end do
   call MPI_WAITALL(nr+ns,req,MPI_STATUSES_IGNORE,ierr)
   do i = 1, ns
      q = ps(i)
      do k = hsbeg(q+1), hsbeg(q+1)+hscnt(q+1)-1
         dst(:,hsidx(k)) = dst(:,hsidx(k)) + rbuf(:,k)
      end do
   end do
   deallocate (req, rbuf, sbuf)
end
!
!> @brief Forward exchange of an array indexed by global atoms: the
!> processes ps get the values of the atoms of their lists, those of the
!> blocks of pr are received.
!> @param[in] nc number of values per atom
!> @param[in,out] a values (nc, n)
!> @param[in] nr number of processes to receive from
!> @param[in] pr ranks of the processes to receive from
!> @param[in] ns number of processes to send to
!> @param[in] ps ranks of the processes to send to
!> @ingroup parallel
subroutine halo_copy_g(nc, a, nr, pr, ns, ps)
   use domdec
   use mpi
   implicit none
   integer nc, nr, ns, pr(*), ps(*)
   real*8 a(nc,*)
   integer i, k, q, ierr, nsb, iloc
   integer, allocatable :: req(:)
   real*8, allocatable :: rbuf(:,:), sbuf(:,:)
!
   allocate (req(nr+ns+1))
   allocate (rbuf(nc,max(1,nbloc)))
   nsb = 0
   do i = 1, ns
      call halo_check(ps(i))
      nsb = max(nsb, hsbeg(ps(i)+1)+hscnt(ps(i)+1)-1)
   end do
   allocate (sbuf(nc,max(1,nsb)))
   req = MPI_REQUEST_NULL
   do i = 1, nr
      if (hlen(pr(i)+1).eq.0) cycle
      call MPI_IRECV(rbuf(1,bufbeg(pr(i)+1)),nc*hlen(pr(i)+1),MPI_REAL8,&
      &pr(i),1,COMM_TINKER,req(i),ierr)
   end do
   do i = 1, ns
      q = ps(i)
      do k = hsbeg(q+1), hsbeg(q+1)+hscnt(q+1)-1
         sbuf(:,k) = a(:,glob(hsidx(k)))
      end do
      if (hscnt(q+1).eq.0) cycle
      call MPI_ISEND(sbuf(1,hsbeg(q+1)),nc*hscnt(q+1),MPI_REAL8,q,1,&
      &COMM_TINKER,req(nr+i),ierr)
   end do
   call MPI_WAITALL(nr+ns,req,MPI_STATUSES_IGNORE,ierr)
   do i = 1, nr
      do k = 1, hlen(pr(i)+1)
         iloc = bufbeg(pr(i)+1) + k - 1
         a(:,glob(iloc)) = rbuf(:,iloc)
      end do
   end do
   deallocate (req, rbuf, sbuf)
end
!
!> @brief Reverse sum on global atoms: the values of the atoms of the
!> blocks of pr are sent to them, and what the processes ps send back is
!> added to the atoms of their lists, process after process.
!> @param[in] nc number of values per atom
!> @param[in,out] a values (nc, n)
!> @param[in] nr number of processes whose blocks are sent back
!> @param[in] pr ranks of these processes
!> @param[in] ns number of processes to receive from
!> @param[in] ps ranks of these processes
!> @ingroup parallel
subroutine halo_sum_g(nc, a, nr, pr, ns, ps)
   use domdec
   use mpi
   implicit none
   integer nc, nr, ns, pr(*), ps(*)
   real*8 a(nc,*)
   integer i, k, q, ierr, nrb, iloc
   integer, allocatable :: req(:)
   real*8, allocatable :: rbuf(:,:), sbuf(:,:)
!
   allocate (req(nr+ns+1))
   nrb = 0
   do i = 1, ns
      call halo_check(ps(i))
      nrb = max(nrb, hsbeg(ps(i)+1)+hscnt(ps(i)+1)-1)
   end do
   allocate (rbuf(nc,max(1,nrb)))
   allocate (sbuf(nc,max(1,nbloc)))
   req = MPI_REQUEST_NULL
   do i = 1, ns
      q = ps(i)
      if (hscnt(q+1).eq.0) cycle
      call MPI_IRECV(rbuf(1,hsbeg(q+1)),nc*hscnt(q+1),MPI_REAL8,q,1,&
      &COMM_TINKER,req(i),ierr)
   end do
   do i = 1, nr
      if (hlen(pr(i)+1).eq.0) cycle
      do k = 1, hlen(pr(i)+1)
         iloc = bufbeg(pr(i)+1) + k - 1
         sbuf(:,iloc) = a(:,glob(iloc))
      end do
      call MPI_ISEND(sbuf(1,bufbeg(pr(i)+1)),nc*hlen(pr(i)+1),MPI_REAL8,&
      &pr(i),1,COMM_TINKER,req(ns+i),ierr)
   end do
   call MPI_WAITALL(nr+ns,req,MPI_STATUSES_IGNORE,ierr)
   do i = 1, ns
      q = ps(i)
      do k = hsbeg(q+1), hsbeg(q+1)+hscnt(q+1)-1
         a(:,glob(hsidx(k))) = a(:,glob(hsidx(k))) + rbuf(:,k)
      end do
   end do
   deallocate (req, rbuf, sbuf)
end
!
!> @brief Switches the trimmed halo on for molecular dynamics, unless a
!> term may need atoms further away (as for the bonded halo of the fast
!> RESPA steps), groups, Colvars, the force debugging, or
!> TINKER_NOHALOTRIM set.
!> @ingroup parallel
subroutine halo_trim_init
   use domdec
   use group
   use inform
#ifdef COLVARS
   use colvars
#endif
   implicit none
   logical bonded_halo_used
   integer l
   character*8 ev
   halo_trim = bonded_halo_used() .and. .not.use_group .and. .not.deb_Force
#ifdef COLVARS
   if (use_colvars) halo_trim = .false.
#endif
   call get_environment_variable('TINKER_NOHALOTRIM', ev, l)
   if (l.gt.0) halo_trim = .false.
end
!
!> @brief Prints statistics of the halo (TINKER_HALOSTAT set) on rank 0,
!> at most 40 times: trim flag, width, atoms of the domain, held, held
!> with whole domains, and nlocnl.
!> @ingroup parallel
subroutine halo_stat
   use domdec
   use iounit
   implicit none
   integer i, nfull, l
   character*8 ev
   logical, save :: init = .false., on = .false.
   integer, save :: nc = 0
   if (.not.init) then
      call get_environment_variable('TINKER_HALOSTAT', ev, l)
      on = l.gt.0
      init = .true.
   end if
   if (.not.on .or. rank.ne.0) return
   nc = nc + 1
   if (nc.gt.40) return
   nfull = nloc
   do i = 1, nbig_recep
      nfull = nfull + domlen(pbig_recep(i)+1)
   end do
!
!     nlocnl: the rows of the neighbour lists of the last list update
!
   write(iout,'(a,l2,f7.2,4i9)') ' HALOSTAT trim w nloc nbloc full nlocnl ',&
   &halo_trim,halo_w,nloc,nbloc,nfull,nlocnl
end
