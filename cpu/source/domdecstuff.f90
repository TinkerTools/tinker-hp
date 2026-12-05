!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  subroutine drivermpi  --  driver for MPI related quantities ##
!     ##                            (3d spatial decomposition)        ##
!     ##                                                              ##
!     ##################################################################
!
!c
!
!> @file domdecstuff.f90
!> @brief Three-dimensional spatial domain decomposition: domains, neighboring
!> processes, cell lists and ownership of the interactions.
!
!> @brief Driver that initializes the 3d spatial domain decomposition.
!>
!> Allocates the domain decomposition arrays of module domdec (glob, loc,
!> repart, domlen, domain bounds, lists of processes to send to and receive
!> from) and calls ddpme3d. With use_pmecore, splits COMM_TINKER into the
!> direct space (comm_dir, the first ndir = nproc - nrec ranks) and
!> reciprocal space (comm_rec) communicators and creates the shared memory
!> communicator hostcomm (only at the first call, the later calls keep
!> them); stops if nrec is 0 or no core is left for the direct space. Can
!> be called again (a box built by kewald, then the programs): the arrays
!> are reallocated. Collective over the MPI processes.
!> @ingroup parallel
subroutine drivermpi
   use atoms
   use domdec
   use inform
   use iounit
   use potent
   use mpi
   implicit none
   integer iproc, ierr
   integer total_group, direct_group, rec_group
   integer, allocatable :: direct_rank(:)
   logical, save :: commdone = .false.
!
   if (deb_Path) write(iout,*), 'drivermpi '
!
!
   ndir = nproc - nrec
!
!     MPI : get the atoms repartition over the processes
!
!     deallocate global arrays
!
   if (allocated(glob)) deallocate(glob)
   if (allocated(loc)) deallocate(loc)
   if (allocated(repart)) deallocate(repart)
   if (allocated(domlen)) deallocate(domlen)
   if (allocated(domlenpole)) deallocate(domlenpole)
   if (allocated(domlenpolerec)) deallocate(domlenpolerec)
   if (allocated(zbegproc)) deallocate(zbegproc)
   if (allocated(zendproc)) deallocate(zendproc)
   if (allocated(ybegproc)) deallocate(ybegproc)
   if (allocated(yendproc)) deallocate(yendproc)
   if (allocated(xbegproc)) deallocate(xbegproc)
   if (allocated(xendproc)) deallocate(xendproc)
   if (allocated(cbegproc)) deallocate(cbegproc)
   if (allocated(cendproc)) deallocate(cendproc)
   if (allocated(bbegproc)) deallocate(bbegproc)
   if (allocated(bendproc)) deallocate(bendproc)
   if (allocated(abegproc)) deallocate(abegproc)
   if (allocated(aendproc)) deallocate(aendproc)
   if (allocated(p_recep1)) deallocate(p_recep1)
   if (allocated(p_recepshort1)) deallocate(p_recepshort1)
   if (allocated(p_send1)) deallocate(p_send1)
   if (allocated(p_sendshort1)) deallocate(p_sendshort1)
   if (allocated(p_recep2)) deallocate(p_recep2)
   if (allocated(p_recepshort2)) deallocate(p_recepshort2)
   if (allocated(p_send2)) deallocate(p_send2)
   if (allocated(p_sendshort2)) deallocate(p_sendshort2)
   if (allocated(pneig_recep)) deallocate(pneig_recep)
   if (allocated(pneig_send)) deallocate(pneig_send)
   if (allocated(pbig_recep)) deallocate(pbig_recep)
   if (allocated(pbigshort_recep)) deallocate(pbigshort_recep)
   if (allocated(pbig_send)) deallocate(pbig_send)
   if (allocated(pbigshort_send)) deallocate(pbigshort_send)
   if (allocated(precdir_recep)) deallocate(precdir_recep)
   if (allocated(precdir_send)) deallocate(precdir_send)
   if (allocated(precdir_recep1)) deallocate(precdir_recep1)
   if (allocated(precdir_recep2)) deallocate(precdir_recep2)
   if (allocated(precdir_send1)) deallocate(precdir_send1)
   if (allocated(precdir_send2)) deallocate(precdir_send2)
   if (allocated(globrec)) deallocate(globrec)
   if (allocated(locrec)) deallocate(locrec)
   if (allocated(globheld)) deallocate(globheld)
   if (allocated(bufbegrec)) deallocate(bufbegrec)
   if (allocated(bufbegpole)) deallocate(bufbegpole)
   if (allocated(bufbeg)) deallocate(bufbeg)
   if (allocated(hlen)) deallocate(hlen,hsbeg,hscnt,hpbeg,hpcnt)
   nhsidx = 0
   nhpidx = 0
   hp_stamps = -1
   if (use_pmecore) then
      if (nrec.eq.0) then
         if (rank.eq.0) write(iout,*)&
         &'no cores assigned to compute reciprocal space contribution'
         call fatal
      end if
      if (nproc-nrec.lt.1) then
         if (rank.eq.0) write(iout,*)&
         &'not enough cores to compute reciprocal space contribution'
         call fatal
      end if
!
!    allocate global arrays
!
      allocate (glob(n))
      allocate (loc(n))
      allocate (globrec(n))
      allocate (locrec(n))
      allocate (repart(n))
      allocate (domlen(nproc))
      allocate (domlenpole(nproc))
      allocate (domlenpolerec(nproc))
      allocate (zbegproc(nproc))
      allocate (zendproc(nproc))
      allocate (ybegproc(nproc))
      allocate (yendproc(nproc))
      allocate (xbegproc(nproc))
      allocate (xendproc(nproc))
      allocate (cbegproc(nproc))
      allocate (cendproc(nproc))
      allocate (bbegproc(nproc))
      allocate (bendproc(nproc))
      allocate (abegproc(nproc))
      allocate (aendproc(nproc))
      allocate(p_recep1(nproc))
      allocate(p_recepshort1(nproc))
      allocate(p_send1(nproc))
      allocate(p_sendshort1(nproc))
      allocate(p_recep2(nproc))
      allocate(p_recepshort2(nproc))
      allocate(p_send2(nproc))
      allocate(p_sendshort2(nproc))
      allocate(pneig_recep(nproc))
      allocate(pneig_send(nproc))
      allocate(precdir_recep(nproc))
      allocate(precdir_send(nproc))
      allocate(precdir_recep1(nproc))
      allocate(precdir_send1(nproc))
      allocate(precdir_recep2(nproc))
      allocate(precdir_send2(nproc))
      allocate(bufbegpole(nproc))
      allocate(bufbeg(nproc))
      allocate(hlen(nproc),hsbeg(nproc),hscnt(nproc),hpbeg(nproc),hpcnt(nproc))
      hlen = 0; hsbeg = 1; hscnt = -1; hpbeg = 1; hpcnt = -1
      allocate(bufbegrec(nproc))
      allocate(pbig_recep(nproc))
      allocate(pbigshort_recep(nproc))
      allocate(pbig_send(nproc))
      allocate(pbigshort_send(nproc))
!
!
!     build the two mpi groups for the computation of the multipole interactions
!     (direct and reciprocal space) and associated communicators, once
!     (nproc and nrec do not change, and the FFTs keep comm_rec)
!
      if (commdone) goto 10
      commdone = .true.
      allocate (direct_rank(0:nproc-1))
      call MPI_Comm_group(COMM_TINKER, total_group, ierr)
      do iproc = 0, ndir - 1
         direct_rank(iproc) = iproc
      end do
      call MPI_Group_incl(total_group,ndir,direct_rank,&
      &direct_group,ierr)
      call MPI_Group_excl(total_group,ndir,direct_rank,&
      &rec_group,ierr)
      call MPI_Comm_create(COMM_TINKER,direct_group,comm_dir,ierr)
      call MPI_Comm_create(COMM_TINKER,rec_group,comm_rec,ierr)
      if (rank.le.ndir-1) then
         call MPI_COMM_RANK(comm_dir,rank_bis,ierr)
         CALL MPI_Comm_split_type(comm_dir, MPI_COMM_TYPE_SHARED, 0,&
         &MPI_INFO_NULL, hostcomm,ierr)
         CALL MPI_Comm_rank(hostcomm,hostrank,ierr)
      else
         call MPI_COMM_RANK(comm_rec,rank_bis,ierr)
         CALL MPI_Comm_split_type(comm_rec, MPI_COMM_TYPE_SHARED, 0,&
         &MPI_INFO_NULL, hostcomm,ierr)
         CALL MPI_Comm_rank(hostcomm,hostrank,ierr)
      end if
      call MPI_Group_free(direct_group,ierr)
      call MPI_Group_free(rec_group,ierr)
      call MPI_Group_free(total_group,ierr)
      deallocate (direct_rank)
!
!       call the dd load balancing routine
!
 10   call ddpme3d
   else
      allocate (glob(n))
      allocate (loc(n))
      allocate (globrec(n))
      allocate (locrec(n))
      allocate (repart(n))
      allocate (domlen(nproc))
      allocate (domlenpole(nproc))
      allocate (domlenpolerec(nproc))
      allocate (zbegproc(nproc))
      allocate (zendproc(nproc))
      allocate (ybegproc(nproc))
      allocate (yendproc(nproc))
      allocate (xbegproc(nproc))
      allocate (xendproc(nproc))
      allocate (cbegproc(nproc))
      allocate (cendproc(nproc))
      allocate (bbegproc(nproc))
      allocate (bendproc(nproc))
      allocate (abegproc(nproc))
      allocate (aendproc(nproc))
      allocate(p_recep1(nproc))
      allocate(p_recepshort1(nproc))
      allocate(p_send1(nproc))
      allocate(p_sendshort1(nproc))
      allocate(p_recep2(nproc))
      allocate(p_recepshort2(nproc))
      allocate(p_send2(nproc))
      allocate(p_sendshort2(nproc))
      allocate(pneig_recep(nproc))
      allocate(pneig_send(nproc))
      allocate(pbig_recep(nproc))
      allocate(pbigshort_recep(nproc))
      allocate(pbig_send(nproc))
      allocate(pbigshort_send(nproc))
      allocate(precdir_recep(nproc))
      allocate(precdir_send(nproc))
      allocate(precdir_recep1(nproc))
      allocate(precdir_send1(nproc))
      allocate(precdir_recep2(nproc))
      allocate(precdir_send2(nproc))
      allocate (bufbegrec(nproc))
      allocate (bufbegpole(nproc))
      allocate (bufbeg(nproc))
      allocate (hlen(nproc),hsbeg(nproc),hscnt(nproc),hpbeg(nproc),hpcnt(nproc))
      hlen = 0; hsbeg = 1; hscnt = -1; hpbeg = 1; hpcnt = -1
      call ddpme3d
   end if
   return
end
!
!> @brief Reallocates the gradient arrays of module deriv to the current
!> number of local atoms.
!>
!> The arrays of the energy terms and desum are sized nbloc, those of the
!> reciprocal space terms (decrec, demrec, deprec, dedsprec) nlocrec2;
!> desum and the reciprocal space arrays are zeroed.
!> @ingroup parallel
subroutine allocstep
   use deriv
   use domdec
   use inform
   use iounit
   implicit none
!
   if (deb_Path) write(iout,*), 'allocstep '
!
!
   if (allocated(desum)) deallocate (desum)
   allocate (desum(3,nbloc))
   desum = 0d0
   if (allocated(decrec)) deallocate (decrec)
   allocate (decrec(3,nlocrec2))
   decrec = 0d0
   if (allocated(demrec)) deallocate (demrec)
   allocate (demrec(3,nlocrec2))
   demrec = 0d0
   if (allocated(deprec)) deallocate (deprec)
   allocate (deprec(3,nlocrec2))
   deprec = 0d0
   if (allocated(dedsprec)) deallocate (dedsprec)
   allocate (dedsprec(3,nlocrec2))
   dedsprec = 0d0
!
   if (allocated(deb)) deallocate (deb)
   allocate (deb(3,nbloc))
   if (allocated(dea)) deallocate (dea)
   allocate (dea(3,nbloc))
   if (allocated(deba)) deallocate (deba)
   allocate (deba(3,nbloc))
   if (allocated(deub)) deallocate (deub)
   allocate (deub(3,nbloc))
   if (allocated(deaa)) deallocate (deaa)
   allocate (deaa(3,nbloc))
   if (allocated(deopb)) deallocate (deopb)
   allocate (deopb(3,nbloc))
   if (allocated(deopd)) deallocate (deopd)
   allocate (deopd(3,nbloc))
   if (allocated(deid)) deallocate (deid)
   allocate (deid(3,nbloc))
   if (allocated(deit)) deallocate (deit)
   allocate (deit(3,nbloc))
   if (allocated(det)) deallocate (det)
   allocate (det(3,nbloc))
   if (allocated(dept)) deallocate (dept)
   allocate (dept(3,nbloc))
   if (allocated(deat)) deallocate (deat)
   allocate (deat(3,nbloc))
   if (allocated(debt)) deallocate (debt)
   allocate (debt(3,nbloc))
   if (allocated(dett)) deallocate (dett)
   allocate (dett(3,nbloc))
   if (allocated(dev)) deallocate (dev)
   allocate (dev(3,nbloc))
   if (allocated(der)) deallocate (der)
   allocate (der(3,nbloc))
   if (allocated(dedsp)) deallocate (dedsp)
   allocate (dedsp(3,nbloc))
   if (allocated(dect)) deallocate (dect)
   allocate (dect(3,nbloc))
   if (allocated(dec)) deallocate (dec)
   allocate (dec(3,nbloc))
   if (allocated(dem)) deallocate (dem)
   allocate (dem(3,nbloc))
   if (allocated(dep)) deallocate (dep)
   allocate (dep(3,nbloc))
   if (allocated(deg)) deallocate (deg)
   allocate (deg(3,nbloc))
   if (allocated(dex)) deallocate (dex)
   allocate (dex(3,nbloc))
   if (allocated(desmd)) deallocate (desmd)
   allocate (desmd(3,nbloc))
   if (allocated(debond)) deallocate (debond)
   allocate (debond(3,nbloc))
!
   return
end
!
!> @brief Reallocates the gradient arrays of module deriv to the current
!> number of local atoms, for the multiple time step integrators.
!>
!> The arrays of the energy terms and desum are sized nbloc, those of the
!> reciprocal space terms (decrec, demrec, deprec, dedsprec) nlocrec2.
!> @param[in] fast if false, the reciprocal space arrays are zeroed
!> @ingroup parallel
subroutine allocsteprespa(fast)
   use deriv
   use domdec
   use inform
   use iounit
   implicit none
   logical fast
!
   if (deb_Path) write(iout,*), 'allocsteprespa '
!
!
   if (allocated(desum)) deallocate (desum)
   allocate (desum(3,nbloc))
   if (allocated(deb)) deallocate (deb)
   allocate (deb(3,nbloc))
   if (allocated(dea)) deallocate (dea)
   allocate (dea(3,nbloc))
   if (allocated(deba)) deallocate (deba)
   allocate (deba(3,nbloc))
   if (allocated(deub)) deallocate (deub)
   allocate (deub(3,nbloc))
   if (allocated(deaa)) deallocate (deaa)
   allocate (deaa(3,nbloc))
   if (allocated(deopb)) deallocate (deopb)
   allocate (deopb(3,nbloc))
   if (allocated(deopd)) deallocate (deopd)
   allocate (deopd(3,nbloc))
   if (allocated(deid)) deallocate (deid)
   allocate (deid(3,nbloc))
   if (allocated(deit)) deallocate (deit)
   allocate (deit(3,nbloc))
   if (allocated(det)) deallocate (det)
   allocate (det(3,nbloc))
   if (allocated(dept)) deallocate (dept)
   allocate (dept(3,nbloc))
   if (allocated(deat)) deallocate (deat)
   allocate (deat(3,nbloc))
   if (allocated(debt)) deallocate (debt)
   allocate (debt(3,nbloc))
   if (allocated(dett)) deallocate (dett)
   allocate (dett(3,nbloc))
   if (allocated(decrec)) deallocate (decrec)
   allocate (decrec(3,nlocrec2))
   if (allocated(demrec)) deallocate (demrec)
   allocate (demrec(3,nlocrec2))
   if (allocated(deprec)) deallocate (deprec)
   allocate (deprec(3,nlocrec2))
   if (allocated(dedsprec)) deallocate (dedsprec)
   allocate (dedsprec(3,nlocrec2))
   if (allocated(debond)) deallocate (debond)
   allocate (debond(3,nbloc))
!
   if (.not.(fast)) then
      decrec = 0d0
      demrec = 0d0
      deprec = 0d0
      dedsprec = 0d0
   end if
!
   if (allocated(dev)) deallocate (dev)
   allocate (dev(3,nbloc))
   if (allocated(der)) deallocate (der)
   allocate (der(3,nbloc))
   if (allocated(dedsp)) deallocate (dedsp)
   allocate (dedsp(3,nbloc))
   if (allocated(dect)) deallocate (dect)
   allocate (dect(3,nbloc))
   if (allocated(dec)) deallocate (dec)
   allocate (dec(3,nbloc))
   if (allocated(dem)) deallocate (dem)
   allocate (dem(3,nbloc))
   if (allocated(dep)) deallocate (dep)
   allocate (dep(3,nbloc))
   if (allocated(deg)) deallocate (deg)
   allocate (deg(3,nbloc))
   if (allocated(dex)) deallocate (dex)
   allocate (dex(3,nbloc))
   if (allocated(desmd)) deallocate (desmd)
   allocate (desmd(3,nbloc))
!
   return
end
!
!> @brief Number of subdivisions along each axis (nxdd, nydd, nzdd) of the
!> 3d spatial decomposition.
!>
!> The DECOMP3D keyword sets them when their product equals num (ndir
!> with pme-procs);
!> otherwise num is factored in primes and its factors are distributed
!> over the axes, the largest along the longest box edge.
!> @param[in] num number of processes to distribute over the domains
!> @param[in] istep current step; the decomposition is printed at step 0
!>                  in verbose mode
!> @ingroup parallel
subroutine ddnumber(num,istep)
   use boxes
   use domdec
   use inform
   use iounit
   use keys
   implicit none
   integer num,istep
   integer key(3),list2(3)
   integer, allocatable :: d(:)
   real*8 list1(3)
   integer n1,n2,n3,i,res,next
   character*20 keyword
   character*240 record
   character*240 string
10 format('Nx = ',I5,2x,'Ny = ',I5,2x,'Nz = ',I5,2x)
11 format('User defined 3D decompostion ','Nx = ',I5,2x,&
   &'Ny = ',I5,2x,'Nz = ',I5,2x)
12 format('User defined 3D decomposition not compatible with number',&
   &' of cores ','Nx*Ny*Nz = ',I5,2x,'number of domains = ',I5,2x)
13 format('The program will impose the 3D decomposition')
!
!
!     check for keywords containing domain decomposition parameters
!
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      string = record(next:240)
      if (keyword(1:9) .eq. 'DECOMP3D ') then
         read (string,*,err=20,end=20)  nxdd,nydd,nzdd
20       continue
         if (nxdd*nydd*nzdd.eq.num) then
            if (istep.eq.0.and.verbose) then
               if (rank.eq.0) write(iout,11) nxdd,nydd,nzdd
            end if
            return
         else
            if (rank.eq.0) then
               write(iout,12) nxdd*nydd*nzdd,num
               write(iout,13)
            end if
         end if
      end if
   end do
!
   allocate (d(num))
   d = 0
!
!    Sort the axis by size
!
   list1(1) = xbox
   list1(2) = ybox
   list1(3) = zbox
   call sort2(3,list1,key)
!
!     get prime decomposition of number
!
   call prime(num,d,i)
   i = i-1
   if (i.eq.1) then
      if (key(3).eq.1) then
         nxdd = num
         nydd = 1
         nzdd = 1
      else if (key(3).eq.2) then
         nxdd = 1
         nydd = num
         nzdd = 1
      else
         nxdd = 1
         nydd = 1
         nzdd = num
      end if
   else if (i.eq.2) then
      if (key(3).eq.1) then
         if (key(2).eq.2) then
            nxdd = d(2)
            nydd = d(1)
            nzdd = 1
         else
            nxdd = d(2)
            nydd = 1
            nzdd = d(1)
         end if
      else if (key(3).eq.2) then
         if (key(2).eq.1) then
            nxdd = d(1)
            nydd = d(2)
            nzdd = 1
         else
            nxdd = 1
            nydd = d(2)
            nzdd = d(1)
         end if
      else
         if (key(2).eq.1) then
            nxdd = d(1)
            nydd = 1
            nzdd = d(2)
         else
            nxdd = 1
            nydd = d(1)
            nzdd = d(2)
         end if
      end if
   else
!
      n1 = floor(num**(1.0/3.0))
      do i = 0, n1-2
         res = mod(num,n1-i)
         if (res.eq.0) goto 30
      end do
30    continue
      n1 = n1-i
      n2 = floor((num/n1)**(1.0/2.0))
      do i = 0, n2-2
         res = mod(num/n1,n2-i)
         if (res.eq.0) goto 40
      end do
40    continue
      n2 = n2 - i
      n3 = num/(n1*n2)
      list2(1) = n1
      list2(2) = n2
      list2(3) = n3
      call sort(3,list2)
!
      if (list2(1).eq.1) then
!
!      try dividing first by a smaller number
!
         n1 = floor(num**(1.0/3.0)) - 1
         if (n1.eq.0) goto 70
         do i = 0, n1-2
            res = mod(num,n1-i)
            if (res.eq.0) goto 50
         end do
50       continue
         n1 = n1-i
         n2 = floor((num/n1)**(1.0/2.0))
         do i = 0, n2-2
            res = mod(num/n1,n2-i)
            if (res.eq.0) goto 60
         end do
60       continue
         n2 = n2 - i
         n3 = num/(n1*n2)
         list2(1) = n1
         list2(2) = n2
         list2(3) = n3
         call sort(3,list2)
      end if
!
70    if (key(3).eq.1) then
         if (key(2).eq.2) then
            nxdd = list2(3)
            nydd = list2(2)
            nzdd = list2(1)
         else
            nxdd = list2(3)
            nydd = list2(1)
            nzdd = list2(2)
         end if
      else if (key(3).eq.2) then
         if (key(2).eq.1) then
            nxdd = list2(2)
            nydd = list2(3)
            nzdd = list2(1)
         else
            nxdd = list2(1)
            nydd = list2(3)
            nzdd = list2(2)
         end if
      else
         if (key(2).eq.1) then
            nxdd = list2(2)
            nydd = list2(1)
            nzdd = list2(3)
         else
            nxdd = list2(1)
            nydd = list2(2)
            nzdd = list2(3)
         end if
      end if
   end if
   if (istep.eq.0.and.verbose) then
      if (rank.eq.0) write(iout,*) '3D Domain Decomposition'
      if (rank.eq.0) write(iout,10) nxdd,nydd,nzdd
   end if
   deallocate (d)
   return
end
!
!
!> @brief Builds the 3d spatial domain decomposition and the lists of
!> neighboring processes.
!>
!> Cuts the box into nxdd*nydd*nzdd domains in fractional coordinates
!> (abegproc, aendproc, ...), assigns each atom to the domain holding it
!> (repart, domlen, nloc), and lists for each cutoff (bigbuf, mbuf, vbuf
!> and their short range versions, with a 2 Angstrom margin, and neigbuf)
!> the processes to receive data from and send data to (pbig_recep,
!> p_recep1, p_recep2, ...). Ends with orderbuffer. With use_pmecore,
!> only the direct space processes get a domain.
!> @ingroup parallel
subroutine ddpme3d
   use atoms
   use boxes
   use cell
   use cutoff
   use domdec
   use inform
   use iounit
   use keys
   use neigh
   use potent
   use mpi
   implicit none
   integer i,j,k
   integer nprocloc,rankloc,iproc
   real*8 xr,yr,zr
   real*8 mbuf,vbuf,neigbuf,bigbuf
   real*8 mshortbuf,vshortbuf,bigshortbuf
   real*8 eps1,eps2
   real*8, allocatable :: abegproctemp(:),bbegproctemp(:)
   real*8, allocatable :: cbegproctemp(:)
   real*8, allocatable :: aendproctemp(:),bendproctemp(:)
   real*8, allocatable :: cendproctemp(:)
   real*8 ar,br,cr
   real*8 amin,amax
   real*8 bmin,bmax
   real*8 cmin,cmax
   real*8 nnorm
   real*8 a(3),b(3),c(3),nn(3),o(3),pp(3)
   integer na_cell,nb_cell,nc_cell
   integer n_ar,n_br,n_cr
   integer n_abeg,n_bbeg,n_cbeg
   integer na_buf,nb_buf,nc_buf
   integer p,q,r
   integer proc,tempa,tempb,tempc
!
1000 format(' Warning, less than 10 atoms on process number',I6,x,&
   &' number of cores may be too high compared to the number of '&
   &'atoms')
!
   if (deb_Path) write(iout,*), 'ddpme3d '
!
!
   eps1 = 10d-10
   eps2 = 10d-8
   nbloc = 0
   nloc  = 0
   nlocrec = 0
   if (use_pmecore) then
      nprocloc = ndir
      rankloc  = rank_bis
   else
      nprocloc = nproc
      rankloc  = rank
   end if
!
   nneig_recep = 0
   pneig_recep = 0
   nbig_recep = 0
   pbig_recep = 0
   nbigshort_recep = 0
   pbigshort_recep = 0
!
   allocate (abegproctemp(nproc))
   allocate (aendproctemp(nproc))
   allocate (bbegproctemp(nproc))
   allocate (bendproctemp(nproc))
   allocate (cbegproctemp(nproc))
   allocate (cendproctemp(nproc))
   abegproc = 0d0
   bbegproc = 0d0
   cbegproc = 0d0
   abegproctemp = 0d0
   bbegproctemp = 0d0
   cbegproctemp = 0d0
   aendproc = 0d0
   bendproc = 0d0
   cendproc = 0d0
   aendproctemp = 0d0
   bendproctemp = 0d0
   cendproctemp = 0d0
   repart = -1
   domlen = 0
   glob = 0
   loc = 0
   nheld = 0
   bhalo_ok = .false.
   globrec = 0
   locrec = 0
   nlocrec2 = 0
!
!     get the number of subdivision along each axis for dd
!
   call ddnumber(nprocloc,0)
!
   na_box = xbox/nxdd
   nb_box = ybox/nydd
   nc_box = zbox/nzdd
   amin = -xbox2
   amax = xbox2
   bmin = -ybox2
   bmax = ybox2
   cmin = -zbox2
   cmax = zbox2
   do i = 0, nxdd-1
      abegproctemp(i+1) = -xbox2 + i*na_box
      aendproctemp(i+1) = -xbox2 + (i+1)*na_box
   end do
   do i = 0, nydd-1
      bbegproctemp(i+1) = -ybox2 + i*nb_box
      bendproctemp(i+1) = -ybox2 + (i+1)*nb_box
   end do
   do i = 0, nzdd-1
      cbegproctemp(i+1) = -zbox2 + i*nc_box
      cendproctemp(i+1) = -zbox2 + (i+1)*nc_box
   end do
!
!     assign processes
!
   do k = 1, nzdd
      do j = 1, nydd
         do i = 1, nxdd
            iproc = (k-1)*nydd*nxdd+(j-1)*nxdd+i
            abegproc(iproc) = abegproctemp(i)
            aendproc(iproc) = aendproctemp(i)
            bbegproc(iproc) = bbegproctemp(j)
            bendproc(iproc) = bendproctemp(j)
            cbegproc(iproc) = cbegproctemp(k)
            cendproc(iproc) = cendproctemp(k)
         end do
      end do
   end do
!
!     count number of particules per domain
!
   domlen = 0
   do i = 1, n
      xr = x(i)
      yr = y(i)
      zr = z(i)
!
!       get fractional coordinates
!
      call ctfvec(xr,yr,zr,ar,br,cr)
!
!       put particle in unit cell
!
      call imagefrac(ar,br,cr)
      if (abs(ar-xbox2).lt.eps1) ar = ar-eps2
      if (abs(br-ybox2).lt.eps1) br = br-eps2
      if (abs(cr-zbox2).lt.eps1) cr = cr-eps2
      n_ar = int((ar+xbox2)/na_box)
      n_br = int((br+ybox2)/nb_box)
      n_cr = int((cr+zbox2)/nc_box)
      iproc = n_ar + n_br*nxdd + n_cr*nydd*nxdd
      repart(i) = iproc
      domlen(repart(i)+1) = domlen(repart(i)+1) + 1
   end do
!
! get distance between consecutive planes (parallel to unit cell) corresponding
! to cells
!
a(1) = lvec(1,1)
a(2) = lvec(1,2)
a(3) = lvec(1,3)
b(1) = lvec(2,1)
b(2) = lvec(2,2)
b(3) = lvec(2,3)
c(1) = lvec(3,1)
c(2) = lvec(3,2)
c(3) = lvec(3,3)
!lena = abs(amax-amin)
nn(1) = b(2)*c(3)-b(3)*c(2)
nn(2) = b(3)*c(1)-b(1)*c(3)
nn(3) = b(1)*c(2)-b(2)*c(1)
nnorm = sqrt(nn(1)**2+nn(2)**2+nn(3)**2)
nn(1) = nn(1)/nnorm
nn(2) = nn(2)/nnorm
nn(3) = nn(3)/nnorm
o(1) = 1d0
o(2) = 0d0
o(3) = 0d0
call ftcvec(o(1),o(2),o(3),pp(1),pp(2),pp(3))
scala = abs(nn(1)*pp(1)+nn(2)*pp(2)+nn(3)*pp(3))
na_cell = na_box
nn(1) = a(2)*c(3)-a(3)*c(2)
nn(2) = a(3)*c(1)-a(1)*c(3)
nn(3) = a(1)*c(2)-a(2)*c(1)
nnorm = sqrt(nn(1)**2+nn(2)**2+nn(3)**2)
nn(1) = nn(1)/nnorm
nn(2) = nn(2)/nnorm
nn(3) = nn(3)/nnorm
o(1) = 0d0
o(2) = 1d0
o(3) = 0d0
call ftcvec(o(1),o(2),o(3),pp(1),pp(2),pp(3))
scalb = abs(nn(1)*pp(1)+nn(2)*pp(2)+nn(3)*pp(3))
nb_cell = nb_box
nn(1) = a(2)*b(3)-a(3)*b(2)
nn(2) = a(3)*b(1)-a(1)*b(3)
nn(3) = a(1)*b(2)-a(2)*b(1)
nnorm = sqrt(nn(1)**2+nn(2)**2+nn(3)**2)
nn(1) = nn(1)/nnorm
nn(2) = nn(2)/nnorm
nn(3) = nn(3)/nnorm
o(1) = 0d0
o(2) = 0d0
o(3) = 1d0
call ftcvec(o(1),o(2),o(3),pp(1),pp(2),pp(3))
scalc = abs(nn(1)*pp(1)+nn(2)*pp(2)+nn(3)*pp(3))
nc_cell = nc_box
!
!     list cutoffs with some margin (because of torques): van der Waals
!     and dispersion, electrostatics (with Ewald, the charges and the
!     multipoles have the same cutoff), repulsion and charge transfer
!
   vbuf = sqrt(vbuf2)+2.0d0
   mbuf = sqrt(mbuf2)+2.0d0
   vshortbuf = sqrt(vshortbuf2)+2.0d0
   mshortbuf = sqrt(mshortbuf2)+2.0d0
   if (use_disp) then
      vbuf = max(vbuf,sqrt(dbuf2)+2.0d0)
      vshortbuf = max(vshortbuf,sqrt(dshortbuf2)+2.0d0)
   end if
   neigbuf = 2.0d0!lbuffer
!
!     get maximum cutoff value
!
   bigbuf = max(mbuf,vbuf,ddcut)
   bigshortbuf = max(mshortbuf,vshortbuf,ddcut)
!
! how many cells do we need as neighbours in each direction and for each cutoff
!
! coordinates of "cells" in fractional space
!
!   get neighbouring processes
!
   nbig_recep = 0
   pbig_recep = 0
   nbig_send = 0
   pbig_send = 0

   n_recep2 = 0
   p_recep2 = 0
   n_send2 = 0
   p_send2 = 0

   n_recep1 = 0
   p_recep1 = 0
   n_send1 = 0
   p_send1 = 0

   nneig_recep = 0
   pneig_recep = 0
   nneig_send = 0
   pneig_send = 0

   n_recepshort1 = 0
   p_recepshort1 = 0
   n_sendshort1 = 0
   p_sendshort1 = 0

   n_recepshort2 = 0
   p_recepshort2 = 0
   n_sendshort2 = 0
   p_sendshort2 = 0

   nbigshort_recep = 0
   pbigshort_recep = 0
   nbigshort_send = 0
   pbigshort_send = 0
  
   if ((use_pmecore).and.(rank.le.ndir-1)) then
      nloc = domlen(rankloc+1)
!
!       check for low atom number in each atom for 'extreme' parallelism
!
      if ((nloc.lt.10).and.(nproc.gt.32)) then
         write(iout,1000) rank
      end if
   else if ((use_pmecore).and.(rank.gt.ndir-1)) then
      nloc = 0
   else
      nloc = domlen(rankloc+1)
!
!       check for low atom number in each atom for 'extreme' parallelism
!
      if ((nloc.lt.10).and.(nproc.gt.32)) then
         write(iout,1000) rank
      end if
   end if

   if ((use_pmecore).and.(rank.gt.ndir-1)) then
      goto 180
   end if

   n_abeg = int((0.5*(abegproc(rank+1)+aendproc(rank+1))+xbox2)/na_box)
   n_bbeg = int((0.5*(bbegproc(rank+1)+bendproc(rank+1))+ybox2)/nb_box)
   n_cbeg = int((0.5*(cbegproc(rank+1)+cendproc(rank+1))+zbox2)/nc_box)

!
!   neighboring processes: bigbuf
!
na_buf = ceiling(bigbuf*nxdd/(2d0*scala*xbox))
nb_buf = ceiling(bigbuf*nydd/(2d0*scalb*ybox))
nc_buf = ceiling(bigbuf*nzdd/(2d0*scalc*zbox))

   do p = -na_buf,na_buf
     do q = -nb_buf,nb_buf
        do r = -nc_buf,nc_buf
         if ((p.eq.0).and.(q.eq.0).and.(r.eq.0)) goto 10
         tempa = modulo(n_abeg+p,nxdd)
         tempb = modulo(n_bbeg+q,nydd)
         tempc = modulo(n_cbeg+r,nzdd)
         proc = tempa + tempb*nxdd + tempc*nydd*nxdd
         if (proc.eq.rank) goto 10
         do i = 1, nbig_recep
           if (proc.eq.pbig_recep(i)) goto 10
         end do
         nbig_recep = nbig_recep+1
         pbig_recep(nbig_recep) = proc
 10      continue 
       end do
     end do
   end do
!
!   neighboring processes: mbuf
!
na_buf = ceiling(mbuf*nxdd/(2d0*scala*xbox))
nb_buf = ceiling(mbuf*nydd/(2d0*scalb*ybox))
nc_buf = ceiling(mbuf*nzdd/(2d0*scalc*zbox))

   do p = -na_buf,na_buf
     do q = -nb_buf,nb_buf
        do r = -nc_buf,nc_buf
         if ((p.eq.0).and.(q.eq.0).and.(r.eq.0)) goto 20
         tempa = modulo(n_abeg+p,nxdd)
         tempb = modulo(n_bbeg+q,nydd)
         tempc = modulo(n_cbeg+r,nzdd)
         proc = tempa + tempb*nxdd + tempc*nydd*nxdd
         if (proc.eq.rank) goto 20
         do i = 1, n_recep1
           if (proc.eq.p_recep1(i)) goto 20
         end do
         n_recep1 = n_recep1+1
         p_recep1(n_recep1) = proc
 20      continue 
       end do
     end do
   end do
!
!   neighboring processes: vbuf
!
na_buf = ceiling(vbuf*nxdd/(2d0*scala*xbox))
nb_buf = ceiling(vbuf*nydd/(2d0*scalb*ybox))
nc_buf = ceiling(vbuf*nzdd/(2d0*scalc*zbox))

   do p = -na_buf,na_buf
     do q = -nb_buf,nb_buf
        do r = -nc_buf,nc_buf
         if ((p.eq.0).and.(q.eq.0).and.(r.eq.0)) goto 30
         tempa = modulo(n_abeg+p,nxdd)
         tempb = modulo(n_bbeg+q,nydd)
         tempc = modulo(n_cbeg+r,nzdd)
         proc = tempa + tempb*nxdd + tempc*nydd*nxdd
         if (proc.eq.rank) goto 30
         do i = 1, n_recep2
           if (proc.eq.p_recep2(i)) goto 30
         end do
         n_recep2 = n_recep2+1
         p_recep2(n_recep2) = proc
 30      continue 
       end do
     end do
   end do
!
!   neighboring processes: mshortbuf
!
na_buf = ceiling(mshortbuf*nxdd/(2d0*scala*xbox))
nb_buf = ceiling(mshortbuf*nydd/(2d0*scalb*ybox))
nc_buf = ceiling(mshortbuf*nzdd/(2d0*scalc*zbox))

   do p = -na_buf,na_buf
     do q = -nb_buf,nb_buf
        do r = -nc_buf,nc_buf
         if ((p.eq.0).and.(q.eq.0).and.(r.eq.0)) goto 40
         tempa = modulo(n_abeg+p,nxdd)
         tempb = modulo(n_bbeg+q,nydd)
         tempc = modulo(n_cbeg+r,nzdd)
         proc = tempa + tempb*nxdd + tempc*nydd*nxdd
         if (proc.eq.rank) goto 40
         do i = 1, n_recepshort1
           if (proc.eq.p_recepshort1(i)) goto 40
         end do
         n_recepshort1 = n_recepshort1+1
         p_recepshort1(n_recepshort1) = proc
 40      continue 
       end do
     end do
   end do
!
!   neighboring processes: vshortbuf
!
na_buf = ceiling(vshortbuf*nxdd/(2d0*scala*xbox))
nb_buf = ceiling(vshortbuf*nydd/(2d0*scalb*ybox))
nc_buf = ceiling(vshortbuf*nzdd/(2d0*scalc*zbox))

   do p = -na_buf,na_buf
     do q = -nb_buf,nb_buf
        do r = -nc_buf,nc_buf
         if ((p.eq.0).and.(q.eq.0).and.(r.eq.0)) goto 50
         tempa = modulo(n_abeg+p,nxdd)
         tempb = modulo(n_bbeg+q,nydd)
         tempc = modulo(n_cbeg+r,nzdd)
         proc = tempa + tempb*nxdd + tempc*nydd*nxdd
         if (proc.eq.rank) goto 50
         do i = 1, n_recepshort2
           if (proc.eq.p_recepshort2(i)) goto 50
         end do
         n_recepshort2 = n_recepshort2+1
         p_recepshort2(n_recepshort2) = proc
 50      continue 
       end do
     end do
   end do
!
!   neighboring processes: bigshortbuf
!
na_buf = ceiling(bigshortbuf*nxdd/(2d0*scala*xbox))
nb_buf = ceiling(bigshortbuf*nydd/(2d0*scalb*ybox))
nc_buf = ceiling(bigshortbuf*nzdd/(2d0*scalc*zbox))

   do p = -na_buf,na_buf
     do q = -nb_buf,nb_buf
        do r = -nc_buf,nc_buf
         if ((p.eq.0).and.(q.eq.0).and.(r.eq.0)) goto 60
         tempa = modulo(n_abeg+p,nxdd)
         tempb = modulo(n_bbeg+q,nydd)
         tempc = modulo(n_cbeg+r,nzdd)
         proc = tempa + tempb*nxdd + tempc*nydd*nxdd
         if (proc.eq.rank) goto 60
         do i = 1, nbigshort_recep
           if (proc.eq.pbigshort_recep(i)) goto 60
         end do
         nbigshort_recep = nbigshort_recep+1
         pbigshort_recep(nbigshort_recep) = proc
 60      continue 
       end do
     end do
   end do
!
!   neighboring processes: neigbuf
!
na_buf = ceiling(neigbuf*nxdd/(2d0*scala*xbox))
nb_buf = ceiling(neigbuf*nydd/(2d0*scalb*ybox))
nc_buf = ceiling(neigbuf*nzdd/(2d0*scalc*zbox))

   do p = -na_buf,na_buf
     do q = -nb_buf,nb_buf
        do r = -nc_buf,nc_buf
         if ((p.eq.0).and.(q.eq.0).and.(r.eq.0)) goto 70
         tempa = modulo(n_abeg+p,nxdd)
         tempb = modulo(n_bbeg+q,nydd)
         tempc = modulo(n_cbeg+r,nzdd)
         proc = tempa + tempb*nxdd + tempc*nydd*nxdd
         if (proc.eq.rank) goto 70
         do i = 1, nneig_recep
           if (proc.eq.pneig_recep(i)) goto 70
         end do
         nneig_recep = nneig_recep+1
         pneig_recep(nneig_recep) = proc
 70      continue 
       end do
     end do
   end do

   n_send1 = 0
!
   do iproc = 0, nprocloc-1
      if (iproc.ne.rankloc) then
         do i = 1, n_recep1
            if (p_recep1(i).eq.iproc) then
               n_send1 = n_send1 + 1
               p_send1(n_send1) = iproc
            end if
         end do
      end if
   end do
!
!     get the processes to send data to
!
   n_send2 = 0
!
   do iproc = 0, nprocloc-1
      if (iproc.ne.rankloc) then
         do i = 1, n_recep2
            if (p_recep2(i).eq.iproc) then
               n_send2 = n_send2 + 1
               p_send2(n_send2) = iproc
            end if
         end do
      end if
   end do
!
!     get the processes to send data to
!
   nbig_send = 0
!
   do iproc = 0, nprocloc-1
      if (iproc.ne.rankloc) then
         do i = 1, nbig_recep
            if (pbig_recep(i).eq.iproc) then
               nbig_send = nbig_send + 1
               pbig_send(nbig_send) = iproc
            end if
         end do
      end if
   end do
!
   n_sendshort1 = 0
!
   do iproc = 0, nprocloc-1
      if (iproc.ne.rankloc) then
         do i = 1, n_recepshort1
            if (p_recepshort1(i).eq.iproc) then
               n_sendshort1 = n_sendshort1 + 1
               p_sendshort1(n_sendshort1) = iproc
            end if
         end do
      end if
   end do
!
!     get the processes to send data to
!
   n_sendshort2 = 0
!
   do iproc = 0, nprocloc-1
      if (iproc.ne.rankloc) then
         do i = 1, n_recepshort2
            if (p_recepshort2(i).eq.iproc) then
               n_sendshort2 = n_sendshort2 + 1
               p_sendshort2(n_sendshort2) = iproc
            end if
         end do
      end if
   end do
!
!     get the processes to send data to
!
   nbigshort_send = 0
!
   do iproc = 0, nprocloc-1
      if (iproc.ne.rankloc) then
         do i = 1, nbigshort_recep
            if (pbigshort_recep(i).eq.iproc) then
               nbigshort_send = nbigshort_send + 1
               pbigshort_send(nbigshort_send) = iproc
            end if
         end do
      end if
   end do
!
   nneig_send = 0
!
   do iproc = 0, nprocloc-1
      if (iproc.ne.rankloc) then
         do i = 1, nneig_recep
            if (pneig_recep(i).eq.iproc) then
               nneig_send = nneig_send + 1
               pneig_send(nneig_send) = iproc
            end if
         end do
      end if
   end do
!if (rank.eq.0) then
!      write(*,*) 'nbigshort_send = ',nbigshort_send
!      write(*,*) 'nbig_send = ',nbig_send
!      write(*,*) 'n_sendshort1 = ',n_sendshort1
!      write(*,*) 'n_send1 = ',n_send1
!      write(*,*) 'n_sendshort2 = ',n_sendshort2
!      write(*,*) 'n_send2 = ',n_send2
!end if
!
180 call orderbuffer(.true.)
    
   deallocate (abegproctemp)
   deallocate (aendproctemp)
   deallocate (bbegproctemp)
   deallocate (bendproctemp)
   deallocate (cbegproctemp)
   deallocate (cendproctemp)
   return
end
!
!
!> @brief Whether an interaction between two particles has to be computed
!> within the current domain (half cell method, Newton's third law).
!>
!> The pair is kept when the minimum image of the vector from j to i
!> points towards negative x (then y, then z on ties).
!> @param[in] xi x coordinate of particle i (Angstrom)
!> @param[in] yi y coordinate of particle i (Angstrom)
!> @param[in] zi z coordinate of particle i (Angstrom)
!> @param[in] xj x coordinate of particle j (Angstrom)
!> @param[in] yj y coordinate of particle j (Angstrom)
!> @param[in] zj z coordinate of particle j (Angstrom)
!> @param[out] docompute true if the interaction is computed here
!> @ingroup parallel
subroutine halfcell(xi,yi,zi,xj,yj,zj,docompute)
   use bound
   implicit none
   real*8 xr,yr,zr
   real*8 xi,yi,zi
   real*8 xj,yj,zj
   logical docompute
!
   docompute = .false.
!
   xr = xi - xj
   yr = yi - yj
   zr = zi - zj
   if (use_bounds) call image(xr,yr,zr)
   if (xr.lt.0.0d0) then
      docompute = .true.
   else if ((xr.eq.0.0d0).and.(yr.lt.0.0d0)) then
      docompute = .true.
   else if ((xr.eq.0.0d0).and.(yr.eq.0.0d0).and.&
   &(zr.lt.0.0d0)) then
      docompute = .true.
   end if
   return
end
!
!> @brief Domain whose part of the box holds a point, numbered as the direct
!> space processes (as in reassign).
!> @param[in] xr x coordinate of the point (Angstrom)
!> @param[in] yr y coordinate of the point (Angstrom)
!> @param[in] zr z coordinate of the point (Angstrom)
!> @return domain number, from 0
!> @ingroup parallel
integer function domainof(xr,yr,zr)
   use boxes
   use domdec
   implicit none
   real*8 xr,yr,zr
   real*8 ar,br,cr
   integer ia,ib,ic
   real*8, parameter :: eps1 = 1.0d-10, eps2 = 1.0d-8
!
   call ctfvec(xr,yr,zr,ar,br,cr)
   call imagefrac(ar,br,cr)
   if (abs(ar-xbox2).lt.eps1) ar = ar-eps2
   if (abs(br-ybox2).lt.eps1) br = br-eps2
   if (abs(cr-zbox2).lt.eps1) cr = cr-eps2
   ia = min(nxdd-1,max(0,int((ar+xbox2)*nxdd/xbox)))
   ib = min(nydd-1,max(0,int((br+ybox2)*nydd/ybox)))
   ic = min(nzdd-1,max(0,int((cr+zbox2)*nzdd/zbox)))
   domainof = ia + ib*nxdd + ic*nydd*nxdd
end
!
!> @brief Whether a point is in the domain of the current process.
!>
!> Always false for the reciprocal space processes (use_pmecore).
!> @param[in] xr x coordinate of the point (Angstrom)
!> @param[in] yr y coordinate of the point (Angstrom)
!> @param[in] zr z coordinate of the point (Angstrom)
!> @return true if the point is in the domain of this process
!> @ingroup parallel
logical function indomain(xr,yr,zr)
   use domdec
   use potent, only: use_pmecore
   implicit none
   real*8 xr,yr,zr
   integer domainof
!
   if (use_pmecore) then
      indomain = rank.lt.ndir
      if (indomain) indomain = domainof(xr,yr,zr).eq.rank_bis
   else
      indomain = domainof(xr,yr,zr).eq.rank
   end if
end
!
!> @brief Whether an interaction between two particles has to be computed
!> within the current domain (midpoint method).
!>
!> The pair belongs to the domain holding the midpoint of the minimum
!> image of the pair.
!> @param[in] xi x coordinate of particle i (Angstrom)
!> @param[in] yi y coordinate of particle i (Angstrom)
!> @param[in] zi z coordinate of particle i (Angstrom)
!> @param[in] xk x coordinate of particle k (Angstrom)
!> @param[in] yk y coordinate of particle k (Angstrom)
!> @param[in] zk z coordinate of particle k (Angstrom)
!> @param[out] docompute true if the interaction is computed here
!> @ingroup parallel
subroutine midpoint(xi,yi,zi,xk,yk,zk,docompute)
   use cell
   use domdec
   implicit none
   real*8 xi,yi,zi
   real*8 xk,yk,zk
   real*8 xr,yr,zr
   real*8 xrmid,yrmid,zrmid
   real*8 eps1,eps2
   logical docompute
   logical indomain
!
   eps1 = 10d-10
   eps2 = 10d-8
   docompute = .false.
!
!      call image(xi,yi,zi)
!      call image(xk,yk,zk)
   xr = xi - xk
   yr = yi - yk
   zr = zi - zk
   call image(xr,yr,zr)
!
!     definition of the middle point between i and k atoms
!
   xrmid = xk + xr/2
   yrmid = yk + yr/2
   zrmid = zk + zr/2
   call image(xrmid,yrmid,zrmid)
   docompute = indomain(xrmid,yrmid,zrmid)
   return
end
!
!> @brief Builds the linked cells for a given cutoff (cell-list method) and
!> the atoms that are rows of the neighbor lists (nlocnl, ineignl).
!>
!> The box is cut into cells of about a third of the cutoff (ncella,
!> ncellb, ncellc, cellwa, cellwb, cellwc); the nbloc local atoms are
!> sorted into them (repartcell, cell_len, bufbegcell, indcell). When
!> init, the cells of the domain and two cells around it are listed in
!> lcell_nl. The atoms of these cells within half the largest list cutoff
!> plus 1 Angstrom of the domain, along each axis, are kept in ineignl.
!> @param[in] cut cutoff (Angstrom)
!> @param[in] nrecep number of neighboring processes (not used)
!> @param[in] precep list of neighboring processes (not used)
!> @param[in] init rebuild the list of cells lcell_nl
!> @ingroup neighbors
subroutine ddbuild(cut,nrecep,precep,init)
use atoms
use boxes
use cutoff
use domdec
use iounit
use neigh
use potent
use mpi
implicit none
integer i,j,k,l,iglob,iloc,count
integer p,q,r
integer :: nrecep
integer, dimension(nproc) :: precep
integer ncell,icell,jcell,ncelltemp
integer, allocatable :: indcelltemp(:),mark(:)
integer na,nb,nc
integer n_xr,n_yr,n_zr
integer n_amin,n_bmin,n_cmin
integer n_amax,n_bmax,n_cmax
integer tempx,tempy,tempz
integer imin,imax,jmin,jmax,kmin,kmax
integer itemp,jtemp,ktemp
real*8 lena_cell,lenb_cell,lenc_cell
real*8 eps1,eps2,eps3
real*8 cut
real*8 amin,amax,bmin,bmax,cmin,cmax
real*8 xr,yr,zr,ar,br,cr
real*8 lena
real*8 lenb
real*8 lenc
real*8 halfw,dfr,fr(3),dcen(3),dhalf(3),dlen(3),dscal(3)
logical init,testdist,keep


eps1 = 10d-10
eps2 = 10d-8
eps3 = 10d-5

!
amin = -xbox2
amax =  xbox2
bmin = -ybox2
bmax =  ybox2
cmin = -zbox2
cmax =  zbox2

lena = abs(amax-amin)
lenb = abs(bmax-bmin)
lenc = abs(cmax-cmin)

na = max(1,int(3d0*lena*scala/(cut)))
nb = max(1,int(3d0*lenb*scalb/(cut)))
nc = max(1,int(3d0*lenc*scalc/(cut)))
!write(*,*) 'rank = ',rank,'na = ',na,'nb = ',nb,'nc = ',nc
!write(*,*) 'rank = ',rank,'lena = ',lena,amin,amax
!write(*,*) 'rank = ',rank,'nbig_recep = ',nbig_recep

lena_cell = lena/na
lenb_cell = lenb/nb
lenc_cell = lenc/nc


ncell = na*nb*nc
!
!     the grid and the cell widths across each axis, for the list builders
!
ncella = na
ncellb = nb
ncellc = nc
cellwa = lena_cell*scala
cellwb = lenb_cell*scalb
cellwc = lenc_cell*scalc

!write(*,*) 'ncell = ',ncell
!write(*,*) 'na_cut = ',na_cut,'nb_cut = ',nb_cut,'nc_cut = ',nc_cut
!write(*,*) 'scala = ',scala,'scalb = ',scalb,'scalc = ',scalc
!end if
if (allocated(cell_len)) deallocate (cell_len)
allocate (cell_len(ncell))
cell_len = 0
!
!  repartcell and indcell are written and read for the atoms of the
!  domain and its halo only: they are kept between calls, without a
!  reset over all the atoms
!
if (allocated(repartcell)) then
   if (size(repartcell).ne.n) deallocate (repartcell)
end if
if (.not.allocated(repartcell)) allocate (repartcell(n))
if (allocated(indcell)) then
   if (size(indcell).ne.n) deallocate (indcell)
end if
if (.not.allocated(indcell)) allocate (indcell(n))
if (allocated(bufbegcell)) deallocate (bufbegcell)
allocate (bufbegcell(ncell))
allocate (indcelltemp(nbloc))

if (init) then
if (allocated(lcell_nl)) deallocate(lcell_nl)
allocate(lcell_nl(ncell))
lcell_nl = 0



ar = abegproc(rank+1)
br = bbegproc(rank+1)
cr = cbegproc(rank+1)
n_amin = int((ar+xbox2)/lena_cell)
n_bmin = int((br+ybox2)/lenb_cell)
n_cmin = int((cr+zbox2)/lenc_cell)

ar = aendproc(rank+1)
br = bendproc(rank+1)
cr = cendproc(rank+1)
n_amax = int((ar+xbox2)/lena_cell)
n_bmax = int((br+ybox2)/lenb_cell)
n_cmax = int((cr+zbox2)/lenc_cell)

!
! ok if distance between cells below list-buffer
testdist = (cut/3d0.ge.lbuffer)
if (.not.testdist) then
  if (rank.eq.0) write(iout,*) 'warning: margin taken for domain decomposition too small, cutoff divided by 3 has to be greater than list-buffer'
end if
!
imin = n_amin-2
imax = n_amax+2
jmin = n_bmin-2
jmax = n_bmax+2
kmin = n_cmin-2
kmax = n_cmax+2

ncell_nl = 0
lcell_nl = 0
!
!     mark(icell) flags the cells already listed, so that each cell is
!     listed once without searching the list
!
allocate (mark(ncell))
mark = 0

do k = kmin,kmax
  do j = jmin,jmax
    do i = imin,imax
      itemp = modulo(i,na)
      jtemp = modulo(j,nb)
      ktemp = modulo(k,nc)
      icell = ktemp*nb*na+jtemp*na+itemp+1
      if (mark(icell).ne.0) cycle
      mark(icell) = 1
      ncell_nl = ncell_nl+1
      lcell_nl(ncell_nl) = icell
    end do
  end do
end do
mark = 0
!write(*,*) 'ncell_nl = ',ncell_nl

!
!



end if


do i = 1, nbloc
  iglob = glob(i)
  xr = x(iglob)
  yr = y(iglob)
  zr = z(iglob)
!
!       get fractional coordinates
!
  call ctfvec(xr,yr,zr,ar,br,cr)
!
!       put particle in unit cell
!
  call imagefrac(ar,br,cr)

  if (abs(ar-xbox2).lt.eps1) ar = ar-eps2
  if (abs(br-ybox2).lt.eps1) br = br-eps2
  if (abs(cr-zbox2).lt.eps1) cr = cr-eps2

  n_xr = int((ar+xbox2)/lena_cell)
  n_yr = int((br+ybox2)/lenb_cell)
  n_zr = int((cr+zbox2)/lenc_cell)
  icell = n_xr + n_yr*na + n_zr*nb*na+1
  repartcell(iglob) = icell
  cell_len(icell) = cell_len(icell) + 1
  indcelltemp(i) = cell_len(icell)
end do
!
bufbegcell = 0
bufbegcell(1) = 1
count = cell_len(1)
do icell = 2, ncell
   if (cell_len(icell).ne.0) then
      bufbegcell(icell) = count + 1
   else
      bufbegcell(icell) = 1
   end if
   count = count + cell_len(icell)
end do

do i = 1, nbloc
   iglob = glob(i)
   icell = repartcell(iglob)
   iloc  = bufbegcell(icell) + indcelltemp(i) - 1
   indcell(iloc) = iglob
end do
!
!  filter out "nlocnl" atoms: the rows of the neighbour lists. A pair is
!  kept by the domain of its midpoint, so both its atoms lie within half
!  the list buffer of the domain; the atoms of the cells around it that
!  are further away, across some axis, are left out (1 A more for the
!  van der Waals sites, taken at their reduced positions)
!
if (.not.allocated(ineignl)) allocate (ineignl(n))

halfw = 0d0
if (use_mlist .or. use_shortmlist) halfw = max(halfw,mbuf2)
if (use_vlist .or. use_shortvlist) halfw = max(halfw,vbuf2)
if (use_clist .or. use_shortclist) halfw = max(halfw,cbuf2)
if (use_dlist .or. use_shortdlist) halfw = max(halfw,dbuf2)
halfw = 0.5d0*sqrt(halfw) + 1d0
dcen(1) = 0.5d0*(abegproc(rank+1)+aendproc(rank+1))
dcen(2) = 0.5d0*(bbegproc(rank+1)+bendproc(rank+1))
dcen(3) = 0.5d0*(cbegproc(rank+1)+cendproc(rank+1))
dhalf(1) = 0.5d0*abs(aendproc(rank+1)-abegproc(rank+1))
dhalf(2) = 0.5d0*abs(bendproc(rank+1)-bbegproc(rank+1))
dhalf(3) = 0.5d0*abs(cendproc(rank+1)-cbegproc(rank+1))
dlen(1) = lena
dlen(2) = lenb
dlen(3) = lenc
dscal(1) = scala
dscal(2) = scalb
dscal(3) = scalc

nlocnl = 0
do icell = 1, ncell_nl 
  jcell = lcell_nl(icell)
  do i = 1, cell_len(jcell)
    iloc = bufbegcell(jcell) + i - 1
    iglob = indcell(iloc)
    call ctfvec(x(iglob),y(iglob),z(iglob),fr(1),fr(2),fr(3))
    keep = .true.
    do l = 1, 3
      dfr = fr(l) - dcen(l)
      dfr = dfr - dlen(l)*anint(dfr/dlen(l))
      if ((abs(dfr)-dhalf(l))*dscal(l) .gt. halfw) keep = .false.
    end do
    if (.not.keep) cycle
    nlocnl = nlocnl + 1
    ineignl(nlocnl) = iglob
  end do
end do
!write(*,*) 'rank = ',rank,'nlocnl = ',nlocnl
!
deallocate (indcelltemp)
if (allocated(mark)) deallocate (mark)

return
end
!
!> @brief Whether an interaction between two particles has to be computed
!> within the current domain (midpoint method), also returning the minimum
!> image of the distance vector.
!> @param[in] xi x coordinate of particle i (Angstrom)
!> @param[in] yi y coordinate of particle i (Angstrom)
!> @param[in] zi z coordinate of particle i (Angstrom)
!> @param[in] xk x coordinate of particle k (Angstrom)
!> @param[in] yk y coordinate of particle k (Angstrom)
!> @param[in] zk z coordinate of particle k (Angstrom)
!> @param[out] xr x component of the minimum image of i - k (Angstrom)
!> @param[out] yr y component of the minimum image of i - k (Angstrom)
!> @param[out] zr z component of the minimum image of i - k (Angstrom)
!> @param[out] docompute true if the interaction is computed here
!> @ingroup parallel
subroutine midpointimage(xi,yi,zi,xk,yk,zk,xr,yr,zr,docompute)
   use cell
   use domdec
   implicit none
   real*8 xi,yi,zi
   real*8 xk,yk,zk
   real*8 xr,yr,zr
   real*8 xrmid,yrmid,zrmid
   real*8 eps1,eps2
   logical docompute
   logical indomain
   eps1 = 10d-10
   eps2 = 10d-8
!
   docompute = .false.
!
   xr = xi - xk
   yr = yi - yk
   zr = zi - zk
   call image(xr,yr,zr)
!
!     definition of the middle point between i and k atoms
!
   xrmid = xk + xr/2
   yrmid = yk + yr/2
   zrmid = zk + zr/2
   call image(xrmid,yrmid,zrmid)
   docompute = indomain(xrmid,yrmid,zrmid)
   return
end
!
!> @brief Whether an interaction between a group of particles has to be
!> computed within the current domain (midpoint method, Newton's third law).
!>
!> The group belongs to the domain holding the centroid of the minimum
!> images of the particles relative to the first one.
!> @param[in,out] pos coordinates of the particles (Angstrom), put back in
!>                    the box on exit
!> @param[in] nb number of particles
!> @param[out] docompute true if the interaction is computed here
!> @ingroup parallel
subroutine midpointgroup(pos,nb,docompute)
   use domdec
   implicit none
   integer nb,i
   real*8 pos(3,nb),posdir(3,nb)
   real*8 xrmid,yrmid,zrmid
   logical docompute
   logical indomain
!
   docompute = .false.

   do i = 1, nb
      call image(pos(1,i),pos(2,i),pos(3,i))
   end do
   do i = 2, nb
      posdir(1,i) = pos(1,i) - pos(1,1)
      posdir(2,i) = pos(2,i) - pos(2,1)
      posdir(3,i) = pos(3,i) - pos(3,1)
      call image(posdir(1,i),posdir(2,i),posdir(3,i))
   end do
!
!     definition of the middle point between all the atoms
!
   xrmid = pos(1,1)
   yrmid = pos(2,1)
   zrmid = pos(3,1)
   do i = 2, nb
      xrmid = xrmid + posdir(1,i)/nb
      yrmid = yrmid + posdir(2,i)/nb
      zrmid = zrmid + posdir(3,i)/nb
   end do
!
   call image(xrmid,yrmid,zrmid)
   docompute = indomain(xrmid,yrmid,zrmid)
   return
end

!> @brief Updates the domain decomposition after an isotropic rescaling of
!> the box by the barostat.
!> @param[in] scaleiso scaling factor, the same along each axis
!> @param[in] istep current step
!> @ingroup parallel
subroutine ddpme3dnpt(scaleiso,istep)
   real*8 scaleiso
   integer istep
   real*8 scale(3)

   scale(:)=scaleiso
   call ddpme3dnptaniso(scale,istep)

end subroutine ddpme3dnpt

!> @brief Updates the domain decomposition after a rescaling of the box by
!> the barostat.
!>
!> Scales the domain bounds (abegproc, aendproc, ...); at the steps where
!> the neighbor lists are rebuilt (multiples of ineigup), also rebuilds the
!> lists of neighboring processes as in ddpme3d and calls orderbuffer and
!> orderbufferrec.
!> @param[in] scale scaling factors along the three axes
!> @param[in] istep current step
!> @ingroup parallel
subroutine ddpme3dnptaniso(scale,istep)
   use boxes
   use cutoff
   use domdec
   use neigh
   use potent
   use mpi
   implicit none
   integer nprocloc,rankloc,commloc,iproc
   integer i
   integer istep,modnl
   real*8 mbuf,vbuf,neigbuf,bigbuf
   real*8 mshortbuf,vshortbuf,bigshortbuf
   real*8 scale(3)
   integer n_abeg,n_bbeg,n_cbeg
   integer na_buf,nb_buf,nc_buf
   integer p,q,r
   integer proc,tempa,tempb,tempc
!c
   modnl = mod(istep,ineigup)
!c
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
   do iproc = 1, nprocloc
      abegproc(iproc) = scale(1)*abegproc(iproc)
      aendproc(iproc) = scale(1)*aendproc(iproc)
      bbegproc(iproc) = scale(2)*bbegproc(iproc)
      bendproc(iproc) = scale(2)*bendproc(iproc)
      cbegproc(iproc) = scale(3)*cbegproc(iproc)
      cendproc(iproc) = scale(3)*cendproc(iproc)
   end do
   if (modnl.ne.0) return
!
!     get the processes to receive data from
!
   nbig_recep = 0
   pbig_recep = 0
   nbig_send = 0
   pbig_send = 0

   n_recep2 = 0
   p_recep2 = 0
   n_send2 = 0
   p_send2 = 0

   n_recep1 = 0
   p_recep1 = 0
   n_send1 = 0
   p_send1 = 0

   nneig_recep = 0
   pneig_recep = 0
   nneig_send = 0
   pneig_send = 0

   n_recepshort1 = 0
   p_recepshort1 = 0
   n_sendshort1 = 0
   p_sendshort1 = 0

   n_recepshort2 = 0
   p_recepshort2 = 0
   n_sendshort2 = 0
   p_sendshort2 = 0

   nbigshort_recep = 0
   pbigshort_recep = 0
   nbigshort_send = 0
   pbigshort_send = 0

   if ((use_pmecore).and.(rank.gt.ndir-1)) then
      goto 80
   end if
!
!     list cutoffs with some margin (because of torques): van der Waals
!     and dispersion, electrostatics (with Ewald, the charges and the
!     multipoles have the same cutoff), repulsion and charge transfer
!
   vbuf = sqrt(vbuf2)+2.0d0
   mbuf = sqrt(mbuf2)+2.0d0
   vshortbuf = sqrt(vshortbuf2)+2.0d0
   mshortbuf = sqrt(mshortbuf2)+2.0d0
   if (use_disp) then
      vbuf = max(vbuf,sqrt(dbuf2)+2.0d0)
      vshortbuf = max(vshortbuf,sqrt(dshortbuf2)+2.0d0)
   end if
   neigbuf = 2.0d0!lbuffer
!
!     get maximum cutoff value
!
   bigbuf = max(mbuf,vbuf,ddcut)
   bigshortbuf = max(mshortbuf,vshortbuf,ddcut)
!!
!
!     grid coordinates of the domain from the rank (as assigned in
!     ddpme3d): na_box, nb_box and nc_box may still be those of the
!     previous box (set_box)
!
   n_abeg = mod(rank,nxdd)
   n_bbeg = mod(rank/nxdd,nydd)
   n_cbeg = rank/(nxdd*nydd)

!
!   neighboring processes: bigbuf
!
na_buf = ceiling(bigbuf*nxdd/(2d0*scala*xbox))
nb_buf = ceiling(bigbuf*nydd/(2d0*scalb*ybox))
nc_buf = ceiling(bigbuf*nzdd/(2d0*scalc*zbox))

   do p = -na_buf,na_buf
     do q = -nb_buf,nb_buf
        do r = -nc_buf,nc_buf
         if ((p.eq.0).and.(q.eq.0).and.(r.eq.0)) goto 10
         tempa = modulo(n_abeg+p,nxdd)
         tempb = modulo(n_bbeg+q,nydd)
         tempc = modulo(n_cbeg+r,nzdd)
         proc = tempa + tempb*nxdd + tempc*nydd*nxdd
         if (proc.eq.rank) goto 10
         do i = 1, nbig_recep
           if (proc.eq.pbig_recep(i)) goto 10
         end do
         nbig_recep = nbig_recep+1
         pbig_recep(nbig_recep) = proc
 10      continue 
       end do
     end do
   end do
!
!   neighboring processes: mbuf
!
na_buf = ceiling(mbuf*nxdd/(2d0*scala*xbox))
nb_buf = ceiling(mbuf*nydd/(2d0*scalb*ybox))
nc_buf = ceiling(mbuf*nzdd/(2d0*scalc*zbox))

   do p = -na_buf,na_buf
     do q = -nb_buf,nb_buf
        do r = -nc_buf,nc_buf
         if ((p.eq.0).and.(q.eq.0).and.(r.eq.0)) goto 20
         tempa = modulo(n_abeg+p,nxdd)
         tempb = modulo(n_bbeg+q,nydd)
         tempc = modulo(n_cbeg+r,nzdd)
         proc = tempa + tempb*nxdd + tempc*nydd*nxdd
         if (proc.eq.rank) goto 20
         do i = 1, n_recep1
           if (proc.eq.p_recep1(i)) goto 20
         end do
         n_recep1 = n_recep1+1
         p_recep1(n_recep1) = proc
 20      continue 
       end do
     end do
   end do
!
!   neighboring processes: vbuf
!
na_buf = ceiling(vbuf*nxdd/(2d0*scala*xbox))
nb_buf = ceiling(vbuf*nydd/(2d0*scalb*ybox))
nc_buf = ceiling(vbuf*nzdd/(2d0*scalc*zbox))

   do p = -na_buf,na_buf
     do q = -nb_buf,nb_buf
        do r = -nc_buf,nc_buf
         if ((p.eq.0).and.(q.eq.0).and.(r.eq.0)) goto 30
         tempa = modulo(n_abeg+p,nxdd)
         tempb = modulo(n_bbeg+q,nydd)
         tempc = modulo(n_cbeg+r,nzdd)
         proc = tempa + tempb*nxdd + tempc*nydd*nxdd
         if (proc.eq.rank) goto 30
         do i = 1, n_recep2
           if (proc.eq.p_recep2(i)) goto 30
         end do
         n_recep2 = n_recep2+1
         p_recep2(n_recep2) = proc
 30      continue 
       end do
     end do
   end do
!
!   neighboring processes: mshortbuf
!
na_buf = ceiling(mshortbuf*nxdd/(2d0*scala*xbox))
nb_buf = ceiling(mshortbuf*nydd/(2d0*scalb*ybox))
nc_buf = ceiling(mshortbuf*nzdd/(2d0*scalc*zbox))

   do p = -na_buf,na_buf
     do q = -nb_buf,nb_buf
        do r = -nc_buf,nc_buf
         if ((p.eq.0).and.(q.eq.0).and.(r.eq.0)) goto 40
         tempa = modulo(n_abeg+p,nxdd)
         tempb = modulo(n_bbeg+q,nydd)
         tempc = modulo(n_cbeg+r,nzdd)
         proc = tempa + tempb*nxdd + tempc*nydd*nxdd
         if (proc.eq.rank) goto 40
         do i = 1, n_recepshort1
           if (proc.eq.p_recepshort1(i)) goto 40
         end do
         n_recepshort1 = n_recepshort1+1
         p_recepshort1(n_recepshort1) = proc
 40      continue 
       end do
     end do
   end do
!
!   neighboring processes: vshortbuf
!
na_buf = ceiling(vshortbuf*nxdd/(2d0*scala*xbox))
nb_buf = ceiling(vshortbuf*nydd/(2d0*scalb*ybox))
nc_buf = ceiling(vshortbuf*nzdd/(2d0*scalc*zbox))

   do p = -na_buf,na_buf
     do q = -nb_buf,nb_buf
        do r = -nc_buf,nc_buf
         if ((p.eq.0).and.(q.eq.0).and.(r.eq.0)) goto 50
         tempa = modulo(n_abeg+p,nxdd)
         tempb = modulo(n_bbeg+q,nydd)
         tempc = modulo(n_cbeg+r,nzdd)
         proc = tempa + tempb*nxdd + tempc*nydd*nxdd
         if (proc.eq.rank) goto 50
         do i = 1, n_recepshort2
           if (proc.eq.p_recepshort2(i)) goto 50
         end do
         n_recepshort2 = n_recepshort2+1
         p_recepshort2(n_recepshort2) = proc
 50      continue 
       end do
     end do
   end do
!
!   neighboring processes: bigshortbuf
!
na_buf = ceiling(bigshortbuf*nxdd/(2d0*scala*xbox))
nb_buf = ceiling(bigshortbuf*nydd/(2d0*scalb*ybox))
nc_buf = ceiling(bigshortbuf*nzdd/(2d0*scalc*zbox))

   do p = -na_buf,na_buf
     do q = -nb_buf,nb_buf
        do r = -nc_buf,nc_buf
         if ((p.eq.0).and.(q.eq.0).and.(r.eq.0)) goto 60
         tempa = modulo(n_abeg+p,nxdd)
         tempb = modulo(n_bbeg+q,nydd)
         tempc = modulo(n_cbeg+r,nzdd)
         proc = tempa + tempb*nxdd + tempc*nydd*nxdd
         if (proc.eq.rank) goto 60
         do i = 1, nbigshort_recep
           if (proc.eq.pbigshort_recep(i)) goto 60
         end do
         nbigshort_recep = nbigshort_recep+1
         pbigshort_recep(nbigshort_recep) = proc
 60      continue 
       end do
     end do
   end do
!
!   neighboring processes: neigbuf
!
na_buf = ceiling(neigbuf*nxdd/(2d0*scala*xbox))
nb_buf = ceiling(neigbuf*nydd/(2d0*scalb*ybox))
nc_buf = ceiling(neigbuf*nzdd/(2d0*scalc*zbox))

   do p = -na_buf,na_buf
     do q = -nb_buf,nb_buf
        do r = -nc_buf,nc_buf
         if ((p.eq.0).and.(q.eq.0).and.(r.eq.0)) goto 70
         tempa = modulo(n_abeg+p,nxdd)
         tempb = modulo(n_bbeg+q,nydd)
         tempc = modulo(n_cbeg+r,nzdd)
         proc = tempa + tempb*nxdd + tempc*nydd*nxdd
         if (proc.eq.rank) goto 70
         do i = 1, nneig_recep
           if (proc.eq.pneig_recep(i)) goto 70
         end do
         nneig_recep = nneig_recep+1
         pneig_recep(nneig_recep) = proc
 70      continue 
       end do
     end do
   end do
   n_send1 = 0
!
   do iproc = 0, nprocloc-1
      if (iproc.ne.rankloc) then
         do i = 1, n_recep1
            if (p_recep1(i).eq.iproc) then
               n_send1 = n_send1 + 1
               p_send1(n_send1) = iproc
            end if
         end do
      end if
   end do
!
!     get the processes to send data to
!
   n_send2 = 0
!
   do iproc = 0, nprocloc-1
      if (iproc.ne.rankloc) then
         do i = 1, n_recep2
            if (p_recep2(i).eq.iproc) then
               n_send2 = n_send2 + 1
               p_send2(n_send2) = iproc
            end if
         end do
      end if
   end do
!
!     get the processes to send data to
!
   nbig_send = 0
!
   do iproc = 0, nprocloc-1
      if (iproc.ne.rankloc) then
         do i = 1, nbig_recep
            if (pbig_recep(i).eq.iproc) then
               nbig_send = nbig_send + 1
               pbig_send(nbig_send) = iproc
            end if
         end do
      end if
   end do
!
   n_sendshort1 = 0
!
   do iproc = 0, nprocloc-1
      if (iproc.ne.rankloc) then
         do i = 1, n_recepshort1
            if (p_recepshort1(i).eq.iproc) then
               n_sendshort1 = n_sendshort1 + 1
               p_sendshort1(n_sendshort1) = iproc
            end if
         end do
      end if
   end do
!
!     get the processes to send data to
!
   n_sendshort2 = 0
!
   do iproc = 0, nprocloc-1
      if (iproc.ne.rankloc) then
         do i = 1, n_recepshort2
            if (p_recepshort2(i).eq.iproc) then
               n_sendshort2 = n_sendshort2 + 1
               p_sendshort2(n_sendshort2) = iproc
            end if
         end do
      end if
   end do
!
!     get the processes to send data to
!
   nbigshort_send = 0
!
   do iproc = 0, nprocloc-1
      if (iproc.ne.rankloc) then
         do i = 1, nbigshort_recep
            if (pbigshort_recep(i).eq.iproc) then
               nbigshort_send = nbigshort_send + 1
               pbigshort_send(nbigshort_send) = iproc
            end if
         end do
      end if
   end do
!
   nneig_send = 0
!
   do iproc = 0, nprocloc-1
      if (iproc.ne.rankloc) then
         do i = 1, nneig_recep
            if (pneig_recep(i).eq.iproc) then
               nneig_send = nneig_send + 1
               pneig_send(nneig_send) = iproc
            end if
         end do
      end if
   end do
80 call orderbuffer(.false.)
   call orderbufferrec

   return
end
