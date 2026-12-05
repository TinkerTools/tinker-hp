!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###################################################
!     ##  COPYRIGHT (C)  1991  by  Jay William Ponder  ##
!     ##              All Rights Reserved              ##
!     ###################################################
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine rattle  --  RATTLE distance constraint method  ##
!     ##                                                            ##
!     ################################################################
!
!
!     the file also holds the MPI communications of the constrained
!     atoms between the processes
!
!> @file rattle.f90
!> @brief RATTLE distance constraints on positions and velocities, with
!> their MPI communications.
!
!> @brief First portion of the RATTLE algorithm: corrects the atomic
!> positions and half-step velocities to maintain the interatomic
!> distance and absolute spatial constraints.
!>
!> Iterates (successive over-relaxation factor 1.25, at most 500
!> iterations, tolerance rateps on the squared distances) along the
!> reference bond vectors of xold, yold, zold, until the constraints of
!> this process have converged (each cluster of constraints is solved by
!> one process); inactive atoms do not move. Calls fatal on every process
!> when the constraints of one are not met (maximum of the iteration
!> counts over the processes).
!>
!> Reference: H. C. Andersen, "RATTLE: A Velocity Version of the SHAKE
!> Algorithm for Molecular Dynamics Calculations", Journal of
!> Computational Physics, 52, 24-34 (1983).
!> @param[in] dt time step (ps)
!> @ingroup dynamics
subroutine rattle (dt)
   use atmlst
   use atmtyp
   use atoms
   use domdec
   use freeze
   use inform
   use iounit
   use moldyn, only:v
   use usage
   use mpi
   implicit none
   integer i,iloc,iglob,ierr
   integer ia,ib,ialoc,ibloc
   integer niter,maxiter

   real*8 dt,eps,sor
   real*8 xr,yr,zr
   real*8 xo,yo,zo

   real*8 dot,rma,rmb
   real*8 dist2
   real*8 delta,term
   real*8 xterm,yterm,zterm
   logical done
   logical, allocatable :: moved(:)
   logical, allocatable :: update(:)
!
   if (deb_Path) write(iout,*), 'rattle '
!
!     perform dynamic allocation of some local arrays
!
   allocate (moved(nbloc))
   allocate (update(nbloc))
!
!     initialize the lists of atoms previously corrected
!
   do i = 1, nbloc
      iglob = glob(i)
      if (use(iglob)) then
         moved(i) = .true.
      else
         moved(i) = .false.
      end if
      update(i) = .false.
   end do
!
!     initialize arrays for MPI
!
   call initmpirattle
   call commrattleinit
!
!     set the iteration counter, termination and tolerance
!
   maxiter = 500
   sor = 1.25d0
   eps = rateps
!
!     apply RATTLE to distances and half-step velocity values
!
   niter = 0
   done = .false.
   do while (.not.done .and. niter.lt.maxiter)
      niter = niter + 1
      done = .true.
      do iloc = 1, nratloc
         i = ratglob(iloc)
         ia = irat(1,i)
         ib = irat(2,i)
         ialoc = loc(ia)
         ibloc = loc(ib)
         if (moved(ialoc) .or. moved(ibloc)) then
            xr = x(ib) - x(ia)
            yr = y(ib) - y(ia)
            zr = z(ib) - z(ia)
            if (ratimage(i))  call image (xr,yr,zr)
            dist2 = xr**2 + yr**2 + zr**2
            delta = krat(i)**2 - dist2
            if (abs(delta) .gt. eps) then
               done = .false.
               update(ialoc) = .true.
               update(ibloc) = .true.
               xo = xold(ib) - xold(ia)
               yo = yold(ib) - yold(ia)
               zo = zold(ib) - zold(ia)
               if (ratimage(i))  call image (xo,yo,zo)
               dot = xr*xo + yr*yo + zr*zo
               rma = rmass(ia)
               rmb = rmass(ib)
               term = sor * delta / (2.0d0 * (rma+rmb) * dot)
               xterm = xo * term
               yterm = yo * term
               zterm = zo * term
               x(ia) =  x(ia) - xterm*rma
               y(ia) =  y(ia) - yterm*rma
               z(ia) =  z(ia) - zterm*rma
               x(ib) =  x(ib) + xterm*rmb
               y(ib) =  y(ib) + yterm*rmb
               z(ib) =  z(ib) + zterm*rmb
               rma = rma / dt
               rmb = rmb / dt
               v(1,ia) = v(1,ia) - xterm*rma
               v(2,ia) = v(2,ia) - yterm*rma
               v(3,ia) = v(3,ia) - zterm*rma
               v(1,ib) = v(1,ib) + xterm*rmb
               v(2,ib) = v(2,ib) + yterm*rmb
               v(3,ib) = v(3,ib) + zterm*rmb
            end if
         end if
      end do
!
      do i = 1, nbloc
         moved(i) = update(i)
         update(i) = .false.
      end do
   end do
!
!     each cluster of constraints is solved by one process with no
!     exchange, so the iterations stop locally: one reduction of the
!     iteration count for the convergence check
!
   call MPI_ALLREDUCE(MPI_IN_PLACE,niter,1,MPI_INT,MPI_MAX,&
   &COMM_TINKER,ierr)
   call commrattleend
!
!    faire routine qui envoie chaque partie des contraintes convergees a tous les voisins
!
!     perform deallocation of some local arrays
!
   deallocate (moved)
   deallocate (update)
!
!     write information on the number of iterations needed
!
   if (niter .eq. maxiter) then
      write (iout,10)
10    format (/,' RATTLE  --  Warning, Distance Constraints',&
      &' not Satisfied')
      call fatal
   else if (debug) then
      write (iout,20)  niter
20    format (' RATTLE   --  Distance Constraints met at',i6,&
      &' Iterations')
   end if
!
   return
contains
!
!> @brief Inverse mass of an atom, zero for an inactive atom (it does not
!> move).
!> @param[in] k global index of the atom
!> @return inverse mass of the atom
!> @ingroup dynamics
   real*8 function rmass(k)
      integer, intent(in) :: k
      rmass = 0.0d0
      if (use(k))  rmass = 1.0d0 / mass(k)
   end function rmass
end
!
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine rattle2  --  RATTLE atom velocity corrections  ##
!     ##                                                            ##
!     ################################################################
!
!
!> @brief Second portion of the RATTLE algorithm: corrects the full-step
!> velocities to maintain the interatomic distance constraints.
!>
!> Iterates (successive over-relaxation factor 1.25, at most 500
!> iterations, tolerance rateps/dt) until the constraints of this process
!> have converged (the processes iterate independently), and adds the constraint virial, summed over the processes,
!> to vir. Calls fatal when the constraints are not met.
!> @param[in] dt time step (ps)
!> @ingroup dynamics
subroutine rattle2 (dt)
   use atmlst
   use atmtyp
   use atoms
   use domdec
   use group
   use freeze
   use inform
   use iounit
   use moldyn, only:v
   use units
   use usage
   use virial
   use mpi
   implicit none
   integer i,iloc,iglob,ierr
   integer ia,ib,ialoc,ibloc
   integer niter,maxiter

   real*8 dt,eps,sor
   real*8 xr,yr,zr
   real*8 xv,yv,zv
   real*8 dot,rma,rmb
   real*8 vterm,term
   real*8 xterm,yterm,zterm
   real*8 vxx,vyy,vzz
   real*8 vyx,vzx,vzy
   real*8 virtemp(3,3)
   logical done
   logical, allocatable :: moved(:)
   logical, allocatable :: update(:)
!
   if (deb_Path) write(iout,*), 'rattle2 '
!
!     perform dynamic allocation of some local arrays
!
   allocate (moved(nbloc))
   allocate (update(nbloc))
!
   virtemp = 0d0
!
!     initialize the lists of atoms previously corrected
!
   do i = 1, nbloc
      iglob = glob(i)
      if (use(iglob)) then
         moved(i) = .true.
      else
         moved(i) = .false.
      end if
      update(i) = .false.
   end do
!
!     initialize arrays for MPI
!
   call initmpirattle
   call commrattleinit2
!
!     set the iteration counter, termination and tolerance
!
   maxiter = 500
   niter = 0
   done = .false.
   sor = 1.25d0
   eps = rateps / dt
   vterm = 2.0d0 / (dt*convert)
!
!     apply the RATTLE algorithm to correct the velocities
!
   do while (.not.done .and. niter.lt.maxiter)
      niter = niter + 1
      done = .true.
      do iloc = 1, nratloc
         i = ratglob(iloc)
         ia = irat(1,i)
         ib = irat(2,i)
         ialoc = loc(ia)
         ibloc = loc(ib)
         if (moved(ialoc) .or. moved(ibloc)) then
            xr = x(ib) - x(ia)
            yr = y(ib) - y(ia)
            zr = z(ib) - z(ia)
            if (ratimage(i))  call image (xr,yr,zr)
            xv = v(1,ib) - v(1,ia)
            yv = v(2,ib) - v(2,ia)
            zv = v(3,ib) - v(3,ia)
            dot = xr*xv + yr*yv + zr*zv
            rma = rmass(ia)
            rmb = rmass(ib)
            term = -dot / ((rma+rmb) * krat(i)**2)
            if (abs(term) .gt. eps) then
               done = .false.
               update(ialoc) = .true.
               update(ibloc) = .true.
               term = sor * term
               xterm = xr * term
               yterm = yr * term
               zterm = zr * term
               v(1,ia) = v(1,ia) - xterm*rma
               v(2,ia) = v(2,ia) - yterm*rma
               v(3,ia) = v(3,ia) - zterm*rma
               v(1,ib) = v(1,ib) + xterm*rmb
               v(2,ib) = v(2,ib) + yterm*rmb
               v(3,ib) = v(3,ib) + zterm*rmb
!
!     increment the internal virial tensor components
!
               xterm = xterm * vterm
               yterm = yterm * vterm
               zterm = zterm * vterm
               vxx = xr * xterm
               vyx = yr * xterm
               vzx = zr * xterm
               vyy = yr * yterm
               vzy = zr * yterm
               vzz = zr * zterm
               virtemp(1,1) = virtemp(1,1) - vxx
               virtemp(2,1) = virtemp(2,1) - vyx
               virtemp(3,1) = virtemp(3,1) - vzx
               virtemp(1,2) = virtemp(1,2) - vyx
               virtemp(2,2) = virtemp(2,2) - vyy
               virtemp(3,2) = virtemp(3,2) - vzy
               virtemp(1,3) = virtemp(1,3) - vzx
               virtemp(2,3) = virtemp(2,3) - vzy
               virtemp(3,3) = virtemp(3,3) - vzz
            end if
         end if
      end do
!
      do i = 1, nbloc
         moved(i) = update(i)
         update(i) = .false.
      end do
   end do
!
!     each cluster of constraints is solved by one process with no
!     exchange, so the iterations stop locally: one reduction of the
!     iteration count for the convergence check
!
   call MPI_ALLREDUCE(MPI_IN_PLACE,niter,1,MPI_INT,MPI_MAX,&
   &COMM_TINKER,ierr)
   call commrattleend2
   call MPI_ALLREDUCE(MPI_IN_PLACE,virtemp,9,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   vir = vir + virtemp
!
!
!     perform deallocation of some local arrays
!
   deallocate (moved)
   deallocate (update)
!
!     write information on the number of iterations needed
!
   if (niter .eq. maxiter) then
      write (iout,10)
10    format (/,' RATTLE2  --  Warning, Velocity Constraints',&
      &' not Satisfied')
      call fatal
   else if (debug) then
      write (iout,20)  niter
20    format (' RATTLE2  --  Velocity Constraints met at',i6,&
      &' Iterations')
   end if
!
   return
contains
!
!> @brief Inverse mass of an atom, zero for an inactive atom (it does not
!> move).
!> @param[in] k global index of the atom
!> @return inverse mass of the atom
!> @ingroup dynamics
   real*8 function rmass(k)
      integer, intent(in) :: k
      rmass = 0.0d0
      if (use(k))  rmass = 1.0d0 / mass(k)
   end function rmass
end
!
!> @brief Velocity correction of rattle2 for the inner loops of the
!> multiple time step integrators.
!>
!> There vir holds the contributions of this process only (reducefast
!> sums them over the processes): the constraint virial of rattle2,
!> already a total over the processes, is kept by process 0 only.
!> @param[in] dt time step (ps)
!> @ingroup dynamics
subroutine rattle2_inner (dt)
   use domdec
   use virial
   implicit none
   real*8 dt
   real*8 virkeep(3,3)
!
   virkeep = vir
   call rattle2 (dt)
   if (rank.ne.0)  vir = virkeep
   return
end
!
!> @brief Projects the velocities onto the constraints (rattle2) without
!> any constraint virial.
!>
!> For velocities that are not the result of forces: initial velocities,
!> random velocities of a thermostat.
!> @param[in] dt time step (ps)
!> @ingroup dynamics
subroutine rattle2_novir (dt)
   use virial
   implicit none
   real*8 dt
   real*8 virkeep(3,3)
!
   virkeep = vir
   call rattle2 (dt)
   vir = virkeep
   return
end
!
!> @brief Projects the positions onto the constraints, velocities
!> unchanged.
!>
!> SHAKE with the positions themselves as reference, then gives the
!> moved atoms to the processes that hold copies of them (commpos,
!> commposrec).
!> @ingroup dynamics
subroutine rattle_positions
   use domdec
   use moldyn, only: v
   implicit none
   integer i
   real*8, allocatable :: vsave(:,:)
!
   allocate (vsave(3,max(1,nbloc)))
   do i = 1, nbloc
      vsave(:,i) = v(:,glob(i))
   end do
   call save_atoms_pos
   call rattle (1.0d0)
   do i = 1, nbloc
      v(:,glob(i)) = vsave(:,i)
   end do
   deallocate (vsave)
   call commpos
   call commposrec
   return
end
!
!> @brief Builds the buffers to communicate the atoms of the local
!> constraints between the processes during the RATTLE iterations.
!>
!> bufrat2 lists, by owner process and once each, the atoms of the local
!> constraints that belong to other processes; the owners receive these
!> lists in bufrat1 (with the lengths buflenrat1, buflenrat2 and the
!> offsets bufbegrat1, bufbegrat2). Every process stops (fatal_all) if one
!> of them has a local constraint with an atom outside its halo or owned
!> by a process that is not a neighbor (pneig_recep): a cluster of
!> constraints larger than the domains. The receiving side (bufrat1,
!> buflenrat1, bufbegrat1) is exchanged again only if bufrat2 or the
!> neighbor lists changed on some process since the previous call (the
!> plan is otherwise the same, so the results are identical); the check
!> rides on the allreduce of the halo test. Collective over COMM_TINKER.
!> @ingroup parallel
subroutine initmpirattle
   use atmlst
   use atoms
   use domdec
   use freeze
   use inform
   use iounit
   use mpole
   use mpi
   implicit none
   integer ierr,iloc
   integer i,k,iproc,tag,ia
   integer count1,nfar,ifar,ntot2
   integer iflag(2)
   integer status(MPI_STATUS_SIZE)
   logical changed
   integer, allocatable :: count(:)
   integer, allocatable :: reqrec(:),reqsend(:)
   integer, allocatable :: listed(:)
!
!     plan of the previous call: send side and neighbor lists
!
   integer, allocatable, save :: oldrat2(:),oldlen2(:),oldbeg2(:)
   integer, allocatable, save :: oldsend(:),oldrecep(:)
   allocate (count(nproc))
   allocate (reqsend(nproc))
   allocate (reqrec(nproc))
   allocate (listed(max(1,nbloc)))
!
   if (deb_Path) write(iout,*), 'initmpirattle '
!
!
   count = 0
!
!     deal with constrains communications
!
   if (allocated(bufrat2)) deallocate (bufrat2)
   allocate (bufrat2(nbloc))
   if (allocated(buflenrat2)) deallocate (buflenrat2)
   allocate (buflenrat2(nproc))
   buflenrat2 = 0
   if (allocated(bufbegrat2)) deallocate (bufbegrat2)
   allocate (bufbegrat2(nproc))
   bufbegrat2 = 0
!
!     count the atoms of the local constraints owned by other processes,
!     each once; an atom outside the halo (loc 0, repart -1, see
!     orderbuffer) cannot be exchanged
!
   listed = 0
   nfar = 0
   ifar = 0
   do iloc = 1, nratloc
      i = ratglob(iloc)
      do k = 1, 2
         ia = irat(k,i)
         if (repart(ia).eq.rank) cycle
         if (repart(ia).lt.0 .or. loc(ia).lt.1 .or. loc(ia).gt.nbloc)&
         &then
            nfar = nfar + 1
            if (ifar.eq.0) ifar = ia
            cycle
         end if
         if (listed(loc(ia)).ne.0) cycle
         listed(loc(ia)) = 1
         buflenrat2(repart(ia)+1) = buflenrat2(repart(ia)+1)+1
      end do
   end do
   count1 = 0
   do iproc = 1, nneig_recep
      if (pneig_recep(iproc).ne.rank) then
         if (buflenrat2(pneig_recep(iproc)+1).ne.0) then
            bufbegrat2(pneig_recep(iproc)+1) = count1 + 1
         else
            bufbegrat2(pneig_recep(iproc)+1) = 1
         end if
         count1 = count1 + buflenrat2(pneig_recep(iproc)+1)
      end if
   end do
   ntot2 = count1
!
!     list them; bufbegrat2 is still 0 for the processes that are not
!     neighbors, whose atoms are never exchanged
!
   do iloc = 1, nratloc
      i = ratglob(iloc)
      do k = 1, 2
         ia = irat(k,i)
         if (repart(ia).eq.rank) cycle
         if (repart(ia).lt.0 .or. loc(ia).lt.1 .or. loc(ia).gt.nbloc)&
         &cycle
         if (listed(loc(ia)).ne.1) cycle
         listed(loc(ia)) = 2
         if (bufbegrat2(repart(ia)+1).eq.0) then
            nfar = nfar + 1
            if (ifar.eq.0) ifar = ia
            cycle
         end if
         bufrat2(bufbegrat2(repart(ia)+1)+count(repart(ia)+1))=&
         &ia
         count(repart(ia)+1) = count(repart(ia)+1) + 1
      end do
   end do
!
!     has the plan of this process changed since the previous call
!
   changed = .true.
   if (nfar.eq.0 .and. allocated(oldlen2) .and. allocated(bufrat1)&
   &.and. allocated(buflenrat1) .and. allocated(bufbegrat1)) then
      if (size(oldlen2).eq.nproc .and. size(oldrat2).eq.ntot2 .and.&
      &size(oldsend).eq.nneig_send .and.&
      &size(oldrecep).eq.nneig_recep) then
         changed = any(buflenrat2.ne.oldlen2) .or.&
         &any(bufbegrat2.ne.oldbeg2) .or.&
         &any(bufrat2(1:ntot2).ne.oldrat2) .or.&
         &any(pneig_send(1:nneig_send).ne.oldsend) .or.&
         &any(pneig_recep(1:nneig_recep).ne.oldrecep)
      end if
   end if
!
!     stop together if a process cannot reach an atom of its constraints
!
   if (nfar.gt.0) write(iout,10) rank,ifar
10 format(' RATTLE  --  Process',i6,' has a constraint on atom',i9,&
   &' that is neither in its halo nor owned by a neighboring process')
   iflag(1) = nfar
   iflag(2) = 0
   if (changed) iflag(2) = 1
   if (nproc.gt.1) then
      call MPI_ALLREDUCE(MPI_IN_PLACE,iflag,2,MPI_INT,MPI_SUM,&
      &COMM_TINKER,ierr)
   end if
   nfar = iflag(1)
   if (nfar.gt.0) then
      if (rank.eq.0) write(iout,'(a)') ' RATTLE  --  A cluster of'&
      &//' constraints is larger than the domains: use fewer'&
      &//' processes for the domain decomposition, or no constraints'&
      &//' for that molecule'
      call fatal_all
   end if
!
!     no process changed its plan: the receiving side is still valid
!
   if (iflag(2).eq.0) then
      deallocate (reqsend)
      deallocate (reqrec)
      deallocate (count)
      deallocate (listed)
      return
   end if
!
   if (allocated(bufrat1)) deallocate (bufrat1)
   allocate (bufrat1(nbloc))
   if (allocated(buflenrat1)) deallocate (buflenrat1)
   allocate (buflenrat1(nproc))
   buflenrat1 = 0
   if (allocated(bufbegrat1)) deallocate (bufbegrat1)
   allocate (bufbegrat1(nproc))
   bufbegrat1 = 0
!
!     send and receive sizes of the buffers
!
   do i = 1, nneig_send
      if (pneig_send(i).ne.rank) then
         tag = 1
         call MPI_IRECV(buflenrat1(pneig_send(i)+1),1,MPI_INT,&
         &pneig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
      end if
   end do
   do i = 1, nneig_recep
      if (pneig_recep(i).ne.rank) then
         tag = 1
         call MPI_ISEND(buflenrat2(pneig_recep(i)+1),1,MPI_INT,&
         &pneig_recep(i),tag,COMM_TINKER,reqsend(i),ierr)
      end if
   end do
!
   do i = 1, nneig_send
      if (pneig_send(i).ne.rank) then
         tag = 1
         call MPI_WAIT(reqrec(i),status,ierr)
      end if
   end do
   do i = 1, nneig_recep
      if (pneig_recep(i).ne.rank) then
         tag = 1
         call MPI_WAIT(reqsend(i),status,ierr)
      end if
   end do
   count1 = 0
   do iproc = 1, nneig_send
      if (pneig_send(iproc).ne.rank) then
         if (buflenrat1(pneig_send(iproc)+1).ne.0) then
            bufbegrat1(pneig_send(iproc)+1) = count1 + 1
         else
            bufbegrat1(pneig_send(iproc)+1) = 1
         end if
         count1 = count1 + buflenrat1(pneig_send(iproc)+1)
      end if
   end do
!
!     send and receive list of corresponding indexes
!
   do i = 1, nneig_send
      if (pneig_send(i).ne.rank) then
         tag = 1
         call MPI_IRECV(bufrat1(bufbegrat1(pneig_send(i)+1)),&
         &buflenrat1(pneig_send(i)+1),&
         &MPI_INT,pneig_send(i),tag,COMM_TINKER,reqrec(i),ierr)
      end if
   end do
   do i = 1, nneig_recep
      if (pneig_recep(i).ne.rank) then
         tag = 1
         call MPI_ISEND(bufrat2(bufbegrat2(pneig_recep(i)+1)),&
         &buflenrat2(pneig_recep(i)+1),MPI_INT,pneig_recep(i),tag,&
         &COMM_TINKER,reqsend(i),ierr)
      end if
   end do
!
   do i = 1, nneig_send
      if (pneig_send(i).ne.rank) then
         tag = 1
         call MPI_WAIT(reqrec(i),status,ierr)
      end if
   end do
   do i = 1, nneig_recep
      if (pneig_recep(i).ne.rank) then
         tag = 1
         call MPI_WAIT(reqsend(i),status,ierr)
      end if
   end do
!
!     keep the plan to recognize it at the next call
!
   if (allocated(oldrat2)) deallocate (oldrat2)
   if (allocated(oldlen2)) deallocate (oldlen2)
   if (allocated(oldbeg2)) deallocate (oldbeg2)
   if (allocated(oldsend)) deallocate (oldsend)
   if (allocated(oldrecep)) deallocate (oldrecep)
   allocate (oldrat2(ntot2))
   allocate (oldlen2(nproc))
   allocate (oldbeg2(nproc))
   allocate (oldsend(nneig_send))
   allocate (oldrecep(nneig_recep))
   oldrat2 = bufrat2(1:ntot2)
   oldlen2 = buflenrat2
   oldbeg2 = bufbegrat2
   oldsend = pneig_send(1:nneig_send)
   oldrecep = pneig_recep(1:nneig_recep)
!
   deallocate (reqsend)
   deallocate (reqrec)
   deallocate (count)
   deallocate (listed)
   return
end
!
!> @brief Communications before the rattle iterations: the owners send the
!> positions, velocities and reference positions (xold, yold, zold) of
!> the atoms that the constraints of the other processes need.
!> @ingroup parallel
subroutine commrattleinit
   use atoms
   use domdec
   use freeze
   use inform
   use iounit
   use moldyn
   use mpi
   implicit none
   integer i,j,proc,ierr,iglob
   integer tag,status(MPI_STATUS_SIZE)
   integer, allocatable :: reqrec(:),reqsend(:)
   real*8, allocatable :: buffermpi1(:,:),buffermpi2(:,:)
!
   if (deb_Path) write(iout,*), 'commrattleinit '
!
   allocate (reqrec(nproc))
   allocate (reqsend(nproc))
   allocate (buffermpi1(9,max(nbloc,1)))
   buffermpi1 = 0d0
   allocate (buffermpi2(9,max(nbloc,1)))
   buffermpi2 = 0d0
!
!     Begin the reception of the constrained atoms
!
   do i = 1, nneig_recep
      proc = pneig_recep(i)
      if (proc.ne.rank) then
         tag = 1
         call MPI_IRECV(buffermpi1(1,bufbegrat2(proc+1)),&
         &9*buflenrat2(proc+1),&
         &MPI_REAL8,proc,tag,COMM_TINKER,reqrec(i),ierr)
      end if
   end do
!
   do i = 1, nneig_send
      proc = pneig_send(i)
      if (proc.ne.rank) then
         do j = 0, buflenrat1(proc+1)-1
            iglob = bufrat1(bufbegrat1(proc+1)+j)
            buffermpi2(1,bufbegrat1(proc+1)+j) =&
            &x(iglob)
            buffermpi2(2,bufbegrat1(proc+1)+j) =&
            &y(iglob)
            buffermpi2(3,bufbegrat1(proc+1)+j) =&
            &z(iglob)
            buffermpi2(4,bufbegrat1(proc+1)+j) =&
            &v(1,iglob)
            buffermpi2(5,bufbegrat1(proc+1)+j) =&
            &v(2,iglob)
            buffermpi2(6,bufbegrat1(proc+1)+j) =&
            &v(3,iglob)
            buffermpi2(7,bufbegrat1(proc+1)+j) =&
            &xold(iglob)
            buffermpi2(8,bufbegrat1(proc+1)+j) =&
            &yold(iglob)
            buffermpi2(9,bufbegrat1(proc+1)+j) =&
            &zold(iglob)
         end do
      end if
   end do
!
   do i = 1, nneig_send
      proc = pneig_send(i)
      if (proc.ne.rank) then
         tag = 1
         call MPI_ISEND(buffermpi2(1,bufbegrat1(proc+1)),&
         &9*buflenrat1(proc+1),MPI_REAL8,proc,tag,COMM_TINKER,&
         &reqsend(i),ierr)
      end if
   end do
!
   do i = 1, nneig_send
      proc = pneig_send(i)
      if (proc.ne.rank) then
         tag = 1
         call MPI_WAIT(reqsend(i),status,ierr)
      end if
   end do
!
   do i = 1, nneig_recep
      proc = pneig_recep(i)
      if (proc.ne.rank) then
         tag = 1
         call MPI_WAIT(reqrec(i),status,ierr)
         do j = 0, buflenrat2(proc+1)-1
            iglob = bufrat2(bufbegrat2(proc+1)+j)
            x(iglob) = buffermpi1(1,bufbegrat2(proc+1)+j)
            y(iglob) = buffermpi1(2,bufbegrat2(proc+1)+j)
            z(iglob) = buffermpi1(3,bufbegrat2(proc+1)+j)
            v(1,iglob) = buffermpi1(4,bufbegrat2(proc+1)+j)
            v(2,iglob) = buffermpi1(5,bufbegrat2(proc+1)+j)
            v(3,iglob) = buffermpi1(6,bufbegrat2(proc+1)+j)
            xold(iglob) = buffermpi1(7,bufbegrat2(proc+1)+j)
            yold(iglob) = buffermpi1(8,bufbegrat2(proc+1)+j)
            zold(iglob) = buffermpi1(9,bufbegrat2(proc+1)+j)
         end do
      end if
   end do
!
   deallocate (buffermpi2)
   deallocate (buffermpi1)
   deallocate (reqsend)
   deallocate (reqrec)
   return
end
!
!> @brief Communications after the rattle iterations: the corrected
!> positions, velocities and reference positions of the atoms of other
!> processes are sent back to their owners.
!> @ingroup parallel
subroutine commrattleend
   use atoms
   use domdec
   use freeze
   use inform
   use iounit
   use moldyn
   use mpi
   implicit none
   integer i,j,proc,ierr,iglob
   integer tag,status(MPI_STATUS_SIZE)
   integer, allocatable :: reqrec(:),reqsend(:)
   real*8, allocatable :: buffermpi1(:,:),buffermpi2(:,:)
!
   if (deb_Path) write(iout,*), 'commrattleend '
!
!
   allocate (reqrec(nproc))
   allocate (reqsend(nproc))
   allocate (buffermpi1(9,max(nbloc,1)))
   buffermpi1 = 0d0
   allocate (buffermpi2(9,max(nbloc,1)))
   buffermpi2 = 0d0
!
!     Begin the reception of the constrained atoms
!
   do i = 1, nneig_send
      proc = pneig_send(i)
      if (proc.ne.rank) then
         tag = 1
         call MPI_IRECV(buffermpi2(1,bufbegrat1(proc+1)),&
         &9*buflenrat1(proc+1),&
         &MPI_REAL8,proc,tag,COMM_TINKER,reqrec(i),ierr)
      end if
   end do
!
   do i = 1, nneig_recep
      proc = pneig_recep(i)
      if (proc.ne.rank) then
         do j = 0, buflenrat2(proc+1)-1
            iglob = bufrat2(bufbegrat2(proc+1)+j)
            buffermpi1(1,bufbegrat2(proc+1)+j) =&
            &x(iglob)
            buffermpi1(2,bufbegrat2(proc+1)+j) =&
            &y(iglob)
            buffermpi1(3,bufbegrat2(proc+1)+j) =&
            &z(iglob)
            buffermpi1(4,bufbegrat2(proc+1)+j) =&
            &v(1,iglob)
            buffermpi1(5,bufbegrat2(proc+1)+j) =&
            &v(2,iglob)
            buffermpi1(6,bufbegrat2(proc+1)+j) =&
            &v(3,iglob)
            buffermpi1(7,bufbegrat2(proc+1)+j) =&
            &xold(iglob)
            buffermpi1(8,bufbegrat2(proc+1)+j) =&
            &yold(iglob)
            buffermpi1(9,bufbegrat2(proc+1)+j) =&
            &zold(iglob)
         end do
      end if
   end do
!
   do i = 1, nneig_recep
      proc = pneig_recep(i)
      if (proc.ne.rank) then
         tag = 1
         call MPI_ISEND(buffermpi1(1,bufbegrat2(proc+1)),&
         &9*buflenrat2(proc+1),MPI_REAL8,proc,tag,COMM_TINKER,&
         &reqsend(i),ierr)
      end if
   end do
!
   do i = 1, nneig_recep
      proc = pneig_recep(i)
      if (proc.ne.rank) then
         tag = 1
         call MPI_WAIT(reqsend(i),status,ierr)
      end if
   end do
!
   do i = 1, nneig_send
      proc = pneig_send(i)
      if (proc.ne.rank) then
         tag = 1
         call MPI_WAIT(reqrec(i),status,ierr)
         do j = 0, buflenrat1(proc+1)-1
            iglob = bufrat1(bufbegrat1(proc+1)+j)
            x(iglob) = buffermpi2(1,bufbegrat1(proc+1)+j)
            y(iglob) = buffermpi2(2,bufbegrat1(proc+1)+j)
            z(iglob) = buffermpi2(3,bufbegrat1(proc+1)+j)
            v(1,iglob) = buffermpi2(4,bufbegrat1(proc+1)+j)
            v(2,iglob) = buffermpi2(5,bufbegrat1(proc+1)+j)
            v(3,iglob) = buffermpi2(6,bufbegrat1(proc+1)+j)
            xold(iglob) = buffermpi2(7,bufbegrat1(proc+1)+j)
            yold(iglob) = buffermpi2(8,bufbegrat1(proc+1)+j)
            zold(iglob) = buffermpi2(9,bufbegrat1(proc+1)+j)
         end do
      end if
   end do
!
   deallocate (buffermpi2)
   deallocate (buffermpi1)
   deallocate (reqsend)
   deallocate (reqrec)
   return
end
!
!> @brief Stores the current positions of the local atoms in xold, yold
!> and zold.
!> @ingroup dynamics
subroutine save_atoms_pos
   use atoms
   use domdec
   implicit none
   integer i,iglob
   do i = 1,nloc
      iglob=glob(i)
      xold(iglob) = x(iglob)
      yold(iglob) = y(iglob)
      zold(iglob) = z(iglob)
   enddo
end subroutine save_atoms_pos
!
!> @brief Communications before the rattle2 iterations: the owners send
!> the velocities of the atoms that the constraints of the other
!> processes need.
!> @ingroup parallel
subroutine commrattleinit2
   use atoms
   use domdec
   use freeze
   use inform
   use iounit
   use moldyn
   use mpi
   implicit none
   integer i,j,proc,ierr,iglob
   integer tag,status(MPI_STATUS_SIZE)
   integer, allocatable :: reqrec(:),reqsend(:)
   real*8, allocatable :: buffermpi1(:,:),buffermpi2(:,:)
!
   if (deb_Path) write(iout,*), 'commrattleinit2 '
!
!
   allocate (reqrec(nproc))
   allocate (reqsend(nproc))
   allocate (buffermpi1(3,max(nbloc,1)))
   buffermpi1 = 0d0
   allocate (buffermpi2(3,max(nbloc,1)))
   buffermpi2 = 0d0
!
!     Begin the reception of the constrained atoms
!
   do i = 1, nneig_recep
      proc = pneig_recep(i)
      if (proc.ne.rank) then
         tag = 1
         call MPI_IRECV(buffermpi1(1,bufbegrat2(proc+1)),&
         &3*buflenrat2(proc+1),&
         &MPI_REAL8,proc,tag,COMM_TINKER,reqrec(i),ierr)
      end if
   end do
!
   do i = 1, nneig_send
      proc = pneig_send(i)
      if (proc.ne.rank) then
         do j = 0, buflenrat1(proc+1)-1
            iglob = bufrat1(bufbegrat1(proc+1)+j)
            buffermpi2(1,bufbegrat1(proc+1)+j) =&
            &v(1,iglob)
            buffermpi2(2,bufbegrat1(proc+1)+j) =&
            &v(2,iglob)
            buffermpi2(3,bufbegrat1(proc+1)+j) =&
            &v(3,iglob)
         end do
      end if
   end do
!
   do i = 1, nneig_send
      proc = pneig_send(i)
      if (proc.ne.rank) then
         tag = 1
         call MPI_ISEND(buffermpi2(1,bufbegrat1(proc+1)),&
         &3*buflenrat1(proc+1),MPI_REAL8,proc,tag,COMM_TINKER,&
         &reqsend(i),ierr)
      end if
   end do
!
   do i = 1, nneig_send
      proc = pneig_send(i)
      if (proc.ne.rank) then
         tag = 1
         call MPI_WAIT(reqsend(i),status,ierr)
      end if
   end do
!
   do i = 1, nneig_recep
      proc = pneig_recep(i)
      if (proc.ne.rank) then
         tag = 1
         call MPI_WAIT(reqrec(i),status,ierr)
         do j = 0, buflenrat2(proc+1)-1
            iglob = bufrat2(bufbegrat2(proc+1)+j)
            v(1,iglob) = buffermpi1(1,bufbegrat2(proc+1)+j)
            v(2,iglob) = buffermpi1(2,bufbegrat2(proc+1)+j)
            v(3,iglob) = buffermpi1(3,bufbegrat2(proc+1)+j)
         end do
      end if
   end do
!
   deallocate (buffermpi2)
   deallocate (buffermpi1)
   deallocate (reqsend)
   deallocate (reqrec)
   return
end
!
!> @brief Communications after the rattle2 iterations: the corrected
!> velocities of the atoms of other processes are sent back to their
!> owners.
!> @ingroup parallel
subroutine commrattleend2
   use atoms
   use domdec
   use freeze
   use inform
   use iounit
   use moldyn
   use mpi
   implicit none
   integer i,j,proc,ierr,iglob
   integer tag,status(MPI_STATUS_SIZE)
   integer, allocatable :: reqrec(:),reqsend(:)
   real*8, allocatable :: buffermpi1(:,:),buffermpi2(:,:)
!
   if (deb_Path) write(iout,*), 'commrattleend2 '
!
!
   allocate (reqrec(nproc))
   allocate (reqsend(nproc))
   allocate (buffermpi1(3,max(nbloc,1)))
   buffermpi1 = 0d0
   allocate (buffermpi2(3,max(nbloc,1)))
   buffermpi2 = 0d0
!
!     Begin the reception of the constrained atoms
!
   do i = 1, nneig_send
      proc = pneig_send(i)
      if (proc.ne.rank) then
         tag = 1
         call MPI_IRECV(buffermpi2(1,bufbegrat1(proc+1)),&
         &3*buflenrat1(proc+1),&
         &MPI_REAL8,proc,tag,COMM_TINKER,reqrec(i),ierr)
      end if
   end do
!
   do i = 1, nneig_recep
      proc = pneig_recep(i)
      if (proc.ne.rank) then
         do j = 0, buflenrat2(proc+1)-1
            iglob = bufrat2(bufbegrat2(proc+1)+j)
            buffermpi1(1,bufbegrat2(proc+1)+j) =&
            &v(1,iglob)
            buffermpi1(2,bufbegrat2(proc+1)+j) =&
            &v(2,iglob)
            buffermpi1(3,bufbegrat2(proc+1)+j) =&
            &v(3,iglob)
         end do
      end if
   end do
!
   do i = 1, nneig_recep
      proc = pneig_recep(i)
      if (proc.ne.rank) then
         tag = 1
         call MPI_ISEND(buffermpi1(1,bufbegrat2(proc+1)),&
         &3*buflenrat2(proc+1),MPI_REAL8,proc,tag,COMM_TINKER,&
         &reqsend(i),ierr)
      end if
   end do
!
   do i = 1, nneig_recep
      proc = pneig_recep(i)
      if (proc.ne.rank) then
         tag = 1
         call MPI_WAIT(reqsend(i),status,ierr)
      end if
   end do
!
   do i = 1, nneig_send
      proc = pneig_send(i)
      if (proc.ne.rank) then
         tag = 1
         call MPI_WAIT(reqrec(i),status,ierr)
         do j = 0, buflenrat1(proc+1)-1
            iglob = bufrat1(bufbegrat1(proc+1)+j)
            v(1,iglob) = buffermpi2(1,bufbegrat1(proc+1)+j)
            v(2,iglob) = buffermpi2(2,bufbegrat1(proc+1)+j)
            v(3,iglob) = buffermpi2(3,bufbegrat1(proc+1)+j)
         end do
      end if
   end do
!
   deallocate (buffermpi2)
   deallocate (buffermpi1)
   deallocate (reqsend)
   deallocate (reqrec)
   return
end
