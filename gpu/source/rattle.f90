!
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
!     "rattle" implements the first portion of the RATTLE algorithm
!     by correcting atomic positions and half-step velocities to
!     maintain interatomic distance and absolute spatial constraints
!
!     literature reference:
!
!     H. C. Andersen, "RATTLE: A Velocity Version of the SHAKE
!     Algorithm for Molecular Dynamics Calculations", Journal of
!     Computational Physics, 52, 24-34 (1983)
!
!
#include "tinker_precision.h"
subroutine rattle (dt)
   use atmlst
   use atmtyp
   use atomsMirror
   use bounds_inl, only: image_inl
   use cell, only: xcell,ycell,zcell
   use domdec
   use freeze
   use molcul
   use inform
   use iounit
   use moldyn
   use tinheader ,only: ti_p,re_p
   use usage
   use mpi
   implicit none
   integer i,j,k,iloc,iglob,ierr,imol_
   integer ia,ib,ialoc,ibloc,mode
   integer niter,maxiter
   real(r_p) dt,eps,eps_img,eps_pos
   real(t_p) sor
   real(t_p) xr,yr,zr
   real(t_p) xo,yo,zo
   real(t_p) dot,rma,rmb
   real(t_p) weigh,dist2
   real(t_p) delta,term
   real(t_p) xterm,yterm,zterm
   real(t_p), allocatable :: displace(:,:)
   integer :: n_not_done,ii,nratmol_,n_failed
   logical done
   logical, allocatable :: moved(:)
   logical, allocatable :: update(:)
!
!#ifdef _OPENACC
! 15   format(' Rattle Feature is for now unavailable !!!'
!     &    ,/,'   Please Target host build(CPU) to benefit from it')
!      write(0,15)
!      call fatal
!#endif

   if (nproc > 1) then
      write (0,*) 'Error: RATTLE is not implemented for for nproc>1'
      call fatal
   end if

!
!     initialize arrays for MPI
!
!      call initmpirattle
!      call commrattleinit
!
!     set the iteration counter, termination and tolerance
!
   maxiter = 500
   sor = 1.25_ti_p
   eps = rateps
   ! a minimum image is taken with the cell lengths in t_p: across the box
   ! it leaves ~2*krat*xcell*epsilon in the squared distance (~4e-6 A^2 in
   ! MIXED, which rateps 1e-6 could never meet; ~1e-14 in double)
   eps_img = 4.0_re_p*max(xcell,ycell,zcell)*epsilon(1.0_ti_p)
   ! single precision coordinates (SINGLE builds) leave the same noise, at
   ! the scale of the box, in every constraint
   eps_pos = 0.0_re_p
   if (epsilon(eps) > 1.0e-10_re_p) eps_pos = eps_img
!
!     apply RATTLE to distances and half-step velocity values
!
   niter = 0
   done = .false.
   !do while (.not.done .and. niter.lt.maxiter)
   !   niter = niter + 1
   !   n_not_done = 0
   !   ! do iloc = 1, nratloc
   !   !    i = ratglob(iloc)

   n_failed = 0
!$acc parallel loop default(present) async copy(n_failed) reduction(+:n_failed)
   do imol_ = 1, nmol
      if (nratmol(imol_) == 0) cycle
!$acc loop seq
      do niter = 1,maxiter
         n_not_done=0
!$acc loop seq
         do ii = 1,nratmol(imol_)
            i = iratmol(ii,imol_)
            ia = irat(1,i)
            ib = irat(2,i)
            if(.not.(use(ia) .or. use(ib))) cycle

            xr = x(ib) - x(ia)
            yr = y(ib) - y(ia)
            zr = z(ib) - z(ia)
            if (ratimage(i))  call image_inl (xr,yr,zr)
            dist2 = xr**2 + yr**2 + zr**2
            delta = krat(i)**2 - dist2
            if (ratimage(i)) then
               if (abs(delta) <= max(eps,eps_img*krat(i))) cycle
            else
               if (abs(delta) <= max(eps,eps_pos*krat(i))) cycle
            end if

            n_not_done = n_not_done + 1
            xo = xold(ib) - xold(ia)
            yo = yold(ib) - yold(ia)
            zo = zold(ib) - zold(ia)
            if (ratimage(i))  call image_inl (xo,yo,zo)
            dot = xr*xo + yr*yo + zr*zo
            rma = merge(real(1.0_re_p/mass(ia),t_p), 0.0_ti_p, use(ia))
            rmb = merge(real(1.0_re_p/mass(ib),t_p), 0.0_ti_p, use(ib))
            term = sor * delta / (2.0_ti_p * (rma+rmb) * dot)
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
         end do
         if (n_not_done == 0) exit
      end do
      if (n_not_done > 0) n_failed = n_failed + 1
   end do
!!$acc wait
!         !write(*,*) 'n_not_done = ',n_not_done
!         done = (n_not_done == 0)
!c         call MPI_ALLREDUCE(MPI_IN_PLACE,done,1,MPI_LOGICAL,MPI_LAND,
!c     $    COMM_TINKER,ierr)
!c
!      end do


!
!     molecules whose constraints are not met after maxiter iterations
!
!$acc wait
   if (n_failed > 0) then
      rat_failed = n_failed
      if (rat_stop) then
         write (iout,10)
10       format (/,' RATTLE  --  Warning, Distance Constraints',&
            &' not Satisfied')
         call fatal
      end if
   end if

   call reCast_position

!      call commrattleend
!
   return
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
!     "rattle2" implements the second portion of the RATTLE algorithm
!     by correcting the full-step velocities in order to maintain
!     interatomic distance constraints
!
!
subroutine rattle2 (dt)
   use atmlst
   use atmtyp
   use atomsMirror
   use bounds_inl, only: image_inl
   use domdec
   use group
   use freeze
   use inform
   use iounit
   use moldyn
   use tinheader ,only: ti_p,re_p
   use units
   use usage
   use virial
   use molcul
   use mpi
   implicit none
   integer i,j,k,iloc,iglob,ierr
   integer ia,ib,ialoc,ibloc,mode
   integer niter,maxiter
   integer start,stop
   real(r_p) dt,eps
   real(t_p) sor
   real(t_p) xr,yr,zr
   real(t_p) xv,yv,zv
   real(t_p) dot,rma,rmb
   real(t_p) weigh,vterm,term
   real(t_p) xterm,yterm,zterm
   real(t_p) vxx,vyy,vzz
   real(t_p) vyx,vzx,vzy
   real(r_p), save :: gxx,gyy,gzz
   real(r_p), save :: gyx,gzx,gzy
   real(r_p) gxx_loc,gyy_loc,gzz_loc
   real(r_p) gyx_loc,gzx_loc,gzy_loc
   logical done
   integer :: n_not_done,imol_,ii,n_failed
   logical, save :: f_in=.TRUE.
!
!#ifdef _OPENACC
! 15   format(' Rattle Feature is for now unavailable !!!'
!     &    ,/,' > Please Target host(CPU) build to benefit from it')
!      write(0,15)
!      call fatal
!#endif
!
!     initialize arrays for MPI
!
!      call initmpirattle
!      call commrattleinit
!
!     set the iteration counter, termination and tolerance
!
   maxiter = 500
   niter = 0
   done = .false.
   sor = 1.25_ti_p
   eps = rateps / dt
   vterm = 2.0_ti_p / (dt*convert)
!
!     apply the RATTLE algorithm to correct the velocities
!
!      do while (.not.done .and. niter.lt.maxiter)
!         niter = niter + 1
!         n_not_done = 0

   if (f_in) then
      f_in = .false.
      gxx = 0.0_re_p
      gyy = 0.0_re_p
      gzz = 0.0_re_p
      gyx = 0.0_re_p
      gzx = 0.0_re_p
      gzy = 0.0_re_p
!$acc enter data async copyin(gxx,gyy,gzz,gyx,gzx,gzy)
   endif

   n_failed = 0
!$acc parallel loop default(present)  async &
!$acc present(gxx,gyy,gzz,gyx,gzx,gzy) copy(n_failed) &
!$acc reduction(+:gxx,gyy,gzz,gyx,gzx,gzy,n_failed)
   do imol_ = 1, nmol
      if (nratmol(imol_) == 0) cycle
      gxx_loc = 0.0_re_p
      gyy_loc = 0.0_re_p
      gzz_loc = 0.0_re_p
      gyx_loc = 0.0_re_p
      gzx_loc = 0.0_re_p
      gzy_loc = 0.0_re_p
!$acc loop seq
      do niter = 1, maxiter
         n_not_done=0
!$acc loop seq
         do ii = 1,nratmol(imol_)
            i = iratmol(ii,imol_)
            ia = irat(1,i)
            ib = irat(2,i)
            if(.not.(use(ia) .or. use(ib))) cycle

            xr = x(ib) - x(ia)
            yr = y(ib) - y(ia)
            zr = z(ib) - z(ia)
            if (ratimage(i))  call image_inl (xr,yr,zr)
            xv = v(1,ib) - v(1,ia)
            yv = v(2,ib) - v(2,ia)
            zv = v(3,ib) - v(3,ia)
            dot = xr*xv + yr*yv + zr*zv
            rma = merge(real(1.0_re_p/mass(ia),t_p), 0.0_ti_p, use(ia))
            rmb = merge(real(1.0_re_p/mass(ib),t_p), 0.0_ti_p, use(ib))
            term = -dot / ((rma+rmb) * krat(i)**2)
            if (abs(term) <= eps) cycle

            n_not_done = n_not_done + 1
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
            gxx_loc = gxx_loc + vxx
            gyy_loc = gyy_loc + vyy
            gzz_loc = gzz_loc + vzz
            gyx_loc = gyx_loc + vyx
            gzx_loc = gzx_loc + vzx
            gzy_loc = gzy_loc + vzy
         end do
         if (n_not_done == 0) exit
      end do
      if (n_not_done > 0) n_failed = n_failed + 1

      gxx = gxx + gxx_loc
      gyy = gyy + gyy_loc
      gzz = gzz + gzz_loc
      gyx = gyx + gyx_loc
      gzx = gzx + gzx_loc
      gzy = gzy + gzy_loc
   end do
!!$acc wait
   !write(*,*) 'n_not_done 2 = ',n_not_done
   ! done = (n_not_done == 0)
!         call MPI_ALLREDUCE(MPI_IN_PLACE,done,1,MPI_LOGICAL,MPI_LAND,
!     $    COMM_TINKER,ierr)
!
   ! end do
!      call commrattleend
!      call MPI_ALLREDUCE(MPI_IN_PLACE,virtemp,9,MPI_TPREC,MPI_SUM,
!     $ COMM_TINKER,ierr)

!
!     molecules whose constraints are not met after maxiter iterations
!
!$acc wait
   if (n_failed > 0) then
      rat_failed = n_failed
      if (rat_stop) then
         write (iout,10)
10       format (/,' RATTLE2  --  Warning, Velocity Constraints',&
            &' not Satisfied')
         call fatal
      end if
   end if
!
!     constraint virial into the virial of the step, into virdrift or
!     nowhere (rat_vir_mode); the sums restart from zero in every case
!
   mode = rat_vir_mode
   if (.not.use_virial) mode = RatVirNone
!$acc serial async present(vir,virdrift,gxx,gyy,gzz,gyx,gzx,gzy)
   if (mode == RatVirStep) then
      vir(1,1) = vir(1,1) - gxx
      vir(2,1) = vir(2,1) - gyx
      vir(3,1) = vir(3,1) - gzx
      vir(1,2) = vir(1,2) - gyx
      vir(2,2) = vir(2,2) - gyy
      vir(3,2) = vir(3,2) - gzy
      vir(1,3) = vir(1,3) - gzx
      vir(2,3) = vir(2,3) - gzy
      vir(3,3) = vir(3,3) - gzz
   else if (mode == RatVirDrift) then
      virdrift(1,1) = -gxx
      virdrift(2,1) = -gyx
      virdrift(3,1) = -gzx
      virdrift(1,2) = -gyx
      virdrift(2,2) = -gyy
      virdrift(3,2) = -gzy
      virdrift(1,3) = -gzx
      virdrift(2,3) = -gzy
      virdrift(3,3) = -gzz
   end if
   gxx = 0.0_re_p
   gyy = 0.0_re_p
   gzz = 0.0_re_p
   gyx = 0.0_re_p
   gzx = 0.0_re_p
   gzy = 0.0_re_p
!$acc end serial




!
   return
end
!
!     "rattle_drift" applies the constraints after a drift of the BAOAB
!     integrators: positions (with the velocity correction), then
!     velocities. The velocities before the drift satisfy the velocity
!     constraints, so the correction of rattle2 is the centripetal part of
!     the constraint forces: its virial goes to virdrift, added to the
!     virial of the step after the next kick (rattle_add_drift), since the
!     next force evaluation resets the virial
!
subroutine rattle_drift (dt)
   use freeze, only: RatVirDrift, RatVirStep, rat_vir_mode
   implicit none
   real(r_p) dt
   call rattle (dt)
   rat_vir_mode = RatVirDrift
   call rattle2 (dt)
   rat_vir_mode = RatVirStep
end
!
!     "rattle_add_drift" adds the constraint virial of the last drift to
!     the virial of the step
!
subroutine rattle_add_drift
   use freeze, only: virdrift
   use virial, only: use_virial, vir
   implicit none
   if (.not.use_virial) return
!$acc serial async present(vir,virdrift)
   vir(:,:) = vir(:,:) + virdrift(:,:)
!$acc end serial
end
!
!     "rattle2_novir" projects the velocities onto the constraints without
!     constraint virial (velocities that do not come from forces: initial
!     velocities, Langevin noise)
!
subroutine rattle2_novir (dt)
   use freeze, only: RatVirNone, RatVirStep, rat_vir_mode
   implicit none
   real(r_p) dt
   rat_vir_mode = RatVirNone
   call rattle2 (dt)
   rat_vir_mode = RatVirStep
end
!
!     "rattle_positions" projects the positions onto the constraints (SHAKE
!     with themselves as reference), the velocities unchanged
!
subroutine rattle_positions
   use atomsMirror, only: n, save_atoms_pos
   use moldyn, only: v
   use tinheader, only: re_p
   implicit none
   integer i, j
   real(r_p) unit_dt
   real(r_p), allocatable :: v_kept(:,:)
   allocate (v_kept(3,n))
!$acc data create(v_kept)
!$acc parallel loop collapse(2) async default(present)
   do i = 1, n
      do j = 1, 3
         v_kept(j,i) = v(j,i)
      end do
   end do
   unit_dt = 1.0_re_p
   call save_atoms_pos
   call rattle (unit_dt)
!$acc parallel loop collapse(2) async default(present)
   do i = 1, n
      do j = 1, 3
         v(j,i) = v_kept(j,i)
      end do
   end do
!$acc wait
!$acc end data
   deallocate (v_kept)
end
!
!    subroutine initmpirattle : build the arrays to communicate positions of atoms
!    during the calculation of the constrains using the rattle algorithm
!
!
subroutine initmpirattle
   use atmlst
   use atomsMirror
   use domdec
   use parallel, only: get_domain_comm
   use freeze
   use mpole
   use mpi
   implicit none
   integer ierr,iloc,iglob,j,proc
   integer i,iproc,tag,ia,ib
   integer count1
   integer status(MPI_STATUS_SIZE)
   integer, allocatable :: count(:)
   integer, allocatable :: reqrec(:),reqsend(:)
   allocate (count(nproc))
   allocate (reqsend(nproc))
   allocate (reqrec(nproc))
!
   count = 0
!
!     deal with constrains communications
!
   if (allocated(bufrat1)) deallocate (bufrat1)
   allocate (bufrat1(nbloc))
   if (allocated(bufrat2)) deallocate (bufrat2)
   allocate (bufrat2(nbloc))
   if (allocated(buflenrat1)) deallocate (buflenrat1)
   allocate (buflenrat1(nproc))
   buflenrat1 = 0
   if (allocated(buflenrat2)) deallocate (buflenrat2)
   allocate (buflenrat2(nproc))
   buflenrat2 = 0
   if (allocated(bufbegrat1)) deallocate (bufbegrat1)
   allocate (bufbegrat1(nproc))
   bufbegrat1 = 0
   if (allocated(bufbegrat2)) deallocate (bufbegrat2)
   allocate (bufbegrat2(nproc))
   bufbegrat2 = 0
!
   do iloc = 1, nratloc
      i = ratglob(iloc)
      ia = irat(1,i)
      ib = irat(2,i)
      if (repart(ia).ne.rank) then
         buflenrat2(repart(ia)+1) = buflenrat2(repart(ia)+1)+1
      end if
      if (repart(ib).ne.rank) then
         buflenrat2(repart(ib)+1) = buflenrat2(repart(ib)+1)+1
      end if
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
!
   do iloc = 1, nratloc
      i = ratglob(iloc)
      ia = irat(1,i)
      ib = irat(2,i)
      if (repart(ia).ne.rank) then
         bufrat2(bufbegrat2(repart(ia)+1)+count(repart(ia)+1))=&
            &ia
         count(repart(ia)+1) = count(repart(ia)+1) + 1
      end if
      if (repart(ib).ne.rank) then
         bufrat2(bufbegrat2(repart(ib)+1)+count(repart(ib)+1))=&
            &ib
         count(repart(ib)+1) = count(repart(ib)+1) + 1
      end if
   end do
!
!     send and receive sizes of the buffers
!
   do i = 1, nneig_send
      if (pneig_send(i).ne.rank) then
         tag = nproc*rank + pneig_send(i) + 1
         call MPI_IRECV(buflenrat1(pneig_send(i)+1),1,MPI_INT,&
            &pneig_send(i),tag,get_domain_comm(),reqrec(i),ierr)
      end if
   end do
   do i = 1, nneig_recep
      if (pneig_recep(i).ne.rank) then
         tag = nproc*pneig_recep(i) + rank + 1
         call MPI_ISEND(buflenrat2(pneig_recep(i)+1),1,MPI_INT,&
            &pneig_recep(i),tag,get_domain_comm(),reqsend(i),ierr)
      end if
   end do
!
   do i = 1, nneig_send
      if (pneig_send(i).ne.rank) then
         tag = nproc*rank + pneig_send(i) + 1
         call MPI_WAIT(reqrec(i),status,ierr)
      end if
   end do
   do i = 1, nneig_recep
      if (pneig_recep(i).ne.rank) then
         tag = nproc*pneig_recep(i) + rank + 1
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
         tag = nproc*rank + pneig_send(i) + 1
         call MPI_IRECV(bufrat1(bufbegrat1(pneig_send(i)+1)),&
            &buflenrat1(pneig_send(i)+1),&
            &MPI_INT,pneig_send(i),tag,get_domain_comm(),reqrec(i),ierr)
      end if
   end do
   do i = 1, nneig_recep
      if (pneig_recep(i).ne.rank) then
         tag = nproc*pneig_recep(i) + rank + 1
         call MPI_ISEND(bufrat2(bufbegrat2(pneig_recep(i)+1)),&
            &buflenrat2(pneig_recep(i)+1),MPI_INT,pneig_recep(i),tag,&
            &get_domain_comm(),reqsend(i),ierr)
      end if
   end do
!
   do i = 1, nneig_send
      if (pneig_send(i).ne.rank) then
         tag = nproc*rank + pneig_send(i) + 1
         call MPI_WAIT(reqrec(i),status,ierr)
      end if
   end do
   do i = 1, nneig_recep
      if (pneig_recep(i).ne.rank) then
         tag = nproc*pneig_recep(i) + rank + 1
         call MPI_WAIT(reqsend(i),status,ierr)
      end if
   end do
!
   deallocate (reqsend)
   deallocate (reqrec)
   deallocate (count)
   return
end
!
!     subroutine commrattleinit : deal with necessary comms before rattle iterations
!
subroutine commrattleinit
   use atoms
   use domdec
   use parallel, only: get_domain_comm
   use freeze
   use moldyn
   use mpi
   use tinheader ,only: ti_p,re_p
   implicit none
   integer i,j,proc,ierr,iglob,iloc
   integer tag,status(MPI_STATUS_SIZE)
   integer, allocatable :: reqrec(:),reqsend(:)
   real(t_p), allocatable :: buffermpi1(:,:),buffermpi2(:,:)
!
   allocate (reqrec(nproc))
   allocate (reqsend(nproc))
   allocate (buffermpi1(9,max(nbloc,1)))
   buffermpi1 = 0_ti_p
   allocate (buffermpi2(9,max(nbloc,1)))
   buffermpi2 = 0_ti_p
!
!     Begin the reception of the constrained atoms
!
   do i = 1, nneig_recep
      proc = pneig_recep(i)
      if (proc.ne.rank) then
         tag = nproc*rank + proc + 1
         call MPI_IRECV(buffermpi1(1,bufbegrat2(proc+1)),&
            &9*buflenrat2(proc+1),&
            &MPI_TPREC,proc,tag,get_domain_comm(),reqrec(i),ierr)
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
         tag = nproc*proc + rank + 1
         call MPI_ISEND(buffermpi2(1,bufbegrat1(proc+1)),&
            &9*buflenrat1(proc+1),MPI_TPREC,proc,tag,get_domain_comm(),&
            &reqsend(i),ierr)
      end if
   end do
!
   do i = 1, nneig_send
      proc = pneig_send(i)
      if (proc.ne.rank) then
         tag = nproc*proc + rank + 1
         call MPI_WAIT(reqsend(i),status,ierr)
      end if
   end do
!
   do i = 1, nneig_recep
      proc = pneig_recep(i)
      if (proc.ne.rank) then
         tag = nproc*rank + proc + 1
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
!$acc update device(x(:),y(:),z(:),v,xold,yold,zold)
!
   deallocate (buffermpi2)
   deallocate (buffermpi1)
   deallocate (reqsend)
   deallocate (reqrec)
   return
end
!
!     subroutine commrattleend : deal with necessary comms after rattle iterations
!
subroutine commrattleend
   use atoms
   use domdec
   use parallel, only: get_domain_comm
   use freeze
   use moldyn
   use mpi
   implicit none
   integer i,j,proc,ierr,iglob
   integer tag,status(MPI_STATUS_SIZE)
   integer, allocatable :: reqrec(:),reqsend(:)
   real(t_p), allocatable :: buffermpi1(:,:),buffermpi2(:,:)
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
         tag = nproc*rank + proc + 1
         call MPI_IRECV(buffermpi2(1,bufbegrat1(proc+1)),&
            &9*buflenrat1(proc+1),&
            &MPI_TPREC,proc,tag,get_domain_comm(),reqrec(i),ierr)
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
         tag = nproc*proc + rank + 1
         call MPI_ISEND(buffermpi1(1,bufbegrat2(proc+1)),&
            &9*buflenrat2(proc+1),MPI_TPREC,proc,tag,get_domain_comm(),&
            &reqsend(i),ierr)
      end if
   end do
!
   do i = 1, nneig_recep
      proc = pneig_recep(i)
      if (proc.ne.rank) then
         tag = nproc*proc + rank + 1
         call MPI_WAIT(reqsend(i),status,ierr)
      end if
   end do
!
   do i = 1, nneig_send
      proc = pneig_send(i)
      if (proc.ne.rank) then
         tag = nproc*rank + proc + 1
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
