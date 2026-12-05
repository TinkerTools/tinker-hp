!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  program minimize  --  low storage BFGS Cartesian optimizer  ##
!     ##                                                              ##
!     ##################################################################
!
!
!     "minimize" performs energy minimization in Cartesian coordinate
!     space using a low storage BFGS nonlinear optimization
!
!
#include "tinker_macro.h"
program minimize
   use mpi
   use config, only: raw_cli_t, capture_raw_cli
   use iounit, only: iout
   use mdevice, only: bind_device
   use status, only: status_t, failed
   implicit none
   integer ierr,world_rank
   type(raw_cli_t) raw_cli
   type(status_t) status_value
   call bind_device(status_value)
   if (failed(status_value)) stop 1
   call capture_raw_cli(raw_cli)
   call MPI_INIT(ierr)
   call MPI_COMM_RANK(MPI_COMM_WORLD,world_rank,ierr)
   iout = 6
   call minimize_bis(raw_cli,status_value)
   if (failed(status_value)) then
      if (world_rank.eq.0) write(iout,*) trim(status_value%message)
      call MPI_BARRIER(MPI_COMM_WORLD,ierr)
      call MPI_FINALIZE(ierr)
      stop 1
   end if
   call MPI_BARRIER(MPI_COMM_WORLD,ierr)
   call MPI_FINALIZE(ierr)
end

subroutine minimize_bis(raw_cli,status_value)
   use parallel, only: get_domain_comm
   use atomsMirror
   use config, only: raw_cli_t, config_t, parse_minimize_cli, count_key_records, fetch_key_record
   use domdec
   use deriv  ,only: ftot_l,cDef,dr_stride3,de_tot&
      &,info_forces,comm_forces
   use energi ,only: info_energy, allreduceen
   use files
   use inform
   use iounit
   use interfaces,only: LBFGS
   use mdtraj, only: frame_view_t, write_snapshot
   use output, only: cyclesave
   use scales
   use tinMemory ,only: prmem_requestm
   use usage
   use tinheader ,only: ti_p,re_p
   use mdevice, only: channel_t, finalize_device
   use initialization, only: initialize, minimize_application
   use parallel, only: parallel_t, release, gather_positions, assign_direct
   use structure, only: structure_t
   use status, only: status_t, failed, enrich_status
   use mpi
   implicit none
   integer i,j,ierr
   integer next
   integer iglob
   real(r_p) minimum,minimiz1
   real(r_p) grdmin
   real(r_p) grms
   real(r_p) gnorm
   ! sums over the processes, not in place (cmake/TinkerHPProgramSymbols.map)
   real(r_p) minimum_sum,gnorm_sum
   real(r_p) energy
   real(r_p) eps
   real(r_p), allocatable :: xx(:)
   real(r_p), allocatable :: derivs(:,:)
   logical analytic
   logical write_minimize_xyz
   logical prepare_minimize_xyz
   type(raw_cli_t), intent(in) :: raw_cli
   type(config_t) configuration
   type(structure_t) molecular_structure
   type(parallel_t) platform
   type(channel_t) main_work
   type(frame_view_t) frame
   type(status_t), intent(out) :: status_value
   type(status_t) cleanup_status
   type(status_t) key_status
   character*20 keyword
   character*240 minfile
   character*240 record
   character*240 string
   external energy
   external minimiz1
   external optsave
!
!     get termination criterion as RMS gradient per atom
!
   call parse_minimize_cli(raw_cli,grdmin,status_value)
   if (failed(status_value)) then
      call enrich_status(status_value,'Minimize Command Line')
      return
   end if
   call initialize(minimize_application, raw_cli, configuration, molecular_structure, &
      &platform, main_work, status_value)
   if (failed(status_value)) return
   call nblist(0)
   call allocstep
!
   if (associated(scale)) then
!$acc exit data delete(scale)
      deallocate (scale)
   end if
   allocate (scale(3*n))
!$acc enter data create(scale)
!
!     use either analytical or numerical gradients
!
   analytic = .true.
   eps = 0.00001_re_p
!
!     search the keywords for output frequency parameters
!
   do i = 1, count_key_records()
      next = 1
      call fetch_key_record (i,record,key_status)
      if (failed(key_status)) then
         write (0,'(/,a)') trim(key_status%message)
         call fatal
      end if
      call gettext (record,keyword,next)
      call upcase (keyword)
      string = record(next:240)
      if (keyword(1:9) .eq. 'PRINTOUT ') then
         read (string,*,err=10,end=10)  iprint
      else if (keyword(1:9) .eq. 'WRITEOUT ') then
         read (string,*,err=10,end=10)  iwrite
      else if (keyword(1:7) .eq. 'IWRITE ') then
         read (string,*,err=10,end=10)  iwrite
      end if
10    continue
   end do
!
!     write out a copy of coordinates for later update
!
   write_minimize_xyz = configuration%minimize_xyz_enabled
   prepare_minimize_xyz = write_minimize_xyz
   if (.not.write_minimize_xyz .and. iwrite.gt.0 .and. .not.cyclesave) then
      prepare_minimize_xyz = .true.
   else if (.not.write_minimize_xyz .and. .not.cyclesave) then
      iwrite = 0
   end if
   if (prepare_minimize_xyz) then
      minfile = filename(1:leng)//'.xyz'
      if (rank.eq.0) then
         call version (minfile,'new')
!$acc update host(x,y,z) async
!$acc wait
         frame = frame_view_t(atoms=n,host_global=.true.,x=x,y=y,z=z)
         call write_snapshot(trim(minfile),frame,status_value)
         if (failed(status_value)) goto 900
         outfile = minfile
      end if
   end if
!
!     set scaling parameter for function and derivative values;
!     use square root of median eigenvalue of typical Hessian
!
   set_scale = .true.
!$acc parallel loop async present(scale)
   do i = 1, 3*n
      scale(i) = 12.0_re_p
   end do
!
!     perform dynamic allocation of some local arrays
!
   allocate (xx(3*n))
!$acc enter data create(xx,minimum) async
!
!     scale the coordinates of each active atom
!
!$acc parallel loop async default(present)
   do i = 1, nloc
      iglob = glob(i)
      if (use(iglob)) then
         xx(3*(iglob-1)+1) = x(iglob) * scale(3*(iglob-1)+1)
         xx(3*(iglob-1)+2) = y(iglob) * scale(3*(iglob-1)+2)
         xx(3*(iglob-1)+3) = z(iglob) * scale(3*(iglob-1)+3)
      end if
   end do
!
!     make the call to the optimization routine
!
   call lbfgs (n,xx,minimum,grdmin,minimiz1,optsave)
!
!     unscale the final coordinates for active atoms
!
!$acc parallel loop async default(present)
   do i = 1, nloc
      iglob = glob(i)
      if (use(iglob)) then
         x(iglob) = xx(3*(iglob-1)+1) / scale(3*(iglob-1)+1)
         y(iglob) = xx(3*(iglob-1)+2) / scale(3*(iglob-1)+2)
         z(iglob) = xx(3*(iglob-1)+3) / scale(3*(iglob-1)+3)
      end if
   end do
!
!     compute the final function and RMS gradient values
!
!      if (analytic) then
!         call commstep
   call gather_positions
   call reCast_position
   call assign_direct
   call reassignpme(.false.)
   call reinitnl(0)
   call mechanicstep(0)
   call allocstep
   call nblist(0)
   call gradient (minimum,derivs)
!$acc wait
!$acc update host(minimum)
   call MPI_ALLREDUCE(minimum,minimum_sum,1,MPI_RPREC,&
      &MPI_SUM,MPI_COMM_WORLD,ierr)
   minimum = minimum_sum
   call comm_forces( derivs )
!      else
!         minimum = energy ()
!c         call numgrad (energy,derivs,eps)
!      end if

   !Debug
   if(deb_Force) call info_forces(cDef)
   if(deb_Energy)call info_energy(rank)

   gnorm = 0.0_re_p
   call normp(de_tot(1:,1),3*nloc,gnorm)
!!$acc parallel loop collapse(2) async present(de_tot)
!      do i = 1, nloc; do j = 1, 3
!         iglob = glob(i)
!         if (use(iglob)) then
!            gnorm = gnorm + mdr2md(de_tot(j,i))**2
!         end if
!      end do; end do

   call MPI_ALLREDUCE(gnorm,gnorm_sum,1,MPI_RPREC,&
      &MPI_SUM,get_domain_comm(),ierr)
   gnorm = gnorm_sum
   gnorm = sqrt(gnorm)
   grms  = gnorm / sqrt(real(3*n,r_p))
!
!     perform deallocation of some local arrays
!
!$acc exit data delete(xx,minimum) async
   deallocate (xx)
!
!     write out the final function and gradient values
!
   if (rank.eq.0) then
      if (digits .ge. 8) then
         if (grms .gt. 1.0d-8) then
            write (iout,50)  minimum,grms,gnorm
50          format (/,' Final Function Value :',2x,f20.8,&
               &/,' Final RMS Gradient :',4x,f20.8,&
               &/,' Final Gradient Norm :',3x,f20.8)
         else
            write (iout,60)  minimum,grms,gnorm
60          format (/,' Final Function Value :',2x,f20.8,&
               &/,' Final RMS Gradient :',4x,d20.8,&
               &/,' Final Gradient Norm :',3x,d20.8)
         end if
      else if (digits .ge. 6) then
         if (grms .gt. 1.0d-6) then
            write (iout,70)  minimum,grms,gnorm
70          format (/,' Final Function Value :',2x,f18.6,&
               &/,' Final RMS Gradient :',4x,f18.6,&
               &/,' Final Gradient Norm :',3x,f18.6)
         else
            write (iout,80)  minimum,grms,gnorm
80          format (/,' Final Function Value :',2x,f18.6,&
               &/,' Final RMS Gradient :',4x,d18.6,&
               &/,' Final Gradient Norm :',3x,d18.6)
         end if
      else
         if (grms .gt. 1.0d-4) then
            write (iout,90)  minimum,grms,gnorm
90          format (/,' Final Function Value :',2x,f16.4,&
               &/,' Final RMS Gradient :',4x,f16.4,&
               &/,' Final Gradient Norm :',3x,f16.4)
         else
            write (iout,100)  minimum,grms,gnorm
100         format (/,' Final Function Value :',2x,f16.4,&
               &/,' Final RMS Gradient :',4x,d16.4,&
               &/,' Final Gradient Norm :',3x,d16.4)
         end if
      end if
   end if
!
!     write the final coordinates into a file
!
   if (write_minimize_xyz .and. rank.eq.0) then
!$acc update host(x,y,z) async
!$acc wait
      frame = frame_view_t(atoms=n,host_global=.true.,x=x,y=y,z=z)
      call write_snapshot(trim(minfile),frame,status_value)
      if (failed(status_value)) goto 900
   end if
!
!     perform any final tasks before program exit
!
900 continue
   call final(status_value)
   call finalize_device(cleanup_status)
   call release(platform, cleanup_status)
   if (failed(cleanup_status)) status_value = cleanup_status
end
!
!
!     ###############################################################
!     ##                                                           ##
!     ##  function minimiz1  --  energy and gradient for minimize  ##
!     ##                                                           ##
!     ###############################################################
!
!
!     "minimiz1" is a service routine that computes the energy and
!     gradient for a low storage BFGS optimization in Cartesian
!     coordinate space
!
!
function minimiz1 (xx,g)
   use sizes
   use atomsMirror
   use domdec
   use deriv  ,only:info_forces,cDef,ftot_l,comm_forces,get_ftot&
              ,de_tot,dr_stride3
   use energi ,only:info_energy,allreduceen
   use inform
   use scales
   use tinheader,only: re_p
   use tinMemory,only:mipk,mem_set
   use usage
   use utils  ,only:set_to_zero1m
   use mdevice,only:main_work
   use parallel,only: gather_positions, assign_direct
   use mpi
   implicit none
   integer i,iglob,ierr
   real(r_p) minimiz1
   real(r_p) energy,e
   real(r_p) eps
   real(r_p) xx(*)
   real(r_p) g(*)
   real(r_p), allocatable :: derivs(:,:)
   mdyn_rtyp  zero_md
   integer(mipk) siz_
   logical analytic
   external energy
   parameter(zero_md=0)
!
!     use either analytical or numerical gradients
!
   analytic = .true.
   eps = 0.00001_re_p
   if (deb_Path) write(*,'(x,a)') 'minimiz1'
!
!     translate optimization parameters to atomic coordinates
!
!$acc parallel loop async default(present)
   do i = 1, nloc
      iglob = glob(i)
      if (use(iglob)) then
         x(iglob) = xx(3*(iglob-1)+1) / scale(3*(iglob-1)+1)
         y(iglob) = xx(3*(iglob-1)+2) / scale(3*(iglob-1)+2)
         z(iglob) = xx(3*(iglob-1)+3) / scale(3*(iglob-1)+3)
      end if
   end do
!
!      call commstep
   call gather_positions
   call reCast_position
   call assign_direct
   call reassignpme(.false.)
!
!     perform dynamic allocation of some local arrays
!
   allocate (derivs(3,nbloc))
!$acc enter data create(derivs,e)
   call set_to_zero1m(derivs,size(derivs),main_work%queue)
   call reinitnl(0)
   call mechanicstep(0)
   call allocstep
   call nblist(0)
!
!     compute and store the energy and gradient
!
!      if (analytic) then
   call gradient (e,derivs)
   call comm_forces(derivs)
!      else
!         e = energy ()
!         call numgrad (energy,derivs,eps)
!      end if
   if (ftot_l) then
      siz_ = dr_stride3
      call get_ftot(derivs,nbloc)
      call mem_set (de_tot(1:siz_,1),zero_md,siz_,main_work%stream)
!$acc wait(main_work%queue)
   end if
   call allreduceen(e)

   !Debug
   if(deb_Force)  call info_forces(cDef)
   if(deb_Energy) call info_energy(rank)
!$acc update host(e) async
!
!     store Cartesian gradient as optimization gradient
!
!$acc parallel loop async default(present)
   do i = 1, nloc
      iglob = glob(i)
      if (use(iglob)) then
         g(3*(iglob-1)+1) = derivs(1,i) / scale(3*(iglob-1)+1)
         g(3*(iglob-1)+2) = derivs(2,i) / scale(3*(iglob-1)+2)
         g(3*(iglob-1)+3) = derivs(3,i) / scale(3*(iglob-1)+3)
      end if
   end do

!$acc wait
   minimiz1 = e
!
!     perform deallocation of some local arrays
!
!$acc exit data delete(derivs,e)
   deallocate (derivs)
end
