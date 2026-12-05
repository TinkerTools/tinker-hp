!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine mdinitbead  --  initialize a pimd trajectory  ##
!     ##                                                           ##
!     ###############################################################
!
!
!     "mdinitbead" initializes the velocities and positions
!     for a molecular pimd trajectory, including restarts
!
!
#include "tinker_macro.h"
subroutine mdinitbead(dt,polymer)
   use atmtyp
   use atomsMirror
   use bath
   use beads
   use bound
   use boxes, only: xbox,ybox,zbox,alpha,beta,b_gamma=>gamma
   use couple
   use domdec
   use files
   use freeze
   use inform
   use iounit
   use langevin
   use qtb
   use math
   use mdstuf
   use molcul
   use moldyn
   use mpole
   use neigh
   use units
   use uprior
   use usage
   use random_mod
   use mdevice, only: main_work
   use mpi, only: MPI_COMM_WORLD
   use parallel, only: exchange_polymer_normal_modes
   use restart, only: read_restart
   use status, only: failed, status_t
   use utilbaoabpi, only: colvars_step_zero_pi

   implicit none
   integer :: ibead
   real(r_p), intent(in) :: dt
   type(POLYMER_COMM_TYPE), intent(inout) :: polymer
   integer i,j,k,iglob,nh
   integer next
   integer lext
   integer ierr
   real(r_p) :: e
   real(r_p) :: maxwell,speed
   real(r_p) :: hmax,hmass
   real(r_p) :: sum,dmass
   real(t_p) :: vec(3)
   real(r_p), allocatable :: speedvec(:)
   real(r_p) :: wt
   logical exist,restart,missing_restart,aalt2_present,swap
   character*7 ext
   character*20 keyword
   character*240 dynfile
   character*120 record
   character*120 string
   character*3 numberbeads
   type(status_t) :: restart_status

   interface
      subroutine maxwell_shared (mass,temper,count,max_result,stream_)
         integer  ,intent(in ):: count
         real(r_p),intent(in ):: mass(*)
         real(r_p),intent(in ):: temper
         real(r_p),intent(out):: max_result(*)
         integer  ,intent(in ),optional:: stream_
      end subroutine
      function maxwell (mass,temper)
         real(r_p) maxwell
         real(r_p) mass
         real(r_p) temper
      end function
   end interface

!
!     try to restart using prior velocities and accelerations
!
   restart = .false.
   missing_restart = .false.
   do ibead = 1,nbeads
      write(numberbeads, '(i3.3)') ibead
      dynfile = filename(1:leng)//'_beads'//numberbeads//'.dyn'
      call version (dynfile,'old')
      inquire (file=dynfile,exist=exist)

      restart = restart .or. exist
      missing_restart = missing_restart .or. .not.exist
   enddo

   if (restart .and. missing_restart) then
      if(ranktot==0) then
         write(0,*) "Error: not all beads can be restarted!"
      endif
      call fatal
   endif

   do ibead = 1,nbeads
      write(numberbeads, '(i3.3)') ibead
      dynfile = filename(1:leng)//'_beads'//numberbeads//'.dyn'
      call version (dynfile,'old')

      if (restart) then
         if(ranktot==0) then
            write(*,*) " --- Tinker-HP loading Restart file "&
               &//trim(dynfile)//"  ---"
         endif
         call read_restart(trim(dynfile),n,xbox,ybox,zbox,alpha,beta,b_gamma,&
            &x,y,z,v,a,aalt,aalt2,aalt2_present,restart_status)
         if (failed(restart_status)) then
            if (ranktot == 0) write (iout,'(/,a)') trim(restart_status%message)
            call fatal
         endif
         call lattice
!$acc update device(x(:),y(:),z(:),v,a,aalt,aalt2)
         call reCast_position
!$acc wait
         call download_position

      else
!
!       set the velocities; all the beads start at the classical
!       positions, where mdinit computed the accelerations
!
!$acc data present(glob,mass,v,samplevec) async
!
#ifdef _OPENACC
!        velocities of all the atoms, read by global atom, from the
!        stream shared by all the processes of the simulation
            if (.not.shared_noise_started()) &
               &call start_shared_noise(MPI_COMM_WORLD)
            allocate(speedvec(n))
!$acc data create(speedvec) async
            call rand_unit_shared(samplevec,n,main_work%queue)
            call maxwell_shared(mass,nbeads*kelvin,n,speedvec,main_work%queue)
!$acc parallel loop collapse(2) async
            do i = 1, nloc
               do j = 1, 3
                  iglob = glob(i)
                  if (use(iglob)) then
                     v(j,iglob) = speedvec(iglob)&
                        &* real(samplevec(3*(iglob-1)+j),r_p)
                  else
                     v(j,iglob)    = 0.0_re_p
                  end if
               end do
            end do
!$acc end data
            deallocate(speedvec)
#endif
#ifndef _OPENACC
         if (host_rand_platform) then
!$acc wait
!$acc update host(glob)
            do i = 1, nloc
               iglob = glob(i)
               if (use(iglob)) then
                  speed = maxwell (mass(iglob),nbeads*kelvin)
                  call ranvec (vec)
                  do j = 1, 3
                     v(j,iglob) = speed * real(vec(j),r_p)
                  end do
               else
                  do j = 1, 3
                     v(j,iglob)    = 0.0_re_p
                  end do
               end if
            end do
!$acc update device(v)
         end if
#endif
!$acc end data
      end if

!
!     forces holds the full (BAOAB) or the fast (BAOABRESPA) forces,
!     forces_slow the slow ones: the restart files store them as the
!     current and alternate accelerations, while mdinit leaves the slow
!     RESPA accelerations in a and the fast ones in aalt
!
!     (the restart files give them for all the atoms, mdinit only for
!     the atoms of this process)
!
      swap = integrate.eq.'BAOABRESPA'
!$acc wait
!$acc parallel loop async default(present)
      do iglob=1,n
         wt=mass(iglob)/convert
         polymer%pos(1,iglob,ibead)=x(iglob)
         polymer%pos(2,iglob,ibead)=y(iglob)
         polymer%pos(3,iglob,ibead)=z(iglob)
!$acc loop seq
         do j=1,3
            polymer%vel(j,iglob,ibead)=v(j,iglob)
            if (restart) then
               polymer%forces(j,iglob,ibead)=a(j,iglob)*wt
               polymer%forces_slow(j,iglob,ibead)=aalt(j,iglob)*wt
            else
               polymer%forces(j,iglob,ibead)=0.0_re_p
               polymer%forces_slow(j,iglob,ibead)=0.0_re_p
            end if
         enddo
      enddo
      if (.not.restart) then
!$acc parallel loop async default(present)
         do i=1,nloc
            iglob=glob(i)
            wt=mass(iglob)/convert
!$acc loop seq
            do j=1,3
               if (swap) then
                  polymer%forces(j,iglob,ibead)=aalt(j,iglob)*wt
                  polymer%forces_slow(j,iglob,ibead)=a(j,iglob)*wt
               else
                  polymer%forces(j,iglob,ibead)=a(j,iglob)*wt
                  polymer%forces_slow(j,iglob,ibead)=aalt(j,iglob)*wt
               end if
            enddo
         enddo
      end if
!
!     check for any prior dynamics coordinate sets
!
      i = 0
      exist = .true.
      do while (exist)
         i = i + 1
         lext = 3
         call numeral (i,ext,lext)
         dynfile = filename(1:leng)//'_beads'//numberbeads//&
            &'.'//ext(1:lext)
         inquire (file=dynfile,exist=exist)
         if (.not.exist .and. i.lt.100) then
            lext = 2
            call numeral (i,ext,lext)
            dynfile = filename(1:leng)//'_beads'//numberbeads//&
               &'.'//ext(1:lext)
            inquire (file=dynfile,exist=exist)
         end if
         if (.not.exist .and. i.lt.10) then
            lext = 1
            call numeral (i,ext,lext)
            dynfile = filename(1:leng)//'_beads'//numberbeads//&
               &'.'//ext(1:lext)
            inquire (file=dynfile,exist=exist)
         end if
      end do
      nprior = i - 1
   enddo

   if(restart) then
!$acc parallel loop default(present) async
      do iglob=1,n
         x(iglob)=0.d0
         y(iglob)=0.d0
         z(iglob)=0.d0
!$acc loop seq
         do ibead=1,nbeads
            x(iglob)=x(iglob)+polymer%pos(1,iglob,ibead)
            y(iglob)=y(iglob)+polymer%pos(2,iglob,ibead)
            z(iglob)=z(iglob)+polymer%pos(3,iglob,ibead)
         enddo
         x(iglob)=x(iglob)/real(nbeads,r_p)
         y(iglob)=y(iglob)/real(nbeads,r_p)
         z(iglob)=z(iglob)/real(nbeads,r_p)
      enddo
      call reCast_position
      call ddpme3d
      call reinitnl(0)
      call reassignpme(.false.)
      call mechanicstep(0)
      call allocstep
      call nblist(0)
      call update_nlocpi(nloc)
   endif

   call exchange_polymer_normal_modes(polymer,polymer%pos&
      &,polymer%vel,polymer%forces,polymer%forces_slow )
   call update_normal_modes_pi(polymer)

   if(integrate.eq.'BAOABRESPA') then
      call set_eigforces_pi(polymer,polymer%forces_slow)
   else
      call set_eigforces_pi(polymer,polymer%forces)
   endif
!
!     Colvars step zero on the starting centroid coordinates
!
   call colvars_step_zero_pi(polymer)


   if(.not. piqtb) then
      if(allocated(gamma_friction)) then
!$acc exit data delete(gamma_friction)
         deallocate(gamma_friction)
      endif
      allocate(gamma_friction(nbeads))
      if(default_lambda_trpmd) lambda_trpmd = 1.0
      do ibead=1,nbeads
         gamma_friction(ibead) = max(gamma,lambda_trpmd*omkpi(ibead))
      enddo
!$acc enter data copyin(gamma_friction(:)) async
   endif


end
!
