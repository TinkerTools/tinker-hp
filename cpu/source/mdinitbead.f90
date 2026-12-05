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
!> @file mdinitbead.f90
!> @brief Initialization of the bead positions, velocities and forces of a PIMD trajectory.
!
!> @brief Initializes the velocities and positions of the beads for a
!> path integral molecular dynamics trajectory, including restarts.
!>
!> For each bead, reads the restart file filename_beadsNNN.dyn if it exists
!> (all of them or none must exist), otherwise starts the bead at the
!> classical positions with velocities drawn from a Gaussian at the
!> temperature nbeads*kelvin. The forces (full or fast, and slow for
!> BAOABRESPA) come from the accelerations left by mdinit or the restart
!> file. On restart, the classical positions become the centroid and the
!> domain decomposition and neighbor lists are rebuilt. Then splits the
!> local atoms into normal mode slices (update_nlocpi), initializes the QTB
!> (qtbinit, with the QTB thermostat) for these local atoms, transforms to
!> normal modes and, without PIQTB, sets the TRPMD friction of each normal
!> mode (gamma_friction). Collective over the MPI processes.
!> @param[in,out] polymer ring polymer whose positions, velocities and forces are set
!> @ingroup nqe
subroutine mdinitbead(polymer)
   use atmtyp
   use atoms
   use bath
   use beads
   use bound
   use commstuffpi
   use couple
   use domdec
   use files
   use keys
   use langevin, only: gamma_friction,gamma
   use freeze
   use inform
   use iounit
   use math
   use mdstuf
   use molcul
   use moldyn
   use mpole
   use neigh
   use qtb
   use units
   use uprior
   use usage
   implicit none
   type(POLYMER_COMM_TYPE), intent(inout) :: polymer
   integer i,j,idyn,iglob,ibead
   integer lext,freeunit
   real*8 wt
   logical exist
   character*7 ext
   character*240 dynfile
   character*3 numberbeads
   logical restart
   interface
      !> @brief Interface of the normal function (standard Gaussian random number).
      !> @return random number from a normal distribution of zero mean and unit variance
      !> @ingroup utils
      function normal ()
         real*8 normal
      end function
   end interface
!
   if (deb_Path) write(iout,*), 'mdinitbead '
!

!
!     try to restart using prior velocities and accelerations
!
   restart=.FALSE.
   do ibead=1,nbeads
      write(numberbeads, '(i3.3)') ibead
      dynfile = filename(1:leng)//'_beads'//numberbeads//'.dyn'
      call version (dynfile,'old')
      inquire (file=dynfile,exist=exist)

      if(ibead>1 .and. (exist.neqv.restart)) then
         if(ranktot==0) write(iout,'(a)') " Error: the restart files"&
         &//" of some beads are missing"
         call fatal_all
      endif
      restart=exist

      if (exist) then
         if(ranktot==0) then
            write(*,*) " --- Tinker-HP loading Restart file "&
            &//trim(dynfile)//"  ---"
         endif
         idyn = freeunit ()
         open (unit=idyn,file=dynfile,status='old')
         rewind (unit=idyn)
         call readdyn (idyn)
         close (unit=idyn)
      else
!
!       set the velocities; all the beads start at the classical
!       positions, where mdinit computed the accelerations
!
         do i = 1, nloc
            iglob = glob(i)
            if (use(iglob)) then
!                 speed = maxwell (mass(iglob),nbeads*kelvin)
!                 call ranvec (vec)
               do j = 1, 3
                  v(j,iglob)=normal()*sqrt(nbeads&
                  &*kelvin*boltzmann/mass(iglob))
!                    v(j,iglob) = speed * vec(j)
!                   if(i==1 .AND. j==1) write(0,*) ranktot,v(j,iglob)
               end do
            else
               do j = 1, 3
                  v(j,iglob) = 0.0d0
               end do
            end if
         end do
!           deallocate (derivs)
!           if (nuse .eq. n)  call mdrest (0)
      end if

      do iglob=1,n
         polymer%pos(1,iglob,ibead)=x(iglob)
         polymer%pos(2,iglob,ibead)=y(iglob)
         polymer%pos(3,iglob,ibead)=z(iglob)
         polymer%vel(:,iglob,ibead)=v(:,iglob)
      enddo
!
!     forces holds the full (BAOAB) or the fast (BAOABRESPA) forces,
!     forces_slow the slow ones: the restart files store them as the
!     current and alternate accelerations, while mdinit leaves the slow
!     RESPA accelerations in a and the fast ones in aalt
!
      if (exist .or. integrate.ne.'BAOABRESPA') then
         do iglob=1,n
            wt=mass(iglob)/convert
            polymer%forces(:,iglob,ibead)=a(:,iglob)*wt
            polymer%forces_slow(:,iglob,ibead)=aalt(:,iglob)*wt
         enddo
      else
         do iglob=1,n
            wt=mass(iglob)/convert
            polymer%forces(:,iglob,ibead)=aalt(:,iglob)*wt
            polymer%forces_slow(:,iglob,ibead)=a(:,iglob)*wt
         enddo
      endif
!
!       check for any prior dynamics coordinate sets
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
      do iglob=1,n
         !iglob=glob(i)
         x(iglob)=0.d0
         y(iglob)=0.d0
         z(iglob)=0.d0
         do ibead=1,nbeads
            x(iglob)=x(iglob)+polymer%pos(1,iglob,ibead)
            y(iglob)=y(iglob)+polymer%pos(2,iglob,ibead)
            z(iglob)=z(iglob)+polymer%pos(3,iglob,ibead)
         enddo
         x(iglob)=x(iglob)/real(nbeads,8)
         y(iglob)=y(iglob)/real(nbeads,8)
         z(iglob)=z(iglob)/real(nbeads,8)
      enddo
      call ddpme3d
      call reinitnl(0)
      call reassignpme(.true.)
      call mechanic_init_para
      call allocstep
      call nblist(0)
   endif
!
!     slices of the local atoms for the normal modes: allocpi made them
!     before mdinit, which redistributes the atoms when it reads a
!     classical restart, and the bead restart redistributes them again
!
   call update_nlocpi(nloc)
!
!     the QTB data of the local atoms (mdinit leaves it to PIMD)
!
   if (qtb_thermostat) call qtbinit(dt/dinter/dshort)

   call comm_for_normal_modes(polymer,polymer%pos&
   &,polymer%vel,polymer%forces,polymer%forces_slow )
   call update_normal_modes_pi(polymer)

   if(integrate.eq.'BAOABRESPA') then
      call set_eigforces_pi(polymer,polymer%forces_slow)
   else
      call set_eigforces_pi(polymer,polymer%forces)
   endif

   if(.not. piqtb) then
      if(allocated(gamma_friction)) then
         deallocate(gamma_friction)
      endif
      allocate(gamma_friction(nbeads))
      if(default_lambda_trpmd) lambda_trpmd = 1.0d0
      do ibead=1,nbeads
         gamma_friction(ibead) = max(gamma,lambda_trpmd*omkpi(ibead))
      enddo
   endif



end
!
