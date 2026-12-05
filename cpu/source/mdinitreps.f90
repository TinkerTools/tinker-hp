!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #####################################################################
!     ##                                                                 ##
!     ##  subroutine mdinitreps  --  initialize a multiple replicas dyn  ##
!     ##                                                                 ##
!     #####################################################################
!
!
!> @file mdinitreps.f90
!> @brief Restart of a multiple replicas dynamics.
!
!> @brief Tries to restart a multiple replicas dynamics from the restart
!> file of the local replica (filename_repsNNN.dyn).
!>
!> When the file exists, reads it (including the state of a Langevin
!> piston), redoes the domain decomposition and neighbor lists, applies
!> the constraints as mdinit does and, for RESPA1 and BAOABRESPA1,
!> recomputes the fastest accelerations (respa1_fast_accel). Also reads the LAMBDASTART keyword, the starting lambda
!> of each replica (lambdastart), and sets lambda to that of the local
!> replica.
!> @ingroup dynamics
subroutine mdinitreps
   use files
   use freeze, only: use_rattle
   use inform
   use iounit
   use keys
   use mutant
   use replicas
   use bath, only: use_piston, extvol, extvolold
   use boxes, only: volbox
   use domdec, only: rank
   use mdstuf, only: integrate
   use moldyn, only: dt
   implicit none
   integer freeunit,idyn
   integer next
   integer i,j,num
   logical exist
   character*240 dynfile
   character*3 numberreps
   character*20 keyword
   character*240 record
   character*240 string
   real*8, allocatable :: list(:)
!
   if (deb_Path) write(iout,*), 'mdinitreps '
!
!
   write(numberreps, '(i3.3)') rank_reploc
!
!     try to restart using prior velocities and accelerations
!
   dynfile = filename(1:leng)//'_reps'//numberreps//'.dyn'
   call version (dynfile,'old')
   inquire (file=dynfile,exist=exist)
   if (exist) then
      if(rank==0) then
         write(*,*) " --- Tinker-HP loading Restart file "&
         &//trim(dynfile)//"  ---"
      endif
      idyn = freeunit ()
      open (unit=idyn,file=dynfile,status='old')
      rewind (unit=idyn)
      call readdyn (idyn)
      close (unit=idyn)
!
!     the piston volume of mdinit is that of the keyfile box
!
      if (use_piston) then
         extvol = volbox
         extvolold = volbox
      end if
!
!     Do the domain decomposition
!
      call ddpme3d
      call reinitnl(0)
      call reassignpme(.true.)
      call mechanic_up_para(0)
      call allocstep
      call nblist(0)
      if (use_rattle)  call rattle_positions
      if (use_rattle)  call rattle2_novir (dt)
      if ((integrate.eq.'RESPA1').or.(integrate.eq.'BAOABRESPA1'))&
      &call respa1_fast_accel
   endif
!
!     check if we want to start from different lambdas with lambdadyn
!
   allocate (lambdastart(nreps))
   allocate (list(nreps))
   do j = 1, nkey
      next = 1
      record = keyline(j)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:12) .eq. 'LAMBDASTART ') then
         num = 0
         list = 0d0
         string = record(next:240)
         read (string,*,err=20,end=20)  (list(i),i=1,nreps)
20       continue
         lambdastart = list
         lambda = lambdastart(rank_reploc+1)
      endif
   end do
end
!
