!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine prtdyn  --  output of MD restart information  ##
!     ##                                                           ##
!     ###############################################################
!
!
!> @file prtdyn.f90
!> @brief Output of the molecular dynamics restart file.
!
!> @brief Writes the information needed to restart a molecular dynamics
!> trajectory to the file (filename)(suffix).dyn.
!>
!> The file holds the number of atoms and title, the box lengths and
!> angles, the global positions (x, y, z), velocities (v), accelerations
!> (a), alternate accelerations (aalt) and the periodic wrap indices
!> (pbcwrapindex) of all atoms, then, with a Langevin piston (use_piston),
!> the piston state: its pressure control type (prestyp), number of
!> degrees of freedom and velocities (npiston, vpiston), and the pressure
!> and the (symmetrized) stress tensor of the step, with which baoab kicks
!> the piston at the start of the next step.
!> The fastest accelerations of RESPA1 (aalt2) are not saved: mdinit
!> recomputes them from the positions. An existing file is overwritten.
!> @param[in] suffix suffix appended to filename before .dyn (empty, or
!>                   _repsNNN for replicas)
!> @ingroup io
subroutine prtdyn(suffix)
   use atoms
   use bath, only: use_piston, prestyp, npiston, vpiston
   use boxes
   use files
   use group
   use mdstuf
   use mdstuf1, only: pres, stress
   use moldyn
   use titles
   implicit none
   character(*), intent(in) :: suffix
   integer i,idyn
   integer freeunit
   logical exist
   character*2 atmc
   character*40 fstr
   character*240 dynfile

!
!     update an existing restart file or open a new one
!
   idyn = freeunit ()
   dynfile = filename(1:leng)//trim(suffix)//'.dyn'
   inquire (file=dynfile,exist=exist)
   if (exist) then
      open (unit=idyn,file=dynfile,status='old')
      rewind (unit=idyn)
   else
      open (unit=idyn,file=dynfile,status='new')
   end if
!
!     save the number of atoms and the title string
!
   fstr = '('' Number of Atoms and Title :'')'
   write (idyn,fstr(1:32))
   atmc = 'i6'
   if (n .ge. 100000)  atmc = 'i7'
   if (n .ge. 1000000)  atmc = 'i8'
   if (ltitle .eq. 0) then
      fstr = '('//atmc//')'
      write (idyn,fstr(1:4))  n
   else
      fstr = '('//atmc//',2x,a)'
      write (idyn,fstr(1:9))  n,title(1:ltitle)
   end if
!
!     save the periodic box edge lengths and angles
!
   fstr = '('' Periodic Box Dimensions :'')'
   write (idyn,fstr(1:30))
   fstr = '(3d26.16)'
   write (idyn,fstr(1:9))  xbox,ybox,zbox
   write (idyn,fstr(1:9))  alpha,beta,gamma
!
!     save the atomic positions, velocities and accelerations
!
   fstr = '('' Current Atomic Positions :'')'
   write (idyn,fstr(1:31))
   fstr = '(3d26.16)'
   do i = 1, n
      write (idyn,fstr(1:9))  x(i),y(i),z(i)
   end do
   fstr = '('' Current Atomic Velocities :'')'
   write (idyn,fstr(1:32))
   fstr = '(3d26.16)'
   do i = 1, n
      write (idyn,fstr(1:9))  v(1,i),v(2,i),v(3,i)
   end do
   fstr =  '('' Current Atomic Accelerations :'')'
   write (idyn,fstr(1:36))
   fstr = '(3d26.16)'
   do i = 1, n
      write (idyn,fstr(1:9))  a(1,i),a(2,i),a(3,i)
   end do
   fstr =  '('' Alternate Atomic Accelerations :'')'
   write (idyn,fstr(1:38))
   fstr = '(3d26.16)'
   do i = 1, n
      write (idyn,fstr(1:9))  aalt(1,i),aalt(2,i),aalt(3,i)
   end do
!      fstr =  '('' Alternate 2 Atomic Accelerations :'')'
!      write (idyn,fstr(1:40))
!      fstr = '(3d26.16)'
!      do i = 1, n
!         write (idyn,fstr(1:9))  aalt2(1,i),aalt2(2,i),aalt2(3,i)
!      end do
   fstr =  '('' pbc wrap index :'')'
   write (idyn,fstr(1:21))
   fstr = '(3i8)'
   do i = 1, n
      write (idyn,fstr(1:9))  pbcwrapindex(1,i),pbcwrapindex(2,i)&
      &,pbcwrapindex(3,i)
   end do
!
!     save the state of the Langevin piston (readdyn skips it if missing)
!
   if (use_piston) then
      fstr =  '('' Langevin Piston State :'')'
      write (idyn,fstr(1:28))
      fstr = '(1x,a9,i3)'
      write (idyn,fstr(1:10))  prestyp,npiston
      fstr = '(3d26.16)'
      write (idyn,fstr(1:9))  (vpiston(i),i=1,npiston)
      write (idyn,fstr(1:9))  pres
      write (idyn,fstr(1:9))  stress(1,1),stress(2,2),stress(3,3)
      write (idyn,fstr(1:9))  0.5d0*(stress(1,2)+stress(2,1)),&
      &0.5d0*(stress(1,3)+stress(3,1)),0.5d0*(stress(2,3)+stress(3,2))
   end if
!
!     close the dynamics trajectory restart file
!
   close (unit=idyn)
   return
end
