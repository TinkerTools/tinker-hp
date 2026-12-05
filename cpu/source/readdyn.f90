!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine readdyn  --  input of MD restart information  ##
!     ##                                                           ##
!     ###############################################################
!
!
!> @file readdyn.f90
!> @brief Input of the molecular dynamics restart file.
!
!> @brief Reads the box, positions, velocities and accelerations of a
!> molecular dynamics restart from an external file.
!>
!> Fills xbox, ybox, zbox, alpha, beta, gamma (then calls lattice),
!> x, y, z, v, a, aalt and, if present, pbcwrapindex. If the file holds
!> the state of a Langevin piston (prtdyn) and the run uses the same
!> piston (isobaric with barostat LANGEVIN, same prestyp, not PIMD),
!> also sets npiston, vpiston, pres and stress (module mdstuf1) and
!> piston_restart; files without it are read as before. The piston state
!> of older files (an isotropic volume velocity or the velocities of the
!> three lengths, with the diagonal of the stress) is read as that of an
!> ISOTROPIC or ANISO piston.
!> Stops if the file is missing, has a wrong number of atoms or a
!> line that cannot be read.
!> @param[in] idyn Fortran unit; if not open, (filename).dyn is opened
!>                 on it and closed at the end
!> @ingroup io
subroutine readdyn (idyn)
   use atoms
   use bath, only: isobaric, barostat, prestyp, npiston, vpiston,&
   &piston_restart
   use beads, only: path_integral_md
   use boxes
   use domdec, only: rank
   use files
   use group
   use iounit
   use mdstuf
   use mdstuf1, only: pres, stress
   use moldyn
   implicit none
   integer i,idyn,ndyn,ios
   integer ianiso,rnp
   real*8 rvol,rpres,rbox(3),rstress(6),rv(6)
   character*9 rtyp
   logical exist,opened,quit,badwrap
   character*240 dynfile
   character*240 record
!
!     open the input file if it has not already been done
!
   inquire (unit=idyn,opened=opened)
   if (.not. opened) then
      dynfile = filename(1:leng)//'.dyn'
      call version (dynfile,'old')
      inquire (file=dynfile,exist=exist)
      if (exist) then
         open (unit=idyn,file=dynfile,status='old')
         rewind (unit=idyn)
      else
         write (iout,10)
10       format (/,' READDYN  --  Unable to Find the Dynamics',&
         &' Restart File')
         call fatal
      end if
   end if
!
!     initialize error handling during reading of the file
!
   i = 0
   quit = .true.
!
!     get the number of atoms and check for consistency
!
   read (idyn,20)
20 format ()
   read (idyn,30)  record
30 format (a240)
   read (record,*,err=250,end=250)  ndyn
   if (ndyn .ne. n) then
      write (iout,40)
40    format (/,' READDYN  --  Restart File has Incorrect',&
      &' Number of Atoms')
      call fatal
   end if
!
!     get the periodic box edge lengths and angles
!
   read (idyn,50)
50 format ()
   read (idyn,60)  record
60 format (a240)
   read (record,*,err=250,end=250)  xbox,ybox,zbox
   read (idyn,70)  record
70 format (a240)
   read (record,*,err=250,end=250)  alpha,beta,gamma
   read (idyn,80)
80 format ()
!
!     set the box volume and additional periodic box values
!
   call lattice
!
   quit = .true.
!
!     get the atomic positions, velocities and accelerations
!
   do i = 1, n
      read (idyn,160)  record
160   format (a240)
      read (record,*,err=250,end=250)  x(i),y(i),z(i)
   end do
   read (idyn,170)
170 format ()
   do i = 1, n
      read (idyn,180)  record
180   format (a240)
      read (record,*,err=250,end=250)  v(1,i),v(2,i),v(3,i)
   end do
   read (idyn,190)
190 format ()
   do i = 1, n
      read (idyn,200)  record
200   format (a240)
      read (record,*,err=250,end=250)  a(1,i),a(2,i),a(3,i)
   end do
   read (idyn,210)
210 format ()
   do i = 1, n
      read (idyn,220)  record
220   format (a240)
      read (record,*,err=250,end=250)  aalt(1,i),aalt(2,i),&
      &aalt(3,i)
   end do
!      read (idyn,230)
!  230 format ()
!      do i = 1, n
!         read (idyn,240)  record
!  240    format (a240)
!         read (record,*,err=250,end=250)  aalt2(1,i),aalt2(2,i),
!     &                                    aalt2(3,i)
!      end do
   read (idyn,230,iostat=ios)
230 format ()
   if (ios == 0) then
!
!     older files wrote the indices with 3i3, which can glue a field of
!     three characters to the previous one: read them with that format
!     then, and as 0 if it overflowed (***)
!
      badwrap = .false.
      do i = 1, n
         read (idyn,240,err=250,end=250)  record
240      format (a240)
         read (record,*,iostat=ios)  pbcwrapindex(1,i)&
         &,pbcwrapindex(2,i),pbcwrapindex(3,i)
         if (ios .ne. 0) then
            read (record,'(3i3)',iostat=ios)  pbcwrapindex(1,i)&
            &,pbcwrapindex(2,i),pbcwrapindex(3,i)
            if (ios .ne. 0) then
               pbcwrapindex(:,i) = 0
               badwrap = .true.
            end if
         end if
      end do
      if (badwrap .and. rank.eq.0)  write (iout,245)
245   format (/,' READDYN  --  Warning, unreadable PBC wrap indices',&
      &' set to 0 (unwrapped output only)')
!
!     state of the Langevin piston, if saved and used by this run
!
      read (idyn,30,iostat=ios)  record
      if (ios == 0 .and. index(record,'Langevin Piston State').ne.0) then
         read (idyn,30,err=250,end=250)  record
         read (record,*,iostat=ios)  ianiso
         if (ios .eq. 0) then
            read (idyn,30,err=250,end=250)  record
            read (record,*,err=250,end=250)  rvol,rpres
            read (idyn,30,err=250,end=250)  record
            read (record,*,err=250,end=250)  rbox(1),rbox(2),rbox(3)
            read (idyn,30,err=250,end=250)  record
            read (record,*,err=250,end=250)  rstress(1),rstress(2),&
            &rstress(3)
            rstress(4:6) = 0d0
            if (ianiso .eq. 1) then
               rtyp = 'ANISO'
               rnp = 3
               rv(1:3) = rbox
            else
               rtyp = 'ISOTROPIC'
               rnp = 1
               rv(1) = rvol
            end if
         else
            read (record,*,err=250,end=250)  rtyp,rnp
            if (rnp.lt.1 .or. rnp.gt.6)  goto 250
            read (idyn,*,err=250,end=250)  (rv(i),i=1,rnp)
            read (idyn,*,err=250,end=250)  rpres
            read (idyn,*,err=250,end=250)  (rstress(i),i=1,6)
         end if
         if (isobaric .and. barostat.eq.'LANGEVIN' .and.&
         &rtyp.eq.prestyp .and. .not.path_integral_md) then
            npiston = rnp
            vpiston(1:rnp) = rv(1:rnp)
            pres = rpres
            do i = 1, 3
               stress(i,i) = rstress(i)
            end do
            stress(1,2) = rstress(4)
            stress(1,3) = rstress(5)
            stress(2,3) = rstress(6)
            stress(2,1) = rstress(4)
            stress(3,1) = rstress(5)
            stress(3,2) = rstress(6)
            piston_restart = .true.
         end if
      end if
   end if
   quit = .false.
250 continue
   if (.not. opened)  close (unit=idyn)
!
!     report any error in reading the dynamics restart file
!
   if (quit) then
      write (iout,260)  i
260   format (/,' READDYN  --  Error in Dynamics Restart',&
      &' File at Atom',i6)
      call fatal
   end if
   return
end
