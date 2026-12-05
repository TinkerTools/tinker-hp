!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  subroutine optsave  --  save optimization info and results  ##
!     ##                                                              ##
!     ##################################################################
!
!
!> @file optsave.f90
!> @brief Output of intermediate results during an optimization.
!
!> @brief Writes the intermediate coordinates of an optimization and
!> checks for a user requested termination.
!>
!> Only Cartesian coordinates are handled: the optimization variables
!> (scaled by scale) of the active atoms and x, y, z of the inactive ones
!> are copied to xwrite, ywrite, zwrite (x, y, z are not changed), then
!> written with prtxyz to the archive (.arc), to a numbered cycle file or
!> to outfile. The calculation stops (fatal) if a file
!> tinker.end or (filename).end exists; the latter is deleted.
!> Called by lbfgs on rank 0.
!> @param[in] ncycle current optimization cycle, used for the numbered file
!> @param[in] xx scaled optimization variables, 3 per atom, complete (all
!>               the atoms) on the calling process
!> @ingroup optimization
subroutine optsave (ncycle,xx)
   use atoms
   use domdec
   use files
   use iounit
   use math
   use output
   use scales
   use usage
   use mpi
   implicit none
   integer i,iopt,iend
   integer ncycle
   integer lext,freeunit
   real*8 xx(*)
   logical exist
   character*7 ext
   character*240 optfile
   character*240 endfile
!
!
!     nothing to do if coordinate type is undefined
!
   if (coordtype .eq. 'NONE')  return
!
!     check scaling factors for optimization parameters
!
   if (.not. set_scale) then
      set_scale = .true.
      if (coordtype .eq. 'CARTESIAN') then
         do i = 1, 3*n
            scale(i) = 1.0d0
         end do
      end if
!         else if (coordtype .eq. 'INTERNAL') then
!            do i = 1, nomega
!               scale(i) = 1.0d0
!            end do
!         end if
   end if
!
!     transform optimization parameters back to coordinates, into
!     xwrite, ywrite, zwrite (which prtxyz prints) for all the atoms
!
   if (coordtype .eq. 'CARTESIAN') then
      do i = 1, n
         if (use(i)) then
            xwrite(i) = xx(3*(i-1)+1) / scale(3*(i-1)+1)
            ywrite(i) = xx(3*(i-1)+2) / scale(3*(i-1)+2)
            zwrite(i) = xx(3*(i-1)+3) / scale(3*(i-1)+3)
         else
            xwrite(i) = x(i)
            ywrite(i) = y(i)
            zwrite(i) = z(i)
         end if
      end do
   end if
!      else if (coordtype .eq. 'INTERNAL') then
!         do i = 1, nomega
!            dihed(i) = xx(i) / scale(i)
!            ztors(zline(i)) = dihed(i) * radian
!         end do
!      end if
!
!     get name of archive or intermediate coordinates file
!
   iopt = freeunit ()
   if (cyclesave) then
      if (archive) then
         optfile = filename(1:leng)
         call suffix (optfile,'arc','old')
         inquire (file=optfile,exist=exist)
         if (exist) then
            call openend (iopt,optfile)
         else
            open (unit=iopt,file=optfile,status='new')
         end if
      else
         lext = 3
         call numeral (ncycle,ext,lext)
         optfile = filename(1:leng)//'.'//ext(1:lext)
         call version (optfile,'new')
         open (unit=iopt,file=optfile,status='new')
      end if
   else
      optfile = outfile
      call version (optfile,'old')
      open (unit=iopt,file=optfile,status='old')
      rewind (unit=iopt)
   end if
!
!     update intermediate file with desired coordinate type
!
   if (coordtype .eq. 'CARTESIAN') then
      call prtxyz (iopt)
   end if
   close (unit=iopt)
!
!     test for requested termination of the optimization
!
   endfile = 'tinker.end'
   inquire (file=endfile,exist=exist)
   if (.not. exist) then
      endfile = filename(1:leng)//'.end'
      inquire (file=endfile,exist=exist)
      if (exist) then
         iend = freeunit ()
         open (unit=iend,file=endfile,status='old')
         close (unit=iend,status='delete')
      end if
   end if
   if (exist) then
      write (iout,10)
10    format (/,' OPTSAVE  --  Optimization Calculation Ending',&
      &' due to User Request')
      call fatal
   end if
   return
end
