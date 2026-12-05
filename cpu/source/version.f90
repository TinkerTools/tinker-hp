!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##############################################################
!     ##                                                          ##
!     ##  subroutine version  --  create version number for file  ##
!     ##                                                          ##
!     ##############################################################
!
!
!> @file version.f90
!> @brief Version numbering of file names before they are opened.
!
!> @brief Checks the name of a file about to be opened and returns the
!> name of the highest existing version or of the next unused version.
!>
!> Versions are formed by appending _2, _3, ... (up to 9999) to the
!> name, unless the noversion flag is set. With "old" status the name of
!> the highest current version is returned; with "new" status the name of
!> the next available unused version is generated; if versioning is off
!> and the file exists, a new name is taken from the command line or
!> asked interactively.
!> @param[in,out] filename name of the file, replaced by the versioned name
!> @param[in,out] status "old" or "new" (converted to lower case)
!> @ingroup io
subroutine version (filename,status)
   use iounit
   use output
   implicit none
   integer i,leng,trimtext
   integer thousand,hundred
   integer tens,ones
   logical exist
   character*1 digit(0:9)
   character*3 status
   character*240 filename
   character*240 oldfile
   character*240 newfile
   data digit  / '0','1','2','3','4','5','6','7','8','9' /
!
!
!     process the filename and status variables
!
   call lowcase (status)
   leng = trimtext (filename)
!
!     no change is needed if the file doesn't exist
!
   exist = .false.
   if (leng .ne. 0)  inquire (file=filename(1:leng),exist=exist)
   if (.not. exist)  return
!
!     set initial values for the current and next versions
!
   newfile = filename
   oldfile = filename
!
!     append an artificial version number to the filename;
!     currently handles up to 10000 versions of a file
!
   if (.not. noversion) then
      i = 1
      do while (exist)
         i = i + 1
         oldfile = newfile
         thousand = i / 1000
         hundred = (i - 1000*thousand) / 100
         tens = (i - 1000*thousand - 100*hundred) / 10
         ones = i - 1000*thousand - 100*hundred - 10*tens
         if (thousand .ne. 0) then
            newfile = filename(1:leng)//'_'//digit(thousand)&
            &//digit(hundred)//digit(tens)//digit(ones)
         else if (hundred .ne. 0) then
            newfile = filename(1:leng)//'_'//digit(hundred)&
            &//digit(tens)//digit(ones)
         else if (tens .ne. 0) then
            newfile = filename(1:leng)//'_'//digit(tens)//digit(ones)
         else
            newfile = filename(1:leng)//'_'//digit(ones)
         end if
         inquire (file=newfile,exist=exist)
      end do
   end if
!
!     set the file name based on the requested status
!
   if (status .eq. 'old') then
      filename = oldfile
   else if (status .eq. 'new') then
      filename = newfile
      inquire (file=filename,exist=exist)
      if (exist) then
         call nextarg (filename,exist)
         if (exist) then
            inquire (file=filename,exist=exist)
         else
            exist = .true.
         end if
         do while (exist)
            write (iout,10)
10          format (/,' Enter File Name for Coordinate Output :  ',$)
            read (input,20)  filename
20          format (a240)
            inquire (file=filename,exist=exist)
         end do
      end if
   end if
   return
end
