!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##############################################################
!     ##                                                          ##
!     ##  subroutine command  --  get any command line arguments  ##
!     ##                                                          ##
!     ##############################################################
!
!> @file command.f90
!> @brief Command line arguments.
!
!> @brief Gets the number and values of the command line arguments with the
!> standard Unix-like iargc/getarg routines.
!>
!> Fills narg and arg(0:narg) of module argue (at most maxarg arguments)
!> and sets listarg, which marks the arguments still usable as input: the
!> program name, the options starting with a dash and a letter, and the
!> argument that follows such an option are marked unusable.
!> @ingroup setup
subroutine command
   use argue
   implicit none
   integer i,iargc
   character*1 letter
   character*20 blank
!
!     initialize command line arguments as blank strings
!
   narg = 0
   blank = '                    '
   do i = 0, maxarg
      arg(i) = blank//blank//blank
   end do
!
!     get the number of arguments and store each in a string
!
   narg = iargc ()
   if (narg .gt. maxarg)  narg = maxarg
   do i = 0, narg
      call getarg (i,arg(i))
   end do
!
!     mark the command line options as unuseable for input
!
   listarg(0) = .false.
   do i = 1, narg
      listarg(i) = .true.
   end do
   do i = 1, narg
      letter = arg(i)(1:1)
      if (letter .eq. '-') then
         letter = arg(i)(2:2)
         call upcase (letter)
         if (letter.ge.'A' .and. letter.le.'Z') then
            listarg(i) = .false.
            listarg(i+1) = .false.
         end if
      end if
   end do
   return
end
