!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine control  --  set information and output types  ##
!     ##                                                            ##
!     ################################################################
!
!> @file control.f90
!> @brief Output style and information level.
!
!> @brief Gets initial values for the parameters that determine the output
!> style and information level.
!>
!> Sets the defaults of module inform and output, then reads the -v and -d
!> command line options and the keywords DIGITS, VERBOSE, VERBOSEPMETIME,
!> VERBOSEFORCESTIME, DEBUG, EXIT-PAUSE, ARCHIVE, NOVERSION, OVERWRITE and
!> SAVE-CYCLE.
!> @ingroup setup
subroutine control
   use argue
   use keys
   use inform
   use output
   implicit none
   integer i,next
   logical exist
   character*20 keyword
   character*240 record
   character*240 string
!
!
!     set default values for information and output variables
!
   digits = 4
   abort = .false.
   verbose = .false.
   verbosepmetime = .false.
   debug = .false.
   holdup = .false.
   archive = .false.
   noversion = .false.
   overwrite = .false.
   cyclesave = .false.
!
!     check for control parameters on the command line
!
   exist = .false.
   do i = 1, narg-1
      string = arg(i)
      call upcase (string)
      if (string(1:2) .eq. '-V') then
         verbose = .true.
      else if (string(1:2) .eq. '-D') then
         debug = .true.
         verbose = .true.
      end if
   end do
!
!     search keywords for various control parameters
!
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:7) .eq. 'DIGITS ') then
         string = record(next:240)
         read (string,*,err=10)  digits
      else if (keyword(1:8) .eq. 'VERBOSE ') then
         verbose = .true.
      else if (keyword(1:15) .eq. 'VERBOSEPMETIME ') then
         verbosepmetime = .true.
      else if (keyword(1:18) .eq. 'VERBOSEFORCESTIME ') then
         verboseforcestime = .true.
      else if (keyword(1:6) .eq. 'DEBUG ') then
         debug = .true.
         verbose = .true.
      else if (keyword(1:11) .eq. 'EXIT-PAUSE ') then
         holdup = .true.
      else if (keyword(1:8) .eq. 'ARCHIVE ') then
         archive = .true.
      else if (keyword(1:10) .eq. 'NOVERSION ') then
         noversion = .true.
      else if (keyword(1:10) .eq. 'OVERWRITE ') then
         overwrite = .true.
      else if (keyword(1:11) .eq. 'SAVE-CYCLE ') then
         cyclesave = .true.
      end if
10    continue
   end do
   return
end
