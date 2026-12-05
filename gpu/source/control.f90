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
!
!     "control" gets initial values for parameters that determine
!     the output style and information level provided by TINKER
!
!
#include "tinker_precision.h"
subroutine control
   use argue
   use config, only: fetch_key, has_key
   use inform
   use tinheader ,only: isrel_build
   use output
   use status, only: failed, status_t
   implicit none
   integer i
   logical exist
   character*240 string
   type(status_t) key_status
!
!
!     set default values for information and output variables
!
   !TODO 1.2 Return this variable to 4 before release
   digits = merge(4,8,isrel_build)
   abort = .false.
   final_message_suppressed = .false.
   verbose = .false.
   debug = .false.
   holdup = .false.
   archive = .false.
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
   call fetch_key('DIGITS', digits, key_status)
   if (failed(key_status)) then
      write(0,'(/,a)') trim(key_status%message)
      call fatal
   end if
   if (has_key('VERBOSE')) verbose = .true.
   if (has_key('DEBUG')) then
      debug = .true.
      verbose = .true.
   end if
   if (has_key('EXIT-PAUSE')) holdup = .true.
   if (has_key('ARCHIVE')) archive = .true.
   if (has_key('OVERWRITE')) overwrite = .true.
   if (has_key('SAVE-CYCLE')) cyclesave = .true.
   return
end
