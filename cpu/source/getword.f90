!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine getword  --  extract first word from a string  ##
!     ##                                                            ##
!     ################################################################
!
!
!> @file getword.f90
!> @brief Extraction of the first alphabetic word from a character string.
!
!> @brief Searches an input string for the first alphabetic character
!> (A-Z or a-z) and returns the word from there to the first blank space
!> or separator.
!>
!> Separators are space, tab, comma, colon and semicolon; a separator
!> other than a space following the word is skipped. If the actual word
!> is too long, only the first part is returned.
!> @param[in] string input character string to be searched
!> @param[out] word the first word in the string, blank padded
!> @param[in,out] next input with the first position of the search;
!>                output with the position following the word
!> @ingroup utils
subroutine getword (string,word,next)
   use ascii
   implicit none
   integer i,j
   integer len,length
   integer size,next
   integer first,last
   integer code,extent
   integer initial,final
   character*1 letter
   character*(*) string
   character*(*) word
!
!
!     get the length of input string and output word
!
   length = len(string(next:))
   size = len(word)
!
!     move through the string one character at a time,
!     searching for the first alphabetic character
!
   first = next
   last = 0
   initial = next
   final = next + length - 1
   do i = initial, final
      letter = string(i:i)
      if ((letter.ge.'A' .and. letter.le.'Z') .or.&
      &(letter.ge.'a' .and. letter.le.'z')) then
         first = i
         do j = i+1, final
            code = ichar(string(j:j))
            if (code.eq.space .or. code.eq.tab .or.&
            &code.eq.comma .or. code.eq.colon .or.&
            &code.eq.semicolon) then
               last = j - 1
               next = j
               goto 10
            end if
         end do
         last = final
         next = last + 1
      end if
   end do
10 continue
!
!     trim the actual word if it is too long to return
!
   extent = next - first
   final = first + size - 1
   if (extent .gt. size)  last = final
!
!     transfer the word into the return string
!
   j = 0
   do i = first, last
      j = j + 1
      word(j:j) = string(i:i)
   end do
   do i = next, final
      j = j + 1
      word(j:j) = ' '
   end do
!
!     skip over the next character when it is a separator
!
   code = ichar(string(next:next))
   if (code.eq.tab .or. code.eq.comma .or.&
   &code.eq.colon .or. code.eq.semicolon) then
      next = next + 1
   end if
   return
end
