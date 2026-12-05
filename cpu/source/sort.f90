!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #########################################################
!     ##                                                     ##
!     ##  subroutine sort  --  heapsort of an integer array  ##
!     ##                                                     ##
!     #########################################################
!
!
!     also holds the variants sort2 to sort10 (keys, absolute values,
!     modulo, text strings, removal of duplicates)
!
!> @file sort.f90
!> @brief Heapsort of integer, real and text arrays.
!
!> @brief Sorts an input list of integers into ascending order using the
!> Heapsort algorithm.
!> @param[in] n number of elements
!> @param[in,out] list integers, sorted in place
!> @ingroup utils
subroutine sort (n,list)
   implicit none
   integer i,j,k,n
   integer index,lists
   integer list(*)
!
!
!     perform the heapsort of the input list
!
   k = n/2 + 1
   index = n
   do while (n .gt. 1)
      if (k .gt. 1) then
         k = k - 1
         lists = list(k)
      else
         lists = list(index)
         list(index) = list(1)
         index = index - 1
         if (index .le. 1) then
            list(1) = lists
            return
         end if
      end if
      i = k
      j = k + k
      do while (j .le. index)
         if (j .lt. index) then
            if (list(j) .lt. list(j+1))  j = j + 1
         end if
         if (lists .lt. list(j)) then
            list(i) = list(j)
            i = j
            j = j + j
         else
            j = index + 1
         end if
      end do
      list(i) = lists
   end do
   return
end
!
!
!     ##############################################################
!     ##                                                          ##
!     ##  subroutine sort2  --  heapsort of real array with keys  ##
!     ##                                                          ##
!     ##############################################################
!
!> @brief Sorts an input list of reals into ascending order using the
!> Heapsort algorithm and returns a key into the original ordering.
!> @param[in] n number of elements
!> @param[in,out] list reals, sorted in place
!> @param[out] key original index of each sorted element
!> @ingroup utils
subroutine sort2 (n,list,key)
   implicit none
   integer i,j,k,n
   integer index,keys
   integer key(*)
   real*8 lists
   real*8 list(*)
!
!
!     initialize index into the original ordering
!
   do i = 1, n
      key(i) = i
   end do
!
!     perform the heapsort of the input list
!
   k = n/2 + 1
   index = n
   do while (n .gt. 1)
      if (k .gt. 1) then
         k = k - 1
         lists = list(k)
         keys = key(k)
      else
         lists = list(index)
         keys = key(index)
         list(index) = list(1)
         key(index) = key(1)
         index = index - 1
         if (index .le. 1) then
            list(1) = lists
            key(1) = keys
            return
         end if
      end if
      i = k
      j = k + k
      do while (j .le. index)
         if (j .lt. index) then
            if (list(j) .lt. list(j+1))  j = j + 1
         end if
         if (lists .lt. list(j)) then
            list(i) = list(j)
            key(i) = key(j)
            i = j
            j = j + j
         else
            j = index + 1
         end if
      end do
      list(i) = lists
      key(i) = keys
   end do
   return
end
!
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine sort3  --  heapsort of integer array with keys  ##
!     ##                                                             ##
!     #################################################################
!
!> @brief Sorts an input list of integers into ascending order using the
!> Heapsort algorithm and returns a key into the original ordering.
!> @param[in] n number of elements
!> @param[in,out] list integers, sorted in place
!> @param[out] key original index of each sorted element
!> @ingroup utils
subroutine sort3 (n,list,key)
   implicit none
   integer i,j,k,n
   integer index
   integer lists
   integer keys
   integer list(*)
   integer key(*)
!
!
!     initialize index into the original ordering
!
   do i = 1, n
      key(i) = i
   end do
!
!     perform the heapsort of the input list
!
   k = n/2 + 1
   index = n
   do while (n .gt. 1)
      if (k .gt. 1) then
         k = k - 1
         lists = list(k)
         keys = key(k)
      else
         lists = list(index)
         keys = key(index)
         list(index) = list(1)
         key(index) = key(1)
         index = index - 1
         if (index .le. 1) then
            list(1) = lists
            key(1) = keys
            return
         end if
      end if
      i = k
      j = k + k
      do while (j .le. index)
         if (j .lt. index) then
            if (list(j) .lt. list(j+1))  j = j + 1
         end if
         if (lists .lt. list(j)) then
            list(i) = list(j)
            key(i) = key(j)
            i = j
            j = j + j
         else
            j = index + 1
         end if
      end do
      list(i) = lists
      key(i) = keys
   end do
   return
end
!
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine sort4  --  heapsort of integer absolute values  ##
!     ##                                                             ##
!     #################################################################
!
!> @brief Sorts an input list of integers into ascending absolute value
!> using the Heapsort algorithm.
!> @param[in] n number of elements
!> @param[in,out] list integers, sorted in place
!> @ingroup utils
subroutine sort4 (n,list)
   implicit none
   integer i,j,k,n
   integer index
   integer lists
   integer list(*)
!
!
!     perform the heapsort of the input list
!
   k = n/2 + 1
   index = n
   do while (n .gt. 1)
      if (k .gt. 1) then
         k = k - 1
         lists = list(k)
      else
         lists = list(index)
         list(index) = list(1)
         index = index - 1
         if (index .le. 1) then
            list(1) = lists
            return
         end if
      end if
      i = k
      j = k + k
      do while (j .le. index)
         if (j .lt. index) then
            if (abs(list(j)) .lt. abs(list(j+1)))  j = j + 1
         end if
         if (abs(lists) .lt. abs(list(j))) then
            list(i) = list(j)
            i = j
            j = j + j
         else
            j = index + 1
         end if
      end do
      list(i) = lists
   end do
   return
end
!
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine sort5  --  heapsort of integer array modulo m  ##
!     ##                                                            ##
!     ################################################################
!
!> @brief Sorts an input list of integers into ascending order based on
!> each value modulo m, using the Heapsort algorithm.
!> @param[in] n number of elements
!> @param[in,out] list integers, sorted in place
!> @param[in] m modulus
!> @ingroup utils
subroutine sort5 (n,list,m)
   implicit none
   integer i,j,k,m,n
   integer index,smod
   integer jmod,j1mod
   integer lists
   integer list(*)
!
!
!     perform the heapsort of the input list
!
   k = n/2 + 1
   index = n
   do while (n .gt. 1)
      if (k .gt. 1) then
         k = k - 1
         lists = list(k)
      else
         lists = list(index)
         list(index) = list(1)
         index = index - 1
         if (index .le. 1) then
            list(1) = lists
            return
         end if
      end if
      i = k
      j = k + k
      do while (j .le. index)
         if (j .lt. index) then
            jmod = mod(list(j),m)
            j1mod = mod(list(j+1),m)
            if (jmod .lt. j1mod) then
               j = j + 1
            else if (jmod.eq.j1mod .and. list(j).lt.list(j+1)) then
               j = j + 1
            end if
         end if
         smod = mod(lists,m)
         jmod = mod(list(j),m)
         if (smod .lt. jmod) then
            list(i) = list(j)
            i = j
            j = j + j
         else if (smod.eq.jmod .and. lists.lt.list(j)) then
            list(i) = list(j)
            i = j
            j = j + j
         else
            j = index + 1
         end if
      end do
      list(i) = lists
   end do
   return
end
!
!
!     #############################################################
!     ##                                                         ##
!     ##  subroutine sort6  --  heapsort of a text string array  ##
!     ##                                                         ##
!     #############################################################
!
!> @brief Sorts an input list of character strings into alphabetical
!> order using the Heapsort algorithm.
!> @param[in] n number of elements
!> @param[in,out] list strings (at most 256 characters), sorted in place
!> @ingroup utils
subroutine sort6 (n,list)
   implicit none
   integer i,j,k,n
   integer index
   character*256 lists
   character*(*) list(*)
!
!
!     perform the heapsort of the input list
!
   k = n/2 + 1
   index = n
   do while (n .gt. 1)
      if (k .gt. 1) then
         k = k - 1
         lists = list(k)
      else
         lists = list(index)
         list(index) = list(1)
         index = index - 1
         if (index .le. 1) then
            list(1) = lists
            return
         end if
      end if
      i = k
      j = k + k
      do while (j .le. index)
         if (j .lt. index) then
            if (list(j) .lt. list(j+1))  j = j + 1
         end if
         if (lists .lt. list(j)) then
            list(i) = list(j)
            i = j
            j = j + j
         else
            j = index + 1
         end if
      end do
      list(i) = lists
   end do
   return
end
!
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine sort7  --  heapsort of text strings with keys  ##
!     ##                                                            ##
!     ################################################################
!
!> @brief Sorts an input list of character strings into alphabetical
!> order using the Heapsort algorithm and returns a key into the
!> original ordering.
!> @param[in] n number of elements
!> @param[in,out] list strings (at most 256 characters), sorted in place
!> @param[out] key original index of each sorted element
!> @ingroup utils
subroutine sort7 (n,list,key)
   implicit none
   integer i,j,k,n
   integer index
   integer keys
   integer key(*)
   character*256 lists
   character*(*) list(*)
!
!
!     initialize index into the original ordering
!
   do i = 1, n
      key(i) = i
   end do
!
!     perform the heapsort of the input list
!
   k = n/2 + 1
   index = n
   do while (n .gt. 1)
      if (k .gt. 1) then
         k = k - 1
         lists = list(k)
         keys = key(k)
      else
         lists = list(index)
         keys = key(index)
         list(index) = list(1)
         key(index) = key(1)
         index = index - 1
         if (index .le. 1) then
            list(1) = lists
            key(1) = keys
            return
         end if
      end if
      i = k
      j = k + k
      do while (j .le. index)
         if (j .lt. index) then
            if (list(j) .lt. list(j+1))  j = j + 1
         end if
         if (lists .lt. list(j)) then
            list(i) = list(j)
            key(i) = key(j)
            i = j
            j = j + j
         else
            j = index + 1
         end if
      end do
      list(i) = lists
      key(i) = keys
   end do
   return
end
!
!
!     #########################################################
!     ##                                                     ##
!     ##  subroutine sort8  --  heapsort to unique integers  ##
!     ##                                                     ##
!     #########################################################
!
!> @brief Sorts an input list of integers into ascending order using the
!> Heapsort algorithm and removes duplicate values.
!> @param[in,out] n number of elements, number of unique values on output
!> @param[in,out] list integers, sorted and unique on output
!> @ingroup utils
subroutine sort8 (n,list)
   implicit none
   integer i,j,k,n
   integer index
   integer lists
   integer list(*)
!
!
!     perform the heapsort of the input list
!
   k = n/2 + 1
   index = n
   do while (n .gt. 1)
      if (k .gt. 1) then
         k = k - 1
         lists = list(k)
      else
         lists = list(index)
         list(index) = list(1)
         index = index - 1
         if (index .le. 1) then
            list(1) = lists
!
!     remove duplicate values from final list
!
            j = 1
            do i = 2, n
               if (list(i-1) .ne. list(i)) then
                  j = j + 1
                  list(j) = list(i)
               end if
            end do
            if (j .lt. n)  n = j
            return
         end if
      end if
      i = k
      j = k + k
      do while (j .le. index)
         if (j .lt. index) then
            if (list(j) .lt. list(j+1))  j = j + 1
         end if
         if (lists .lt. list(j)) then
            list(i) = list(j)
            i = j
            j = j + j
         else
            j = index + 1
         end if
      end do
      list(i) = lists
   end do
   return
end
!
!
!     ############################################################
!     ##                                                        ##
!     ##  subroutine sort9  --  heapsort to unique real values  ##
!     ##                                                        ##
!     ############################################################
!
!> @brief Sorts an input list of reals into ascending order using the
!> Heapsort algorithm and removes duplicate values.
!> @param[in,out] n number of elements, number of unique values on output
!> @param[in,out] list reals, sorted and unique on output
!> @ingroup utils
subroutine sort9 (n,list)
   implicit none
   integer i,j,k,n
   integer index
   real*8 lists
   real*8 list(*)
!
!
!     perform the heapsort of the input list
!
   k = n/2 + 1
   index = n
   do while (n .gt. 1)
      if (k .gt. 1) then
         k = k - 1
         lists = list(k)
      else
         lists = list(index)
         list(index) = list(1)
         index = index - 1
         if (index .le. 1) then
            list(1) = lists
!
!     remove duplicate values from final list
!
            j = 1
            do i = 2, n
               if (list(i-1) .ne. list(i)) then
                  j = j + 1
                  list(j) = list(i)
               end if
            end do
            if (j .lt. n)  n = j
            return
         end if
      end if
      i = k
      j = k + k
      do while (j .le. index)
         if (j .lt. index) then
            if (list(j) .lt. list(j+1))  j = j + 1
         end if
         if (lists .lt. list(j)) then
            list(i) = list(j)
            i = j
            j = j + j
         else
            j = index + 1
         end if
      end do
      list(i) = lists
   end do
   return
end
!
!
!     ##############################################################
!     ##                                                          ##
!     ##  subroutine sort10  --  heapsort to unique text strings  ##
!     ##                                                          ##
!     ##############################################################
!
!> @brief Sorts an input list of character strings into alphabetical
!> order using the Heapsort algorithm and removes duplicate values.
!> @param[in,out] n number of elements, number of unique values on output
!> @param[in,out] list strings (at most 256 characters), sorted and unique
!>                     on output
!> @ingroup utils
subroutine sort10 (n,list)
   implicit none
   integer i,j,k,n
   integer index
   character*256 lists
   character*(*) list(*)
!
!
!     perform the heapsort of the input list
!
   k = n/2 + 1
   index = n
   do while (n .gt. 1)
      if (k .gt. 1) then
         k = k - 1
         lists = list(k)
      else
         lists = list(index)
         list(index) = list(1)
         index = index - 1
         if (index .le. 1) then
            list(1) = lists
!
!     remove duplicate values from final list
!
            j = 1
            do i = 2, n
               if (list(i-1) .ne. list(i)) then
                  j = j + 1
                  list(j) = list(i)
               end if
            end do
            if (j .lt. n)  n = j
            return
         end if
      end if
      i = k
      j = k + k
      do while (j .le. index)
         if (j .lt. index) then
            if (list(j) .lt. list(j+1))  j = j + 1
         end if
         if (lists .lt. list(j)) then
            list(i) = list(j)
            i = j
            j = j + j
         else
            j = index + 1
         end if
      end do
      list(i) = lists
   end do
   return
end
