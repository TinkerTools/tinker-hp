!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###########################################################
!     ##                                                       ##
!     ##  subroutine diis  --  Pulay DIIS extrapolation        ##
!     ##                                                       ##
!     ###########################################################
!
!> @file diis.f90
!> @brief Pulay's direct inversion in the iterative subspace (DIIS).
!
!> @brief Adds the latest error vector to the DIIS matrix.
!>
!> When the matrix is full (nmat at least ndsmax), the 10 oldest vectors
!> are dropped and the extrapolation restarts from the remaining ones. The
!> scalar products are reduced over comm (MPI_COMM_SELF for a rank-local
!> extrapolation, no-com-diis), so the routine is collective over comm.
!> @param[in] ndsmax maximum number of vectors to extrapolate on
!> @param[in] n size of the vectors
!> @param[in,out] xdiis previous solutions, one per column
!> @param[in,out] ediis previous errors, one per column
!> @param[in,out] bmat DIIS B matrix
!> @param[in,out] nmat number of vectors plus one, incremented on exit
!> @param[in] comm MPI communicator
!> @ingroup utils
subroutine diis(ndsmax,n,xdiis,ediis,bmat,nmat,comm)
   use domdec, only: rank
   use inform
   use iounit
   implicit none
   integer ndsmax, n, nmat, comm
   real*8  xdiis(n,ndsmax), ediis(n,ndsmax), bmat(ndsmax+1,ndsmax+1)
   integer j, k
1010 format(' DIIS: restarting from ',I4,' vectors')
!
   if (deb_Path) write(iout,*), 'diis '
!
!     if needed, resize the matrix and restart the extrapolation.
!
   if (nmat.ge.ndsmax) then
      do j = 2, nmat - 10
         do k = 2, nmat - 10
            bmat(j,k) = bmat(j+10,k+10)
         end do
      end do
      do j = 1, nmat - 10
         call amove(n,xdiis(1,j+10),xdiis(1,j))
         call amove(n,ediis(1,j+10),ediis(1,j))
      end do
      if (rank.eq.0 .and. verbose) write(iout,1010) nmat - 10
      nmat = nmat - 10
   end if
!
!     build the diis matrix
!
   call makeb(ndsmax,n,nmat,ediis,bmat,comm)
   nmat = nmat + 1
   return
end
!
!> @brief Solves the DIIS system and extrapolates the solution.
!>
!> If the DIIS matrix is singular, for instance when the errors vanish once
!> the iterations have converged, the extrapolation is skipped and xex is
!> left as it is.
!> @param[in] ndsmax maximum number of vectors to extrapolate on
!> @param[in] n size of the vectors
!> @param[in] nmat size of the DIIS system (number of vectors + 1)
!> @param[in] xdiis previous solutions, one per column
!> @param[in] bmat DIIS B matrix
!> @param[in,out] xex extrapolated solution
!> @ingroup utils
subroutine diis_extrap(ndsmax,n,nmat,xdiis,bmat,xex)
   implicit none
   integer ndsmax, n, nmat
   real*8  xdiis(n,ndsmax), bmat(ndsmax+1,ndsmax+1), xex(*)
   real*8  bloc(ndsmax+1,ndsmax+1), cex(ndsmax+1)
   integer ipiv(ndsmax+1), info
!
   bloc = bmat
   cex = 0d0
   cex(1) = 1d0
   call dgesv(nmat,1,bloc,ndsmax+1,ipiv,cex,nmat,info)
   if (info.ne.0) return
   xex(1:n) = 0d0
   call extrap(n,nmat-1,xdiis,cex,xex)
   return
end
!
!> @brief Adds the linear combination of the previous solutions with the
!> DIIS coefficients to xex.
!> @param[in] n size of the vectors
!> @param[in] nmat number of previous solutions
!> @param[in] x previous solutions, one per column
!> @param[in] cex DIIS coefficients, cex(j+1) for solution j
!> @param[in,out] xex extrapolated solution, accumulated
!> @ingroup utils
subroutine extrap(n,nmat,x,cex,xex)
   implicit none
!
!     perform the DIIS extrapolation.
!
   integer n, nmat
   real*8  x(n,*), cex(*), xex(*)
   integer j, k
   do j = 1, nmat
      do k = 1, n
         xex(k) = xex(k) + cex(j+1)*x(k,j)
      end do
   end do
   return
end
!
!> @brief Adds the row and column of the latest error vector to Pulay's
!> DIIS matrix.
!>
!> The scalar products of the latest error vector with all the error
!> vectors are reduced in one MPI_ALLREDUCE over comm (collective).
!> @param[in] ndsmax maximum number of vectors to extrapolate on
!> @param[in] n size of the vectors
!> @param[in] nvec number of error vectors, the latest one last
!> @param[in] e previous errors, one per column
!> @param[in,out] b DIIS B matrix
!> @param[in] comm MPI communicator
!> @ingroup utils
subroutine makeb(ndsmax,n,nvec,e,b,comm)
   use mpi
   implicit none
   integer ndsmax, n, nvec, comm
   real*8 e(n,*), b(ndsmax+1,*), sprod
   real*8 row(ndsmax)
   integer j, ierr
!
   b(1,1) = 0.0d0
   b(nvec+1,1) = 1.0d0
   b(1,nvec+1) = 1.0d0
   do j = 1, nvec
      row(j) = 0.0d0
      if (n.gt.0) row(j) = sprod(n,e(1,j),e(1,nvec))
   end do
   call MPI_ALLREDUCE(MPI_IN_PLACE,row,nvec,MPI_REAL8,MPI_SUM,comm,ierr)
   do j = 1, nvec
      b(nvec+1,j+1) = row(j)
      b(j+1,nvec+1) = row(j)
   end do
   return
end
