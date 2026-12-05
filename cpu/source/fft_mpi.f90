!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##########################################################
!     ##                                                      ##
!     ##  fft_mpi  --  parallel 3d FFTs with 2decomp and FFT  ##
!     ##                                                      ##
!     ##########################################################
!
!> @file fft_mpi.f90
!> @brief Parallel 3d FFTs of the PME grids with the 2decomp and FFT library.
!
!> @brief Sets up the 2d pencil decomposition and the 3d FFTs of 2decomp and FFT, and
!> stores the extents of the local grid pencils.
!>
!> Initializes the library on the grid nx x ny x nz with the p_row x p_col processor
!> grid ngrid1 x ngrid2 (decomp_2d_init, decomp_2d_fft_init): collective over comm_loc.
!> Only the entries rank_bis+1 of the index arrays are filled: the 1-arrays with the
!> X-pencil (input) extents, the 2-arrays with the Z-pencil (output) extents.
!> @param[in] nrec number of processes of the reciprocal space (unused)
!> @param[in] rank_bis rank of the local process in comm_loc
!> @param[out] istart1 first index along x of the local X-pencil
!> @param[out] iend1 last index along x of the local X-pencil
!> @param[out] isize1 size along x of the local X-pencil
!> @param[out] jstart1 first index along y of the local X-pencil
!> @param[out] jend1 last index along y of the local X-pencil
!> @param[out] jsize1 size along y of the local X-pencil
!> @param[out] kstart1 first index along z of the local X-pencil
!> @param[out] kend1 last index along z of the local X-pencil
!> @param[out] ksize1 size along z of the local X-pencil
!> @param[out] istart2 first index along x of the local Z-pencil
!> @param[out] iend2 last index along x of the local Z-pencil
!> @param[out] isize2 size along x of the local Z-pencil
!> @param[out] jstart2 first index along y of the local Z-pencil
!> @param[out] jend2 last index along y of the local Z-pencil
!> @param[out] jsize2 size along y of the local Z-pencil
!> @param[out] kstart2 first index along z of the local Z-pencil
!> @param[out] kend2 last index along z of the local Z-pencil
!> @param[out] ksize2 size along z of the local Z-pencil
!> @param[in] nx dimension of the grid along x
!> @param[in] ny dimension of the grid along y
!> @param[in] nz dimension of the grid along z
!> @param[in] comm_loc MPI communicator of the processes doing the FFTs
!> @param[in] ngrid1 number of rows (p_row) of the 2d processor grid
!> @param[in] ngrid2 number of columns (p_col) of the 2d processor grid
!> @ingroup ewald
subroutine fft_setup(nrec,rank_bis,istart1,iend1,isize1,jstart1, &
jend1,jsize1,kstart1,kend1,ksize1,istart2,iend2,isize2,jstart2,     &
jend2,jsize2,kstart2,kend2,ksize2,nx,ny,nz,comm_loc,ngrid1,ngrid2)

use decomp_2d
use decomp_2d_fft

implicit none
integer :: nrec,rank_bis,comm_loc,ngrid1,ngrid2
integer :: istart1(*),iend1(*),isize1(*)
integer :: jstart1(*),jend1(*),jsize1(*)
integer :: kstart1(*),kend1(*),ksize1(*)
integer :: istart2(*),iend2(*),isize2(*)
integer :: jstart2(*),jend2(*),jsize2(*)
integer :: kstart2(*),kend2(*),ksize2(*)

integer :: nx, ny, nz
integer :: p_row, p_col






nrec=nrec
p_row = ngrid1 
p_col = ngrid2
call decomp_2d_init(nx,ny,nz,p_row,p_col,comm_loc)
!
istart1(rank_bis+1) = xstart(1)
iend1(rank_bis+1) = xend(1)
isize1(rank_bis+1) = xsize(1)
jstart1(rank_bis+1) = xstart(2)
jend1(rank_bis+1) = xend(2)
jsize1(rank_bis+1) = xsize(2)
kstart1(rank_bis+1) = xstart(3)
kend1(rank_bis+1) = xend(3)
ksize1(rank_bis+1) = xsize(3)
!
istart2(rank_bis+1) = zstart(1)
iend2(rank_bis+1) = zend(1)
isize2(rank_bis+1) = zsize(1)
jstart2(rank_bis+1) = zstart(2)
jend2(rank_bis+1) = zend(2)
jsize2(rank_bis+1) = zsize(2)
kstart2(rank_bis+1) = zstart(3)
kend2(rank_bis+1) = zend(3)
ksize2(rank_bis+1) = zsize(3)
call decomp_2d_fft_init
return
end
!
!> @brief Chooses the 2d processor grid p_row x p_col of the 3d FFTs without timing.
!>
!> First the grids whose rows fit the nodes, then the closest to square, with
!> p_row \f$\ge\f$ p_col.
!>
!> The p_col processes of a row of the grid are consecutive ranks, which MPI places on
!> the same node. When p_col divides the number of processes per node, or is a
!> multiple of it, every row stays on whole nodes; otherwise rows straddle two nodes,
!> and the transposes and the exchanges between direct and reciprocal space wait for
!> them. Lake on Jean-Zay (40 processes per node), ms per step:
!>
!>    1280 processes    32 x 40   359      40 x 32   392
!>    2560 processes    64 x 40   214      40 x 64   236
!>
!> A square grid has the fewest partners in the transposes. The spectral layout of
!> 2decomp and FFT splits nx/2+1 points over the rows and min(ny,nz) over the columns,
!> so p_row and p_col cannot exceed them. Without such a grid, p_row = p_col = 0 lets
!> the library time the transposes.
!> @param[in] nproc number of processes doing the FFTs
!> @param[in] nx dimension of the FFT grid along x
!> @param[in] ny dimension of the FFT grid along y
!> @param[in] nz dimension of the FFT grid along z
!> @param[in] nnode number of these processes per node
!> @param[out] p_row number of rows of the 2d processor grid (0: let the library choose)
!> @param[out] p_col number of columns of the 2d processor grid (0: let the library choose)
!> @ingroup ewald
subroutine fft_grid(nproc,nx,ny,nz,nnode,p_row,p_col)
implicit none
integer, intent(in) :: nproc,nx,ny,nz,nnode
integer, intent(out) :: p_row,p_col
integer :: row,col,match,best
!
p_row = 0
p_col = 0
best = -1
do row = 1, nproc
   if (mod(nproc,row).ne.0) cycle
   col = nproc/row
   if (row.gt.min(nx/2+1,ny) .or. col.gt.min(ny,nz)) cycle
   match = 0
   if (mod(nnode,col).eq.0 .or. mod(col,max(nnode,1)).eq.0) match = 1
   if (match.gt.best .or. (match.eq.best .and. row+col.le.p_row+p_col)) then
      best = match
      p_row = row
      p_col = col
   end if
end do
end
!
!> @brief Forward 3d FFT of the local X-pencil of a complex grid, in parallel with
!> 2decomp and FFT.
!>
!> Collective over the processes of the FFT decomposition.
!> @param[in] qgridin local X-pencil of the grid (real and imaginary parts)
!> @param[out] qgridout transformed grid on the local Z-pencil (real and imaginary parts)
!> @param[in] n1mpimax first dimension of qgridin
!> @param[in] n2mpimax second dimension of qgridin
!> @param[in] n3mpimax third dimension of qgridin
!> @ingroup ewald
subroutine fft2d_frontmpi(qgridin,qgridout,n1mpimax,n2mpimax,n3mpimax)
use decomp_2d
use decomp_2d_fft
implicit none
include 'mpif.h'
complex(KIND(0.0D0)), allocatable, dimension(:,:,:) :: in, out
real*8 qgridin(2,n1mpimax,n2mpimax,n3mpimax,*)
real*8 qgridout(2,zsize(1),zsize(2),zsize(3))
real*8 time0,time1
integer i,j,k,n1mpimax,n2mpimax,n3mpimax
! input is X-pencil data
! output is Z-pencil data
allocate (in(xstart(1):xend(1),xstart(2):xend(2),xstart(3):xend(3)))
allocate (out(zstart(1):zend(1),zstart(2):zend(2),zstart(3):zend(3)))
!
! fill in array with qgridin
!
do k = 1, xsize(3)
  do j = 1, xsize(2)
    do i = 1, xsize(1)
      in(xstart(1)+i-1,xstart(2)+j-1,xstart(3)+k-1) = dcmplx(qgridin(1,i,j,k,1), &
   qgridin(2,i,j,k,1))
    end do
  end do
end do
!
! ===== 3D forward FFT =====
time0 = mpi_wtime()
call decomp_2d_fft_3d(in, out, DECOMP_2D_FFT_FORWARD)
time1 = mpi_wtime()
!
! fill qgridout array with out
!
do k = 1, zsize(3)
  do j = 1, zsize(2)
    do i = 1, zsize(1)
      qgridout(1,i,j,k) = real(out(zstart(1)+i-1,zstart(2)+j-1,zstart(3)+k-1))    
      qgridout(2,i,j,k) = aimag(out(zstart(1)+i-1,zstart(2)+j-1,zstart(3)+k-1))    
    end do
  end do
end do
!
deallocate (in)
deallocate (out)
return
end
!
!> @brief Backward 3d FFT of the local Z-pencil of a complex grid, in parallel with
!> 2decomp and FFT.
!>
!> Collective over the processes of the FFT decomposition.
!> @param[out] qgridin transformed grid on the local X-pencil (real and imaginary parts)
!> @param[in] qgridout local Z-pencil of the grid (real and imaginary parts)
!> @param[in] n1mpimax first dimension of qgridin
!> @param[in] n2mpimax second dimension of qgridin
!> @param[in] n3mpimax third dimension of qgridin
!> @ingroup ewald
subroutine fft2d_backmpi(qgridin,qgridout,n1mpimax,n2mpimax,n3mpimax)
use decomp_2d
use decomp_2d_fft
implicit none
include 'mpif.h'
complex(KIND(0.0D0)), allocatable, dimension(:,:,:) :: in, out
real*8 qgridin(2,n1mpimax,n2mpimax,n3mpimax,*)
real*8 qgridout(2,zsize(1),zsize(2),zsize(3))
real*8 time0,time1
integer i,j,k,n1mpimax,n2mpimax,n3mpimax
! input is Z-pencil data
! output is X-pencil data
allocate (in(xstart(1):xend(1),xstart(2):xend(2),xstart(3):xend(3)))
allocate (out(zstart(1):zend(1),zstart(2):zend(2),zstart(3):zend(3)))
!
! fill out array with qgridout
!
do k = 1, zsize(3)
  do j = 1, zsize(2)
    do i = 1, zsize(1)
      out(zstart(1)+i-1,zstart(2)+j-1,zstart(3)+k-1) = dcmplx(qgridout(1,i,j,k), &
   qgridout(2,i,j,k))
    end do
  end do
end do
!
! ===== 3D backward FFT =====
time0 = mpi_wtime()
call decomp_2d_fft_3d(out, in, DECOMP_2D_FFT_BACKWARD)
time1 = mpi_wtime()
!
! fill qgridin array with in 
!
do k = 1, xsize(3)
  do j = 1, xsize(2)
    do i = 1, xsize(1)
      qgridin(1,i,j,k,1) = real(in(xstart(1)+i-1,xstart(2)+j-1,xstart(3)+k-1))    
      qgridin(2,i,j,k,1) = aimag(in(xstart(1)+i-1,xstart(2)+j-1,xstart(3)+k-1))    
    end do
  end do
end do
!
deallocate (in)
deallocate (out)
return
end
!
!> @brief Finalizes the 3d FFTs and the 2d decomposition of 2decomp and FFT.
!> @ingroup ewald
subroutine fft_final
use decomp_2d
use decomp_2d_fft
call decomp_2d_fft_finalize
call decomp_2d_finalize
return
end 
