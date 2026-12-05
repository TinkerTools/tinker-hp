!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  module dcdmod  --  dcd input/output (I/O) global variables  ##
!     ##                                                              ##
!     ##################################################################
!
!
!> @file MOD_dcdmod.f90
!> @brief State of a dcd trajectory file and interfaces of the dcd routines.
!
!> @brief Type dcdinfo_t holding the state of a dcd trajectory file, the
!> dcdio flag and the interfaces of the dcd reading and writing routines,
!> implemented in the submodule of dcdio.f90.
!> @ingroup io
module dcdmod
   implicit none

   type dcdinfo_t
      integer(kind=4) :: idcd !<Fortran unit of the dcd file
      integer(kind=4) :: nframes !<number of frames in the file
      integer(kind=4) :: istart !<step of the first frame
      integer(kind=4) :: iend !<step of the last frame
      integer(kind=4) :: nevery !<number of steps between outputs
      integer(kind=8) :: nframes_pos !<file position of the number of frames in the header
      integer(kind=8) :: iend_pos !<file position of the last step in the header
      integer(kind=8) :: curr_pos !<file position after the last frame written
      integer(kind=8) :: filesize !<size in bytes of the dcd file to be read
      integer(kind=8) :: framesize !<size of a frame in bytes
      integer(kind=4) :: natoms !<number of atoms in the trajectory
      real(kind=4) :: timestep !<timestep of the trajectory
      character(len=80), allocatable :: titlesdcd(:) !<titles of the trajectory
      character(:), allocatable :: filename !<name of the dcd file
   end type dcdinfo_t

   logical dcdio !<write the trajectory in dcd format (DCDIO keyword)
   save

   interface
!> @brief Appends the current frame to the dcd trajectory file.
!> @param[in,out] dcdinfo state of the dcd file
!> @param[in] istep current step, stored as the first step of a new file
!> @param[in] suffix string appended to the base file name before .dcd
!> @ingroup io
      module subroutine dcdio_write(dcdinfo,istep,suffix)
         type(dcdinfo_t), intent(inout) :: dcdinfo
         character(*), intent(in) :: suffix
         integer, intent(in) :: istep
      end subroutine
   end interface

   interface
!> @brief Opens a dcd file to read a trajectory from and checks its format.
!> @param[in,out] dcdinfo state of the dcd file
!> @param[in] dcdfile name of the dcd file
!> @ingroup io
      module subroutine dcdfile_open(dcdinfo,dcdfile)
         type(dcdinfo_t), intent(inout) :: dcdinfo
         character(*), intent(in) :: dcdfile
      end subroutine
   end interface

   interface
!> @brief Reads the header of an open dcd file into dcdinfo.
!> @param[in,out] dcdinfo state of the dcd file
!> @param[in] dowrite the file is opened to append frames
!> @param[in] verbose print the titles (default true)
!> @ingroup io
      module subroutine dcdfile_read_header(dcdinfo,dowrite,verbose)
         type(dcdinfo_t), intent(inout) :: dcdinfo
         logical, intent(in) :: dowrite
         logical, intent(in), optional :: verbose
      end subroutine
   end interface

   interface
!> @brief Closes a dcd file and frees its titles.
!> @param[in,out] dcdinfo state of the dcd file
!> @ingroup io
      module subroutine dcdfile_close(dcdinfo)
         type(dcdinfo_t), intent(inout) :: dcdinfo
      end subroutine
   end interface

   interface
!> @brief Reads the next frame of a dcd file into the box and the coordinates.
!> @param[in,out] dcdinfo state of the dcd file
!> @ingroup io
      module subroutine dcdfile_read_next(dcdinfo)
         type(dcdinfo_t), intent(inout) :: dcdinfo
      end subroutine
   end interface

   interface
!> @brief Moves the read position of a dcd file forward by n frames.
!> @param[in,out] dcdinfo state of the dcd file
!> @param[in] n number of frames to skip (default 1)
!> @ingroup io
      module subroutine dcdfile_skip_next(dcdinfo,n)
         type(dcdinfo_t), intent(inout) :: dcdinfo
         integer(kind=4), intent(in), optional :: n
      end subroutine
   end interface

end
