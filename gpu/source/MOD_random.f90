!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #############################################################
!     ##                                                         ##
!     ##  function random  --  portable random number generator  ##
!     ##                                                         ##
!     #############################################################
!
!
!     "random" generates a random number on [0,1] via a long
!     period generator due to L'Ecuyer with Bays-Durham shuffle
!
!     literature references:
!
!     P. L'Ecuyer, Communications of the ACM, 31, 742-774 (1988)
!
!     W. H. Press, S. A. Teukolsky, W. T. Vetterling and B. P.
!     Flannery, Numerical Recipes (Fortran), 2nd Ed., Cambridge
!     University Press, 1992, Section 7.1
!
!
#include "tinker_macro.h"
module random_mod
   use domdec
   use inform
   use iounit
   use config, only: fetch_key, has_key
   use math
   use status, only: failed, status_t
   use tinheader,only:ti_p,re_p
   use tinMemory,only:prmem_request
#ifdef _OPENACC
   !use iso_c_binding
   use curand
   use openacc
   use iso_c_binding, only: c_int
   !use curand_device
   !use cudafor
   !use openacc_curand
#endif
   implicit none
#include "tinker_macro.h"
   private
   integer im1,ia1,iq1,ir1
   integer im2,ia2,iq2,ir2
   integer big,nshuffle
   integer imm1,ndiv
   integer iyr
   integer:: seed,seed2,seed_save=0
   ! seed before the per-process offset, and the stream shared by the
   ! processes of a domain (see start_shared_noise)
   integer:: seed_base=0
   integer:: shared_s1=0,shared_s2=0
   logical:: shared_on=.false.
   integer(8) npick,npickD,npickDr
   real(t_p) factor_u,store
   real(t_p),public,allocatable::samplevec(:)
   real(t_p),public :: pick
   real(r_p),public ::pick1
   logical first
   logical compute
#ifdef _OPENACC
   ! angles of the random unit vectors of rand_unitgpu, apart from its
   ! output (which may be samplevec)
   real(t_p),allocatable :: unitang(:)
   ! the last normal number of an odd count (the generator makes pairs)
   real(8) :: oddR8(2)
   real(4) :: oddR4(2)
!$acc declare create(oddR8,oddR4)
   type(curandGenerator) :: curng_shared
   logical :: has_shared_gen=.false.
#endif
#ifdef _OPENACC
!      type(curandStateXORWOW),pointer :: curng(:)
!      integer Ncurng
!!$acc declare device_resident(curng)
!      parameter (Ncurng=5120)
   type(curandGenerator) :: curng
   logical :: has_curng=.false.
   logical, public :: host_rand_platform=.false.
#else
   logical,parameter,public::host_rand_platform=.true.
#endif
   parameter (im1=2147483563)
   parameter (ia1=40014)
   parameter (iq1=53668)
   parameter (ir1=12211)
   parameter (im2=2147483399)
   parameter (ia2=40692)
   parameter (iq2=52774)
   parameter (ir2=3791)
   parameter (big=141803398)
   parameter (nshuffle=32)
   parameter (imm1=im1-1)
   parameter (ndiv=1+imm1/nshuffle)
   parameter (factor_u=1.0_ti_p/im1)
   integer ishuffle(nshuffle)
   data first  / .true. /
   data compute  / .true. /

   public :: init_rand_engine,random,randomvec,normal,normalvec&
#ifdef _OPENACC
      &,init_curand_engine,randomgpu,normalgpu,rand_unitgpu&
      &,normalgpuR4,reset_curand_seed,disp_ranvec&
#endif
      &,ranvec,sphere,get_randseed,get_pickcount,normalarray,chisquare&
      &,shared_noise_started,start_shared_noise,normal_shared,uniform_shared&
      &,release_curand_engines
#ifdef _OPENACC
   public :: rand_unit_shared
#endif


#ifdef _OPENACC
   interface normalgpu
   module procedure normalgpuR4
   module procedure normalgpuR8
   end interface
#endif

   interface normalarray
      module procedure normalarrayR4
      module procedure normalarrayR8
   end interface
contains

   integer function get_randseed()
      get_randseed = seed_save
   end function

   subroutine get_pickcount(npic,npicD,npicDr)
      implicit none
      integer(8) npic, npicD, npicDr
      npic  = npick
      npicD = npickD
      npicDr= npickDr
   end subroutine

   subroutine init_rand_engine
      implicit none
      integer i,k
      integer year,month,day
      integer hour,minute,second
      type(status_t) key_status
!
!
!     random number seed is first set to a big number,
!     then incremented by the seconds elapsed this decade
!
      first = .false.
      if (seed_save.eq.0) then
         seed = big
         call calendar (year,month,day,hour,minute,second)
         year = mod(year,10)
         seed = seed + 32140800*year + 2678400*(month-1)
         seed = seed + 86400*(day-1) + 3600*hour
         seed = seed + 60*minute + second + 10*ranktot
         seed_base = seed - 10*ranktot
!
!        search the keywords for a random number seed
!
         if (has_key('RANDOMSEED')) then
            call fetch_key('RANDOMSEED', seed, key_status)
            if (failed(key_status)) then
               write(0,'(/,a)') trim(key_status%message)
               call fatal
            end if
            seed = max(1,seed)
            seed_base = seed
         end if
         seed = seed + ranktot
      else
         seed = seed_save
      end if
!
!     print the value used for the random number seed
!
      if ((verbose).and.(ranktot.eq.0)) then
         write (iout,20)  seed
20       format (/,' Random Number Generator Initialized',&
            &' with SEED :',3x,i12)
      end if
!
!     Initiate counter
!
      npick=0
!
!     warm up and then load the shuffling table
!
      seed_save = seed
      seed2 = seed
      do i = nshuffle+8, 1, -1
         k = seed / iq1
         seed = ia1 * (seed-k*iq1) - k*ir1
         if (seed .lt. 0)  seed = seed + im1
         if (i .le. nshuffle)  ishuffle(i) = seed
      end do
      iyr = ishuffle(1)
   end subroutine


   function random ()
      implicit none
      real(t_p) random
      integer k,i

      if (first) call init_rand_engine
!
!     get a new random number value each call
!
      k = seed / iq1
      seed = ia1*(seed-k*iq1) - k*ir1
      if (seed .lt. 0)  seed = seed + im1
      k = seed2 / iq2
      seed2 = ia2*(seed2-k*iq2) - k*ir2
      if (seed2 .lt. 0)  seed2 = seed2 + im2
      i = 1 + iyr/ndiv
      iyr = ishuffle(i) - seed2
      ishuffle(i) = seed
      if (iyr .lt. 1)  iyr = iyr + imm1
      random = factor_u * iyr
!
!     print the value of the current random number
!
      !Incement counter
      npick = npick+1
!     if (debug) then
!        write (iout,30)  random
!  30    format (' RANDOM  --  The Random Number Value is',f12.8)
!     end if
      return
   end
!
!     a stream shared by the processes of a domain: every process draws
!     the same numbers in the same order, so that noise drawn for all
!     the atoms and indexed by the global atom does not depend on the
!     domain decomposition; the per-process streams above are unchanged
!
   logical function shared_noise_started()
      shared_noise_started = shared_on
   end function

   subroutine start_shared_noise(comm)
      use mpi
      implicit none
      integer,intent(in):: comm
      integer :: comm_rank,shared_seed,ierr,istat
      if (first) call init_rand_engine
      call MPI_COMM_RANK(comm,comm_rank,ierr)
      ! the clock seed may differ between processes: take process 0's
      shared_seed = seed_base
      call MPI_BCAST(shared_seed,1,MPI_INTEGER,0,comm,ierr)
      shared_s1 = 1 + mod(abs(shared_seed),im1-1)
      shared_s2 = 1 + mod(abs(shared_seed)/7+12345,im2-1)
#ifdef _OPENACC
      if (.not.host_rand_platform) then
!
!     a generator from an earlier call is replaced, not leaked
!
         if (has_shared_gen) then
            istat = curandDestroyGenerator(curng_shared)
            if (istat.ne.0)&
               &print*,'shared curand generator replacement failed ',istat
            has_shared_gen = .false.
         end if
         istat = curandCreateGenerator(curng_shared,&
            &CURAND_RNG_PSEUDO_DEFAULT)
         has_shared_gen = (istat.eq.0)
         istat = istat + curandSetPseudoRandomGeneratorSeed(curng_shared,&
            &shared_seed)
         if (istat.ne.0)&
            &print*,'curand shared generator initialisation failed ',istat
      end if
#endif
      shared_on = .true.
   end subroutine
!
!     uniform number on (0,1) of the shared host stream (L'Ecuyer's
!     combined generator, without the shuffle of random)
!
   real(8) function next_shared_uniform()
      implicit none
      integer :: k,z
      k = shared_s1 / iq1
      shared_s1 = ia1*(shared_s1-k*iq1) - k*ir1
      if (shared_s1 .lt. 0)  shared_s1 = shared_s1 + im1
      k = shared_s2 / iq2
      shared_s2 = ia2*(shared_s2-k*iq2) - k*ir2
      if (shared_s2 .lt. 0)  shared_s2 = shared_s2 + im2
      z = shared_s1 - shared_s2
      if (z .lt. 1)  z = z + imm1
      next_shared_uniform = real(z,8)/real(im1,8)
   end function
!
!     n normal numbers of the shared stream in array, on the device; the
!     device generator makes pairs, so array holds at least n+1 values;
!     stream_ is the OpenACC queue whose CUDA stream runs the generator,
!     otherwise the main asynchronous stream (acc_async_noval)
!
   subroutine normal_shared(array,n,stream_)
      implicit none
      real(t_p),intent(inout):: array(*)
      integer,intent(in):: n
      integer,intent(in),optional::stream_
      integer :: i,num,istat,queue
      real(8) :: r,theta
      real(t_p) :: mean,stddev
      if (.not.shared_on) then
         write(iout,'(a)') ' normal_shared: the shared stream is not started'
         call fatal
      end if
#ifdef _OPENACC
      if (.not.host_rand_platform) then
         mean = 0; stddev = 1
         num = n + mod(n,2)
         istat = 0
         queue = acc_async_noval
         if (present(stream_)) queue = stream_
         istat = istat + curandSetStream(curng_shared,&
            &acc_get_cuda_stream(queue))
!        the generator writes to the device copy of array
!$acc host_data use_device(array)
         istat = istat + curandGenerate(curng_shared,array,num,mean,stddev)
!$acc end host_data
         if (istat.ne.0) print*,'ERROR in curandGenerate (shared)',istat
         return
      end if
#endif
      do i = 1, n, 2
         r = sqrt(-2.0d0*log(next_shared_uniform()))
         theta = 2.0d0*pi*next_shared_uniform()
         array(i) = real(r*cos(theta),t_p)
         if (i+1.le.n) array(i+1) = real(r*sin(theta),t_p)
      end do
!$acc update device(array(1:n))
   end subroutine
!
!     n uniform numbers on (0,1] of the shared stream in array, on the
!     device; stream_ selects the CUDA stream of the generator as in
!     normalgpuR4
!
   subroutine uniform_shared(array,n,stream_)
      implicit none
      real(t_p),intent(inout):: array(*)
      integer,intent(in):: n
      integer,intent(in),optional::stream_
      integer :: i,istat,queue
      if (.not.shared_on) then
         write(iout,'(a)') ' uniform_shared: the shared stream is not started'
         call fatal
      end if
#ifdef _OPENACC
      if (.not.host_rand_platform) then
         istat = 0
         queue = acc_async_noval
         if (present(stream_)) queue = stream_
         istat = istat + curandSetStream(curng_shared,&
            &acc_get_cuda_stream(queue))
!        the generator writes to the device copy of array
!$acc host_data use_device(array)
         istat = istat + curandGenerate(curng_shared,array,n)
!$acc end host_data
         if (istat.ne.0) print*,'ERROR in curandGenerate (shared)',istat
         return
      end if
#endif
      do i = 1, n
         array(i) = real(next_shared_uniform(),t_p)
      end do
!$acc update device(array(1:n))
   end subroutine

   subroutine normalarrayR4(array,n,mean_,stddev_,stream_)
      implicit none
      real(4), intent(inout) ::  array(*)
      integer,   intent(in)::n
      integer,   intent(in),optional::stream_
      real(4), intent(in),optional::mean_,stddev_
      integer:: i

#ifdef _OPENACC
      if(.not. host_rand_platform) then
         call normalgpuR4(array,n,mean_,stddev_,stream_)
      endif
#endif
      if (host_rand_platform) then
         do i = 1, n
            array(i) = normal()
         end do
         if (present(stddev_)) array(1:n) = array(1:n) * stddev_
         if (present(mean_))   array(1:n) = array(1:n) + mean_
!$acc update device(array(1:n)) async
      end if

   end subroutine normalarrayR4

   subroutine normalarrayR8(array,n,mean_,stddev_,stream_)
      implicit none
      real(8), intent(inout) ::  array(*)
      integer,   intent(in)::n
      integer,   intent(in),optional::stream_
      real(8), intent(in),optional::mean_,stddev_
      integer:: i

#ifdef _OPENACC
      if (.not. host_rand_platform) then
         call normalgpuR8(array,n,mean_,stddev_,stream_)
      endif
#endif
      if (host_rand_platform) then
         do i = 1, n
            array(i) = normal()
         end do
         if (present(stddev_)) array(1:n) = array(1:n) * stddev_
         if (present(mean_))   array(1:n) = array(1:n) + mean_
!$acc update device(array(1:n)) async
      end if

   end subroutine normalarrayR8

#ifdef _OPENACC
!
!      All functions within this scope are specific to the GPU
!
!     Inititiate curand generator
!
!      subroutine init_curand_engine
!      implicit none
!      type(c_ptr) :: c_curng
!      type(c_devptr) :: cdev_curng
!      integer i
!      write(*,*),'***** Init curand generator engine with seed ',
!     &          ,seed, ' ***** '
!
!      if (first) call init_rand_engine
!
!      cdev_curng = acc_malloc(Ncurng*sizeof(curandStateXORWOW))
!      c_curng    = acc_hostptr(cdev_curng)
!c
!c     Translate c to fortran pointer
!c
!      call c_f_pointer(c_curng,curng,(/Ncurng/))
!
!!$acc parallel loop deviceptr(curng)
!      do i = 1,Ncurng
!         call curand_init(seed_save,i,0,curng(i))
!      end do
!      end

   subroutine init_curand_engine(n,stream)
      implicit none
      integer,intent(in)::n
      integer,  optional::stream
      integer :: istat=0,siz

      if (first) call init_rand_engine
!
!     Allocate samplevec
!
      first = .false.
      siz   = 3*n
      if (btest(siz,0)) siz = siz + 1  !check if siz is odd
      call prmem_request(samplevec,siz)
!
!     a generator from an earlier call is replaced, not leaked
!
      if (has_curng) then
         istat = curandDestroyGenerator(curng)
         if (istat.ne.0)&
            &print*,'curand engine replacement failed ',istat
         has_curng = .false.
      end if
!
!     Select the cuRand pseudo Generator type
!
!     istat = istat + curandCreateGenerator(curng,
!    &                   CURAND_RNG_PSEUDO_XORWOW)
      istat = curandCreateGenerator(curng,&
         &CURAND_RNG_PSEUDO_DEFAULT)
      has_curng = (istat.eq.0)
!     istat = istat + curandCreateGenerator(curng,
!    &                   CURAND_RNG_PSEUDO_MRGP32)

      istat = istat + curandSetPseudoRandomGeneratorSeed(curng,&
         &seed_save)
!
!     Initiate counter
!
      npickD = 0
      npickDr= 0
!
!     Set cuda stream if necessary
!
      if (present(stream))&
         &istat = istat + curandSetStream(curng,&
         &acc_get_cuda_stream(stream))

      if (istat.ne.0)&
         &print*,'curand initialisation failed ',istat

   end subroutine

   subroutine reset_curand_seed
      implicit none
      integer istat
      istat = curandSetPseudoRandomGeneratorSeed(curng,&
         &seed_save)
      if (istat.ne.0)&
         &print*,'curand set seed failed ',istat
   end subroutine
!
!     get a sample following uniform distribution on GPU
!
   subroutine randomgpu(array,n,stream_)
      implicit none
      real(t_p), array(*)
      integer, intent(in):: n
      integer, intent(in),optional::stream_
      integer:: istat,queue
      istat = 0

      queue = acc_async_noval
      if (present(stream_)) queue = stream_
      istat = istat + curandSetStream(curng,acc_get_cuda_stream(queue))

!$acc host_data use_device(array)
      istat = istat + curandGenerate(curng,array,n)
!$acc end host_data
      if (istat.ne.0) print*,'ERROR in curandGenerate',istat

      !Increment counter
      npickDr= npickDr+ n
   end
!
!     get a sample following normal distribution on GPU
!
   subroutine normalgpuR8(array,n,mean_,stddev_,stream_)
      implicit none
      real(8), array(*)
      integer,   intent(in)::n
      integer,   intent(in),optional::stream_
      real(8), intent(in),optional::mean_,stddev_
      real(8) mean,stddev
      integer istat,num,queue
      istat=0

      mean   = 0.0
      stddev = 1.0
      if (present(mean_)) mean = mean_
      if (present(stddev_)) stddev = stddev_
      queue = acc_async_noval
      if (present(stream_)) queue = stream_
      istat = istat + curandSetStream(curng,acc_get_cuda_stream(queue))

      ! the normal generator makes pairs: with an odd count, the last
      ! number goes through oddR8 instead of past the end of array
      num = n - mod(n,2)

      if (num.gt.0) then
!$acc host_data use_device(array)
      istat = istat + curandGenerate(curng,array,num,mean,stddev)
!$acc end host_data
      end if
      if (num.lt.n) then
!$acc host_data use_device(oddR8)
         istat = istat + curandGenerate(curng,oddR8,2,mean,stddev)
!$acc end host_data
!$acc serial present(array(n:n),oddR8)
         array(n) = oddR8(1)
!$acc end serial
         num = num + 2
      end if

      if (istat.ne.0) print*,'ERROR in curandGenerateNormalR8',istat
      !Increment counter
      npickD = npickD + num
   end subroutine
!
!     get a sample following normal distribution on GPU with forced simple precision
!
   subroutine normalgpuR4(array,n,mean_,stddev_,stream_)
      implicit none
      real(4), array(*)
      integer,   intent(in)::n
      integer,   intent(in),optional::stream_
      real(4), intent(in),optional::mean_,stddev_
      real(4):: mean,stddev
      integer :: istat,num,queue
      istat=0

      mean=0.0; stddev=1.0
      if (present(mean_)) mean = mean_
      if (present(stddev_)) stddev = stddev_
      queue = acc_async_noval
      if (present(stream_)) queue = stream_
      istat = istat + curandSetStream(curng,acc_get_cuda_stream(queue))

      ! the normal generator makes pairs: with an odd count, the last
      ! number goes through oddR4 instead of past the end of array
      num = n - mod(n,2)

      if (num.gt.0) then
!$acc host_data use_device(array)
      istat = istat + curandGenerate(curng,array,num,mean,stddev)
!$acc end host_data
      end if
      if (num.lt.n) then
!$acc host_data use_device(oddR4)
         istat = istat + curandGenerate(curng,oddR4,2,mean,stddev)
!$acc end host_data
!$acc serial present(array(n:n),oddR4)
         array(n) = oddR4(1)
!$acc end serial
         num = num + 2
      end if

      if (istat.ne.0) print*,'ERROR in curandGenerateNormalR4',istat
      !Increment counter
      npickD = npickD + num
   end subroutine
!
!     Following the principle of ranvec but using the spherical approch
!     to minimize calls to cuRand library and also operates on an array
!
!
!     random unit vectors of the n atoms from the shared stream, by global
!     atom (vector on the device)
!
   subroutine rand_unit_shared (vector,n,stream_)
      implicit none
      integer,  intent(in) :: n
      real(t_p),intent(inout):: vector(3,*)
      integer,  intent(in),optional:: stream_
      integer i,queue
      real(t_p) pi
      parameter(pi=3.141592653589793d0)
      if (allocated(unitang)) then
         if (size(unitang).lt.2*n+2) then
!$acc exit data delete(unitang)
            deallocate (unitang)
         end if
      end if
      if (.not.allocated(unitang)) then
         allocate (unitang(2*n+2))
!$acc enter data create(unitang)
      end if
      queue = acc_async_noval
      if (present(stream_)) queue = stream_
!$acc wait
      call uniform_shared(unitang,2*n,queue)
!$acc parallel loop default(present) async(queue)
      do i = 0, n-1
         vector(1,i+1) = sin(-pi + 2*pi*unitang(1+2*i))&
            &*cos(-0.5*pi + pi*unitang(2+2*i))
         vector(2,i+1) = sin(-pi + 2*pi*unitang(1+2*i))&
            &*sin(-0.5*pi + pi*unitang(2+2*i))
         vector(3,i+1) = cos(-pi + 2*pi*unitang(1+2*i))
      end do
   end subroutine

   subroutine rand_unitgpu (vector,n)
      implicit none
      integer i,j
      integer,  intent(in) :: n
      real(t_p),intent(out):: vector(3,*)
      real(t_p), theta,phi,pi
      real(t_p) x,y,s
      parameter(pi=3.141592653589793d0)
!
!     get a pair of random spherical coordinates
!
      if (allocated(unitang)) then
         if (size(unitang).lt.2*n+2) then
!$acc exit data delete(unitang)
            deallocate (unitang)
         end if
      end if
      if (.not.allocated(unitang)) then
         allocate (unitang(2*n+2))
!$acc enter data create(unitang)
      end if
      call randomgpu(unitang,2*n+2)

!$acc parallel loop collapse(2) default(present) async
      do i = 0, n-1; do j = 1, 2
            if (btest(j,0)) then
               unitang(1+2*i) = -pi + 2*pi*unitang(1+2*i) !theta angle
            else
               unitang(2+2*i) = -0.5*pi + pi*unitang(2+2*i) !phi angle
            end if
         end do; end do
!
!     construct the 3-dimensional random unit vector
!
!$acc parallel loop collapse(2) default(present) async
      do i = 0, n-1; do j= 1, 3
            if (j.eq.1) then
               vector(1,i+1) = sin(unitang(1+2*i))*cos(unitang(2+2*i))
            else if (j.eq.2) then
               vector(2,i+1) = sin(unitang(1+2*i))*sin(unitang(2+2*i))
            else
               vector(3,i+1) = cos(unitang(1+2*i))
            end if
         end do; end do
!
!     print the components of the random unit vector
!
!     if (debug) then
!        write (iout,10)  vector(1),vector(2),vector(3)
!  10    format (' RANVEC  --  The Random Vector is',3f10.4)
!     end if
   end

#endif
!
!     Release the cuRAND generators and the device scratch buffers made by
!     init_curand_engine, start_shared_noise and rand_unitgpu; each is
!     released once, and repeated calls find nothing to release
!
   subroutine release_curand_engines()
      implicit none
#ifdef _OPENACC
      integer:: istat

      if (has_curng) then
         istat = curandDestroyGenerator(curng)
         if (istat.ne.0)&
            &print*,'curand engine destruction failed'
         has_curng = .false.
      end if
      if (has_shared_gen) then
         istat = curandDestroyGenerator(curng_shared)
         if (istat.ne.0)&
            &print*,'shared curand generator destruction failed'
         has_shared_gen = .false.
      end if
      if (allocated(unitang)) then
!$acc exit data delete(unitang)
         deallocate (unitang)
      end if
      call prmem_request(samplevec,0)
#endif
!     the host noise stream is a host flag, set in every build
      shared_on = .false.

   end subroutine release_curand_engines
   subroutine disp_ranvec(n)
      implicit none
      integer i,n
16    format(I4,10F9.6)
      !call randomgpu(samplevec(1),20)
      !call normalgpu(samplevec(1),10)
      !call randomgpu(samplevec(11),10)
      !call normalgpu(samplevec(21),20)
!$acc wait
!$acc update host(samplevec(1:500))
      do i = 0,4
         print 16, i*10, samplevec(i*10+1:i*10+10)
      end do
   end subroutine
!
!
!     ############################################################
!     ##                                                        ##
!     ##  function normal  --  random number from normal curve  ##
!     ##                                                        ##
!     ############################################################
!
!
!     "normal" generates a random number from a normal Gaussian
!     distribution with a mean of zero and a variance of one
!
!
   function normal ()
      implicit none
      real(t_p) v1,v2,rsq
      real(t_p) factorn,normal
!
!
!     get a pair of random values from the distribution
!
      if (compute) then
10       continue
         v1 = 2.0_ti_p * random () - 1.0_ti_p
         v2 = 2.0_ti_p * random () - 1.0_ti_p
         rsq = v1**2 + v2**2
         if (rsq .ge. 1.0_ti_p)  goto 10
         factorn = sqrt(-2.0_ti_p*log(rsq)/rsq)
         store = v1 * factorn
         normal = v2 * factorn
         compute = .false.
!
!     use the second random value computed at the last call
!
      else
         normal = store
         compute = .true.
      end if
!
!     print the value of the current random number
!
!     if (debug) then
!        write (iout,20)  normal
!  20    format (' NORMAL  --  The Random Number Value is',f12.8)
!     end if
      return
   end
!
!
!     ############################################################
!     ##                                                        ##
!     ##  function chisquare  --  chi-squared random number     ##
!     ##                                                        ##
!     ############################################################
!
!
!     "chisquare" generates a random number from the chi-squared
!     distribution with k degrees of freedom, the distribution of the
!     sum of the squares of k normal deviates, in a time independent
!     of k: twice a gamma deviate of shape k/2, drawn by the method of
!     G. Marsaglia and W. W. Tsang, ACM Trans. Math. Softw. 26, 363
!     (2000)
!
   function chisquare (k)
      implicit none
      integer,intent(in):: k
      real(r_p) chisquare
      real(r_p) a,c,d,u,v,x
!
      if (k .le. 0) then
         chisquare = 0.0_re_p
      else if (k .eq. 1) then
         x = normal ()
         chisquare = x * x
      else
         a = 0.5_re_p * real(k,r_p)
         d = a - 1.0_re_p/3.0_re_p
         c = 1.0_re_p / sqrt(9.0_re_p*d)
10       continue
         x = normal ()
         v = 1.0_re_p + c*x
         if (v .le. 0.0_re_p)  goto 10
         v = v * v * v
         u = random ()
         if (log(u) .ge. 0.5_re_p*x*x + d - d*v + d*log(v))  goto 10
         chisquare = 2.0_re_p * d * v
      end if
   end
!
!     get a sample following uniform distribution
!
   subroutine randomvec(array,n)
      implicit none
      real(t_p) array(*)
      integer n,i
      do i = 1,n; array(i) = random(); end do
   end subroutine
!
!     get a sample following normal distribution
!
   subroutine normalvec(array,n)
      implicit none
      real(t_p) array(n)
      integer i,n
      do i = 1,n; array(i) = normal(); end do;
   end subroutine
!
!
!     ##############################################################
!     ##                                                          ##
!     ##  subroutine ranvec  --  unit vector in random direction  ##
!     ##                                                          ##
!     ##############################################################
!
!
!     "ranvec" generates a unit vector in 3-dimensional
!     space with uniformly distributed random orientation
!
!     literature references:
!
!     G. Marsaglia, Ann. Math. Stat., 43, 645 (1972)
!
!     R. C. Rapaport, The Art of Molecular Dynamics Simulation,
!     2nd Edition, Cambridge University Press, 2004, Section 18.4
!
!
   subroutine ranvec (vector)
      implicit none
      real(t_p) x,y,s
      real(t_p) vector(3)
!
!
!     get a pair of appropriate components in the plane
!
      s = 2.0_ti_p
      do while (s .ge. 1.0_ti_p)
         x = 2.0_ti_p * random () - 1.0_ti_p
         y = 2.0_ti_p * random () - 1.0_ti_p
         s = x**2 + y**2
      end do
!
!     construct the 3-dimensional random unit vector
!
      vector(3) = 1.0_ti_p - 2.0_ti_p*s
      s = 2.0_ti_p * sqrt(1.0_ti_p - s)
      vector(2) = s * y
      vector(1) = s * x
!
!     print the components of the random unit vector
!
!     if (debug) then
!        write (iout,10)  vector(1),vector(2),vector(3)
!  10    format (' RANVEC  --  The Random Vector is',3f10.4)
!     end if
      return
   end
!
!
!     ##############################################################
!     ##                                                          ##
!     ##  subroutine sphere  --  uniform set of points on sphere  ##
!     ##                                                          ##
!     ##############################################################
!
!
!     "sphere" finds a specified number of uniformly distributed
!     points on a sphere of unit radius centered at the origin
!
!     literature reference:
!
!     E. B. Saff and A. B. J. Kuijlaars, "Distributing Many
!     Points on a Sphere", The Mathematical Intelligencer,
!     19, 5-11 (1997)
!
!
   subroutine sphere (ndot,dot)
      implicit none
      integer i,ndot
      real(t_p) theta,phi
      real(t_p) h,phiold
      real(t_p) tot,tot1
      real(t_p) dot(3,*)
!
!
!     find spherical coordinates then convert to Cartesian
!
      tot = real(ndot,t_p)
      tot1 = real(ndot-1,t_p)
      do i = 1, ndot
         h = -1.0_ti_p + 2.0_ti_p*real(i-1,t_p)/tot1
         theta = acos(h)
         if (i.eq.1 .or. i.eq.ndot) then
            phi = 0.0_ti_p
         else
            phi = mod(phiold+3.6_ti_p/sqrt(tot*(1.0_ti_p-h*h)),&
               &2.0_ti_p*pi)
         end if
         dot(1,i) = sin(theta) * cos(phi)
         dot(2,i) = sin(theta) * sin(phi)
         dot(3,i) = cos(theta)
         phiold = phi
      end do
      return
   end
end module
