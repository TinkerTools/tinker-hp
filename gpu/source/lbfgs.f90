!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##############################################################
!     ##                                                          ##
!     ##  subroutine lbfgs  --  limited memory BFGS optimization  ##
!     ##                                                          ##
!     ##############################################################
!
!
!     "lbfgs" is a limited memory BFGS quasi-newton nonlinear
!     optimization routine
!
!     literature references:
!
!     J. Nocedal, "Updating Quasi-Newton Matrices with Limited
!     Storage", Mathematics of Computation, 35, 773-782 (1980)
!
!     D. C. Lui and J. Nocedal, "On the Limited Memory BFGS Method
!     for Large Scale Optimization", Mathematical Programming,
!     45, 503-528 (1989)
!
!     J. Nocedal and S. J. Wright, "Numerical Optimization",
!     Springer-Verlag, New York, 1999, Section 9.1
!
!     variables and parameters:
!
!     nvar      number of parameters in the objective function
!     x0        contains starting point upon input, upon return
!                 contains the best point found
!     minimum   during optimization contains best current function
!                 value; returns final best function value
!     grdmin    normal exit if rms gradient gets below this value
!     ncalls    total number of function/gradient evaluations
!     max_iterations  optional maximum number of iterations, applied
!                 after the keyword reads so it overrides MAXITER
!
!     required external routines:
!
!     fgvalue    function to evaluate function and gradient values
!     optsave    subroutine to write out info about current status
!
!
#include "tinker_precision.h"
subroutine lbfgs (n,x0,minimum,grdmin,fgvalue,optsave,max_iterations)
   use domdec  , only: glob, nloc, nproc, rank
   use parallel, only: get_domain_comm, replicate
   use inform  , only: deb_Path, iprint, iwrite
   use iounit
   use config, only: count_key_records, fetch_key_record
   use status, only: failed, status_t
   use linmin, only: angmax, cappa, intmax, slpmax, stpmax, stpmin
   use math  , only: radian
   use minima, only: fctmin, maxiter, nextiter
   use interfaces, only: search
   use output, only: coordtype
   use scales, only: scale, set_scale
   use usage , only: use
   use tinheader, only: re_p
   use mpi   , only: MPI_ALLREDUCE, MPI_IN_PLACE, MPI_RPREC, MPI_SUM
   implicit none
   integer maxsav
   parameter (maxsav=20)
   integer i,j,k,l,m,ierr,n
   integer ,optional :: max_iterations
   integer next
   integer msav,muse
   integer niter,ncalls
   integer nerr,maxerr
   integer iglob
   real(r_p) f,f_old,fgvalue
   real(r_p) f_move,x_move
   real(r_p) g_norm,g_rms
   real(r_p) minimum
   real(r_p) temp0,temp1,temp2
   real(r_p) grdmin
   real(r_p) angle,beta
   real(r_p) rms
   real(r_p) ys,yy,gamma
   real(r_p) x0(*)
   real(r_p) rho(maxsav)
   real(r_p) alpha(maxsav)
   real(r_p), allocatable :: x_old(:)
   real(r_p), allocatable :: g(:)
   real(r_p), allocatable :: g_old(:)
   real(r_p), allocatable :: p(:)
   real(r_p), allocatable :: q(:)
   real(r_p), allocatable :: r(:)
   real(r_p), allocatable :: h0(:)
   real(r_p), allocatable :: s(:,:)
   real(r_p), allocatable :: y(:,:)
   logical done
   character*9 blank,opt_status
   character*20 keyword
   character*240 record
   character*240 string
   type(status_t) key_status
   external fgvalue,optsave
!
!
!     initialize some values to be used below
!c
!      if (3*n .gt. maxvar) then
!         if (rank.eq.0) then
!         write (iout,10)
!   10    format (/,' LBFGS  --  Too many Parameters,',
!     &              ' Increase the Value of MAXVAR')
!         return
!         end if
!      end if
   ncalls = 0
!      rms = sqrt(real(nvar,t_p))
   rms = sqrt(real(3*n,t_p))
   if (coordtype .eq. 'CARTESIAN') then
      rms = rms / sqrt(3.0_re_p)
   end if
   blank = '         '
   done = .false.
   nerr = 0
   maxerr = 2
   if (deb_Path) write(*,'(x,a)') "***lbfgs"
!
!     set default values for variable scale factors
!
   if (.not. set_scale) then
!$acc parallel loop async present(scale)
      do i = 1, 3*n
         if (scale(i) .eq. 0.0_re_p)  scale(i) = 1.0_re_p
      end do
   end if
!
!     set default parameters for the optimization
!
   msav = min(3*n,maxsav)
   if (fctmin .eq. 0.0_re_p)  fctmin = -1000000000.0_re_p
   if (maxiter .eq. 0)  maxiter = 1000000
   if (nextiter .eq. 0)  nextiter = 1
   if (iprint .lt. 0)  iprint = 1
   if (iwrite .lt. 0)  iwrite = 25
!
!     set default parameters for the line search
!
   if (stpmax .eq. 0.0_re_p)  stpmax = 5.0_re_p
   stpmin = 1.0d-16
   cappa = 0.9_re_p
   slpmax = 10000.0_re_p
   angmax = 180.0_re_p
   intmax = 5
!
!     search the keywords for optimization parameters
!
   do i = 1, count_key_records()
      next = 1
      call fetch_key_record (i,record,key_status)
      if (failed(key_status)) then
         write (0,'(/,a)') trim(key_status%message)
         call fatal
      end if
      call gettext (record,keyword,next)
      call upcase (keyword)
      string = record(next:240)
      if (keyword(1:14) .eq. 'LBFGS-VECTORS ') then
         read (string,*,err=20,end=20)  msav
      else if (keyword(1:17) .eq. 'STEEPEST-DESCENT ') then
         msav = 0
      else if (keyword(1:7) .eq. 'FCTMIN ') then
         read (string,*,err=20,end=20)  fctmin
      else if (keyword(1:8) .eq. 'MAXITER ') then
         read (string,*,err=20,end=20)  maxiter
      else if (keyword(1:8) .eq. 'STEPMAX ') then
         read (string,*,err=20,end=20)  stpmax
      else if (keyword(1:8) .eq. 'STEPMIN ') then
         read (string,*,err=20,end=20)  stpmin
      else if (keyword(1:6) .eq. 'CAPPA ') then
         read (string,*,err=20,end=20)  cappa
      else if (keyword(1:9) .eq. 'SLOPEMAX ') then
         read (string,*,err=20,end=20)  slpmax
      else if (keyword(1:7) .eq. 'ANGMAX ') then
         read (string,*,err=20,end=20)  angmax
      else if (keyword(1:7) .eq. 'INTMAX ') then
         read (string,*,err=20,end=20)  intmax
      else if (keyword(1:7) .eq. 'IWRITE ') then
         read (string,*,err=20,end=20)  iwrite
      end if
20    continue
   end do
   if (present(max_iterations))  maxiter = max_iterations
!
!     check the number of saved correction vectors
!
   if (msav.lt.0 .or. msav.gt.min(3*n,maxsav)) then
      msav = min(3*n,maxsav)
      write (iout,30)  msav
30    format (/,' LBFGS  --  Number of Saved Vectors Set to',&
         &' the Maximum of',i5)
   end if
!
!     print header information about the optimization method
!
   if (iprint .gt. 0 .and. rank.eq.0) then
      if (msav .eq. 0) then
         write (iout,40)
40       format (/,' Steepest Descent Gradient Optimization :')
         write (iout,50)
50       format (/,' SD Iter     F Value      G RMS     F Move',&
            &'    X Move   Angle  FG Call  Comment',/)
      else if (rank.eq.0) then
         write (iout,60)
60       format (/,' Limited Memory BFGS Quasi-Newton',&
            &' Optimization :')
         write (iout,70)
70       format (/,' QN Iter     F Value      G RMS     F Move',&
            &'    X Move   Angle  FG Call  Comment',/)
      end if
   end if
!
!     perform dynamic allocation of some local arrays
!
   allocate (x_old(3*n))
   allocate (g(3*n))
   allocate (g_old(3*n))
   allocate (p(3*n))
   allocate (q(3*n))
   allocate (r(3*n))
   allocate (h0(3*n))
   allocate (s(3*n,maxsav))
   allocate (y(3*n,maxsav))
!$acc enter data create(beta) async
!$acc data create(x_old,g,g_old,p,q,r,h0,s,y,alpha,rho) &
!$acc     present(x0,scale) async
!
!     evaluate the function and get the initial gradient
!
   niter   = nextiter - 1
   maxiter = niter + maxiter
   ncalls  = ncalls + 1
!
   f = fgvalue (x0,g)
!
!
   f_old  = f
   m      = 0
   gamma  = 1.0_re_p
   g_norm = 0.0_re_p
   g_rms  = 0.0_re_p
!$acc parallel loop async default(present)
   do i = 1, nloc
      do j = 1, 3
         iglob  = glob(i)
         g_norm = g_norm + g(3*(iglob-1)+j)*g(3*(iglob-1)+j)
         g_rms  = g_rms + (g(3*(iglob-1)+j)*scale(3*(iglob-1)+j))**2
      end do
   end do
   ! Wait for reduction to complete since g_norm are not device
   ! resident.
   ! Since PGI 20.4 Implicit Wait has been removed at compile
!$acc wait
   call MPI_ALLREDUCE(MPI_IN_PLACE,g_norm,1,MPI_RPREC,MPI_SUM,&
      &get_domain_comm(),ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,g_rms,1,MPI_RPREC,MPI_SUM,&
      &get_domain_comm(),ierr)
   g_norm  = sqrt(g_norm)
   g_rms   = sqrt(g_rms) / rms
   f_move  = 0.5_re_p * stpmax * g_norm
!
!     print initial information prior to first iteration
!
   if (iprint .gt. 0 .and. rank.eq.0) then
      if (f.lt.1.0d8 .and. f.gt.-1.0d7 .and. g_rms.lt.1.0d5) then
         write (iout,80)  niter,f,g_rms,ncalls
80       format (i6,f14.4,f11.4,29x,i7)
      else
         write (iout,90)  niter,f,g_rms,ncalls
90       format (i6,d14.4,d11.4,29x,i7)
      end if
   end if
!
!     write initial intermediate prior to first iteration
!
   if (iwrite .gt. 0 .and. rank.eq.0)  call optsave (niter,x0)
!
!     tests of the various termination criteria
!
   if (niter .ge. maxiter) then
      opt_status = 'IterLimit'
      done = .true.
   end if
   if (f .le. fctmin) then
      opt_status = 'SmallFct '
      done = .true.
   end if
   if (g_rms .le. grdmin) then
      opt_status = 'SmallGrad'
      done = .true.
   end if
!
!     start of a new limited memory BFGS iteration
!
   do while (.not. done)
      niter = niter + 1
      muse  = min(niter-1,msav)
      m     = m + 1
      if (m .gt. msav)  m = 1
!
!     estimate Hessian diagonal and compute the Hg product
!
!$acc parallel loop collapse(2) async
      do i = 1, nloc
         do j = 1, 3
            iglob = glob(i)
            h0(3*(iglob-1)+j) = gamma
            q(3*(iglob-1)+j)  = g(3*(iglob-1)+j)
         end do
      end do
      k = m
      do j = 1, muse
         k = k - 1
         if (k .eq. 0)  k = msav
         call replicate(glob(1:nloc), s(:,k), 3)
         call replicate(glob(1:nloc), y(:,k), 3)
!$acc serial async
         alpha(k) = 0.0_re_p
!$acc end serial
!$acc parallel loop gang vector async
         do i = 1, nloc
            iglob = glob(i)
            do l = 1, 3
               temp0 = s(3*(iglob-1)+l,k)*q(3*(iglob-1)+l)
!$acc atomic
               alpha(k) = alpha(k) + temp0
            end do
         end do
         if (nproc.gt.1) then
!$acc wait
!$acc host_data use_device(alpha)
            call MPI_ALLREDUCE(MPI_IN_PLACE,alpha(k),1,MPI_RPREC,&
               &MPI_SUM,get_domain_comm(),ierr)
!$acc end host_data
         end if
!$acc serial async
         alpha(k) = alpha(k) * rho(k)
!$acc end serial
!$acc parallel loop collapse(2) async
         do i = 1, nloc
            do l = 1, 3
               iglob = glob(i)
               q(3*(iglob-1)+l) = q(3*(iglob-1)+l) -&
                  &alpha(k)*y(3*(iglob-1)+l,k)
            end do
         end do
      end do
!$acc parallel loop collapse(2) async
      do i = 1, nloc
         do j = 1, 3
            iglob = glob(i)
            r(3*(iglob-1)+j) = h0(3*(iglob-1)+j) * q(3*(iglob-1)+j)
         end do
      end do
      do j = 1, muse
!$acc serial async present(beta)
         beta = 0.0_re_p
!$acc end serial
!$acc parallel loop collapse(2) async present(beta)
         do i = 1, nloc
            do l = 1, 3
               iglob = glob(i)
               beta = beta + y(3*(iglob-1)+l,k)*r(3*(iglob-1)+l)
            end do
         end do
!$acc wait
         if (nproc.gt.1) then
!$acc host_data use_device(beta)
            call MPI_ALLREDUCE(MPI_IN_PLACE,beta,1,MPI_RPREC,&
               &MPI_SUM,get_domain_comm(),ierr)
!$acc end host_data
         end if
!$acc serial async present(beta)
         beta = beta * rho(k)
!$acc end serial
!$acc parallel loop collapse(2) async present(beta)
         do i = 1, nloc
            do l = 1, 3
               iglob = glob(i)
               r(3*(iglob-1)+l) = r(3*(iglob-1)+l) +&
                  &s(3*(iglob-1)+l,k)*(alpha(k)-beta)
            end do
         end do
         k = k + 1
         if (k .gt. msav)  k = 1
      end do
!
!     set search direction and store current point and gradient
!
!$acc parallel loop collapse(2) async
      do i = 1, nloc
         do j = 1, 3
            iglob = glob(i)
            p(3*(iglob-1)+j) = -r(3*(iglob-1)+j)
            x_old(3*(iglob-1)+j) = x0(3*(iglob-1)+j)
            g_old(3*(iglob-1)+j) = g (3*(iglob-1)+j)
         end do
      end do
      call replicate(glob(1:nloc), x_old, 3)
      call replicate(glob(1:nloc), g_old, 3)
!
!     perform line search along the new conjugate direction
!
      opt_status = blank
      call search (n,f,g,x0,p,f_move,angle,ncalls,fgvalue,opt_status)
!
!     update variables based on results of this iteration
!
      ys = 0.0_re_p
      yy = 0.0_re_p
!$acc parallel loop collapse(2) async
      do i = 1, nloc
         do j = 1, 3
            iglob =  glob(i)
            s(3*(iglob-1)+j,m) = x0(3*(iglob-1)+j) -&
               &x_old(3*(iglob-1)+j)
            y(3*(iglob-1)+j,m) = g(3*(iglob-1)+j) -&
               &g_old(3*(iglob-1)+j)
            ys = ys + y(3*(iglob-1)+j,m)*s(3*(iglob-1)+j,m)
            yy = yy + y(3*(iglob-1)+j,m)*y(3*(iglob-1)+j,m)
         end do
      end do
!$acc wait
      if (nproc.gt.1) then
         call MPI_ALLREDUCE(MPI_IN_PLACE,ys,1,MPI_RPREC,&
            &MPI_SUM,get_domain_comm(),ierr)
         call MPI_ALLREDUCE(MPI_IN_PLACE,yy,1,MPI_RPREC,&
            &MPI_SUM,get_domain_comm(),ierr)
      end if
      gamma = abs(ys/yy)
!$acc serial async
      rho(m) = 1.0_re_p / ys
!$acc end serial
!
!     get the sizes of the moves made during this iteration
!
      f_move = f_old - f
      f_old  = f
      x_move = 0.0_re_p
!$acc parallel loop collapse(2) async
      do i = 1, nloc
         do j = 1, 3
            iglob = glob(i)
            if (use(iglob)) then
               x_move = x_move +((x0(3*(iglob-1)+j)-x_old(3*(iglob-1)+j))&
                  &/scale(3*(iglob-1)+j))**2
            end if
         end do
      end do
!$acc wait
      if (nproc.gt.1) then
         call MPI_ALLREDUCE(MPI_IN_PLACE,x_move,1,MPI_RPREC,&
            &MPI_SUM,get_domain_comm(),ierr)
      end if
      x_move = sqrt(x_move) / rms
      if (coordtype .eq. 'INTERNAL') then
         x_move = radian * x_move
      end if
!
!     compute the rms gradient per optimization parameter
!
      g_rms = 0.0_re_p
!$acc parallel loop collapse(2) async
      do i = 1, nloc
         do j = 1, 3
            iglob = glob(i)
            g_rms = g_rms + (g(3*(iglob-1)+j)*scale(3*(iglob-1)+j))**2
         end do
      end do
!$acc wait

      if (nproc.gt.1) then
         call MPI_ALLREDUCE(MPI_IN_PLACE,g_rms,1,MPI_RPREC,&
            &MPI_SUM,get_domain_comm(),ierr)
      end if
      g_rms = sqrt(g_rms) / rms
!
!     test for error due to line search problems
!
      if (opt_status.eq.'BadIntpln' .or. opt_status.eq.'IntplnErr') then
         nerr = nerr + 1
         if (nerr .ge. maxerr)  done = .true.
      else
         nerr = 0
      end if
!
!     test for too many total iterations
!
      if (niter .ge. maxiter) then
         opt_status = 'IterLimit'
         done = .true.
      end if
!
!     test the normal termination criteria
!
      if (f .le. fctmin) then
         opt_status = 'SmallFct '
         done = .true.
      end if
      if (g_rms .le. grdmin) then
         opt_status = 'SmallGrad'
         done = .true.
      end if
!
!     print intermediate results for the current iteration
!
      if (iprint .gt. 0 .and. rank.eq.0) then
         if (done .or. mod(niter,iprint).eq.0) then
            if (f.lt.1.0d8 .and. f.gt.-1.0d7 .and.&
               &g_rms.lt.1.0d5 .and. f_move.lt.1.0d5) then
               write (iout,100)  niter,f,g_rms,f_move,x_move,&
                  &angle,ncalls,opt_status
100            format (i6,f14.4,f11.4,f11.4,f10.4,f8.2,i7,3x,a9)
            else
               write (iout,110)  niter,f,g_rms,f_move,x_move,&
                  &angle,ncalls,opt_status
110            format (i6,d14.4,d11.4,d11.4,f10.4,f8.2,i7,3x,a9)
            end if
         end if
      end if
!
!     write intermediate results for the current iteration
!
      if ((iwrite .gt. 0).and.(rank.eq.0)) then
         if (done .or. mod(niter,iwrite).eq.0) then
            call optsave (niter,x0)
         end if
      end if
   end do
!
!     perform deallocation of some local arrays
!
!$acc end data
!$acc exit data delete(beta) async
   deallocate (x_old)
   deallocate (g)
   deallocate (g_old)
   deallocate (p)
   deallocate (q)
   deallocate (r)
   deallocate (h0)
   deallocate (s)
   deallocate (y)
!
!     set final value of the objective function
!
   minimum = f
   if (iprint .gt. 0 .and. rank.eq.0) then
      if (opt_status.eq.'SmallGrad' .or. opt_status.eq.'SmallFct ') then
         write (iout,120)  opt_status
120      format (/,' LBFGS  --  Normal Termination due to ',a9)
      else
         write (iout,130)  opt_status
130      format (/,' LBFGS  --  Incomplete Convergence due to ',a9)
      end if
   end if
   return
end
