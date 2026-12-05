!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #############################################################
!     ##                                                         ##
!     ##  subroutine kewald  --  Ewald sum parameter assignment  ##
!     ##                                                         ##
!     #############################################################
!
!
!     "kewald" assigns particle mesh Ewald parameters and options
!     for a periodic system
!
!
#include "tinker_macro.h"
subroutine kewald
   use atoms, only: n
   use bound, only: use_bounds
   use boxes, only: alpha, beta, gamma, orthogonal, xbox, ybox, zbox
   use chunks, only: grdoff, nlpts, nrpts
   use config, only: count_key_records, fetch_key_record
   use cutoff, only: dewaldcut, ewaldcut
   use domdec, only: ndir, nproc, nrec, rank, rank_bis, ranktot
   use parallel, only: get_domain_comm, get_recip_comm
   use ewald, only: adewald, aeewald, aewald, apewald, boundary
   use fft, only: iend1, iend2, isize1, isize2, istart1, istart2, jend1, jend2, &
      jsize1, jsize2, jstart1, jstart2, kend1, kend2, ksize1, ksize2, kstart1, &
      kstart2, n1mpimax, n2mpimax, n3mpimax, ngrid1, ngrid2
   use inform, only: verbose
   use iounit, only: iout
   use mpi
   use pme, only: bsdorder, bseorder, bsmod1, bsmod2, bsmod3, bsorder, bsporder, &
      igrid, ndfft1, ndfft2, ndfft3, nefft1, nefft2, nefft3, nfft1, nfft2, nfft3, &
      qfac_2d
   use potent
   use sizes, only: maxfft
   use status, only: failed, status_t
   use tinheader
   use tinMemory, only: mhostacc, memrealloc, prmem_request
   implicit none
   integer maxpower
   parameter (maxpower=63)
   integer i,k,next
   integer ifft1,ifft2,ifft3
   integer nbig,minfft
   integer iefft1,idfft1
   integer iefft2,idfft2
   integer iefft3,idfft3
   integer multi(maxpower)
   integer iproc,ierr,nprocloc
   real(r_p) delta,edens,ddens
   real(t_p) rmax
   real(t_p) siz,slope
   real(t_p) fft1,fft2,fft3
   character*20 keyword
   character*240 record
   character*240 string
   type(status_t) key_status
120 format('2d parallel FFT grid : ','Ngrid1 = ',I5,2x,'Ngrid2 = ',I5)

   parameter(&!PME grid size must be even with factors of only 2, 3 and 5
      &multi=(/  2,   4,   6,   8,  10,  12,  16,  18,  20,&
      &24,  30,  32,  36,  40,  48,  50,  54,  60,&
      &64,  72,  80,  90,  96, 100, 108, 120, 128,&
      &144, 150, 160, 162, 180, 192, 200, 216, 240,&
      &250, 256, 270, 288, 300, 320, 324, 360, 384,&
      &400, 432, 450, 480, 486, 500, 512, 540, 576,&
      &600, 640, 648, 720, 750, 768, 800, 810, 864 /))

   nprocloc = merge(nrec,nproc,use_pmecore)
!
!     allocate global arrays
!
   !if (.not.allocated(igrid)) then
   !   allocate (igrid(3,n))
   !end if
   ! Removed declare on igrid
   call prmem_request(igrid,3,n)
!
!
!     default boundary treatment, B-spline order and grid density
!
   boundary = 'TINFOIL'
   bseorder = 5
   bsporder = 5
   bsdorder = 4
   edens    = 1.2_re_p
   ddens    = 0.8_re_p
   aeewald  = 0.4_ti_p
   apewald  = 0.4_ti_p
   adewald  = 0.4_ti_p
   minfft   = 16
!
!     estimate an optimal value for the Ewald coefficient
!
   call ewaldcof (aeewald,ewaldcut)
   if (use_dewald)  call ewaldcof (adewald,dewaldcut)
!
!     modify Ewald coefficient for small unitcell dimensions
!
   if (use_polar) then
      apewald = aeewald
      siz     = min(xbox,ybox,zbox)
      if (siz .lt. 6.0_ti_p) then
         slope = (1.0_ti_p-apewald) / 2.0_ti_p
         apewald = apewald + slope*(6.0_ti_p-siz)
         minfft = 64
         if (verbose) then
            write (iout,10)
10          format (/,' KEWALD  --  Warning, PME Grid Expanded',&
               &' due to Small Cell Size')
         end if
      end if
   end if
!
!     set the system extent for nonperiodic Ewald summation
!
   if (.not. use_bounds) then
      call extent (rmax)
      xbox = 2.0_re_p * (rmax+ewaldcut)
      ybox = xbox
      zbox = xbox
      alpha = 90.0_ti_p
      beta  = 90.0_ti_p
      gamma = 90.0_ti_p
      orthogonal = .true.
      call lattice
      boundary = 'NONE'
      edens = 0.7d0
      ddens = 0.7d0
      call drivermpi
   end if
!
!     set defaults for electrostatic and dispersion grid sizes
!
   nefft1 = 0
   nefft2 = 0
   nefft3 = 0
   ndfft1 = 0
   ndfft2 = 0
   ndfft3 = 0
!
!     get default grid size from periodic system dimensions
!
   delta = 1.0d-8
   iefft1 = int(xbox*edens-delta) + 1
   iefft2 = int(ybox*edens-delta) + 1
   iefft3 = int(zbox*edens-delta) + 1
   idfft1 = int(xbox*ddens-delta) + 1
   idfft2 = int(ybox*ddens-delta) + 1
   idfft3 = int(zbox*ddens-delta) + 1
   ngrid1 = 0
   ngrid2 = 0
!c
!c     by default, try adapting the 2d grid to the 3d real space domain decomposition
!c
!      if (mod(nprocloc,nydd).eq.0) then
!        ngrid1 = nydd
!        ngrid2 = int(nprocloc/nydd)
!      end if

!
!     search keywords for Ewald summation commands
!
   do i = 1, count_key_records()
      call fetch_key_record (i,record,key_status)
      if (failed(key_status)) then
         write (0,'(/,a)') trim(key_status%message)
         call fatal
      end if
      next = 1
      call upcase (record)
      call gettext (record,keyword,next)
      string = record(next:240)
      if      (keyword(1:12) .eq. 'EWALD-ALPHA ') then
         read (string,*,err=40)  aeewald
      else if (keyword(1:13) .eq. 'PEWALD-ALPHA ') then
         read (string,*,err=40,end=40)  apewald
      else if (keyword(1:13) .eq. 'DEWALD-ALPHA ') then
         read (string,*,err=40,end=40)  adewald
      else if (keyword(1:15) .eq. 'EWALD-BOUNDARY ') then
         boundary = 'VACUUM'
      else if (keyword(1:9) .eq. 'PME-GRID ') then
         fft1 = 0
         fft2 = 0
         fft3 = 0
         read (string,*,err=20,end=20)  fft1,fft2,fft3
20       continue
         iefft1 = nint(fft1)
         iefft2 = nint(fft2)
         iefft3 = nint(fft3)
         if (iefft2 .eq. 0)  iefft2 = iefft1
         if (iefft3 .eq. 0)  iefft3 = iefft1
      else if (keyword(1:10) .eq. 'DPME-GRID ') then
         fft1 = 0.0d0
         fft2 = 0.0d0
         fft3 = 0.0d0
         read (string,*,err=30,end=30)  fft1,fft2,fft3
30       continue
         idfft1 = nint(fft1)
         idfft2 = nint(fft2)
         idfft3 = nint(fft3)
         if (idfft2 .eq. 0)  idfft2 = idfft1
         if (idfft3 .eq. 0)  idfft3 = idfft1
      else if (keyword(1:10) .eq. 'PME-ORDER ') then
         read (string,*,err=40,end=40)  bseorder
      else if (keyword(1:11) .eq. 'DPME-ORDER ') then
         read (string,*,err=40,end=40)  bsdorder
      else if (keyword(1:11) .eq. 'PPME-ORDER ') then
         read (string,*,err=40,end=40)  bsporder
      else if (keyword(1:15) .eq. 'DECOMPFFT-GRID ') then
         read (string,*,err=40) ngrid1,ngrid2
      else if (keyword(1:16) .eq. 'DECOMPFFT-OPTIM ') then
!
!        keyword to let the 2decomp library optimize the 2d processor grid for parallel fft
!
         ngrid1 = 0
         ngrid2 = 0
      end if
40    continue
   end do
!
!     the cell dipole correction is not available: the multipole
!     gradient refuses it, and the charge and polarization terms
!     compute it without a reduction over the processes
!
   if (boundary .eq. 'VACUUM') then
      if (rank.eq.0) write (iout,130)
130   format (/,' KEWALD  --  EWALD-BOUNDARY (Vacuum Cell Dipole)',&
         &' is not Available')
      call fatal
   end if

   aewald = aeewald   !TODO Remove me
!
!     enforce use of max spline order in all PME-based computations
!
   bsorder = max(bseorder,bsporder,bsdorder)

   nlpts  = (bsorder-1) /2
   nrpts  = bsorder - nlpts - 1
   grdoff = (bsorder+1)/2 +1
!
!     grid size must be even, with prime factors of 2, 3 and 5
!
   nefft1 = maxfft
   nefft2 = maxfft
   nefft3 = maxfft
   do i = maxpower, 1, -1
      k = multi(i)
      if (k .le. maxfft) then
         if (k .ge. iefft1)  nefft1 = k
         if (k .ge. iefft2)  nefft2 = k
         if (k .ge. iefft3)  nefft3 = k
      end if
      if (nefft1 .lt. minfft)  nefft1 = minfft
      if (nefft2 .lt. minfft)  nefft2 = minfft
      if (nefft3 .lt. minfft)  nefft3 = minfft
   end do
!$acc update device(orthogonal,xbox,ybox, &
!$acc zbox,alpha,beta,gamma)
!$acc update device(nrpts,nlpts,grdoff)
!
!     determine dispersion grid size from allowed values
!
   if (use_dewald) then
      ndfft1 = maxfft
      ndfft2 = maxfft
      ndfft3 = maxfft
      do i = maxpower, 1, -1
         k = multi(i)
         if (k .le. maxfft) then
            if (k .ge. idfft1)  ndfft1 = k
            if (k .ge. idfft2)  ndfft2 = k
            if (k .ge. idfft3)  ndfft3 = k
         end if
      end do
      if (ndfft1 .lt. minfft)  ndfft1 = minfft
      if (ndfft2 .lt. minfft)  ndfft2 = minfft
      if (ndfft3 .lt. minfft)  ndfft3 = minfft
   end if
!
!     check the particle mesh Ewald grid dimensions
!
   nbig = max(nefft1,nefft2,nefft3,ndfft1,ndfft2,ndfft3)
   if (nbig .gt. maxfft) then
      write (iout,50)
50    format (/,' KEWALD  --  PME Grid Size Too Large;',&
         &' Increase MAXFFT')
      call fatal
   end if
   if (nefft1.lt.iefft1.or.&
      &nefft2.lt.iefft2.or.nefft3.lt.iefft3) then
      write (iout,60)
60    format (/,' KEWALD  --  Warning, Small Electrostatic',&
         &'PME Grid Size')
   end if
   if (use_dewald .and. (ndfft1.lt.idfft1.or.&
      &ndfft2.lt.idfft2.or.ndfft3.lt.idfft3)) then
      write (iout,70)
70    format (/,' KEWALD  --  Warning, Small Dispersion',&
         &'PME Grid Size')
   end if
!
!     set maximum sizes for PME grid and B-spline order
!
!
!     enforce use of max pme grid in all PME-based computations
!
   nfft1 = max(nefft1,ndfft1)
   nfft2 = max(nefft2,ndfft2)
   nfft3 = max(nefft3,ndfft3)

!
!     perform dynamic allocation of some pointer arrays
!
   call allocate_fft_bounds(merge(nrec,nproc,use_pmecore))
!
!     initialize the PME arrays that can be precomputed
!
   call moduli
!$acc update device(bsmod1,bsmod2,bsmod3)
   n1mpimax = 0
   n2mpimax = 0
   n3mpimax = 0
   if (use_pmecore) then
      if (rank.gt.ndir-1) then
         call fft_setup(nrec,rank_bis,istart1,iend1,isize1,&
            &jstart1,jend1,jsize1,kstart1,kend1,ksize1,&
            &istart2,iend2,isize2,jstart2,jend2,jsize2,&
            &kstart2,kend2,ksize2,nfft1,nfft2,nfft3,get_recip_comm(),ngrid1,&
            &ngrid2)
      end if
      do iproc = 0, nrec-1
         call MPI_BCAST(istart1(iproc+1),1,MPI_INT,iproc+ndir,&
            &get_domain_comm(),ierr)
         call MPI_BCAST(iend1(iproc+1),1,MPI_INT,iproc+ndir,&
            &get_domain_comm(),ierr)
         call MPI_BCAST(isize1(iproc+1),1,MPI_INT,iproc+ndir,&
            &get_domain_comm(),ierr)
         call MPI_BCAST(jstart1(iproc+1),1,MPI_INT,iproc+ndir,&
            &get_domain_comm(),ierr)
         call MPI_BCAST(jend1(iproc+1),1,MPI_INT,iproc+ndir,&
            &get_domain_comm(),ierr)
         call MPI_BCAST(jsize1(iproc+1),1,MPI_INT,iproc+ndir,&
            &get_domain_comm(),ierr)
         call MPI_BCAST(kstart1(iproc+1),1,MPI_INT,iproc+ndir,&
            &get_domain_comm(),ierr)
         call MPI_BCAST(kend1(iproc+1),1,MPI_INT,iproc+ndir,&
            &get_domain_comm(),ierr)
         call MPI_BCAST(ksize1(iproc+1),1,MPI_INT,iproc+ndir,&
            &get_domain_comm(),ierr)
!
         call MPI_BCAST(istart2(iproc+1),1,MPI_INT,iproc+ndir,&
            &get_domain_comm(),ierr)
         call MPI_BCAST(iend2(iproc+1),1,MPI_INT,iproc+ndir,&
            &get_domain_comm(),ierr)
         call MPI_BCAST(isize2(iproc+1),1,MPI_INT,iproc+ndir,&
            &get_domain_comm(),ierr)
         call MPI_BCAST(jstart2(iproc+1),1,MPI_INT,iproc+ndir,&
            &get_domain_comm(),ierr)
         call MPI_BCAST(jend2(iproc+1),1,MPI_INT,iproc+ndir,&
            &get_domain_comm(),ierr)
         call MPI_BCAST(jsize2(iproc+1),1,MPI_INT,iproc+ndir,&
            &get_domain_comm(),ierr)
         call MPI_BCAST(kstart2(iproc+1),1,MPI_INT,iproc+ndir,&
            &get_domain_comm(),ierr)
         call MPI_BCAST(kend2(iproc+1),1,MPI_INT,iproc+ndir,&
            &get_domain_comm(),ierr)
         call MPI_BCAST(ksize2(iproc+1),1,MPI_INT,iproc+ndir,&
            &get_domain_comm(),ierr)
      end do
!$acc update device(istart1,iend1,jstart1,jend1,kstart1,kend1, &
!$acc istart2,iend2,isize2,jstart2,jend2,jsize2,kstart2,kend2, &
!$acc ksize2)
!
!    get maximum size of the grid of the neighbors
!
      do iproc = 0, nrec-1
         if (isize1(iproc+1).ge.n1mpimax) then
            n1mpimax = isize1(iproc+1)
         end if
         if (jsize1(iproc+1).ge.n2mpimax) then
            n2mpimax = jsize1(iproc+1)
         end if
         if (ksize1(iproc+1).ge.n3mpimax) then
            n3mpimax = ksize1(iproc+1)
         end if
      end do
!
      if (rank.gt.ndir-1) then
         call prmem_request(qfac_2d,isize2(rank_bis+1),&
            &jsize2(rank_bis+1),ksize2(rank_bis+1),&
            &config=ior(mhostacc,2**(memrealloc)))
      end if
   else
      call fft_setup(nproc,rank,istart1,iend1,isize1,&
         &jstart1,jend1,jsize1,kstart1,kend1,ksize1,&
         &istart2,iend2,isize2,jstart2,jend2,jsize2,&
         &kstart2,kend2,ksize2,nfft1,nfft2,nfft3,get_domain_comm(),&
         &ngrid1,ngrid2)
!       do iproc = 0, nproc-1
!         call MPI_BCAST(istart1(iproc+1),1,MPI_INT,iproc,
!    $     COMM_TINKER,ierr)
!         call MPI_BCAST(iend1(iproc+1),1,MPI_INT,iproc,
!    $     COMM_TINKER,ierr)
!         call MPI_BCAST(isize1(iproc+1),1,MPI_INT,iproc,
!    $     COMM_TINKER,ierr)
!         call MPI_BCAST(jstart1(iproc+1),1,MPI_INT,iproc,
!    $     COMM_TINKER,ierr)
!         call MPI_BCAST(jend1(iproc+1),1,MPI_INT,iproc,
!    $     COMM_TINKER,ierr)
!         call MPI_BCAST(jsize1(iproc+1),1,MPI_INT,iproc,
!    $     COMM_TINKER,ierr)
!         call MPI_BCAST(kstart1(iproc+1),1,MPI_INT,iproc,
!    $     COMM_TINKER,ierr)
!         call MPI_BCAST(kend1(iproc+1),1,MPI_INT,iproc,
!    $     COMM_TINKER,ierr)
!         call MPI_BCAST(ksize1(iproc+1),1,MPI_INT,iproc,
!    $     COMM_TINKER,ierr)
!
!         call MPI_BCAST(istart2(iproc+1),1,MPI_INT,iproc,
!    $     COMM_TINKER,ierr)
!         call MPI_BCAST(iend2(iproc+1),1,MPI_INT,iproc,
!    $     COMM_TINKER,ierr)
!         call MPI_BCAST(isize2(iproc+1),1,MPI_INT,iproc,
!    $     COMM_TINKER,ierr)
!         call MPI_BCAST(jstart2(iproc+1),1,MPI_INT,iproc,
!    $     COMM_TINKER,ierr)
!         call MPI_BCAST(jend2(iproc+1),1,MPI_INT,iproc,
!    $     COMM_TINKER,ierr)
!         call MPI_BCAST(jsize2(iproc+1),1,MPI_INT,iproc,
!    $     COMM_TINKER,ierr)
!         call MPI_BCAST(kstart2(iproc+1),1,MPI_INT,iproc,
!    $     COMM_TINKER,ierr)
!         call MPI_BCAST(kend2(iproc+1),1,MPI_INT,iproc,
!    $     COMM_TINKER,ierr)
!         call MPI_BCAST(ksize2(iproc+1),1,MPI_INT,iproc,
!    $     COMM_TINKER,ierr)
!       end do

      call MPI_AllGather (MPI_IN_PLACE,1,MPI_DATATYPE_NULL,&
         &istart1,1,MPI_INT,get_domain_comm(),ierr)
      call MPI_AllGather (MPI_IN_PLACE,1,MPI_DATATYPE_NULL,&
         &iend1  ,1,MPI_INT,get_domain_comm(),ierr)
      call MPI_AllGather (MPI_IN_PLACE,1,MPI_DATATYPE_NULL,&
         &isize1 ,1,MPI_INT,get_domain_comm(),ierr)
      call MPI_AllGather (MPI_IN_PLACE,1,MPI_DATATYPE_NULL,&
         &jstart1,1,MPI_INT,get_domain_comm(),ierr)
      call MPI_AllGather (MPI_IN_PLACE,1,MPI_DATATYPE_NULL,&
         &jend1  ,1,MPI_INT,get_domain_comm(),ierr)
      call MPI_AllGather (MPI_IN_PLACE,1,MPI_DATATYPE_NULL,&
         &jsize1 ,1,MPI_INT,get_domain_comm(),ierr)
      call MPI_AllGather (MPI_IN_PLACE,1,MPI_DATATYPE_NULL,&
         &kstart1,1,MPI_INT,get_domain_comm(),ierr)
      call MPI_AllGather (MPI_IN_PLACE,1,MPI_DATATYPE_NULL,&
         &kend1  ,1,MPI_INT,get_domain_comm(),ierr)
      call MPI_AllGather (MPI_IN_PLACE,1,MPI_DATATYPE_NULL,&
         &ksize1 ,1,MPI_INT,get_domain_comm(),ierr)
      call MPI_AllGather (MPI_IN_PLACE,1,MPI_DATATYPE_NULL,&
         &istart2,1,MPI_INT,get_domain_comm(),ierr)
      call MPI_AllGather (MPI_IN_PLACE,1,MPI_DATATYPE_NULL,&
         &iend2  ,1,MPI_INT,get_domain_comm(),ierr)
      call MPI_AllGather (MPI_IN_PLACE,1,MPI_DATATYPE_NULL,&
         &isize2 ,1,MPI_INT,get_domain_comm(),ierr)
      call MPI_AllGather (MPI_IN_PLACE,1,MPI_DATATYPE_NULL,&
         &jstart2,1,MPI_INT,get_domain_comm(),ierr)
      call MPI_AllGather (MPI_IN_PLACE,1,MPI_DATATYPE_NULL,&
         &jend2  ,1,MPI_INT,get_domain_comm(),ierr)
      call MPI_AllGather (MPI_IN_PLACE,1,MPI_DATATYPE_NULL,&
         &jsize2 ,1,MPI_INT,get_domain_comm(),ierr)
      call MPI_AllGather (MPI_IN_PLACE,1,MPI_DATATYPE_NULL,&
         &kstart2,1,MPI_INT,get_domain_comm(),ierr)
      call MPI_AllGather (MPI_IN_PLACE,1,MPI_DATATYPE_NULL,&
         &kend2  ,1,MPI_INT,get_domain_comm(),ierr)
      call MPI_AllGather (MPI_IN_PLACE,1,MPI_DATATYPE_NULL,&
         &ksize2 ,1,MPI_INT,get_domain_comm(),ierr)

!$acc update device(istart1,iend1,jstart1,jend1,kstart1,kend1, &
!$acc istart2,iend2,isize2,jstart2,jend2,jsize2,kstart2,kend2, &
!$acc ksize2)
!
!    get maximum size of the grid of the neighbors
!
      do iproc = 0, nproc-1
         if (isize1(iproc+1).ge.n1mpimax) then
            n1mpimax = isize1(iproc+1)
         end if
         if (jsize1(iproc+1).ge.n2mpimax) then
            n2mpimax = jsize1(iproc+1)
         end if
         if (ksize1(iproc+1).ge.n3mpimax) then
            n3mpimax = ksize1(iproc+1)
         end if
      end do
!
      call prmem_request(qfac_2d,&
         &isize2(rank+1),jsize2(rank+1),ksize2(rank+1),&
         &config=ior(mhostacc,2**(memrealloc)))
   end if
   if (ngrid1.ne.0 .and. ngrid2.ne.0) then
      if ((use_pmecore).and.(rank.eq.ndir)) then
         write(iout,120) ngrid1,ngrid2
      else if (.not.(use_pmecore).and.(rank.eq.0)) then
         write(iout,120) ngrid1,ngrid2
      end if
   end if
!
   call reassignpme(.true.)

   !get the fractional to Cartesian transformation matrix
   call frac_to_cartgpu

   !find the matrix to convert Cartesian to fractional
   call cart_to_fracgpu
!
!     print a message listing some of the Ewald parameters
!
   if (verbose.and.(ranktot.eq.0)) then
      write (iout,80)
80    format (/,' Particle Mesh Ewald Parameters :',&
         &//,5x,'Type',16x,'Ewald Alpha',4x,'Grid',&
         &' Dimensions',4x,'Spline Order',/)
      write (iout,90)  aeewald,nfft1,nfft2,nfft3,bsorder
90    format (3x,'Electrostatics',9x,f8.4,5x,3i5,7x,i5)
      if (use_polar) then
         write (iout,100)  apewald,nfft1,nfft2,nfft3,bsorder
100      format (3x,'Polarization',11x,f8.4,5x,3i5,7x,i5)
      end if
      if (use_dewald) then
         write (iout,110)  adewald,nfft1,nfft2,nfft3,bsorder
110      format (3x,'Dispersion',13x,f8.4,5x,3i5,7x,i5)
      end if
   end if
end
!
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine ewaldcof  --  estimation of Ewald coefficient  ##
!     ##                                                            ##
!     ################################################################
!
!
!     "ewaldcof" finds an Ewald coefficient such that all terms
!     beyond the specified cutoff distance will have a value less
!     than a specified tolerance
!
!
subroutine ewaldcof (alpha,cutoff)
   use erf_mod
   use tinheader
   implicit none
   integer i,k
   real(t_p) alpha,cutoff,eps
   real(t_p) x,xlo,xhi,y
   real(t_p) ratio
!
!     set the tolerance value; use of 1.0d-8 results in large
!     Ewald coefficients that ensure continuity in the gradient
!
   eps = 1.0d-8
!
!     get approximate value from cutoff and tolerance
!
   ratio = eps + 1.0_ti_p
   x = 0.5_ti_p
   i = 0
   do while (ratio .ge. eps)
      i = i + 1
      x = 2.0_ti_p * x
      y = x * cutoff
      ratio = erfc(y) / cutoff
   end do
!
!     use a binary search to refine the coefficient
!
   k = i + 60
   xlo = 0.0_ti_p
   xhi = x
   do i = 1, k
      x = (xlo+xhi) / 2.0_ti_p
      y = x * cutoff
      ratio = erfc(y) / cutoff
      if (ratio .ge. eps) then
         xlo = x
      else
         xhi = x
      end if
   end do
   alpha = x
   return
end
!
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine extent  --  find maximum interatomic distance  ##
!     ##                                                            ##
!     ################################################################
!
!
!     "extent" finds the largest interatomic distance in a system
!
!
subroutine extent (rmax)
   use sizes
   use atoms
   implicit none
   integer i,k
   real(t_p) xi,yi,zi
   real(t_p) xk,yk,zk
   real(t_p) r2,rmax
!
!
!     search all atom pairs to find the largest distance
!
   rmax = 0.0
   do i = 1, n-1
      xi = x(i)
      yi = y(i)
      zi = z(i)
      do k = i+1, n
         xk = x(k)
         yk = y(k)
         zk = z(k)
         r2 = (xi-xk)**2 + (yi-yk)**2 + (zi-zk)**2
         rmax = max(r2,rmax)
      end do
   end do
   rmax = sqrt(rmax)
   return
end
!
!
!     ###########################################################
!     ##                                                       ##
!     ##  subroutine moduli  --  store the inverse DFT moduli  ##
!     ##                                                       ##
!     ###########################################################
!
!
!     "moduli" sets the moduli of the inverse discrete Fourier
!     transform of the B-splines
!
!
subroutine moduli
   use pme
   implicit none
   integer i
   real(t_p) x
   real(t_p) array(maxorder)
   real(t_p) bsarray(maxfft)
!
!
!     compute and load the moduli values
!
   x = 0.0
   call bspline (x,bsorder,array)
   do i = 1, maxfft
      bsarray(i) = 0.0
   end do
   do i = 2, bsorder+1
      bsarray(i) = array(i-1)
   end do
   call dftmod (bsmod1,bsarray,nfft1,bsorder)
   call dftmod (bsmod2,bsarray,nfft2,bsorder)
   call dftmod (bsmod3,bsarray,nfft3,bsorder)
   return
end
!
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine bspline  --  determine B-spline coefficients  ##
!     ##                                                           ##
!     ###############################################################
!
!
!     "bspline" calculates the coefficients for an n-th order
!     B-spline approximation
!
!
subroutine bspline (x,n,c)
   use tinheader
   implicit none
   integer i,k,n
   real(t_p) x,denom
   real(t_p) c(*)
!
!
!     initialize the B-spline as the linear case
!
   c(1) = 1.0_ti_p - x
   c(2) = x
!
!     compute standard B-spline recursion to n-th order
!
   do k = 3, n
      denom = 1.0_ti_p / real(k-1,t_p)
      c(k) = x * c(k-1) * denom
      do i = 1, k-2
         c(k-i) = ((x+real(i,t_p))*c(k-i-1)&
            &+ (real(k-i,t_p)-x)*c(k-i)) * denom
      end do
      c(1) = (1.0_ti_p-x) * c(1) * denom
   end do
   return
end
!
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine dftmod  --  discrete Fourier transform modulus  ##
!     ##                                                             ##
!     #################################################################
!
!
!     "dftmod" computes the modulus of the discrete Fourier transform
!     of "bsarray" and stores it in "bsmod"
!
!
subroutine dftmod (bsmod,bsarray,nfft,order)
   use math
   use tinheader
   implicit none
   integer i,j,k
   integer nfft,jcut
   integer order,order2
   real(t_p) eps,zeta
   real(t_p) arg,factor
   real(t_p) sum1,sum2
   real(t_p) bsmod(*)
   real(t_p) bsarray(*)
!
!
!     get the modulus of the discrete Fourier transform
!
   factor = 2.0_ti_p * pi / real(nfft,t_p)
   do i = 1, nfft
      sum1 = 0.0_ti_p
      sum2 = 0.0_ti_p
      do j = 1, nfft
         arg = factor * real((i-1)*(j-1),t_p)
         sum1 = sum1 + bsarray(j)*cos(arg)
         sum2 = sum2 + bsarray(j)*sin(arg)
      end do
      bsmod(i) = sum1**2 + sum2**2
   end do
!
!     fix for exponential Euler spline interpolation failure
!
   eps = 1.0d-7
   if (bsmod(1) .lt. eps)  bsmod(1) = 0.5_ti_p * bsmod(2)
   do i = 2, nfft-1
      if (bsmod(i) .lt. eps)&
         &bsmod(i) = 0.5_ti_p * (bsmod(i-1)+bsmod(i+1))
   end do
   if (bsmod(nfft) .lt. eps)  bsmod(nfft) = 0.5_ti_p * bsmod(nfft-1)
!
!     compute and apply the optimal zeta coefficient
!
   jcut = 50
   order2 = 2 * order
   do i = 1, nfft
      k = i - 1
      if (i .gt. nfft/2)  k = k - nfft
      if (k .eq. 0) then
         zeta = 1.0_ti_p
      else
         sum1 = 1.0_ti_p
         sum2 = 1.0_ti_p
         factor = pi * real(k,t_p) / real(nfft,t_p)
         do j = 1, jcut
            arg = factor / (factor+pi*real(j,t_p))
            sum1 = sum1 + arg**order
            sum2 = sum2 + arg**order2
         end do
         do j = 1, jcut
            arg = factor / (factor-pi*real(j,t_p))
            sum1 = sum1 + arg**order
            sum2 = sum2 + arg**order2
         end do
         zeta = sum2 / sum1
      end if
      bsmod(i) = bsmod(i) * zeta**2
   end do
   return
end

!
!     subroutine allocate_fft_bounds: (re)allocate the per-process
!     bounds of the 1d and 2d fft decompositions
!
!     kept out of kewald: compiling these deallocations of declared
!     arrays inside kewald crashes nvfortran 24.7 (fort1, signal 11 in
!     mirror_deallocate) whenever an imported module grows
!
subroutine allocate_fft_bounds(count)
   use fft
   implicit none
   integer, intent(in) :: count

   if (allocated(istart1)) deallocate (istart1)
   if (allocated(iend1)) deallocate (iend1)
   if (allocated(isize1)) deallocate (isize1)
   if (allocated(jstart1)) deallocate (jstart1)
   if (allocated(jend1)) deallocate (jend1)
   if (allocated(jsize1)) deallocate (jsize1)
   if (allocated(kstart1)) deallocate (kstart1)
   if (allocated(kend1)) deallocate (kend1)
   if (allocated(ksize1)) deallocate (ksize1)
   if (allocated(istart2)) deallocate (istart2)
   if (allocated(iend2)) deallocate (iend2)
   if (allocated(isize2)) deallocate (isize2)
   if (allocated(jstart2)) deallocate (jstart2)
   if (allocated(jend2)) deallocate (jend2)
   if (allocated(jsize2)) deallocate (jsize2)
   if (allocated(kstart2)) deallocate (kstart2)
   if (allocated(kend2)) deallocate (kend2)
   if (allocated(ksize2)) deallocate (ksize2)

   allocate (istart1(count))
   allocate (iend1(count))
   allocate (isize1(count))
   allocate (jstart1(count))
   allocate (jend1(count))
   allocate (jsize1(count))
   allocate (kstart1(count))
   allocate (kend1(count))
   allocate (ksize1(count))

   allocate (istart2(count))
   allocate (iend2(count))
   allocate (isize2(count))
   allocate (jstart2(count))
   allocate (jend2(count))
   allocate (jsize2(count))
   allocate (kstart2(count))
   allocate (kend2(count))
   allocate (ksize2(count))
end subroutine allocate_fft_bounds
