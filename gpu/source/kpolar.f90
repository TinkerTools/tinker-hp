!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine kpolar  --  assign polarizability parameters  ##
!     ##                                                           ##
!     ###############################################################
!
!
!     "kpolar" assigns atomic dipole polarizabilities to the atoms
!     within the structure and processes any new or changed values
!
!
#include "tinker_macro.h"
subroutine kpolar(init,istep)
   use atmlst
   use atoms
   use cutoff
   use chgpen
   use divcon   ,only: clsttype,precomp
   use domdec
   use parallel, only: get_host_comm
   use inform
   use iounit
   use,intrinsic::iso_c_binding
   use config, only: count_key, fetch_key
   use sizes, only: maxtyp, maxvalue
   use kpolr
   use mpole
   use mdstuf    ,only: integrate
   use neigh
   use nvshmem
   use polar
   use polpot
   use potent
   use mpi
   use status, only: failed, status_t
   use uprior
   use utils     ,only: set_to_zero1
   use mdevice   ,only: main_work
   use tinheader ,only: ti_p,re_p
   use tinMemory
   use beads     ,only: centroid_longrange
   implicit none
   integer istep,modnl,ierr
   integer i,j,k,ii,it,maxdr
   integer iproc,iglob,polecount,iipole
   integer ipr,npole_cap,ibufbeg
   integer,save:: nlocnl_save=0
   integer npg,next,occurrence_index
   integer pg(maxvalue)
   real(t_p),parameter:: zero=0.0_ti_p
   real(t_p) pol,thl,thd
   real(t_p) sixth
   real(t_p) d
   real(8) m1,m2,m3
   logical header
   character*240 record
   character*240 string
   character*240 text
   logical init
   type(status_t) :: key_status

!
   if (init) then
!
!     allocate global arrays
!
      if (deb_Path) print*,'kpolar'
      call alloc_shared_polar
!
      if (.not.(use_polar)) return
      if (hostrank.ne.0) goto 90
!
!       process keywords containing polarizability parameters
!
      header = .true.
      do occurrence_index = 1, count_key('POLARIZE')
         call fetch_key ('POLARIZE',record,key_status,occurrence=occurrence_index)
         if (failed(key_status)) then
            if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
            abort = .true.
            cycle
         end if
         next = 1
         k = 0
         pol = zero
         thl = -1.0_ti_p
         thd = -1.0_ti_p
         do j = 1, maxvalue
            pg(j) = 0
         end do
!
!     a negative thl or thd marks a value absent from the record; the
!     record is split on blanks, so commas are turned into blanks first
!
         do j = 1, len_trim(record)
            if (record(j:j) .eq. ',')  record(j:j) = ' '
         end do
         call getnumb (record,k,next)
         call gettext (record,text,next)
         read (text,*,err=10,end=10)  pol
         call gettext (record,text,next)
         j = 1
         call getnumb (text,pg(1),j)
         if (pg(1) .eq. 0) then
            read (text,*,err=10,end=10)  thl
            call gettext (record,text,next)
            j = 1
            call getnumb (text,pg(1),j)
            string = record(next:240)
            if (pg(1) .eq. 0) then
               read (text,*,err=10,end=10)  thd
               read (string,*,err=10,end=10)  (pg(j),j=1,maxvalue)
            else
               read (string,*,err=10,end=10)  (pg(j),j=2,maxvalue)
            end if
         else
            string = record(next:240)
            read (string,*,err=10,end=10)  (pg(j),j=2,maxvalue)
         end if
10       continue
         if (k .gt. 0) then
            if (header .and. .not.silent .and. rank.eq.0) then
               header = .false.
               write (iout,20)
20             format (/,' Additional Atomic Dipole',&
                  &' Polarizability Parameters :')
               if (thd .ge. zero) then
                  write (iout,'(/,5x,a,11x,a,7x,a,6x,a,5x,a,/)')  &
                     &'Atom Type','Alpha','Thole','TholeD',&
                     &'Group Atom Types'
               else if (thl .ge. zero) then
                  write (iout,'(/,5x,a,11x,a,7x,a,5x,a,/)')  &
                     &'Atom Type','Alpha','Thole','Group Atom Types'
               else
                  write (iout,'(/,5x,a,11x,a,5x,a,/)')  &
                     &'Atom Type','Alpha','Group Atom Types'
               end if
            end if
            if (k .le. maxtyp) then
               polr(k) = pol
               athl(k) = max(zero,thl)
               dthl(k) = max(zero,thd)
               npg = maxvalue
               do j = 1, maxvalue
                  pgrp(j,k) = pg(j)
                  if (pg(j) .eq. 0) then
                     npg = j - 1
                     goto 30
                  end if
               end do
30             continue
               if (.not.silent .and. rank.eq.0) then
                  if (thd .ge. zero) then
                     write (iout,'(4x,i6,10x,f10.3,2x,f10.3,2x,f10.3,7x,20i5)')&
                        &  k,pol,thl,thd,(pg(j),j=1,npg)
                  else if (thl .ge. zero) then
                     write (iout,40)  k,pol,thl,(pg(j),j=1,npg)
40                   format (4x,i6,10x,f10.3,2x,f10.3,7x,20i5)
                  else
                     write (iout,'(4x,i6,10x,f10.3,7x,20i5)')&
                        &  k,pol,(pg(j),j=1,npg)
                  end if
               end if
            else
               if (rank.eq.0) write (iout,50)
50             format (/,' KPOLAR  --  Too many Dipole',&
                  &' Polarizability Parameters')
               abort = .true.
            end if
         end if
      end do
      do occurrence_index = 1, count_key('INTEGRATOR')
         call fetch_key ('INTEGRATOR',record,key_status,occurrence=occurrence_index)
         if (failed(key_status)) then
            if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
            abort = .true.
            cycle
         end if
         next = 1
         call getword (record,integrate,next)
         call upcase (integrate)
      end do
!
!       process keywords containing atom specific polarizabilities
!
      header = .true.
      do occurrence_index = 1, count_key('POLARIZE')
         call fetch_key ('POLARIZE',record,key_status,occurrence=occurrence_index)
         if (failed(key_status)) then
            if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
            abort = .true.
            cycle
         end if
         next = 1
         k = 0
         pol = zero
         thl = zero
         call getnumb (record,k,next)
         if (k.lt.0 .and. k.ge.-n) then
            k = -k
            string = record(next:240)
            read (string,*,err=60,end=60)  pol,thl
60          continue
            if (header) then
               header = .false.
               if (rank.eq.0) write (iout,70)
70             format (/,' Additional Dipole Polarizabilities',&
                  &' for Specific Atoms :',&
                  &//,6x,'Atom',15x,'Alpha',8x,'Damp',/)
            end if
            if (.not. silent) then
               if (rank.eq.0) write (iout,80)  k,pol,thl
80             format (4x,i6,10x,f10.3,2x,f10.3)
            end if
            polarity(k) = pol
            thole(k) = thl
         end if
      end do
!
!       find and store the atomic dipole polarizability parameters
!
      sixth = 1.0d0 / 6.0d0
      do i = 1, n
         polarity(i) = 0.0_ti_p
         thole(i)    = 0.0_ti_p
         tholed(i)  = 0.0_ti_p
         pdamp(i)    = 0.0_ti_p
         it = type(i)
         if (it .ne. 0) then
            polarity(i) = polr(it)
            thole(i) = athl(it)
            tholed(i) = dthl(it)
            if (thole(i) .eq. 0.0_ti_p) then
               pdamp(i) = 0.0_ti_p
            else
               pdamp(i) = polarity(i)**sixth
            end if
         end if
      end do
!
!         assign polarization group connectivity of each atom
!
90    call polargrp
      if (hostrank.ne.0) goto 100
!
!       remove zero and undefined polarizable sites from the list
!
      if ((use_polar .or. use_repuls)) then
         npole  = 0
         npolar = 0
         ncp    = 0
         ipole  = 0
         do i = 1, n
            if (polsiz(i).ne.0 .or. polarity(i).ne.0.0_ti_p) then
               nbpole(i) = npole
               npole     = npole + 1
               ipole(npole) = i
               pollist(i)   = npole
               zaxis (npole)= zaxis(i)
               xaxis (npole)= xaxis(i)
               yaxis (npole)= yaxis(i)
               polaxe(npole)= polaxe(i)
               do k = 1, maxpole
                  pole(k,npole) = pole(k,i)
               end do
               if (use_lambdadyn) pole_orig(:,npole) = pole_orig(:,i)
               mono0(npole) = pole(1,i)
               if (polarity(i) .ne. 0.0_ti_p)  npolar = npolar + 1
               if (tholed(i) .ne. 0.0_ti_p)  use_tholed = .true.
               polarity(npole) = polarity(i)
               thole   (npole) = thole(i)
               tholed (npole) = tholed(i)
               pdamp   (npole) = pdamp(i)
               if (palpha(i) .ne. 0.0_ti_p)  ncp = ncp + 1
               pcore (npole) = pcore(i)
               pval  (npole) = pval(i)
               pval0 (npole) = pval(i)
               palpha(npole) = palpha(i)
            end if
         end do
         call FromPolaxe2Ipolaxe ! Brodcast 'nZ_onlyglob' after this call
      end if
!
!       Display if some poles does not have polarity
!
      npolar_ne_npole = (npolar.ne.npole)
      if (npolar.ne.npole) write(*,99) npole, npolar
99    format("There are some poles without polarity :",/,&
         &3x,I12, "poles for ", I12, "polar atoms.")

100   call MPI_BARRIER(get_host_comm(),ierr)
      call MPI_BCAST(npole, 1,MPI_INT,0,get_host_comm(),ierr)
      call MPI_BCAST(npolar,1,MPI_INT,0,get_host_comm(),ierr)
      call MPI_BCAST(ncp,   1,MPI_INT,0,get_host_comm(),ierr)
      call MPI_BCAST(integrate,  11,   MPI_CHAR,0,get_host_comm(),ierr)
      call MPI_BCAST(nZ_Onlyglob, 1,    MPI_INT,0,get_host_comm(),ierr)
      call MPI_BCAST(use_tholed, 1,MPI_LOGICAL,0,get_host_comm(),ierr)
!
!       test multipoles at chiral sites and invert if necessary
!
      if (use_polar.and..not.use_chgtrn) call chkpole(.true.)
!
!       copy original polarizability values that won't change during mutation
!
      if (use_lambdadyn) then
         polarity_orig(:) = polarity(:)
      end if
!
!       turn off polarizable multipole potential if it is not used
!
      if (npole .eq. 0)  then
         use_mpole = .false.
         use_mlist = .false.
      endif
      if (npolar .eq. 0) then
         use_polar = .false.
      end if
      if (ncp .ne. 0)  use_chgpen = .true.
      if (ncp .ne. 0)  use_thole  = .false.
      if (use_tholed) use_thole  = .true.
!
!       the TCG solver is not part of this build: refuse it instead of
!       running without polarization forces
!
      if (use_polar.and.(polalg.eq.tcg_SId.or.polalgshort.eq.tcg_SId)) then
         if (rank.eq.0) write (iout,110)
110      format (/,' KPOLAR  --  The TCG Polarization Solver',&
            &' (POLAR-ALG 3) is not Available')
         call fatal
      end if
!
!       the Jacobi/DIIS solver stops at its first DIIS step on the
!       device
!
      if (use_polar.and.(polalg.eq.jacobi_SId.or.&
         &polalgshort.eq.jacobi_SId)) then
         if (rank.eq.0) write (iout,120)
120      format (/,' KPOLAR  --  The Jacobi/DIIS Polarization Solver',&
            &' (POLAR-ALG 2) is not Available')
         call fatal
      end if
!
!       the divide and conquer solver is not recommended, and does not
!       run with dedicated reciprocal processes (PME-PROCS) nor with the
!       RESPA1 integrators
!
      if (use_polar.and.(polalg.eq.dc_diis_SId.or.&
         &polalgshort.eq.dc_diis_SId)) then
         if (use_pmecore.or.index(integrate,'RESPA1').gt.0) then
            if (rank.eq.0) write (iout,130)
130         format (/,' KPOLAR  --  The Divide and Conquer Solver',&
               &' (POLAR-ALG 5) is not Available with PME-PROCS',&
               &' or a RESPA1 Integrator')
            call fatal
         end if
#ifdef _OPENACC
!
!       nor with k-means blocks (CLUSTER-ALG 1) or precomputed tensors
!       (PRECOMPUTE 1) on the device, where it would skip the polarization
!
         if (clsttype.eq.1.or.precomp.eq.1) then
            if (rank.eq.0) write (iout,135)
135         format (/,' KPOLAR  --  The Divide and Conquer Solver',&
               &' (POLAR-ALG 5) is not Available with CLUSTER-ALG 1',&
               &' or PRECOMPUTE 1')
            call fatal
         end if
#endif
      end if
!
!       only mutual polarization is implemented (POLARIZATION DIRECT, as in
!       iwater.prm, would otherwise silently run as mutual)
!
      if (use_polar) then
         call upcase (poltyp)
         if (poltyp.ne.'MUTUAL') then
            if (rank.eq.0) write (iout,140) trim(poltyp)
140         format (/,' KPOLAR  --  ',a,' Polarization is not',&
               &' Implemented, only MUTUAL')
            call fatal
         end if
      end if
!
!       initialization for TCG and omega fit
!
      if ((polalg.eq.3).and.tcgpeek) then
         !TODO 1.2  Ask louis about this value for single prec
         poleps = 0.00000001
      end if
!$acc enter data copyin(nZ_onlyloc)

      if (use_polar) then
         use_mlist = .true.
         call upload_device_polar(1)
      else
         return
      end if
!
!  allocate predictor arrays
!
      if (use_polar.and.use_pred) then
         if (maxualt.eq.-1) then
            if (polpred.eq.'SVLS') then
               maxualt= merge(2, 5, index(integrate,'RESPA1').gt.0)
            else
               maxualt= merge(2, 6, index(integrate,'RESPA1').gt.0)
            end if
         end if

         if (deb_Path) then
            call mem_get(m1,m2)
         end if
         lalt   = maxualt+1
         lshalt = maxualt+1
#ifdef USE_NVSHMEM_CUDA
         call shmem_request(buffer3d,winalt,[maxualt,3,n],&
            &c_udalt,d_udalt,config=mnvshonly)
         call shmem_request(buffer3d,winalt,[maxualt,3,n],&
            &c_upalt,d_upalt,config=mnvshonly)
         call shmem_request(buffer3d,winalt,[3,2,n],&
            &c_altbuf,d_altbuf,config=mnvshonly)
         d_udalt  => d_udalt
         d_upalt  => d_upalt
         d_altbuf => d_altbuf
#else
         call prmem_request(udpalt,6*n*maxualt)
#endif
         if ((integrate.eq.'RESPA1').or.(integrate.eq.'BAOABRESPA1')&
            &.OR. centroid_longrange&
            &.and.(.not.use_pmecore.or.use_pmecore.and.rank.lt.ndir))&
            &then
#ifdef USE_NVSHMEM_CUDA
            call shmem_request(buffer3d,winalt,[maxualt,3,n],&
               &c_udshortalt,d_udshortalt,config=mnvshonly)
            call shmem_request(buffer3d,winalt,[maxualt,3,n],&
               &c_upshortalt,d_upshortalt,config=mnvshonly)
            d_udshortalt => d_udshortalt
            d_upshortalt => d_upshortalt
#else
            call prmem_request(udpalt1,6*n*maxualt)
#endif
         end if
         if (deb_Path) then
            call mem_get(m1,m3)
14          format(" Polar Predictor workSpace size",F9.3," Mio per process")
            print 14, m3-m2
         end if
!
!          set the Gear predictor binomial coefficients
!
         gear(1) = 6.0_ti_p
         gear(2) = -15.0_ti_p
         gear(3) = 20.0_ti_p
         gear(4) = -15.0_ti_p
         gear(5) = 6.0_ti_p
         gear(6) = -1.0_ti_p
         gear(7) = 0.0_ti_p
!
!          set always stable predictor-corrector (ASPC) coefficients
!
         aspc(1) =  22.0_ti_p / 7.0_ti_p
         aspc(2) = -55.0_ti_p / 14.0_ti_p
         aspc(3) =  55.0_ti_p / 21.0_ti_p
         aspc(4) = -22.0_ti_p / 21.0_ti_p
         aspc(5) =   5.0_ti_p / 21.0_ti_p
         aspc(6) = - 1.0_ti_p / 42.0_ti_p
         aspc(7) =   0.0_ti_p
!$acc update device(gear,aspc)
!
!          initialize prior values of induced dipole moments
!
#ifdef USE_NVSHMEM_CUDA
!$acc parallel loop collapse(3) deviceptr(d_upalt,d_udalt)
         do i = 1, n_pe
            do j = 1, 3
               do k = 1, maxualt
                  d_udalt(mype)%pel(k,j,i) = 0.0_ti_p
                  d_upalt(mype)%pel(k,j,i) = 0.0_ti_p
               end do
            end do
         end do
#else
         call set_to_zero1(udpalt,6*n*maxualt,main_work%queue)
#endif

         if ((integrate.eq.'RESPA1').or.(integrate.eq.'BAOABRESPA1')&
         .or.centroid_longrange&
         .and.(.not.use_pmecore.or.use_pmecore.and.rank.lt.ndir)) then
#ifdef USE_NVSHMEM_CUDA
!$acc parallel loop collapse(3) deviceptr(d_upshortalt)
            do i = 1, n_pe
               do j = 1, 3
                  do k = 1, maxualt
                     d_udshortalt(mype)%pel(k,j,i) = 0.0_ti_p
                     d_upshortalt(mype)%pel(k,j,i) = 0.0_ti_p
                  end do
               end do
            end do
#else
            call set_to_zero1(udpalt1,6*n*maxualt,main_work%queue)
#endif
         end if
      end if
!
   end if
end subroutine

subroutine kpolar_reset(istep)
   use atmlst
   use atoms
   use domdec
   use inform
   use iounit
   use kpolr
   use mpole
   use neigh
   use polar
   use potent
   use mpi
   use parallel,only:comm_opt
   use tinMemory,only:prmem_request
#ifdef _OPENACC
   use thrust
#endif
   use mdevice,only:main_work
   implicit none
   integer,intent(in)::istep
   integer i,j,iipole,iglob,iproc
   integer polecount,npole_cap,modnl
   integer ipr,ibufbeg
   integer npolerecloc2
   real(t_p) d,distcut2
!$acc routine(distprocpart1)


   call prmem_request(poleglob   ,   nbloc,async=.true.)
   call prmem_request(polerecglob,nlocrec2,async=.true.)

!$acc data present(glob,pollist,poleglob,poleloc,nbpole,bufbegpole, &
!$acc  domlenpole,domlenpolerec,polerecglob,poleloc,polerecloc) &
!$acc      present(npoleloc,npolebloc,npolerecloc,npolerecloc_old) &
!$acc      async(main_work%queue)

   !TODO clean this routine
!$acc serial async(main_work%queue)
   npoleloc = 0
!$acc end serial
!$acc parallel loop async(main_work%queue)
   do i = 1, nloc
      iglob = glob(i)
      iipole = pollist(iglob)
!
!   skip atom if it is not in the multipole list
!
      if (iipole.eq.0) cycle
      polecount = nbpole(iglob)
      if (polsiz(iglob) .ne. 0 .or. polarity(iipole).ne.0) then
!$acc atomic capture
         npoleloc = npoleloc + 1
         npole_cap = npoleloc
!$acc end atomic
         poleglob(npole_cap) = polecount + 1
         poleloc(polecount+1) = npole_cap
      end if
   end do
!$acc serial async(main_work%queue)
   bufbegpole(rank+1) = 1
   domlenpole(rank+1) = npoleloc
   npolebloc = npoleloc
!$acc end serial
#ifndef _OPENACC
   do iproc = 1, nbig_recep
      ipr = pbig_recep(iproc)+1
      ibufbeg = bufbeg(ipr)
      if (domlen(ipr).ne.0) then
         bufbegpole(ipr) = npolebloc + 1
      else
         bufbegpole(ipr) = 1
      end if
      do i = 1, domlen(ipr)
         iglob  = glob(ibufbeg+i-1)
         iipole = pollist(iglob)
         !skip atom if it is not in the multipole list
         if (iipole.eq.0) cycle
         polecount = nbpole(iglob)
         if (polsiz(iglob) .ne. 0 .or. polarity(iipole).ne.0) then
            npolebloc = npolebloc + 1
            npole_cap = npolebloc
            poleglob(npole_cap) = polecount + 1
            poleloc(polecount+1) = npole_cap
         end if
      end do
      if (domlen(ipr).ne.0) then
         domlenpole(ipr) = npolebloc-bufbegpole(ipr)+1
      else
         domlenpole(ipr) = 0
      end if
   end do
#else
   comm_opt%pole_ordered = .false.
#endif
!
!$acc serial async(main_work%queue)
   npolerecloc_old = npolerecloc
   npolerecloc  = 0
!$acc end serial
!$acc parallel loop async(main_work%queue)
   do i = 1, nlocrec
      iglob  = globrec(i)
      iipole = pollist(iglob)

      !skip atom if it is not in the multipole list
      if (iipole.eq.0) cycle
      polecount = nbpole(iglob)
      if (polsiz(iglob) .ne. 0 .or. polarity(iipole).ne.0) then
!$acc atomic capture
         npolerecloc = npolerecloc + 1
         npole_cap   = npolerecloc
!$acc end atomic
         polerecglob(npole_cap) = polecount + 1
         polerecloc(polecount+1) = npole_cap
      end if
   end do
!$acc serial async(main_work%queue)
   domlenpolerec(rank+1) = npolerecloc
!$acc end serial

!$acc parallel loop async(main_work%queue)
   do i = nlocrec+1, nlocrec2
      iglob = globrec(i)
      iipole = pollist(iglob)

      !skip atom if it is not in the multipole list
      if (iipole.eq.0) cycle
      polecount = nbpole(iglob)
      if (polsiz(iglob) .ne. 0 .or. polarity(iipole).ne.0.0d0) then
!$acc atomic capture
         npolerecloc = npolerecloc + 1
         npole_cap   = npolerecloc
!$acc end atomic
         polerecglob(npole_cap) = polecount + 1
         polerecloc(polecount+1) = npole_cap
      end if
   end do

!$acc serial async(main_work%queue)
   !npolerecloc2= npolerecloc
   npolerecloc = domlenpolerec(rank+1)
!$acc end serial

!$acc update host(domlenpole,domlenpolerec,bufbegpole &
!$acc    ,npoleloc,npolebloc,npolerecloc &
!$acc    ,polerecglob) async(main_work%queue)
!$acc end data
!
!     npolelocloop = merge( npoleloc,
!    &                    (int(npoleloc/16)+1)*16,
!    &                    (mod(npoleloc,16).eq.0))


   modnl = mod(istep,ineigup)
   if (modnl.ne.0.or.istep.lt.0) return
!
   call prmem_request(poleglobnl,nlocnl,async=.true.)

!$acc serial async(main_work%queue) present(npolelocnl)
   npolelocnl = 0
!$acc end serial

!$acc parallel loop async(main_work%queue) &
!$acc         present(npolelocnl,nbpole,ineignl,pollist, &
!$acc  polsiz,poleglobnl,polelocnl)
   do i = 1, nlocnl
      iglob  = ineignl(i)
      iipole = pollist(iglob)
!
!   skip atom if it is not in the multipole list
!
      if (iipole.eq.0) cycle
      polecount = nbpole(iglob)
      if (polsiz(iglob) .ne. 0 .or. polarity(iipole).ne.0) then
!$acc atomic capture
         npolelocnl = npolelocnl + 1
         npole_cap  = npolelocnl
!$acc end atomic
         poleglobnl(npole_cap) = polecount + 1
         polelocnl(polecount+1) = npole_cap
      end if
   end do
!$acc update host(npolelocnl) async(main_work%queue)

end

subroutine kpolar_reset1(istep)
   use atmlst
   use atoms
   use domdec
   use inform
   use iounit
   use kpolr
   use mpole
   use neigh
   use polar
   use potent
   use mpi
   use parallel,only:comm_opt
   use tinMemory,only:prmem_request
   implicit none
   integer,intent(in)::istep
   integer i,j,iipole,iglob,iproc
   integer polecount,npole_cap,modnl
   integer ipr,ibufbeg
   real(t_p) d

   comm_opt%pole_ordered = .true.
   npoleloc = 0

   call prmem_request(poleglob   ,   nbloc,async=.true.)
   call prmem_request(polerecglob,nlocrec2,async=.true.)

   do i = 1, nloc
      iglob = glob(i)
      iipole = pollist(iglob)
!
!   skip atom if it is not in the multipole list
!
      if (iipole.eq.0) cycle
      polecount = nbpole(iglob)
      if (polsiz(iglob) .ne. 0 .or. polarity(iipole).ne.0) then
         npoleloc = npoleloc + 1
         poleglob(npoleloc) = polecount + 1
         poleloc(polecount+1) = npoleloc
      end if
   end do
   bufbegpole(rank+1) = 1
   domlenpole(rank+1) = npoleloc
   npolebloc = npoleloc

   do iproc = 1, nbig_recep
      ipr = pbig_recep(iproc)+1
      ibufbeg = bufbeg(ipr)
      if (domlen(ipr).ne.0) then
         bufbegpole(ipr) = npolebloc + 1
      else
         bufbegpole(ipr) = 1
      end if
      do i = 1, domlen(ipr)
         iglob  = glob(ibufbeg+i-1)
         iipole = pollist(iglob)
!
!   skip atom if it is not in the multipole list
!
         if (iipole.eq.0) cycle
         polecount = nbpole(iglob)
         if (polsiz(iglob) .ne. 0 .or. polarity(iipole).ne.0) then
            npolebloc = npolebloc + 1
            poleglob(npolebloc) = polecount + 1
            poleloc(polecount+1) = npolebloc
         end if
      end do
      if (domlen(ipr).ne.0) then
         domlenpole(ipr) = npolebloc-bufbegpole(ipr)+1
      else
         domlenpole(ipr) = 0
      end if
   end do
!$acc update device(poleglob,poleloc) async
!
   npolerecloc_old = npolerecloc
   npolerecloc  = 0
   do i = 1, nlocrec
      iglob  = globrec(i)
      iipole = pollist(iglob)
!
!   skip atom if it is not in the multipole list
!
      if (iipole.eq.0) cycle
      polecount = nbpole(iglob)
      if (polsiz(iglob) .ne. 0 .or. polarity(iipole).ne.0) then
         npolerecloc = npolerecloc + 1
         polerecglob(npolerecloc) = polecount + 1
         polerecloc(polecount+1) = npolerecloc
      end if
   end do
   domlenpolerec(rank+1) = npolerecloc

   do i = nlocrec+1, nlocrec2
      iglob = globrec(i)
      iipole = pollist(iglob)
!
!   skip atom if it is not in the multipole list
!
      if (iipole.eq.0) cycle
      polecount = nbpole(iglob)
      if (polsiz(iglob) .ne. 0 .or. polarity(iipole).ne.0.0d0) then
         npolerecloc = npolerecloc + 1
         polerecglob(npolerecloc) = polecount + 1
         polerecloc(polecount+1) = npolerecloc
      end if
   end do
   npolerecloc = domlenpolerec(rank+1)
!
!$acc update device(polerecglob,polerecloc) async
!
!
   npolelocloop = merge( npoleloc,&
      &(int(npoleloc/16)+1)*16,&
      &(mod(npoleloc,16).eq.0))
!
!     comput nZ_Onlyloc if necessary
!
   if (nZ_Onlyglob.ne.0) call compute_nZ_Onlyaxe
!
   modnl = mod(istep,ineigup)
   if (modnl.ne.0.and.istep.ge.0) return
!
   call prmem_request(poleglobnl,nlocnl,async=.true.)
!
   npolelocnl = 0
   do i = 1, nlocnl
      iglob  = ineignl(i)
      iipole = pollist(iglob)
!
!   skip atom if it is not in the multipole list
!
      if (iipole.eq.0) cycle
      polecount = nbpole(iglob)
      if (polsiz(iglob) .ne. 0 .or. polarity(iipole).ne.0) then
         npolelocnl = npolelocnl + 1
         poleglobnl(npolelocnl) = polecount + 1
         polelocnl(polecount+1) = npolelocnl
      end if
   end do
!$acc update device(poleglobnl,polelocnl) async
!
!     npolelocnlloop is npolelocnl if npolelocnl is a multiple of 16
!                    or the first one greater
!     npolelocnlloop = merge( npolelocnl,
!    &                     (int(npolelocnl/16)+1)*16,
!    &                     (mod(npolelocnl,16).eq.0))

!     npoleblocloop = merge( npolebloc,
!    &                    (int(npolebloc/16)+1)*16,
!    &                    (mod(npolebloc,16).eq.0))
end

subroutine compute_nZ_Onlyaxe
   use atmlst,only : poleglob,polerecglob
   use domdec,only : rank,Bdecomp1d
   use mpole ,only : nZ_Onlyloc,npolebloc,npolerecloc,ipolaxe&
      &,ipole,Ax_Z_Only
   use pme   ,only : GridDecomp1d
   implicit none
   integer i,k
   integer looplen,reci

!$acc data create(reci) present(nZ_onlyloc) async

!$acc serial async
   nZ_Onlyloc = 0
   reci       = 0
!$acc end serial
!$acc parallel loop async default(present)
   do i = 1,npolebloc
      k = poleglob(i)
      if (ipolaxe(k).eq.Ax_Z_Only) nZ_Onlyloc = nZ_Onlyloc + 1
   end do
   if (.not.(Bdecomp1d.and.GridDecomp1d)) then
!$acc parallel loop async default(present)
      do i = 1,npolerecloc
         k = polerecglob(i)
         if (ipolaxe(k).eq.Ax_Z_Only) reci = reci+1
      end do
   end if
!$acc serial async
   nZ_Onlyloc = max(reci,nZ_Onlyloc)
!$acc end serial
!$acc update host(nZ_Onlyloc) async
!$acc wait
! -- wait for download
! -- to be used in ~rotpolegpu~ which is 2 calls away

!$acc end data
end subroutine

 ! Communicate to neigbhor process poleglob configuration
 ! This will simplify direct fiels communication when
 ! poleglob is being construct parallel on device
subroutine orderPole
   use atoms   ,only : n
   use atmlst  ,only : poleglob
   use domdec  ,only : nproc,ndir,rank,pbig_send,nbig_send,pbig_recep&
      &, nbig_recep,bufbeg,bufbegpole,domlen,domlenpole&
      &, glob,nbloc
   use parallel, only: get_domain_comm, get_direct_comm
   use inform  ,only : deb_Path
   use mpole   ,only : poleloc,pollist,polsiz,nbpole,npoleloc&
      &, npolebloc,nz_Onlyglob,npole
   use potent  ,only : use_pmecore
   use timestat,only : timer_enter,timer_exit,timer_eneig&
      &, quiet_timers
   use parallel,only : comm_opt
   use mdevice  ,only : main_work
   use sizes   ,only : tinkerdebug
   use mpi
   implicit none
   integer ierr,i,j,iproc,ipr,ibufbeg,idomlen
   integer iipole
   integer tag0,status(MPI_STATUS_SIZE)
   integer npolelocmpi(nproc)
   integer mpi_status1(MPI_STATUS_SIZE)
   integer, allocatable :: receive_requests(:), send_requests(:)
   parameter(tag0=0)


   if (ndir.eq.1.or.comm_opt%pole_ordered) return
   if (use_pmecore.and.rank.ge.ndir) return

   allocate(receive_requests(max(1,nproc)), send_requests(max(1,nproc)))
   receive_requests = MPI_REQUEST_NULL
   send_requests = MPI_REQUEST_NULL

   call timer_enter( timer_eneig )
   if (deb_Path) write(*,'(3X,A)') '>>  orderPole'

   ! TODO Optimize this routine for multi-time step
   !  --- Short Range

   ! update switch
   comm_opt%pole_ordered = .true.
!
!     Initiate poleglob sending
!
!$acc wait(main_work%queue)
!$acc host_data use_device(poleglob)
   do i = 1, nbig_send
      call MPI_ISEND(poleglob(1),npoleloc,MPI_INT,pbig_send(i)&
         &,tag0,merge(get_direct_comm(),get_domain_comm(),use_pmecore),send_requests(i),ierr)
   end do

   if (n.eq.npole) then

      domlenpole(:) = domlen(:)
      bufbegpole(:) = bufbeg(:)
      npolebloc     = nbloc

   else

      ! Intercept communication size
      do i = 1, nbig_recep
         ipr = pbig_recep(i) + 1
         call MPI_Probe(pbig_recep(i), tag0, merge(get_direct_comm(),get_domain_comm(),use_pmecore),&
            &mpi_status1, ierr)
         call MPI_Get_count( mpi_status1, MPI_INT,&
            &domlenpole(ipr), ierr )
         ! Compute starting process index of
         ! CSR Storage
         if (domlen(ipr) .ne. 0) then
            if (i.eq.1) then
               bufbegpole(ipr) = 1 + npoleloc
               npolebloc = npolebloc + domlenpole(ipr)
            else
               bufbegpole(ipr) = bufbegpole(pbig_recep(i-1)+1) +&
                  &domlenpole(pbig_recep(i-1)+1)
               npolebloc = npolebloc + domlenpole(ipr)
            end if
         else
            bufbegpole(ipr) = 1
            domlenpole(ipr) = 0
         end if
      end do

   end if
!
!     Begin Message reception
!
   do i = 1, nbig_recep
      ipr     = pbig_recep(i) + 1
      idomlen = domlenpole(ipr)
      ibufbeg = bufbegpole(ipr)
      call MPI_IRECV(poleglob(ibufbeg),idomlen,MPI_INT,pbig_recep(i)&
         &,tag0,merge(get_direct_comm(),get_domain_comm(),use_pmecore),receive_requests(i),ierr)
   end do
!$acc end host_data
!
!     Wait for poleglob communication request to end
!     And Fill the missing part of it
!
!$acc data present(poleglob,poleloc)
   do i = 1, nbig_recep
      ipr     = pbig_recep(i) + 1
      idomlen = domlenpole(ipr)
      ibufbeg = bufbegpole(ipr) - 1
      call MPI_WAIT(receive_requests(i),status,ierr)
      ! Finish npoleloc construction
!$acc parallel loop async(main_work%queue)
      do j = 1, idomlen
         iipole = poleglob(ibufbeg+j)
         poleloc(iipole) = ibufbeg+j
      end do
   end do
!$acc end data

   do i = 1, nbig_send
      call MPI_WAIT(send_requests(i),status,ierr)
   end do

!
!     comput nZ_Onlyloc if necessary
!
   if (nZ_Onlyglob.ne.0) then
      call compute_nZ_Onlyaxe
   end if

   !print*,rank,domlenpole,bufbegpole
   if (btest(tinkerdebug,0)) call MPI_BARRIER(merge(get_direct_comm(),get_domain_comm(),use_pmecore),ierr)
   if (deb_Path)  write(*,'(3X,A)') '<<  orderPole'

   deallocate(receive_requests, send_requests)
   call timer_exit ( timer_eneig,quiet_timers )
end subroutine
!
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine polargrp  --  polarization group connectivity  ##
!     ##                                                            ##
!     ################################################################
!
!
!     "polargrp" generates members of the polarization group of
!     each atom and separate lists of the 1-2, 1-3 and 1-4 group
!     connectivities
!
!
subroutine polargrp
   use sizes
   use atoms
   use couple
   use domdec
   use parallel, only: get_host_comm
   use inform
   use iounit
   use kpolr
   use polgrp
   implicit none
   integer maxlist,maxkeep
   parameter (maxkeep=maxp11*maxvalue)
   parameter (maxlist=max(maxp12*maxp12,maxp12*maxp13))
   integer i,j,k
   integer it,jt
   integer jj,kk,ierr
   integer start,stop
   integer nlist,nkeep
   integer keep(maxkeep)
   integer list(maxlist)
   integer, allocatable :: mask(:)
   logical done
   integer max11,max12,max13,max14
   integer min11,min12,min13,min14
!
!
!     find the directly connected group members for each atom
!
   if (hostrank.ne.0) goto 120
   do i = 1, n
      np11(i) = 1
      ip11(1,i) = i
      it = type(i)
      do j = 1, n12(i)
         jj = i12(j,i)
         jt = type(jj)
         do k = 1, maxvalue
            kk = pgrp(k,it)
            if (kk .eq. 0)  goto 20
            if (pgrp(k,it) .eq. jt) then
               np11(i) = np11(i) + 1
               if (np11(i) .le. maxp11) then
                  ip11(np11(i),i) = jj
               else
                  if (rank.eq.0) write (iout,10)
10                format (/,' POLARGRP  --  Too many Atoms',&
                     &' in Polarization Group')
                  abort = .true.
                  goto 30
               end if
            end if
         end do
20       continue
      end do
   end do
30 continue
!
!     perform dynamic allocation of some local arrays
!
   allocate (mask(n))
!
!     find any other group members for each atom in turn
!
   do i = 1, n
      mask(i) = 0
   end do
   do i = 1, n
      done = .false.
      start = 1
      stop = np11(i)
      do j = start, stop
         jj = ip11(j,i)
         if (jj .lt. i) then
            done = .true.
            np11(i) = np11(jj)
            do k = 1, np11(i)
               ip11(k,i) = ip11(k,jj)
            end do
         else
            mask(jj) = i
         end if
      end do
      do while (.not. done)
         done = .true.
         do j = start, stop
            jj = ip11(j,i)
            do k = 1, np11(jj)
               kk = ip11(k,jj)
               if (mask(kk) .ne. i) then
                  np11(i) = np11(i) + 1
                  if (np11(i) .le. maxp11) then
                     ip11(np11(i),i) = kk
                  else
                     if (rank.eq.0) write (iout,40)
40                   format (/,' POLARGRP  --  Too many Atoms',&
                        &' in Polarization Group')
                     abort = .true.
                     goto 50
                  end if
                  mask(kk) = i
               end if
            end do
         end do
         if (np11(i) .ne. stop) then
            done = .false.
            start = stop + 1
            stop = np11(i)
         end if
      end do
      call sort (np11(i),ip11(1,i))
   end do
50 continue
!
!     loop over atoms finding all the 1-2 group relationships
!
   do i = 1, n
      mask(i) = 0
   end do
   do i = 1, n
      do j = 1, np11(i)
         jj = ip11(j,i)
         mask(jj) = i
      end do
      nkeep = 0
      do j = 1, np11(i)
         jj = ip11(j,i)
         do k = 1, n12(jj)
            kk = i12(k,jj)
            if (mask(kk) .ne. i) then
               nkeep = nkeep + 1
               keep(nkeep) = kk
            end if
         end do
      end do
      nlist = 0
      do j = 1, nkeep
         jj = keep(j)
         do k = 1, np11(jj)
            kk = ip11(k,jj)
            nlist = nlist + 1
            list(nlist) = kk
         end do
      end do
      call sort8 (nlist,list)
      if (nlist .le. maxp12) then
         np12(i) = nlist
         do j = 1, nlist
            ip12(j,i) = list(j)
         end do
      else
         if (rank.eq.0) write (iout,60)
60       format (/,' POLARGRP  --  Too many Atoms',&
            &' in 1-2 Polarization Group')
         abort = .true.
         goto 70
      end if
   end do
70 continue
!
!     loop over atoms finding all the 1-3 group relationships
!
   do i = 1, n
      mask(i) = 0
   end do
   do i = 1, n
      do j = 1, np11(i)
         jj = ip11(j,i)
         mask(jj) = i
      end do
      do j = 1, np12(i)
         jj = ip12(j,i)
         mask(jj) = i
      end do
      nlist = 0
      do j = 1, np12(i)
         jj = ip12(j,i)
         do k = 1, np12(jj)
            kk = ip12(k,jj)
            if (mask(kk) .ne. i) then
               nlist = nlist + 1
               list(nlist) = kk
            end if
         end do
      end do
      call sort8 (nlist,list)
      if (nlist .le. maxp13) then
         np13(i) = nlist
         do j = 1, nlist
            ip13(j,i) = list(j)
         end do
      else
         if (rank.eq.0) write (iout,80)
80       format (/,' POLARGRP  --  Too many Atoms',&
            &' in 1-3 Polarization Group')
         abort = .true.
         goto 90
      end if
   end do
90 continue
!
!     loop over atoms finding all the 1-4 group relationships
!
   do i = 1, n
      mask(i) = 0
   end do
   do i = 1, n
      do j = 1, np11(i)
         jj = ip11(j,i)
         mask(jj) = i
      end do
      do j = 1, np12(i)
         jj = ip12(j,i)
         mask(jj) = i
      end do
      do j = 1, np13(i)
         jj = ip13(j,i)
         mask(jj) = i
      end do
      nlist = 0
      do j = 1, np13(i)
         jj = ip13(j,i)
         do k = 1, np12(jj)
            kk = ip12(k,jj)
            if (mask(kk) .ne. i) then
               nlist = nlist + 1
               list(nlist) = kk
            end if
         end do
      end do
      call sort8 (nlist,list)
      if (nlist .le. maxp14) then
         np14(i) = nlist
         do j = 1, nlist
            ip14(j,i) = list(j)
         end do
      else
         if (rank.eq.0) write (iout,100)
100      format (/,' POLARGRP  --  Too many Atoms',&
            &' in 1-4 Polarization Group')
         abort = .true.
         goto 110
      end if
   end do
110 continue

   if (tinkerdebug.gt.0) then
      max11=0;max12=0;max13=0;max14=0
      min11=0;min12=0;min13=0;min14=0
      do i = 1,n
         max11 = max(max11,np11(i))
         min11 = min(min11,np11(i))
         max12 = max(max12,np12(i))
         min12 = min(min12,np12(i))
         max13 = max(max13,np13(i))
         min13 = min(min13,np13(i))
         max14 = max(max14,np14(i))
         min14 = min(min14,np14(i))
      end do
      if (rank.eq.0) then
71       format(10x,'min',8x,'max')
72       format(A9,I4,7X,I4)
         print 71
         print 72, 'np11',min11,max11
         print 72, 'np12',min12,max12
         print 72, 'np13',min13,max13
         print 72, 'np14',min14,max14
      end if
   end if
!
!     perform deallocation of some local arrays
!
   deallocate (mask)
120 call MPI_BARRIER(get_host_comm(),ierr)
!     call upload_device_polar(0)
end

!
!     Update polar's data on device
!
subroutine upload_device_polar(config)
   use chgpen
   use domdec
   use parallel, only: get_host_comm
   use inform ,only: deb_Path
   use mpole
   use mpi    ,only: MPI_BARRIER
   use polar
   use polgrp
   use potent ,only: use_lambdadyn
   use sizes
   use tinMemory
   implicit none
   integer,intent(in)::config
   integer up_polargrp , up_other
   parameter( up_polargrp=0, up_other=1 )
   integer ierr
#ifdef _OPENACC
12 format(2x,'upload_device_polar')
   if(deb_Path) print 12
   call MPI_BARRIER(get_host_comm(),ierr)
#endif
   if (config.eq.up_polargrp) then
!!$acc update device(ip11(:,:),np11(:),ip12(:,:),np12(:),
!!$acc              ip13(:,:),np13(:),ip14(:,:),np14(:))
   else
!$acc update device(thole,pdamp,tholed,polarity)
      if (use_lambdadyn) then
!$acc update device(polarity_orig)
      end if

!$acc update device(xaxis,yaxis,zaxis &
!$acc       ,ipolaxe,ipole,pole,pollist,nbpole &
!$acc       ,mono0,pcore,pval,pval0,palpha)
   end if

end subroutine

subroutine dealloc_shared_polar
   use domdec
   use inform ,only: deb_Path
   use mpole
   use polar
   use polgrp
   use potent ,only: use_lambdadyn
   use sizes
   use tinMemory
   implicit none

12 format(2x,'dealloc_shared_polar')
   if (deb_Path) print 12

   call shmem_request(polarity,winpolarity,[0],config=mhostacc)
   if (use_lambdadyn) then
      call shmem_request(polarity_orig,winpolarity_orig,[0]&
         &,config=mhostacc)
   end if
   call shmem_request(thole,   winthole,   [0],config=mhostacc)
   call shmem_request(pdamp,   winpdamp,   [0],config=mhostacc)
   call shmem_request(tholed, wintholed, [0],config=mhostacc)

end subroutine
!
!     subroutine alloc_shared_polar : allocate shared memory pointers for polar
!     parameter arrays
!
subroutine alloc_shared_polar
   use sizes
   use atoms
   use domdec
   use polar
   use potent ,only: use_lambdadyn
   use mpi
   use tinMemory
   implicit none

   if (associated(thole).and.n.eq.size(thole)) return
!
   call shmem_request(polarity,winpolarity,[n],config=mhostacc)
   if (use_lambdadyn) then
      call shmem_request(polarity_orig,winpolarity_orig,[n]&
         &,config=mhostacc)
   end if
   call shmem_request(thole,   winthole,   [n],config=mhostacc)
   call shmem_request(pdamp,   winpdamp,   [n],config=mhostacc)
   call shmem_request(tholed, wintholed, [n],config=mhostacc)
end

subroutine dealloc_polar_predictor
#ifdef USE_NVSHMEM_CUDA
   use tinMemory, only: shmem_request, mnvshonly
   use uprior, only: buffer3d, winalt, c_udalt, d_udalt, c_upalt, d_upalt, &
      &c_altbuf, d_altbuf, c_udshortalt, d_udshortalt, c_upshortalt, d_upshortalt
#endif
   implicit none

#ifdef USE_NVSHMEM_CUDA
   call shmem_request(buffer3d,winalt,[0],c_udalt,d_udalt,config=mnvshonly)
   call shmem_request(buffer3d,winalt,[0],c_upalt,d_upalt,config=mnvshonly)
   call shmem_request(buffer3d,winalt,[0],c_altbuf,d_altbuf,config=mnvshonly)
   call shmem_request(buffer3d,winalt,[0],c_udshortalt,d_udshortalt,config=mnvshonly)
   call shmem_request(buffer3d,winalt,[0],c_upshortalt,d_upshortalt,config=mnvshonly)
#endif
end subroutine
