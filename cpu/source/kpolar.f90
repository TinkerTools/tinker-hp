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
!> @file kpolar.f90
!> @brief Polarizability parameter assignment, polarization groups and
!> TCG omega fit.
!
!> @brief Assigns atomic dipole polarizabilities to the atoms within the
!> structure and processes any new or changed values.
!>
!> Allocates the node shared arrays (alloc_shared_polar). The node master
!> (hostrank 0) reads the POLARIZE keywords (polarizability, Thole and
!> direct Thole damping, polarization group atom types: polr, athl, dthl,
!> pgrp) and the POLPAIR keywords (Thole values of special type pairs:
!> kppr, thlpr, thdpr), fills polarity, thole, tholed and pdamp for each
!> atom, the condensed type index jpolar and the pairwise Thole matrices
!> thlval and thdval (combination rule, then special pairs), and builds
!> the polarization groups (polargrp). QM atoms are made nonpolarizable.
!> When polarization or repulsion is used without charge transfer, the
!> sites with multipoles or polarizability are compacted (ipole,
!> pollist, nbpole, pole, pole_orig, mono0, polarity, ...) and npole,
!> npolar and ncp counted. The results are broadcast over hostcomm
!> (collective). Then: checks the multipole chirality (chkpole), stops
!> with an error unless the polarization type is MUTUAL, turns off the
!> TCG peek step when it has no effect, sets poleps for TCG with peek,
!> updates use_mpole, use_polar, use_chgpen, use_thole, allocates the
!> induced dipole predictor arrays and sets the Gear and ASPC
!> coefficients. polarity_orig keeps a copy of the polarizabilities for
!> the lambda mutations.
!> @ingroup params
subroutine kpolar
   use atmlst
   use atoms
   use chgpen
   use cutoff
   use domdec
   use inform
   use iounit
   use keys
   use kpolpr
   use kpolr
   use mpole
   use neigh
   use pme
   use polar
   use polpot
   use potent
   use qmmm
   use mpi
   use uprior
   implicit none
   logical nopeek
   integer ierr
   integer ii,kk,i,j,k,ia,ib,it
   integer nlist,npg,next,size
   integer number
   integer pg(maxvalue)
   integer, allocatable :: list(:)
   integer, allocatable :: rlist(:)
   real*8 pol,thl,thd
   real*8 sixth
   logical header
   character*4 pa,pb
   character*8 blank,pt
   character*20 keyword,text
   character*240 record
   character*240 string
!
   if (deb_Path) write(iout,*), 'kpolar '
!
   blank = '        '
!
!
!     deallocate global pointers if necessary
!
   call dealloc_shared_polar
!
!     allocate global pointers
!
   call alloc_shared_polar
!
   if (hostrank.ne.0) goto 300
!
!     process keywords containing polarizability parameters
!
   header = .true.
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:9) .eq. 'POLARIZE ') then
         k = 0
         pol = 0.0d0
         thl = -1.0d0
         thd = -1.0d0
         do j = 1, maxvalue
            pg(j) = 0
         end do
         call getnumb (record,k,next)
         call gettext (record,text,next)
         read (text,*,err=30,end=30)  pol
         call gettext (record,text,next)
         j = 1
         call getnumb (text,pg(1),j)
         if (pg(1) .eq. 0) then
            read (text,*,err=30,end=30)  thl
            call gettext (record,text,next)
            j = 1
            call getnumb (text,pg(1),j)
            string = record(next:240)
            if (pg(1) .eq. 0) then
               read (text,*,err=30,end=30)  thd
               read (string,*,err=30,end=30)  (pg(j),j=1,maxvalue)
            else
               read (string,*,err=30,end=30)  (pg(j),j=2,maxvalue)
            end if
         else
            string = record(next:240)
            read (string,*,err=30,end=30)  (pg(j),j=2,maxvalue)
         end if
30       continue
         if (k .gt. 0) then
            if (header .and. .not.silent) then
               header = .false.
               write (iout,40)
40             format (/,' Additional Atomic Dipole',&
               &' Polarizability Parameters :')
               if (thd .ge. 0.0d0) then
                  write (iout,50)
50                format (/,5x,'Atom Type',11x,'Alpha',7x,&
                  &'Thole',6x,'TholeD',5x,&
                  &'Group Atom Types',/)
               else if (thl .ge. 0.0d0) then
                  write (iout,60)
60                format (/,5x,'Atom Type',11x,'Alpha',7x,&
                  &'Thole',5x,'Group Atom Types',/)
               else
                  write (iout,70)
70                format (/,5x,'Atom Type',11x,'Alpha',5x,&
                  &'Group Atom Types',/)
               end if
            end if
            if (k .le. maxtyp) then
               polr(k) = pol
               athl(k) = max(0.0d0,thl)
               dthl(k) = max(0.0d0,thd)
               npg = maxvalue
               do j = 1, maxvalue
                  pgrp(j,k) = pg(j)
                  if (pg(j) .eq. 0) then
                     npg = j - 1
                     goto 80
                  end if
               end do
80             continue
               if (.not. silent) then
                  if (thd .ge. 0.0d0) then
                     write (iout,90)  k,pol,thl,thd,(pg(j),j=1,npg)
90                   format (4x,i8,8x,f10.3,2x,f10.3,2x,f10.3,&
                     &7x,20i5)
                  else if (thl .ge. 0.0d0) then
                     write (iout,100)  k,pol,thl,(pg(j),j=1,npg)
100                  format (4x,i8,8x,f10.3,2x,f10.3,7x,20i5)
                  else
                     write (iout,110)  k,pol,(pg(j),j=1,npg)
110                  format (4x,i8,8x,f10.3,7x,20i5)
                  end if
               end if
            else
               write (iout,120)
120            format (/,' KPOLAR  --  Too many Dipole',&
               &' Polarizability Parameters')
               abort = .true.
            end if
         end if
      end if
   end do
!
!     process keywords with specific pair polarization values
!
   header = .true.
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:8) .eq. 'POLPAIR ') then
         ia = 0
         ib = 0
         thl = -1.0d0
         thd = -1.0d0
         string = record(next:240)
         read (string,*,err=130,end=130)  ia,ib,thl,thd
130      continue
         if (header .and. .not.silent) then
            header = .false.
            write (iout,140)
140         format (/,' Additional Polarization Parameters',&
            &' for Specific Pairs :')
            if (thd .ge. 0.0d0) then
               write (iout,150)
150            format (/,5x,'Atom Types',14x,'Thole',&
               &9x,'TholeD',/)
            else if (thl .ge. 0.0d0) then
               write (iout,160)
160            format (/,5x,'Atom Types',14x,'Thole',/)
            end if
         end if
         if (thd.ge.0.0d0 .and. .not.silent) then
            write (iout,170)  ia,ib,thl,thd
170         format (6x,2i4,5x,2f15.4)
         else if (thl.ge.0.0d0 .and. .not.silent) then
            write (iout,180)  ia,ib,thl
180         format (6x,2i4,5x,f15.4)
         end if
         size = 4
         call numeral (ia,pa,size)
         call numeral (ib,pb,size)
         if (ia .le. ib) then
            pt = pa//pb
         else
            pt = pb//pa
         end if
         do k = 1, maxnpp
            if (kppr(k).eq.blank .or. kppr(k).eq.pt) then
               kppr(k) = pt
               thlpr(k) = max(thl,0.0d0)
               thdpr(k) = max(thd,0.0d0)
               goto 200
            end if
         end do
         write (iout,190)
190      format (/,' KPOLAR  --  Too many Special Pair',&
         &' Thole Parameters')
         abort = .true.
200      continue
      end if
   end do
!
!       find and store the atomic dipole polarizability parameters
!
   sixth = 1.0d0 / 6.0d0
   npolar = n
   do i = 1, n
      polarity(i) = 0.0d0
      thole(i) = 0.0d0
      tholed(i) = 0.0d0
      pdamp(i) = 0.0d0
      it = type(i)
      if (it .ne. 0) then
         polarity(i) = polr(it)
         thole(i) = athl(it)
         tholed(i) = dthl(it)
         pdamp(i) = polarity(i)**sixth
      end if
   end do
!
!     perform dynamic allocation of some local arrays
!
   allocate (list(n))
   allocate (rlist(maxtyp))
!
!     set atom type index into condensed pair Thole matrices
!
   nlist = n
   do i = 1, n
      list(i) = type(i)
      jpolar(i) = list(i)
   end do
   call sort8 (nlist,list)
   do i = 1, maxtyp
      rlist(i) = 0
   end do
   do i = 1, n
      j = jpolar(i)
      if (rlist(j) .eq. 0) then
         do k = 1, nlist
            if (list(k) .eq. j)  rlist(j) = k
         end do
      end if
   end do
   do i = 1, n
      jpolar(i) = rlist(type(i))
   end do
!
!     perform dynamic allocation of some global arrays
!

   if (allocated(thlval))  deallocate (thlval)
   if (allocated(thdval))  deallocate (thdval)
   allocate (thlval(nlist,nlist))
   allocate (thdval(nlist,nlist))
!
!     use combination rules for pairwise Thole damping values
!
   do ii = 1, nlist
      i = list(ii)
      do kk = ii, nlist
         k = list(kk)
         thl = min(athl(i),athl(k))
         if (thl .eq. 0.0d0)  thl = max(athl(i),athl(k))
         thd = min(dthl(i),dthl(k))
         if (thd .eq. 0.0d0)  thd = max(dthl(i),dthl(k))
         thlval(ii,kk) = thl
         thlval(kk,ii) = thl
         thdval(ii,kk) = thd
         thdval(kk,ii) = thd
      end do
   end do
!
!     apply Thole damping values for special atom type pairs
!
   do i = 1, maxnpp
      if (kppr(i) .eq. blank)  goto 210
      ia = rlist(number(kppr(i)(1:4)))
      ib = rlist(number(kppr(i)(5:8)))
      if (ia.ne.0 .and. ib.ne.0) then
         thlval(ia,ib) = thlpr(i)
         thlval(ib,ia) = thlpr(i)
         thdval(ia,ib) = thdpr(i)
         thdval(ib,ia) = thdpr(i)
      end if
   end do
210 continue
!
!     perform deallocation of some local arrays
!
   deallocate (list)
   deallocate (rlist)
!
!       assign polarization group connectivity of each atom
!
   call polargrp
!
!     the QM atoms of a QM/MM run are not polarizable
!
   if (nqm .gt. 0) then
      do i = 1, n
         if (isqm(i)) then
            polarity(i) = 0.0d0
            pdamp(i) = 0.0d0
         end if
      end do
   end if
!
!     remove zero and undefined polarizable sites from the list
!
   if ((use_polar .or. use_repuls) .and. .not.use_chgtrn) then
      npole = 0
      npolar = 0
      ncp = 0
      ipole = 0
      do i = 1, n
         if (polsiz(i).ne.0 .or. polarity(i).ne.0.0d0) then
            nbpole(i) = npole
            npole = npole + 1
            ipole(npole) = i
            pollist(i) = npole
            zaxis(npole) = zaxis(i)
            xaxis(npole) = xaxis(i)
            yaxis(npole) = yaxis(i)
            polaxe(npole) = polaxe(i)
            do k = 1, maxpole
               pole(k,npole) = pole(k,i)
               pole_orig(k,npole) = pole_orig(k,i)
            end do
            mono0(npole) = pole(1,i)
            if (polarity(i) .ne. 0.0d0)  then
               npolar = npolar + 1
            end if
            if (tholed(i) .ne. 0.0d0)  use_tholed = .true.
            polarity(npole) = polarity(i)
            thole(npole) = thole(i)
            tholed(npole) = tholed(i)
            pdamp(npole) = pdamp(i)
            if (palpha(i) .ne. 0.0d0)  ncp = ncp + 1
            pcore(npole) = pcore(i)
            pval(npole) = pval(i)
            pval0(npole) = pval(i)
            palpha(npole) = palpha(i)
         end if
      end do
   end if
300 call MPI_BARRIER(hostcomm,ierr)
   call MPI_BCAST(npole,1,MPI_INT,0,hostcomm,ierr)
   call MPI_BCAST(npolar,1,MPI_INT,0,hostcomm,ierr)
   call MPI_BCAST(ncp,1,MPI_INT,0,hostcomm,ierr)
   call MPI_BCAST(xaxis,n,MPI_INT,0,hostcomm,ierr)
   call MPI_BCAST(yaxis,n,MPI_INT,0,hostcomm,ierr)
   call MPI_BCAST(zaxis,n,MPI_INT,0,hostcomm,ierr)
   call MPI_BCAST(use_tholed,1,MPI_LOGICAL,0,hostcomm,ierr)
   call MPI_BCAST(jpolar,n,MPI_int,0,hostcomm,ierr)
   call MPI_BCAST(nlist,1,MPI_int,0,hostcomm,ierr)
   if (hostrank.ne.0) then
      if (allocated(thlval))  deallocate (thlval)
      if (allocated(thdval))  deallocate (thdval)
      allocate (thlval(nlist,nlist))
      allocate (thdval(nlist,nlist))
   end if
   call MPI_BCAST(thlval,nlist*nlist,MPI_REAL8,0,hostcomm,ierr)
   call MPI_BCAST(thdval,nlist*nlist,MPI_REAL8,0,hostcomm,ierr)
!
!     test multipoles at chiral sites and invert if necessary, on the
!     node master only since pole is shared within the node
!
   if (use_polar .and. .not.use_chgtrn) then
      if (hostrank.eq.0) call chkpole(.true.)
      call MPI_BARRIER(hostcomm,ierr)
      call MPI_BCAST(yaxis,n,MPI_INT,0,hostcomm,ierr)
   end if
!
!     only mutual polarization is implemented (POLARIZATION DIRECT, as in
!     iwater.prm, would otherwise silently run as mutual)
!
   if (use_polar) then
      call upcase (poltyp)
      if (poltyp.ne.'MUTUAL') then
         if (rank.eq.0) write(iout,220) trim(poltyp)
220      format (/,' KPOLAR  --  ',a,' polarization is not',&
         &' implemented, only MUTUAL')
         call fatal
      end if
   end if
!
!     with the preconditioner and without the guess, the peek step
!     changes neither the energy nor the forces: its term is
!     proportional to r_n.P.E = r_n.P.r_0, which preconditioned CG
!     makes zero, so it is skipped
!
   if (polalg.eq.3) then
      nopeek = tcgpeek.and.tcgprec.and..not.tcgguess
      if (nopeek) then
         tcgpeek = .false.
         if (rank.eq.0) write(iout,10)
10       format (/,' TCGPEEK has no effect with TCGPREC and without',&
         &' TCGGUESS, the peek step is skipped')
      end if
      if (tcgpeekshort.and.tcgprecshort.and..not.tcgguessshort) then
         tcgpeekshort = .false.
         if (rank.eq.0.and..not.nopeek) write(iout,20)
20       format (/,' TCGPEEKSHORT has no effect with TCGPRECSHORT and',&
         &' without TCGGUESSSHORT, the peek step is skipped')
      end if
   end if
!
!     initialization for TCG and omega fit
!
   if ((polalg.eq.3).and.tcgpeek) then
      poleps = 0.00000001
   end if
!
!     turn off polarizable multipole potential if it is not used
!
   if (npole .eq. 0)  then
      use_mpole = .false.
   end if
   if (npolar .eq. 0)  use_polar = .false.
   if (ncp .ne. 0)  use_chgpen = .true.
   if (ncp .ne. 0)  use_thole = .false.
   if (use_tholed)  use_thole = .true.
!
!  allocate predictor arrays
!
   if (use_polar) then
      if (allocated(udalt))  deallocate (udalt)
      if (allocated(upalt))  deallocate (upalt)
      allocate (udalt(maxualt,3,n))
      allocate (upalt(maxualt,3,n))
      if (allocated(udshortalt))  deallocate (udshortalt)
      if (allocated(upshortalt))  deallocate (upshortalt)
      allocate (udshortalt(maxualt,3,n))
      allocate (upshortalt(maxualt,3,n))
      if (allocated(xalt))  deallocate (xalt)
      if (allocated(xshortalt))  deallocate (xshortalt)
      allocate (xalt(3,n), xshortalt(3,n))
      xalt = huge(1.0d0)
      xshortalt = huge(1.0d0)
!
!       set the Gear predictor binomial coefficients
!
      gear(1) = 6.0d0
      gear(2) = -15.0d0
      gear(3) = 20.0d0
      gear(4) = -15.0d0
      gear(5) = 6.0d0
      gear(6) = -1.0d0
      gear(7) = 0.0d0
!
!       set always stable predictor-corrector (ASPC) coefficients
!
      aspc(1) = 22.0d0 / 7.0d0
      aspc(2) = -55.0d0 / 14.0d0
      aspc(3) = 55.0d0 / 21.0d0
      aspc(4) = -22.0d0 / 21.0d0
      aspc(5) = 5.0d0 / 21.0d0
      aspc(6) = -1.0d0 / 42.0d0
      aspc(7) = 0.0d0
!
!       initialize prior values of induced dipole moments
!
      nualt = 0
      nualtshort = 0
      ihist = 0
      ihistshort = 0
      udalt = 0.0d0
   end if
!
!     copy original polarizability values that won't change during mutation
!
   polarity_orig = polarity
!
   return
end
!
!> @brief Builds the lists of the polarizable multipole sites of this
!> process after a domain decomposition update.
!>
!> When polarization or repulsion is used without charge transfer: fills
!> poleglob and poleloc for the local sites followed by those of the
!> neighboring domains (npoleloc, npolebloc, bufbegpole, domlenpole),
!> polerecglob and polerecloc for the reciprocal space sites
!> (npolerecloc, domlenpolerec), flags the TCG omega fit steps
!> (omegafitstep) and, when the neighbor lists are rebuilt at this step,
!> fills poleglobnl and polelocnl (npolelocnl). Always increments
!> pole_stamp.
!> @param[in] istep index of the time step; the neighbor list part is done
!>                  only when istep is a multiple of ineigup, never for -1
!> @ingroup params
subroutine kpolar_update(istep)
   use atmlst
   use atoms
   use chgpen
   use cutoff
   use domdec
   use inform
   use iounit
   use keys
   use kpolr
   use mpole
   use neigh
   use pme
   use polar
   use polpot
   use potent
   use mpi
   use uprior
   implicit none
   integer istep,modnl
   integer i
   integer iproc,iglob,polecount,iipole
!
   if (deb_Path) write(iout,*), 'kpolar_update '
!

   if ((use_polar .or. use_repuls) .and. .not.use_chgtrn) then

      npoleloc = 0
      do i = 1, nloc
         iglob = glob(i)
         iipole = pollist(iglob)
!
!   skip atom if it is not in the multipole list
!
         if (iipole.eq.0) cycle
         polecount = nbpole(iglob)
         if (polsiz(iglob) .ne. 0 .or. polarity(iipole).ne.0.0d0) then
            npoleloc = npoleloc + 1
            poleglob(npoleloc) = polecount + 1
            poleloc(polecount+1) = npoleloc
         end if
      end do
      bufbegpole(rank+1) = 1
      domlenpole(rank+1) = npoleloc
      npolebloc = npoleloc
!      do iproc = 1, n_recep1
      do iproc = 1, nbig_recep
!         if (hlen(p_recep1(iproc)+1).ne.0) then
!            bufbegpole(p_recep1(iproc)+1) = npolebloc + 1
!         else
!            bufbegpole(p_recep1(iproc)+1) = 1
!         end if
         if (hlen(pbig_recep(iproc)+1).ne.0) then
            bufbegpole(pbig_recep(iproc)+1) = npolebloc + 1
         else
            bufbegpole(pbig_recep(iproc)+1) = 1
         end if
!         do i = 1, hlen(p_recep1(iproc)+1)
         do i = 1, hlen(pbig_recep(iproc)+1)
!            iglob = glob(bufbeg(p_recep1(iproc)+1)+i-1)
            iglob = glob(bufbeg(pbig_recep(iproc)+1)+i-1)
            iipole = pollist(iglob)
!
!   skip atom if it is not in the multipole list
!
            if (iipole.eq.0) cycle
            polecount = nbpole(iglob)
            if (polsiz(iglob) .ne. 0 .or. polarity(iipole).ne.0.0d0)&
            &then
               npolebloc = npolebloc + 1
               poleglob(npolebloc) = polecount + 1
               poleloc(polecount+1) = npolebloc
            end if
         end do
!         if (hlen(p_recep1(iproc)+1).ne.0) then
!            domlenpole(p_recep1(iproc)+1) =&
!            &npolebloc-bufbegpole(p_recep1(iproc)+1)+1
!         else
!            domlenpole(p_recep1(iproc)+1) = 0
!         end if
         if (hlen(pbig_recep(iproc)+1).ne.0) then
            domlenpole(pbig_recep(iproc)+1) =&
            &npolebloc-bufbegpole(pbig_recep(iproc)+1)+1
         else
            domlenpole(pbig_recep(iproc)+1) = 0
         end if
      end do
!
!
      npolerecloc = 0
      do i = 1, nlocrec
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
      if ((polalg.eq.3).and.(tcgpeek).and.(tcgomegafit)) then
         if (mod((istep-1), omegafitfreq).eq.0) then
            omegafitstep = .true.
         end if
      end if
!
      modnl = mod(istep,ineigup)
      if (istep.eq.-1) return
      if (modnl.ne.0) return
      if (allocated(poleglobnl)) deallocate(poleglobnl)
      allocate (poleglobnl(nlocnl))
!
      npolelocnl = 0
      do i = 1, nlocnl
         iglob = ineignl(i)
         iipole = pollist(iglob)
!
!   skip atom if it is not in the multipole list
!
         if (iipole.eq.0) cycle
         polecount = nbpole(iglob)
         if (polsiz(iglob) .ne. 0 .or. polarity(iipole).ne.0.0d0) then
!            call distprocpart(iglob,rank,d,.true.)
!            if (repart(iglob).eq.rank) d = 0.0d0
!            if (d*d.le.(mbuf2/4)) then
               npolelocnl = npolelocnl + 1
               poleglobnl(npolelocnl) = polecount + 1
               polelocnl(polecount+1) = npolelocnl
!            end if
         end if
      end do
   end if
   pole_stamp = pole_stamp + 1
   return
end
!
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine polargrp  --  polarization group connectivity  ##
!     ##                                                            ##
!     ################################################################
!
!
!> @brief Generates members of the polarization group of each atom and
!> separate lists of the 1-2, 1-3 and 1-4 group connectivities.
!>
!> The group of an atom (ip11, np11) collects the atoms bonded to it
!> whose types are listed in pgrp for its type, then grows by
!> transitivity. The 1-2, 1-3 and 1-4 group lists (ip12, np12, ip13,
!> np13, ip14, np14) hold the members of the groups connected by one,
!> two or three group-to-group steps. Sets abort when a list exceeds
!> maxp11, maxp12, maxp13 or maxp14.
!> @ingroup params
subroutine polargrp
   use sizes
   use atoms
   use couple
   use domdec
   use inform
   use iounit
   use kpolr
   use polgrp
   implicit none
   integer maxlist,maxkeep
   parameter (maxkeep=100)
   parameter (maxlist=1000)
   integer i,j,k
   integer it,jt
   integer jj,kk
   integer start,stop
   integer nlist,nkeep
   integer keep(maxkeep)
   integer list(maxlist)
   integer, allocatable :: mask(:)
   logical done
!
   if (deb_Path) write(iout,*), 'polargrp '
!
!
!
!     find the directly connected group members for each atom
!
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
      call sort (np11(i),ip11(:,i))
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
!
!     perform deallocation of some local arrays
!
   deallocate (mask)
   return
end
!
!> @brief Frees the MPI shared memory windows of the polarization arrays
!> polarity, polarity_orig, thole, pdamp, tholed and jpolar.
!>
!> Collective over the processes of the node (hostcomm).
!> @ingroup params
subroutine dealloc_shared_polar
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use polar
   use mpi
   implicit none
   INTEGER(KIND=MPI_ADDRESS_KIND) :: windowsize
   INTEGER :: disp_unit,ierr
   TYPE(C_PTR) :: baseptr
!
   if (associated(polarity)) then
      CALL MPI_Win_shared_query(winpolarity, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winpolarity,ierr)
   end if
   if (associated(polarity_orig)) then
      CALL MPI_Win_shared_query(winpolarity_orig, 0, windowsize,&
      &disp_unit,baseptr, ierr)
      CALL MPI_Win_free(winpolarity_orig,ierr)
   end if
   if (associated(thole)) then
      CALL MPI_Win_shared_query(winthole, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winthole,ierr)
   end if
   if (associated(pdamp)) then
      CALL MPI_Win_shared_query(winpdamp, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winpdamp,ierr)
   end if
   if (associated(tholed)) then
      CALL MPI_Win_shared_query(wintholed, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(wintholed,ierr)
   end if
   if (associated(jpolar)) then
      CALL MPI_Win_shared_query(winjpolar, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winjpolar,ierr)
   end if
   return
end
!
!> @brief Allocates the polarization arrays polarity, polarity_orig,
!> thole, pdamp, tholed and jpolar as MPI shared memory windows of the
!> node.
!>
!> The memory belongs to the node master (hostrank 0) and the other
!> processes of hostcomm point to it; collective over hostcomm.
!> @ingroup params
subroutine alloc_shared_polar
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use sizes
   use atoms
   use domdec
   use polar
   use mpi
   implicit none
   INTEGER(KIND=MPI_ADDRESS_KIND) :: windowsize
   INTEGER :: disp_unit,ierr
   TYPE(C_PTR) :: baseptr
   integer :: arrayshape(1)
!
!     polarity
!
   arrayshape=(/n/)
   if (hostrank == 0) then
      windowsize = int(n,MPI_ADDRESS_KIND)*8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winpolarity, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winpolarity, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,polarity,arrayshape)
!
!     polarity_orig
!
   arrayshape=(/n/)
   if (hostrank == 0) then
      windowsize = int(n,MPI_ADDRESS_KIND)*8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winpolarity_orig, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winpolarity_orig, 0, windowsize,&
      &disp_unit,baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,polarity_orig,arrayshape)
!
!     thole
!
   arrayshape=(/n/)
   if (hostrank == 0) then
      windowsize = int(n,MPI_ADDRESS_KIND)*8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winthole, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winthole, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,thole,arrayshape)
!
!     pdamp
!
   arrayshape=(/n/)
   if (hostrank == 0) then
      windowsize = int(n,MPI_ADDRESS_KIND)*8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winpdamp, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winpdamp, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,pdamp,arrayshape)
!
!     tholed
!
   arrayshape=(/n/)
   if (hostrank == 0) then
      windowsize = int(n,MPI_ADDRESS_KIND)*8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, wintholed, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(wintholed, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,tholed,arrayshape)
!
!     jpolar
!
   arrayshape=(/n/)
   if (hostrank == 0) then
      windowsize = int(n,MPI_ADDRESS_KIND)*4_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winjpolar, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winjpolar, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,jpolar,arrayshape)
   return
end
!
!> @brief Finds the best omega parameter (tcgomega) of the peek step of
!> the TCG polarization solver.
!>
!> Called every N time steps (omegafitstep, N to be chosen):
!> - recovers the non-peeked TCG dipoles, residue and field (munp,
!>   residue, efres) from a TCG polarization computation (epolar);
!> - computes the polarization with a tightly converged CG (the original
!>   note says 10-8; the code sets poleps to 1e-10) and uses its energy
!>   epcg as the reference;
!> - dichotomy-searches, in [-5,5] and at most 20 iterations, the omega
!>   minimizing f(omega) = ep(mu_CG) - ep(mu_TCG(omega)), the TCG energy
!>   being linear in omega.
!>
!> The search is done by rank 0 and tcgomega is broadcast over
!> COMM_TINKER (collective); the rms dipole differences are printed.
!> @ingroup polarization
subroutine omegafit
   use atmlst
   use atoms
   use chgpot
   use domdec
   use energi
   use mpole
   use polpot
   use sizes
   use polar
   use potent
   use mpi
   implicit none

   real*8, allocatable, dimension(:,:,:) ::&
   &musave
   real*8 :: omega_min, omega_max,&
   &o1, o2, cvg_crit,f, ep1, ep2, sprod,&
   &cnp, cr, efinal, epnp, epsave
   real*8 :: rms1,rms2,save_poleps
   logical :: cvged, dofit
   integer :: n_max_iter, i, iipole, j, ierr

   if (allocated(residue)) deallocate(residue)
   if (allocated(munp))    deallocate(munp)
   if (allocated(efres))   deallocate(efres)
   if (allocated(musave))   deallocate(musave)
   allocate(munp(3,npolebloc))
   allocate(residue(3,npolebloc))
   allocate(efres(3,npolebloc))
   allocate(musave(3,2,npoleloc))


   omega_min = -5d0
   omega_max = 5d0
   n_max_iter = 20
   f = electric/dielec
!
   !-2. Recover muTCG NOTPEEKED, residue, field from TCG (via
   !      epolar1tcg) in 'munp', 'residue', 'efres'

   call epolar
!
   do i = 1, npoleloc
      iipole = poleglob(i)
      musave(:,1,i) = uind(:,iipole)
      musave(:,2,i) = uinp(:,iipole)
   end do
   !-1. Recover the energy from tightly converged CG polarization
   !     (via epolar0c)
   epsave = ep
   save_poleps = poleps
   polalg = 1
   poleps = 0.0000000001
   call epolar
   poleps = save_poleps
   if (rank.eq.0) then
      call MPI_REDUCE(MPI_IN_PLACE,ep,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
   else
      call MPI_REDUCE(ep,ep,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
   end if
   epcg = ep
   rms1 = 0d0
   rms2 = 0d0
   do i = 1, npoleloc
      iipole = poleglob(i)
      do j = 1, 3
         rms1 = rms1 + (musave(j,1,i)-uind(j,iipole))**2
         rms2 = rms2 + (musave(j,2,i)-uinp(j,iipole))**2
      end do
   end do
   call MPI_ALLREDUCE(MPI_IN_PLACE,rms1,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,rms2,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   rms1 = sqrt(rms1/(3*npole))
   rms2 = sqrt(rms2/(3*npole))
   if (rank.eq.0) write(*,*) 'rms init = ',max(rms1,rms2)
!

!
   polalg = 3
   ep = epsave
   cvg_crit = abs(epcg*.0001d0)
   if (cvg_crit .le. 1d-6) cvg_crit = 1d-6

   !0. diagvec r to get alpha.r
   if (.not.(tcgprec)) call diagvec(1, residue,residue)

   !4. Dichotomy !

   ! <E,mupeek> = <munp,E> + omega*<alpha.r,E>
   cnp = sprod(3*npoleloc,munp, efres)
   cr  = sprod(3*npoleloc,residue, efres)
   if (rank.eq.0) then
      call MPI_REDUCE(MPI_IN_PLACE,cnp,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,cr,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
   else
      call MPI_REDUCE(cnp,cnp,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(cr,cr,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
   end if

   o1 = omega_min
   o2 = omega_max
   ep1 = -.5d0*f*(cnp + o1*cr)
   ep2 = -.5d0*f*(cnp + o2*cr)
   epnp = -.5d0*f*cnp



   if (rank.eq.0) then
      dofit = .true.
      ! If <residue,E> is too small, don't omegafit
      if (abs(.5d0*f*cr) .le. cvg_crit) then
         dofit = .false.
         cvged = .false.
      end if

      if (dofit) then
         cvged = .false.
         do i = 1, n_max_iter
            if (abs(epcg-ep1).le. cvg_crit) then
               tcgomega = o1
               cvged=.true.
               efinal = ep1
               exit
            else if (abs(epcg-ep2).le. cvg_crit) then
               tcgomega = o2
               cvged=.true.
               efinal = ep2
               exit
            end if

            if ((abs(epcg-ep1) .ge. abs(epcg-ep2))) then
               o1 = o1 + (o2-o1)*.5d0
               ep1 = -.5d0*f*(cnp + o1*cr)
            else if (abs(epcg-ep1).le.abs(epcg-ep2)) then
               o2 = o2 - (o2-o1)*.5d0
               ep2 = -.5d0*f*(cnp + o2*cr)
            end if
         end do
      end if

      if (.not. dofit) then
         write(*,*) "< mu_peek, Efi > to small to fit omega",&
         &"(residue energy : ", -.5d0*f*cr, ")"
      end if
      if (cvged) then
         write(*,160) 'Omega_fit :', tcgomega, ' (conv. at ',&
         &cvg_crit, ' kcal/mole)'
         write(*,161) 'Initial (nopeek) energy :', epnp, ' kcal/mole'
         write(*,161) 'Reference (CG) pol. energy :', epcg,&
         &' kcal/mole'
         write(*,161) 'Peeked TCG pol. energy :', efinal,' kcal/mole'
      else
         if (.not. dofit) then
            write(*,*)  'Omega fitting could not converge (cr too',&
            &'small)'
         else if (dofit) then
            write(*,*)  'Omega fitting could not converge (unable',&
            &' to fit)'
         end if
         write(*,162) 'Omega_fit (not converged):', tcgomega
      end if
   end if







!
!     send the converged value of omega to everybody
!
   call MPI_BCAST(tcgomega,1,MPI_REAL8,0,COMM_TINKER,ierr)
!
!     store converged dipole values for rms
!
   do i = 1, npoleloc
      iipole = poleglob(i)
      musave(:,1,i) = uind(:,iipole)
      musave(:,2,i) = uinp(:,iipole)
   end do

   call epolar

   rms1 = 0d0
   rms2 = 0d0
   do i = 1, npoleloc
      iipole = poleglob(i)
      do j = 1, 3
         rms1 = rms1 + (musave(j,1,i)-uind(j,iipole))**2
         rms2 = rms2 + (musave(j,2,i)-uinp(j,iipole))**2
      end do
   end do
   rms1 = rms1
   call MPI_ALLREDUCE(MPI_IN_PLACE,rms1,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE,rms2,1,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   rms1 = sqrt(rms1/(3*npole))
   rms2 = sqrt(rms2/(3*npole))
   if (rank.eq.0) then
      write(*,*) 'rms fin = ',max(rms1,rms2)
      if (max(rms1, rms2) .ge. 0.01) then
         write(*,*) 'WARNING: dipoles rmse greater than 0.01'
      end if
   end if


160 format('   ', a11, f6.3, a12, g9.2, a11)
161 format('   ', a28, g10.3, a11)
162 format('   ', a28, g10.3, a11)

   omegafitstep = .false.

   deallocate(munp,residue,efres,musave)

   return
end
