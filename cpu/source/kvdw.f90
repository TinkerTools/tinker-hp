!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine kvdw  --  van der Waals parameter assignment  ##
!     ##                                                           ##
!     ###############################################################
!
!> @file kvdw.f90
!> @brief Van der Waals parameter assignment, local site lists and node-shared arrays.
!
!> @brief Assigns the parameters to be used in computing the van der Waals
!> interactions and processes any new or changed values for these
!> parameters.
!>
!> Only the Lennard-Jones and buffered 14-7 forms are implemented (any
!> other VDWTYPE, as in mm3.prm, would give no van der Waals energy).
!> Reads the VDW, VDW14 and VDWPR keywords, applies the radius and well
!> depth combination rules (and the MMFF94 donor-acceptor reductions) to
!> fill the pair tables radmin, epsilon, radmin4 and epsilon4, sets the
!> reduction factors (kred, ired) and builds the list of the sites of
!> nonzero radius (ivdw, nbvdw, nvdw). The tables are MPI-3 shared memory
!> arrays of the node, mostly filled by the node master (hostrank 0) before a
!> barrier on hostcomm, so the routine is collective over hostcomm. Turns
!> off use_vdw and use_vlist when there is no site.
!> @ingroup params
subroutine kvdw
   use atmlst
   use atmtyp
   use atoms
   use couple
   use cutoff
   use domdec
   use fields
   use keys
   use inform
   use iounit
   use kvdwpr
   use kvdws
   use math
   use merck
   use neigh
   use potent
   use vdw
   use vdwpot
   implicit none
   integer ierr
   integer i,k,it
   integer ia,ib,next
   integer size,number
   real*8 rd,ep,rdn,gik
   real*8, allocatable :: srad(:)
   real*8, allocatable :: srad4(:)
   real*8, allocatable :: seps(:)
   real*8, allocatable :: seps4(:)
   logical header
   character*4 pa,pb
   character*8 blank,pt
   character*20 keyword
   character*240 record
   character*240 string
!
   if (deb_Path) write(iout,*), 'kvdw '
!
!     the long range correction tables are rebuilt at their next use
!
   vcorrok = .false.
!
!     only the Lennard-Jones and buffered 14-7 forms are implemented (any
!     other VDWTYPE, as in mm3.prm, would give no van der Waals energy)
!
   if (use_vdw .and. vdwtyp.ne.'LENNARD-JONES' .and.&
   &vdwtyp.ne.'BUFFERED-14-7') then
      if (rank.eq.0) write(iout,5) trim(vdwtyp)
5     format (/,' KVDW  --  ',a,' van der Waals is not implemented,',&
      &' only LENNARD-JONES and BUFFERED-14-7')
      call fatal
   end if
!
   blank = '        '
!
!     process keywords containing van der Waals parameters
!
   header = .true.
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:4) .eq. 'VDW ') then
         call getnumb (record,k,next)
         if (k.ge.1 .and. k.le.maxclass) then
            rd = rad(k)
            ep = eps(k)
            rdn = reduct(k)
            string = record(next:240)
            read (string,*,err=10,end=10)  rd,ep,rdn
10          continue
            if (header .and. .not.silent) then
               header = .false.
               if (vdwindex .eq. 'CLASS') then
                  if (rank.eq.0) write (iout,20)
20                format (/,' Additional van der Waals Parameters :',&
                  &//,5x,'Atom Class',10x,'Size',6x,&
                  &'Epsilon',5x,'Reduction',/)
               else
                  if (rank.eq.0) write (iout,30)
30                format (/,' Additional van der Waals Parameters :',&
                  &//,5x,'Atom Type',11x,'Size',6x,&
                  &'Epsilon',5x,'Reduction',/)
               end if
            end if
            rad(k) = rd
            eps(k) = ep
            reduct(k) = rdn
            if (.not. silent) then
               if (rank.eq.0) write (iout,40)  k,rd,ep,rdn
40             format (4x,i6,8x,2f12.4,f12.3)
            end if
         else if (k .gt. maxclass) then
            if (rank.eq.0) write (iout,50)  maxclass
50          format (/,' KVDW  --  Only Atom Classes through',i4,&
            &' are Allowed')
            abort = .true.
         end if
      end if
   end do
!
!     process keywords containing 1-4 van der Waals parameters
!
   header = .true.
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:6) .eq. 'VDW14 ') then
         call getnumb (record,k,next)
         if (k.ge.1 .and. k.le.maxclass) then
            rd = rad4(k)
            ep = eps4(k)
            string = record(next:240)
            read (string,*,err=60,end=60)  rd,ep
60          continue
            if (header .and. .not.silent) then
               header = .false.
               if (vdwindex .eq. 'CLASS') then
                  if (rank.eq.0) write (iout,70)
70                format (/,' Additional 1-4 van der Waals',&
                  &' Parameters :',&
                  &//,5x,'Atom Class',10x,'Size',6x,&
                  &'Epsilon',/)
               else
                  if (rank.eq.0) write (iout,80)
80                format (/,' Additional 1-4 van der Waals',&
                  &' Parameters :',&
                  &//,5x,'Atom Type',11x,'Size',6x,&
                  &'Epsilon',/)
               end if
            end if
            rad4(k) = rd
            eps4(k) = ep
            if (.not. silent) then
               if (rank.eq.0) write (iout,90)  k,rd,ep
90             format (4x,i6,8x,2f12.4)
            end if
         else if (k .gt. maxclass) then
            if (rank.eq.0) write (iout,100)  maxclass
100         format (/,' KVDW  --  Only Atom Classes through',i4,&
            &' are Allowed')
            abort = .true.
         end if
      end if
   end do
!
!     process keywords containing specific pair vdw parameters
!
   header = .true.
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:6) .eq. 'VDWPR ' .or. keyword(1:8) .eq. 'VDWPAIR ') then
         ia = 0
         ib = 0
         rd = 0.0d0
         ep = 0.0d0
         string = record(next:240)
         read (string,*,err=150,end=150)  ia,ib,rd,ep
         if (header .and. .not.silent) then
            header = .false.
            if (vdwindex .eq. 'CLASS') then
               if (rank.eq.0) write (iout,110)
110            format (/,' Additional van der Waals Parameters',&
               &' for Specific Pairs :',&
               &//,5x,'Atom Classes',6x,'Size Sum',&
               &4x,'Epsilon',/)
            else
               if (rank.eq.0) write (iout,120)
120            format (/,' Additional van der Waals Parameters',&
               &' for Specific Pairs :',&
               &//,5x,'Atom Types',8x,'Size Sum',&
               &4x,'Epsilon',/)
            end if
         end if
         if (.not. silent) then
            if (rank.eq.0) write (iout,130)  ia,ib,rd,ep
130         format (6x,2i4,4x,2f12.4)
         end if
         size = 4
         call numeral (ia,pa,size)
         call numeral (ib,pb,size)
         if (ia .le. ib) then
            pt = pa//pb
         else
            pt = pb//pa
         end if
         do k = 1, maxnvp
            if (kvpr(k).eq.blank .or. kvpr(k).eq.pt) then
               kvpr(k) = pt
               radpr(k) = rd
               epspr(k) = ep
               goto 150
            end if
         end do
         if (rank.eq.0) write (iout,140)
140      format (/,' KVDW  --  Too many Special VDW Pair',&
         &' Parameters')
         abort = .true.
150      continue
      end if
   end do
!
!     deallocate global pointers if necessary
!
   call dealloc_shared_vdw
!
!     allocate global pointers
!
   call alloc_shared_vdw
   if (hostrank.ne.0) goto 1000
!
!     use atom class or type as index into vdw parameters
!
   k = 0
   do i = 1, n
      jvdw(i) = class(i)
      if (vdwindex .eq. 'TYPE')  jvdw(i) = type(i)
      k = max(k,jvdw(i))
   end do
   if (k .gt. maxclass) then
      if (rank.eq.0) write (iout,210)
210   format (/,' KVDW  --  Unable to Index VDW Parameters;',&
      &' Increase MAXCLASS')
      abort = .true.
   end if
!
!     count the number of vdw types and their frequencies
!
   nvt = 0
   do i = 1, n
      it = jvdw(i)
      do k = 1, nvt
         if (ivt(k) .eq. it) then
            jvt(k) = jvt(k) + 1
            goto 220
         end if
      end do
      nvt = nvt + 1
      ivt(nvt) = it
      jvt(nvt) = 1
220   continue
   end do
!
!     perform dynamic allocation of some local arrays
!
   allocate (srad(maxtyp))
   allocate (srad4(maxtyp))
   allocate (seps(maxtyp))
   allocate (seps4(maxtyp))
!
!     get the vdw radii and well depths for each atom type
!
   do i = 1, maxtyp
      if (rad4(i) .eq. 0.0d0)  rad4(i) = rad(i)
      if (eps4(i) .eq. 0.0d0)  eps4(i) = eps(i)
      if (radtyp .eq. 'SIGMA') then
         rad(i) = twosix * rad(i)
         rad4(i) = twosix * rad4(i)
      end if
      if (radsiz .eq. 'DIAMETER') then
         rad(i) = 0.5d0 * rad(i)
         rad4(i) = 0.5d0 * rad4(i)
      end if
      srad(i) = sqrt(rad(i))
      eps(i) = abs(eps(i))
      seps(i) = sqrt(eps(i))
      srad4(i) = sqrt(rad4(i))
      eps4(i) = abs(eps4(i))
      seps4(i) = sqrt(eps4(i))
   end do
!
!     use combination rules to set pairwise vdw radii sums
!
   do i = 1, maxclass
      do k = i, maxclass
         if (radrule(1:6) .eq. 'MMFF94') then
            if (i .ne. k) then
               if (DA(i).eq.'D' .or. DA(k).eq.'D') then
                  rd = 0.5d0 * (rad(i)+rad(k))
               else
                  gik = (rad(i)-rad(k))/(rad(i)+rad(k))
                  rd = 0.5d0 * (rad(i)+rad(k))&
                  &* (1.0d0+0.2d0*(1.0d0-exp(-12.0d0*gik*gik)))
               end if
            else
               rd = rad(i)
            end if
         else if (rad(i).eq.0.0d0 .and. rad(k).eq.0.0d0) then
            rd = 0.0d0
         else if (radrule(1:10) .eq. 'ARITHMETIC') then
            rd = rad(i) + rad(k)
         else if (radrule(1:9) .eq. 'GEOMETRIC') then
            rd = 2.0d0 * (srad(i) * srad(k))
         else if (radrule(1:10) .eq. 'CUBIC-MEAN') then
            rd = 2.0d0*(rad(i)**3+rad(k)**3)/(rad(i)**2+rad(k)**2)
         else
            rd = rad(i) + rad(k)
         end if
         radmin(i,k) = rd
         radmin(k,i) = rd
      end do
   end do
!
!     use combination rules to set pairwise well depths
!
   do i = 1, maxclass
      do k = i, maxclass
         if (epsrule(1:6) .eq. 'MMFF94') then
            ep = 181.16d0*G(i)*G(k)*alph(i)*alph(k)&
            &/ ((sqrt(alph(i)/Nn(i))+sqrt(alph(k)/Nn(k)))&
            &*radmin(i,k)**6)
            if (i .eq. k)  eps(i) = ep
         else if (eps(i).eq.0.0d0 .and. eps(k).eq.0.0d0) then
            ep = 0.0d0
         else if (epsrule(1:10) .eq. 'ARITHMETIC') then
            ep = 0.5d0 * (eps(i) + eps(k))
         else if (epsrule(1:9) .eq. 'GEOMETRIC') then
            ep = seps(i) * seps(k)
         else if (epsrule(1:8) .eq. 'HARMONIC') then
            ep = 2.0d0 * (eps(i)*eps(k)) / (eps(i)+eps(k))
         else if (epsrule(1:3) .eq. 'HHG') then
            ep = 4.0d0 * (eps(i)*eps(k)) / (seps(i)+seps(k))**2
         else if (epsrule(1:3) .eq. 'W-H') then
            ep = 2.0d0 * (seps(i)*seps(k)) * (rad(i)*rad(k))**3&
            &/ (rad(i)**6+rad(k)**6)
         else
            ep = seps(i) * seps(k)
         end if
         epsilon(i,k) = ep
         epsilon(k,i) = ep
      end do
   end do
!
!     use combination rules to set pairwise 1-4 vdw radii sums
!
   do i = 1, maxclass
      do k = i, maxclass
         if (radrule(1:6) .eq. 'MMFF94') then
            if (i .ne. k) then
               if (DA(i).eq.'D' .or. DA(k).eq.'D') then
                  rd = 0.5d0 * (rad(i)+rad(k))
               else
                  gik = (rad(i)-rad(k))/(rad(i)+rad(k))
                  rd = 0.5d0 * (rad(i)+rad(k))&
                  &* (1.0d0+0.2d0*(1.0d0-exp(-12.0d0*gik*gik)))
               end if
            else
               rd = rad(i)
            end if
         else if (rad4(i).eq.0.0d0 .and. rad4(k).eq.0.0d0) then
            rd = 0.0d0
         else if (radrule(1:10) .eq. 'ARITHMETIC') then
            rd = rad4(i) + rad4(k)
         else if (radrule(1:9) .eq. 'GEOMETRIC') then
            rd = 2.0d0 * (srad4(i) * srad4(k))
         else if (radrule(1:10) .eq. 'CUBIC-MEAN') then
            rd = 2.0d0 * (rad4(i)**3+rad4(k)**3)&
            &/ (rad4(i)**2+rad4(k)**2)
         else
            rd = rad4(i) + rad4(k)
         end if
         radmin4(i,k) = rd
         radmin4(k,i) = rd
      end do
   end do
!
!     use combination rules to set pairwise 1-4 well depths
!
   do i = 1, maxclass
      do k = i, maxclass
         if (epsrule(1:6) .eq. 'MMFF94') then
            ep = 181.16d0*G(i)*G(k)*alph(i)*alph(k)&
            &/ ((sqrt(alph(i)/Nn(i))+sqrt(alph(k)/Nn(k)))&
            &*radmin(i,k)**6)
            if (i .eq. k)  eps4(i) = ep
         else if (eps4(i).eq.0.0d0 .and. eps4(k).eq.0.0d0) then
            ep = 0.0d0
         else if (epsrule(1:10) .eq. 'ARITHMETIC') then
            ep = 0.5d0 * (eps4(i) + eps4(k))
         else if (epsrule(1:9) .eq. 'GEOMETRIC') then
            ep = seps4(i) * seps4(k)
         else if (epsrule(1:8) .eq. 'HARMONIC') then
            ep = 2.0d0 * (eps4(i)*eps4(k)) / (eps4(i)+eps4(k))
         else if (epsrule(1:3) .eq. 'HHG') then
            ep = 4.0d0 * (eps4(i)*eps4(k)) / (seps4(i)+seps4(k))**2
         else if (epsrule(1:3) .eq. 'W-H') then
            ep = 2.0d0 * (seps4(i)*seps4(k)) * (rad4(i)*rad4(k))**3&
            &/ (rad4(i)**6+rad4(k)**6)
         else
            ep = seps4(i) * seps4(k)
         end if
         epsilon4(i,k) = ep
         epsilon4(k,i) = ep
      end do
   end do
!
!     perform deallocation of some local arrays
!
   deallocate (srad)
   deallocate (srad4)
   deallocate (seps)
   deallocate (seps4)
!
!     use reduced values for MMFF donor-acceptor pairs
!
   if (forcefield .eq. 'MMFF94') then
      do i = 1, maxclass
         do k = i, maxclass
            if ((da(i).eq.'D' .and. da(k).eq.'A') .or.&
            &(da(i).eq.'A' .and. da(k).eq.'D')) then
               epsilon(i,k) = epsilon(i,k) * 0.5d0
               epsilon(k,i) = epsilon(k,i) * 0.5d0
               radmin(i,k) = radmin(i,k) * 0.8d0
               radmin(k,i) = radmin(k,i) * 0.8d0
               epsilon4(i,k) = epsilon4(i,k) * 0.5d0
               epsilon4(k,i) = epsilon4(k,i) * 0.5d0
               radmin4(i,k) = radmin4(i,k) * 0.8d0
               radmin4(k,i) = radmin4(k,i) * 0.8d0
            end if
         end do
      end do
   end if
1000 call MPI_BARRIER(hostcomm,ierr)
!
!     vdw reduction factor information for each individual atom
!
   do i = 1, n
      kred(i) = reduct(jvdw(i))
      if (n12(i).ne.1 .or. kred(i).eq.0.0d0) then
         ired(i) = i
      else
         ired(i) = i12(1,i)
      end if
   end do
!
!
!     radii and well depths for special atom class pairs
!
   do i = 1, maxnvp
      if (kvpr(i) .eq. blank)  goto 230
      ia = number(kvpr(i)(1:4))
      ib = number(kvpr(i)(5:8))
      if (rad(ia) .eq. 0.0d0)  rad(ia) = 0.001d0
      if (rad(ib) .eq. 0.0d0)  rad(ib) = 0.001d0
      if (radtyp .eq. 'SIGMA')  radpr(i) = twosix * radpr(i)
      radmin(ia,ib) = radpr(i)
      radmin(ib,ia) = radpr(i)
      epsilon(ia,ib) = abs(epspr(i))
      epsilon(ib,ia) = abs(epspr(i))
      radmin4(ia,ib) = radpr(i)
      radmin4(ib,ia) = radpr(i)
      epsilon4(ia,ib) = abs(epspr(i))
      epsilon4(ib,ia) = abs(epspr(i))
   end do
230 continue
!
!     move zero-sized atoms from the list of local vdw sites
!
   nvdw = 0
   do i = 1, n
      if (rad(jvdw(i)) .ne. 0.0d0) then
         nbvdw(i) = nvdw
         nvdw = nvdw + 1
         ivdw(nvdw) = i
      end if
   end do
!
!     turn off the van der Waals potential if it is not used
!
   if (nvdw .eq. 0)  then
      use_vdw = .false.
      use_vlist = .false.
   end if
   if (.not.(use_vdw)) return
   if (allocated(vdwlocnl)) deallocate(vdwlocnl)
   allocate (vdwlocnl(nvdw))
   return
end
!
!> @brief Builds the lists of the local van der Waals sites (vdwglob,
!> nvdwloc, nvdwbloc) and, at neighbor list updates, of the sites of the
!> neighbor list domain (vdwglobnl, vdwlocnl, nvdwlocnl).
!>
!> Atoms of zero radius are left out. The neighbor list part is skipped
!> when istep is -1 or not a multiple of ineigup.
!> @param[in] istep current time step (-1 outside of dynamics)
!> @ingroup params
subroutine kvdw_update(istep)
   use atmlst
   use atmtyp
   use atoms
   use couple
   use cutoff
   use domdec
   use fields
   use keys
   use inform
   use iounit
   use kvdwpr
   use kvdws
   use math
   use merck
   use neigh
   use potent
   use vdw
   use vdwpot
   implicit none
   integer istep,modnl
   integer i
   integer iglob,vdwcount,iproc
!
   if (deb_Path) write(iout,*), 'kvdw_update '
!

   if (allocated(vdwglob)) deallocate(vdwglob)
   allocate (vdwglob(nbloc))
!
   if (allocated(vdwglob)) deallocate(vdwglob)
   allocate (vdwglob(nbloc))
!
!     remove zero-sized atoms from the list of vdw sites
!
   nvdwloc = 0
   do i = 1, nloc
      iglob = glob(i)
      vdwcount = nbvdw(iglob)
      if (rad(jvdw(iglob)) .ne. 0.0d0) then
         nvdwloc = nvdwloc + 1
         vdwglob(nvdwloc) = vdwcount + 1
      end if
   end do
!
   nvdwbloc = nvdwloc
   do iproc = 1, nbig_recep
      do i = 1, hlen(pbig_recep(iproc)+1)
         iglob = glob(bufbeg(pbig_recep(iproc)+1)+i-1)
         vdwcount = nbvdw(iglob)
         if (rad(jvdw(iglob)) .ne. 0.0d0) then
            nvdwbloc = nvdwbloc + 1
            vdwglob(nvdwbloc) = vdwcount + 1
         end if
      end do
   end do
!
   modnl = mod(istep,ineigup)
   if (istep.eq.-1) return
   if (modnl.ne.0) return
   if (allocated(vdwglobnl)) deallocate(vdwglobnl)
   allocate (vdwglobnl(nlocnl))
!
   nvdwlocnl = 0
   do i = 1, nlocnl
      iglob = ineignl(i)
      vdwcount = nbvdw(iglob)
      if (rad(jvdw(iglob)) .ne. 0.0d0) then
            nvdwlocnl = nvdwlocnl + 1
            vdwglobnl(nvdwlocnl) = vdwcount + 1
            vdwlocnl(vdwcount+1) = nvdwlocnl
      end if
   end do
!
   return
end
!
!> @brief Frees the MPI-3 shared memory windows of the van der Waals
!> parameter arrays (jvdw, ivdw, ired, kred, ivt, jvt, radmin, epsilon,
!> radmin4, epsilon4, nbvdw).
!>
!> Collective over the node communicator hostcomm.
!> @ingroup parallel
subroutine dealloc_shared_vdw
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use vdw
   use mpi
   implicit none
   INTEGER(KIND=MPI_ADDRESS_KIND) :: windowsize
   INTEGER :: disp_unit,ierr
   TYPE(C_PTR) :: baseptr
!
   if (associated(jvdw)) then
      CALL MPI_Win_shared_query(winjvdw, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winjvdw,ierr)
   end if
   if (associated(ivdw)) then
      CALL MPI_Win_shared_query(winivdw, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winivdw,ierr)
   end if
   if (associated(ired)) then
      CALL MPI_Win_shared_query(winired, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winired,ierr)
   end if
   if (associated(kred)) then
      CALL MPI_Win_shared_query(winkred, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winkred,ierr)
   end if
   if (associated(ivt)) then
      CALL MPI_Win_shared_query(winivt, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winivt,ierr)
   end if
   if (associated(jvt)) then
      CALL MPI_Win_shared_query(winjvt, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winjvt,ierr)
   end if
   if (associated(radmin)) then
      CALL MPI_Win_shared_query(winradmin, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winradmin,ierr)
   end if
   if (associated(epsilon)) then
      CALL MPI_Win_shared_query(winepsilon, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winepsilon,ierr)
   end if
   if (associated(radmin4)) then
      CALL MPI_Win_shared_query(winradmin4, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winradmin4,ierr)
   end if
   if (associated(epsilon4)) then
      CALL MPI_Win_shared_query(winepsilon4, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winepsilon4,ierr)
   end if
   if (associated(nbvdw)) then
      CALL MPI_Win_shared_query(winnbvdw, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winnbvdw,ierr)
   end if
   return
end
!
!> @brief Allocates the van der Waals parameter arrays (jvdw, ivdw, ired,
!> kred, ivt, jvt, radmin, epsilon, radmin4, epsilon4, nbvdw) as MPI-3
!> shared memory windows of the node.
!>
!> The memory belongs to the node master (hostrank 0) and the other
!> processes of hostcomm point to it; collective over hostcomm.
!> @ingroup parallel
subroutine alloc_shared_vdw
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use sizes
   use atoms
   use domdec
   use vdw
   use mpi
   implicit none
   INTEGER(KIND=MPI_ADDRESS_KIND) :: windowsize
   INTEGER :: disp_unit,ierr
   TYPE(C_PTR) :: baseptr
   integer :: arrayshape(1),arrayshape2(2)
!
!     jvdw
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
   &hostcomm, baseptr, winjvdw, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winjvdw, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,jvdw,arrayshape)
!
!     ivdw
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
   &hostcomm, baseptr, winivdw, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winivdw, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,ivdw,arrayshape)
!
!     ired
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
   &hostcomm, baseptr, winired, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winired, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,ired,arrayshape)
!
!     kred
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
   &hostcomm, baseptr, winkred, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winkred, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,kred,arrayshape)
!
!     ivt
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
   &hostcomm, baseptr, winivt, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winivt, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,ivt,arrayshape)
!
!     jvt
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
   &hostcomm, baseptr, winjvt, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winjvt, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,jvt,arrayshape)
!
!     radmin
!
   arrayshape2=(/maxclass,maxclass/)
   if (hostrank == 0) then
      windowsize = int(maxclass*maxclass,MPI_ADDRESS_KIND)*&
      &8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winradmin, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winradmin, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,radmin,arrayshape2)
!
!     epsilon
!
   arrayshape2=(/maxclass,maxclass/)
   if (hostrank == 0) then
      windowsize = int(maxclass*maxclass,MPI_ADDRESS_KIND)*&
      &8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winepsilon, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winepsilon, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,epsilon,arrayshape2)
!
!     radmin4
!
   arrayshape2=(/maxclass,maxclass/)
   if (hostrank == 0) then
      windowsize = int(maxclass*maxclass,MPI_ADDRESS_KIND)*&
      &8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winradmin4, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winradmin4, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,radmin4,arrayshape2)
!
!     epsilon4
!
   arrayshape2=(/maxclass,maxclass/)
   if (hostrank == 0) then
      windowsize = int(maxclass*maxclass,MPI_ADDRESS_KIND)*&
      &8_MPI_ADDRESS_KIND
   else
      windowsize = 0_MPI_ADDRESS_KIND
   end if
   disp_unit = 1
!
!    allocation
!
   CALL MPI_Win_allocate_shared(windowsize, disp_unit, MPI_INFO_NULL,&
   &hostcomm, baseptr, winepsilon4, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winepsilon4, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,epsilon4,arrayshape2)
!
!     nbvdw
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
   &hostcomm, baseptr, winnbvdw, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winnbvdw, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,nbvdw,arrayshape)
   return
end
