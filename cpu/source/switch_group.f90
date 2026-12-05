!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!
!     ##################################################################
!     ##                                                              ##
!     ##  subroutine switch_group_ene  --  group polarization energy  ##
!     ##                                                              ##
!     ##################################################################
!
!
!> @file switch_group.f90
!> @brief Scaling of the polarization energy between two groups.
!
!> @brief Scales the induced dipole polarization energy for the
!> interactions between two groups (wgrp).
!>
!> If A and B are two groups and their interactions are scaled by
!> \f$\alpha\f$, then
!> \f$E_{pol}(A-B) = \alpha (E_{pol}(A+B) - E_{pol}(A) - E_{pol}(B))\f$
!> so that
!> \f$E_{pol} = \alpha E_{pol}(A+B) + (1-\alpha)(E_{pol}(A)+E_{pol}(B))\f$.
!> More generally, with intra-group factors \f$w_{AA}\f$ and \f$w_{BB}\f$,
!> \f$E = w_{AB} E(A+B) + (w_{AA}-w_{AB}) E(A) + (w_{BB}-w_{AB}) E(B)\f$,
!> the group energies coming from epolar3_group. ep must hold the
!> unscaled polarization energy of the whole system and is replaced.
!> Only possible with at most two groups (group 1 and the atoms in no
!> group if ngrp is 1): switch_group_check stops otherwise. Returns
!> early when nothing is scaled.
!> @ingroup freeenergy
subroutine switch_group_ene
   use atoms
   use domdec
   use energi
   use group
   use inform
   use iounit
   use mpole
   use mpi
   implicit none
   integer i,igroup,jgroup,iglob,iipole,k,gpair(2)
   real*8 epoltot,wab
   real*8, allocatable :: epol_group(:)
   logical scaledinter
10 format('interactions between group',2x,i5,2x,'and group',2x,i5,&
   &2x,'scaled by ',f16.5)
!
   if (deb_Path) write(iout,*), 'switch_group_ene '
!
!
!     stop if the weights cannot be applied to the polarization; with
!     more than 2 groups, nothing is scaled then
!
   call switch_group_check
   if (ngrp.gt.2) return
!
!     the two groups: 1 and 2, or 1 and the atoms in no group (group 0)
!
   if (ngrp .eq. 2) then
      gpair = [1,2]
   else
      gpair = [1,0]
   end if
   wab = wgrp(gpair(1),gpair(2))
!
!     with an empty group, there are no interactions between the groups:
!     the whole polarization is scaled as the other group
!
   if (igrp(2,gpair(2)) .lt. igrp(1,gpair(2))) wab = wgrp(gpair(1),gpair(1))
   if (igrp(2,gpair(1)) .lt. igrp(1,gpair(1))) wab = wgrp(gpair(2),gpair(2))
!
!     return if no interactions between groups is scaled
!
   scaledinter = wab .ne. 1.0d0
   do k = 1, 2
      if (igrp(2,gpair(k)) .ge. igrp(1,gpair(k)) .and.&
      &wgrp(gpair(k),gpair(k)) .ne. 1.0d0) scaledinter = .true.
   end do
   if (.not.(scaledinter)) return
!
   allocate (epol_group(2))
!
!     save total unscaled polarization energy
!
   epoltot = ep
!
!     loop on the groups and add their energy
!
   do k = 1, 2
      igroup = gpair(k)
      epol_group(k) = 0.0d0
!
!     skip a group whose own polarization comes with a zero factor:
!     its interactions are scaled as those with the other group
!
      if (wgrp(igroup,igroup) .eq. wab) cycle
      natgroup = igrp(2,igroup) - igrp(1,igroup) + 1
      if (allocated(globglobgroup)) deallocate (globglobgroup)
      allocate (globglobgroup(natgroup))
      if (allocated(loclocgroup)) deallocate (loclocgroup)
      allocate (loclocgroup(n))
      if (allocated(globgroup)) deallocate (globgroup)
      allocate (globgroup(natgroup))
      if (allocated(locgroup)) deallocate (locgroup)
      allocate (locgroup(natgroup))
      if (allocated(domlengroup)) deallocate (domlengroup)
      allocate (domlengroup(nproc))
      if (allocated(bufbeggroup)) deallocate (bufbeggroup)
      allocate (bufbeggroup(nproc))
      if (allocated(domlenpolegroup)) deallocate (domlenpolegroup)
      allocate (domlenpolegroup(nproc))
      if (allocated(bufbegpolegroup)) deallocate (bufbegpolegroup)
      allocate (bufbegpolegroup(nproc))
      if (allocated(poleglobgroup)) deallocate (poleglobgroup)
      allocate (poleglobgroup(natgroup))
      if (allocated(polelocgroup)) deallocate (polelocgroup)
      allocate (polelocgroup(natgroup))
      if (allocated(ipolegroup)) deallocate (ipolegroup)
      allocate (ipolegroup(natgroup))
      if (allocated(pollistgroup)) deallocate (pollistgroup)
      allocate (pollistgroup(n))
      do i = 1, natgroup
         iglob = kgrp(igrp(1,igroup)+i-1)
         globglobgroup(i) = iglob
         loclocgroup(iglob) = i
      end do

      npolegroup = 0
      do i = 1, natgroup
         iglob = globglobgroup(i)
         iipole = pollist(iglob)
         if (iipole.eq.0) cycle
         npolegroup = npolegroup + 1
         pollistgroup(i) = npolegroup
         ipolegroup(npolegroup) = i
      end do


      nlocatgroup = 0
      do i = 1, natgroup
         iglob = globglobgroup(i)
         if (repart(iglob).eq.rank) then
            nlocatgroup = nlocatgroup + 1
            globgroup(nlocatgroup) = i
            locgroup(i) = nlocatgroup
         end if
      end do

      npolelocgroup = 0
      do i = 1, npolegroup
         iglob = globglobgroup(ipolegroup(i))
         if (repart(iglob).eq.rank) then
            npolelocgroup = npolelocgroup + 1
            poleglobgroup(npolelocgroup) = i
            polelocgroup(i) = npolelocgroup
         end if
      end do
!
!     the group terms have no cutoff: get the current positions of all
!     the atoms of the group (and of their frame atoms) on every process
!
      call sharepos_group
      call epolar3_group
      epol_group(k) = epgroup
   end do
!
!     add the energies
!
   ep = wab*epoltot
   ep = ep + (wgrp(gpair(1),gpair(1))-wab)*epol_group(1)
   ep = ep + (wgrp(gpair(2),gpair(2))-wab)*epol_group(2)
   do igroup = 1, ngrp
      do jgroup = 1, ngrp
         if ((rank.eq.0).and.(verbose)) then
            write(iout,10) igroup,jgroup,wgrp(igroup,jgroup)
         end if
      end do
   end do

   deallocate (epol_group)
   return
end
!
!     #############################################################################
!     ##                                                                         ##
!     ##  subroutine switch_group_grad  --  group polarization energy and forces ##
!     ##                                                                         ##
!     #############################################################################
!
!> @brief Scales the induced dipole polarization energy and gradient for
!> the interactions between two groups (wgrp).
!>
!> As in switch_group_ene, if A and B are two groups whose interactions
!> are scaled by \f$w_{AB}\f$, the energy becomes
!> \f$E = w_{AB} E(A+B) + (w_{AA}-w_{AB}) E(A) + (w_{BB}-w_{AB}) E(B)\f$;
!> for \f$w_{AA}=w_{BB}=1\f$ and \f$w_{AB}=\alpha\f$,
!> \f$E = \alpha E(A+B) + (1-\alpha)(E(A)+E(B))\f$. The group energies and
!> gradients (with their charge flux part on the local and neighbouring
!> atoms) come from epolar1_group; ep, dep and deprec are scaled in
!> place, and the polarization virial in vir the same way, from virpol and
!> the group virials (vir_group); in the short range part of respa1 the
!> change of vir is also added to virsave. Only possible with at most
!> two groups (group 1 and the atoms in no group if ngrp is 1):
!> switch_group_check stops otherwise.
!> @param[in] virpol unscaled polarization virial of this process, already
!>                   included in vir
!> @ingroup freeenergy
subroutine switch_group_grad (virpol)
   use atoms
   use deriv
   use domdec
   use energi
   use group
   use inform
   use iounit
   use mpole
   use potent
   use virial
   use mpi
   implicit none
   real*8, intent(in) :: virpol(3,3)
   integer i,igroup,jgroup,iglob,iipole,iloc,iglobgroup,k,gpair(2)
   real*8 epoltot,wab
   real*8 virgrp(3,3,2),dvir(3,3)
   real*8, allocatable :: epol_group(:)
   real*8, allocatable :: depol_group(:,:,:)
   real*8, allocatable :: depcf_group(:,:,:)
   logical scaledinter
10 format('interactions between group',2x,i5,2x,'and group',2x,i5,&
   &2x,'scaled by ',f16.5)
!
   if (deb_Path) write(iout,*), 'switch_group_grad '
!
!
!     stop if the weights cannot be applied to the polarization; with
!     more than 2 groups, nothing is scaled then
!
   call switch_group_check
   if (ngrp.gt.2) return
!
!     the two groups: 1 and 2, or 1 and the atoms in no group (group 0)
!
   if (ngrp .eq. 2) then
      gpair = [1,2]
   else
      gpair = [1,0]
   end if
   wab = wgrp(gpair(1),gpair(2))
!
!     with an empty group, there are no interactions between the groups:
!     the whole polarization is scaled as the other group
!
   if (igrp(2,gpair(2)) .lt. igrp(1,gpair(2))) wab = wgrp(gpair(1),gpair(1))
   if (igrp(2,gpair(1)) .lt. igrp(1,gpair(1))) wab = wgrp(gpair(2),gpair(2))
!
!     return if no interactions between groups is scaled
!
   scaledinter = wab .ne. 1.0d0
   do k = 1, 2
      if (igrp(2,gpair(k)) .ge. igrp(1,gpair(k)) .and.&
      &wgrp(gpair(k),gpair(k)) .ne. 1.0d0) scaledinter = .true.
   end do
   if (.not.(scaledinter)) return
!
   allocate (epol_group(2))
   allocate (depol_group(3,nloc,2))
   allocate (depcf_group(3,max(1,nbloc),2))
!
!     save total unscaled polarization energy
!
   epoltot = ep
   depol_group = 0d0
   depcf_group = 0d0
   virgrp = 0d0
!
!     loop on the groups and add their energy
!
   do k = 1, 2
      igroup = gpair(k)
      epol_group(k) = 0.0d0
!
!     skip a group whose own polarization comes with a zero factor:
!     its interactions are scaled as those with the other group
!
      if (wgrp(igroup,igroup) .eq. wab) cycle
      natgroup = igrp(2,igroup) - igrp(1,igroup) + 1
      if (allocated(globglobgroup)) deallocate (globglobgroup)
      allocate (globglobgroup(natgroup))
      if (allocated(loclocgroup)) deallocate (loclocgroup)
      allocate (loclocgroup(n))
      if (allocated(globgroup)) deallocate (globgroup)
      allocate (globgroup(natgroup))
      if (allocated(locgroup)) deallocate (locgroup)
      allocate (locgroup(natgroup))
      if (allocated(domlengroup)) deallocate (domlengroup)
      allocate (domlengroup(nproc))
      if (allocated(bufbeggroup)) deallocate (bufbeggroup)
      allocate (bufbeggroup(nproc))
      if (allocated(domlenpolegroup)) deallocate (domlenpolegroup)
      allocate (domlenpolegroup(nproc))
      if (allocated(bufbegpolegroup)) deallocate (bufbegpolegroup)
      allocate (bufbegpolegroup(nproc))
      if (allocated(poleglobgroup)) deallocate (poleglobgroup)
      allocate (poleglobgroup(natgroup))
      if (allocated(polelocgroup)) deallocate (polelocgroup)
      allocate (polelocgroup(natgroup))
      if (allocated(ipolegroup)) deallocate (ipolegroup)
      allocate (ipolegroup(natgroup))
      if (allocated(pollistgroup)) deallocate (pollistgroup)
      allocate (pollistgroup(n))
      do i = 1, natgroup
         iglob = kgrp(igrp(1,igroup)+i-1)
         globglobgroup(i) = iglob
         loclocgroup(iglob) = i
      end do

      npolegroup = 0
      do i = 1, natgroup
         iglob = globglobgroup(i)
         iipole = pollist(iglob)
         if (iipole.eq.0) cycle
         npolegroup = npolegroup + 1
         pollistgroup(i) = npolegroup
         ipolegroup(npolegroup) = i
      end do


      nlocatgroup = 0
      do i = 1, natgroup
         iglob = globglobgroup(i)
         if (repart(iglob).eq.rank) then
            nlocatgroup = nlocatgroup + 1
            globgroup(nlocatgroup) = i
            locgroup(i) = nlocatgroup
         end if
      end do

      npolelocgroup = 0
      do i = 1, npolegroup
         iglob = globglobgroup(ipolegroup(i))
         if (repart(iglob).eq.rank) then
            npolelocgroup = npolelocgroup + 1
            poleglobgroup(npolelocgroup) = i
            polelocgroup(i) = npolelocgroup
         end if
      end do
!
!     the group terms have no cutoff: get the current positions of all
!     the atoms of the group (and of their frame atoms) on every process
!
      call sharepos_group
      call epolar1_group (depcf_group(1,1,k))
      epol_group(k) = epgroup
      virgrp(:,:,k) = vir_group
      do i = 1, nlocatgroup
         iglobgroup = globgroup(i)
         iglob = globglobgroup(iglobgroup)
         iloc = loc(iglob)
         depol_group(:,iloc,k) = depgroup(:,i)
      end do
   end do
!
!     add the energies and the forces
!
   ep = wab*epoltot
   dep = wab*dep
   deprec = wab*deprec
   dep(:,1:nloc) = dep(:,1:nloc) + (wgrp(gpair(1),gpair(1))-wab)*&
   &depol_group(:,1:nloc,1)
   ep = ep + (wgrp(gpair(1),gpair(1))-wab)*epol_group(1)
   dep(:,1:nloc) = dep(:,1:nloc) + (wgrp(gpair(2),gpair(2))-wab)*&
   &depol_group(:,1:nloc,2)
   ep = ep + (wgrp(gpair(2),gpair(2))-wab)*epol_group(2)
   if (use_chgflx) then
      do k = 1, 2
         dep(:,1:nbloc) = dep(:,1:nbloc) +&
         &(wgrp(gpair(k),gpair(k))-wab)*depcf_group(:,1:nbloc,k)
      end do
   end if
!
!     the same for the virial: replace virpol by its scaled value
!
   dvir = (wab-1.0d0)*virpol&
   &+ (wgrp(gpair(1),gpair(1))-wab)*virgrp(:,:,1)&
   &+ (wgrp(gpair(2),gpair(2))-wab)*virgrp(:,:,2)
   vir = vir + dvir
   if (use_polarshortreal) virsave = virsave + dvir
   do igroup = 1, ngrp
      do jgroup = 1, ngrp
         if ((rank.eq.0).and.(verbose)) then
            write(iout,10) igroup,jgroup,wgrp(igroup,jgroup)
         end if
      end do
   end do

   deallocate (epol_group)
   deallocate (depol_group)
   deallocate (depcf_group)
   return
end
!
!> @brief True when the group weights scale some interactions: a weight
!> other than one between two groups (0 to ngrp) that are not empty.
!> @ingroup freeenergy
logical function group_scaled ()
   use group
   implicit none
   integer i,j
!
   group_scaled = .false.
   if (.not.use_group) return
   do i = 0, ngrp
      if (igrp(2,i) .lt. igrp(1,i)) cycle
      do j = 0, ngrp
         if (igrp(2,j) .lt. igrp(1,j)) cycle
         if (wgrp(i,j) .ne. 1.0d0) group_scaled = .true.
      end do
   end do
   return
end
!
!> @brief Stops with an error when the group weights cannot be applied
!> to the polarization by switch_group_ene and switch_group_grad.
!>
!> Their formula handles two groups, 1 and 2, or 1 and the atoms in no
!> group (group 0) when ngrp is 1. It is rejected with more than two
!> groups (GROUP-MOLECULE for instance) when some weight is not one,
!> and with two groups when group 0 is not empty and its weights (with
!> itself and with the other non-empty groups) differ from the weight
!> between the two groups, which the formula would give to all of its
!> interactions. Uses global data only, so all the processes stop.
!> @ingroup freeenergy
subroutine switch_group_check
   use domdec
   use group
   use iounit
   implicit none
   integer k
   real*8 wab
   logical ok
   logical group_scaled
10 format(/,' SWITCH_GROUP  --  the group weights cannot be applied',&
   &' to the polarization',/,' with more than two groups: use at',&
   &' most two groups or weights of one')
20 format(/,' SWITCH_GROUP  --  the group weights cannot be applied',&
   &' to the polarization',/,' when atoms in no group interact with',&
   &' weights other than',f12.5,/,' (the weight between groups 1',&
   &' and 2): put these atoms in a group')
!
   if (ngrp.gt.2) then
      if (group_scaled()) then
         if (rank.eq.0) write(iout,10)
         call fatal
      end if
      return
   end if
   if (ngrp.ne.2) return
   if (igrp(2,0) .lt. igrp(1,0)) return
!
!     the weight given to every interaction of group 0
!
   wab = wgrp(1,2)
   if (igrp(2,2) .lt. igrp(1,2)) wab = wgrp(1,1)
   if (igrp(2,1) .lt. igrp(1,1)) wab = wgrp(2,2)
   ok = wgrp(0,0) .eq. wab
   do k = 1, 2
      if (igrp(2,k).ge.igrp(1,k) .and. wgrp(0,k).ne.wab) ok = .false.
   end do
   if (.not.ok) then
      if (rank.eq.0) write(iout,20) wab
      call fatal
   end if
   return
end
!
!> @brief Makes the current positions of the atoms of the group, and of
!> the frame defining atoms of its multipoles, available on every
!> process.
!>
!> The group polarization (newinduce_group, epolar1_group, epolar3_group)
!> has no cutoff: it rotates every multipole of the group and computes
!> all the pairs of the group, while commpos only refreshes the halo of
!> each process. Each atom is sent by the process that holds it locally
!> (glob(1:nloc), none on the reciprocal space processes with pme-procs)
!> and the positions are summed over COMM_TINKER. Only x, y and z of
!> these atoms change: the local and halo indexes are untouched (unlike
!> sendallpos). Uses globglobgroup, natgroup and ipolegroup of the
!> current group. Collective over the MPI processes.
!> @ingroup parallel
subroutine sharepos_group
   use atoms
   use domdec
   use group
   use mpole
   use mpi
   implicit none
   integer i,j,iglob,iipole,nshare,ierr
   integer ifr(3)
   integer, allocatable :: ishare(:), mark(:)
   real*8, allocatable :: buf(:,:)
!
   if (nproc.eq.1) return
!
!     list of the atoms of the group and of their frame atoms
!
   allocate (mark(n))
   allocate (ishare(4*max(1,natgroup)))
   mark = 0
   nshare = 0
   do i = 1, natgroup
      iglob = globglobgroup(i)
      if (mark(iglob).eq.0) then
         nshare = nshare + 1
         ishare(nshare) = iglob
         mark(iglob) = nshare
      end if
   end do
   do i = 1, npolegroup
      iglob = globglobgroup(ipolegroup(i))
      iipole = pollist(iglob)
      ifr(1) = zaxis(iipole)
      ifr(2) = xaxis(iipole)
      ifr(3) = abs(yaxis(iipole))
      do j = 1, 3
         if (ifr(j).le.0) cycle
         if (mark(ifr(j)).eq.0) then
            nshare = nshare + 1
            ishare(nshare) = ifr(j)
            mark(ifr(j)) = nshare
         end if
      end do
   end do
!
!     each atom is filled by the process that holds it locally
!
   allocate (buf(3,max(1,nshare)))
   buf = 0d0
   do i = 1, nloc
      iglob = glob(i)
      j = mark(iglob)
      if (j.eq.0) cycle
      buf(1,j) = x(iglob)
      buf(2,j) = y(iglob)
      buf(3,j) = z(iglob)
   end do
   call MPI_ALLREDUCE(MPI_IN_PLACE,buf,3*nshare,MPI_REAL8,MPI_SUM,&
   &COMM_TINKER,ierr)
   do j = 1, nshare
      iglob = ishare(j)
      x(iglob) = buf(1,j)
      y(iglob) = buf(2,j)
      z(iglob) = buf(3,j)
   end do
   deallocate (mark, ishare, buf)
   return
end
