!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine mutate  --  set parameters for hybrid system  ##
!     ##                                                           ##
!     ###############################################################
!
!> @file mutate.f90
!> @brief Hybrid (alchemical) system setup: lambda values, mutated sites and scaled parameters.
!
!> @brief Constructs the hybrid Hamiltonian for a specified initial state,
!> final state and mutation parameter "lambda".
!>
!> The node master (hostrank 0) reads the keywords LAMBDA, TORS-LAMBDA,
!> VDW-LAMBDA, ELE-LAMBDA, BOUND-VDW-LAMBDA, BOUND-ELE-LAMBDA, VDW-SC-EXP,
!> VDW-SC-ALPHA, VDW-SC-K, VDW-SC-T, VDW-SC-S, VDW-ANNIHILATE, MUTATE,
!> LIGAND and ROTATABLE-BOND, fills the node-shared lists of the mutated
!> sites (imut, mut, type0, type1, class0, class1, nmut), then scales the
!> electrostatic (altelec) and torsional (alttors) parameters. The lambda
!> values and soft core parameters are broadcast over hostcomm, so the
!> routine is collective over the processes of the node.
!> @ingroup freeenergy
subroutine mutate
   use atmtyp
   use atoms
   use bond
   use domdec
   use keys
   use inform
   use iounit
   use katoms
   use mutant
   use mpi
   use potent
   implicit none
   integer i,j,k,ihyb
   integer it0,it1,next
   integer ntbnd
   integer list(40)
   integer ierr
   logical badkey
   integer, allocatable :: itbnd(:,:)
   character*20 keyword
   character*240 record
   character*240 string
!
   if (deb_Path) write(iout,*), 'mutate '
!
!     deallocate global pointers if necessary
!
   call dealloc_shared_mutate
!
!     allocate global pointers
!
   call alloc_shared_mutate
!
   scexp = 2.0d0
   scalpha = 0.3d0
   bvlambda = 0.5d0
   belambda = 0.5d0
   badkey = .false.
   if (hostrank.eq.0) then
!
!     set defaults for lambda and soft core vdw parameters
!
      lambda = 1.0d0
      tlambda = 1.0d0
      vlambda = 1.0d0
      elambda = 1.0d0
      sck = 6.0d0
      sct = 1.0d0
      scs = 2.0d0
      vcouple = 0
!
!     perform dynamic allocation of some local arrays
!
      allocate (itbnd(2,nbond))
!
!     zero number of hybrid atoms and hybrid atom list
!
      nmut = 0
      do i = 1, n
         mut(i) = .false.
      end do
      ntbnd = 0
      do i = 1, 40
         list(i) = 0
      end do
      do i = 1, nbond
         itbnd(1,i) = 0
         itbnd(2,i) = 0
      end do
!
!     search keywords for free energy perturbation options
!
      do i = 1, nkey
         next = 1
         record = keyline(i)
         call gettext (record,keyword,next)
         call upcase (keyword)
         if (keyword(1:7) .eq. 'LAMBDA ') then
            string = record(next:240)
            read (string,*,err=30)  lambda
         else if (keyword(1:12) .eq. 'TORS-LAMBDA ') then
            string = record(next:240)
            read (string,*,err=30)  tlambda
         else if (keyword(1:11) .eq. 'VDW-LAMBDA ') then
            string = record(next:240)
            read (string,*,err=30)  vlambda
         else if (keyword(1:11) .eq. 'ELE-LAMBDA ') then
            string = record(next:240)
            read (string,*,err=30)  elambda
         else if (keyword(1:17) .eq. 'BOUND-VDW-LAMBDA ') then
            string = record(next:240)
            read (string,*,err=30)  bvlambda
            if (rank.eq.0) write(iout,35) bvlambda
35          format('Intervall bound for lambda_vdw is  ', F15.3)
         else if (keyword(1:17) .eq. 'BOUND-ELE-LAMBDA ') then
            string = record(next:240)
            read (string,*,err=30)  belambda
            if (rank.eq.0) write(iout,45) belambda
45          format('Intervall bound for lambda_elec is  ', F15.3)
         else if (keyword(1:11) .eq. 'VDW-SC-EXP ') then
            string = record(next:240)
            read (string,*,err=30)  scexp
         else if (keyword(1:13) .eq. 'VDW-SC-ALPHA ') then
            string = record(next:240)
            read (string,*,err=30)  scalpha
         else if (keyword(1:9) .eq. 'VDW-SC-K ') then
            string = record(next:240)
            read (string,*,err=30)  sck
         else if (keyword(1:9) .eq. 'VDW-SC-T ') then
            string = record(next:240)
            read (string,*,err=30)  sct
         else if (keyword(1:9) .eq. 'VDW-SC-S ') then
            string = record(next:240)
            read (string,*,err=30)  scs
!           else if (keyword(1:10) .eq. 'LAMBDADYN ') then
!              use_lambdadyn = .true.
         else if (keyword(1:15) .eq. 'VDW-ANNIHILATE ') then
            vcouple = 1
         else if (keyword(1:7) .eq. 'MUTATE ') then
            string = record(next:240)
            read (string,*,err=30)  ihyb,it0,it1
            if (ihyb.lt.1 .or. ihyb.gt.n .or. nmut.ge.n)  goto 90
            nmut = nmut + 1
            imut(nmut) = ihyb
            mut(ihyb) = .true.
            type0(nmut) = it0
            type1(nmut) = it1
            class0(nmut) = 0
            class1(nmut) = 0
            if (it0.ge.1 .and. it0.le.maxtyp)  class0(nmut) = atmcls(it0)
            if (it1.ge.1 .and. it1.le.maxtyp)  class1(nmut) = atmcls(it1)
         else if (keyword(1:7) .eq. 'LIGAND ') then
            do k = 1, 40
               list(k) = 0
            end do
            string = record(next:240)
            read (string,*,err=10,end=10)  (list(k),k=1,40)
10          continue
            k = 1
            do while (k .le. 40)
               if (list(k) .eq. 0)  exit
               if (list(k) .gt. 0) then
                  j = list(k)
                  if (j.gt.n .or. nmut.ge.n)  goto 90
                  nmut = nmut + 1
                  imut(nmut) = j
                  mut(j) = .true.
                  type0(nmut) = 0
                  type1(nmut) = type(j)
                  class0(nmut) = 0
                  class1(nmut) = class(j)
                  k = k + 1
               else
                  if (k .eq. 40)  exit
                  if (abs(list(k+1)) .gt. n)  goto 90
                  do j = abs(list(k)), abs(list(k+1))
                     if (nmut .ge. n)  goto 90
                     nmut = nmut + 1
                     imut(nmut) = j
                     mut(j) = .true.
                     type0(nmut) = 0
                     type1(nmut) = type(j)
                     class0(nmut) = 0
                     class1(nmut) = class(j)
                  end do
                  k = k + 2
               end if
            end do
         else if (keyword(1:15) .eq. 'ROTATABLE-BOND ') then
            do k = 1, 40
               list(k) = 0
            end do
            string = record(next:240)
            read (string,*,err=20,end=20)  (list(k),k=1,40)
20          continue
            k = 1
            do while (k .lt. 40)
               if (list(k) .eq. 0)  exit
               if (ntbnd .ge. nbond)  goto 90
               ntbnd = ntbnd + 1
               itbnd(1,ntbnd) = list(k)
               itbnd(2,ntbnd) = list(k+1)
               k = k + 2
            end do
         end if
30       continue
      end do
      goto 100
90    continue
      write (iout,95)  trim(record)
95    format (/,' MUTATE  --  Atom out of Range or Too many',&
      &' Entries in Keyword :',/,1x,a)
      badkey = .true.
100   continue
   end if
!
!     the other ranks of the node wait for the node master: stop them all
!
   call MPI_BCAST(badkey,1,MPI_LOGICAL,0,hostcomm,ierr)
   if (badkey) call fatal_all
   call MPI_BCAST(nmut,1,MPI_INT,0,hostcomm,ierr)
   call MPI_BCAST(lambda,1,MPI_REAL8,0,hostcomm,ierr)
   call MPI_BCAST(elambda,1,MPI_REAL8,0,hostcomm,ierr)
   call MPI_BCAST(vlambda,1,MPI_REAL8,0,hostcomm,ierr)
   call MPI_BCAST(tlambda,1,MPI_REAL8,0,hostcomm,ierr)
   call MPI_BCAST(vcouple,1,MPI_INT,0,hostcomm,ierr)
   call MPI_BCAST(scexp,1,MPI_REAL8,0,hostcomm,ierr)
   call MPI_BCAST(scalpha,1,MPI_REAL8,0,hostcomm,ierr)
   call MPI_BCAST(sck,1,MPI_REAL8,0,hostcomm,ierr)
   call MPI_BCAST(sct,1,MPI_REAL8,0,hostcomm,ierr)
   call MPI_BCAST(scs,1,MPI_REAL8,0,hostcomm,ierr)
   call MPI_BCAST(bvlambda,1,MPI_REAL8,0,hostcomm,ierr)
   call MPI_BCAST(belambda,1,MPI_REAL8,0,hostcomm,ierr)
!
!     scale electrostatic parameter values based on lambda
!
   if (hostrank.eq.0) then
      call altelec
      call alttors(ntbnd,itbnd)
   end if
   call MPI_BARRIER(hostcomm,ierr)
!
!     write the status of the current free energy perturbation step
!
   if (nmut.ne.0 .and. .not.silent .and. rank .eq. 0) then
      write (iout,40)  tlambda
40    format (/,' Free Energy Perturbation :',f15.3,&
      &' Lambda for Torsional Angles')
      write (iout,50)  vlambda
50    format (/,' Free Energy Perturbation :',f15.3,&
      &' Lambda for van der Waals')
      write (iout,60)  elambda
60    format (' Free Energy Perturbation :',f15.3,&
      &' Lambda for Electrostatics')
   end if
!
!     perform deallocation of some local arrays
!
   if (hostrank.eq.0) deallocate (itbnd)
   return
end
!
!     ############################################################
!     ##                                                        ##
!     ##  subroutine alttors  --  mutated torsional parameters  ##
!     ##                                                        ##
!     ############################################################
!
!> @brief Constructs mutated torsional parameters based on the lambda
!> mutation parameter "tlambda".
!>
!> Amplitudes scaled by a previous call are first restored. The torsions
!> whose four atoms are mutated and whose central bond is one of the
!> rotatable bonds are stored in ialtors (unscaled amplitudes in
!> altors_orig), then scaled by scaletors.
!> @param[in] ntbnd number of rotatable bonds
!> @param[in] itbnd atoms of the rotatable bonds (2,ntbnd)
!> @ingroup freeenergy
subroutine alttors (ntbnd,itbnd)
   use inform
   use iounit
   use mutant
   use potent
   use tors
   implicit none
   integer i,j
   integer ia,ib,ic,id
   integer kb,kc
   integer ntbnd
   integer itbnd(2,*)
   real*8 tsave
!
   if (deb_Path) write(iout,*), 'alttors '
!
!     restore the amplitudes scaled by a previous call
!
   if (allocated(ialtors)) then
      tsave = tlambda
      tlambda = 1.0d0
      call scaletors
      tlambda = tsave
      deallocate (ialtors,altors_orig)
   end if
   naltors = 0
!
!     torsions across freely rotatable bonds of the mutated sites
!
   if (.not.use_tors) return
   allocate (ialtors(ntors),altors_orig(6,ntors))
   do i = 1, ntors
      ia = itors(1,i)
      ib = itors(2,i)
      ic = itors(3,i)
      id = itors(4,i)
      if (mut(ia) .and. mut(ib) .and. mut(ic) .and. mut(id)) then
         do j = 1, ntbnd
            kb = itbnd(1,j)
            kc = itbnd(2,j)
            if ((kb.eq.ib .and. kc.eq.ic) .or.&
            &(kb.eq.ic .and. kc.eq.ib)) then
               naltors = naltors + 1
               ialtors(naltors) = i
               altors_orig(1,naltors) = tors1(1,i)
               altors_orig(2,naltors) = tors2(1,i)
               altors_orig(3,naltors) = tors3(1,i)
               altors_orig(4,naltors) = tors4(1,i)
               altors_orig(5,naltors) = tors5(1,i)
               altors_orig(6,naltors) = tors6(1,i)
               exit
            end if
         end do
      end if
   end do
   call scaletors
   return
end
!
!> @brief Sets the amplitudes of the torsions selected by alttors to tlambda
!> times their unscaled values.
!> @ingroup freeenergy
subroutine scaletors
   use mutant
   use tors
   implicit none
   integer k,i
   if (.not.allocated(ialtors)) return
   do k = 1, naltors
      i = ialtors(k)
      tors1(1,i) = altors_orig(1,k) * tlambda
      tors2(1,i) = altors_orig(2,k) * tlambda
      tors3(1,i) = altors_orig(3,k) * tlambda
      tors4(1,i) = altors_orig(4,k) * tlambda
      tors5(1,i) = altors_orig(5,k) * tlambda
      tors6(1,i) = altors_orig(6,k) * tlambda
   end do
   return
end
!
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine altelec  --  mutated electrostatic parameters  ##
!     ##                                                            ##
!     ################################################################
!
!> @brief Constructs the mutated electrostatic parameters based on the
!> lambda mutation parameter elambda.
!>
!> The charges (pchg), multipoles (pole, mono0), charge penetration
!> parameters (pcore, pval), polarizabilities and charge flux parameters
!> (bflx, aflx, abflx) of the mutated sites are set to elambda times their
!> unscaled values, which are kept in the *_orig arrays. The base charges
!> of charge flux (pchg0) are reset to these values (pchg_orig for the
!> unmutated ions), never copied from pchg, which alterchg increments by
!> the charge flux. The charge transfer
!> is not scaled here: the charge transfer energy of the pairs with a
!> mutated site is scaled by elambda.
!> @ingroup freeenergy
subroutine altelec
   use angle
   use bond
   use charge
   use chgpen
   use chgtrn
   use cflux
   use domdec
   use inform
   use iounit
   use mpole
   use mutant
   use polar
   use potent
   implicit none
   integer i,j,k
   integer ia,ib,ic
!
   if (deb_Path) write(iout,*), 'altelec '
!
!     keep the unscaled values of the parameters scaled below
!
   if (use_chgpen .and. .not.allocated(pcore_orig)) then
      allocate (pcore_orig(size(pcore)),pval_orig(size(pval)))
      pcore_orig = pcore
      pval_orig = pval
   end if
   if (use_chgflx .and. .not.allocated(bflx_orig)) then
      allocate (bflx_orig(size(bflx)))
      allocate (aflx_orig(2,size(aflx,2)),abflx_orig(2,size(abflx,2)))
      bflx_orig = bflx
      aflx_orig = aflx
      abflx_orig = abflx
   end if
!
!     set electrostatic parameters for partial charge models
!
   if (use_charge) then
      do i = 1, nion
         k = iion(i)
         if (mut(k)) then
!               pchg(i) = pchg(i) * elambda
            pchg(i) = pchg_orig(i) * elambda
            pchg0(i) = pchg(i)
         else
!
!     the base charge of charge flux is the unperturbed charge, not
!     pchg, which alterchg has incremented by the charge flux
!
            pchg0(i) = pchg_orig(i)
         end if
      end do
   end if
!
!     set electrostatic parameters for polarizable multipole models
!
   if (use_mpole.or.use_polar) then
      do i = 1, npole
         k = ipole(i)
         if (mut(k)) then
            do j = 1, 13
!                  pole(j,i) = pole(j,i) * elambda
               pole(j,i) = pole_orig(j,i) * elambda
            end do
            mono0(i) = pole(1,i)
            if (use_chgpen) then
               pcore(i) = pcore_orig(i) * elambda
               pval(i) = pval_orig(i) * elambda
               pval0(i) = pval(i)
            end if
         end if
      end do
   end if

   if (use_polar) then
      do i = 1, npole
         k = ipole(i)
         if (mut(k)) then
!               polarity(i) = polarity(i) * elambda
            polarity(i) = polarity_orig(i) * elambda
         end if
      end do
   end if
!
!     the charge transfer is not scaled here: the charge transfer energy
!     of the pairs with a mutated site is scaled by elambda
!
!
!     set scaled parameters for bond stretch charge flux
!
   if (use_chgflx) then
      do i = 1, nbond
         ia = ibnd(1,i)
         ib = ibnd(2,i)
         if (mut(ia) .and. mut(ib)) then
            bflx(i) = bflx_orig(i) * elambda
         end if
      end do
   end if
!
!     set scaled parameters for angle bend charge flux
!
   if (use_chgflx) then
      do i = 1, nangle
         ia = iang(1,i)
         ib = iang(2,i)
         ic = iang(3,i)
         if (mut(ia) .and. mut(ib) .and. mut(ic)) then
            aflx(1,i) = aflx_orig(1,i) * elambda
            aflx(2,i) = aflx_orig(2,i) * elambda
            abflx(1,i) = abflx_orig(1,i) * elambda
            abflx(2,i) = abflx_orig(2,i) * elambda
         end if
      end do
   end if

   return
end
!
!> @brief Lambda dynamics initialization: reads the interval bounds
!> BOUND-VDW-LAMBDA and BOUND-ELE-LAMBDA (bounds set from Python take
!> precedence), then calls def_lambdadyn.
!> @param[in] rank_ MPI rank of the calling process
!> @ingroup freeenergy
subroutine def_lambdadyn_init(rank_)
   use inform
   use iounit
   use keys
   use mutant
   use pyoverride, only: apply_python_lambda_bounds
   implicit none
   integer,intent(in) :: rank_
   integer i,next
   character*20 keyword
   character*240 record
   character*240 string
!
   if (deb_Path) write(iout,*), 'def_lambdadyn_init '
!
   bvlambda = 0.5d0
   belambda = 0.5d0
!
!     search keywords for lambda dynamics options
!
   do i = 1, nkey
      next = 1
      record = keyline(i)
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:17) .eq. 'BOUND-VDW-LAMBDA ') then
         string = record(next:240)
         read (string,*,err=20)  bvlambda
         write(iout,30) bvlambda
30       format('Intervall bound for lambda_vdw is  ', F15.3)
      else if (keyword(1:17) .eq. 'BOUND-ELE-LAMBDA ') then
         string = record(next:240)
         read (string,*,err=20)  belambda
         write(iout,40) belambda
40       format('Intervall bound for lambda_elec is  ', F15.3)
      end if
20    continue
   end do
   call apply_python_lambda_bounds
   call def_lambdadyn(rank_)
   return
end

!
!     #############################################################################
!     ##                                                                         ##
!     ##  subroutine def_lambdadyn -- state weighting values for van der Waals   ##
!     ##                              and electrostatic interactions             ##
!     ##                                                                         ##
!     #############################################################################
!
!> @brief Constructs the state weighting values vlambda and elambda for the
!> van der Waals and electrostatic interactions respectively, defining them
!> as functions of the generic state weighting value lambda.
!>
!> vlambda grows linearly from 0 to 1 for lambda in [0,bvlambda] and
!> elambda from 0 to 1 for lambda in [belambda,1]; their derivatives with
!> respect to lambda are stored in dlambdavlambda and dlambdaelambda. The
!> bounds are checked on rank 0: \f$ 0 < b_v \le 1 \f$, \f$ 0 \le b_e < 1 \f$
!> and \f$ b_e \le b_v \f$, with \f$ b_v \f$ = bvlambda and \f$ b_e \f$ = belambda.
!> The electrostatic parameters are then rescaled
!> by the node master (altelec) and the processes of hostcomm synchronized.
!> With OSRW, the second derivatives with respect to lambda are zeroed.
!> @param[in] rank_ MPI rank of the calling process
!> @ingroup freeenergy
subroutine def_lambdadyn(rank_)
   use atmtyp
   use atoms
   use domdec
   use deriv
   use keys
   use inform
   use iounit
   use mutant
   use mpi
   use potent
   implicit none
   integer,intent(in) :: rank_
   integer ierr
!
   if (deb_Path) write(iout,*), 'def_lambdadyn '
!

!     checks if the intervall bounds for vlambda and elambda are consistent
   if (rank_.eq.0) then
      if ( bvlambda .le. 0.0d0 .OR. bvlambda .gt. 1.0d0 ) then
         write(iout,*) 'Intervall bound for vlambda must be between 0 ',&
         &'and 1'
         call fatal
      else if ( belambda .lt. 0.0d0 .OR. belambda .ge. 1.0d0 ) then
         write(iout,*) 'Intervall bound for elambda must be between 0 ',&
         &'and 1'
         call fatal
      end if

      if (bvlambda.eq.0.0d0) then
10       format('Forbidden value of bvlambda: ',F15.3)
         call fatal
      end if
      if (belambda.eq.1.0d0) then
15       format('Forbidden value of belambda: ',F15.3)
         call fatal
      end if

      if (bvlambda .lt. belambda ) then
         write(iout,*) 'Intervall bound for vlambda cannot be ',&
         &'less than the intervall bound for elambda'
         call fatal
      end if
   end if

   if (lambda.lt.0.0d0) then
      vlambda = 0.0d0
      dlambdavlambda = 0.0d0
      elambda = 0.0d0
      dlambdaelambda = 0.0d0
   else if (lambda.lt.belambda) then
      vlambda = lambda/bvlambda
      dlambdavlambda = 1.0d0 / bvlambda
      elambda = 0.0d0
      dlambdaelambda = 0.0d0
   else if (lambda.lt.bvlambda) then
      vlambda = lambda / bvlambda
      dlambdavlambda = 1.0d0/bvlambda
      elambda = (1.0d0/(1-belambda))*lambda - belambda/(1-belambda)
      dlambdaelambda = 1.0d0/(1-belambda)
   else if (lambda.lt.1.0d0) then
      vlambda = 1.0d0
      dlambdavlambda = 0.0d0
      elambda = (1.0d0/(1-belambda)) * lambda - belambda/(1-belambda)
      dlambdaelambda = 1.0d0/(1-belambda)
   else
      vlambda = 1.0d0
      dlambdavlambda = 0.0d0
      elambda = 1.0d0
      dlambdaelambda = 0.0d0
   end if

   if ((rank_.eq.0).and.(verbose)) then
      write(iout,20) vlambda, dlambdavlambda
20    format('Value of vlambda is ', F15.3,&
      &' Value of dlambdavlambda is ',F15.3)
      write(iout,25) elambda, dlambdaelambda
25    format('Value of elambda is ', F15.3,&
      &' Value of dlambdaelambda is ',F15.3)
   end if
   if (hostrank.eq.0) call altelec
   call MPI_BARRIER(hostcomm,ierr)
!     Initialising double derivatives in case of OSRW
   if (use_OSRW) then
      d2edlambda2 = 0.0d0
      d2edlambdae2 = 0.0d0
      d2edlambdav2 = 0.0d0
   end if
   return
end
!
!> @brief Frees the MPI-3 shared memory windows of the mutation arrays
!> (imut, mut, type0, type1, class0, class1).
!>
!> Collective over the node communicator hostcomm.
!> @ingroup parallel
subroutine dealloc_shared_mutate
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use mutant
   use mpi
   implicit none
   INTEGER(KIND=MPI_ADDRESS_KIND) :: windowsize
   INTEGER :: disp_unit,ierr
   TYPE(C_PTR) :: baseptr
!
   if (associated(imut)) then
      CALL MPI_Win_shared_query(winimut, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winimut,ierr)
   end if
   if (associated(mut)) then
      CALL MPI_Win_shared_query(winmut, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winmut,ierr)
   end if
   if (associated(type0)) then
      CALL MPI_Win_shared_query(wintype0, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(wintype0,ierr)
   end if
   if (associated(type1)) then
      CALL MPI_Win_shared_query(wintype1, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(wintype1,ierr)
   end if
   if (associated(class0)) then
      CALL MPI_Win_shared_query(winclass0, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winclass0,ierr)
   end if
   if (associated(class1)) then
      CALL MPI_Win_shared_query(winclass1, 0, windowsize, disp_unit,&
      &baseptr, ierr)
      CALL MPI_Win_free(winclass1,ierr)
   end if
   return
end
!
!> @brief Allocates the mutation arrays (imut, mut, type0, type1, class0,
!> class1) as MPI-3 shared memory windows of the node.
!>
!> The memory belongs to the node master (hostrank 0) and the other
!> processes of hostcomm point to it; collective over hostcomm.
!> @ingroup parallel
subroutine alloc_shared_mutate
   USE, INTRINSIC :: ISO_C_BINDING, ONLY : C_PTR, C_F_POINTER
   use atoms
   use domdec
   use mutant
   use mpi
   implicit none
   INTEGER(KIND=MPI_ADDRESS_KIND) :: windowsize
   INTEGER :: disp_unit,ierr
   TYPE(C_PTR) :: baseptr
   integer :: arrayshape(1)
!
!     imut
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
   &hostcomm, baseptr, winimut, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winimut, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,imut,arrayshape)
!
!     mut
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
   &hostcomm, baseptr, winmut, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winmut, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,mut,arrayshape)
!
!     type0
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
   &hostcomm, baseptr, wintype0, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(wintype0, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,type0,arrayshape)
!
!     type1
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
   &hostcomm, baseptr, wintype1, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(wintype1, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,type1,arrayshape)
!
!     class0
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
   &hostcomm, baseptr, winclass0, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winclass0, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,class0,arrayshape)
!
!     class1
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
   &hostcomm, baseptr, winclass1, ierr)
   if (hostrank /= 0) then
      CALL MPI_Win_shared_query(winclass1, 0, windowsize, disp_unit,&
      &baseptr, ierr)
   end if
!
!    association with fortran pointer
!
   CALL C_F_POINTER(baseptr,class1,arrayshape)
   return
end
