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
!
!     "mutate" constructs the hybrid hamiltonian for a specified
!     initial state, final state and mutation parameter "lambda"
!
!
#include "tinker_macro.h"
subroutine mutate
   use atmtyp, only: class
   use atoms, only: n,type
   use bond, only: nbond
   use domdec, only: hostrank,nproc,rank
   use parallel, only: get_host_comm
   use config, only: count_key_records,fetch_key_record
   use inform, only: deb_Path,silent
   use iounit, only: iout
   use katoms, only: atmcls
   use mutant, only: belambda,bvlambda,class0,class1,elambda,imut,&
      &lambda,mut,mutInt,nmut,scalpha,scexp,sck,scs,sct,tlambda,type0,type1,&
      &vcouple,vlambda
   use mpi
   use potent
   use status, only: failed,status_t
   use tinheader, only: ti_p
   implicit none
   integer i,j,k,ihyb
   integer it0,it1,next
   integer ntbnd
   integer list(40)
   integer ierr
   integer, allocatable :: itbnd(:,:)
   logical has_lambda
   character*20 keyword
   character*240 record
   character*240 string
   type(status_t) key_status
!
!     allocate arrays
!
   if (deb_Path) write(*,*) 'mutate'
   call alloc_shared_mutate
!
!     set defaults for lambda and soft core vdw parameters
!
   lambda  = 1.0_ti_p
   tlambda = 1.0_ti_p
   vlambda = 1.0_ti_p
   elambda = 1.0_ti_p
   scexp   = 2.0_ti_p
   scalpha = 0.3_ti_p
   sck     = 6.0_ti_p
   sct     = 1.0_ti_p
   scs     = 2.0_ti_p
   vcouple = 0
   has_lambda = .false.
!
!     perform dynamic allocation of some local arrays
!
   allocate (itbnd(2,nbond))
!
!     zero number of hybrid atoms, hybrid atom list and mutated torsions
!
   nmut = 0
   do i = 1, n
      mut(i) = .false.
      mutInt(i) = 0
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
   do i = 1, count_key_records()
      next = 1
      call fetch_key_record (i,record,key_status)
      if (failed(key_status)) then
         write (0,'(/,a)') trim(key_status%message)
         call fatal
      end if
      call gettext (record,keyword,next)
      call upcase (keyword)
      if (keyword(1:7) .eq. 'LAMBDA ') then
         string = record(next:240)
         read (string,*,err=30)  lambda
         has_lambda = .true.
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
35       format('Intervall bound for lambda_vdw is  ', F15.3)
      else if (keyword(1:17) .eq. 'BOUND-ELE-LAMBDA ') then
         string = record(next:240)
         read (string,*,err=30)  belambda
         if (rank.eq.0) write(iout,45) belambda
45       format('Intervall bound for lambda_elec is  ', F15.3)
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
      else if (keyword(1:10) .eq. 'LAMBDADYN ') then
         use_lambdadyn = .true.
      else if (keyword(1:15) .eq. 'VDW-ANNIHILATE ') then
         vcouple = 1
      else if (keyword(1:7) .eq. 'MUTATE ') then
         string = record(next:240)
         read (string,*,err=30)  ihyb,it0,it1
         nmut = nmut + 1
         imut(nmut) = ihyb
         mut(ihyb) = .true.
         mutInt(ihyb) = 1
         type0(nmut) = it0
         type1(nmut) = it1
         class0(nmut) = atmcls(it0)
         class1(nmut) = atmcls(it1)
      else if (keyword(1:7) .eq. 'LIGAND ') then
         string = record(next:240)
         read (string,*,err=10,end=10)  (list(k),k=1,40)
10       continue
         k = 1
         do while (list(k) .ne. 0)
            if (list(k) .gt. 0) then
               j = list(k)
               nmut = nmut + 1
               imut(nmut) = j
               mut(j) = .true.
               mutInt(j) = 1
               type0(nmut) = 0
               type1(nmut) = type(j)
               class0(nmut) = 0
               class1(nmut) = class(j)
               k = k + 1
            else
               do j = abs(list(k)), abs(list(k+1))
                  nmut = nmut + 1
                  imut(nmut) = j
                  mut(j) = .true.
                  mutInt(j) = 1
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
20       continue
         k = 1
         do while (list(k) .ne. 0)
            ntbnd = ntbnd + 1
            itbnd(1,ntbnd) = list(k)
            itbnd(2,ntbnd) = list(k+1)
            k = k + 2
         end do
      end if
30    continue
   end do
!
!     component lambdas from lambda with LAMBDA or LAMBDADYN, else those of
!     VDW-LAMBDA and ELE-LAMBDA (as the CPU code)
!
   call read_lambda_bounds
   if (use_lambdadyn .or. has_lambda) call def_lambdadyn
   if (nproc.gt.1) then
      call MPI_BCAST(nmut,1,MPI_INT,0,get_host_comm(),ierr)
      call MPI_BCAST(lambda,1,MPI_TPREC,0,get_host_comm(),ierr)
      call MPI_BCAST(elambda,1,MPI_TPREC,0,get_host_comm(),ierr)
      call MPI_BCAST(vlambda,1,MPI_TPREC,0,get_host_comm(),ierr)
      call MPI_BCAST(tlambda,1,MPI_TPREC,0,get_host_comm(),ierr)
      call MPI_BCAST(vcouple,1,MPI_INT,0,get_host_comm(),ierr)
      call MPI_BCAST(scexp,1,MPI_TPREC,0,get_host_comm(),ierr)
      call MPI_BCAST(scalpha,1,MPI_TPREC,0,get_host_comm(),ierr)
      call MPI_BCAST(sck,1,MPI_TPREC,0,get_host_comm(),ierr)
      call MPI_BCAST(sct,1,MPI_TPREC,0,get_host_comm(),ierr)
      call MPI_BCAST(scs,1,MPI_TPREC,0,get_host_comm(),ierr)
   end if
!
!     keep the unscaled charge penetration, charge transfer and charge
!     flux parameters, from which lambda dynamics scales them; every
!     process copies them before the host rank scales the shared arrays
!
   if (use_lambdadyn) then
      call save_orig_hippo
      if (nproc.gt.1) call MPI_BARRIER(get_host_comm(),ierr)
   end if
!
!     scale electrostatic and torsion parameter values based on lambda
!
   if (elambda.ge.0.0_ti_p .and. elambda.lt.1.0_ti_p)  then
      if (use_lambdadyn) then
         call altelec(3)
      else
         call altelec_definitive
      end if
   end if
   if (hostrank.eq.0) then
      if (tlambda.ge.0.0_ti_p .and. tlambda.lt.1.0_ti_p) then
         if (ntbnd.ne.0) call alttors(ntbnd,itbnd)
      end if
   end if
   if (nproc.gt.1) call MPI_BARRIER(get_host_comm(),ierr)
! update from altelec call
   call upload_device_mutate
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
   deallocate (itbnd)
end
!
!     ############################################################
!     ##                                                        ##
!     ##  subroutine alttors  --  mutated torsional parameters  ##
!     ##                                                        ##
!     ############################################################
!
!
!     "alttors" constructs mutated torsional parameters based
!     on the lambda mutation parameter "tlambda"
!
!
subroutine alttors (ntbnd,itbnd)
   use mutant, only: mut,tlambda
   use potent, only: use_tors
   use tors, only: itors,ntors,tors1,tors2,tors3,tors4,tors5,tors6
   implicit none
   integer i,j
   integer ia,ib,ic,id
   integer kb,kc
   integer ntbnd
   integer itbnd(2,*)
!
!
!     set torsional parameters across freely rotatable bonds
!
   if (use_tors) then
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
                  tors1(1,i) = tors1(1,i) * tlambda
                  tors2(1,i) = tors2(1,i) * tlambda
                  tors3(1,i) = tors3(1,i) * tlambda
                  tors4(1,i) = tors4(1,i) * tlambda
                  tors5(1,i) = tors5(1,i) * tlambda
                  tors6(1,i) = tors6(1,i) * tlambda
               end if
            end do
         end if
      end do
   end if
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
!
!     "altelec" constructs the mutated electrostatic parameters
!     based on the lambda mutation parameter "elmd"
!
!
subroutine save_orig_hippo
   use cflux, only: abflx,aflx,bflx
   use chgpen, only: pcore,pval
   use mutant, only: pcore_orig,pval_orig,bflx_orig,aflx_orig,abflx_orig
   use potent, only: use_chgflx,use_chgpen
   implicit none
   if (use_chgpen .and. .not.allocated(pcore_orig)) then
      allocate (pcore_orig(size(pcore)),pval_orig(size(pval)))
      pcore_orig = pcore
      pval_orig = pval
!$acc enter data copyin(pcore_orig,pval_orig)
   end if
   if (use_chgflx .and. .not.allocated(bflx_orig)) then
      allocate (bflx_orig(size(bflx)))
      allocate (aflx_orig(2,size(aflx,2)),abflx_orig(2,size(abflx,2)))
      bflx_orig = bflx
      aflx_orig = aflx
      abflx_orig = abflx
!$acc enter data copyin(bflx_orig,aflx_orig,abflx_orig)
   end if
end subroutine
!
subroutine altchg(option)
   use angle, only: iang,nangle
   use bond, only: ibnd,nbond
   use cflux, only: abflx,aflx,bflx
   use domdec, only: hostrank
   use mpole, only: ipole,npole
   use mutant, only: elambda,mut,bflx_orig,aflx_orig,abflx_orig
   use potent, only: use_chgflx
   implicit none
   integer ,intent(in):: option
   integer i,j,k,ierr
   integer ia,ib,ic
   enum, bind(c)
      enumerator hrank0,transfert
   end enum

   if (btest(option,hrank0).and.hostrank.ne.0) return
!
!     the charge transfer parameters are not scaled: the pair energies
!     of the mutated sites are multiplied by elambda in duo_chgtrn
!
!
!     set scaled parameters for bond stretch charge flux
!
   if (use_chgflx) then
      if (btest(option,transfert)) then
      end if
      if (allocated(bflx_orig)) then
!$acc parallel loop default(present) present(bflx_orig) async
         do i = 1, nbond
            ia = ibnd(1,i)
            ib = ibnd(2,i)
            if (mut(ia) .and. mut(ib)) bflx(i) = bflx_orig(i) * elambda
         end do
      else
!$acc parallel loop default(present) async
         do i = 1, nbond
            ia = ibnd(1,i)
            ib = ibnd(2,i)
            if (mut(ia) .and. mut(ib)) bflx(i) = bflx(i) * elambda
         end do
      end if
      if (btest(option,transfert)) then
!$acc update host(bflx) async
      end if
   end if
!
!     set scaled parameters for angle bend charge flux
!
   if (use_chgflx) then
      if (btest(option,transfert)) then
      end if
      if (allocated(aflx_orig)) then
!$acc parallel loop default(present) present(aflx_orig,abflx_orig) async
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
      else
!$acc parallel loop default(present) async
         do i = 1, nangle
            ia = iang(1,i)
            ib = iang(2,i)
            ic = iang(3,i)
            if (mut(ia) .and. mut(ib) .and. mut(ic)) then
               aflx(1,i) = aflx(1,i) * elambda
               aflx(2,i) = aflx(2,i) * elambda
               abflx(1,i) = abflx(1,i) * elambda
               abflx(2,i) = abflx(2,i) * elambda
            end if
         end do
      end if
      if (btest(option,transfert)) then
!$acc update host(aflx,abflx) async
      end if
   end if
end subroutine
!
!     altered original state of elec entities
!
subroutine altelec_definitive
   use charge, only: iion,nion,pchg,pchg0
   use chgpen, only: pcore,pval,pval0
   use domdec, only: hostrank
   use parallel, only: get_host_comm
   use inform, only: deb_Path
   use mpole, only: ipole,mono0,npole,pole
   use mpi
   use mutant, only: elambda,mut,mutInt
   use polar, only: polarity
   use potent, only: use_charge,use_chgpen,use_mpole,use_polar
   implicit none
   integer i,j,k,ierr
!
   if (hostrank.eq.0) then
      if (deb_Path) write(*,'(3x,A)') "altelec_definitive"
!
!     set electrostatic parameters for partial charge models
!
      if (use_charge) then
         do i = 1, nion
            k = iion(i)
            if (mut(k)) then
               pchg(i) = pchg(i) * elambda
            end if
            pchg0(i) = pchg(i)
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
                  pole(j,i) = pole(j,i) * elambda
               end do
               mono0(i) = pole(1,i)
               if (use_chgpen) then
                  pcore(i) = pcore(i) * elambda
                  pval(i) = pval(i) * elambda
                  pval0(i) = pval(i)
               end if
            end if
         end do
      end if

      if (use_polar) then
         do i = 1, npole
            k = ipole(i)
            if (mut(k)) then
               polarity(i) = polarity(i) * elambda
            end if
         end do
      end if

!$acc update device(mut,mutInt)
      call altchg(3)

   end if
   call MPI_BARRIER(get_host_comm(),ierr)
end
!
!     altered a copy of elec entities
!
subroutine altelec(option)
   use charge, only: iion,nion,pchg,pchg_orig
   use chgpen, only: pcore,pval,pval0
   use mutant, only: pcore_orig,pval_orig
   use domdec, only: hostrank,nproc
   use parallel, only: get_host_comm
   use inform, only: deb_Path
   use mpole, only: ipole,mono0,npole,pole,pole_orig
   use mpi
   use mutant, only: elambda,mut
   use polar, only: polarity,polarity_orig
   use potent, only: use_charge,use_chgpen,use_lambdadyn,use_mpole,use_polar
   implicit none
   integer,intent(in):: option
   integer i,j,k,ierr
   enum, bind(C)
      enumerator hrank0,transfert
   end enum
!
   if ((btest(option,hrank0).and.hostrank.ne.0).or..not.use_lambdadyn) goto 20
   if (deb_Path) write(*,'(3x,A,I4)') "altelec",option
!
!     set electrostatic parameters for partial charge models
!
   if (use_charge) then
      if (btest(option,transfert)) then
!$acc update device(mut) async
      end if
!$acc parallel loop async default(present)
      do i = 1, nion
         k = iion(i)
         if (mut(k)) then
            pchg(i) = pchg_orig(i) * elambda
         end if
      end do
      if (btest(option,transfert)) then
!$acc update host(pchg) async
      end if
   end if
!
!     set electrostatic parameters for polarizable multipole models
!
   if (use_mpole.or.use_polar) then
      if (btest(option,transfert)) then
!$acc update device(mut) async
      end if
!$acc parallel loop gang vector async &
!$acc         present(pole,pole_orig,mono0)
      do i = 1, npole
         k = ipole(i)
         if (mut(k)) then
!$acc loop seq
            do j = 1, 13
               pole(j,i) = pole_orig(j,i) * elambda
            end do
            mono0(i) = pole(1,i)
         end if
      end do
      if (use_chgpen) then
!$acc parallel loop gang vector async default(present) &
!$acc         present(pcore,pval,pval0,pcore_orig,pval_orig)
         do i = 1, npole
            k = ipole(i)
            if (mut(k)) then
               pcore(i) = pcore_orig(i) * elambda
               pval(i) = pval_orig(i) * elambda
               pval0(i) = pval(i)
            end if
         end do
      end if
      if (btest(option,transfert)) then
!$acc update host(pole,mono0,pcore,pval,pval0) async
      end if
   end if

   if (use_polar) then
      if (btest(option,transfert)) then
!$acc update device(mut) async
      end if
!$acc parallel loop gang vector async default(present)
      do i = 1, npole
         k = ipole(i)
         if (mut(k)) then
            polarity(i) = polarity_orig(i) * elambda
         end if
      end do
      if (btest(option,transfert)) then
!$acc update host(polarity) async
      end if
   end if

   call altchg(option)

20 continue
   if (nproc.gt.1) call MPI_BARRIER(get_host_comm(),ierr)
end
!
!     subroutine def_lambdadyn_init: lambda dynamics initialization
!
subroutine def_lambdadyn_init
   implicit none
   call read_lambda_bounds
   call def_lambdadyn
end
!
!     subroutine read_lambda_bounds: interval bounds of vlambda and elambda
!     (defaults and keywords)
!
subroutine read_lambda_bounds
   use config, only: count_key_records,fetch_key_record
   use iounit, only: iout
   use mutant, only: belambda,bvlambda
   use status, only: failed,status_t
   use tinheader, only: ti_p
   implicit none
   integer i,next
   character*20 keyword
   character*240 record
   character*240 string
   type(status_t) key_status
!
   bvlambda = 0.5_ti_p
   belambda = 0.5_ti_p
!
!     search keywords for lambda dynamics options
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
end
!
!     #############################################################################
!     ##                                                                         ##
!     ##  subroutine def_lambdadyn -- state weighting values for van der Waals   ##
!     ##                              and electrostatic interactions             ##
!     ##                                                                         ##
!     #############################################################################
!
!     "def_lambdadyn" constructs the state weighting values vlambda and elambda for
!     the van der Waals and electrostatic interactions respectively, defining them
!     as functions of the generic state weighting value lambda
!
!
subroutine def_lambdadyn
   use domdec, only: nproc,nproctot,rank,ranktot
   use deriv, only: d2edlambda2,d2edlambdae2,d2edlambdav2,&
      &dlambdaelambda,dlambdavlambda
   use inform, only: app_id,iprint,pimd_a,verbose
   use iounit, only: iout
   use mpi
   use moldyn, only: step_c
   use mutant, only: belambda,bvlambda,elambda,lambda,nmut,tlambda,vlambda
   use potent, only: use_OSRW,use_lambdadyn
   use tinheader, only: ti_p
   implicit none
   integer ierr
   logical disp
   integer rank_,nproc_

      if (app_id == pimd_a) then
        rank_ = ranktot
        nproc_ = nproctot
      else
        rank_ = rank
        nproc_ = nproc
      end if

!     checks if the intervall bounds for vlambda and elambda are consistent
   if (rank_.eq.0) then
      if ( bvlambda .le. 0.0 .OR. bvlambda .gt. 1.0 ) then
         write(iout,*) 'Intervall bound for vlambda must be between 0 ',&
            &'and 1'
         call fatal
      else if ( belambda .lt. 0.0 .OR. belambda .ge. 1.0 ) then
         write(iout,*) 'Intervall bound for elambda must be between 0 ',&
            &'and 1'
         call fatal
      end if

      if (bvlambda.eq.0.0) then
10       format('Forbidden value of bvlambda: ',F15.3)
         call fatal
      end if
      if (belambda.eq.1.0) then
15       format('Forbidden value of belambda: ',F15.3)
         call fatal
      end if

      if (bvlambda .lt. belambda ) then
         write(iout,*) 'Intervall bound for vlambda cannot be ',&
            &'less than the intervall bound for elambda'
         call fatal
      end if
   end if

   if (lambda.lt.0.0) then
      vlambda = 0.0
      dlambdavlambda = 0.0
      elambda = 0.0
      dlambdaelambda = 0.0
   else if (lambda.lt.belambda) then
      vlambda = lambda/bvlambda
      dlambdavlambda = 1.0 / bvlambda
      elambda = 0.0
      dlambdaelambda = 0.0
   else if (lambda.lt.bvlambda) then
      vlambda = lambda / bvlambda
      dlambdavlambda = 1.0/bvlambda
      elambda = (1.0/(1-belambda))*lambda - belambda/(1-belambda)
      dlambdaelambda = 1.0/(1-belambda)
   else if (lambda.lt.1.0) then
      vlambda = 1.0
      dlambdavlambda = 0.0
      elambda = (1.0/(1-belambda)) * lambda - belambda/(1-belambda)
      dlambdaelambda = 1.0/(1-belambda)
   else
      vlambda = 1.0
      dlambdavlambda = 0.0
      elambda = 1.0
      dlambdaelambda = 0.0
   end if

#if (TINKER_SINGLE_PREC + TINKER_MIXED_PREC)
   disp = rank_.eq.0.and.verbose.and.mod(step_c,max(100,iprint)/100).eq.0
#else
   disp = rank_.eq.0.and.verbose
#endif
   if (disp.and.nmut.ne.0) then
      write(iout,20) vlambda, dlambdavlambda
20    format('Values of vlambda/dlambdavlambda are ', 2F15.3)
      write(iout,25) elambda, dlambdaelambda
25    format('Values of elambda/dlambdaelambda are ', 2F15.3)
   end if
#ifdef _OPENACC
   call altelec(0)
#else
   call altelec(1)
#endif
!     Initialising double derivatives in case of OSRW
   if (use_OSRW) then
      d2edlambda2  = 0.0
      d2edlambdae2 = 0.0
      d2edlambdav2 = 0.0
   end if
end

subroutine upload_device_mutate
   use charge, only: pchg,pchg0
   use cflux, only: abflx,aflx,bflx
   use chgpen, only: pcore,pval,pval0
   use chgtrn, only: chgct
   use inform, only: deb_Path
   use mpole, only: mono0,pole
   use mutant, only: mut,mutInt,normalize_vcouple,vcouple
   use polar, only: polarity
   use potent, only: use_charge,use_chgflx,use_chgtrn,use_mpole,use_polar,use_tors,use_vdw
   use tors, only: tors1,tors2,tors3,tors4,tors5,tors6
#ifdef _OPENACC
#endif
   implicit none
#ifdef _OPENACC
   logical invalid_vcouple
12 format(2x,'upload_device_mutate')
   if(deb_Path) print 12
#endif
!$acc update device(mut,mutInt) async

   if (use_vdw) then
#ifdef _OPENACC
   call normalize_vcouple(vcouple,invalid_vcouple)
#endif
   end if
   if (use_charge) then
!$acc update device(pchg,pchg0) async
   end if
   if (use_chgtrn) then
!$acc update device(chgct,pcore,pval,pval0) async
   end if
   if (use_chgflx) then
!$acc update device(bflx,aflx,abflx) async
   end if
   if (use_mpole.or.use_polar) then
!$acc update device(pole,mono0) async
   end if
   if (use_polar) then
!$acc update device(polarity) async
   end if
   if (use_tors) then
!$acc update device(tors1,tors2,tors3,tors4,tors5,tors6) async
   end if
end subroutine

subroutine dealloc_shared_mutate
   use inform, only: deb_Path
   use mutant, only: class0,class1,imut,mut,mutInt,type0,type1,winclass0,&
      &winclass1,winimut,winmut,winmutInt,wintype0,wintype1
   use tinMemory, only: mhostacc,shmem_request
   implicit none

12 format(2x,'dealloc_shared_mutate')
   if (deb_Path) print 12

   call shmem_request(imut,  winimut,  [0])
   !TODO Remove mut from device
   call shmem_request(mut,   winmut,   [0], config=mhostacc)
   call shmem_request(mutInt,winmutInt,[0], config=mhostacc)
   call shmem_request(type0, wintype0, [0])
   call shmem_request(type1, wintype1, [0])
   call shmem_request(class0,winclass0,[0])
   call shmem_request(class1,winclass1,[0])
end subroutine
!
!     subroutine alloc_shared_mutate : allocate shared memory pointers for mutate
!     parameter arrays
!
subroutine alloc_shared_mutate
   use atoms, only: n
   use mutant, only: class0,class1,imut,mut,mutInt,type0,type1,winclass0,&
      &winclass1,winimut,winmut,winmutInt,wintype0,wintype1
   use tinMemory, only: mhostacc,shmem_request
   implicit none
!
   if (associated(imut).and.n.eq.size(imut)) return

   call shmem_request(imut  ,winimut,  [n])
   !TODO Remove mut from device
   call shmem_request(mut   ,winmut,   [n], config=mhostacc)
   call shmem_request(mutInt,winmutInt,[n], config=mhostacc)
   call shmem_request(type0 ,wintype0, [n])
   call shmem_request(type1 ,wintype1, [n])
   call shmem_request(class0,winclass0,[n])
   call shmem_request(class1,winclass1,[n])
end
