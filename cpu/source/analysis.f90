!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine analysis  --  energy components and analysis  ##
!     ##                                                           ##
!     ###############################################################
!
!> @file analysis.f90
!> @brief Energy analysis: energy components, partition among atoms and molecular dipoles.
!
!> @brief Calls the series of routines needed to calculate the potential
!> energy and perform energy partitioning analysis in terms of type of
!> interaction or atom number.
!>
!> (Re)allocates the per-atom partition arrays (aeb, aea, ..., aesum, size
!> nbloc), calls the analysis version (suffix 3) of every active energy term
!> (and the QM/MM hook), then reduces the energy components and the numbers of
!> interactions onto rank 0 of COMM_TINKER. Collective over COMM_TINKER; the
!> totals (esum, energy) are meaningful on rank 0 only. Stops with fatal if
!> the total energy is NaN.
!> @param[out] energy total potential energy (kcal/mol), on rank 0
!> @ingroup optimization
subroutine analysis (energy)
   use action
   use analyz
   use domdec
   use energi
   use inform
   use iounit
   use inter
   use potent
   use qmmm, only: use_qmmm_hook
   use vdwpot
   use mpi
   implicit none
   integer ierr
   real*8 energy
   logical isnan
!
   if (deb_Path) write(iout,*), 'analysis '
!
!
!     allocate arrays
!
   if (allocated(aec)) deallocate (aec)
   allocate (aec(nbloc))
   if (allocated(aem)) deallocate (aem)
   allocate (aem(nbloc))
   if (allocated(aep)) deallocate (aep)
   allocate (aep(nbloc))
   if (allocated(aev)) deallocate (aev)
   allocate (aev(nbloc))
   if (allocated(aer)) deallocate (aer)
   allocate (aer(nbloc))
   if (allocated(aedsp)) deallocate (aedsp)
   allocate (aedsp(nbloc))
   if (allocated(aect)) deallocate (aect)
   allocate (aect(nbloc))
   if (allocated(aeb)) deallocate (aeb)
   allocate (aeb(nbloc))
   if (allocated(aea)) deallocate (aea)
   allocate (aea(nbloc))
   if (allocated(aeba)) deallocate (aeba)
   allocate (aeba(nbloc))
   if (allocated(aub)) deallocate (aub)
   allocate (aub(nbloc))
   if (allocated(aeaa)) deallocate (aeaa)
   allocate (aeaa(nbloc))
   if (allocated(aeopb)) deallocate (aeopb)
   allocate (aeopb(nbloc))
   if (allocated(aeopd)) deallocate (aeopd)
   allocate (aeopd(nbloc))
   if (allocated(aeid)) deallocate (aeid)
   allocate (aeid(nbloc))
   if (allocated(aeit)) deallocate (aeit)
   allocate (aeit(nbloc))
   if (allocated(aet)) deallocate (aet)
   allocate (aet(nbloc))
   if (allocated(aept)) deallocate (aept)
   allocate (aept(nbloc))
   if (allocated(aeat)) deallocate (aeat)
   allocate (aeat(nbloc))
   if (allocated(aebt)) deallocate (aebt)
   allocate (aebt(nbloc))
   if (allocated(aett)) deallocate (aett)
   allocate (aett(nbloc))
   if (allocated(aeg)) deallocate (aeg)
   allocate (aeg(nbloc))
   if (allocated(aex)) deallocate (aex)
   allocate (aex(nbloc))
   if (allocated(aesum)) deallocate (aesum)
   allocate (aesum(nbloc))
!
!     zero out each of the potential energy components
!
   ec = 0.0d0
   em = 0.0d0
   ep = 0.0d0
   eb = 0.0d0
   ev = 0.0d0
   er = 0.0d0
   edsp = 0.0d0
   ect = 0.0d0
   ea = 0.0d0
   eba = 0.0d0
   eub = 0.0d0
   eaa = 0.0d0
   eopb = 0.0d0
   eopd = 0.0d0
   eid = 0.0d0
   eit = 0.0d0
   et = 0.0d0
   ept = 0.0d0
   ebt = 0.0d0
   eat = 0.0d0
   ett = 0.0d0
   eg = 0.0d0
!
!     zero out energy partitioning components for each atom
!
   aec = 0.0d0
   aem = 0.0d0
   aep = 0.0d0
   aev = 0.0d0
   aer = 0.0d0
   aedsp = 0.0d0
   aect = 0.0d0
   aea = 0.0d0
   aeb = 0.0d0
   aub = 0.0d0
   aeba = 0.0d0
   aeaa = 0.0d0
   aeopb = 0.0d0
   aeopd = 0.0d0
   aeid = 0.0d0
   aeit = 0.0d0
   aet = 0.0d0
   aept = 0.0d0
   aebt = 0.0d0
   aeat = 0.0d0
   aett = 0.0d0
   aeg = 0.0d0
!
!     zero out the total intermolecular energy
!
   einter = 0.0d0
!
!     QM and QM-MM part of a QM/MM run, before the MM polarization that
!     uses the field of the QM region (as in energy)
!
   if (use_qmmm_hook) call qmmm_hook(.false.)
!
!     alter partial charges and multipoles for charge flux
!
   if (use_chgflx)  call alterchg
!
!     call the local geometry energy component routines
!
   if (use_bond)  call ebond3
   if (use_angle)  call eangle3
   if (use_strbnd)  call estrbnd3
   if (use_urey)  call eurey3
   if (use_angang)  call eangang3
   if (use_opbend)  call eopbend3
   if (use_opdist)  call eopdist3
   if (use_improp)  call eimprop3
   if (use_imptor)  call eimptor3
   if (use_tors)  call etors3
   if (use_pitors)  call epitors3
   if (use_strtor)  call estrtor3
   if (use_angtor)  call eangtor3
   if (use_tortor)  call etortor3
!
!     call the van der Waals energy component routines
!
   if (use_vdw) then
      if (vdwtyp .eq. 'LENNARD-JONES')  call elj3
      if (vdwtyp .eq. 'BUFFERED-14-7')  call ehal3
   end if
   if (use_repuls)  call erepel3
   if (use_disp)  call edisp3
!
!     call the electrostatic energy component routines
!
   if (use_charge) call echarge3
   if (use_mpole)  call empole3
   if (use_polar)  call epolar3
!
   if (use_chgtrn)  call echgtrn3
!
!     call any miscellaneous energy component routines
!
   if (use_geom)  call egeom3
   if (use_extra)  call extra3
   if (use_qmmm_hook) then
      if (.not. use_extra) ex = 0.0d0
      call qmmm_hook_add(.false.)
   end if
!
!     MPI : get total energy
!
   if (rank.eq.0) then
      call MPI_REDUCE(MPI_IN_PLACE,ec,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,nec,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,em,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,nem,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,ep,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,nep,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,ev,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,nev,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,er,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,ner,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,edsp,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,nedsp,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,ect,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,nect,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,eb,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,neb,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,ea,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,nea,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,eba,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,neba,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,eub,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,neub,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,eaa,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,neaa,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,eopb,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,neopb,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,eopd,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,neopd,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,eid,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,neid,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,eit,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,neit,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,et,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,net,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,ept,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,nept,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,ebt,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,nebt,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,eat,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,neat,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,ett,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,nett,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,eg,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,neg,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,ex,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,nex,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(MPI_IN_PLACE,einter,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
   else
      call MPI_REDUCE(ec,ec,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(nec,nec,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(em,em,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(nem,nem,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(ep,ep,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(nep,nep,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(ev,ev,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(nev,nev,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(er,er,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(ner,ner,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(edsp,edsp,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(nedsp,nedsp,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(ect,ect,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(nect,nect,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(eb,eb,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(neb,neb,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(ea,ea,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(nea,nea,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(eba,eba,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(neba,neba,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(eub,eub,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(neub,neub,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(eaa,eaa,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(neaa,neaa,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(eopb,eopb,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(neopb,neopb,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(eopd,eopd,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(neopd,neopd,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(eid,eid,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(neid,neid,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(eit,eit,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(neit,neit,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(et,et,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(net,net,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(ept,ept,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(nept,nept,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(ebt,ebt,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(nebt,nebt,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(eat,eat,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(neat,neat,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(ett,ett,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(nett,nett,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(eg,eg,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(neg,neg,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(ex,ex,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(nex,nex,1,MPI_INT,MPI_SUM,0,&
      &COMM_TINKER,ierr)
      call MPI_REDUCE(einter,einter,1,MPI_REAL8,MPI_SUM,0,&
      &COMM_TINKER,ierr)
   end if
!
!     sum up to give the total potential energy
!
   esum = eb + ea + eba + eub + eaa + eopb + eopd + eid + eit&
   &+ et + ept + eat + ebt + ett + ev + er + edsp + ect+ em&
   &+ ec + ep +  eg + ex
   energy = esum
!
!     sum up to give the total potential energy per atom
!
   aesum = aem + aec + aep + aev + aer + aedsp + aect + aeb + aea&
   &+ aeba + aub + aeaa + aeopb + aeopd + aeid + aeit + aet + aept&
   &+ aeat +  aebt + aett + aeg + aex
!
!     check for an illegal value for the total energy
!
   if (isnan(esum)) then
      write (iout,10)
10    format (/,' ANALYSIS  --  Illegal Value for the Total',&
      &' Potential Energy')
      call fatal
   end if
   return
end
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine enrgyze  --  compute & report energy analysis  ##
!     ##                                                            ##
!     ################################################################
!
!> @brief Auxiliary routine for the analyze program that performs the
!> energy analysis and prints the total and intermolecular energies.
!>
!> Calls analysis (collective over COMM_TINKER); rank 0 prints the energies in
!> kcal/mol with the precision set by digits. The intermolecular energy is
!> printed only for several molecules without Ewald summation.
!> @ingroup optimization
subroutine enrgyze
   use atoms
   use cutoff
   use domdec
   use inform
   use inter
   use iounit
   use molcul
   implicit none
   real*8 energy
   character*240 fstr
!
!
!     perform the energy analysis by atom and component
!
   call analysis (energy)
   if (rank.eq.0) then
!
!       print out the total potential energy of the system
!
      fstr='(/,'' Total Potential Energy :'',8x,f16.4,'' Kcal/mole'')'
      if (digits .ge. 6)  fstr(32:39) = '6x,f18.6'
      if (digits .ge. 8)  fstr(32:39) = '4x,f20.8'
      if (abs(energy) .ge. 1.0d10)  fstr(35:35) = 'd'
      write (iout,fstr)  energy
!
!       intermolecular energy for systems with multiple molecules
!
      fstr='(/,'' Intermolecular Energy :'',9x,f16.4,'' Kcal/mole'')'
      if (digits .ge. 6)  fstr(31:38) = '7x,f18.6'
      if (digits .ge. 8)  fstr(31:38) = '5x,f20.8'
      if (abs(einter) .ge. 1.0d10)  fstr(34:34) = 'd'
      if (nmol.gt.1 .and. nmol.lt.n .and. .not.use_ewald)&
      &write (iout,fstr)  einter
   end if
   return
end
!
!
!     ##############################################################
!     ##                                                          ##
!     ##  subroutine partyze  --  energy component decomposition  ##
!     ##                                                          ##
!     ##############################################################
!
!> @brief Prints the energy component and number of interactions for each
!> of the potential energy terms.
!>
!> Uses the reduced values of the energi and action modules, as left by
!> analysis.
!> @ingroup optimization
   subroutine partyze
   use action
   use energi
   use inform
   use iounit
   implicit none
   character*12 form1
   character*12 form2
   character*240 fstr
!
!
!     write out each energy component to the desired precision
!
   form1 = '5x,f16.4,i15'
   if (digits .ge. 6)  form1 = '3x,f18.6,i15'
   if (digits .ge. 8)  form1 = '1x,f20.8,i15'
   form2 = form1(1:3)//'d'//form1(5:12)
   fstr = '(/,'' Energy Component Breakdown :'',&
   &          11x,''Kcal/mole'',6x,''Interactions''/)'
   write (iout,fstr)
   if (neb.ne.0) then
      fstr = '('' Bond Stretching'',12x,'//form1//')'
      write (iout,fstr)  eb,neb
   end if
   if (nea.ne.0) then
      fstr = '('' Angle Bending'',14x,'//form1//')'
      write (iout,fstr)  ea,nea
   end if
   if (neba.ne.0) then
      fstr = '('' Stretch-Bend'',15x,'//form1//')'
      write (iout,fstr)  eba,neba
   end if
   if (neub.ne.0) then
      fstr = '('' Urey-Bradley'',15x,'//form1//')'
      write (iout,fstr)  eub,neub
   end if
   if (neaa.ne.0) then
      fstr = '('' Angle-Angle'',16x,'//form1//')'
      write (iout,fstr)  eaa,neaa
   end if
   if (neopb.ne.0) then
      fstr = '('' Out-of-Plane Bend'',10x,'//form1//')'
      write (iout,fstr)  eopb,neopb
   end if
   if (neopd.ne.0) then
      fstr = '('' Out-of-Plane Distance'',6x,'//form1//')'
      write (iout,fstr)  eopd,neopd
   end if
   if (neid.ne.0) then
      fstr = '('' Improper Dihedral'',10x,'//form1//')'
      write (iout,fstr)  eid,neid
   end if
   if (neit.ne.0) then
      fstr = '('' Improper Torsion'',11x,'//form1//')'
      write (iout,fstr)  eit,neit
   end if
   if (net.ne.0) then
      fstr = '('' Torsional Angle'',12x,'//form1//')'
      write (iout,fstr)  et,net
   end if
   if (nept.ne.0) then
      fstr = '('' Pi-Orbital Torsion'',9x,'//form1//')'
      write (iout,fstr)  ept,nept
   end if
   if (nebt.ne.0) then
      fstr = '('' Stretch-Torsion'',12x,'//form1//')'
      write (iout,fstr)  ebt,nebt
   end if
   if (neat.ne.0) then
      fstr = '('' Angle-Torsion'',14x,'//form1//')'
      write (iout,fstr)  eat,neat
   end if
   if (nett.ne.0) then
      fstr = '('' Torsion-Torsion'',12x,'//form1//')'
      write (iout,fstr)  ett,nett
   end if
   if (nev.ne.0) then
      if (abs(ev) .lt. 1.0d10) then
         fstr = '('' Van der Waals'',14x,'//form1//')'
      else
         fstr = '('' Van der Waals'',14x,'//form2//')'
      end if
      write (iout,fstr)  ev,nev
   end if
   if (ner.ne.0.or.er.ne.0.0d0) then
      if (abs(er) .lt. 1.0d10) then
         fstr = '('' Repulsion'',18x,'//form1//')'
      else
         fstr = '('' Repulsion'',18x,'//form2//')'
      end if
      write (iout,fstr)  er,ner
   end if
   if (nedsp.ne.0.or.edsp.ne.0.0d0) then
      fstr = '('' Dispersion'',17x,'//form1//')'
      write (iout,fstr)  edsp,nedsp
   end if
   if (nec.ne.0) then
      if (abs(ec) .lt. 1.0d10) then
         fstr = '('' Charge-Charge'',14x,'//form1//')'
      else
         fstr = '('' Charge-Charge'',14x,'//form2//')'
      end if
      write (iout,fstr)  ec,nec
   end if
   if (nect.ne.0.or.ect.ne.0.0d0) then
      if (abs(ect) .lt. 1.0d10) then
         fstr = '('' Charge Transfer'',12x,'//form1//')'
      else
         fstr = '('' Charge Transfer'',12x,'//form2//')'
      end if
      write (iout,fstr)  ect,nect
   end if
   if (nem.ne.0) then
      if (abs(em) .lt. 1.0d10) then
         fstr = '('' Atomic Multipoles'',10x,'//form1//')'
      else
         fstr = '('' Atomic Multipoles'',10x,'//form2//')'
      end if
      write (iout,fstr)  em,nem
   end if
   if (nep.ne.0) then
      if (abs(ep) .lt. 1.0d10) then
         fstr = '('' Polarization'',15x,'//form1//')'
      else
         fstr = '('' Polarization'',15x,'//form2//')'
      end if
      write (iout,fstr)  ep,nep
   end if
   if (neg.ne.0) then
      fstr = '('' Geometric Restraints'',7x,'//form1//')'
      write (iout,fstr)  eg,neg
   end if
   if (nex.ne.0) then
      fstr = '('' Extra Energy Terms'',9x,'//form1//')'
      write (iout,fstr)  ex,nex
   end if
   return
end
!
!> @brief Computes and prints the dipole moment (Debye) of each molecule
!> handled by the process.
!>
!> With multipoles, the moment sums the charges times positions, the permanent
!> dipoles and half the sum of the induced dipoles uind and uinp; with
!> partial charges only, the charges times positions. Each process prints its
!> local molecules (molculeglob), without MPI reduction.
!> @ingroup optimization
subroutine dipolemol
   use atmlst
   use atoms
   use boxes
   use charge
   use domdec
   use iounit
   use molcul
   use mpole
   use polar
   use potent
   use units
   use mpi
   implicit none
   integer i
   integer iichg,iimol,kkpole,j,k
   real*8 q,xr,yr,zr
   real*8 dipx,dipy,dipz

   real*8 mux,muy,muz,mudx,mudy,mudz,mupx,mupy,mupz
1000 format(/'x dipolar moment of molecule',I15,' : ',F14.5)
1010 format(/'y dipolar moment of molecule',I15,' : ',F14.5)
1020 format(/'z dipolar moment of molecule',I15,' : ',F14.5)
1030 format(/'Norm of the dipolar moment of molecule',I15,' : ',F14.5)
!
   call molecule(.false.)
   if (use_mpole) then
      do i = 1, nmoleloc
         iimol = molculeglob(i)
         dipx = 0d0
         dipy = 0d0
         dipz = 0d0
         do j = imol(1,iimol), imol(2,iimol)
            k = kmol(j)
            kkpole = pollist(k)
            if (kkpole .eq. 0) cycle
            xr = x(k)
            yr = y(k)
            zr = z(k)
            q = rpole(1,kkpole)
            mux = rpole(2,kkpole)
            muy = rpole(3,kkpole)
            muz = rpole(4,kkpole)
            mudx = uind(1,kkpole)
            mudy = uind(2,kkpole)
            mudz = uind(3,kkpole)
            mupx = uinp(1,kkpole)
            mupy = uinp(2,kkpole)
            mupz = uinp(3,kkpole)
            dipx = dipx + q*xr + mux + 0.5*(mudx+mupx)
            dipy = dipy + q*yr + muy + 0.5*(mudy+mupy)
            dipz = dipz + q*zr + muz + 0.5*(mudz+mupz)
         end do
         dipx = debye*dipx
         dipy = debye*dipy
         dipz = debye*dipz
         write(iout,1000) iimol,dipx
         write(iout,1010) iimol,dipy
         write(iout,1020) iimol,dipz
         write(iout,1030) iimol,sqrt(dipx**2+dipy**2+dipz**2)
      end do
   else if (use_charge) then
      do i = 1, nmoleloc
         dipx = 0d0
         dipy = 0d0
         dipz = 0d0
         iimol = molculeglob(i)
         do j = imol(1,iimol), imol(2,iimol)
            k = kmol(j)
            iichg = chglist(k)
            if (iichg .eq. 0) cycle
            xr = x(k)
            yr = y(k)
            zr = z(k)
            q = pchg(iichg)
            dipx = dipx + q*xr
            dipy = dipy + q*yr
            dipz = dipz + q*zr
         end do
         dipx = debye*dipx
         dipy = debye*dipy
         dipz = debye*dipz
         write(iout,1000) iimol,dipx
         write(iout,1010) iimol,dipy
         write(iout,1020) iimol,dipz
         write(iout,1030) iimol,sqrt(dipx**2+dipy**2+dipz**2)
      end do
   end if
   return
end
