!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     #################################################################
!     ##                                                             ##
!     ##  module energi  --  individual potential energy components  ##
!     ##                                                             ##
!     #################################################################
!
!
!
!> @file MOD_energi.f90
!> @brief Potential energy components of the system and their printing.
!
!> @brief Total potential energy and its components, one variable per
!> energy term (kcal/mol).
!> @ingroup data
module energi
   implicit none
   real*8 :: esum !<total potential energy of the system
   real*8 :: eb !<bond stretch potential energy of the system
   real*8 :: ea !<angle bend potential energy of the system
   real*8 :: eba !<stretch-bend potential energy of the system
   real*8 :: eub !<Urey-Bradley potential energy of the system
   real*8 :: eaa !<angle-angle potential energy of the system
   real*8 :: eopb !<out-of-plane bend potential energy of the system
   real*8 :: eopd !<out-of-plane distance potential energy of the system
   real*8 :: eid !<improper dihedral potential energy of the system
   real*8 :: eit !<improper torsion potential energy of the system
   real*8 :: et !<torsional potential energy of the system
   real*8 :: ept !<pi-orbital torsion potential energy of the system
   real*8 :: eat !<angle-torsion potential energy of the system
   real*8 :: ebt !<stretch-torsion potential energy of the system
   real*8 :: ett !<torsion-torsion potential energy of the system
   real*8 :: ev !<van der Waals potential energy of the system
   real*8 :: ec !<charge-charge potential energy of the system
   real*8 :: em !<atomic multipole potential energy of the system
   real*8 ::ep !<polarization potential energy of the system
   real*8 :: er !<Pauli repulsion potential energy of the system
   real*8 :: edsp !<dispersion potential energy of the system
   real*8 :: ect !<charge transfer potential energy of the system
   real*8 :: eg !<geometric restraint potential energy of the system
   real*8 :: ex !<extra term potential energy of the system
   real*8 :: esave !<stored potential energy of the system
   real*8 :: ensmd !<extra term smd potential energy of the system
   save
end

!> @brief Prints the nonzero components of the current energy, their bonded
!> sum and the total energy, on the master process.
!> @param[in] rank rank of the calling process, only rank 0 prints
!> @ingroup io
subroutine info_energy(rank)
   use energi
   use inform
   use iounit
   implicit none
   integer,intent(in):: rank
   real(8) ebonded

   if (rank.eq.0) then
20    format ( 40('-'))
      print 20
30    format (1x,A,F18.6)

      ebonded =&
      &eb+ea+eba+eub+eaa+eid+eit+et+ept+ebt+ett+eat+eopb+eopd+eg+ex
      if (eb   /=real(0,8)) write(iout,30) 'eb     = ',eb
      if (ea   /=real(0,8)) write(iout,30) 'ea     = ',ea
      if (eba  /=real(0,8)) write(iout,30) 'eba    = ',eba
      if (eub  /=real(0,8)) write(iout,30) 'eub    = ',eub
      if (eaa  /=real(0,8)) write(iout,30) 'eaa    = ',eaa
      if (eid  /=real(0,8)) write(iout,30) 'eid    = ',eid
      if (eit  /=real(0,8)) write(iout,30) 'eit    = ',eit
      if (et   /=real(0,8)) write(iout,30) 'et     = ',et
      if (ept  /=real(0,8)) write(iout,30) 'ept    = ',ept
      if (ebt  /=real(0,8)) write(iout,30) 'ebt    = ',ebt
      if (ett  /=real(0,8)) write(iout,30) 'ett    = ',ett
      if (eat  /=real(0,8)) write(iout,30) 'eat    = ',eat
      if (eopb /=real(0,8)) write(iout,30) 'eopb   = ',eopb
      if (eopd /=real(0,8)) write(iout,30) 'eopd   = ',eopd
      if (eg   /=real(0,8)) write(iout,30) 'eg     = ',eg
      if (ex   /=real(0,8)) write(iout,30) 'ex     = ',ex
      if (ebonded/=real(0,8)) write(iout,30) 'ebonded =',ebonded
      if (ec   /=real(0,8)) write(iout,30) 'ec     = ',ec
      if (ev   /=real(0,8)) write(iout,30) 'ev     = ',ev
      if (er   /=real(0,8)) write(iout,30) 'er     = ',er
      if (edsp /=real(0,8)) write(iout,30) 'edsp   = ',edsp
      if (em   /=real(0,8)) write(iout,30) 'em     = ',em
      if (ep   /=real(0,8)) write(iout,30) 'ep     = ',ep
      if (ect  /=real(0,8)) write(iout,30) 'ect    = ',ect
      if (esum/=real(0,8)) write(iout,30) 'esum    = ',esum
   end if
end subroutine
