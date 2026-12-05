!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  subroutine lattice  --  setup periodic boundary conditions  ##
!     ##                                                              ##
!     ##################################################################
!
!> @file lattice.f90
!> @brief Periodic box setup: half lengths, lattice vectors and volume.
!
!> @brief Stores the periodic box dimensions and sets angle values to be
!> used in computing fractional coordinates.
!>
!> Fills the half box lengths (xbox2, ybox2, zbox2, box34 for the truncated
!> octahedron), the replicated cell dimensions, the angle terms (beta_sin,
!> gamma_term, ...), the box volume volbox (Angstrom^3, halved for the
!> truncated octahedron), the real space lattice vectors lvec (rows), the
!> reciprocal lattice vectors recip (columns) and the fractional to
!> Cartesian and Cartesian to fractional matrices ftcmat and ctfmat.
!> @ingroup setup
subroutine lattice
   use boxes
   use cell
   use cutoff
   use inform
   use iounit
   use math
   implicit none
   real*8 alpha_cos
   real*8 ar1,ar2,ar3
   real*8 br1,br2,br3
   real*8 cr1,cr2,cr3
!
   if (deb_Path) write(iout,*), 'lattice '
!
!
!     compute and store the half box length values
!
   xbox2 = 0.5d0 * xbox
   ybox2 = 0.5d0 * ybox
   zbox2 = 0.5d0 * zbox
   if (octahedron)  box34 = 0.75d0 * xbox
!
!     set replicated cell dimensions equal to the unitcell
!
   xcell = xbox
   ycell = ybox
   zcell = zbox
   xcell2 = xbox2
   ycell2 = ybox2
   zcell2 = zbox2
!
!     get values needed for fractional coordinate computations
!
   if (orthogonal .or. octahedron) then
      alpha_cos = 0.0d0
      beta_sin = 1.0d0
      beta_cos = 0.0d0
      gamma_sin = 1.0d0
      gamma_cos = 0.0d0
      beta_term = 0.0d0
      gamma_term = 1.0d0
   else if (monoclinic) then
      alpha_cos = 0.0d0
      beta_sin = sin(beta/radian)
      beta_cos = cos(beta/radian)
      gamma_sin = 1.0d0
      gamma_cos = 0.0d0
      beta_term = 0.0d0
      gamma_term = beta_sin
   else if (triclinic) then
      alpha_cos = cos(alpha/radian)
      beta_sin = sin(beta/radian)
      beta_cos = cos(beta/radian)
      gamma_sin = sin(gamma/radian)
      gamma_cos = cos(gamma/radian)
      beta_term = (alpha_cos - beta_cos*gamma_cos) / gamma_sin
      gamma_term = sqrt(beta_sin**2 - beta_term**2)
   end if
!
!     determine the volume of the parent periodic box
!
   volbox = 0.0d0
   if (orthogonal .or. octahedron) then
      volbox = xbox * ybox * zbox
   else if (monoclinic) then
      volbox = beta_sin * xbox * ybox * zbox
   else if (triclinic) then
      volbox = (gamma_sin*gamma_term) * xbox * ybox * zbox
   end if
!
!     compute and store real space lattice vectors as rows
!
   ar1 = xbox
   ar2 = 0.0d0
   ar3 = 0.0d0
   br1 = ybox * gamma_cos
   br2 = ybox * gamma_sin
   br3 = 0.0d0
   cr1 = zbox * beta_cos
   cr2 = zbox * beta_term
   cr3 = zbox * gamma_term
   lvec(1,1) = ar1
   lvec(1,2) = ar2
   lvec(1,3) = ar3
   lvec(2,1) = br1
   lvec(2,2) = br2
   lvec(2,3) = br3
   lvec(3,1) = cr1
   lvec(3,2) = cr2
   lvec(3,3) = cr3
!
!     compute and store reciprocal lattice vectors as columns
!
   if (volbox .ne. 0.0d0) then
      recip(1,1) = (br2*cr3 - cr2*br3) / volbox
      recip(2,1) = (br3*cr1 - cr3*br1) / volbox
      recip(3,1) = (br1*cr2 - cr1*br2) / volbox
      recip(1,2) = (cr2*ar3 - ar2*cr3) / volbox
      recip(2,2) = (cr3*ar1 - ar3*cr1) / volbox
      recip(3,2) = (cr1*ar2 - ar1*cr2) / volbox
      recip(1,3) = (ar2*br3 - br2*ar3) / volbox
      recip(2,3) = (ar3*br1 - br3*ar1) / volbox
      recip(3,3) = (ar1*br2 - br1*ar2) / volbox
   end if
!
!     store ctf and tfc matrices
!
      ftcmat(1,1) = ar1
      ftcmat(1,2) = ar2
      ftcmat(1,3) = ar3
      ftcmat(2,1) = br1
      ftcmat(2,2) = br2
      ftcmat(2,3) = br3
      ftcmat(3,1) = cr1
      ftcmat(3,2) = cr2
      ftcmat(3,3) = cr3

      ctfmat(1,1) = 1/xbox
      ctfmat(1,2) = -gamma_cos/(xbox*gamma_sin)
      ctfmat(1,3) = ybox*zbox*(alpha_cos*gamma_cos-beta_cos)/(volbox*gamma_sin)
      ctfmat(2,1) = 0d0
      ctfmat(2,2) = 1/(ybox*gamma_sin)
      ctfmat(2,3) =  xbox*zbox*(beta_cos*gamma_cos-alpha_cos)/(volbox*gamma_sin)
      ctfmat(3,1) = 0d0
      ctfmat(3,2) = 0d0
      ctfmat(3,3) = xbox*ybox*gamma_sin/volbox
!
!     volume of truncated octahedron is half of cubic parent
!
   if (octahedron)  volbox = 0.5d0 * volbox
   return
end
