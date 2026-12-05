!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  module restart  --  path-explicit DYN persistence codec  ##
!     ##                                                           ##
!     ###############################################################
!
#include "tinker_macro.h"
module restart
   use status  ,only: status_t
   implicit none
!
!     state of the Langevin piston in the optional last section of the
!     DYN file: pressure control type, number of degrees of freedom and
!     their velocities, pressure and symmetrized stress tensor (xx, yy,
!     zz, xy, xz, yz) of the step
!
   type piston_t
      character(len=9) :: prestyp = ' '
      integer :: npiston = 0
      real(r_p) :: velocity(6) = 0.0
      real(r_p) :: pres = 0.0
      real(r_p) :: stress(6) = 0.0
   end type piston_t

   interface
      module subroutine write_restart(filename,title,xbox,ybox,zbox,alpha,beta,&
         &gamma,x,y,z,v,a,aalt,status_value,piston)
         character(*) ,intent(in) :: filename,title
         real(r_p)   ,intent(in) :: xbox,ybox,zbox
         real(r_p)   ,intent(in) :: alpha,beta,gamma
         real(r_p)   ,intent(in) :: x(:),y(:),z(:),v(:,:),a(:,:),aalt(:,:)
         type(status_t),intent(out) :: status_value
         type(piston_t),intent(in),optional :: piston
      end subroutine write_restart

      module subroutine read_restart(filename,expected_atoms,xbox,ybox,zbox,&
         &alpha,beta,gamma,x,y,z,v,a,aalt,aalt2,aalt2_present,status_value,&
         &piston,piston_present)
         character(*) ,intent(in) :: filename
         integer      ,intent(in) :: expected_atoms
         real(r_p)    ,intent(out) :: xbox,ybox,zbox
         real(r_p)    ,intent(out) :: alpha,beta,gamma
         real(r_p)    ,intent(inout) :: x(:),y(:),z(:),v(:,:),a(:,:),aalt(:,:),&
            &aalt2(:,:)
         logical      ,intent(out) :: aalt2_present
         type(status_t),intent(out) :: status_value
         type(piston_t),intent(out),optional :: piston
         logical      ,intent(out),optional :: piston_present
      end subroutine read_restart
   end interface
end module restart
