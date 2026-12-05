!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine pressure  --  constant pressure via barostat  ##
!     ##                                                           ##
!     ###############################################################
!
!
!     "pressure" uses the internal virial to find the pressure
!     in a periodic box and maintains a constant desired pressure
!     via a barostat method
!
!
#include "tinker_precision.h"
subroutine pressure (dt,ekin,pres,stress,istep)
   use bath
   use bound
   use boxes
   use domdec
   use tinheader ,only:ti_p,re_p
   use units
   use virial
   implicit none
   integer i,j,istep
   real(r_p) dt
   real(r_p) ekin(3,3)
   real(r_p) pres
   real(r_p) factor
   real(r_p) stress(3,3)
   real(r_p) stres1,stres2,stres3
!
!     only necessary if periodic boundaries are in use
!     and isobaric simulation
!
   if (.not.(use_bounds.and.use_virial))  return
!
!     calculate the stress tensor for semi-isotropic and anisotropic
!     pressure control, and for the Bussi barostat
!
   factor = prescon / volbox
   if (prestyp.ne.'ISOTROPIC' .or. (isobaric.and.barostat.eq.'BUSSI')) then
!$acc parallel loop collapse(2) default(present) async
      do i = 1, 3
         do j = 1, 3
            stress(j,i) = factor * (2*ekin(j,i)-vir(j,i))
         end do
      end do
   endif
!
!     set isotropic pressure to the average of tensor diagonal
!
!$acc host_data use_device(ekin,stress,pres)
!$acc serial async deviceptr(ekin,stress,pres)
   !print*,'ek ',ekin(1,1),ekin(2,2),ekin(3,3)
   !print*,'vir', vir(1,1), vir(2,2), vir(3,3)
   stres1 = factor * (2*ekin(1,1)-vir(1,1))
   stres2 = factor * (2*ekin(2,2)-vir(2,2))
   stres3 = factor * (2*ekin(3,3)-vir(3,3))
   pres   = (stres1+stres2+stres3) / 3.0_re_p
!$acc end serial
!$acc end host_data
!
!     use the Berendsen or Bussi barostat (Monte Carlo: pressure2)
!
   if (isobaric) then
      if (barostat.eq.'BERENDSEN') call pscale(dt,pres,stress,istep)
      if (barostat.eq.'BUSSI') call pbussi(dt,stress,istep)
   end if
end
!
!     "pressure2" applies a box size and velocity correction at
!     the half time step as needed for the Monte Carlo barostat
!
subroutine pressure2 (epot,temp)
   use bath
   use bound
   use boxes
   use domdec
   use units
   use virial
   implicit none
   real(r_p) epot,temp
!
!     only necessary if periodic boundaries are in use
!     and isobaric simulation
!
   if (.not.(use_bounds.and.isobaric))  return

   ! --- Monte Carlo barostat method --- !
   if (barostat.eq.'MONTECARLO') call pmonte(epot,temp)

end
!
!
!     #############################################################
!     ##                                                         ##
!     ##  subroutine pscale  --  Berendsen barostat via scaling  ##
!     ##                                                         ##
!     #############################################################
!
!
!     "pscale" implements a Berendsen barostat by scaling the
!     coordinates and box dimensions via coupling to an external
!     constant pressure bath
!
!     the pressure control type (prestyp) sets the deformation of the
!     box: ISOTROPIC scales it by one factor from the pressure, SEMIISO
!     by one factor for x and y from the average of their stresses and
!     one for z, and ANISO by the symmetric matrix I + eps (sigma - P0 I)
!     of the whole stress tensor, with eps = compress dt/(3 taupres), as
!     in Tinker 8; its off-diagonal terms are the shears the box allows
!     (box_shears): none in an orthogonal box, which keeps its angles
!
!     literature references:
!
!     H. J. C. Berendsen, J. P. M. Postma, W. F. van Gunsteren,
!     A. DiNola and J. R. Hauk, "Molecular Dynamics with Coupling
!     to an External Bath", Journal of Chemical Physics, 81,
!     3684-3690 (1984)
!
!     S. E. Feller, Y. Zhang, R. W. Pastor, B. R. Brooks, "Constant
!     Pressure Molecular Dynamics Simulation: The Langevin Piston
!     Method", Journal of Chemical Physics, 103, 4613-4621 (1995)
!
!     code for anisotropic pressure coupling was provided by Guido
!     Raos, Dipartimento di Chimica, Politecnico di Milano, Italy
!
!
subroutine pscale (dt,pres,stress,istep)
   use atomsMirror
   use bath
   use boxes
   use domdec
   use inform    ,only:deb_Path
   use tinheader ,only:ti_p,re_p
   use usage
   implicit none
   integer i,j,iglob,istep
   real(r_p) dt,pres
   real(r_p) stress(3,3)
   real(r_p) third,eps,xi,yi,zi
   real(r_p) tbox(3,3)
   real(r_p) t11,t12,t13,t21,t22,t23,t31,t32,t33
   logical shear(3,3)
   parameter(third = 1.0_re_p / 3.0_re_p)
!
!     the scale factor or deformation matrix for constant pressure
!
!$acc wait
!     the stress is built on the device by pressure: every process
!     needs it here, not only the one that prints it in mdstat
!$acc update host(pres,stress)
   eps  = third*dt*compress/taupres
   tbox = 0.0_re_p
   if (prestyp .eq. 'ISOTROPIC') then
      do i = 1, 3
         tbox(i,i) = (1.0_re_p + (dt*compress/taupres)*(pres-atmsph))**third
      end do
   else if (prestyp .eq. 'SEMIISO') then
      tbox(1,1) = 1.0_re_p + eps*(0.5_re_p*(stress(1,1)+stress(2,2))-atmsph)
      tbox(2,2) = tbox(1,1)
      tbox(3,3) = 1.0_re_p + eps*(stress(3,3)-atmsph)
   else
      call box_shears(shear)
      do i = 1, 3
         tbox(i,i) = 1.0_re_p + eps*(stress(i,i)-atmsph)
         do j = i+1, 3
            if (shear(i,j)) then
               tbox(i,j) = eps*0.5_re_p*(stress(i,j)+stress(j,i))
               tbox(j,i) = tbox(i,j)
            end if
         end do
      end do
   end if
!
!     deform the box, then the atoms with the deformation that it applied
!
   call deform_box(istep,tbox)

   if (deb_Path) then
13    format(A,12F16.6)
      print 13,'pscale',tbox(1,1),tbox(2,2),tbox(3,3),dt,compress,pres,&
         &atmsph,xbox,ybox,zbox
   end if
!
!     couple to pressure bath via atom deformation in Cartesian space
!
   t11 = tbox(1,1); t12 = tbox(1,2); t13 = tbox(1,3)
   t21 = tbox(2,1); t22 = tbox(2,2); t23 = tbox(2,3)
   t31 = tbox(3,1); t32 = tbox(3,2); t33 = tbox(3,3)
!$acc parallel loop async &
!$acc         present(glob,x,y,z)
   do i = 1, nbloc
      iglob = glob(i)
      if (use(iglob)) then
         xi = x(iglob)
         yi = y(iglob)
         zi = z(iglob)
         x(iglob) = t11*xi + t12*yi + t13*zi
         y(iglob) = t21*xi + t22*yi + t23*zi
         z(iglob) = t31*xi + t32*yi + t33*zi
      end if
   end do
   call reCast_position
!
end
!
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine pbussi  --  Bussi stochastic cell rescaling   ##
!     ##                                                           ##
!     ###############################################################
!
!
!     "pbussi" implements the Bussi barostat (stochastic cell rescaling):
!     the first order Berendsen-like update plus the noise with which it
!     samples the isothermal-isobaric ensemble, the velocities being
!     scaled by the inverse of the deformation
!
!     the strain of the time step is sum_k eps_k G_k over the degrees of
!     freedom of the pressure control type (cell_generators), with
!     eps_k = compress dt/(3 taupres |G_k|^2) (sigma - P0 I):G_k
!           + sqrt(2 D_k dt) xi_k,
!     D_k = compress kT/(3 V taupres |G_k|^2) (Ito, eps = log V: no kT/V
!     drift), xi_k normal and drawn on rank 0: Eq. 5 of Bernetti and
!     Bussi for ISOTROPIC and Eq. 9 for SEMIISO; for ANISO, the diagonal
!     as in Tinker 8 (without its kT/V term) and the allowed shears above
!     it, so that the box does not rotate; the box and the positions of
!     the local domain and its neighbors (nbloc) are deformed by
!     T = exp(strain) (deform_box), the local velocities by T^-T
!
!     literature references:
!
!     M. Bernetti and G. Bussi, "Pressure Control Using Stochastic Cell
!     Rescaling", Journal of Chemical Physics, 153, 114107 (2020)
!
!     V. Del Tatto, P. Raiteri, M. Bernetti and G. Bussi, "Molecular
!     Dynamics of Solids at Constant Pressure and Stress Using
!     Anisotropic Stochastic Cell Rescaling", Applied Sciences, 12, 1139
!     (2022)
!
subroutine pbussi (dt,stress,istep)
   use atomsMirror
   use bath
   use boxes
   use domdec
   use inform    ,only:deb_Path
   use moldyn    ,only:v
   use mpi
   use parallel  ,only:get_domain_comm
   use random_mod,only:normal
   use tinheader ,only:re_p
   use units
   use usage
   implicit none
   integer, intent(in) :: istep
   real(r_p), intent(in) :: dt
   real(r_p) stress(3,3)
   integer i,k,ngen,iglob,ierr
   real(r_p) gen(3,3,6),dw(6),gnorm2,diff,det
   real(r_p) sdrive(3,3),strain(3,3),tbox(3,3),tinv(3,3)
   real(r_p) xi,yi,zi,vx,vy,vz
   real(r_p) t11,t12,t13,t21,t22,t23,t31,t32,t33
   real(r_p) w11,w12,w13,w21,w22,w23,w31,w32,w33
!
   if (deb_Path) write(*,*) '   pbussi'
!$acc wait
!$acc update host(stress)
   call cell_generators(ngen,gen)
   if (rank.eq.0) then
      do k = 1, ngen
         dw(k) = normal()
      end do
   end if
   call MPI_BCAST(dw,ngen,MPI_RPREC,0,get_domain_comm(),ierr)
   sdrive = 0.5_re_p*(stress+transpose(stress))
   do i = 1, 3
      sdrive(i,i) = sdrive(i,i) - atmsph
   end do
   strain = 0.0_re_p
   do k = 1, ngen
      gnorm2 = sum(gen(:,:,k)**2)
      diff = compress*prescon*gasconst*kelvin/(3.0_re_p*volbox*taupres*gnorm2)
      strain = strain + gen(:,:,k)*(compress*dt/(3.0_re_p*taupres*gnorm2)&
         &*sum(sdrive*gen(:,:,k)) + sqrt(2.0_re_p*diff*dt)*dw(k))
   end do
!
!     deform the box, then the atoms and their velocities with the
!     deformation that it applied
!
   call matexp(3,strain,tbox)
   call deform_box(istep,tbox)
   det = tbox(1,1)*(tbox(2,2)*tbox(3,3) - tbox(2,3)*tbox(3,2))&
      &- tbox(1,2)*(tbox(2,1)*tbox(3,3) - tbox(2,3)*tbox(3,1))&
      &+ tbox(1,3)*(tbox(2,1)*tbox(3,2) - tbox(2,2)*tbox(3,1))
!     tinv: the inverse transpose of tbox, for the velocities
   tinv(1,1) =  (tbox(2,2)*tbox(3,3) - tbox(2,3)*tbox(3,2))/det
   tinv(1,2) = -(tbox(2,1)*tbox(3,3) - tbox(2,3)*tbox(3,1))/det
   tinv(1,3) =  (tbox(2,1)*tbox(3,2) - tbox(2,2)*tbox(3,1))/det
   tinv(2,1) = -(tbox(1,2)*tbox(3,3) - tbox(1,3)*tbox(3,2))/det
   tinv(2,2) =  (tbox(1,1)*tbox(3,3) - tbox(1,3)*tbox(3,1))/det
   tinv(2,3) = -(tbox(1,1)*tbox(3,2) - tbox(1,2)*tbox(3,1))/det
   tinv(3,1) =  (tbox(1,2)*tbox(2,3) - tbox(1,3)*tbox(2,2))/det
   tinv(3,2) = -(tbox(1,1)*tbox(2,3) - tbox(1,3)*tbox(2,1))/det
   tinv(3,3) =  (tbox(1,1)*tbox(2,2) - tbox(1,2)*tbox(2,1))/det
   t11 = tbox(1,1); t12 = tbox(1,2); t13 = tbox(1,3)
   t21 = tbox(2,1); t22 = tbox(2,2); t23 = tbox(2,3)
   t31 = tbox(3,1); t32 = tbox(3,2); t33 = tbox(3,3)
   w11 = tinv(1,1); w12 = tinv(1,2); w13 = tinv(1,3)
   w21 = tinv(2,1); w22 = tinv(2,2); w23 = tinv(2,3)
   w31 = tinv(3,1); w32 = tinv(3,2); w33 = tinv(3,3)
!$acc parallel loop async &
!$acc         present(glob,x,y,z,v)
   do i = 1, nbloc
      iglob = glob(i)
      if (use(iglob)) then
         xi = x(iglob)
         yi = y(iglob)
         zi = z(iglob)
         x(iglob) = t11*xi + t12*yi + t13*zi
         y(iglob) = t21*xi + t22*yi + t23*zi
         z(iglob) = t31*xi + t32*yi + t33*zi
         if (i.le.nloc) then
            vx = v(1,iglob)
            vy = v(2,iglob)
            vz = v(3,iglob)
            v(1,iglob) = w11*vx + w12*vy + w13*vz
            v(2,iglob) = w21*vx + w22*vy + w23*vz
            v(3,iglob) = w31*vx + w32*vy + w33*vz
         end if
      end if
   end do
   call reCast_position
end
!
!
!
!     #################################################################
!     ##                                                             ##
!     ##  subroutine ptest  --  find pressure via finite-difference  ##
!     ##                                                             ##
!     #################################################################
!
!
!     "ptest" compares the virial-based value of dE/dV to an estimate
!     from finite-difference volume changes; also finds the isotropic
!     pressure via finite-differences
!
!     original version written by John D. Chodera, University of
!     California, Berkeley, December 2010
!
!
subroutine ptest
   use atoms
   use bath
   use bound
   use boxes
   use domdec
   use energi, only: allreduceen
   use iounit
   use tinheader ,only:ti_p,re_p
   use units
   use virial
   implicit none
   integer i,iglob
   real(r_p) energy
   real(r_p) third
   real(r_p) delta,step,scale
   real(r_p) vold,xboxold
   real(r_p) yboxold,zboxold
   real(r_p) epos,eneg
   real(r_p) dedv_vir,dedv_fd
   real(r_p) pres_vir,pres_fd
   real(r_p), allocatable :: xoldloc(:)
   real(r_p), allocatable :: yoldloc(:)
   real(r_p), allocatable :: zoldloc(:)
!
!
!     set relative volume change for finite-differences
!
   if (.not. use_bounds)  return
   delta = 0.000001_re_p
   step = volbox * delta
!
!     perform dynamic allocation of some local arrays
!
   allocate (xoldloc(n))
   allocate (yoldloc(n))
   allocate (zoldloc(n))
!
!     store original box dimensions and coordinate values
!
   xboxold = xbox
   yboxold = ybox
   zboxold = zbox
   vold = volbox
   do i = 1, nbloc
      iglob = glob(i)
      xoldloc(iglob) = x(iglob)
      yoldloc(iglob) = y(iglob)
      zoldloc(iglob) = z(iglob)
   end do
!
!     get scale factor to reflect a negative volume change
!
   volbox = vold - step
   third = 1.0_re_p / 3.0_re_p
   scale = (volbox/vold)**third
!
!     set new box dimensions and coordinate values
!
   xbox = xboxold * scale
   ybox = yboxold * scale
   zbox = zboxold * scale
   call lattice
   do i = 1, nbloc
      iglob = glob(i)
      x(iglob) = xoldloc(iglob) * scale
      y(iglob) = yoldloc(iglob) * scale
      z(iglob) = zoldloc(iglob) * scale
   end do
!
!     compute potential energy for negative volume change
!
   eneg = energy ()
   call allreduceen(eneg)
!
!     get scale factor to reflect a positive volume change
!
   volbox = vold + step
   scale = (volbox/vold)**third
!$acc update device(volbox) async
!
!     set new box dimensions and coordinate values
!
   xbox = xboxold * scale
   ybox = yboxold * scale
   zbox = zboxold * scale
   call lattice
   do i = 1, nbloc
      iglob = glob(i)
      x(iglob) = xoldloc(iglob) * scale
      y(iglob) = yoldloc(iglob) * scale
      z(iglob) = zoldloc(iglob) * scale
   end do
!
!     compute potential energy for positive volume change
!
   epos = energy ()
   call allreduceen(epos)
!
!     restore original box dimensions and coordinate values
!
   xbox = xboxold
   ybox = yboxold
   zbox = zboxold
!$acc update device(xbox,ybox,zbox) async
   call lattice
   do i = 1, nbloc
      iglob = glob(i)
      x(iglob) = xoldloc(iglob)
      y(iglob) = yoldloc(iglob)
      z(iglob) = zoldloc(iglob)
   end do
!$acc update device(x(:),y(:),z(:))
!
!     perform deallocation of some local arrays
!
   deallocate (xoldloc)
   deallocate (yoldloc)
   deallocate (zoldloc)
!
!     get virial and finite difference values of dE/dV
!
   dedv_vir = (vir(1,1)+vir(2,2)+vir(3,3)) / (3.0_re_p*volbox)
   dedv_fd = real(epos-eneg,r_p) / (2.0_re_p*delta*volbox)
   if (rank.eq.0) then
      write (iout,10)  dedv_vir
10    format (/,' dE/dV (Virial-based) :',11x,f15.6,' Kcal/mole/A**3')
      write (iout,20)  dedv_fd
20    format (' dE/dV (Finite Diff) :',12x,f15.6,' Kcal/mole/A**3')
   end if
!
!     compute analytical and finite-difference isotropic pressure
!
   pres_vir = prescon * (real(n,r_p)*gasconst*kelvin/&
      &volbox-dedv_vir)
   pres_fd = prescon * (real(n,r_p)*gasconst*kelvin/&
      &volbox-dedv_fd)
   if (rank.eq.0) then
      if (kelvin .eq. 0.0_re_p) then
         write (iout,30)  pres_vir
         write (iout,40)  pres_fd
30       format (/,' Pressure (Analytical, 0 K) :',5x,f15.3,&
            &' Atmospheres')
40       format (' Pressure (Numerical, 0 K) :',6x,f15.3,&
            &' Atmospheres')
      else
         write (iout,50)  nint(kelvin),pres_vir
         write (iout,60)  nint(kelvin),pres_fd
50       format (/,' Pressure (Analytical,',i4,' K) :',3x,f15.3,&
            &' Atmospheres')
60       format (' Pressure (Numerical,',i4,' K) :',4x,f15.3,&
            &' Atmospheres')
      end if
   end if
end
!
subroutine pmonte (epot,temp)
   use atmlst
   use atmtyp
   use atomsMirror
   use bath
   use boxes
   use domdec
   use energi
   use group
   use math
   use mdstuf
   use molcul
   use moldyn
   use inform     ,only: mtc_nacc,deb_Path,deb_Energy,deb_Force&
      &,verbose
   use random_mod
   use units
   use usage
   use sizes      ,only: tinkerdebug
   use mpi
   use parallel, only: get_domain_comm
   implicit none
   integer i,j,k,iglob,ierr
   integer start,stop
   real(r_p) epot
   real(r_p) temp,term
   real(r_p) kt,expterm
   real(r_p) third,weigh
   real(r_p) step
   real(r_p) scale
   real(r_p) eold
   real(r_p) rnd6
   real(r_p) xcm,ycm,zcm
   real(r_p) vxcm,vycm,vzcm
   real(r_p) volold,cosine
   real(r_p) dpot,dpv,dkin
   real(r_p) xmove,ymove,zmove
   real(r_p) vxmove,vymove,vzmove
   real(r_p) xboxold,yboxold,zboxold
   real(r_p) alphaold,betaold,gammaold
   real(t_p) temp3(3,3)
   real(t_p) hbox(3,3)
   real(t_p) ascale(3,3)
   real(r_p), allocatable :: xold1(:)
   real(r_p), allocatable :: yold1(:)
   real(r_p), allocatable :: zold1(:)
   real(r_p), allocatable :: vold(:,:)
   real(t_p) valrand
   logical dotrial
   logical isotropic
   parameter(third = 1.0_re_p / 3.0_re_p)
   interface
      function energy ()
         real(r_p) energy
      end function
   end interface
!
!
!     decide whether to attempt a box size change at this step
!
   dotrial = .false.
   if (rank.eq.0) then
      valrand = random()
   end if
   call MPI_BCAST(valrand,1,MPI_TPREC,0,get_domain_comm(),ierr)
!
   if (valrand .lt. 1.0_ti_p/real(voltrial,t_p)) dotrial=.true.
!
!     set constants and decide on type of trial box size change
!
   if (dotrial) then
14    format(A,2x,2F12.6)
      if (deb_Path) write(*,14) ' __montecarlo barostat__'&
         &,valrand,1.0_ti_p/real(voltrial,t_p)
      isotropic = .true.
!
!     perform dynamic allocation of some local arrays
!
      allocate (xold1(n))
      allocate (yold1(n))
      allocate (zold1(n))
      allocate (vold(3,n))
!$acc data create(xold1,yold1,zold1,vold,eold,dpot) &
!$acc     present(x,y,z,v,glob,mass,molmass,kmol,use,imol &
!$acc            ,epot,temp) async

      !Broadcast potential
!$acc update host(epot,temp) async
!$acc wait
      call MPI_BCAST(epot,1,MPI_RPREC,0,get_domain_comm(),ierr)

      kt = gasconst * temp
      if (isothermal)  kt = gasconst * kelvin
!
!     save the system state prior to trial box size change
!
      xboxold  = xbox
      yboxold  = ybox
      zboxold  = zbox
      alphaold = alpha
      betaold  = beta
      gammaold = gamma
      volold   = volbox
      eold     = epot
!$acc parallel loop async
      do i = 1, nbloc
         iglob = glob(i)
         if (use(iglob)) then
            xold1(iglob)  = x(iglob)
            yold1(iglob)  = y(iglob)
            zold1(iglob)  = z(iglob)
            vold(1,iglob) = v(1,iglob)
            vold(2,iglob) = v(2,iglob)
            vold(3,iglob) = v(3,iglob)
         end if
      end do
!
!     for the isotropic case, change the lattice lengths uniformly
!
      if (isotropic) then
         if (rank.eq.0) then
            valrand = random()
         end if
         call MPI_BCAST(valrand,1,MPI_TPREC,0,get_domain_comm(),ierr)
         step   = volmove * (2.0_re_p*valrand-1.0_re_p)
         volbox = volbox + step
         scale  = (volbox/volold)**third
         xbox   = xbox * scale
         ybox   = ybox * scale
         zbox   = zbox * scale
!           print*," _scale_ ",scale
!$acc update device(volbox,xbox,ybox,zbox) async
         call lattice
         if (volscale .eq. 'MOLECULAR') then
            if (nproc.gt.1) then
               call molecule(.false.)
!$acc wait
            end if
            scale = scale - 1.0_re_p
!$acc parallel loop gang vector async
            do i = 1, nmoleloc
               iglob = molculeglob(i)
               xcm   = 0.0_re_p
               ycm   = 0.0_re_p
               zcm   = 0.0_re_p
               vxcm  = 0.0_re_p
               vycm  = 0.0_re_p
               vzcm  = 0.0_re_p
               start = imol(1,iglob)
               stop  = imol(2,iglob)
               do j = start, stop
                  k     = kmol(j)
                  weigh = mass(k)
                  xcm   =  xcm +   x(k)*weigh
                  ycm   =  ycm +   y(k)*weigh
                  zcm   =  zcm +   z(k)*weigh
                  vxcm  = vxcm + v(1,k)*weigh
                  vycm  = vycm + v(2,k)*weigh
                  vzcm  = vzcm + v(3,k)*weigh
               end do
               xmove  = scale *  xcm/molmass(iglob)
               ymove  = scale *  ycm/molmass(iglob)
               zmove  = scale *  zcm/molmass(iglob)
               vxmove = scale * vxcm/molmass(iglob)
               vymove = scale * vycm/molmass(iglob)
               vzmove = scale * vzcm/molmass(iglob)
               do j = start, stop
                  k = kmol(j)
                  if (use(k)) then
                     x(k)   =   x(k) +  xmove
                     y(k)   =   y(k) +  ymove
                     z(k)   =   z(k) +  zmove
                     v(1,k) = v(1,k) - vxmove
                     v(2,k) = v(2,k) - vymove
                     v(3,k) = v(3,k) - vzmove
                  end if
               end do
            end do
         else
!$acc parallel loop async
            do i = 1, nbloc
               iglob = glob(i)
               if (use(iglob)) then
                  x(iglob) = x(iglob) * scale
                  y(iglob) = y(iglob) * scale
                  z(iglob) = z(iglob) * scale
                  v(1,iglob) = v(1,iglob) / scale
                  v(2,iglob) = v(2,iglob) / scale
                  v(3,iglob) = v(3,iglob) / scale
               end if
            end do
!              call ddpme3dnpt(scale,0)
         end if
         call reCast_position
      end if
!
!     the domain bounds follow the trial box: the cuda kernels give
!     each pair to the process whose bounds hold its midpoint
!
      call build_domain_delimiters
!
!     get the potential energy and PV work changes for trial move
!
      epot = energy ()

!$acc update device(epot)
      if (nproc.gt.1) then
         call allreduceen(epot)
!$acc update host(epot)
      end if
      if (deb_Energy.or.deb_Force) then
         if(ranktot.eq.0) write(*,*) 'montecarlo energy'
         call info_energy(ranktot)
      end if

      dpot = epot - eold
      dpv = atmsph * (volbox-volold) / prescon
!
!     estimate the kinetic energy change as an ideal gas term
!
      if (volscale .eq. 'MOLECULAR') then
         dkin = real(nmol,r_p) * kt * log(volold/volbox)
      else
         dkin = real(nuse,r_p) * kt * log(volold/volbox)
      end if
!
!     compute the kinetic energy change from the actual velocities;
!     scale the kinetic energy change to match virial pressure
!
!        dkin = 0.0_re_p
!        do i = 1, n
!           if (use(i)) then
!              term = 0.5_re_p * mass(i) / convert
!              do j = 1, 3
!                 dkin = dkin + term*(v(j,i)**2-vold(j,i)**2)
!              end do
!           end if
!        end do
!        dkin = 0.907_re_p * dkin
!
!     acceptance ratio from Epot change, Ekin change and PV work
!
      term = -(dpot+dpv+dkin) / kt
      expterm = exp(term)
!
!     reject the step, and restore values prior to trial change
!
15    format(A,F20.6,D24.12,4F20.6)
      if (rank.eq.0) then
         valrand = random()
      end if
      call MPI_BCAST(valrand,1,MPI_TPREC,0,get_domain_comm(),ierr)
      if (valrand .gt. expterm) then
         if (rank.eq.0.and.tinkerdebug.gt.0)&
            &write(*,15) ' Reject montecarlo',valrand&
            &,expterm,epot,eold,dpot,dkin
         epot = eold
         xbox = xboxold
         ybox = yboxold
         zbox = zboxold
!$acc update device(xbox,ybox,zbox,epot)
         call lattice
         call build_domain_delimiters
!$acc parallel loop async
         do i = 1, nbloc
            iglob = glob(i)
            if (use(iglob)) then
               x(iglob) = xold1(iglob)
               y(iglob) = yold1(iglob)
               z(iglob) = zold1(iglob)
               v(1,iglob) = vold(1,iglob)
               v(2,iglob) = vold(2,iglob)
               v(3,iglob) = vold(3,iglob)
            end if
         end do
         call reCast_position
         goto 66
      else
         if (rank.eq.0.and.tinkerdebug.gt.0)&
            &write(*,15) ' Accept montecarlo',valrand&
            &,expterm,epot,eold,dpot,dkin
         if (rank.eq.0.and.verbose.and.tinkerdebug.eq.0)&
            &mtc_nacc = mtc_nacc + 1
!    &         write(*,*) 'Applied montecarlo barostat'
      end if
!
!        rescale domain decomposition related stuff
!
      if (volscale.eq.'MOLECULAR') then
         call ddpme3dnpt(scale+1,0)
      else
         call ddpme3dnpt(scale,0)
      end if
!
!     perform deallocation of some local arrays
!
66    continue
!$acc end data
      deallocate (xold1)
      deallocate (yold1)
      deallocate (zold1)
      deallocate (vold)
   end if
end


subroutine dedvcalc(delta_)
   use atmlst
   use atmtyp
   use atomsMirror
   use bath
   use boxes
   use bound
   use domdec
   use energi
   use group
   use ieee_arithmetic, only: ieee_is_finite
   use math
   use mdstuf
   use molcul
   use moldyn
   use inform     ,only: deb_Path,deb_Energy,deb_Force,verbose
   use random_mod
   use units
   use usage
   use mpi
   use virial
   implicit none
   integer i,iglob
   real(r_p) third
   real(r_p) delta,step,scale
   real(r_p) pres
   real(r_p) vold,xboxold
   real(r_p) yboxold,zboxold
   real(r_p) epos,eneg
   real(r_p),optional,intent(in) :: delta_
   real(r_p), allocatable :: xoldloc(:)
   real(r_p), allocatable :: yoldloc(:)
   real(r_p), allocatable :: zoldloc(:)
   interface
      function energy ()
         real(r_p) energy
      end function
   end interface

   dedv=0.d0
!
!
!     set relative volume change for finite-differences
!
   if (.not. use_bounds)  return

   if(virnum) then
      delta = 0.000001d0
      if (present(delta_)) then
         delta = delta_
         if (delta.le.0.0_re_p .or. .not.ieee_is_finite(delta)) then
            write (0,*) 'Invalid finite-difference volume perturbation'
            call fatal
         end if
      end if
      step = volbox * delta
!
!     perform dynamic allocation of some local arrays
!
      allocate (xoldloc(n))
      allocate (yoldloc(n))
      allocate (zoldloc(n))
!$acc data create(xoldloc,yoldloc,zoldloc,epos,eneg) &
!$acc     present(x,y,z,v,glob,mass,molmass,kmol,use,imol) async
!
!     store original box dimensions and coordinate values
!
      xboxold = xbox
      yboxold = ybox
      zboxold = zbox
      vold = volbox
!$acc parallel loop async
      do i = 1, nbloc
         iglob = glob(i)
         if (use(iglob)) then
            xoldloc(iglob) = x(iglob)
            yoldloc(iglob) = y(iglob)
            zoldloc(iglob) = z(iglob)
         end if
      end do
!
!     get scale factor to reflect a negative volume change
!
      volbox = vold - step
      third = 1.0d0 / 3.0d0
      scale = (volbox/vold)**third
!
!     set new box dimensions and coordinate values
!
      xbox = xboxold * scale
      ybox = yboxold * scale
      zbox = zboxold * scale
!$acc update device(volbox,xbox,ybox,zbox) async
      call lattice
!$acc parallel loop async
      do i = 1, nbloc
         iglob = glob(i)
         x(iglob) = xoldloc(iglob) * scale
         y(iglob) = yoldloc(iglob) * scale
         z(iglob) = zoldloc(iglob) * scale
      end do
      call reCast_position
!
!     compute potential energy for negative volume change
!
      eneg = energy ()
      if (nproc.gt.1) then
!$acc update device(eneg)
         call allreduceen(eneg)
!$acc update host(eneg)
      end if
!
!     get scale factor to reflect a positive volume change
!
      volbox = vold + step
      third = 1.0d0 / 3.0d0
      scale = (volbox/vold)**third
!
!     set new box dimensions and coordinate values
!
      xbox = xboxold * scale
      ybox = yboxold * scale
      zbox = zboxold * scale
!$acc update device(volbox,xbox,ybox,zbox) async
      call lattice
!$acc parallel loop async
      do i = 1, nbloc
         iglob    = glob(i)
         x(iglob) = xoldloc(iglob) * scale
         y(iglob) = yoldloc(iglob) * scale
         z(iglob) = zoldloc(iglob) * scale
      end do
      call reCast_position
!
!     compute potential energy for positive volume change
!
      epos = energy ()
      if (nproc.gt.1) then
!$acc update device(epos)
         call allreduceen(epos)
!$acc update host(epos)
      end if
!
!     restore original box dimensions and coordinate values
!
      xbox = xboxold
      ybox = yboxold
      zbox = zboxold
      volbox = vold
!$acc update device(volbox,xbox,ybox,zbox) async
      call lattice
!$acc parallel loop async
      do i = 1, nbloc
         iglob = glob(i)
         x(iglob) = xoldloc(iglob)
         y(iglob) = yoldloc(iglob)
         z(iglob) = zoldloc(iglob)
      end do
      call reCast_position
!$acc end data
!
!     perform deallocation of some local arrays
!
      deallocate (xoldloc)
      deallocate (yoldloc)
      deallocate (zoldloc)
!
!     get virial and finite difference values of dE/dV
!
      dedv = (epos-eneg) / (2.0d0*step)
   else
!$acc serial async copyout(dedv) present(vir,volbox)
      dedv = (vir(1,1)+vir(2,2)+vir(3,3)) / (3.0d0*volbox)
!$acc end serial
   endif

   !write(*,*) dedv
!
!
!     compute analytical and finite-difference isotropic pressure
!
!      pres_vir = prescon * (dble(n)*gasconst*kelvin/volbox-dedv_vir)
!      pres= prescon * (dble(n)*gasconst*kelvin/volbox-dedv_fd)
!
!     for 4site water model
!
!      pres_vir = prescon * (dble(n-n/4)*gasconst*kelvin/volbox-dedv_vir)
!      pres= prescon * (dble(n-n/4)*gasconst*kelvin/volbox-dedv_fd)
!      write(*,*) 'pres=', pres, pres_vir,dble(n-n/4)
   return
end subroutine dedvcalc
!
!     subroutine rescale: rescale positions and speeds after a change of volume
!
subroutine rescale(istep)
   use atomsMirror
   use bath
   use boxes
   use domdec
   use moldyn
   use usage
   implicit none
   real(r_p) third,scale
   integer iglob,i,istep
   parameter(third=1.0/3.0)

   scale =  (extvol/extvolold)**third
!
!     modify the current periodic box dimension values
!
   xbox = xbox * scale
   ybox = ybox * scale
   zbox = zbox * scale
!$acc update device(xbox,ybox,zbox) async
!
!     propagate the new box dimensions to other lattice values
!
   call lattice

!$acc parallel loop present(x,y,z,v,use,glob) async
   do i = 1, nbloc
      iglob = glob(i)
      if (use(iglob)) then
         x(iglob) = x(iglob) * scale
         y(iglob) = y(iglob) * scale
         z(iglob) = z(iglob) * scale
         v(1,iglob) = v(1,iglob) / scale
         v(2,iglob) = v(2,iglob) / scale
         v(3,iglob) = v(3,iglob) / scale
      end if
   end do
   call reCast_position
!
!     also rescale xbegproc, xendproc...
!
   call ddpme3dnpt(scale,istep)
end

!
!     "initialize_langevin_piston" sets the degrees of freedom of the
!     Langevin piston (npiston, generators gpiston of cell_generators):
!     the box deforms at the rate sum_k vpiston(k) gpiston(:,:,k); unless the
!     restart file gave a state with npiston velocities (piston_restart),
!     the velocities are drawn on rank 0 from their equilibrium
!     distribution and broadcast
!
subroutine initialize_langevin_piston()
   use bath
   use tinheader ,only:re_p
   use boxes
   use mpi
   use domdec
   use parallel, only: get_domain_comm
   use random_mod,only:normal
   use units     ,only:boltzmann
   implicit none
   integer k,ierr
   call cell_generators(k,gpiston)
   if (piston_restart .and. npiston.ne.k)  piston_restart = .false.
   npiston = k

   extvol     = volbox
   extvolold  = volbox
   temppiston = kelvin
   if (.not. piston_restart .and. rank.eq.0) then
      do k = 1, npiston
         vpiston(k) = normal()*sqrt(boltzmann*kelvin/masspiston)
      end do
   end if
   call MPI_BCAST(vpiston,npiston,MPI_RPREC,0,get_domain_comm(),ierr)
end subroutine initialize_langevin_piston
!
!     "piston_kick" kicks the velocities of the Langevin piston for a
!     time dt: the force on the degree of freedom of generator G_k is
!     V (sigma - P0 I):G_k + kT tr G_k, divided by masspiston, with the
!     trace of the stress replaced by 3 pres (the pressure estimator of
!     the caller, that of the virial in pimd) and the stress symmetrized;
!     for an isotropic piston this is 3 (V (P - P0) + kT)
!
subroutine piston_kick(dt,pres,stress)
   use bath
   use tinheader ,only:re_p
   use units
   implicit none
   real(r_p), intent(in) :: dt,pres,stress(3,3)
   integer i,k
   real(r_p) sdrive(3,3),trace,force
!
   sdrive = 0.5_re_p*(stress+transpose(stress))
   trace = stress(1,1) + stress(2,2) + stress(3,3)
   do i = 1, 3
      sdrive(i,i) = sdrive(i,i) - trace/3.0_re_p + pres - atmsph
   end do
   do k = 1, npiston
      trace = gpiston(1,1,k) + gpiston(2,2,k) + gpiston(3,3,k)
      force = extvol*sum(sdrive*gpiston(:,:,k))/prescon&
         &+ gasconst*kelvin*trace
      vpiston(k) = vpiston(k) + dt*convert*force/masspiston
   end do
end subroutine piston_kick
!
!     "piston_propagator" gives the propagators of the A block of the
!     Langevin piston for a time dt, at the deformation rate
!     E = sum_k vpiston(k) gpiston(:,:,k): with dr/dt = v + E r and
!     dv/dt = -E^T v, r(dt) = M r + D v and v(dt) = M^-T v, where
!     M = exp(dt E) also deforms the box; M, D and M^-T are blocks of one
!     6x6 exponential (Van Loan), exp(dt [[E, I], [0, -E^T]]); for a
!     diagonal rate v, M = exp(dt v) and D = sinh(dt v)/v
!
subroutine piston_propagator(dt,mpos,mdrift,mvel)
   use bath
   use tinheader ,only:re_p
   implicit none
   real(r_p), intent(in) :: dt
   real(r_p), intent(out) :: mpos(3,3),mdrift(3,3),mvel(3,3)
   integer i,k
   real(r_p) rate(3,3),blk(6,6),expblk(6,6)
!
   rate = 0.0_re_p
   do k = 1, npiston
      rate = rate + vpiston(k)*gpiston(:,:,k)
   end do
   blk = 0.0_re_p
   blk(1:3,1:3) = dt*rate
   blk(4:6,4:6) = -dt*transpose(rate)
   do i = 1, 3
      blk(i,i+3) = dt
   end do
   call matexp(6,blk,expblk)
   mpos = expblk(1:3,1:3)
   mdrift = expblk(1:3,4:6)
   mvel = expblk(4:6,4:6)
end subroutine piston_propagator
!
!     "matexp" gives the exponential of a small square matrix, by scaling
!     (to a norm below 1/2), a Taylor series and squaring
!
subroutine matexp(n,a,ea)
   use tinheader ,only:re_p
   implicit none
   integer, intent(in) :: n
   real(r_p), intent(in) :: a(n,n)
   real(r_p), intent(out) :: ea(n,n)
   integer i,k,nsquare
   real(r_p) as(n,n),term(n,n)
!
   nsquare = max(0,exponent(2.0_re_p*maxval(sum(abs(a),dim=1))))
   as = a/2.0_re_p**nsquare
   ea = 0.0_re_p
   term = 0.0_re_p
   do i = 1, n
      ea(i,i) = 1.0_re_p
      term(i,i) = 1.0_re_p
   end do
   do k = 1, 30
      term = matmul(term,as)/real(k,r_p)
      ea = ea + term
      if (maxval(abs(term)) .le. epsilon(1.0_re_p)*maxval(abs(ea))) exit
   end do
   do i = 1, nsquare
      ea = matmul(ea,ea)
   end do
end subroutine matexp
!
!     "cell_generators" gives the degrees of freedom of the box under
!     pressure control, the generators of its deformations for the
!     pressure control type (prestyp): the identity (ISOTROPIC),
!     diag(1,1,0) and diag(0,0,1) (SEMIISO), or the three diagonal units
!     and the units of the shears that the box allows (box_shears) above
!     the diagonal (ANISO); they are upper triangular, so that the box
!     keeps the orientation of the Tinker lattice
!
subroutine cell_generators(ngen,gen)
   use bath      ,only:prestyp
   use tinheader ,only:re_p
   implicit none
   integer, intent(out) :: ngen
   real(r_p), intent(out) :: gen(3,3,6)
   integer i,j
   logical shear(3,3)
!
   gen = 0.0_re_p
   if (prestyp .eq. 'ISOTROPIC') then
      ngen = 1
      do i = 1, 3
         gen(i,i,1) = 1.0_re_p
      end do
   else if (prestyp .eq. 'SEMIISO') then
      ngen = 2
      gen(1,1,1) = 1.0_re_p
      gen(2,2,1) = 1.0_re_p
      gen(3,3,2) = 1.0_re_p
   else
      call box_shears(shear)
      ngen = 3
      do i = 1, 3
         gen(i,i,i) = 1.0_re_p
      end do
      do j = 2, 3
         do i = 1, j-1
            if (shear(i,j)) then
               ngen = ngen + 1
               gen(i,j,ngen) = 1.0_re_p
            end if
         end do
      end do
   end if
end subroutine cell_generators
!
!     "box_shears" gives the shears allowed in the periodic box:
!     shear(i,j) is true for the pairs (i,j) and (j,i) of axes whose
!     deformation keeps the box type: none in an orthogonal box, the xz
!     pair in a monoclinic box (it changes beta) and all three pairs in
!     a triclinic box
!
subroutine box_shears(shear)
   use boxes
   implicit none
   logical, intent(out) :: shear(3,3)
!
   shear = .false.
   if (monoclinic) then
      shear(1,3) = .true.
      shear(3,1) = .true.
   else if (triclinic) then
      shear = .true.
      shear(1,1) = .false.
      shear(2,2) = .false.
      shear(3,3) = .false.
   end if
end subroutine box_shears
!
!     "deform_box" deforms the simulation box by the matrix tbox (the
!     lattice vectors a go to tbox a) and updates the lattice and the
!     domain decomposition (ddpme3dnptaniso); the new lengths are those
!     of the deformed lattice vectors, and the angles change only in a
!     monoclinic (beta) or triclinic box, and not for a scaling; lattice
!     puts the box back in the orientation of Tinker (a along x, b in the
!     xy plane): on return, tbox is the deformation from the old to the
!     new lattice in this orientation, to be applied to the positions
!     (and its inverse transpose to the velocities); it is upper
!     triangular, and unchanged when it was
!
subroutine deform_box(istep,tbox)
   use boxes
   use math     ,only: radian
   use tinheader ,only:re_p
   implicit none
   integer, intent(in) :: istep
   real(r_p), intent(inout) :: tbox(3,3)
   real(r_p) lold(3,3),lnew(3,3),linv(3,3),scale(3)
   logical scaling
!
!     the rows of lvec are the lattice vectors
!
   lold = lvec
   lnew = matmul(lold,transpose(tbox))
   scale(1) = xbox
   scale(2) = ybox
   scale(3) = zbox
   xbox = sqrt(dot_product(lnew(1,:),lnew(1,:)))
   ybox = sqrt(dot_product(lnew(2,:),lnew(2,:)))
   zbox = sqrt(dot_product(lnew(3,:),lnew(3,:)))
!
!     a scaling keeps the angles (exactly, without round-off drift)
!
   scaling = count(tbox.ne.0.0_re_p).eq.3 .and. tbox(1,1).eq.tbox(2,2)&
      &.and. tbox(1,1).eq.tbox(3,3)
   if (monoclinic .and. .not.scaling) then
      beta = radian*acos(dot_product(lnew(1,:),lnew(3,:))/(xbox*zbox))
   else if (triclinic .and. .not.scaling) then
      alpha = radian*acos(dot_product(lnew(2,:),lnew(3,:))/(ybox*zbox))
      beta = radian*acos(dot_product(lnew(1,:),lnew(3,:))/(xbox*zbox))
      gamma = radian*acos(dot_product(lnew(1,:),lnew(2,:))/(xbox*ybox))
   end if
   scale(1) = xbox/scale(1)
   scale(2) = ybox/scale(2)
   scale(3) = zbox/scale(3)
!$acc update device(xbox,ybox,zbox,alpha,beta,gamma) async
   call lattice
!
!     the deformation in Tinker's orientation: lvec = lold tbox^T, with
!     the inverse of the lower triangular lold
!
   linv = 0.0_re_p
   linv(1,1) = 1.0_re_p/lold(1,1)
   linv(2,2) = 1.0_re_p/lold(2,2)
   linv(3,3) = 1.0_re_p/lold(3,3)
   linv(2,1) = -lold(2,1)*linv(1,1)*linv(2,2)
   linv(3,2) = -lold(3,2)*linv(2,2)*linv(3,3)
   linv(3,1) = (lold(2,1)*lold(3,2) - lold(2,2)*lold(3,1))&
      &*linv(1,1)*linv(2,2)*linv(3,3)
   tbox = transpose(matmul(linv,lvec))
!
!   also rescale xbegproc, xendproc...
!
   call ddpme3dnptaniso(scale,istep)
end subroutine deform_box
