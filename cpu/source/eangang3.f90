!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ################################################################
!     ##                                                            ##
!     ##  subroutine eangang3  --  angle-angle energy and analysis  ##
!     ##                                                            ##
!     ################################################################
!
!> @file eangang3.f90
!> @brief Angle-angle cross term energy and analysis.
!
!> @brief Angle-angle cross term energy (eaa), number of interactions (neaa)
!> and energy partitioned among the atoms (aeaa, all on the central atom).
!>
!> \f$E = \mathrm{aaunit}\, k_{aa}\, \Delta\theta_1 \Delta\theta_2\f$, with
!> \f$\Delta\theta_i\f$ the deviations (degrees) of the two bond angles sharing the
!> central atom from their ideal values; loop over the local angle-angle terms
!> (angangglob), scaled by the group weights if use_group.
!> @ingroup bonded
subroutine eangang3
   use action
   use analyz
   use angang
   use angle
   use angpot
   use atmlst
   use atmtyp
   use atoms
   use bound
   use domdec
   use energi
   use group
   use inform
   use iounit
   use math
   use usage
   implicit none
   integer i,k,iangang,iangangloc
   integer ia,ib,ic,id,ie
   integer ibloc
   real*8 e,dt1,dt2
   real*8 angle1,dot,cosine
   real*8 xia,yia,zia
   real*8 xib,yib,zib
   real*8 xic,yic,zic
   real*8 xid,yid,zid
   real*8 xie,yie,zie
   real*8 xab,yab,zab
   real*8 xcb,ycb,zcb
   real*8 xdb,ydb,zdb
   real*8 xeb,yeb,zeb
   real*8 rab2,rcb2
   real*8 rdb2,reb2
   real*8 fgrp
   logical proceed
   logical header,huge
!
   if (deb_Path) write(iout,*), 'eangang3 '
!
!
!
!     zero out the angle-angle cross term energy
!
   neaa = 0
   eaa = 0.0d0
   aeaa = 0.0d0
   header = .true.
!
!     find the energy of each angle-angle interaction
!
   do iangangloc = 1, nangangloc
      iangang = angangglob(iangangloc)
      i = iaa(1,iangang)
      k = iaa(2,iangang)
      ia = iang(1,i)
      ib = iang(2,i)
      ibloc = loc(ib)
      ic = iang(3,i)
      id = iang(1,k)
      ie = iang(3,k)
!
!     decide whether to compute the current interaction
!
      if (use_group)  call groups (fgrp,ia,ib,ic,id,ie,0)
      proceed = (use(ia) .or. use(ib) .or. use(ic)&
      &.or. use(id) .or. use(ie))
!
!     get the coordinates of the atoms in the angle
!
      if (proceed) then
         xia = x(ia)
         yia = y(ia)
         zia = z(ia)
         xib = x(ib)
         yib = y(ib)
         zib = z(ib)
         xic = x(ic)
         yic = y(ic)
         zic = z(ic)
         xid = x(id)
         yid = y(id)
         zid = z(id)
         xie = x(ie)
         yie = y(ie)
         zie = z(ie)
!
!     compute the values of the two bond angles
!
         xab = xia - xib
         yab = yia - yib
         zab = zia - zib
         xcb = xic - xib
         ycb = yic - yib
         zcb = zic - zib
         xdb = xid - xib
         ydb = yid - yib
         zdb = zid - zib
         xeb = xie - xib
         yeb = yie - yib
         zeb = zie - zib
         if (use_polymer) then
            call image (xab,yab,zab)
            call image (xcb,ycb,zcb)
            call image (xdb,ydb,zdb)
            call image (xeb,yeb,zeb)
         end if
         rab2 = xab*xab + yab*yab + zab*zab
         rcb2 = xcb*xcb + ycb*ycb + zcb*zcb
         rdb2 = xdb*xdb + ydb*ydb + zdb*zdb
         reb2 = xeb*xeb + yeb*yeb + zeb*zeb
         if (rab2*rcb2*rdb2*reb2 .ne. 0.0d0) then
            dot = xab*xcb + yab*ycb + zab*zcb
            cosine = dot / sqrt(rab2*rcb2)
            cosine = min(1.0d0,max(-1.0d0,cosine))
            angle1 = radian * acos(cosine)
            dt1 = angle1 - anat(i)
            dot = xdb*xeb + ydb*yeb + zdb*zeb
            cosine = dot / sqrt(rdb2*reb2)
            cosine = min(1.0d0,max(-1.0d0,cosine))
            angle1 = radian * acos(cosine)
            dt2 = angle1 - anat(k)
!
!     get the angle-angle interaction energy
!
            e = aaunit * kaa(iangang) * dt1 * dt2
!
!     scale the interaction based on its group membership
!
            if (use_group)  e = e * fgrp
!
!     increment the total angle-angle energy
!
            neaa = neaa + 1
            eaa = eaa + e
            aeaa(ibloc) = aeaa(ibloc) + e
!
!     print a message if the energy of this interaction is large
!
            huge = (e .gt. 5.0d0)
            if (debug .or. (verbose.and.huge)) then
               if (header) then
                  header = .false.
                  write (iout,10)
10                format (/,' Individual Angle-Angle Interactions :',&
                  &//,' Type',10x,'Center',6x,'Angle1',&
                  &6x,'Angle2',4x,'dAngle1',&
                  &3x,'dAngle2',6x,'Energy',/)
               end if
               write (iout,20)  ib,name(ib),ia,ic,id,ie,dt1,dt2,e
20             format (' AngAng',4x,i7,'-',a3,4i6,2f10.4,f12.4)
            end if
         end if
      end if
   end do
   return
end
