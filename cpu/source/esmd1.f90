!
!          ###    ##    ##    ###
!         #       # #  # #    #  ##
!        #        #  ##  #    #    #
!         ###     #      #    #    #
!           #     #      #    #    #
!          #      #      #    #  ##
!       ###       #      #    ###
!
!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine esmd1  --  make smd calculations              ##
!     ##                                                           ##
!     ###############################################################
!
!
!> @file esmd1.f90
!> @brief Steered molecular dynamics (SMD) bias energy and forces.
!
!> @brief SMD bias on the center of mass (COM) of the SMD atoms: energy (ensmd),
!> derivatives (desmd) and virial.
!>
!> Three cases: constant velocity SMD with the spring constant SMDk along
!> the pulling direction, \f$ E = \frac{1}{2} k (v t - \Delta) ^2 \f$ with
!> \f$\Delta\f$ the COM displacement projected on the direction; the same with
!> the extra transverse spring SMDk2,
!> \f$ + \frac{1}{2} k_2 (|\mathbf{R}-\mathbf{R}_0|^2 - \Delta^2) \f$;
!> constant force SMD (SMDFor), \f$ E = -F\, \mathbf{d}\cdot(\mathbf{R}-
!> \mathbf{R}_0) \f$. The COM force is redistributed on the SMD atoms by
!> mass weighting; the virial is the COM displacement times the gradient.
!> The energy is counted on rank 0 only (it is zero on the other ranks), as
!> the sum over the processes must count it once. The rank
!> smdprocprint sends the COM position and force to rank 0, which appends
!> them to SMD_output.dat every SMDoutputFreq steps (point to point MPI
!> communication).
!>
!> Reference: F. Celerse, L. Lagardere, E. Derat and J.-P. Piquemal,
!> "Massively Parallel Implementation of Steered Molecular Dynamics in
!> Tinker-HP: Comparisons of Polarizable and Non-Polarizable Simulations of
!> Realistic Systems", J. Chem. Theory Comput. 15 (6), 3694-3709 (2019).
!> @ingroup freeenergy
subroutine esmd1
   use msmd
   use potent
   use deriv
   use energi
   use atmtyp
   use atoms
   use domdec
   use inform
   use iounit
   use virial
   use mpi
   implicit none
   character(len=100)::file_name1
   character(len=1)::num1
   character(len=2)::num2
   character(len=3)::num3
   character(len=4)::num4
   character(len=5)::num5
   character(len=6)::num6
   character(len=7)::num7

   real*8 diffx, diffy, diffz
   real*8 diff, diff2
   real*8 vxx,vyy,vzz
   real*8 vyx,vzx,vzy
   real*8 buffers(7),buffer(7)
   integer ierr,reqrec,reqsend,STATUS(MPI_STATUS_SIZE),tagmpi
   integer a,b,c,j



   integer ib
!
   if (deb_Path) write(iout,*), 'esmd1 '
!
!
!     SMD storage: initialization
!
   stock_dedx = 0.0d0
   stock_dedy = 0.0d0
   stock_dedz = 0.0d0
   stock_ensmd = 0.0d0
!
!###########################################
!###########################################
!#### Case of the constant velocity SMD ####
!###########################################
!###########################################
!
!####################################
!#### Case where only k1 is used ####
!####################################
!
   if (use_smd_velconst .and. .not. use_smdk2) then  ! LOOP1 CVSMDK1
!
!     Initial SMD force calculation according to the current COM
!
      diffx = (cur_xcom - xcom)*xdir
      diffy = (cur_ycom - ycom)*ydir
      diffz = (cur_zcom - zcom)*zdir
      diff = diffx + diffy + diffz
!
      com_dedx = SMDk*xdir*(SMDVel*tsmd - diff)
      com_dedy = SMDk*ydir*(SMDVel*tsmd - diff)
      com_dedz = SMDk*zdir*(SMDVel*tsmd - diff)
!
!     Initial SMD energy calculation according to the current COM
!
      ensmd = 0.5d0*SMDk*(SMDVel*tsmd - diff)**2
!
!     Storage for printing
!     => Mandatory if integrator != VERLET (so multitimestep)
!
      stock_dedx = stock_dedx + com_dedx
      stock_dedy = stock_dedy + com_dedy
      stock_dedz = stock_dedz + com_dedz
      stock_ensmd = stock_ensmd + ensmd
!
!     the proc of rank 'smdprocprint' sends the info to the rank 0
!     (nothing to send when rank 0 holds the first SMD atom itself)
!
      if (rank.eq.smdprocprint .and. smdprocprint.ne.0) then
         buffers(1) = cur_xcom
         buffers(2) = cur_ycom
         buffers(3) = cur_zcom
         buffers(4) = stock_dedx
         buffers(5) = stock_dedy
         buffers(6) = stock_dedz
         buffers(7) = curmtotcom
         tagmpi = rank+1
         call MPI_ISEND(buffers,7,MPI_REAL8,0,tagmpi,COMM_TINKER,&
         &reqsend,ierr)
         call MPI_WAIT(reqsend,status,ierr)
      else if (rank.eq.0 .and. smdprocprint.ne.0) then
         tagmpi = smdprocprint+1
         call MPI_IRECV(buffer,7,MPI_REAL8,smdprocprint,tagmpi,&
         &COMM_TINKER,reqrec,ierr)
         call MPI_WAIT(reqrec,status,ierr)
         cur_xcom = buffer(1)
         cur_ycom = buffer(2)
         cur_zcom = buffer(3)
         stock_dedx = buffer(4)
         stock_dedy = buffer(5)
         stock_dedz = buffer(6)
         curmtotcom = buffer(7)
      end if
!
!     SMD output data
!
      if (rank==0) then
         c = modulo(tpass,SMDoutputFreq)
         if (c == 0) then          ! LOOPA
            open (ismdout,file='SMD_output.dat',position='append',&
            &action="write",status='old')
            write (ismdout,45)  tsmd,cur_xcom,cur_ycom,cur_zcom,&
            &stock_dedx,stock_dedy,stock_dedz
45          format ('SMD',1x,f15.5,3f10.4,3f10.4)
            close(ismdout)
         end if                    ! END LOOPB
      end if
!
!     Redistribution on each SMD atoms forming the COM
!
      do a = 1, nsmdloc     ! LOOP2 CVSMDK2
         b = nsmdglob(a)
         ib = loc(b)
!
         dedx(b) = (mass(b)/curmtotcom)*com_dedx
         dedy(b) = (mass(b)/curmtotcom)*com_dedy
         dedz(b) = (mass(b)/curmtotcom)*com_dedz
!
!     Incrementation of the derivative terms
!
         desmd(1,ib) = desmd(1,ib) - dedx(b)
         desmd(2,ib) = desmd(2,ib) - dedy(b)
         desmd(3,ib) = desmd(3,ib) - dedz(b)
!
!     Increment the internal virial tensor components
!     (COM displacement times the gradient, -dedx)
!
         vxx = -(cur_xcom - xcom)*dedx(b)
         vyx = -(cur_ycom - ycom)*dedx(b)
         vzx = -(cur_zcom - zcom)*dedx(b)
         vyy = -(cur_ycom - ycom)*dedy(b)
         vzy = -(cur_zcom - zcom)*dedy(b)
         vzz = -(cur_zcom - zcom)*dedz(b)
         vir(1,1) = vir(1,1) + vxx
         vir(2,1) = vir(2,1) + vyx
         vir(3,1) = vir(3,1) + vzx
         vir(1,2) = vir(1,2) + vyx
         vir(2,2) = vir(2,2) + vyy
         vir(3,2) = vir(3,2) + vzy
         vir(1,3) = vir(1,3) + vzx
         vir(2,3) = vir(2,3) + vzy
         vir(3,3) = vir(3,3) + vzz
      end do
!
!##########################################
!#### Write results in the outputfile ####
!##########################################
!
      do a = 1, ncsmd
         b = tcsmd(a)
!
!     Check of the atom
!
         do j = 1, atfol   ! LOOP3 CVSMDK1
            if (b.eq.tabatfol(j)) then        ! LOOP4 CVSMDK1
!
!     Checking with respect of the SMDOUTPUTFREQ
!
               c = modulo(tpass,SMDoutputFreq)
               if (c == 0) then      ! LOOP5 CVSMDK1
!
!     Write in the SMD_output file
!
                  if (use_atfol) then ! LOOP 6
                     if (b .lt. 10) then
                        write(num1,'(i1)') b
                        file_name1 = "SMD"//num1//".dat"
                        open (1000+b,file=file_name1,position='append',&
                        &action="write",status='old')
                        write (1000+b,fmt='(i6,f15.5,f12.5,f12.5,&
                        &               f12.5,f12.5,f12.5,f12.5)')&
                        &type(b), tsmd, x(b), y(b), z(b),&
                        &(mass(b)/curmtotcom)*stock_dedx,&
                        &(mass(b)/curmtotcom)*stock_dedy,&
                        &(mass(b)/curmtotcom)*stock_dedz
                        close(1000+b)
                     end if
                     if (b .ge. 10 .and. b .lt. 100) then
                        write(num2,'(i2)') b
                        file_name1 = "SMD"//num2//".dat"
                        open (1000+b,file=file_name1,position='append',&
                        &action="write",status='old')
                        write (1000+b,fmt='(i6,f15.5,f12.5,f12.5,&
                        &               f12.5,f12.5,f12.5,f12.5)')&
                        &type(b), tsmd, x(b), y(b), z(b),&
                        &(mass(b)/curmtotcom)*stock_dedx,&
                        &(mass(b)/curmtotcom)*stock_dedy,&
                        &(mass(b)/curmtotcom)*stock_dedz
                        close(1000+b)
                     end if
                     if (b .ge. 100 .and. b .lt. 1000) then
                        write(num3,'(i3)') b
                        file_name1 = "SMD"//num3//".dat"
                        open (1000+b,file=file_name1,position='append',&
                        &action="write",status='old')
                        write (1000+b,fmt='(i6,f15.5,f12.5,f12.5,&
                        &               f12.5,f12.5,f12.5,f12.5)')&
                        &type(b), tsmd, x(b), y(b), z(b),&
                        &(mass(b)/curmtotcom)*stock_dedx,&
                        &(mass(b)/curmtotcom)*stock_dedy,&
                        &(mass(b)/curmtotcom)*stock_dedz
                        close(1000+b)
                     end if
                     if (b .ge. 1000 .and. b .lt. 10000) then
                        write(num4,'(i4)') b
                        file_name1 = "SMD"//num4//".dat"
                        open (1000+b,file=file_name1,position='append',&
                        &action="write",status='old')
                        write (1000+b,fmt='(i6,f15.5,f12.5,f12.5,&
                        &               f12.5,f12.5,f12.5,f12.5)')&
                        &type(b), tsmd, x(b), y(b), z(b),&
                        &(mass(b)/curmtotcom)*stock_dedx,&
                        &(mass(b)/curmtotcom)*stock_dedy,&
                        &(mass(b)/curmtotcom)*stock_dedz
                        close(1000+b)
                     end if
                     if (b .ge. 10000 .and. b .lt. 100000) then
                        write(num5,'(i5)') b
                        file_name1 = "SMD"//num5//".dat"
                        open (1000+b,file=file_name1,position='append',&
                        &action="write",status='old')
                        write (1000+b,fmt='(i6,f15.5,f12.5,f12.5,&
                        &               f12.5,f12.5,f12.5,f12.5)')&
                        &type(b), tsmd, x(b), y(b), z(b),&
                        &(mass(b)/curmtotcom)*stock_dedx,&
                        &(mass(b)/curmtotcom)*stock_dedy,&
                        &(mass(b)/curmtotcom)*stock_dedz
                        close(1000+b)
                     end if
                     if (b .ge. 100000 .and. b .lt. 1000000) then
                        write(num6,'(i6)') b
                        file_name1 = "SMD"//num6//".dat"
                        open (1000+b,file=file_name1,position='append',&
                        &action="write",status='old')
                        write (1000+b,fmt='(i6,f15.5,f12.5,f12.5,&
                        &               f12.5,f12.5,f12.5,f12.5)')&
                        &type(b), tsmd, x(b), y(b), z(b),&
                        &(mass(b)/curmtotcom)*stock_dedx,&
                        &(mass(b)/curmtotcom)*stock_dedy,&
                        &(mass(b)/curmtotcom)*stock_dedz
                        close(1000+b)
                     end if
                     if (b .ge. 1000000 .and. b .lt. 10000000) then
                        write(num7,'(i7)') b
                        file_name1 = "SMD"//num7//".dat"
                        open (1000+b,file=file_name1,position='append',&
                        &action="write",status='old')
                        write (1000+b,fmt='(i6,f15.5,f12.5,f12.5,&
                        &               f12.5,f12.5,f12.5,f12.5)')&
                        &type(b), tsmd, x(b), y(b), z(b),&
                        &(mass(b)/curmtotcom)*stock_dedx,&
                        &(mass(b)/curmtotcom)*stock_dedy,&
                        &(mass(b)/curmtotcom)*stock_dedz
                        close(1000+b)
                     end if
                  end if ! END LOOP 6
               end if ! END LOOP5 CVSMDK1
            end if    ! END LOOP4 CVSMDK1
         end do        ! END LOOP3 CVSMDK1
      end do        ! END LOOP2 CVSMDK1
!
   end if    ! END LOOP1 CVSMDK1
!
!#######################################
!#### Case where k2 is used with k1 ####
!#######################################
!
   if (use_smd_velconst .and. use_smdk2) then
!
!     Initial SMD force calculation according to the current COM
!
      diffx = (cur_xcom - xcom)*xdir
      diffy = (cur_ycom - ycom)*ydir
      diffz = (cur_zcom - zcom)*zdir
      diff = diffx + diffy + diffz
!
      com_dedx = SMDk*xdir*(SMDVel*tsmd - diff)
      com_dedy = SMDk*ydir*(SMDVel*tsmd - diff)
      com_dedz = SMDk*zdir*(SMDVel*tsmd - diff)
!
!     Initial SMD energy calculation according to the current COM
!
      ensmd = 0.5d0*SMDk*(SMDVel*tsmd - diff)**2
!
!     Calculation of the derivative components of k2
!
!     #Part 1: Contribution without the motion#
      com_dedx = com_dedx - SMDk2*(cur_xcom - xcom)
      com_dedy = com_dedy - SMDk2*(cur_ycom - ycom)
      com_dedz = com_dedz - SMDk2*(cur_zcom - zcom)
!
!     #Part 2: Contribution with the motion#
!
      com_dedx = com_dedx + (SMDk2*diff*xdir)
      com_dedy = com_dedy + (SMDk2*diff*ydir)
      com_dedz = com_dedz + (SMDk2*diff*zdir)
!
!     SMD energy calculation according to the current COM and k2
!
!     (squared COM displacement; minus diff**2, its transverse part)
!
      diff2 = (cur_xcom - xcom)**2 + (cur_ycom - ycom)**2 +&
      &(cur_zcom - zcom)**2
      ensmd = ensmd + 0.5d0*SMDk2*(diff2 - (diff)**2)
!
!     Storage for printing
!     => Mandatory if integrator != VERLET (so multitimestep)
!
      stock_dedx = stock_dedx + com_dedx
      stock_dedy = stock_dedy + com_dedy
      stock_dedz = stock_dedz + com_dedz
      stock_ensmd = stock_ensmd + ensmd
!
!     the proc of rank 'smdprocprint' sends the info to the rank 0
!     (nothing to send when rank 0 holds the first SMD atom itself)
!
      if (rank.eq.smdprocprint .and. smdprocprint.ne.0) then
         buffers(1) = cur_xcom
         buffers(2) = cur_ycom
         buffers(3) = cur_zcom
         buffers(4) = stock_dedx
         buffers(5) = stock_dedy
         buffers(6) = stock_dedz
         buffers(7) = curmtotcom
         tagmpi = rank+1
         call MPI_ISEND(buffers,7,MPI_REAL8,0,tagmpi,COMM_TINKER,&
         &reqsend,ierr)
         call MPI_WAIT(reqsend,status,ierr)
      else if (rank.eq.0 .and. smdprocprint.ne.0) then
         tagmpi = smdprocprint+1
         call MPI_IRECV(buffer,7,MPI_REAL8,smdprocprint,tagmpi,&
         &COMM_TINKER,reqrec,ierr)
         call MPI_WAIT(reqrec,status,ierr)
         cur_xcom = buffer(1)
         cur_ycom = buffer(2)
         cur_zcom = buffer(3)
         stock_dedx = buffer(4)
         stock_dedy = buffer(5)
         stock_dedz = buffer(6)
         curmtotcom = buffer(7)
      end if
!
!     SMD output data
!
      if (rank==0) then
         c = modulo(tpass,SMDoutputFreq)
         if (c == 0) then          ! LOOPA
            open (ismdout,file='SMD_output.dat',position='append',&
            &action="write",status='old')
            write (ismdout,48)  tsmd,cur_xcom,cur_ycom,cur_zcom,&
            &stock_dedx,stock_dedy,stock_dedz
48          format ('SMD',1x,f15.5,3f10.4,3f10.4)
            close(ismdout)
         end if                    ! END LOOPB
      end if
!
!     Redistribution on each SMD atoms forming the COM
!
      do a = 1, nsmdloc     ! LOOP2 CVSMDK2
         b = nsmdglob(a)
         ib = loc(b)
!
         dedx(b) = (mass(b)/curmtotcom)*com_dedx
         dedy(b) = (mass(b)/curmtotcom)*com_dedy
         dedz(b) = (mass(b)/curmtotcom)*com_dedz
!
!     Incrementation of the derivative terms
!
         desmd(1,ib) = desmd(1,ib) - dedx(b)
         desmd(2,ib) = desmd(2,ib) - dedy(b)
         desmd(3,ib) = desmd(3,ib) - dedz(b)
!
!     Increment the internal virial tensor components
!     (COM displacement times the gradient, -dedx)
!
         vxx = -(cur_xcom - xcom)*dedx(b)
         vyx = -(cur_ycom - ycom)*dedx(b)
         vzx = -(cur_zcom - zcom)*dedx(b)
         vyy = -(cur_ycom - ycom)*dedy(b)
         vzy = -(cur_zcom - zcom)*dedy(b)
         vzz = -(cur_zcom - zcom)*dedz(b)
         vir(1,1) = vir(1,1) + vxx
         vir(2,1) = vir(2,1) + vyx
         vir(3,1) = vir(3,1) + vzx
         vir(1,2) = vir(1,2) + vyx
         vir(2,2) = vir(2,2) + vyy
         vir(3,2) = vir(3,2) + vzy
         vir(1,3) = vir(1,3) + vzx
         vir(2,3) = vir(2,3) + vzy
         vir(3,3) = vir(3,3) + vzz
      end do
!
!##########################################
!#### Writte results in the outputfile ####
!##########################################
!
      do a = 1, ncsmd
         b = tcsmd(a)
!
!     Check of the use of CVSMD
!
         do j = 1, atfol
            if (b.eq.tabatfol(j)) then
!
!     Checking with respect of the SMDOUTPUTFREQ
!
               c = modulo(tpass,SMDoutputFreq)
               if (c == 0) then
!
!     Write in the SMD_output file
!
                  if (use_atfol) then
                     if (b .lt. 10) then
                        write(num1,'(i1)') b
                        file_name1 = "SMD"//num1//".dat"
                        open (1000+b,file=file_name1,position='append',&
                        &action="write",status='old')
                        write (1000+b,fmt='(i6,f15.5,f12.5,f12.5,&
                        &               f12.5,f12.5,f12.5,f12.5)')&
                        &type(b), tsmd, x(b), y(b), z(b),&
                        &(mass(b)/curmtotcom)*stock_dedx,&
                        &(mass(b)/curmtotcom)*stock_dedy,&
                        &(mass(b)/curmtotcom)*stock_dedz
                        close(1000+b)
                     end if
                     if (b .ge. 10 .and. b .lt. 100) then
                        write(num2,'(i2)') b
                        file_name1 = "SMD"//num2//".dat"
                        open (1000+b,file=file_name1,position='append',&
                        &action="write",status='old')
                        write (1000+b,fmt='(i6,f15.5,f12.5,f12.5,&
                        &               f12.5,f12.5,f12.5,f12.5)')&
                        &type(b), tsmd, x(b), y(b), z(b),&
                        &(mass(b)/curmtotcom)*stock_dedx,&
                        &(mass(b)/curmtotcom)*stock_dedy,&
                        &(mass(b)/curmtotcom)*stock_dedz
                        close(1000+b)
                     end if
                     if (b .ge. 100 .and. b .lt. 1000) then
                        write(num3,'(i3)') b
                        file_name1 = "SMD"//num3//".dat"
                        open (1000+b,file=file_name1,position='append',&
                        &action="write",status='old')
                        write (1000+b,fmt='(i6,f15.5,f12.5,f12.5,&
                        &               f12.5,f12.5,f12.5,f12.5)')&
                        &type(b), tsmd, x(b), y(b), z(b),&
                        &(mass(b)/curmtotcom)*stock_dedx,&
                        &(mass(b)/curmtotcom)*stock_dedy,&
                        &(mass(b)/curmtotcom)*stock_dedz
                        close(1000+b)
                     end if
                     if (b .ge. 1000 .and. b .lt. 10000) then
                        write(num4,'(i4)') b
                        file_name1 = "SMD"//num4//".dat"
                        open (1000+b,file=file_name1,position='append',&
                        &action="write",status='old')
                        write (1000+b,fmt='(i6,f15.5,f12.5,f12.5,&
                        &               f12.5,f12.5,f12.5,f12.5)')&
                        &type(b), tsmd, x(b), y(b), z(b),&
                        &(mass(b)/curmtotcom)*stock_dedx,&
                        &(mass(b)/curmtotcom)*stock_dedy,&
                        &(mass(b)/curmtotcom)*stock_dedz
                        close(1000+b)
                     end if
                     if (b .ge. 10000 .and. b .lt. 100000) then
                        write(num5,'(i5)') b
                        file_name1 = "SMD"//num5//".dat"
                        open (1000+b,file=file_name1,position='append',&
                        &action="write",status='old')
                        write (1000+b,fmt='(i6,f15.5,f12.5,f12.5,&
                        &               f12.5,f12.5,f12.5,f12.5)')&
                        &type(b), tsmd, x(b), y(b), z(b),&
                        &(mass(b)/curmtotcom)*stock_dedx,&
                        &(mass(b)/curmtotcom)*stock_dedy,&
                        &(mass(b)/curmtotcom)*stock_dedz
                        close(1000+b)
                     end if
                     if (b .ge. 100000 .and. b .lt. 1000000) then
                        write(num6,'(i6)') b
                        file_name1 = "SMD"//num6//".dat"
                        open (1000+b,file=file_name1,position='append',&
                        &action="write",status='old')
                        write (1000+b,fmt='(i6,f15.5,f12.5,f12.5,&
                        &               f12.5,f12.5,f12.5,f12.5)')&
                        &type(b), tsmd, x(b), y(b), z(b),&
                        &(mass(b)/curmtotcom)*stock_dedx,&
                        &(mass(b)/curmtotcom)*stock_dedy,&
                        &(mass(b)/curmtotcom)*stock_dedz
                        close(1000+b)
                     end if
                     if (b .ge. 1000000 .and. b .lt. 10000000) then
                        write(num7,'(i7)') b
                        file_name1 = "SMD"//num7//".dat"
                        open (1000+b,file=file_name1,position='append',&
                        &action="write",status='old')
                        write (1000+b,fmt='(i6,f15.5,f12.5,f12.5,&
                        &               f12.5,f12.5,f12.5,f12.5)')&
                        &type(b), tsmd, x(b), y(b), z(b),&
                        &(mass(b)/curmtotcom)*stock_dedx,&
                        &(mass(b)/curmtotcom)*stock_dedy,&
                        &(mass(b)/curmtotcom)*stock_dedz
                        close(1000+b)
                     end if
                  end if
               end if
            end if
         end do
      end do
   end if
!
!##########################################
!#### End of the Constant Velocity SMD ####
!##########################################
!
!########################################
!########################################
!#### Case of the constant force SMD ####
!########################################
!########################################
!
!
   if (use_smd_forconst) then
!
!     Initial SMD force calculation according to the current COM
!
      com_dedx = xdir*SMDFor
      com_dedy = ydir*SMDFor
      com_dedz = zdir*SMDFor
!
!     Initial SMD energy calculation according to the current COM
!     (E = -F dir.(R - R0), the COM force being +F dir; R0 = xcom, ycom,
!     zcom is zero in this mode)
!
      ensmd = -SMDFor*(xdir*(cur_xcom - xcom) + ydir*(cur_ycom - ycom) +&
      &zdir*(cur_zcom - zcom))
!
!     SMD output data
!
      if (rank==0) then
         c = modulo(tpass,SMDoutputFreq)
         if (c == 0) then          ! LOOPA
            open (ismdout,file='SMD_output.dat',position='append',&
            &action="write",status='old')
            write (ismdout,51)  tsmd,cur_xcom,cur_ycom,cur_zcom
51          format ('SMD',1x,f15.5,3f10.4)
            close (ismdout)
         end if                    ! END LOOPB
      end if
!
!     Redistribution on each SMD atoms forming the COM
!
      do a = 1, nsmdloc
         b = nsmdglob(a)
         ib = loc(b)
         dedx(b) = (mass(b)/curmtotcom)*com_dedx
         dedy(b) = (mass(b)/curmtotcom)*com_dedy
         dedz(b) = (mass(b)/curmtotcom)*com_dedz
!
!     Incrementation of the derivative terms
!
         desmd(1,ib) = desmd(1,ib) - dedx(b)
         desmd(2,ib) = desmd(2,ib) - dedy(b)
         desmd(3,ib) = desmd(3,ib) - dedz(b)
!
!     Incrementation of the Virial
!     (COM displacement times the gradient, -dedx, as above)
!
         vxx = -(cur_xcom - xcom)*dedx(b)
         vyx = -(cur_ycom - ycom)*dedx(b)
         vzx = -(cur_zcom - zcom)*dedx(b)
         vyy = -(cur_ycom - ycom)*dedy(b)
         vzy = -(cur_zcom - zcom)*dedy(b)
         vzz = -(cur_zcom - zcom)*dedz(b)
         vir(1,1) = vir(1,1) + vxx
         vir(2,1) = vir(2,1) + vyx
         vir(3,1) = vir(3,1) + vzx
         vir(1,2) = vir(1,2) + vyx
         vir(2,2) = vir(2,2) + vyy
         vir(3,2) = vir(3,2) + vzy
         vir(1,3) = vir(1,3) + vzx
         vir(2,3) = vir(2,3) + vzy
         vir(3,3) = vir(3,3) + vzz
      end do
!
!#######################################
!#### End of the Constant Force SMD ####
!#######################################
   end if
!
!##############################
!#### END OF THE PROCEDURE ####
!##############################
!
!
!     the SMD energy is a global quantity, the same on all the processes:
!     count it once in the sum of the energies over the processes
!
   if (rank.ne.0) ensmd = 0.0d0
!
!     Incrementation of the tpass counter
!     => +1 each times one enters in !
!
   tpass = tpass + 1
!
   tsmd = tsmd + SMDdt
   return
end
!
!> @brief SMD bias energy only (ensmd), for energy(): the bias of esmd1 for
!> the current positions, at the time of the last esmd1 call (that of the
!> gradient compared to it, e.g. by the Monte Carlo barostat).
!>
!> Zero before the first esmd1 call (no SMD time yet: programs without
!> dynamics, such as bar or analyze, are left without the bias).
!> The center of mass is computed from the positions of the owners of the
!> SMD atoms (MPI_ALLREDUCE over COMM_TINKER, so all the processes must
!> call it), since the positions may have changed since the last ksmd
!> update. No output, no communication to rank 0, and tsmd and tpass are
!> left unchanged. As in esmd1, the energy is counted on rank 0 only.
!> @ingroup freeenergy
subroutine esmd
   use atmtyp
   use atoms
   use domdec
   use energi
   use msmd
   use potent
   use mpi
   implicit none
   integer i,j,ierr
   real*8 comsum(4),tbias
   real*8 dxcom,dycom,dzcom
   real*8 diff,diff2
!
   ensmd = 0.0d0
   if (tpass.eq.0) return
   comsum = 0.0d0
   do i = 1, ncsmd
      j = tcsmd(i)
      if (repart(j).ne.rank) cycle
      comsum(1) = comsum(1) + x(j)*mass(j)
      comsum(2) = comsum(2) + y(j)*mass(j)
      comsum(3) = comsum(3) + z(j)*mass(j)
      comsum(4) = comsum(4) + mass(j)
   end do
   if (nproc.gt.1) then
      call MPI_ALLREDUCE(MPI_IN_PLACE,comsum,4,MPI_REAL8,MPI_SUM,&
      &COMM_TINKER,ierr)
   end if
   if (rank.ne.0) return
!
!     COM displacement and its projection on the direction
!
   dxcom = comsum(1)/comsum(4) - xcom
   dycom = comsum(2)/comsum(4) - ycom
   dzcom = comsum(3)/comsum(4) - zcom
   diff = dxcom*xdir + dycom*ydir + dzcom*zdir
!
!     time of the last esmd1 call (esmd1 increments tsmd after use)
!
   tbias = tsmd - SMDdt
!
   if (use_smd_velconst) then
      ensmd = 0.5d0*SMDk*(SMDVel*tbias - diff)**2
      if (use_smdk2) then
         diff2 = dxcom**2 + dycom**2 + dzcom**2
         ensmd = ensmd + 0.5d0*SMDk2*(diff2 - (diff)**2)
      end if
   end if
   if (use_smd_forconst) then
      ensmd = -SMDFor*diff
   end if
   return
end
