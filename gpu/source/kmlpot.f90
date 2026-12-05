!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ###############################################################
!     ##                                                           ##
!     ##  subroutine kmlpot  --  ML potential parameter assignment ##
!     ##                                                           ##
!     ###############################################################
!
!
!     "kmlpot" assigns Machine learning potential and
!     embedding parameters for building hybrid models
!
!
#include "tinker_precision.h"
subroutine kmlpot(init,istep)
   use mlpot
   use atoms
   use bound
   use boxes
   use chunks
   use cutoff
   use domdec
   use ewald
   use fft
   use group
   use inform
   use iounit
   use config, only: count_key, fetch_key
   use mpi
   use pme
   use potent
   use sizes     ,only: tinkerdebug
   use status, only: failed, status_t
   use tinheader
   use tinMemory
   use usage
   implicit none
   integer istep
   logical init
   integer i,j,k,occurrence_index
   integer next,gnumml,nloc_cap
   integer iproc,iglob,iloc,idomlen,ibufbeg
   integer nfixed
   integer, allocatable :: fixed(:)
   real(t_p) distcut,d,mcell
   character(:), allocatable :: value
   character*25 word
   character*240 text
   character*240 string
   type(status_t) :: key_status

   if (deb_Path) write(*,*) ' >> kmlpot init',init,' step',istep
   if (init) then

      mlpotscale      = 1.0_ti_p
      mlqtot         = 0.0_ti_p
      mlqligand      = 0.0_ti_p
      ml_pos_buffer  = 10
      ml_port = 0
      gc_stride = 1000
      ml_embedding_mode=1
      model_file = ''
      forces_key2 = ''
      virial_keys2 = ''
      ml_force_max = 0.0
   !
   !     parse the line to extract any possible keyword
   !
      do occurrence_index = 1, count_key('ML-QTOT')
         call fetch_key ('ML-QTOT',mlqtot,key_status,occurrence=occurrence_index)
         if (failed(key_status)) then
            if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
            abort = .true.
            cycle
         end if
         if (ranktot == 0) then
            write(*,*) 'ML-QTOT = ',mlqtot
         end if
      end do
      do occurrence_index = 1, count_key('ML-QLIGAND')
         call fetch_key ('ML-QLIGAND',mlqligand,key_status,occurrence=occurrence_index)
         if (failed(key_status)) then
            if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
            abort = .true.
            cycle
         end if
         if (ranktot == 0) then
            write(*,*) 'ML-QLIGAND = ',mlqligand
         end if
      end do
      do occurrence_index = 1, count_key('ML-PORT')
         call fetch_key ('ML-PORT',ml_port,key_status,occurrence=occurrence_index)
         if (failed(key_status)) then
            if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
            abort = .true.
         end if
      end do
      do occurrence_index = 1, count_key('GC-STRIDE')
         call fetch_key ('GC-STRIDE',gc_stride,key_status,occurrence=occurrence_index)
         if (failed(key_status)) then
            if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
            abort = .true.
         end if
      end do
!
!     the ML interface collects garbage every gc_stride calls (a modulo)
!
      if (gc_stride .lt. 1) then
         if (rank.eq.0) write (iout,'(/,a)')  ' KMLPOT  --  GC-STRIDE Must'//&
            &' Be a Positive Number of ML Calls'
         abort = .true.
      end if
      do occurrence_index = 1, count_key('ML-POS-BUFFER')
         call fetch_key ('ML-POS-BUFFER',ml_pos_buffer,key_status,occurrence=occurrence_index)
         if (failed(key_status)) then
            if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
            abort = .true.
         end if
      end do
      do occurrence_index = 1, count_key('ML-MODEL')
         call fetch_key ('ML-MODEL',string,key_status,occurrence=occurrence_index)
         if (failed(key_status)) then
            if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
            abort = .true.
            cycle
         end if
         next = 1
         call getstring (string,model_file,next)
         if (next .eq. 1)  call gettext (string,model_file,next)
         model_file_cur = model_file
      end do
      do occurrence_index = 1, count_key('ML-MODEL2')
         if (.not.use_dmts) then
           if (rank.eq.0) then
           write(*,*) 'ML-MODEL2 definition requires DMTS usage'
           end if
           call fatal
         end if
         call fetch_key ('ML-MODEL2',string,key_status,occurrence=occurrence_index)
         if (failed(key_status)) then
            if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
            abort = .true.
            cycle
         end if
         next = 1
         call getstring (string,model_file2,next)
         if (next .eq. 1)  call gettext (string,model_file2,next)
      end do
      do occurrence_index = 1, count_key('ML-FORCES-KEY2')
         if (.not.use_dmts) then
            if (ranktot.eq.0) write(0,*) 'ML-FORCES-KEY2 requires DMTS usage'
            call fatal
         end if
         call fetch_key ('ML-FORCES-KEY2',string,key_status,occurrence=occurrence_index)
         if (failed(key_status)) then
            if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
            abort = .true.
            cycle
         end if
         next = 1
         call gettext (string,forces_key2,next)
      end do
      do occurrence_index = 1, count_key('ML-VIRIAL-KEY2')
         if (.not.use_dmts) then
            if (ranktot.eq.0) write(0,*) 'ML-VIRIAL-KEY2 requires DMTS usage'
            call fatal
         end if
         call fetch_key ('ML-VIRIAL-KEY2',string,key_status,occurrence=occurrence_index)
         if (failed(key_status)) then
            if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
            abort = .true.
            cycle
         end if
         if (index(string,'#') > 0) string = string(:index(string,'#')-1)
         virial_keys2 = adjustl(string)
      end do
      do occurrence_index = 1, count_key('ML-FORCE-MAX')
         if (.not.use_dmts) then
            if (ranktot.eq.0) write(0,*) 'ML-FORCE-MAX requires DMTS usage'
            call fatal
         end if
         call fetch_key ('ML-FORCE-MAX',ml_force_max,key_status,occurrence=occurrence_index)
         if (failed(key_status)) then
            if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
            abort = .true.
            cycle
         end if
         if (ml_force_max <= 0.0) then
            if (ranktot.eq.0) write(0,*) 'Error: Invalid ML-FORCE-MAX'
            call fatal
         end if
      end do

      if (.not.use_mlpot) return

      if (mlpotcut <= 0) then
         if (ranktot==0) write(*,*) 'Error: MLPOT-CUTOFF was not set'
         call fatal
      endif

      if(use_ml_embedding .AND. (.not. use_group)) then
         if(ranktot==0) then
            write(0,*) 'ML embedding requires the group 1 to be defined'
            call fatal
         endif
      endif

      if (ranktot.eq.0.and.use_ml_embedding) then
         write(*,"(/,A)") ' --- TinkerHP : USING ML EMBEDDING'
      end if

      if (use_dmts) then
        if (ranktot.eq.0) then
          write(*,"(/,A,A,' ',A)") ' --- TinkerHP : DMTS integration with ',trim(model_file),trim(model_file2)
        end if
      end if

      if (use_mlpot_only) call ddpme3d
   !
   !     search keywords for MLP commands
   !
      call prmem_request(iaml,n)
      call prmem_request(laml,n)

      naml    = 0
      laml(:) = .false.
      iaml(:) = 0

      if(use_ml_embedding) then
         naml = igrp(2,1) - igrp(1,1) + 1
         if((naml<=0 .or. igrp(1,i)==0) .and. ranktot==0) then
            write(0,*) 'ML embedding requires the group 1 to be defined'
            call fatal
         endif
         do i=1,naml
            iaml(i)  = kgrp(igrp(1,1)+i-1)
            laml(iaml(i)) = .true.
         enddo
         call sort (naml,iaml)

      else
         allocate(fixed(n))
         fixed(:) = 0
         nfixed   = 0

         do occurrence_index = 1, count_key('MLATOM')
            call fetch_key ('MLATOM',string,key_status,occurrence=occurrence_index)
            if (failed(key_status)) then
               if (rank.eq.0) write (iout,'(/,1x,a)') trim(key_status%message)
               abort = .true.
               cycle
            end if
            read (string,*,err=20,end=20)  (fixed(j),j=nfixed+1,n)
   20       continue
            do while (fixed(nfixed+1) .ne. 0)
               nfixed = nfixed + 1
               fixed(nfixed) = max(-n,min(n,fixed(nfixed)))
            end do
         end do
   !
   !     set ml atoms to those in fixed
   !
         i = 1
         do while (fixed(i) .ne. 0)
            if (fixed(i) .gt. 0) then
               j = fixed(i)
               if (use(j)) then
                  naml        = naml + 1
                  laml(j)     = .true.
                  iaml(naml)  = j
               end if
               i = i + 1
            else
               do j = abs(fixed(i)), abs(fixed(i+1))
                  if (use(j)) then
                     naml       = naml + 1
                     laml(j)    = .true.
                     iaml(naml) = j
                  end if
               end do
               i = i + 2
            end if
         end do
   !
   !     Default case
   !
         if (i.eq.1) then
            do j = 1,n
               laml(j) = .true.
               iaml(j) = j
            end do
            naml = n
         else
            call sort (naml,iaml)
         end if

      endif
!$acc update device(iaml,laml)

!$acc enter data copyin(namloc,namloc_strict)
   end if

   call kmlpot_reset(istep)


end

subroutine kmlpot_reset(istep)
   use mlpot
   use atoms
   use domdec
   use neigh
   use sizes     ,only: tinkerdebug
   use tinMemory
   use mdevice, only: main_work
#ifdef _OPENACC
   use thrust
#endif
   implicit none
   integer,intent(in)::istep
   integer i,iglob,naml_cap
   real(t_p) d,distcut
!$acc routine(distprocpart1)

   if (ranktot.eq.0.and.tinkerdebug.gt.0) then
      print*, '   >> kmlpot_reset',naml,istep
   end if

   distcut = MLpot_rfield + lbuffer

   if (mod(istep,ineigup).ne.0.or.istep.lt.0) return
   call prmem_request(amloc,nbloc,async=.true.)

!$acc serial async present(namloc)
   namloc = 0
!$acc end serial

!$acc parallel loop async default(present) &
!$acc         present(namloc)
   do i = 1,nloc
      iglob = glob(i)
      if (.not. laml(iglob)) cycle
!$acc atomic capture
      namloc   = namloc + 1
      naml_cap = namloc
!$acc end atomic
      amloc(naml_cap) = iglob
   end do

!$acc serial async present(namloc,namloc_strict)
   namloc_strict = namloc
!$acc end serial

   if (nproc>1) then
!$acc parallel loop async default(present) &
!$acc         present(namloc)
      do i = nloc+1,nbloc
         iglob = glob(i)
         if (.not. laml(iglob)) cycle
         call distprocpart1(iglob,rank,d,.true.,n,x,y,z)
         if (d.le.(distcut)) then
!$acc atomic capture
            namloc   = namloc + 1
            naml_cap = namloc
!$acc end atomic
            amloc(naml_cap) = iglob
         end if
      end do
   endif

!$acc update host(namloc,namloc_strict) async


#ifdef _OPENACC
   if (nproc.eq.1) then
!$acc wait
!$acc host_data use_device(amloc)
      call thrust_sort(amloc,namloc,main_work%stream)
!$acc end host_data
   end if
#endif

!$acc wait
   if (rank.eq.0.and.tinkerdebug.gt.0) then
      print*, '   << kmlpot_reset',naml,namloc,istep,rank
   end if

end subroutine
