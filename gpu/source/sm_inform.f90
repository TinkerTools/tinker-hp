!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  module subInform  --  submodule for Inform                  ##
!     ##                                                              ##
!     ##################################################################
!
#include "tinker_macro.h"
submodule(inform) subInform
   use atomsMirror ,only: x,y,z,n
   use bath
   use cutoff
   use domdec ,only: rank,MasterRank&
      &,glob,nloc,nlocnl,nbloc,nproc
   use config ,only: fetch_key
   use moldyn ,only: v,a,aalt,aalt2
   use mdstuf ,only: integrate
   use mpi
   use neigh  ,only: ineigup, lbuffer
   use potent
   use polpot
   use tinMemory,only: deb_Mem=>debMem
   use usage  ,only: muse=>use
   use uprior ,only: polpred,maxualt
   use vdw    ,only: skipvdw12
   use sizes  ,only: tinkerdebug

contains

#include "convert.inc.f90"

   module subroutine Tinker_shellEnv_i(envName,envValue,defVal)
      implicit none
      character(*),intent(in):: envName
      integer,intent(in) :: defVal
      integer,intent(out):: envValue
      character*64 value
      integer length,status

      call get_environment_variable('TINKER_'//envName,value,&
         &length,status)
      envValue = defVal
      if (status.eq.0) read(value,*) envValue
   end subroutine Tinker_shellEnv_i

   module subroutine Tinker_shellEnv_f8(envName,envValue,defVal)
      implicit none
      character(*),intent(in):: envName
      real(8),intent(in) :: defVal
      real(8),intent(out):: envValue
      character*64 value
      integer length,status

      call get_environment_variable('TINKER_'//envName,value,&
         &length,status)
      envValue = defVal
      if (status.eq.0) read(value,*) envValue
   end subroutine Tinker_shellEnv_f8

   module subroutine Tinker_shellEnv_f4(envName,envValue,defVal)
      implicit none
      character(*),intent(in):: envName
      real(4),intent(in) :: defVal
      real(4),intent(out):: envValue
      character*64 value
      integer length,status

      call get_environment_variable('TINKER_'//envName,value,&
         &length,status)
      envValue = defVal
      if (status.eq.0) read(value,*) envValue
   end subroutine Tinker_shellEnv_f4

   module subroutine set_warning
      implicit none

      warning ='Warning, system moved too much since last neighbor list'&
         &//'update, try lowering nlupdate '
      sugest_vdw = 'VDW'
!$acc enter data copyin(warning,sugest_vdw)
   end subroutine set_warning

   module subroutine initDebugEnv()
      implicit none
      integer ierr,length,sav
      character*32 dvalue
      integer,parameter::success=0

      ! Default debug switch value
      deb_Path    = .false.
      deb_Force   = .false.
      deb_Energy  = .false.
      deb_Polar   = .false.
      deb_Mem     = 0
      tinkerdebug = 0
      mtc_nacc    = 0
      sav         = 0
      dd_verbose  = .true.

      ! Fetch if possible TINKER_DEBUG From environment
      call get_environment_variable("TINKER_DEBUG",dvalue,length,&
         &status=ierr)

      if (ierr.eq.success) read(dvalue,'(I16)') tinkerdebug

      sav = abs(tinkerdebug)
      if (tinkerdebug.lt.0) tinkerdebug=ior(ishft(1,31),sav)

      ! Set debug switches
      if (sav.gt.0) then
         if (btest(sav,tindPath)) then
            if (rank.eq.MasterRank) deb_Path = .true.
         end if
         if (btest(sav,tindForce )) deb_Force  = .true.
         if (btest(sav,tindEnergy)) deb_Energy = .true.
         if (btest(sav,tindAtom  )) deb_Atom   = .true.
         if (btest(sav,tinMem    )) deb_Mem    = 1
         if (btest(sav,tindPolar )) deb_Polar  = .true.
      end if

      call Tinker_shellEnv("ESSAI",tinEssai,1)

   end subroutine

   module subroutine info_dyn()
      implicit none
      integer i

13    format(A20,2I10)
14    format(A20,F15.6)
15    format(A20,3X,A16)
16    format(A20,5x,L4)
17    format(A20,G15.4E1)
18    format(A20,A15,A6,I3)

      print 13, 'natoms', n
      print 15, 'integrator', integrate
      if (n.ne.nbloc) print 13, 'nbloc', nbloc
      print 13, 'natoms loc/nl', nloc,nlocnl
      print 13, 'nlupdate'     , ineigup
      print 14, 'list buffer'  , lbuffer
      if (use_vdw) then
         print 14, 'vdw cutoff'   , vdwcut
         print 14, 'vdw short cutoff'   , vdwshortcut
         print 14, 'vdw taper'    , vdwtaper
         print 14, 'shortheal'    , shortheal
         print 16, 'skipvdw12'    , skipvdw12
      end if
      if (use_repuls) then
         print 15, 'repulsion cutoff'   , repcut
         print 15, 'repulsion short cutoff'   , repshortcut
         print 15, 'repulsion taper'    , reptaper
         print 15, 'shortheal'    , shortheal
      end if
      if (use_mpole.or.use_polar) then
         print 14, 'mpole cutoff' , mpolecut
         print 14, 'mpole short cutoff' , mpoleshortcut
         print 14, 'ewaldcut'     , ewaldcut
         print 18, 'polar guess'  , polpred, ' -dim', maxualt
         print 17, 'polar solver tol', poleps
      end if
      if (use_charge) then
         print 14, 'charge cutoff', mpolecut
         print 14, 'chg taper'    , chgtaper
      end if
      print 15, 'thermostat', thermostat
      print 15, 'barostat', barostat
   end subroutine

   subroutine lookfor(val,n,array,find,ind)
      implicit none
      integer val,ind,n
      integer array(*)
      logical find
      integer i
!$acc routine
      find=.false.
      ind=0
      do i = 1,n
         if(array(i).eq.val) then
            ind=i; find=.true.
            exit
         end if
      end do
   end subroutine

#ifdef USE_DETERMINISTIC_REDUCTION
   module subroutine minmaxonef( vector,sz,name,mi_,ma_,on_ )
      use parallel, only: get_domain_comm
      implicit none
      integer sz
      mdyn_rtyp vector(*)
      character(*),optional,intent(in)::name
      real(8)     ,optional,intent(inout):: mi_,ma_,on_
      real(8) mi,mi1,ma,ma1,on,on1
      integer i
      real(md_p) val
      mi=huge(mi);ma=-huge(ma);on=0
!$acc wait
!$acc parallel loop present(vector(1:sz))
      do i = 1, sz
         val = mdr2md(vector(i))
         mi  = min( mi,val )
         ma  = max( ma,val )
         on  = on + abs( val )
      end do
12    format(A6,2F20.8,1x,F21.5,I5)
13    format(A6,2F20.8,1x,F21.5,I5,F19.5)
      if (nproc.gt.1) then
         call MPI_ALLREDUCE(on,on1,1,MPI_RPREC,MPI_SUM,get_domain_comm(),i)
         call MPI_ALLREDUCE(mi,mi1,1,MPI_RPREC,MPI_MIN,get_domain_comm(),i)
         call MPI_ALLREDUCE(ma,ma1,1,MPI_RPREC,MPI_MAX,get_domain_comm(),i)
      end if
      !on1 = sqrt(on1)
      !on  = sqrt(on )
      if (rank.eq.0.and.nproc.gt.1) then
         write(*,13) name,mi1,ma1,on,rank,on1
      else if (rank.eq.0) then
         write(*,12) name,mi,ma,on
      end if
   end subroutine
#endif

   module subroutine minmaxonei( vector,sz,name )
      use parallel, only: get_domain_comm
      implicit none
      integer sz
      integer vector(*)
      character(*),optional,intent(in)::name
      integer mi,ma
      integer(8) on,on1
      integer i
      integer val
      mi=huge(mi);ma=-mi;on=0
!$acc wait
!$acc parallel loop async present(vector(1:sz))
      do i = 1, sz
         val = (vector(i))
         mi  = min( mi,val )
         ma  = max( ma,val )
         on  = on + abs(val)
      end do
!$acc wait
12    format(A6,2I8,1x,I12,I5)
13    format(A6,2I8,1x,I12,I5,I0)
      if (nproc.gt.1) then
         call MPI_ALLREDUCE(on,on1,1,MPI_INTEGER8,MPI_SUM,get_domain_comm(),i)
      end if
      !on1 = sqrt(on1)
      !on  = sqrt(on )
      if (rank.eq.0.and.nproc.gt.1) then
         write(*,13) name,mi,ma,on,rank,on1
      else if (rank.eq.0) then
         write(*,12) name,mi,ma,on,rank
      end if
   end subroutine

   module subroutine minmaxonet( vector,sz,name )
      use parallel, only: get_domain_comm
      implicit none
      integer sz
      real(t_p) vector(*)
      character(*),optional,intent(in)::name
      real(8) mi,mi1,ma,ma1,on,on1
      integer i
      real(8) val
      mi=huge(mi);ma=-huge(ma);on=0
!$acc wait
!$acc parallel loop async present(vector(1:sz))
      do i = 1, sz
         val = (vector(i))
         mi  = min( mi,val )
         ma  = max( ma,val )
         on  = on + abs(val)
      end do
!$acc wait
12    format(A6,2F20.8,1x,F21.5,I5)
13    format(A6,2F20.8,1x,F21.5,I5,F19.5)
      if (nproc.gt.1) then
         call MPI_ALLREDUCE(on,on1,1,MPI_REAL8,MPI_SUM,get_domain_comm(),i)
         call MPI_ALLREDUCE(mi,mi1,1,MPI_REAL8,MPI_MIN,get_domain_comm(),i)
         call MPI_ALLREDUCE(ma,ma1,1,MPI_REAL8,MPI_MAX,get_domain_comm(),i)
      end if
      !on1 = sqrt(on1)
      !on  = sqrt(on )
      if (rank.eq.0.and.nproc.gt.1) then
         write(*,13) name,mi1,ma1,on,rank,on1
      else if (rank.eq.0) then
         write(*,12) name,mi,ma,on,rank
      end if
   end subroutine

#if TINKER_MIXED_PREC
   module subroutine minmaxoner( vector,sz,name )
      use parallel, only: get_domain_comm
      implicit none
      integer sz
      real(r_p) vector(*)
      character(*),optional,intent(in)::name
      real(8) mi,mi1,ma,ma1,on,on1
      integer i
      real(r_p) val
      mi=huge(mi);ma=-huge(ma);on=0
!$acc wait
!$acc parallel loop async present(vector(1:sz))
      do i = 1, sz
         val = vector(i)
         mi  = min( mi,val )
         ma  = max( ma,val )
         on  = on + abs( val )
      end do
!$acc wait
12    format(A6,2F20.8,1x,F21.5,I5)
13    format(A6,2F20.8,1x,F21.5,I5,F19.5)
      if (nproc.gt.1) then
         call MPI_ALLREDUCE(on,on1,1,MPI_RPREC,MPI_SUM,get_domain_comm(),i)
         call MPI_ALLREDUCE(mi,mi1,1,MPI_RPREC,MPI_MIN,get_domain_comm(),i)
         call MPI_ALLREDUCE(ma,ma1,1,MPI_RPREC,MPI_MAX,get_domain_comm(),i)
      end if
      !on1 = sqrt(on1)
      !on  = sqrt(on )
      if (rank.eq.0.and.nproc.gt.1) then
         write(*,13) name,mi1,ma1,on,rank,on1
      else if (rank.eq.0) then
         write(*,12) name,mi,ma,on,rank
      end if
   end subroutine
#endif
   module subroutine normt( array,n,val,p )
      implicit none
      integer n
      integer,optional::p
      real(t_p) array(*)
      real(r_p) val
      integer i

      val=0
      if (present(p)) then
!$acc parallel loop present(array) copy(val) async
         do i = 1,n
            val = val + (abs(array(i)))**p
         end do
      else
!$acc parallel loop present(array) copy(val) async
         do i = 1,n
            val = val + (abs(array(i)))**2
         end do
      end if
!$acc wait
   end subroutine
#if TINKER_MIXED_PREC
   module subroutine normr( array,n,val,p )
      implicit none
      integer n
      integer,optional::p
      real(r_p) array(*)
      real(r_p) val
      integer i

      val=0
      if (present(p)) then
!$acc parallel loop present(array) copy(val) async
         do i = 1,n
            val = val + (abs(array(i)))**p
         end do
      else
!$acc parallel loop present(array) copy(val) async
         do i = 1,n
            val = val + (abs(array(i)))**2
         end do
      end if
!$acc wait
   end subroutine
#endif
#if USE_DETERMINISTIC_REDUCTION
   module subroutine normf( array,n,val,p )
      implicit none
      integer n
      integer,optional::p
      mdyn_rtyp array(n)
      real(r_p) val
      integer i

      val=0
      if (present(p)) then
!$acc parallel loop present(array) copy(val) async
         do i = 1,n
            val = val + abs(mdr2md(array(i)))**p
         end do
      else
!$acc parallel loop present(array) copy(val) async
         do i = 1,n
            val = val + abs(mdr2md(array(i)))**2
         end do
      end if
!$acc wait
   end subroutine
#endif

   subroutine endiam(array,n)
      implicit none
      real(t_p) array(*)
      integer n
      integer i
      real(8),save:: are,mi
      logical,save:: f_in=.true.

      if (f_in) then
!$acc enter data create(are,mi)
         f_in=.false.
      end if

!$acc serial async present(are,mi)
      are = 0
      mi  = 0
!$acc end serial
!$acc parallel loop async present(array,are,mi)
      do i = 1,n
         are = are +     array(i)
         mi  =  mi + abs(array(i))
      end do
!$acc serial async present(are,mi)
      print*, are,mi
!$acc end serial
   end subroutine

   subroutine endiam1(array,n)
      implicit none
      real(r_p) array(*)
      integer n
      integer i
      real(8),save:: are,mi
      logical,save:: f_in=.true.

      if (f_in) then
!$acc enter data create(are,mi)
         f_in=.false.
      end if

!$acc serial async present(are,mi)
      are = 0; mi = 0
!$acc end serial
!$acc parallel loop async present(array,are,mi)
      do i = 1,n
         are = max(are , abs(array(i)))
         mi  = mi + abs(array(i))
      end do
!$acc serial async present(are,mi)
      print*, are,mi
!$acc end serial
   end subroutine

!
!     Print information on position, velocities and aceleration
!
   module subroutine info_minmax_pva(opt)
      use parallel, only: get_domain_comm
      implicit none
      integer,optional:: opt
      integer i,iglob,opt_
      integer,parameter::nel=5
      real(r_p) minmax(3*nel)
      real(r_p) tmp

      opt_ = 0
      if (present(opt)) opt_=opt
      minmax=0
!$acc wait
20    format (80('_'))
!$acc data copy(minmax)

!$acc parallel loop present(x,y,z,v,a,glob)
      do i = 1, nloc
         iglob      = glob(i)
         if (muse(iglob)) then
!$acc atomic update
            minmax(01) = min(minmax(01),x(iglob))
!$acc atomic update
            minmax(02) = min(minmax(02),y(iglob))
!$acc atomic update
            minmax(03) = min(minmax(03),z(iglob))
            tmp = min(min(v(1,iglob),v(2,iglob)),v(3,iglob))
!$acc atomic update
            minmax(04) = min(minmax(04),tmp)
            if (opt_.eq.0) then
               tmp = min(min(a(1,iglob),a(2,iglob)),a(3,iglob))
            else if(opt_.eq.1) then
               tmp = min(min(aalt(1,iglob),aalt(2,iglob)),aalt(3,iglob))
            end if
!$acc atomic update
            minmax(05) = min(minmax(05),tmp)
!$acc atomic update
            minmax(06) = max(minmax(06),x(iglob))
!$acc atomic update
            minmax(07) = max(minmax(07),y(iglob))
!$acc atomic update
            minmax(08) = max(minmax(08),z(iglob))

            tmp = max(max(v(1,iglob),v(2,iglob)),v(3,iglob))
!$acc atomic update
            minmax(09) = max(minmax(09),v(1,iglob))
            if (opt_.eq.0) then
               tmp = max(max(a(1,iglob),a(2,iglob)),a(3,iglob))
            else if(opt_.eq.1) then
               tmp = max(max(aalt(1,iglob),aalt(2,iglob)),aalt(3,iglob))
            end if
!$acc atomic update
            minmax(10) = max(minmax(10),tmp)

            tmp = v(1,iglob)+v(2,iglob)+v(3,iglob)
!$acc atomic update
            minmax(11) = minmax(11)+tmp
            if (opt_.eq.0) then
               tmp = a(1,iglob)+a(2,iglob)+a(3,iglob)
            else if(opt_.eq.1) then
               tmp = aalt(1,iglob)+aalt(2,iglob)+aalt(3,iglob)
            end if
!$acc atomic update
            minmax(12) = minmax(12)+tmp
         end if
      end do

!$acc end data
      if (rank.eq.0) then
         call MPI_REDUCE(MPI_IN_PLACE,minmax,nel,MPI_RPREC,&
            &MPI_MIN,0,get_domain_comm(),i)
         call MPI_REDUCE(MPI_IN_PLACE,minmax(6),nel,MPI_RPREC,&
            &MPI_MAX,0,get_domain_comm(),i)
         call MPI_REDUCE(MPI_IN_PLACE,minmax(11),2,MPI_RPREC,&
            &MPI_SUM,0,get_domain_comm(),i)
      else
         call MPI_REDUCE(minmax,minmax,nel,MPI_RPREC,&
            &MPI_MIN,0,get_domain_comm(),i)
         call MPI_REDUCE(minmax(6),minmax(6),nel,MPI_RPREC,&
            &MPI_MAX,0,get_domain_comm(),i)
         call MPI_REDUCE(minmax(11),minmax(11),2,MPI_RPREC,&
            &MPI_SUM,0,get_domain_comm(),i)
      end if

      if (rank.eq.0) then
30       format(A10,6F18.8)
32       format(A10,3F18.4)
         print 20
         print 30,"in p",minmax(01),minmax(06),minmax(02),minmax(07)  &
                 ,minmax(03),minmax(08)
         print 32,"in v",minmax(04),minmax(09),minmax(11)
         !if (opt_.eq.0) then
         !   print 32,"min max_a ",minmax(05),minmax(10),minmax(12)
         !elseif (opt_.eq.1) then
         !   print 32,"min max_a1",minmax(05),minmax(10),minmax(12)
         !elseif (opt_.eq.2) then
         !   print 32,"min max_a2",minmax(05),minmax(10),minmax(12)
         !end if
      end if
   end subroutine

   module subroutine check_loc(queue)
      use atmlst ,only: poleglob
      use domdec  ,only: xbegproc,ybegproc,zbegproc&
         &,nproc,rank,xendproc,yendproc,zendproc&
         &,nbloc,loc
      use mpole   ,only: npolebloc,ipole,rpole,poleloc,npolelocnl&
         &, npolelocnlb_pair,npolelocnlb,npolelocnlb2_pair&
         &, nspnlb2=>nshortpolelocnlb2_pair,poleloc
      use neigh   , only : ipole_s=>celle_glob,pglob_s=>celle_pole&
         &, ploc_s=>celle_ploc, ieblst_s=>ieblst&
         &, iseblst_s=>ishorteblst, seblst_s=>shorteblst&
         &, eblst_s=>eblst, x_s=>celle_x, y_s=>celle_y&
         &, z_s=>celle_z
      implicit none
      integer queue
      integer iipole,iglob,iploc,i
      integer ato,ato1
      !print*, 'check loc'
      ato=0

!$acc parallel loop default(present) async(queue) copyin(ato) &
!$acc   private(ato1)
      do i = 1,npolelocnl
         iipole= pglob_s(i)
         iglob = ipole(iipole)
         iploc = loc(iglob)
         if (iploc.eq.0.or.iploc.gt.nbloc.and.ato1.le.200) then
            print*,'out loc',iploc,iglob,i,rank
         end if
         iploc = ploc_s(i)
!$acc atomic read
         ato1= ato
!$acc end atomic
         if (iploc.eq.0.or.iploc.gt.nbloc.and.ato1.le.200) then
            print*,iploc,iglob,i,'o pl',rank
!$acc atomic
            ato = ato +1
         end if
      end do
   end subroutine

   module subroutine check_loc1
      use domdec
      use neigh
      integer ibloc,iglob,i,j
      logical find,find1
      integer ind,ind1

      if(rank.eq.5) then
         print*,'check_loc1',nloc,nlocnl,nbloc

!$acc parallel loop async default(present)
         do i = 1,nbloc
            ibloc = loc(glob(i))
            if (ibloc.eq.0.or.ibloc.gt.nbloc) then
               print*,'loc g',glob(i),ibloc,rank
            end if
         end do
!$acc parallel loop async default(present)
         do i = 1,nlocnl
            iglob = ineignl(i)
            ibloc = loc(iglob)
            if (ibloc.eq.0.or.ibloc.gt.nbloc) then
               !find  = .false.
               !ind   = 0
               find1 = .false.
               ind1  = 0
               !call lookfor(iglob,nlocnl,ineignl,find,ind)
               call lookfor(iglob,nbloc,glob,find1,ind1)
               print*,'p',iglob&
                  &,i,find1,ind1,rank
            end if
         end do
!$acc wait
      end if
   end subroutine

   module subroutine set_dumpdyn_freq
      use argue
      use status_types, only: status_ok, status_t
      real(r_p) rdyndump,dtdump
      type(status_t) key_status

      read(arg(4),*) dtdump
      call fetch_key('DUMPDYN',rdyndump,key_status,default=dtdump)
      if (key_status%code.ne.status_ok) then
         write(0,'(/,a)') trim(key_status%message)
         call fatal
      end if
      idumpdyn = iwrite*max(1,nint(rdyndump/dtdump))

      if (rank.eq.0.and.tinkerdebug.gt.0)&
         &print*, '--set_dumpdyn_freq',idumpdyn,iwrite
   end subroutine

end submodule

subroutine write0_mpi(name,line)
   use domdec
   use parallel, only: get_domain_comm
   use mpi
   character(*) name
   integer i
   call MPI_BARRIER(get_domain_comm(),i)
   if(rank.eq.0) write(0,'(A,X,A,X,I0)') 'w0',name,line
end subroutine
