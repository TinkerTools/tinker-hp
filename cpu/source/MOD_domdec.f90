!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ############################################################################################
!     ##                                                                                        ##
!     ##  module domdec  --  system parameters for OpenMP/MPI domain decomposition computation  ##
!     ##                                                                                        ##
!     ############################################################################################
!
!
!
!> @file MOD_domdec.f90
!> @brief MPI communicators, domain decomposition and atom distribution
!> among the processes.
!
!> @brief MPI communicators and ranks, spatial domain decomposition, local
!> numbering of the atoms and lists of the processes exchanging positions
!> and forces.
!>
!> The space is split into nxdd by nydd by nzdd domains (along the cell
!> axes a, b, c for triclinic boxes). The processes of COMM_TINKER are
!> split into ndir direct space and nrec reciprocal space processes. For
!> each kind of interaction, n_recep* and n_send* count the processes to
!> receive positions from and send positions to, and the p*_recep* and
!> p*_send* arrays list them. buflen1, buflen2, buf1, buf2, bufbeg1 and
!> bufbeg2 hold the explicit direct-reciprocal atom correspondence of the
!> polarization solvers: number of atoms involved, global indexes of the
!> atoms and index of the first atom concerned by each process.
!> @ingroup parallel
module domdec
   implicit none
   integer :: nxdd !<number of subdivisions along the x axis
   integer :: nydd !<number of subdivisions along the y axis
   integer :: nzdd !<number of subdivisions along the z axis
   integer :: nproctot !<total number of MPI process (within MPI_COMM_WORLD)
   integer :: ranktot !<total rank of the MPI process within MPI_COMM_WORLD
   integer :: comm_universe = 0 !<communicator of all the processes of the run: MPI_COMM_WORLD, unless given from Python
   logical :: comm_universe_set = .false. !<comm_universe was given from Python (thp_set_comm)
   integer, target :: COMM_TINKER !<local MPI communicator in which a dynamic, analyze, testgrad or minimize run will take place
   integer, target :: nproc !<number of MPI processes during a dynamic, analyze, testgrad or minimize run
   integer, target :: rank !<rank of the current MPI process within COMM_TINKER
   integer :: rank_bis !<rank of the current MPI process within comm_dir or comm_rec
   integer :: nthread !<number of threads to be used with OpenMP
   integer :: nrec !<number of processes assigned to the computation of reciprocal space contribution
   integer :: ndir !<number of processes assigned to the computation of direct space contribution
   integer :: comm_rec !<MPI group communicator associated to the reciprocal space
   integer :: comm_dir !<MPI group communicator associated to the direct space
   integer :: COMM_POLYMER !<MPI group communicator associated to the PIMD parallelism
   integer :: rank_polymer !<MPI rank associated to COMM_POLYMER
   integer :: nproc_polymer !<number of procs within COMM_POLYMER
   integer :: hostrank !<MPI rank within each node
   integer :: hostcomm !<MPI communicator within each node
   integer :: n_recep1 !<number of MPI process to receive positions from to compute electrostatic interactions
   integer :: n_send1 !<number of MPI process to send positions to to compute electrostatic interactions
   integer :: nrec_recep !<number of MPI process to receive positions from to compute reciprocal interactions
   integer :: nrec_send !<number of MPI process to send positions to to compute reciprocal interactions
   integer :: n_recep2 !<number of MPI process to receive positions from to compute vdw interactions
   integer :: n_send2 !<number of MPI process to send positions to to compute vdw interactions
   integer :: nrecdir_recep !<number of MPI process to receive positions from to compute reciprocal interactions (recip-direct communications)
   integer :: nrecdir_send !<number of MPI process to send positions to to compute reciprocal interactions (recip-direct communications)
   integer :: nrecdir_recep2 !<number of MPI process to receive positions from to compute reciprocal interactions, without proc already in precdir_recep1
   integer :: nrecdir_send2 !<number of MPI process to send positions to to compute reciprocal interactions, without proc already in precdir_send1
   integer :: n_recepshort1 !<number of MPI process to receive positions from to compute short range electrostatic interactions
   integer :: n_sendshort1 !<number of MPI process to send positions to to compute short range electrostatic interactions
   integer :: n_recepshort2 !<number of MPI process to receive positions from to compute short range vdw interactions
   integer :: n_sendshort2 !<number of MPI process to send positions to to compute short range vdw interactions
   integer :: nneig_recep !<number of MPI process to receive positions from to compute bonded interactions
   integer :: nneig_send !<number of MPI process to send positions to to compute bonded interactions
   integer :: nrecdir_recep1 !<number of MPI process to receive positions from to compute reciprocal interactions
   integer :: nrecdir_send1 !<number of MPI process to send positions to to compute reciprocal interactions
   integer :: nbig_recep !<number of MPI process to receive positions from to compute largest non bonded interactions
   integer :: nbig_send !<number of MPI process to send positions to to compute largest non bonded interactions
   integer :: nbigshort_recep !<number of MPI process to receive positions from to compute largest short range non bonded interactions
   integer :: nbigshort_send !<number of MPI process to send positions to to compute largest short range non bonded interactions
   integer :: nbloc !<local + neighbors number of atoms
   integer :: nloc !<local number of atoms
   integer :: nlocrec !<local reciprocal number of atoms
   integer :: nlocrec2 !<local + reciprocal neighbors number of atoms
   integer :: nlocnl !<local nl number of atoms
   integer :: nblocrecdir !<local + neighbors direct+reciprocal number of atoms
   integer :: nblocloop !<nbloc rounded up to a multiple of 16
   integer, allocatable,target:: domlen(:) !<number of atoms in the domains
   integer, allocatable,target:: domlenrec(:) !<number of reciprocal atoms in the reciprocal domains
   integer, allocatable,target:: domlenpole(:) !<number of multipoles in the domains
   integer, allocatable,target:: domlenpolerec(:) !<number of multipoles in the reciprocal domains
   integer, allocatable,target:: p_recep1(:) !<list of processes associated with n_recep1
   integer, allocatable,target:: p_send1(:) !<list of processes associated with n_send1
   integer, allocatable,target:: p_recep2(:) !<list of processes associated with n_recep2
   integer, allocatable,target:: p_send2(:) !<list of processes associated with n_send2
   integer, allocatable,target:: p_recepshort1(:) !<list of processes associated with n_recepshort1
   integer, allocatable,target:: p_sendshort1(:) !<list of processes associated with n_sendshort1
   integer, allocatable,target:: p_recepshort2(:) !<list of processes associated with n_recepshort2
   integer, allocatable,target:: p_sendshort2(:) !<list of processes associated with n_sendshort2
   integer, allocatable,target:: pneig_recep(:) !<list of processes associated with nneig_recep
   integer, allocatable,target:: pneig_send(:) !<list of processes associated with nneig_send
   integer, allocatable,target:: precdir_recep(:) !<list of processes associated with nrecdir_recep
   integer, allocatable,target:: precdir_send(:) !<list of processes associated with nrecdir_send
   integer, allocatable,target:: precdir_recep1(:) !<list of processes associated with nrecdir_recep1
   integer, allocatable,target:: precdir_send1(:) !<list of processes associated with nrecdir_send1
   integer, allocatable,target:: precdir_recep2(:) !<list of processes associated with nrecdir_recep2
   integer, allocatable,target:: precdir_send2(:) !<list of processes associated with nrecdir_send2
   integer, allocatable,target:: pbig_recep(:) !<list of processes associated with nbig_recep
   integer, allocatable,target:: pbig_send(:) !<list of processes associated with nbig_send
   integer, allocatable,target:: pbigshort_recep(:) !<list of processes associated with nbigshort_recep
   integer, allocatable,target:: pbigshort_send(:) !<list of processes associated with nbigshort_send
   integer, allocatable,target:: glob(:) !<local-global correspondance
   integer, allocatable,target:: loc(:) !<global-local correspondance
   integer, allocatable,target:: globrec(:) !<local-global reciprocal correspondance
   integer, allocatable,target:: locrec(:) !<global-local reciprocal correspondance
   integer, allocatable :: globheld(:) !<atoms held at the last orderbuffer (glob(1:nblocrecdir))
   integer :: nheld = 0 !<number of atoms in globheld
   logical :: bhalo_ok = .false. !<lists of bonded_halo_setup valid for the current domains
   logical :: halo_trim = .false. !<the halo blocks only hold the atoms within halo_w of the domain (halo_send_lists)
   real*8 :: halo_w = 0d0 !<width of the trimmed halo
   integer, allocatable :: hlen(:) !<length of the halo block received from each process
   integer, allocatable :: hsbeg(:),hscnt(:) !<start in hsidx and number of the local atoms sent to each pbig_send process
   integer, allocatable :: hsidx(:) !<local indexes of the atoms sent to the pbig_send processes, process after process
   integer :: nhsidx = 0 !<length of hsidx
   integer, allocatable :: hpbeg(:),hpcnt(:) !<the same for the local multipoles (halo_pole_lists)
   integer, allocatable :: hpidx(:) !<local multipole indexes sent to the pbig_send processes
   integer :: nhpidx = 0 !<length of hpidx
   integer :: halo_stamp = 0 !<incremented when the lists of atoms change (halo_send_lists)
   integer :: pole_stamp = 0 !<incremented when the local multipoles change (k*_update)
   integer :: hp_stamps(2) = -1 !<the stamps the lists of multipoles were built for
   integer :: bh_stamp = 0 !<stamp of the last bh_mark pass
   integer, allocatable :: bh_snd(:),bh_sndbeg(:) !<atoms sent to each pneig_send process, by global index
   integer, allocatable :: bh_rcv(:),bh_rcvbeg(:) !<atoms received from each pneig_recep process, by global index
   integer, allocatable :: bh_mark(:) !<stamps of the atoms already listed
   integer, allocatable,target:: prec_send(:) !<list of processes associated with nrec_send
   integer, allocatable,target:: prec_recep(:) !<list of processes associated with nrec_recep
   integer, allocatable,target:: repartrec(:) !<global index-domain reciprocal correspondance
   integer, allocatable,target:: repart(:) !<global index-domain correspondance
   integer, allocatable,target:: bufbeg(:) !<index of the first atom concerned by each process for direct reciprocal atomic correspondance for polarization solvers
   integer, allocatable,target:: bufbegpole(:) !<index of the first multipole concerned by each process for direct reciprocal atomic correspondance for polarization solvers
   integer, allocatable,target:: bufbegrec(:) !<index of the first reciprocal multipole concerned by each process for direct reciprocal atomic correspondance for polarization solvers
   integer, allocatable,target:: buflen1(:) !<number of atoms concerned by each process for direct reciprocal atomic correspondance for polarization solvers
   integer, allocatable,target:: buflen2(:) !<number of atoms concerned by each process for direct reciprocal atomic correspondance for polarization solvers
   integer, allocatable,target:: bufbeg1(:) !<index of the first atom concerned by each process for direct reciprocal atomic correspondance for polarization solvers
   integer, allocatable,target:: bufbeg2(:) !<index of the first atom concerned by each process for direct reciprocal atomic correspondance for polarization solvers
   integer, allocatable,target:: buf1(:) !<list of atoms concerned by each process for direct reciprocal atomic correspondance for polarization solvers
   integer, allocatable,target:: buf2(:) !<list of atoms concerned by each process for direct reciprocal atomic correspondance for polarization solvers
   real*8 :: na_box !<size of each subdomain along the a-axis
   real*8 :: nb_box !<size of each subdomain along the b-axis
   real*8 :: nc_box !<size of each subdomain along the c-axis
   real*8 :: scala !<factor for triclinic domain decomposition along the a-axis
   real*8 :: scalb !<factor for triclinic domain decomposition along the b-axis
   real*8 :: scalc !<factor for triclinic domain decomposition along the c-axis
   real*8, allocatable :: zbegproc(:) !<z coordinate of the beginning of each domain
   real*8, allocatable :: zendproc(:) !<z coordinate of the end of each domain
   real*8, allocatable :: ybegproc(:) !<y coordinate of the beginning of each domain
   real*8, allocatable :: yendproc(:) !<y coordinate of the end of each domain
   real*8, allocatable :: xbegproc(:) !<x coordinate of the beginning of each domain
   real*8, allocatable :: xendproc(:) !<x coordinate of the end of each domain
   real*8, allocatable :: abegproc(:) !<a coordinate of the beginning of each domain
   real*8, allocatable :: aendproc(:) !<a coordinate of the end of each domain
   real*8, allocatable :: bbegproc(:) !<b coordinate of the beginning of each domain
   real*8, allocatable :: bendproc(:) !<b coordinate of the end of each domain
   real*8, allocatable :: cbegproc(:) !<c coordinate of the beginning of each domain
   real*8, allocatable :: cendproc(:) !<c coordinate of the end of each domain
   save
end
