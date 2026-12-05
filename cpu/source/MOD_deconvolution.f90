!
!     Sorbonne University
!     Washington University in Saint Louis
!     University of Texas at Austin
!
!     ##################################################################
!     ##                                                              ##
!     ##  module deconvolution  --  deconvolution of Langevin spectra  ##
!     ##                                                              ##
!     ##################################################################
!
!
!> @file MOD_deconvolution.f90
!> @brief Iterative deconvolution of vibrational spectra broadened by a Langevin kernel.
!
!> @brief Deconvolution of spectra (from Langevin or QTB dynamics) by an
!> iterative method with a Lorentzian kernel, used by the QTB adaptation
!> and the infrared spectra.
!> @ingroup nqe
MODULE deconvolution
  IMPLICIT NONE
  
  ABSTRACT INTERFACE
!> @brief Interface of the convolution kernels \f$ K(\omega,\omega_0) \f$.
!> @param[in] omega frequency of the convolved spectrum
!> @param[in] omega0 frequency of the original spectrum
!> @param[in] gamma friction coefficient (width of the kernel)
!> @param[in] kT thermal energy (unused by the Lorentzian kernels)
!> @return value of the kernel
!> @ingroup nqe
    FUNCTION convolution_kernel(omega,omega0,gamma,kT)
      IMPLICIT NONE
      REAL*8, intent(in) :: omega,omega0,gamma,kT
      REAL*8 :: convolution_kernel
    END FUNCTION convolution_kernel
  END INTERFACE
  
  PRIVATE
  PUBLIC :: deconvolute_spectrum,kernel_lorentz, kernel_lorentz_pot &
            ,deconvolute_spectrum_symmetrize

CONTAINS

!> @brief Deconvolution of a spectrum given on positive frequencies, symmetrized
!> to negative frequencies before calling deconvolute_spectrum.
!>
!> The frequency grid is k*domega, k = 0 to size(s_in)-1; only the positive
!> half of the results is returned.
!> @param[in] s_in spectrum to deconvolute
!> @param[in] domega frequency step of the grid
!> @param[in] nIterations maximum number of iterations
!> @param[in] trans normalize the kernel along its other index (see
!>                  deconvolute_spectrum)
!> @param[in] thr convergence threshold on the relative squared difference
!>                between two iterates
!> @param[in] gamma friction coefficient (width of the kernel)
!> @param[in] kT thermal energy passed to the kernel
!> @param[in] kernel convolution kernel (kernel_lorentz or kernel_lorentz_pot)
!> @param[in,out] s_out deconvoluted spectrum
!> @param[in,out] s_rec optional, reconvolution of s_out by the kernel
!> @param[in] verbose optional, print the iterations
!> @ingroup nqe
SUBROUTINE deconvolute_spectrum_symmetrize(s_in,domega,nIterations, &
                trans,thr,gamma,kT,kernel,s_out,s_rec,verbose)
  REAL*8,INTENT(in) :: s_in(:),domega,kT,gamma,thr
  INTEGER, INTENT(in) :: nIterations
  REAL*8, INTENT(inout) :: s_out(:)
  LOGICAL, INTENT(in) :: trans
  REAL*8, INTENT(inout), optional :: s_rec(:)
  LOGICAL, INTENT(in), optional :: verbose
  PROCEDURE(convolution_kernel):: kernel
  integer :: nom,k
  REAL*8, allocatable :: s_in_sym(:),omsym(:),s_out_sym(:)
  REAL*8, allocatable :: s_rec_sym(:)

  nom = size(s_in)
  allocate(s_in_sym(2*nom-1))
  allocate(omsym(2*nom-1))
  allocate(s_out_sym(2*nom-1))
  allocate(s_rec_sym(2*nom-1))
  omsym(nom)=0.d0
  s_in_sym(nom)=s_in(1)
  do k=1,nom-1
    omsym(nom+k)=k*domega
    omsym(nom-k)=-k*domega
    s_in_sym(nom+k)=s_in(k+1)
    s_in_sym(nom-k)=s_in(k+1)
  enddo

  call deconvolute_spectrum(s_in_sym,omsym,nIterations,trans   &
          ,thr,gamma, kT, kernel, s_out_sym,s_rec_sym,verbose)
  
  s_out(:)=s_out_sym(nom:2*nom-1)
  if(present(s_rec)) then
    s_rec(:)=s_rec_sym(nom:2*nom-1)
  endif

END SUBROUTINE deconvolute_spectrum_symmetrize


!> @brief Deconvolution of the spectrum s_in by the kernel, with the iterative
!> method of J. Chem. Phys. 148, 102301 (2018), https://doi.org/10.1063/1.4990536.
!>
!> The normalized kernel matrix K and the double convolution matrix
!> \f$ D = K^T K \f$ are kept between calls (saved) and recomputed only
!> when the grid size, trans or gamma change. Each iteration updates
!> s_out(i) as s_out(i) h(i) / (D s_out)(i), with \f$ h = K^T s_{in} \f$,
!> until the relative squared difference is below thr. Uses BLAS DGEMM
!> and DGEMV; stops on inconsistent array sizes.
!> @param[in] s_in spectrum to deconvolute
!> @param[in] omega uniform frequency grid
!> @param[in] nIterations maximum number of iterations
!> @param[in] trans normalize each row of K by the integral of the kernel
!>                  over a grid symmetric in frequency, instead of each column
!> @param[in] thr convergence threshold on the relative squared difference
!>                between two iterates
!> @param[in] gamma friction coefficient (width of the kernel)
!> @param[in] kT thermal energy passed to the kernel
!> @param[in] kernel convolution kernel
!> @param[in,out] s_out deconvoluted spectrum
!> @param[in,out] s_rec optional, reconvolution of s_out by the kernel
!> @param[in] verbose optional, print the iterations and the residuals
!> @ingroup nqe
SUBROUTINE deconvolute_spectrum(s_in,omega,nIterations, &
                trans,thr,gamma,kT,kernel,s_out,s_rec,  &
                verbose)
  IMPLICIT NONE
  REAL*8,INTENT(in) :: s_in(:),omega(:),kT,gamma,thr
  INTEGER, INTENT(in) :: nIterations
  REAL*8, INTENT(inout) :: s_out(:)
  REAL*8, INTENT(inout), optional :: s_rec(:)
  LOGICAL, INTENT(in) :: trans
  LOGICAL, INTENT(in), optional :: verbose
  PROCEDURE(convolution_kernel):: kernel
  INTEGER :: nom,i,j,it,info
  REAL*8, ALLOCATABLE, SAVE :: D(:,:),K(:,:)
  REAL*8, ALLOCATABLE :: h(:),s_next(:)
  REAL*8, ALLOCATABLE, SAVE :: K_norm(:,:),omega_norm(:)  
  REAL*8 :: domega,om,om0,den,rn,ln,diff
  LOGICAL :: verb,compute_kernel
  LOGICAL, save :: trans_save=.FALSE.
  real*8, save :: gamma_save=-1.d0
  
  verb = merge(verbose, .FALSE., mask=present(verbose))
  
  nom=size(omega)
  if(size(s_in)/=nom) STOP "[spectrum_deconvolution.f90] Error: size(s_in)/=nom"
  if(size(s_out)/=nom) STOP "[spectrum_deconvolution.f90] Error: size(s_out)/=nom"
  if(present(s_rec)) then
    if(size(s_rec)/=nom) STOP "[spectrum_deconvolution.f90] Error: size(s_rec)/=nom"
  endif
  
  domega=omega(2)-omega(1)
  
  allocate(h(nom),s_next(nom))
  compute_kernel=.FALSE.
  if(.not. allocated(D)) then
    ALLOCATE(D(nom,nom),K(nom,nom))
    compute_kernel=.TRUE.
  elseif(size(D,1)/=nom) then
    DEALLOCATE(D,K)
    ALLOCATE(D(nom,nom),K(nom,nom))
    compute_kernel=.TRUE.
  endif
  if(trans .neqv. trans_save) compute_kernel=.TRUE.
  trans_save=trans
  if(gamma /= gamma_save) compute_kernel=.TRUE.
  gamma_save=gamma

  if (trans .AND. compute_kernel) then 
    if(.not. allocated(K_norm)) then
      ALLOCATE(K_norm(nom,2*nom-1),omega_norm(2*nom-1))
    elseif(size(K_norm)/=2*nom-1) then
      DEALLOCATE(K_norm,omega_norm)
      ALLOCATE(K_norm(nom,2*nom-1),omega_norm(2*nom-1))
    endif
		omega_norm(nom)=0.d0
		K_norm=0.d0
		do j=1,nom-1
		  omega_norm(nom+j)=j*domega
		  omega_norm(nom-j)=-j*domega
		enddo
		DO j=1,2*nom-1
		  om0=omega_norm(j)
		  DO i=1,nom
		    om=omega(i)  
		    K_norm(i,j)=kernel(om,om0,gamma,kT)
		  ENDDO
		ENDDO
  endif

  if(verb .or. compute_kernel) then
    write(*,*) "Initializing deconvolution..."
  endif
  if(compute_kernel) then
    write(*,*) "    Computing kernel matrix..."
    K=0.d0
    DO j=1,nom
      om0=omega(j)
      DO i=1,nom
        om=omega(i)  
        K(i,j)=kernel(om,om0,gamma,kT)
      ENDDO
    ENDDO
    DO j=1,nom
      if (trans) then
        !write(*,*) omega(j)*au%THz,sum(K(j,:))*domega
  !      if (abs(omega(j))<maxval(omega)/5.0d0) K(j,:)=K(j,:)/sum(K(j,:))/domega 
        K(j,:)=K(j,:)/sum(K_norm(j,:))/domega 
      else
        K(:,j)=K(:,j)/sum(K(:,j))/domega 
      endif
    enddo

    !if(verb) then
      write(*,*) "    done!"
      write(*,*) "    Computing double convolution matrix..."
    !endif
    !allocate(Ktr(nom,nom))
    !Ktr=transpose(K)
    !D=matmul(Ktr,K)*domega
    call DGEMM('T','N',nom,nom,nom,domega,K,nom,K,nom,0.d0,D,nom,info)
    !deallocate(Ktr)
    write(*,*) "    done!"  
  endif
  call convolution(K,s_in,domega,h,'T')
  if(verb) write(*,*) "done!"
  
  if(verb) write(*,*) "Starting iterative process"
  s_out(:)=s_in(:)
  s_next(:)=0.d0
  DO it=1,nIterations
    if(verb) write(*,*) "Iteration ",it
    DO i=1,nom
      den=SUM(s_out*D(i,:))*domega
      s_next(i)=s_out(i)*h(i)/den
    ENDDO   
    diff=SUM((s_next-s_out)**2)/sum(s_out**2)
    if(verb) then
      write(*,*) "    relative squared difference: ",diff
      call compute_rn_ln(s_in,s_next,K,domega,rn,ln)
      write(*,*) "    rn=",rn,"ln=",ln
    endif
    s_out= s_next
    if(diff<=thr) exit  
  ENDDO  
  
  if(present(s_rec)) then
    call convolution(K,s_out,domega,s_rec,'N')
  endif
  if(verb) write(*,*) "done!"
  
END SUBROUTINE deconvolute_spectrum

!> @brief Discrete convolution of a spectrum by a kernel matrix,
!> s_out = domega op(kernel) s_in (BLAS DGEMV).
!> @param[in] kernel kernel matrix
!> @param[in] s_in spectrum to convolve
!> @param[in] domega frequency step
!> @param[in,out] s_out convolved spectrum
!> @param[in] op 'N' for the kernel matrix, 'T' for its transpose
!> @ingroup nqe
SUBROUTINE convolution(kernel,s_in,domega,s_out,op)
  IMPLICIT NONE
  REAL*8, INTENT(in) :: kernel(:,:),s_in(:),domega
  REAL*8, INTENT(inout) :: s_out(:)
  character(1), intent(in) :: op
  integer :: nom,info
  nom=size(s_in)
  call DGEMV(op,nom,nom,domega,kernel,nom,s_in,1,0.d0,s_out,1,info)
  !s_out=matmul(kernel,s_in)*domega

END SUBROUTINE convolution

!> @brief Residual and roughness of a deconvolution iterate.
!> @param[in] s0 original spectrum
!> @param[in] sn current deconvoluted spectrum
!> @param[in] K kernel matrix
!> @param[in] domega frequency step
!> @param[out] rn relative squared residual of the reconvolution of sn
!>                with respect to s0
!> @param[out] ln sum of the squared centered second derivatives of sn,
!>                divided by domega**3
!> @ingroup nqe
SUBROUTINE compute_rn_ln(s0,sn,K,domega,rn,ln)
  IMPLICIT NONE
  REAL*8, INTENT(in) :: s0(:),sn(:),K(:,:),domega
  REAL*8, INTENT(out) :: rn,ln
  REAL*8, ALLOCATABLE :: fc(:)
  INTEGER :: nom,i
  REAL*8 :: domega3
  
  domega3=domega**3
  
  nom=size(s0)
  ALLOCATE(fc(nom))
  call convolution(K,sn,domega,fc,"N")
  
  rn=SUM((fc-s0)**2)/SUM(s0**2)
  
  DEALLOCATE(fc)
  
  ln=0
  DO i=2,nom-1
    ! centered second derivative
    ln=ln+(sn(i+1)-2.d0*sn(i)+sn(i-1))**2/domega3
  ENDDO

END SUBROUTINE compute_rn_ln

!> @brief Lorentzian kernel of the velocity spectrum of a damped harmonic
!> oscillator, \f$ \gamma\omega^2 / (\pi(\omega^2\gamma^2 + (\omega^2-\omega_0^2)^2)) \f$.
!> @param[in] omega frequency of the convolved spectrum
!> @param[in] omega0 frequency of the oscillator
!> @param[in] gamma friction coefficient
!> @param[in] kT thermal energy (unused)
!> @return value of the kernel, \f$ 1/(\pi\gamma) \f$ when both frequencies vanish
!> @ingroup nqe
FUNCTION kernel_lorentz(omega,omega0,gamma,kT) result(kern)
  IMPLICIT NONE
  REAL*8, intent(in) :: omega,omega0,gamma,kT
  REAL*8 :: kern
  REAL*8, parameter :: pi=4.d0*atan(1.d0)
  REAL*8 :: omegamin,omega2
  
  omegamin=TINY(omega)
  
  if(abs(omega)<=omegamin .AND. abs(omega0)<=omegamin) then
    kern = 1.d0/(pi*gamma)
  else  
    omega2=omega*omega
    kern = gamma*omega2/(pi*(omega2*gamma**2 + (omega2-omega0**2)**2))
  endif
  
END FUNCTION kernel_lorentz


!> @brief Lorentzian kernel with \f$ \omega_0^2\gamma^2 \f$ instead of
!> \f$ \omega^2\gamma^2 \f$ in the denominator, used for the QTB potential
!> energy spectra.
!> @param[in] omega frequency of the convolved spectrum
!> @param[in] omega0 frequency of the oscillator
!> @param[in] gamma friction coefficient
!> @param[in] kT thermal energy (unused)
!> @return value of the kernel, \f$ 1/(\pi\gamma) \f$ when both frequencies vanish
!> @ingroup nqe
FUNCTION kernel_lorentz_pot(omega,omega0,gamma,kT) result(kern)
  IMPLICIT NONE
  REAL*8, intent(in) :: omega,omega0,gamma,kT
  REAL*8 :: kern
  REAL*8, parameter :: pi=4.d0*atan(1.d0)
  REAL*8 :: omegamin,omega2
  
  omegamin=TINY(omega)
  
  if(abs(omega)<=omegamin .AND. abs(omega0)<=omegamin) then
    kern = 1.d0/(pi*gamma)
  else  
    omega2=omega*omega
    kern = gamma*omega2/(pi*(omega0**2*gamma**2 + (omega2-omega0**2)**2))
  endif
  
END FUNCTION kernel_lorentz_pot

END MODULE deconvolution



