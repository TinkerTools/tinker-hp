#
#     Sorbonne University
#     Washington University in Saint Louis
#     University of Texas at Austin
#

####################################################
# Compilation of 2decomp_fft library for Tinker-HP #
####################################################

noinst_LIBRARIES = lib2decomp_fft.a

lib2decomp_fft_a_SOURCES = decomp_2d.f90 io.f90 glassman.f90

#
# FFT engine (module decomp_2d_fft) chosen by configure --enable-fft-<engine>
#
if FFT_GENERIC
lib2decomp_fft_a_SOURCES += fft_generic.f90
endif
if FFT_MKL
lib2decomp_fft_a_SOURCES += fft_mkl.f90
# the Fortran module mkl_dfti of MKL is compiled here from its source
nodist_lib2decomp_fft_a_SOURCES = mkl_dfti.f90
mkl_dfti.f90:
	cp $(FFTW_MKL_INCLUDES_PATH)/mkl_dfti.f90 .
endif
if FFT_FFTW3
lib2decomp_fft_a_SOURCES += fft_fftw3.f90
endif
if FFT_FFTW3_F03
lib2decomp_fft_a_SOURCES += fft_fftw3_f03.f90
endif

#
# Compilation order, from the modules each source uses
#
io.$(OBJEXT) glassman.$(OBJEXT): decomp_2d.$(OBJEXT)
fft_generic.$(OBJEXT): decomp_2d.$(OBJEXT) glassman.$(OBJEXT)
fft_mkl.$(OBJEXT): decomp_2d.$(OBJEXT) mkl_dfti.$(OBJEXT)
fft_fftw3.$(OBJEXT) fft_fftw3_f03.$(OBJEXT): decomp_2d.$(OBJEXT)

# Choose pre-processing options
#   -DDOUBLE_PREC   - use double-precision (default single)
#   -DEVEN          - for evenly distributed data, use ALLTOALL
#   -DSHM           - enable system V shared-memory implementation
#   -DOVERWRITE     - allow FFT input to be overwritten (save memory)
#   -DOCC           - use API for overlap communication and computation
#   -DGLOBAL_ARRAYS - turn on support for Global Arrays toolkit
#   -DT3PIO         - turn on LUSTRE IO optimisation code using T3PIO
#
AM_FCFLAGS = -cpp -DDOUBLE_PREC -I $(FFTW_INCLUDES_PATH)

CLEANFILES = *.mod mkl_dfti.f90
