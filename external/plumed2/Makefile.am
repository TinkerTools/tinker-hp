#
#     Sorbonne University
#     Washington University in Saint Louis
#     University of Texas at Austin
#
#     Builds the bundled PLUMED library (--enable-plumed). PLUMED has its own
#     configure (run by Tinker-HP's configure, which writes Makefile.conf) and
#     Makefile (MakeInstall.mk). Tinker-HP links the installed PLUMED, so it
#     is installed in the build tree, in the prefix that configure gave to the
#     PLUMED configure (plumed/<compiler>).
#
PLUMED_MAKE = $(MAKE) -f Makefile.conf -f MakeInstall.mk

# PLUMED is only installed again when its libraries were rebuilt, so that
# the programs that link it are not relinked by every make
all-local:
	$(PLUMED_MAKE) lib
	$(MAKE) $(AM_MAKEFLAGS) install-stamp

install-stamp: src/lib/libplumed.so src/lib/libplumedKernel.so
	$(PLUMED_MAKE) install
	touch $@

clean-local:
	-test ! -f Makefile.conf || $(PLUMED_MAKE) clean
	rm -f install-stamp

distclean-local:
	-test ! -f Makefile.conf || $(PLUMED_MAKE) distclean
	rm -f config.status configure-args
	rm -rf $(top_builddir)/plumed
