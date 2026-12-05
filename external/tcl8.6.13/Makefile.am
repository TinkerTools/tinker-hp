#
#     Sorbonne University
#     Washington University in Saint Louis
#     University of Texas at Austin
#
#     Builds the bundled Tcl library for Colvars (--enable-tcl/--enable-colvars).
#     Tcl has its own configure (run by Tinker-HP's configure) and Makefile in
#     unix/; Tinker-HP only needs libtcl8.6, linked from unix/ and not installed.
#

all-local:
	cd unix && $(MAKE) binaries

clean-local:
	-test ! -f unix/Makefile || (cd unix && $(MAKE) clean)

distclean-local:
	-test ! -f unix/Makefile || (cd unix && $(MAKE) distclean)
