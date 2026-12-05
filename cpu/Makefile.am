#
#     Sorbonne University
#     Washington University in Saint Louis
#     University of Texas at Austin
#

#
# Declare the subdirectories we'll work on
#
# The Tcl, Colvars and PLUMED libraries are built before the sources that
# link them, when they are enabled.
#
SUBDIRS = 2decomp_fft/src
if TCL
SUBDIRS += tcl8.6.13
endif
if COLVARS
SUBDIRS += colvars
endif
if PLUMED
SUBDIRS += plumed2
endif
SUBDIRS += source scripts
DIST_SUBDIRS= 2decomp_fft/src source scripts colvars tcl8.6.13 plumed2

EXTRA_DIST =

#
# Scientific test suite (tests/): make check builds source/testsuite and
# runs the fast tier, make check-slow the slow tier. CHECK_PY must
# have numpy and pytest (make check CHECK_PY=/path/to/python).
#
CHECK_PY = $(PYTHON)

if HAVE_TESTS
check-local:
	cd $(srcdir)/tests && TINKERHP_BIN=$(abs_builddir)/source $(CHECK_PY) -m pytest

check-slow:
	$(MAKE) -C source testsuite$(EXEEXT)
	cd $(srcdir)/tests && TINKERHP_BIN=$(abs_builddir)/source $(CHECK_PY) -m pytest -m slow

.PHONY: check-slow
endif

#
# source directory
#

EXTRA_DIST += source/Tinker_deps.py
 
