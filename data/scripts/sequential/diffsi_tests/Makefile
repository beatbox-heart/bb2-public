# Tests of the diffsi device, the (semi-)implicit step of diffusion: the exact solution of
# the theta-scheme for Fourier modes, the order of convergence in the time step, the
# residual of the scheme for anisotropic media and curved domains, mass conservation
# with no-flux borders, and the independence of the number of MPI processes.
#
#   make            or  make all     all the tests: serial and mpi
#   make serial     the sequential tests: mode order resid
#   make mpi        the MPI tests, each with every number of processes in NPS
#   make mode | order | resid        one group of tests, as a table
#   make e2d        (any case name, see the lists below) just one case
#   make list       list the groups and their cases
#   make clean      remove the work directory, so that everything is run again
#
# Each case is run once and its rows of results kept in $(WORK)/<case>.row, so making
# a group again just prints its table; a case is rerun if the scripts, or the Beatbox
# executable found in PATH (or given by BBXS, BBXP), are newer than its row.
# Variables (e.g. make BBXS=../../../../src/bb2s NPS="1 4" TLIM=600 mpi):
#   BBXS, BBXP   sequential and MPI Beatbox executables
#   NPS          numbers of processes for the MPI tests
#   TLIM         time limit of one run, seconds (a deadlock busy-waits rather than fails)
#   WORK         work directory
# For the meaning of the columns, see dsitest.sh, and for the arguments of the cases,
# the comments in the scripts dsi_mode.bbs and dsi_resid.bbs.
# The geometries are made by ../elliptic_tests/mkgeom.pl.

ifeq (,${shell echo $(MAKEFLAGS) | perl -ape 's/\-\-.*$$//' | grep n})
COMMENT=${warning making $@ out of $+ because of $? :}
else
COMMENT=${warning } ${shell echo making "\x1B[1;31m" $@ "\x1B[0m" out of $+  because of "\033[32m" $? "\033[0m" :}
endif
BBXS=bb2s
BBXP=bb2p
MPIOPT:=${shell mpirun --version 2>/dev/null | perl -ane '$$.==1 and $$v=pop @F and $$f=substr($$v,0,1) and $$f>=3 and print("--oversubscribe");'}
MPIRUN=mpirun $(MPIOPT) -np
NPS=1 2 4
TLIM=300
WORK=work
export BBXS BBXP MPIRUN NPS TLIM WORK
HELP=./dsitest.sh
BBXSEXE:=${shell command -v $(BBXS)}
BBXPEXE:=${shell command -v $(BBXP)}
MKGEOM=../elliptic_tests/mkgeom.pl

##########################
# Part 1, Fourier modes in a cube, exact solution of the scheme (dsi_mode.bbs):
# name = dim n | theta ht nsteps | m (second mode) | upper_level | isol
MODE_e1d     = 1 64  1   2.0 10 16  4 0
MODE_e1dcn   = 1 64  0.5 2.0 10 16  4 0
MODE_e2d     = 2 32  1   0.4 10  8  3 0
MODE_e2dcn   = 2 32  0.5 0.4 10  8  3 0
MODE_e2dgs   = 2 32  1   0.4 10  8 -1 0
MODE_e2d64   = 2 64  1   0.4 10 16  4 0
MODE_n2d     = 2 32  1   0.4 10  8  3 1
MODE_n2dcn   = 2 32  0.5 0.4 10  8  3 1
MODE_e3d     = 3 16  1   0.4 10  4  2 0
MODE_e3dcn   = 3 16  0.5 0.4 10  4  2 0
MODE_n3d     = 3 16  1   0.4 10  4  2 1
MODE_e3d32   = 3 32  1   0.4 10  8  3 0
MODE=e1d e1dcn e2d e2dcn e2dgs e2d64 n2d n2dcn e3d e3dcn n3d e3d32

# Part 2, order in ht, ht=0.4,0.2,0.1,0.05 to T=2 (dsi_mode.bbs):
# name = dim n | theta | m | upper_level
ORDER_be2d   = 2 32 1   2 3
ORDER_cn2d   = 2 32 0.5 2 3
ORDER_be3d   = 3 16 1   2 2
ORDER_cn3d   = 3 16 0.5 2 2
ORDER=be2d cn2d be3d cn3d

# Part 3, one step, residual of the scheme with L by diff, anisotropic (dsi_resid.bbs):
# name = nx ny nz | shape | th0 th1 al (fibres) | theta ht | upper_level | isol
RESID_rb2d   = 32 32  0 box  30 90  0 1   1.0 3 0
RESID_rb2dcn = 32 32  0 box  30 90  0 0.5 1.0 3 0
RESID_rb2di  = 32 32  0 box  30 90  0 1   1.0 3 1
RESID_rc2d   = 32 32  0 ball 30 90  0 1   1.0 3 0
RESID_rc2di  = 32 32  0 ball 30 90  0 0.5 1.0 3 1
RESID_rr2d   = 48 30  0 ball 30 90  0 1   1.0 3 1
RESID_rb2dgs = 32 32  0 box  30 90  0 1   1.0 -1 0
RESID_rb3d   = 16 16 16 box  30 90 20 1   1.0 2 0
RESID_rc3d   = 16 16 16 ball 30 90 20 1   1.0 2 0
RESID_rc3di  = 16 16 16 ball 30 90 20 0.5 1.0 2 1
RESID=rb2d rb2dcn rb2di rc2d rc2di rr2d rb2dgs rb3d rc3d rc3di

# Part 4, MPI: each case with every number of processes in NPS
# name = kind (mode or resid) | the arguments as above
MPI_me2d     = mode  2 32  1   0.4 10  8  3 0
MPI_mn2dcn   = mode  2 32  0.5 0.4 10  8  3 1
MPI_me2dgs   = mode  2 32  1   0.4 10  8 -1 0
MPI_me3d     = mode  3 16  1   0.4 10  4  2 0
MPI_mrc2d    = resid 32 32  0 ball 30 90  0 1   1.0 3 0
MPI_mrc3di   = resid 16 16 16 ball 30 90 20 0.5 1.0 2 1
MPI=me2d mn2dcn me2dgs me3d mrc2d mrc3di

##########################
.PHONY: all serial mpi mode order resid list clean $(MODE) $(ORDER) $(RESID) $(MPI)
all: serial mpi
serial: mode order resid

# A group: run its cases (if needed), then print the table
SHOWROWS=for f in $^; do if [ -e $$f ]; then cat $$f; else cat $$f.failed; fi; done
mode: $(MODE:%=$(WORK)/%.row)
	@echo; $(HELP) header mode; $(SHOWROWS)
order: $(ORDER:%=$(WORK)/%.row)
	@echo; $(HELP) header order; $(SHOWROWS)
resid: $(RESID:%=$(WORK)/%.row)
	@echo; $(HELP) header resid; $(SHOWROWS)
mpi: $(MPI:%=$(WORK)/%.mpirow)
	@echo; $(HELP) header mpi; $(SHOWROWS)

# A single case: run it (if needed), then print its row(s) with the header
$(MODE): %: $(WORK)/%.row
	@$(HELP) header mode; $(SHOWROWS)
$(ORDER): %: $(WORK)/%.row
	@$(HELP) header order; $(SHOWROWS)
$(RESID): %: $(WORK)/%.row
	@$(HELP) header resid; $(SHOWROWS)
$(MPI): %: $(WORK)/%.mpirow
	@$(HELP) header mpi; $(SHOWROWS)

# Running a case. On failure, the row (saying FAILED and why) is kept as .failed,
# so the case is shown in the table and rerun next time.
$(MODE:%=$(WORK)/%.row): $(WORK)/%.row: dsi_mode.bbs dsitest.sh $(BBXSEXE) | $(WORK)
	$(COMMENT)
	@$(HELP) mode $* $(MODE_$*) > $@ || mv $@ $@.failed
$(ORDER:%=$(WORK)/%.row): $(WORK)/%.row: dsi_mode.bbs dsitest.sh $(BBXSEXE) | $(WORK)
	$(COMMENT)
	@$(HELP) order $* $(ORDER_$*) > $@ || mv $@ $@.failed
$(RESID:%=$(WORK)/%.row): $(WORK)/%.row: dsi_resid.bbs dsitest.sh $(MKGEOM) $(BBXSEXE) | $(WORK)
	$(COMMENT)
	@$(HELP) resid $* $(RESID_$*) > $@ || mv $@ $@.failed
$(MPI:%=$(WORK)/%.mpirow): $(WORK)/%.mpirow: dsi_mode.bbs dsi_resid.bbs dsitest.sh $(MKGEOM) $(BBXPEXE) | $(WORK)
	$(COMMENT)
	@$(HELP) mpi $* $(MPI_$*) > $@ || mv $@ $@.failed

$(WORK):
	@mkdir -p $@

list:
	@echo "mode:  $(MODE)"; echo "order: $(ORDER)"; echo "resid: $(RESID)"; echo "mpi:   $(MPI)"
clean:
	-rm -rf $(WORK)
