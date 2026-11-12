#
# Makefile for the HEXTOR driver
#
# FC must be an HDF5-aware Fortran wrapper (h5fc/h5pfc) around the compiler
# the flags are written for.  On camelot (arthur and merlin) that is
# /opt/hdf5/bin/h5fc, an HDF5 built against Intel ifx on each machine;
# source /opt/intel/oneapi/setvars.sh before building
# or running, or the driver dies at start-up looking for libimf.so.  On another
# machine override it on the command line (`make FC=h5pfc`) rather than editing
# this file.  Paths are relative to this directory, so nothing else is
# machine-specific.
FC = /opt/hdf5/bin/h5fc

# Flags for Intel ifx.  The published binaries were built with -parallel in
# this list, which ifx does not support and ignored with a warning (#10148),
# so it is dropped here; auto-parallelisation was never in effect.
FLAGS = -r8 -align all -warn nogeneral -O3 -g
# Flags for gfortran
#FLAGS = -fdefault-real-8 -Wall -frecursive -O3 -g

TARGET  = driver
OBJECTS = radiation.o driver.o

# The check after linking is for camelot.  arthur's system startup files mark
# every program linked there as needing an x86-64-v3 CPU, and merlin (no AVX2)
# refuses to load it, so a driver built on arthur runs on arthur alone.  That
# is fine for science runs, which belong on arthur, but the regression test
# runs on merlin and needs a binary built there.  A driver built on merlin
# runs on both and gives arthur's numbers on arthur, identical to a local build.
$(TARGET) : $(OBJECTS)
	$(FC) $(FLAGS) -o $(TARGET) $(OBJECTS)
	@if readelf -n $(TARGET) 2>/dev/null | grep -q 'x86-64-v3'; then \
	  echo ''; \
	  echo "NOTE: $(TARGET) was linked on $$(hostname -s) and needs an x86-64-v3 CPU:"; \
	  echo '  it runs on arthur, but merlin refuses to load it, so the regression test'; \
	  echo '  (which runs on merlin) cannot use it.  For a driver that runs on both:'; \
	  echo "  ssh merlin 'cd $(CURDIR) && source /opt/intel/oneapi/setvars.sh >/dev/null && make new'"; \
	  echo ''; \
	fi

radiation.o : radiation/radiation.f90
	$(FC) $(FLAGS) -c radiation/radiation.f90
# driver.f USEs the radiation module, so its .mod file must exist first.
driver.o : driver.f radiation.o
	$(FC) $(FLAGS) -c driver.f

clean:
	rm -f $(OBJECTS) $(TARGET) radiation_mod.mod
new:
	$(MAKE) clean
	$(MAKE)
