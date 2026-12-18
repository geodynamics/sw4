#ifndef SW4_FFTW_H
#define SW4_FFTW_H

#include "sw4.h"
#include <fftw3-mpi.h>

// Match the transform and the MPI slab decomposition to the wavefield type.
#ifdef SW4_SINGLE_PRECISION
#define SW4_FFTW(name) fftwf_ ## name
#else
#define SW4_FFTW(name) fftw_ ## name
#endif

#endif
