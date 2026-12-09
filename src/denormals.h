// Flush-to-zero (FTZ) and denormals-are-zero (DAZ) for the SW4 drivers.
//
// Denormal (subnormal) floats are values below FLT_MIN = 1.18e-38 (double:
// DBL_MIN = 2.2e-308). On Intel x86 an SSE/AVX instruction that takes or
// produces one goes through a microcode assist that costs on the order of a
// hundred cycles. A wave simulation fills its grid with them: ahead of the
// wavefront and deep in the attenuating and supergrid layers the solution
// decays smoothly towards zero and passes through the denormal range on the
// way. On MareNostrum 5 (Sapphire Rapids, 2 Hz, 9.07e9 points, 1092 ranks x 4
// threads, single precision) the step time climbed from 2.40 to 4.96 s/step
// over the first 310 steps and kept rising (5.9 s) as more of the grid went
// denormal. With FTZ|DAZ set it stayed at 2.37-2.40 s/step.
//
// Compilers normally do this for you: icpx with its default -fp-model=fast,
// and GCC/Clang with -ffast-math (crtfastmath.o), set both bits at start-up.
// SW4 builds with -fp-model=precise and refuses fast-math (see the policy at
// the top of cmake/SW4Optimization.cmake), so nothing sets them unless SW4
// does. SPECFEM (force_ftz() in main) and LAMMPS (issue #5213, the same icpx
// + -fp-model precise situation) do the same thing.
//
// FTZ/DAZ only replaces values below FLT_MIN/DBL_MIN by zero. It is not
// fast-math: it does not reassociate, contract or assume finite values, so
// std::isnan() and the NaN/Inf guards keep working.
//
// Control:
//   build    CMake option SW4_FTZ (default ON) sets SW4_FTZ_DEFAULT, the state
//            used when the environment says nothing.
//   run      environment variable SW4_FTZ overrides it either way: 0/n/off
//            turns FTZ/DAZ off (the bits are cleared), 1/y/on turns it on. So
//            one binary gives both sides of an A/B comparison.
//
// sw4_denormals_init() must be the first thing main() does: before MPI_Init,
// which may start progress threads, and before the first OpenMP parallel
// region. MXCSR is per thread. glibc's pthread_create gives a new thread the
// creator's floating-point environment, and Intel's libiomp5 additionally
// copies the master's FP control words to the workers at each fork
// (KMP_INHERIT_FP_CONTROL, on by default). Threads started by library
// constructors before main() (OpenBLAS's pool, for one) do not see it, but
// SW4's time stepping does not run on them.
#ifndef SW4_DENORMALS_H
#define SW4_DENORMALS_H

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ostream>
#include <string>
#include <strings.h>   // strcasecmp
#ifndef SW4_NOOMP
#include <omp.h>
#endif

#if defined(__SSE__) || defined(__x86_64__)
#include <xmmintrin.h>
#define SW4_HAVE_MXCSR 1
#else
#define SW4_HAVE_MXCSR 0
#endif

#ifndef SW4_FTZ_DEFAULT
#define SW4_FTZ_DEFAULT 1   // builds that bypass CMake (the Makefile) get the CMake default
#endif

// MXCSR bits: FTZ (bit 15) flushes denormal results to zero, DAZ (bit 6)
// treats denormal inputs as zero. FTZ alone still pays the assist when a
// denormal is read, e.g. from a memory variable written before FTZ was on.
static const unsigned int SW4_MXCSR_FTZ = 0x8000;
static const unsigned int SW4_MXCSR_DAZ = 0x0040;

struct Sw4Denormals
{
   bool available;       // x86 with SSE: MXCSR exists
   bool on;              // FTZ and DAZ are both set after init
   std::string why;      // "build default SW4_FTZ=ON", "environment SW4_FTZ=0", ...
   unsigned int mxcsr;   // MXCSR of the main thread after init
};

// Parse SW4_FTZ: 1 = on, 0 = off, -1 = not set or not understood.
static inline int sw4_ftz_env( const char* e )
{
   if( e == NULL || e[0] == '\0' )
      return -1;
   if( strcmp( e, "0" ) == 0 || e[0] == 'n' || e[0] == 'N' || strcasecmp( e, "off" ) == 0
       || strcasecmp( e, "false" ) == 0 )
      return 0;
   if( strcmp( e, "1" ) == 0 || e[0] == 'y' || e[0] == 'Y' || strcasecmp( e, "on" ) == 0
       || strcasecmp( e, "true" ) == 0 )
      return 1;
   return -1;
}

// Set (or clear) FTZ and DAZ on the calling thread. Call first in main().
static inline Sw4Denormals sw4_denormals_init()
{
   Sw4Denormals s;
   const char* e = getenv( "SW4_FTZ" );
   const int env = sw4_ftz_env( e );
   bool want = SW4_FTZ_DEFAULT != 0;
   if( env >= 0 )
   {
      want = env == 1;
      s.why = std::string( "environment SW4_FTZ=" ) + e;
   }
   else
   {
      s.why = SW4_FTZ_DEFAULT ? "build default SW4_FTZ=ON" : "build default SW4_FTZ=OFF";
      if( e != NULL && e[0] != '\0' )
         s.why += std::string( ", ignored unrecognised SW4_FTZ=" ) + e;
   }
#if SW4_HAVE_MXCSR
   s.available = true;
   const unsigned int bits = SW4_MXCSR_FTZ | SW4_MXCSR_DAZ;
   if( want )
      _mm_setcsr( _mm_getcsr() | bits );
   else if( env == 0 )
      // An explicit off clears the bits, so the "off" side of an A/B is off
      // even if something before main() had set them.
      _mm_setcsr( _mm_getcsr() & ~bits );
   // A build that defaults to off, with no SW4_FTZ, leaves MXCSR alone.
   s.mxcsr = _mm_getcsr();
   s.on = ( s.mxcsr & bits ) == bits;
#else
   s.available = false;
   s.on = false;
   s.mxcsr = 0;
   (void)want;
#endif
   return s;
}

// One line for rank 0's log, e.g.
//   FTZ/DAZ: on (build default SW4_FTZ=ON), MXCSR=0x9fc0, OpenMP threads with FTZ|DAZ: 4 of 4
// The OpenMP count is taken inside a parallel region, so it shows whether the
// workers inherited the master's MXCSR.
static inline void sw4_denormals_report( const Sw4Denormals& s, std::ostream& os )
{
#if SW4_HAVE_MXCSR
   char hex[16];
   snprintf( hex, sizeof( hex ), "0x%04x", s.mxcsr );
   os << "FTZ/DAZ: " << ( s.on ? "on" : "off" ) << " (" << s.why << "), MXCSR=" << hex;
#ifndef SW4_NOOMP
   const unsigned int bits = SW4_MXCSR_FTZ | SW4_MXCSR_DAZ;
   int nthreads = 0, nset = 0;
#pragma omp parallel reduction(+:nthreads,nset)
   {
      nthreads += 1;
      if( ( _mm_getcsr() & bits ) == bits )
         nset += 1;
   }
   os << ", OpenMP threads with FTZ|DAZ: " << nset << " of " << nthreads;
#endif
   os << std::endl;
#else
   os << "FTZ/DAZ: unavailable on this architecture (no x86 MXCSR; " << s.why
      << " has no effect)" << std::endl;
#endif
}

#endif
