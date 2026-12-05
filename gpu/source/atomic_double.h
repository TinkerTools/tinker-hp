#ifndef TINKERHP_ATOMIC_DOUBLE_H
#define TINKERHP_ATOMIC_DOUBLE_H

/* Double-precision atomicAdd exists only for sm_60 and newer, while the
   all-architecture build also compiles sm_52 and sm_53 device code. */
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ < 600
__device__ inline double atomicAdd(double* address, double val)
{
   /* 64-bit view of the same address, so atomicCAS can operate on the bit pattern. */
   unsigned long long int* address_as_ull = (unsigned long long int*)address;
   unsigned long long int old = *address_as_ull, assumed;
   do {
      assumed = old;
      old = atomicCAS(address_as_ull, assumed,
                      __double_as_longlong(val + __longlong_as_double(assumed)));
   } while (assumed != old);
   return __longlong_as_double(old);
}
#endif

#endif
