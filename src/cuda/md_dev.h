/* device helpers to address and decode the 16-bit fML column store */
#ifndef VRNA_CUDA_MD_DEV_H
#define VRNA_CUDA_MD_DEV_H

/* baseline slot of cell idx (>= 1) of column j in record H; no block spans two columns */
__device__ __forceinline__ size_t
fml_bidx(const size_t* __restrict__ base_off_H, const size_t* __restrict__ colb_off,
         const int H, const int j, const int idx) {
  return base_off_H[H] + colb_off[j] + (size_t)((unsigned)(idx - 1)/FML_BLK);
}

/* energy of the cell stored at t as a 16-bit offset from baseline bidx */
__device__ __forceinline__ int
fml_decode(const short* __restrict__ j16, const int* __restrict__ b,
           const size_t t, const size_t bidx) {
  const short o = j16[t];
  return (o == FML_INF16) ? INF : (b[bidx] + (int)o);
}

#endif /* VRNA_CUDA_MD_DEV_H */
