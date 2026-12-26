/*
 *  Based on code by W. B. Langdon (2017, 2018), after find_nth_clear_bit() by njuffa
 */

#ifndef VRNA_CUDA_NTH_BIT_H
#define VRNA_CUDA_NTH_BIT_H

/* position of the n-th set bit of a, n counting from 0, or -1; c32 receives the popcount */
__device__ inline
int find_nth_set_bit (unsigned int a, int n, int& c32)
    {
        int t, i = n, r = 0;
        unsigned int c1 = a;
        unsigned int c2 = c1 - ((c1 >> 1) & 0x55555555);
        unsigned int c4 = ((c2 >> 2) & 0x33333333) + (c2 & 0x33333333);
        unsigned int c8 = ((c4 >> 4) + c4) & 0x0f0f0f0f;
        unsigned int c16 = ((c8 >> 8) + c8);
        c32 = ((c16 >> 16) + c16) & 0x3f;
        t = (c16    ) & 0x1f; if (i >= t) { r += 16; i -= t; }
        t = (c8 >> r) & 0x0f; if (i >= t) { r +=  8; i -= t; }
        t = (c4 >> r) & 0x07; if (i >= t) { r +=  4; i -= t; }
        t = (c2 >> r) & 0x03; if (i >= t) { r +=  2; i -= t; }
        t = (c1 >> r) & 0x01; if (i >= t) { r +=  1;         }
        if (n >= c32) r = -1;
        return r; 
    }

#endif
