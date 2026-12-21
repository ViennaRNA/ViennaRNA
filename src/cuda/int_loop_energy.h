/*
 *  Based on code by W. B. Langdon (2017, 2018)
 */


#ifndef VRNA_CUDA_INT_LOOP_ENERGY_H
#define VRNA_CUDA_INT_LOOP_ENERGY_H

#include "ViennaRNA/params/constants.h"


/*
 *  Energy in dcal/mol of the stack, bulge or interior loop closed by a pair of type `type`
 *  that encloses a pair of type `type_2`, as vrna_E_internal() of the library
 *
 *  n1 unpaired bases on the 5' side; ns, nl the smaller and the larger side; si1, sj1 and
 *  sp1, sq1 the mismatches of the closing and of the enclosed pair. max_ninio is MAX_NINIO.
 */
__device__ inline int
IntLoop_X(const int n1,
          const int ns,
          const int nl,
          const int type,
          const int type_2,
          const int si1,
          const int sj1,
          const int sp1,
          const int sq1,
          const int TerminalAU,
          const int ninio2,
          const int max_ninio,
          const int bulge[MAXLOOP+1],
          const int internal_loop[MAXLOOP+1],
          const float lxc,
          const int mismatchI[NBPAIRS+1][5][5],
          const int mismatch1nI[NBPAIRS+1][5][5],
          const int mismatch23I[NBPAIRS+1][5][5],
          const int stack[NBPAIRS+1][NBPAIRS+1],
          const int int11[NBPAIRS+1][NBPAIRS+1][5][5],
          const int int21[NBPAIRS+1][NBPAIRS+1][5][5][5],
          const int int22[NBPAIRS+1][NBPAIRS+1][5][5][5][5]){

  int u, energy;
  energy = INF;

  if (nl == 0) {
    return stack[type][type_2];  /* stack */
  }

  if (ns==0) {                      /* bulge */
    energy = (nl<=MAXLOOP)? bulge[nl]:
      (bulge[30]+(int)(lxc*log(nl/30.0f)));
    if (nl==1) {
      energy += stack[type][type_2];
    }
    else {
      if (type>2) energy += TerminalAU;
      if (type_2>2) energy += TerminalAU;
    }
    return energy;
  }
  else {                            /* interior loop */
    if (ns==1) {
      if (nl==1) {                    /* 1x1 loop */
        return int11[type][type_2][si1][sj1];
      }
      if (nl==2) {                  /* 2x1 loop */
        if (n1==1) {
          energy = int21[type][type_2][si1][sq1][sj1];
        }
        else {
          energy = int21[type_2][type][sq1][si1][sp1];
        }
        return energy;
      }
      else {  /* 1xn loop */
        energy = (nl+1<=MAXLOOP) ? (internal_loop[nl+1]) :
                 (internal_loop[30]+(int)(lxc*log((nl+1)/30.0f)));
        energy += MIN2(max_ninio, (nl-ns)*ninio2);
        energy += mismatch1nI[type][si1][sj1] + mismatch1nI[type_2][sq1][sp1];
        return energy;
      }
    }
    else if (ns==2) {
      if(nl==2)      {              /* 2x2 loop */
        return int22[type][type_2][si1][sp1][sq1][sj1];}
      else if (nl==3){              /* 2x3 loop */
        energy = internal_loop[5]+ninio2;
        energy += mismatch23I[type][si1][sj1] + mismatch23I[type_2][sq1][sp1];
        return energy;
      }

    }
    { /* generic interior loop (no else here!)*/
      u = nl + ns;
      energy = (u <= MAXLOOP) ? (internal_loop[u]) : (internal_loop[30]+(int)(lxc*log((u)/30.0f)));

      energy += MIN2(max_ninio, (nl-ns)*ninio2);

      energy += mismatchI[type][si1][sj1] + mismatchI[type_2][sq1][sp1];
    }
  }
  return energy;
}

#endif
