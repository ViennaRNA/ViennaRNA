/*
 *  fill the c and fML matrices of a batch of sequences on the device
 *  Based on code by W. B. Langdon (2017, 2018)
 */

#define FM1(H,ij)            VC[H]->matrices->fM1[ij]
#define Indx(H,i,j)            (VC[H]->jindx[j]+i)

PRIVATE void
chunk_fill_arrays(const int nfiles, vrna_fold_compound_t **VC, int* Energy,
                const size_t *row_off_H, const size_t *tri_off_H) {

  int               i, j, length, turn, noGUclosure, uniq_ML;
  vrna_param_t      *P;

  /* the sweep runs over the longest sequence; shorter ones join at their own first row */
  length            = 0;
  for(int H=0; H<nfiles; H++)
    if((int)VC[H]->length > length) length = (int)VC[H]->length;
  P                 = VC[0]->params;

  noGUclosure       = P->model_details.noGUclosure;
  uniq_ML           = P->model_details.uniq_ML;
  turn              = P->model_details.min_loop_size;

  if((turn < 0) || (turn > length))
    turn = length;


  /* only fM1 is prefilled on the host, c and fML are initialised on the device */
 for(int H=0;H<nfiles;H++) {
  for(j = 1; j <= (int)VC[H]->length; j++)
    if(uniq_ML)
      for(i = 1; i <= j; i++)
        FM1(H,Indx(H,i,j)) = INF;
 }
  vrna_cuda_init_fML(nfiles,length,tri_off_H[nfiles],row_off_H[nfiles]);

  if (length <= turn){
    /* no sequence is longer than turn; the device matrices already hold INF */
    (void)i; (void)j;
    /* return free energy of unfolded chain */
    for(int H=0;H<nfiles;H++) {
      Energy[H] = 0;
    }
    return;
  }

#include "fill_arrays_loop.c"
}
