/*
 *  the row sweep of chunk_fill_arrays(), included into its body
 *  Based on code by W. B. Langdon (2017, 2018)
 */

/* prefix sums of the row widths of row R: SO for c and fML, SD for the decomposition */
#define ROW_WIDTH_TABLES(R, SO, SD) do { \
    for(int h_=0; h_<nfiles; h_++) { \
      const int so_ = ((int)VC[h_]->length - (R) - turn); \
      const int sd_ = ((int)VC[h_]->length - (R) - 2*turn - 2); \
      w_so_[h_] = (so_ > 0) ? (size_t)so_ : 0; \
      w_sd_[h_] = (sd_ > 0) ? (size_t)sd_ : 0; \
    } \
    compute_flatten_offsets(nfiles, w_so_, (SO)); \
    compute_flatten_offsets(nfiles, w_sd_, (SD)); \
  } while(0)

  size_t *w_so_ = (size_t *)vrna_alloc(sizeof(size_t) * nfiles);
  size_t *w_sd_ = (size_t *)vrna_alloc(sizeof(size_t) * nfiles);

  int sweep_iters = length-turn-1;

  /* build the width tables of all rows and upload them once */
  vrna_cuda_rowtab_begin(nfiles, sweep_iters);
  for(int r = sweep_iters; r >= 1; r--) {
    ROW_WIDTH_TABLES(r, vrna_cuda_rowtab_size_host(r), vrna_cuda_rowtab_side_host(r));
  }
  vrna_cuda_rowtab_upload_all();

  for (i = sweep_iters; i >= 1; i--) {
    /* the rest of the sweep is skipped after a failed CUDA call */
    if (vrna_cuda_failed())
      break;

    const size_t* size_off_H = vrna_cuda_rowtab_size_host(i);
    const size_t* side_off_H = vrna_cuda_rowtab_side_host(i);

    vrna_cuda_int_loop_i(nfiles,VC,i,turn,length,size_off_H);

    vrna_cuda_hp_mb_3p_i(nfiles,VC,i,turn,length,size_off_H);
    vrna_cuda_new_c_i(nfiles, i, turn, noGUclosure, row_off_H, size_off_H);

    vrna_cuda_load_c(nfiles,i,turn,length,size_off_H);

    vrna_cuda_fml_scan_i(nfiles, i, turn, row_off_H, size_off_H);

    /* multibranch decomposition of row i, then fML[j] = MIN2(fML[j], DMLi[j]) */
    vrna_cuda_md_row(nfiles,i,turn,length,row_off_H,size_off_H,side_off_H);

    /* DMLi of row i becomes DMLi1 on the device */
    vrna_cuda_md_snapshot_dml();
  }

  /* write out the rows still held in the c ring, then release the row tables */
  vrna_cuda_c_ring_end(nfiles);
  vrna_cuda_rowtab_end();
  free(w_so_);
  free(w_sd_);

  vrna_log_info("sweep shape: %d sequences, %d rows", nfiles, sweep_iters);
