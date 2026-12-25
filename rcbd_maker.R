make_rcbd_sheet <- function(
    tape_types = c("duct", "clear", "masking"),
    lengths = c("short", "medium", "long"),
    n_blocks = 2,
    prefix = "P",
    seed = 20261220
) {
  set.seed(seed)
  base_grid <- expand.grid(
    tape_type = tape_types,
    length = lengths,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  
  blocks <- lapply(seq_len(n_blocks), function(b) {
    perm <- base_grid[sample(nrow(base_grid)), , drop = FALSE]
    data.frame(
      block = b,
      run_order = seq_len(nrow(perm)),
      strip_id = sprintf("%s%d-%02d", prefix, b, seq_len(nrow(perm))),
      tape_type = perm$tape_type,
      length = perm$length,
      carrier_clamp_g = NA_real_,
      max_mass_g = NA_real_,
      hold_s = NA_real_,
      failure_timing = NA_character_,
      failure_mode = NA_character_,
      residue = NA_character_,
      trial_time_s = NA_real_,
      notes = "",
      stringsAsFactors = FALSE
    )
  })
  
  out <- do.call(rbind, blocks)
  stopifnot(all(table(out$block, out$tape_type, out$length) == 1L))
  out
}

pilot_df <- make_rcbd_sheet(n_blocks = 2, prefix = "P", seed = 101)
write.csv(pilot_df, "pilot_randomisation.csv", row.names = FALSE)
