screen_df <- vectors[order(vectors$order, vectors$density, vectors$fname), ]
screen_df$y <- mod_circular(atan2(screen_df$dY, screen_df$dX))
screen_df$t_order <- 2 * screen_df$order - 1
screen_df$t_density <- 2 * log2(screen_df$density) / log2(64) - 1
stopifnot(nrow(screen_df) == 444L,
          all(abs(screen_df$t_order) <= 1), all(abs(screen_df$t_density) <= 1))
head(screen_df)
