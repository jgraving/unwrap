vm_ctrl <- list(units = "radians", template = "none", modulo = "2pi")
save_figure <- function(plot, name, width = 8, height = 4) {
  # The base pdf device's code page cannot represent a few of the glyph
  # labels (superscript minus, mu, kappa): its conversion warnings are
  # device-encoding noise, and the art still writes. The agg-rendered
  # PNG shows every glyph, so only the pdf save is silenced.
  suppressWarnings(
    ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), plot,
      width = width, height = height))
  show_figure(plot, name, width, height)
}

# Same published source files as the Python loaders; keep their local
# checkout under the repository root, reachable from notebooks_r/ too.
# An existing checkout can be supplied through UNWRAP_DATA_ROOT.
data_root <- Sys.getenv("UNWRAP_DATA_ROOT",
                        unset = file.path(repo_root, "unwrap-data"))
