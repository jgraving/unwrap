# A shell with R, rix and nix-prefetch-git from the same rstats-on-nix
# snapshot that ../default.nix pins, for regenerating default.nix:
#
#   nix-shell nix/rix-shell.nix --run "Rscript nix/gen-env.R"
let
  pkgs = (import ../default.nix).pkgs;
in
pkgs.mkShell {
  buildInputs = [ pkgs.R pkgs.rPackages.rix pkgs.nix-prefetch-git ];
  # Keep a local renv autoloader (.Rprofile) out of the way here as well.
  RENV_ACTIVATE_PROJECT = "FALSE";
}
