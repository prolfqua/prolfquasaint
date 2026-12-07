# Changelog

## prolfquasaint 0.99.2

- Requires prolfqua \>= 1.12.0: the SAINTexpress application scripts
  build their data with
  [`prolfqua::build_lfqdata()`](https://fgcz.github.io/prolfqua/reference/build_lfqdata.html)
  and keep the results of `remove_small_intensities()` and
  `rename_response()`, which now return a new object.

## prolfquasaint 0.99.1

- Requires prolfqua \>= 1.11.0 and follows its naming:
  `ContrastsSAINTexpress` results have the columns `model_name` and
  `avg_abundance` (were `modelName`, `avgAbd`);
  `ContrastsSAINTexpress$new()` takes `feature_id` and `model_name`
  (were `subject_id`, `modelName`), with fields of the same names; the
  plot getter is `get_plotter()` (was `get_Plotter()`).
- The `saint` method registers with `needs_log = FALSE`, so
  `build_contrast_analysis(method = "saint")` accepts untransformed
  intensities and spectral counts.
- `ContrastsSAINTexpress$to_wide()` no longer calls the deprecated
  [`prolfqua::pivot_model_contrasts_to_wide()`](https://fgcz.github.io/prolfqua/reference/pivot_model_contrasts_to_wide.html);
  its output is unchanged.
- The SAINTexpress report uses the lowercase `LFQData` getters and
  passes `feature_id = "Prey"` to `volcano_plotly()`, whose defaults now
  follow prolfqua contrast tables.

## prolfquasaint 0.99.0

- Requires prolfqua \>= 1.10.0.
  [`transform_force()`](https://prolfqua.github.io/prolfquasaint/reference/transform_force.md)
  uses
  [`prolfqua::transform_response()`](https://fgcz.github.io/prolfqua/reference/transform_response.html);
  the SAINTexpress report scripts log2-transform with
  [`prolfqua::transform_lfqdata()`](https://fgcz.github.io/prolfqua/reference/transform_lfqdata.html).

- New exported
  [`get_uniprot_id_from_fasta_header()`](https://prolfqua.github.io/prolfquasaint/reference/get_uniprot_id_from_fasta_header.md),
  used by the SAINTexpress report script; prolfqua 1.10.0 removed its
  copy.

- Withdrawn: the configuration of `data_IonstarProtein_subsetNorm` uses
  `ident_q_value` again, matching prolfqua main.

- [`copy_SAINT_express()`](https://prolfqua.github.io/prolfquasaint/reference/copy_SAINT_express.md)
  copies the report template with its own helper instead of
  `prolfqua::script_copy_helper_vec()`, which prolfqua 1.9.5 deprecates;
  it no longer prints a message per copied file.

- The SAINTexpress report counts proteins from the first column of
  `hierarchy_counts()`, and the `MissingInformation` sheet comes without
  the `isotopeLabel` column; prolfqua 1.9.5 is label-free only.

- Requires prolfqua \>= 1.9.5 and uses its renamed simulator argument
  `n_proteins`.

- SAINT plots give histogram bins as `breaks`, the name prolfqua 1.9.2
  uses for a `ContrastsPlotter` histogram spec (it was `xlim`); requires
  prolfqua \>= 1.9.2.

- The pure-R engine (`runSaint(engine = "r")`) comes from the package
  SAINTexpress, the new name of saintexpress since its 1.0.0 CRAN
  release.

- Installing prolfquasaint from GitHub
  (`pak::pak("prolfqua/prolfquasaint")`, CI) finds SAINTexpress in the
  renamed `prolfqua/SAINTexpress` repository; after the rename the
  install stopped with “Can’t find package called SAINTexpress”.

- `runSaint(engine = "r", optimizer = "nloptr")` stops with an error
  when nloptr is not installed, as saintexpress 0.99.4 does, instead of
  using `optim` without notice.

- The example datasets `data_SAINTe_output` and
  `data_IonstarProtein_subsetNorm` now ship with prolfquasaint (they
  were removed from prolfqua 1.9.0); load them with
  `prolfqua::prolfqua_data(<name>, package = "prolfquasaint")`.

- SAINT contrast tables now carry `estimate_type = "observed"`, like
  every other modelling backend. SAINTexpress imputes nothing, so the
  column was absent entirely, and a downstream consumer asking to
  exclude imputed estimates had no way to tell “nothing was imputed”
  from “provenance unknown”.

- Development installs and CI now follow the current `saintexpress`
  repository instead of requesting a pinned historical commit.

- `get_rank()` now accepts `score = NULL` to mean “use the effect size
  this backend reports”, as the `ContrastsInterface` contract defines
  it. Passing `NULL` previously selected no column at all and produced a
  rank table with no score, which broke callers that let the backend
  choose its own rank.

## prolfquasaint 0.1.6

- Require the SAINTexpress control-variance fix so container
  installations cannot reuse an older `saintexpress` revision that fails
  on constant control profiles.

## prolfquasaint 0.1.5

- Declared `cyclocomp` as a development dependency so package linting
  works in a fresh checkout.
- Declared the non-CRAN dependencies `prolfqua` and `saintexpressbin` in
  `Remotes` so the package installs from a fresh clone (previously only
  `saintexpress` was listed).
- Prepared package metadata, documentation, vignettes, and CI for
  Bioconductor-style checks.
