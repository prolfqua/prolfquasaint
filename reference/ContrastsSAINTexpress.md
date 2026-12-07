# Wrapper to results produced by SAINTexpress

SAINTexpress writes

## Value

An R6 class generator.

## See also

the ROPECA summary in prolfqua (\`build_contrast_analysis(method =
"ropeca_nested")\`)

Other modelling:
[`ContrastsSAINTFacade`](https://prolfqua.github.io/prolfquasaint/reference/ContrastsSAINTFacade.md)

## Super class

[`prolfqua::ContrastsInterface`](https://fgcz.github.io/prolfqua/reference/ContrastsInterface.html)
-\> `ContrastsSAINTexpress`

## Public fields

- `contrast_result`:

  data.frame with the contrast computation results

- `model_name`:

  model name

- `feature_id`:

  feature id column, default 'Prey'

## Methods

### Public methods

- [`ContrastsSAINTexpress$new()`](#method-ContrastsSAINTexpress-initialize)

- [`ContrastsSAINTexpress$get_contrast_sides()`](#method-ContrastsSAINTexpress-get_contrast_sides)

- [`ContrastsSAINTexpress$get_linfct()`](#method-ContrastsSAINTexpress-get_linfct)

- [`ContrastsSAINTexpress$get_contrasts()`](#method-ContrastsSAINTexpress-get_contrasts)

- [`ContrastsSAINTexpress$get_plotter()`](#method-ContrastsSAINTexpress-get_plotter)

- [`ContrastsSAINTexpress$to_wide()`](#method-ContrastsSAINTexpress-to_wide)

- [`ContrastsSAINTexpress$get_rank()`](#method-ContrastsSAINTexpress-get_rank)

- [`ContrastsSAINTexpress$get_ora()`](#method-ContrastsSAINTexpress-get_ora)

- [`ContrastsSAINTexpress$clone()`](#method-ContrastsSAINTexpress-clone)

Inherited methods

- [`prolfqua::ContrastsInterface$column_description()`](https://prolfqua.github.io/prolfqua/html/ContrastsInterface.html#method-ContrastsInterface-column_description)
- [`prolfqua::ContrastsInterface$contrast_summary_table()`](https://prolfqua.github.io/prolfqua/html/ContrastsInterface.html#method-ContrastsInterface-contrast_summary_table)
- [`prolfqua::ContrastsInterface$extra_artifacts()`](https://prolfqua.github.io/prolfqua/html/ContrastsInterface.html#method-ContrastsInterface-extra_artifacts)
- [`prolfqua::ContrastsInterface$filter_significant()`](https://prolfqua.github.io/prolfqua/html/ContrastsInterface.html#method-ContrastsInterface-filter_significant)
- [`prolfqua::ContrastsInterface$get_Plotter()`](https://prolfqua.github.io/prolfqua/html/ContrastsInterface.html#method-ContrastsInterface-get_Plotter)
- [`prolfqua::ContrastsInterface$get_config()`](https://prolfqua.github.io/prolfqua/html/ContrastsInterface.html#method-ContrastsInterface-get_config)
- [`prolfqua::ContrastsInterface$get_missing()`](https://prolfqua.github.io/prolfqua/html/ContrastsInterface.html#method-ContrastsInterface-get_missing)
- [`prolfqua::ContrastsInterface$get_record()`](https://prolfqua.github.io/prolfqua/html/ContrastsInterface.html#method-ContrastsInterface-get_record)

------------------------------------------------------------------------

### `ContrastsSAINTexpress$new()`

initialize

#### Usage

    ContrastsSAINTexpress$new(
      contrastsdf,
      feature_id = "Prey",
      model_name = "ContrastSaint"
    )

#### Arguments

- `contrastsdf`:

  return value of
  [`runSaint`](https://prolfqua.github.io/prolfquasaint/reference/saintExpress.md)

- `feature_id`:

  feature id column, default "Prey"

- `model_name`:

  name of model

------------------------------------------------------------------------

### `ContrastsSAINTexpress$get_contrast_sides()`

show contrasts

#### Usage

    ContrastsSAINTexpress$get_contrast_sides()

#### Returns

data.frame

------------------------------------------------------------------------

### `ContrastsSAINTexpress$get_linfct()`

no available for SaintExpress

#### Usage

    ContrastsSAINTexpress$get_linfct()

------------------------------------------------------------------------

### `ContrastsSAINTexpress$get_contrasts()`

get contrasts

#### Usage

    ContrastsSAINTexpress$get_contrasts(all = FALSE)

#### Arguments

- `all`:

  should all columns be returned (default FALSE)

- `global`:

  use a global linear function (determined by get_linfct)

------------------------------------------------------------------------

### `ContrastsSAINTexpress$get_plotter()`

get
[`ContrastsPlotter`](https://fgcz.github.io/prolfqua/reference/ContrastsPlotter.html)

#### Usage

    ContrastsSAINTexpress$get_plotter(
      fc_threshold = 1,
      SaintScore = 0.75,
      bfdr_threshold = 0.1
    )

#### Arguments

- `fc_threshold`:

  fold change threshold to show

- `SaintScore`:

  SaintScore threshold to show in the heatmap.

- `bfdr_threshold`:

  BFDR threshold

#### Returns

[`ContrastsPlotter`](https://fgcz.github.io/prolfqua/reference/ContrastsPlotter.html)

------------------------------------------------------------------------

### `ContrastsSAINTexpress$to_wide()`

convert to wide format

#### Usage

    ContrastsSAINTexpress$to_wide(columns = c("SaintScore", "BFDR"))

#### Arguments

- `columns`:

  value column default SaintScore, BFDR

#### Returns

data.frame

------------------------------------------------------------------------

### `ContrastsSAINTexpress$get_rank()`

get signed rank-list input table for enrichment tools.

#### Usage

    ContrastsSAINTexpress$get_rank(score = NULL)

#### Arguments

- `score`:

  column to use as rank score, or NULL for the effect size this backend
  reports

#### Returns

data.frame with feature id, contrast, and score columns.

------------------------------------------------------------------------

### `ContrastsSAINTexpress$get_ora()`

get SAINT ORA input table.

#### Usage

    ContrastsSAINTexpress$get_ora(
      up = TRUE,
      FDR_threshold = 0.05,
      diff_threshold = 1
    )

#### Arguments

- `up`:

  if TRUE return bait-enriched prey, otherwise negative effects

- `FDR_threshold`:

  BFDR threshold

- `diff_threshold`:

  log2 EFC threshold

#### Returns

filtered SAINT contrast data.frame for ORA input.

------------------------------------------------------------------------

### `ContrastsSAINTexpress$clone()`

The objects of this class are cloneable with this method.

#### Usage

    ContrastsSAINTexpress$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
seout <- prolfqua::prolfqua_data("data_SAINTe_output", package = "prolfquasaint")
cse <- ContrastsSAINTexpress$new(seout$list)
stopifnot(dim(cse$to_wide()) == c(64,13))
cse$get_contrast_sides()
#>       contrast group_1 group_2
#> 1 b vs Control       b Control
#> 2 c vs Control       c Control
#> 3 d vs Control       d Control
#> 4 e vs Control       e Control
stopifnot(dim(cse$get_contrasts()) == c(236,8))
cse$get_linfct()
#> NULL
pl <- cse$get_plotter()
stopifnot(c("gg", "ggplot") %in% class(pl$volcano()$FDR))
```
