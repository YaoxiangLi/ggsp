# Plot Each Deconvolution Variable Across Patients

Plot Each Deconvolution Variable Across Patients

## Usage

``` r
plot_across_deconv(
  meta,
  ref_data,
  deconv_method,
  out_dir = "across_patients",
  ncol = 5
)
```

## Arguments

- meta:

  Metadata returned by \[read_spatial_meta()\].

- ref_data:

  Reference-data identifier.

- deconv_method:

  Deconvolution method identifier.

- out_dir:

  Output directory.

- ncol:

  Number of plot columns.
