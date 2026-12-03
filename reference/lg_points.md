# Get number of points within varying distances

Get number of points within varying distances

## Usage

``` r
lg_points(
  x,
  y,
  dist_seq = NULL,
  bound_poly = NULL,
  mindist = NULL,
  maxdist = NULL,
  incdist = NULL,
  z_var = NULL,
  z_seq = NULL,
  z_labels = FALSE
)
```

## Arguments

- x:

  The measurement points

- y:

  The points to be summed

- dist_seq:

  The sequence of distance values

- bound_poly:

  Optional polygon to be kept within

- mindist:

  The minimum distance, ignored if dist_seq is specified

- maxdist:

  The maximum distance, ignored if dist_seq is specified

- incdist:

  The distance increment, ignored if dist_seq is specified

- z_var:

  The name of a variable within y to split y by, to allow 3D models,
  default is `NULL`, i.e. no splitting

- z_seq:

  The sequence of values to split `z_var` by, will be handed to cut()

- z_labels:

  The labels for the `z_var` split, by default `"FALSE"` and the output
  is labelled as integers

## Value

list containing matrices of the number of points (`buffer_values`),
buffer area (`buffer_area`) and average number of points per unit area
(`value_parea`) for every distance increment. All matrices will have
number of rows equal to the number of measurement points unless
`bound_poly = NULL` in which case `buffer_area` and `points_parea` will
be returned as `NA`.
