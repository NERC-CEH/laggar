# Assembling

Assembling

## Usage

``` r
lg_assembly(
  response,
  covariate,
  index_seq = NULL,
  minindex = NULL,
  maxindex = NULL,
  incindex = NULL,
  index2_seq = NULL,
  minindex2 = NULL,
  maxindex2 = NULL,
  incindex2 = NULL
)
```

## Arguments

- response:

  Vector of response values

- covariate:

  Matrix of covariate values, assembled by lg\_ summary functions

- index_seq:

  Sequence of index values used to index the covariate matrix

- minindex:

  Minimum index, ignored if `index_seq` specified

- maxindex:

  Maximum index, ignored if `index_seq` specified

- incindex:

  index increment, ignored if `index_seq` specified

- index2_seq:

  Sequence of index values used to create the second index of the
  covariate matrix

- minindex2:

  Minimum index for second index, ignored if `index2_seq` specified

- maxindex2:

  Maximum index for second index, ignored if `index2_seq` specified

- incindex2:

  index increment for second index, ignored if `index2_seq` specified

## Value

list
