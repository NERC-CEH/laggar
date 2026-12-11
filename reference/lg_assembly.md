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
  incindex2 = NULL,
  response_name = NULL,
  covariate_name = NULL,
  index_name = NULL,
  index2_name = NULL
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

- response_name:

  The name of the response variable in the resulting list, by default
  `NULL` i.e. "response"

- covariate_name:

  The name of the covariate matrix in the resulting list, by default
  `NULL` i.e. "covariate"

- index_name:

  The name of the index matrix in the resulting list, by default `NULL`
  i.e. "index" in the case of one indexing matrix and "index1" in the
  case of two matrices

- index2_name:

  The name of the second index matrix in the resulting list, by default
  `NULL` i.e. "index2" (if present)

## Value

list
