# Remove the compiled Stan models of BayesianEFA

Deletes the cache where
[`befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa.md)
keeps the compiled Stan models. They are compiled again the next time
they are needed.

## Usage

``` r
befa_clear_cache()
```

## Value

Invisibly, the number of models removed.
