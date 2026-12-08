# ineqx ggplot2 theme

A custom ggplot2 theme for consistent styling of ineqx plots. Use as
`+ theme_ineqx` in ggplot2 pipelines.

## Usage

``` r
theme_ineqx
```

## Examples

``` r
library(ggplot2)
ggplot(mtcars, aes(wt, mpg)) + geom_point() + theme_ineqx

```
