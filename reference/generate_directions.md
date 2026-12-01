# Generate Random Projection Directions

Obtain `L` vectors sampled uniformly at random from the unit sphere in
`d`-dimensional Euclidean space.

## Usage

``` r
generate_directions(L, d)
```

## Arguments

- L:

  Number of projection directions.

- d:

  Dimensionality of the ambient space.

## Value

An `L` by `d` matrix, each row of which contains a unit vector.

## Examples

``` r
generate_directions(10, 4)
#>              [,1]        [,2]        [,3]        [,4]
#>  [1,] -0.37804051 -0.60265019  0.42134167 -0.56246717
#>  [2,] -0.05709977 -0.81322489 -0.09027161 -0.57206288
#>  [3,] -0.69112943 -0.22643803 -0.47383826  0.49653120
#>  [4,]  0.10350121 -0.39344164  0.88749652  0.21642806
#>  [5,]  0.12507299  0.29117104 -0.94394234  0.09246102
#>  [6,]  0.72947852  0.15406487 -0.52532257 -0.41007476
#>  [7,]  0.36664103  0.86505578 -0.33866551  0.05058189
#>  [8,]  0.70219755 -0.53770645 -0.42134717 -0.20064131
#>  [9,] -0.07898676 -0.02677904  0.31024366  0.94699147
#> [10,] -0.51443548 -0.47075220 -0.31604554 -0.64332241
plot(generate_directions(25, 2))
```
