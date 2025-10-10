### Definition of the MsFEM parameters

The file `[parameters.txt]` is read when `[init.idp]` is included in the MsFEM routine.

#### [parameters.txt]

| Variable name      | Options               | Effect                                                                                           |
|-------------------|---------------------|-------------------------------------------------------------------------------------------------|
| L                 | Positive real number | Size of the square domain on which the PDE is posed                                             |
| N                 | Positive integer     | Number of triangles on each side of the square domain to build the fine mesh                    |
| n                 | Positive integer     | Number of triangles on each side of the square domain to build the coarse mesh <br> Should divide N |
| eps               | Positive real number | Microscopic parameter in the definition of the PDE coefficients                                  |
| NumCoeffDiff      | Positive integer     | Number of coefficients used to define the diffusion coefficient of the PDE                       |
| NumberEigenValue  | Positive integer     | Number of eigenvalues to compute in the simulation                                              |
| osCoef            | Positive real number | Homothety ratio for MsFEM with oversampling <br> No oversampling is used when its value is smaller than the threshold `osThr` set to 0.5 in `[init.idp]` |
