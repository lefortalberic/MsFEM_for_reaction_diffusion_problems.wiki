### Initialization and Parameter Setup

This file `[init.edp]` initializes the MsFEM simulation, sets up the mesh, finite element spaces, and reads all external parameters necessary for the computation.

#### Functionality

1. **Domain and mesh setup**
   - Reads parameters from `[parameters.txt]`:
   - Builds **fine mesh** `Th` and coarse mesh `TH`.
   - Defines finite element spaces:
     - Fine: `Vh` (P1) (or `VhVh` for the two groups case)
     - Coarse: `VH` (P1) (or `VHVH` for the two groups case)
   - Prepares truncation functions (`vk`) and stores barycenter coordinates (`xb`, `yb`).

In the multi-group case, the solution functions are vectors, so the finite element spaces are defined as vector-valued spaces:

```c++
fespace VhVh(Th,[P1,P1]); // fine mesh
fespace VHVH(TH,[P1,P1]); // coarse mesh
```

2. **Internal data structures**
   - Initializes sparse matrix contributions for assembling stiffness and mass matrices (`Amat1`, `Amat2`, `Bmat11`, etc.).
   - Defines storage for local basis functions on each coarse element (`phiEps11`, `phiEps12`, `phiEps21`, `phiEps22`).

3. **Eigenvalue solver parameters**
   - `ssparams` and `ssparamsfiltre` define PETSc/SLEPc solver settings for eigenvalue computations:
     - Number of eigenvalues (`-eps_nev`)
     - Solver type (`krylovschur`)

---

### Definition of the MsFEM parameters

The file `[parameters.txt]` is read when `[init.idp]` is included in the MsFEM routine.

#### [parameters.txt]

| Variable name      | Options               | Effect                                                                                           |
|-------------------|---------------------|-------------------------------------------------------------------------------------------------|
| L                 | Positive real number | Size of the square domain on which the PDE is posed                                             |
| N                 | Positive integer     | Number of triangles on each side of the square domain to build the fine mesh                    |
| n                 | Positive integer     | Number of triangles on each side of the square domain to build the coarse mesh                  |
| eps               | Positive real number | Microscopic parameter in the definition of the PDE coefficients                                  |
| NumCoeffDiff      | Positive integer     | Number of chosen coefficients used to define the diffusion and reaction coefficients of the PDE |
| NumberEigenValue  | Positive integer     | Number of eigenvalues to compute in the simulation                                              |
| osCoef            | Positive real number | Homothety ratio for MsFEM with oversampling                                                     |

---

### Post-processing and Error Computation

The file `[post.edp]` is used to compute the **reference solution** if it has not been computed yet, and to evaluate **errors** of the MsFEM simulation.
An example of a results file can be found in the file [results_example](https://github.com/lefortalberic/MsFEM/blob/main/FreeFEM2D/2EnergyGroups/Results/errors_reaction_diffusion_multigroup_MsFEM_OS_carre_filtre_Coeffs_4.txt).

#### Functionality

1. **Reference solution**  
   - The reference solution is either loaded or recomputed if not available.  
   - It solves the reaction–diffusion eigenproblem on the fine mesh using FreeFEM's `varf` and `EPSSolve`.  
   - The computed eigenvectors are renormalized in L2 norm and checked for correct orientation.

2. **Error computation**  
   - Element-wise errors are computed for each coarse element.  
   - Errors include:
     - L1, L2 norms
     - H1 semi-norm
     - Maximum norm
     - Relative errors with respect to the reference solution
   - in the multi-group case, errors are computed separately for each energy group (here `Vecteurpropreref1` and `Vecteurpropreref2`).

3. **Global errors**
   - The script aggregates local errors to compute global relative errors:
     - `eGlobalL2`, `eGlobalH1`, `eGlobalMax`
   - Eigenvalue error: `elambda` and relative `erlambda`.

4. **Export**
   - All error data and selected parameters are written to an external text file:
     ```
     Results/errors_reaction_diffusion_multigroup_<Method>_Coeffs_<NumCoeffDiff>.txt
     ```
   - Stored values include L2, H1, max, relative eigenvalue errors, and global errors.

---
