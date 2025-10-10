### Initialization and Parameter Setup

This file `[init.edp]` initializes the MsFEM simulation, sets up the mesh, finite element spaces, and reads all external parameters necessary for the computation.

---

#### Functionality

1. **Loading libraries**
   - Loads [PETSc](https://petsc.org/) for linear algebra and optionally [SLEPc](https://slepc.upv.es/) for eigenvalue problems.

2. **Simulation flags**
   - `plots` : enable or disable plotting (1/0)
   - `debug`, `debugprecis` : debugging options
   - `ErreurSurK` : compute errors element-wise
   - `PriseEnCompteBord`, `CentrePatchCarre`, `recombinebool` : control boundary treatment, patch centering, and recombination of coefficients
   - `CoeffHomogenizedbool` : compute homogenized coefficients
   - `CompareMsFEMMsFEMrecombined` : compare standard MsFEM with recombined coefficients
   - `SymetrieBool` : compute symmetry coefficient

3. **Domain and mesh setup**
   - Reads parameters from `[parameters.txt]`:
     - Domain size: `L`, `Lx`, `Ly`
     - Fine mesh: `Ndiscr`, `Nx`, `Ny`
     - Coarse mesh: `n`, `nx`, `ny`
     - PDE parameter: `eps`
     - Number of eigenvalues: `NumberEigenValue`
     - Diffusion coefficient choice: `NumCoeffDiff`
     - Oversampling ratio: `osCoef`
   - Builds **fine mesh** `Th` and coarse mesh `TH`.
   - Defines finite element spaces:
     - Fine: `Vh` (P1), `VhVh` (vector P1)
     - Coarse: `VH` (P1), `VHVH` (vector P1)
   - Prepares truncation functions (`vk`) and stores barycenter coordinates (`xb`, `yb`).

4. **Internal data structures**
   - Initializes sparse matrix contributions for assembling stiffness and mass matrices (`Amat1`, `Amat2`, `Bmat11`, etc.).
   - Defines storage for local basis functions on each coarse element (`phiEps11`, `phiEps12`, `phiEps21`, `phiEps22`).

5. **Diffusion and PDE coefficients**
   - Includes `[Coefficients.edp]` to define the diffusion (`Aeps1`, `Aeps2`) and reaction coefficients (`sigmaeps1` to `sigmaeps4`).
   - Optional plotting of coefficients and filters for debugging.

6. **Eigenvalue solver parameters**
   - `ssparams` and `ssparamsfiltre` define PETSc/SLEPc solver settings for distributed eigenvalue computations:
     - Number of eigenvalues (`-eps_nev`)
     - Solver type (`krylovschur`)
     - Shift-invert (`-st_type sinvert`)
     - Factorization options (`mumps`)

7. **Error variables initialization**
   - Prepares all variables for computing L2, H1, max, and relative errors for different combinations of MsFEM trial/test functions.

8. **Timing**
   - `tic` and `toc` are used to measure initialization and setup time.

---

#### Key Variables

| Variable | Description |
|----------|-------------|
| `L, Lx, Ly` | Domain size |
| `Ndiscr, Nx, Ny` | Fine mesh discretization parameters |
| `n, nx, ny` | Coarse mesh discretization parameters |
| `eps` | Small parameter for PDE coefficients |
| `NumberEigenValue` | Number of eigenvalues to compute |
| `NumCoeffDiff` | Choice of diffusion coefficient configuration |
| `osCoef` | Oversampling coefficient for MsFEM patches |
| `Vh, VhVh, VH, VHVH` | Finite element spaces for fine and coarse meshes |
| `Th, TH` | Fine and coarse meshes |
| `phiEps11`, `phiEps12`, `phiEps21`, `phiEps22` | Local basis functions storage for coarse elements |
| `ssparams, ssparamsfiltre` | SLEPc solver parameters |
| `vk, xb, yb` | Truncation function and triangle barycenter coordinates |
| `plots, debug, debugprecis` | Flags for visualization and debugging |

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

### Post-processing and Error Computation

The file `[post.edp]` is used to compute the **reference solution** if it has not been computed yet, and to evaluate **errors** of the MsFEM simulation.

---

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


