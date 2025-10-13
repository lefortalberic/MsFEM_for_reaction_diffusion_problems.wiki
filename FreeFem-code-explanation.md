### Initialization and Parameter Setup

This file `[init.edp]` initializes the MsFEM simulation, sets up the mesh, finite element spaces, and reads all external parameters necessary for the computation.

#### Functionality

1. **Domain and mesh setup**
   - Reads parameters from `[parameters.txt]`:
   - Builds fine mesh `Th` and coarse mesh `TH`.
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

The file `[parameters.txt]` is read when `[init.edp]` is included in the MsFEM routine.

#### [parameters.txt]

| Variable name      | Options               | Effect                                                                                           |
|-------------------|---------------------|-------------------------------------------------------------------------------------------------|
| L                 | Positive real number | Size of the square domain on which the PDE is posed                                             |
| N                 | Positive integer     | Number of triangles on each side of the square domain to build the fine mesh                    |
| n                 | Positive integer     | Number of triangles on each side of the square domain to build the coarse mesh                  |
| eps               | Positive real number | Small parameter in the definition of the PDE coefficients                                  |
| NumCoeffDiff      | Positive integer     | Number of chosen coefficients used to define the diffusion and reaction coefficients of the PDE |
| NumberEigenValue  | Positive integer     | Number of eigenvalues to compute in the simulation                                              |
| osCoef            | Positive real number | Homothety ratio for MsFEM with oversampling                                                     |

The file `[Coefficients.edp]` is read when `[init.edp]` is included in the MsFEM routine, and contains the definitions of all the different coefficients.

---
### main MsFEM with Oversampling and Filtering file

The file `[MsFEM_OS_carre_filtre.edp]` implements the **MsFEM (Multiscale Finite Element Method) with oversampling** and a filtering procedure for multiscale basis functions. It performs the **offline** stage by computing the multiscale basis functions and the stiffness/mass matrices.

#### Steps in the offline stage:

   1. **Construct the oversampling patch**

     
     for (int k=0; k<Ntri; k++) { //Ntri = nombre de triangles du maillage grossier

    vk[][k]=1;
    // Defining the vertices of the ideal oversampling patch (possibly lying partially outside the global domain)
    real[int,int] Kx(3,2); //save coordinates of the vertices belonging to K
    for(int kk=0; kk<3; kk++) {
        Kx(kk,0) = TH[k][kk].x;
        Kx(kk,1) = TH[k][kk].y;
    }
    real[int,int] Sx(3,2); //compute coordinates for the ideal oversampling patch by homothety
    for(int kk=0; kk<3; kk++) {
        Sx(kk,0) = (osCoef)*(Kx(kk,0) - xb[][k]) + xb[][k];
        Sx(kk,1) = (osCoef)*(Kx(kk,1) - yb[][k]) + yb[][k];
    }

    // Construction of a patch-container C around S that is (much) smaller than Omega
    int NxC = Nx/nx;
    int NyC = Ny/ny;

    real xCL = (floor(Sx(:,0).min/hx)-1)*hx; //we take a small margin around the vertices of S as computed above

    real xCR = (ceil(Sx(:,0).max/hx)+1)*hx;

    real yCL = (floor(Sx(:,1).min/hy)-1)*hy;

    real yCR = (ceil(Sx(:,1).max/hy)+1)*hy;

    if (PriseEnCompteBord){

        xCL = max(0.,xCL); //ensure that the patch-container is a subset of the global domain
        xCR = min(Lx, xCR);
        yCL = max(0., yCL);
        yCR = min(Ly, yCR);

            if (CentrePatchCarre){

                real osCoefCentre ;
                real DX = max(abs(Kx(0,0) - xb[][k]),abs(Kx(1,0) - xb[][k]), abs(Kx(2,0) - xb[][k])) ;
                real DY = max(abs(Kx(0,1) - yb[][k]),abs(Kx(1,1) - yb[][k]), abs(Kx(2,1) - yb[][k])) ;
                real OS1 = (xb[][k] - xCL)/abs(Kx(0,0) - xb[][k]);
                osCoefCentre = min(OS1, osCoef);
                real OS2 = (xCR - xb[][k])/abs(Kx(1,0) - xb[][k]) ;
                osCoefCentre = min(OS2, osCoefCentre);
                real OS3 = (yb[][k] - yCL)/abs(Kx(0,1) - yb[][k]) ;
                osCoefCentre = min(OS3, osCoefCentre);
                real OS4 = (yCR - yb[][k])/abs(Kx(2,1) - yb[][k]) ;
                osCoefCentre = min(OS4, osCoefCentre);

                for(int kk=0; kk<3; kk++) {
                    Sx(kk,0) = (osCoefCentre)*(Kx(kk,0) - xb[][k]) + xb[][k];
                    Sx(kk,1) = (osCoefCentre)*(Kx(kk,1) - yb[][k]) + yb[][k];
            }
                // Construction of a patch-container C around S that is (much) smaller than Omega
                xCL = (floor(Sx(:,0).min/hx)-1)*hx; //we take a small margin around the vertices of S as computed above

                xCR = (ceil(Sx(:,0).max/hx)+1)*hx;

                yCL = (floor(Sx(:,1).min/hy)-1)*hy;

                yCR = (ceil(Sx(:,1).max/hy)+1)*hy;

                xCL = max(0.,xCL); //ensure that the patch-container is a subset of the global domain
                xCR = min(Lx, xCR);
                yCL = max(0., yCL);
                yCR = min(Ly, yCR);

            }
    }
     

   2. **Construct local meshes and finite element spaces**

   3. **Solve the local generalized eigenvalue problem using `EPSSolve`**
      - Defines local filtered operator `oploc` and mass operator `bloc`.
      - Solves a **generalized eigenvalue problem** using `EPSSolve` for the first eigenvector (`nev = 1`).
      - Extracts Lagrange multipliers and normalizes the eigenvector on `K`.

   4. **Construction of multiscale basis functions**
      - For each vertex of the coarse element:
        - Solve a local linear system to compute contributions of the **filtered multiscale basis function**.
        - Multiply by the eigenvector (`Chi * Phi`) and store in `phiEps` for later reconstruction.
      - Compute matrix contributions to global stiffness `Amat` and mass `Bmat`.

#### Parameters and Options

| Variable / Flag             | Type / Options                   | Effect |
|-----------------------------|---------------------------------|--------|
| `Ntri`                      | integer                         | Number of coarse triangles |
| `osCoef`                    | real                            | Oversampling scaling factor |
| `PriseEnCompteBord`         | boolean                         | Ensure patches lie inside domain boundaries |
| `CentrePatchCarre`          | boolean                         | Center oversampling patch on coarse element |
| `recombinebool`             | boolean                         | Whether to recombine coarse elements for storage |
| `plots`                     | boolean                         | Enable intermediate plots for debugging |
| `debug`                     | boolean                         | Additional debugging plots and messages |
| `ssparamsfiltre`            | PETSc/SLEPc solver parameters   | Used for the local eigenvalue problem |
| `eps`                       | real                            | Microscopic parameter in PDE coefficients |
| `VH`, `VK`, `VC`            | finite element spaces           | Coarse and patch spaces (P1) |
| `phiEps`                    | array of VK                     | Stores offline multiscale basis functions |
| `Amat`, `Bmat`              | arrays                           | Global stiffness and mass matrices assembled from local contributions |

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
