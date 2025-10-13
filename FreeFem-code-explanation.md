### MsFEM 1-Energy Group FreeFEM2D Code Explanation

This wiki page provides an explanation of the code available at:  
[https://github.com/lefortalberic/MsFEM/tree/main/FreeFEM2D/1EnergyGroup](https://github.com/lefortalberic/MsFEM/tree/main/FreeFEM2D/1EnergyGroup)

which computes the **solution of a reaction-diffusion problem using the MsFEM approach** in the case of a **single energy group**,
and of the code is available at:  
[https://github.com/lefortalberic/MsFEM/tree/main/FreeFEM2D/2EnergyGroups](https://github.com/lefortalberic/MsFEM/tree/main/FreeFEM2D/2EnergyGroups)

which computes the **solution of a reaction-diffusion problem using the MsFEM approach** in the case of a **two energy group**.

---

### Initialization and Parameter Setup

The file [init.edp](https://github.com/lefortalberic/MsFEM/blob/main/FreeFEM2D/1EnergyGroup/init.edp) initializes the MsFEM simulation, sets up the mesh, finite element spaces, and reads all external parameters necessary for the computation.

#### Functionality

1. **Domain and mesh setup**
   - Reads parameters from [parameters.txt](https://github.com/lefortalberic/MsFEM/blob/main/FreeFEM2D/1EnergyGroup/parameters.txt)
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

The file [parameters.txt](https://github.com/lefortalberic/MsFEM/blob/main/FreeFEM2D/1EnergyGroup/parameters.txt) is read when [init.edp](https://github.com/lefortalberic/MsFEM/blob/main/FreeFEM2D/1EnergyGroup/init.edp) is included in the MsFEM routine.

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

The file [Coefficients.edp](https://github.com/lefortalberic/MsFEM/blob/main/FreeFEM2D/1EnergyGroup/Coefficients.edp) is read when [init.edp](https://github.com/lefortalberic/MsFEM/blob/main/FreeFEM2D/1EnergyGroup/init.edp) is included in the MsFEM routine, and contains the definitions of all the different coefficients.

---
### MsFEM: The offline stage 

The file [[MsFEM_OS_carre_filtre.edp](https://github.com/lefortalberic/MsFEM/blob/main/FreeFEM2D/1EnergyGroup/MsFEM_OS_carre_filtre.edp)](https://github.com/lefortalberic/MsFEM/blob/main/FreeFEM2D/1EnergyGroup/main_react_diff_MsFEM_OS_square_filtre.edp) implements the **MsFEM (Multiscale Finite Element Method) with oversampling** and a filtering procedure for multiscale basis functions. It performs the **offline** stage by computing the multiscale basis functions and the stiffness/mass matrices.

#### Steps in the offline stage:

   1. **Construct the oversampling patch**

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
    }
     

   2. **Construct local meshes and finite element spaces**

    real dxC = xCR - xCL;
    int dxCn = lrint(dxC/hx); //integer closest to dxC/hx -- ensures that the mesh C defined below is compatible with Th
    real dyC = yCR - yCL;
    int dyCn = lrint(dyC/hy);

    mesh C=square(dxCn, dyCn, [xCL + dxC*x, yCL + dyC*y]);
    fespace VC(C, P1);

   3. **Solve the local generalized eigenvalue problem using `EPSSolve`**
      - Defines local filtered operator `oploc` and mass operator `bloc`.
      - Solves a **generalized eigenvalue problem** using `EPSSolve`.
      - Extracts Lagrange multipliers and normalizes the eigenvector on `K`.

    AlocStmp = [ [AlocS , CLXfiltreloclocS1 , CLYfiltreloclocS1] , [CLXfiltreloclocS1' , 0, 0] , [CLYfiltreloclocS1' , 0 ,0] ];
    BlocStmp = [ [BlocS , Zeros, Zeros ] , [Zeros' , 0, 0 ] , [Zeros' , 0 , 0] ];

    real[int] Listelambdaloc(1); //to store the nev eigenvalue (nev = 1 ici)
    real[int,int] ListeVecteurproprelocS(AlocStmp.n,1) ; //to store the nev eigenvector

    int kloc = EPSSolve(Aloctemp, Bloctemp, values=Listelambdaloc , array=ListeVecteurproprelocS, sparams= ssparamsfiltre); 

    VecteurproprelocS[](0:VecteurproprelocS.n-1) = ListeVecteurproprelocS(0:VecteurproprelocS.n-1,0);

The boundary conditions are taken into account by the CLXfiltreloclocS1 and CLYfiltreloclocS1 matrices.

   4. **Construction of multiscale basis functions**
      - For each vertex of the coarse element:
        - Solve a local linear system to compute contributions of the **multiscale basis function**.
        - Multiply by the eigenvector (computed on the patch with the filter) and store in `phiEps` for later reconstruction.
      - Compute matrix contributions to global stiffness `Amat` and mass `Bmat`.

     Amat[nnz] = int2d(K)(sigmaeps*phi[i]*phi[j]) + int2d(K)(eps^2*a(Aeps, phi[i], phi[j])); 
     Bmat[nnz] = int2d(K)(phi[i]*phi[j]);

---
### MsFEM: The online stage 

This section of [online_MsFEM.edp](https://github.com/lefortalberic/MsFEM/blob/main/FreeFEM2D/1EnergyGroup/online_MsFEM.edp) performs the **online stage** of the MsFEM procedure.  
It assembles the **global multiscale system**, solves the coarse **generalized eigenvalue problem**, and reconstructs the **fine-scale multiscale solution** using the precomputed basis functions from the offline stage.

#### Functionality

1. **Global Matrix Assembly and Boundary Conditions**
   - Builds the global stiffness and mass matrices:
     - `Amsfem` from local contributions `Amat`.
     - `Bmsfem` from local contributions `Bmat`.
   - Adds boundary conditions to the system through **penalization**:
     ```c++
     matrix Amsfem = [Imat(0:nnz-1), Jmat(0:nnz-1), Amat(0:nnz-1)];
     matrix Bmsfem = [Imat(0:nnz-1), Jmat(0:nnz-1), Bmat(0:nnz-1)];

     varf boundarycondition(u,v) = int1d(TH)(tgv*u*v);
     matrix Abc = boundarycondition(VH,VH);
     matrix Aglob = Amsfem + Abc;
     ```

2. **Eigenvalue Problem Solution**
   - Defines temporary PETSc matrices for the eigenvalue problem:
     ```c++
     Mat Amsfemtemp = Aglob;
     Mat Bmsfemtemp = Bmsfem;
     ```
   - Initializes storage for eigenvalues and eigenvectors:
     ```c++
     real[int] Listelambdamsfem(NumberEigenValue); // eigenvalues
     VH[int] ListeVecteurpropremsfem(NumberEigenValue); // eigenvectors
     ```
   - Solves the global generalized eigenvalue problem using `EPSSolve`:
     ```c++
     int kmsfem = EPSSolve(Amsfemtemp, Bmsfemtemp, vectors=ListeVecteurpropremsfem, values=Listelambdamsfem, sparams=ssparams);
     ```

3. **Reconstruction of the MsFEM Solution on the Fine Scale**
   - Reconstructs the fine-scale MsFEM solution using the precomputed local basis functions `phiEps`:
     ```c++
     Vh VecteurpropreHProjetee = 0; // multiscale solution
     for (int k = 0; k < Ntri; k++) {
         vk[][k] = 1;
         int[int] n2oFine;
         mesh Kh = trunc(Th, vk > 0.5, split = 1, new2old = n2oFine);
         fespace VK(Kh, P1);
         int[int] loc2globFine = restrict(VK, Vh, n2oFine);
         
         real[int] uhloc(VK.ndof);
         for (int i = 0; i < 3; i++) {
             int dofi = VH(k, i);
             int storei = storeIndex(k, i);
             uhloc += Vecteurpropremsfem[][dofi] * phiEps[storei][];
         }
         
         VecteurpropreHProjetee[](loc2globFine) = uhloc;
         vk[][k] = 0;
     }
     ```

---

### Post-processing and Error Computation

The file [post.edp](https://github.com/lefortalberic/MsFEM/blob/main/FreeFEM2D/1EnergyGroup/post.edp) is used to compute the **reference solution** if it has not been computed yet, and to evaluate **errors** of the MsFEM simulation.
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

### Other Related Files

Below is a list of additional scripts used in conjunction with the MsFEM framework.  
These files serve as **auxiliary computations** or **comparison references** for the multiscale simulations.

| File Name | Description |
|------------|--------------|
| [Psi_triche.edp](https://github.com/lefortalberic/MsFEM/blob/main/FreeFEM2D/1EnergyGroup/Psi_triche.edp) | Computation of the **spectral eigenfunction** Ψ, required for the preliminary approach. |
| [main_react_diff_triche.edp](https://github.com/lefortalberic/MsFEM/blob/main/FreeFEM2D/1EnergyGroup/main_react_diff_triche.edp) | Performs the same operations as `main_react_diff_MsFEM_OS_square_filtre.edp`, but for the **preliminary approach**. Used for comparison purposes. |
| [main_react_diff_P1.edp](https://github.com/lefortalberic/MsFEM/blob/main/FreeFEM2D/1EnergyGroup/main_react_diff_P1.edp) | Computes the solution using a **standard P1 finite element method** on the coarse mesh. Used for comparison purposes. |
| [tools.edp](https://github.com/lefortalberic/MsFEM/blob/main/FreeFEM2D/1EnergyGroup/tools.edp) | Contains **helper functions**, including the **spatial recombination function** and other utilities required by the MsFEM routines. |

---
