### MsFEM 1-Energy Group MATLAB1D Code Explanation

This wiki page provides an explanation of the code available at:  
[MATLAB1D/1EnergyGroup](https://github.com/lefortalberic/MsFEM/tree/main/MATLAB1D/1EnergyGroup)

which computes the **solution of a reaction-diffusion problem using the MsFEM approach** in the case of a **single energy group**,
and of the code is available at:  
[MATLAB1D/2EnergyGroups](https://github.com/lefortalberic/MsFEM/tree/main/MATLAB1D/2EnergyGroups)

which computes the **solution of a reaction-diffusion problem using the MsFEM approach** in the case of a **two energy group**.

This code can solve both the stationnary and the time-dependent problems.

---

### Main Eigenproblem MsFEM File

The Matlab script [main_diffusive_eigenproblem](https://github.com/lefortalberic/MsFEM/blob/main/MATLAB1D/1EnergyGroup/main_diffusive_eigenproblem.m) computes the **error between an approximate solution obtained with a chosen numerical method (e.g., MsFEM)** and the **reference solution** computed using classical P1 finite elements on a very fine mesh.

#### Functionality

1. **Parameters**
   - `epsilon`: Small-scale parameter in the diffusion coefficient.
   - `Nbpt_H`: Number of points in the coarse mesh.
   - `Nbpt_ref`: Number of points in the fine reference mesh.
   - `num_idee`: Index for selecting the type of multiscale basis function (see `Khi_i()` for details).
   - `affichage_erreurs`: Flag to display errors (0 = no display, 1 = display).
   - `trace_solution_Tf`: Flag to plot exact and approximate solutions (0 = no plot, 1 = plot).

2. **Mesh Generation**
   - Fine mesh (`XX_ref`) of step `h_ref = 1/(Nbpt_ref -1)`.
   - Coarse mesh (`XX_H`) of step `H = 1/(Nbpt_H -1)`.

3. **Reference Solution**
   - Compute eigenvalue problem on the fine mesh using:
     ```matlab
     [val_propre_ref,Vecteur_propre_ref] = fonction_propre_eps_Dirichlet(2,Nbpt_ref,epsilon,1);
     ```
   - Measure computation time for the reference solution.

4. **MsFEM Basis Functions**
   - Compute **local multiscale basis functions** `Khi_i` for each coarse element `l = 1..Nbpt_H-2`.
   - Store contributions in `Khi_global`.

5. **Finite Element Matrices**
   - Mass matrix: `MM = matM(Khi_global,Nbpt_H,Nbpt_h)`.
   - Mass matrix for reaction term: `MM_sigma = matM_sigma(Khi_global,Nbpt_H,Nbpt_h,epsilon)`.
   - Stiffness matrix: `KK = matK(Khi_global,Nbpt_H,Nbpt_h,epsilon)`.
   - Global matrix: `AA = MM_sigma + KK*(epsilon^2)` with Dirichlet boundary conditions:
     ```matlab
     AA(1,1) = 1; AA(Nbpt_H,Nbpt_H) = 1;
     ```

6. **Eigenvalue Problem for Approximate Solution**
   - Solve the generalized eigenvalue problem:
     ```matlab
     [EV,DV] = eigs(AA,MM,1,'smallestabs');
     ```
   - Extract the **smallest eigenvalue** and the corresponding eigenvector `Vecteur_propre_H`.

7. **Error Computation**
   - Compute the **H1 error** between the approximate MsFEM solution and the fine reference solution. The calculation must be performed on each element of the coarse mesh, as the functions are not necessarily continuous between each element.
     ```matlab
     Erreur_H1 = 0;
     for i = 2:(Nbpt_H-2)
         Vecteur_propre_ref_local = Vecteur_propre_ref((i-1)*(Nbpt_h-1)+1:(i-1)*(Nbpt_h-1)+Nbpt_h);
         solution_intervalle_i = zeros(Nbpt_h,1);
         for j = 1:Nbpt_h
             solution_intervalle_i(j) = Vecteur_propre_H(i)*Khi_global(j,i-1,2) + Vecteur_propre_H(i+1)*Khi_global(j,i,1);
         end
         Norme_H1_vect_propre_ref = Norme_H1_vect_propre_ref + (Vecteur_propre_ref_local'*KK_ref_A_constant*Vecteur_propre_ref_local);
         Erreur_H1_locale = ((solution_intervalle_i - Vecteur_propre_ref_local)' * KK_ref_A_constant * (solution_intervalle_i - Vecteur_propre_ref_local));
         Erreur_H1 = Erreur_H1 + Erreur_H1_locale;
     end
     ```
   - `Erreur_H1` provides the **global H1 error** over the coarse mesh.

---

### Finite Element Matrices

| File Name            | Description |
|----------------------|-------------|
| `matK.m`             | Computes the **stiffness matrix** using a given set of MsFEM basis functions. |
| `matM.m`             | Computes the **mass matrix** using a given set of MsFEM basis functions. |
| `matM_sigma.m`       | Computes the **mass matrix associated with the reaction term** using a given set of MsFEM basis functions. |
| `matK_homo.m`        | Computes the **stiffness matrix for a constant diffusion coefficient** (useful for H1 error calculations with A = 1). |
| `matK_per.m`         | Computes the **stiffness matrix for periodic boundary conditions**. |
| `matK_per_Psi.m`     | Computes the **stiffness matrix for periodic boundary conditions with diffusion coefficient A^ε (Ψ^ε)²**. |
| `matM_per.m`         | Computes the **mass matrix for periodic boundary conditions**. |
| `matM_sigma_per.m`   | Computes the **mass matrix for the reaction term under periodic boundary conditions**. |
| `matK_ref.m`         | Computes the **reference stiffness matrix** with P1 elements on the fine mesh. |
| `matM_ref.m`         | Computes the **reference mass matrix** with P1 elements on the fine mesh. |
| `matM_sigma_ref.m`   | Computes the **weighted mass matrix on the fine mesh** for the reaction term. |

---

### MsFEM basis functions

The Matlab script [Khi_i.m](https://github.com/lefortalberic/MsFEM/blob/main/MATLAB1D/1EnergyGroup/Khi_i.m) constructs the **multiscale finite element basis functions** (MsFEM) for a given coarse node `noeud_i`, depending on the chosen approach (`num_idee`).  

#### **Purpose**
`Khi_i` returns two functions — `UU_g` and `UU_d` — which correspond to the multiscale shape functions associated with the node `noeud_i`, respectively in the element at the left and at the right of the node `i`.

These are computed depending on the selected multiscale formulation (among 24 possible strategies, indexed by `num_idee`).

#### The finally chosen idea

The finally chosen approach — the one that produced the best results — is **`num_idee = 23`**,  
which uses a **filter** to compute a *proxy for the cell eigenfunction*.

#### **Steps of the case `num_idee = 23`**

1. **Compute the filtered local eigenfunction**  
   On the oversampling patch (with a fine mesh), solve the first eigenvector of the generalized eigenvalue problem:  
   \[
   A_f \, v = \lambda \, M_f \, v
   \]  
   where \(A_f\) and \(M_f\) are the filtered stiffness and mass matrices.

2. **Restrict the eigenfunction**  
   Keep only the part of the eigenfunction defined on the physical subdomain (inside the coarse element).

3. **Solve for local shape functions**  
   Solve two linear systems to obtain the left and right auxiliary functions, denoted \(U_g\) and \(U_d\).

4. **Construct the final MsFEM basis**  
   Multiply each auxiliary function by the local proxy eigenfunction \(Ψ_\varepsilon\) to obtain the final **filtered MsFEM basis functions**.

#### **Parameter `num_idee` (Summary of Available Approaches)**

Here are a few **notable examples** illustrating the main MsFEM formulations implemented.  
A complete and detailed description of all available approaches can be found at the beginning of the file  
[`Khi_i.m`](https://github.com/lefortalberic/MsFEM/blob/main/MATLAB1D/1EnergyGroup/Khi_i.m).

| `num_idee` | Description |
|-------------|-------------|
| 0 | MsFEM-lin shape function for a purely diffusive problem. |
| 6 | Classical P1 shape function (for comparison). |
| 8 | Preliminary MsFEM approach (for comparison). |
| 10–22 | Eigenvalue-based MsFEM on enlarged domains `[0, 2H]`, `[0, 3H]`, etc., with various boundary conditions (Neumann, Dirichlet, periodic, etc... ). |
| 23 | MsFEM shape function with filter (including oversampling). |

---

### Solving the time-dependent problem

The file [`main_reaction_diffusion.m`](https://github.com/lefortalberic/MsFEM/blob/main/MATLAB1D/1EnergyGroup/main_reaction_diffusion.m) implements the MsFEM approach for the **reaction–diffusion equation**.

The implicit Euler scheme, with a 'LU' decomposition is used.

```matlab
[L, U, P] = lu(AA);

for k = 1:N_t
    y = L\(P*LL_k);
    UU = U\y;
end
```

The file [main_reaction_diffusion_methode_spectrale.m](https://github.com/lefortalberic/MsFEM/blob/main/MATLAB1D/1EnergyGroup/main_reaction_diffusion_methode_spectrale.m) implements the spectral method to compute the solution of the time-dependent problem.

#### Workflow

1. **Compute MsFEM basis functions**

```matlab
    Khi_global = zeros(Nbpt_h,Nbpt_H-2,2);
    for l=1:(Nbpt_H-2)
        [fct_forme_gauche , fct_forme_droite] = Khi_i(Nbpt_H,Nbpt_h,epsilon,l,num_idee);
    
        Khi_global(:,l,1)= fct_forme_gauche ;
        Khi_global(:,l,2)= fct_forme_droite ;
    end
```

2. **Computation of Local MsFEM Basis Functions**
   - Loop over coarse nodes `l = 1..Nbpt_H-2`:
     - Call `Khi_i(Nbpt_H,Nbpt_h,epsilon,l,num_idee)` to get left (`fct_forme_gauche`) and right (`fct_forme_droite`) basis functions.
     - Store them in `Khi_global`.
   - Assemble the global **mass and stiffness matrices** for the coarse MsFEM problem:
     ```matlab
     MM = matM(Khi_global,Nbpt_H,Nbpt_h);
     MM_sigma = matM_sigma(Khi_global,Nbpt_H,Nbpt_h,epsilon);
     KK = matK(Khi_global,Nbpt_H,Nbpt_h,epsilon);
     ```
   - Construct the generalized eigenvalue problem matrix:  
     `AA = MM_sigma + KK*(epsilon^2)` with Dirichlet boundary conditions.

3. **Solve Coarse Generalized Eigenvalue Problem**
   - Solve for the `Nombre_vect_propre` smallest eigenvalues:  
     `[EV,DV] = eigs(AA,MM,Nombre_vect_propre,'smallestabs')`.

4. **Reconstruction of Fine-Scale Solutions**
   - Loop over each coarse eigenvector `k`:
     - Initialize `UU_H_reconstruit_k` on the fine mesh.
     - Loop over all coarse intervals to add contributions from left/right basis functions weighted by eigenvector coefficients.
     - Handle the first and last intervals separately.
     - Normalize the reconstructed vector in L² norm.
     - Store the normalized fine-scale eigenfunction in `Liste_UU_H_reconstruit_k`.

5. **Projection of Initial Condition and Time Evolution**
   - Compute L² scalar products of initial condition `UU_0` with reconstructed eigenfunctions:  
     `Produit_scalaireL2(k) = sum(UU_0.*Liste_UU_H_reconstruit_k(:,k))*h_ref`.
   - Compute reference scalar products for comparison with fine reference eigenvectors.
   - Reconstruct the solution at the final time using **eigenfunction decomposition**:  
     `UU_H_reconstruit = sum_k Produit_scalaireL2(k) * exp(-DV(k,k)*N_t*delta_t/epsilon^2) * Liste_UU_H_reconstruit_k(:,k)`.

#### Notes

- `Khi_global` stores the **left and right MsFEM basis functions** per coarse node.
- `Liste_UU_H_reconstruit_k` contains the **fine-scale reconstruction** of each coarse eigenvector.
- Time evolution is computed using **diagonalization of the coarse operator** for efficiency.
- L² normalization ensures consistent comparison with the reference fine-scale solution.

---

### Other Related Files

Below is a list of additional MATLAB scripts that are part of the MsFEM framework.  

| File Name | Description |
|------------|--------------|
| [A.m](https://github.com/lefortalberic/MsFEM/blob/main/MATLAB1D/1EnergyGroup/A.m) | Defines the **diffusion coefficient** \( A(x, \varepsilon) \). |
| [Sigma.m](https://github.com/lefortalberic/MsFEM/blob/main/MATLAB1D/1EnergyGroup/Sigma.m) | Defines the **reaction coefficient** \( \Sigma(x, \varepsilon) \). |
| [Solution_pb_spectral.m](https://github.com/lefortalberic/MsFEM/blob/main/MATLAB1D/1EnergyGroup/Solution_pb_spectral.m) | Solves the **spectral cell problem**. |
| [Solution_pb_correcteur.m](https://github.com/lefortalberic/MsFEM/blob/main/MATLAB1D/1EnergyGroup/Solution_pb_correcteur.m) | Computes the **corrector problem** solution, used to validate homogenized behavior. |
| [condition_initiale.m](https://github.com/lefortalberic/MsFEM/blob/main/MATLAB1D/1EnergyGroup/condition_initiale.m) | Defines the **initial condition** for the time-dependent simulations. |

---