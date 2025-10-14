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

### multiscale finite element basis functions

The Matlab script [Khi_i.m](https://github.com/lefortalberic/MsFEM/blob/main/MATLAB1D/1EnergyGroup/Khi_i.m) constructs the **multiscale finite element basis functions** (MsFEM) for a given coarse node `noeud_i`, depending on the chosen approach (`num_idee`).  
It combines the solution of local eigenvalue or diffusion problems with standard P1 finite element shape functions to define the final multiscale basis functions on each coarse element.

---

#### **Purpose**
`Khi_i` returns two functions — `UU_g` and `UU_d` — which correspond to the **left** and **right** multiscale shape functions associated with the node `noeud_i`.  
These are computed depending on the selected multiscale formulation (among 24 possible strategies, indexed by `num_idee`).

---

#### **Inputs**
| Variable | Description |
|-----------|--------------|
| `Nbpt_H` | Number of coarse mesh points. |
| `Nbpt_h` | Number of fine mesh points inside one coarse element. |
| `epsilon` | Small-scale parameter in the diffusion coefficient. |
| `noeud_i` | Index of the current coarse node (ranging from `1` to `Nbpt_H - 1`). |
| `num_idee` | Integer indicating which MsFEM formulation to use (see below). |

---

#### **Outputs**
| Variable | Description |
|-----------|--------------|
| `UU_g` | Vector of size `Nbpt_h × 1` representing the **left** multiscale shape function. |
| `UU_d` | Vector of size `Nbpt_h × 1` representing the **right** multiscale shape function. |

---

#### **Main Structure**

1. **Mesh Definition**
   - Constructs fine and coarse meshes over `[0, 1]` with step sizes `h` and `H`.
   - Initializes arrays for node coordinates and mesh-dependent quantities.

2. **Selection of the Multiscale Idea (`num_idee`)**
   - Each value of `num_idee` corresponds to a different MsFEM construction strategy.
   - These include purely diffusive problems, eigenvalue-based formulations, or filtered/oversampled local problems.

3. **Example Case: `num_idee = 23`**
   - Implements the **filtered eigenvalue-based MsFEM** with periodic boundary conditions and oversampling.
   - Steps:
     1. Builds local fine mesh matrices (`MM`, `MM_sigma`, `KK`) using a filter function `Φ`.
     2. Assembles the **generalized eigenvalue problem** `A_f * v = λ * M_f * v` and extracts the first eigenvector.
     3. Normalizes and restricts the eigenfunction to the physical subdomain.
     4. Reconstructs local stiffness and mass matrices using the eigenfunction weights.
     5. Solves two linear systems (`UU_g`, `UU_d`) to compute the left and right shape functions.
     6. Rescales functions to ensure continuity and normalization.
     7. Multiplies each by the local eigenfunction (`Ψ_ε`) to obtain the final **filtered MsFEM basis functions**.

4. **Postprocessing**
   - Each computed shape function is rescaled for continuity and normalized by its endpoint value.
   - The functions are finally multiplied by the local eigenvector to encode fine-scale oscillations.

---

#### **Parameter `num_idee` (Summary of Available Approaches)**

| `num_idee` | Description |
|-------------|-------------|
| 0 | MsFEM shape function for a purely diffusive problem. |
| 1 | MsFEM function with diffusion and reaction term. |
| 2–5 | MsFEM based on eigenvalue problems (with or without filtering, continuous or discontinuous). |
| 6 | Classical P1 shape function (for comparison). |
| 7–9 | Diffusive MsFEM using precomputed `Φ_ε` or `Ψ_ε` as diffusion weights. |
| 10–15 | Eigenvalue-based MsFEM on enlarged domains `[0, 2H]`, `[0, 3H]`, etc., with various boundary conditions. |
| 16–19 | Diffusive MsFEM using Dirichlet or periodic extensions of `Φ_ε`. |
| 20 | P1 classical function multiplied by `Ψ(x/ε)`. |
| 21–23 | Advanced MsFEM with filters and periodic conditions (including oversampling and modified reaction coefficients). |

---

#### **Mathematical Background**

For each coarse node \( i \), `Khi_i` computes the **local MsFEM basis functions** \( \chi_i^\varepsilon \) satisfying:
\[
-\nabla \cdot \left( A(x/\varepsilon) \nabla \chi_i^\varepsilon \right) + \sigma(x/\varepsilon)\chi_i^\varepsilon = 0,
\]
with appropriate boundary conditions and normalization, depending on the selected approach `num_idee`.  
The functions are then corrected and filtered by the local eigenfunction \( \Phi_\varepsilon \) or \( \Psi_\varepsilon \).

---

#### **Notes**
- The file internally calls several helper functions:
  - `A(x, ε)`: diffusion coefficient.
  - `Sigma(x, ε)`: reaction coefficient.
  - `Phi(x)`: filtering function.
  - `matM_ref`, `matK_unitaire`: reference mass/stiffness matrices.
- The routine `eigs()` is used to compute the smallest eigenpair of the local eigenproblem.
- Periodic and oversampling conditions are handled explicitly by augmenting the matrix system with constraint rows.

---

#### **Output Interpretation**
- `UU_g` and `UU_d` can be directly combined to form the global MsFEM basis function associated with node `i`.
- These are used later by routines like `matM.m` and `matK.m` to assemble global mass and stiffness matrices.

---
