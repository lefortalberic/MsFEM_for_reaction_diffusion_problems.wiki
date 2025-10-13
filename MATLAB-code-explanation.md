### MsFEM 1-Energy Group MATLAB1D Code Explanation

This wiki page provides an explanation of the code available at:  
[MATLAB1D/1EnergyGroup](https://github.com/lefortalberic/MsFEM/tree/main/MATLAB1D/1EnergyGroup)

which computes the **solution of a reaction-diffusion problem using the MsFEM approach** in the case of a **single energy group**,
and of the code is available at:  
[MATLAB1D/2EnergyGroups](https://github.com/lefortalberic/MsFEM/tree/main/MATLAB1D/2EnergyGroups)

which computes the **solution of a reaction-diffusion problem using the MsFEM approach** in the case of a **two energy group**.

---

### Main Eigenproblem MsFEM File

The Matlab script [main_diffusive_eigenproblem](https://github.com/lefortalberic/MsFEM/blob/main/MATLAB1D/1EnergyGroup/main_diffusive_eigenproblem.m) computes the **error between an approximate solution obtained with a chosen numerical method (e.g., MsFEM)** and the **reference solution** computed using classical P1 finite elements on a very fine mesh.

#### Functionality

1. **Parameters**
   - `epsilon = 0.001*sqrt(2)`: Small-scale parameter in the diffusion coefficient.
   - `Nbpt_H = 101`: Number of points in the coarse mesh.
   - `Nbpt_ref = 100001`: Number of points in the fine reference mesh.
   - `num_idee = 8`: Index for selecting the type of multiscale basis function (see `Khi_i()` for details).
   - `affichage_erreurs = 1`: Flag to display errors (0 = no display, 1 = display).
   - `trace_solution_Tf = 1`: Flag to plot exact and approximate solutions (0 = no plot, 1 = plot).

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
   - Store left and right contributions in `Khi_global(:,:,1)` and `Khi_global(:,:,2)`.

5. **Finite Element Matrices**
   - Mass matrix: `MM = matM(Khi_global,Nbpt_H,Nbpt_h)`.
   - Weighted mass matrix for reaction term: `MM_sigma = matM_sigma(Khi_global,Nbpt_H,Nbpt_h,epsilon)`.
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
   - Extract **smallest eigenvalue** and corresponding eigenvector `Vecteur_propre_H`.
   - Ensure the eigenvector is **positive at the center** and **rescaled to L² norm = 1**:
     ```matlab
     if (Vecteur_propre_H(fix(Nbpt_H/2))<0)
         Vecteur_propre_H = -Vecteur_propre_H;
     end
     Norme_L2 = sqrt(Vecteur_propre_H'*MM*Vecteur_propre_H);
     Vecteur_propre_H = Vecteur_propre_H/Norme_L2;
     ```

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
