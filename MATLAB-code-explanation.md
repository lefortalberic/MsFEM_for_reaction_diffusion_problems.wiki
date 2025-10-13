### MsFEM 1-Energy Group MATLAB1D Code Explanation

This wiki page provides an explanation of the code available at:  
[https://github.com/lefortalberic/MsFEM/tree/main/MATLAB1D/1EnergyGroup](https://github.com/lefortalberic/MsFEM/tree/main/MATLAB1D/1EnergyGroup)

which computes the **solution of a reaction-diffusion problem using the MsFEM approach** in the case of a **single energy group**,
and of the code is available at:  
[https://github.com/lefortalberic/MsFEM/tree/main/MATLAB1D/2EnergyGroups](https://github.com/lefortalberic/MsFEM/tree/main/MATLAB1D/2EnergyGroups)

which computes the **solution of a reaction-diffusion problem using the MsFEM approach** in the case of a **two energy group**.

---

### 1D Matlab Finite Element Matrices

The following table summarizes the Matlab functions used to compute **1D finite element matrices** (stiffness and mass) for various settings in the 1D MsFEM framework.

| File Name            | Description |
|----------------------|-------------|
| `matK.m`             | General function to compute the **stiffness matrix** for a given 1D mesh and diffusion coefficient. |
| `matK_H_P1.m`        | Computes the **coarse-scale stiffness matrix** using P1 elements. |
| `matK_homo.m`        | Computes the **stiffness matrix for a homogeneous coefficient**. |
| `matK_per.m`         | Computes the stiffness matrix for a **periodic coefficient**. |
| `matK_per_Psi.m`     | Computes the stiffness matrix using the **spectral eigenfunction Ψ** for periodic coefficients. |
| `matK_ref.m`         | Computes the **reference stiffness matrix** on a fine mesh. |
| `matK_unitaire.m`    | Computes the stiffness matrix assuming a **unitary coefficient** (for testing). |
| `matM.m`             | General function to compute the **mass matrix** for a given 1D mesh. |
| `matM_per.m`         | Computes the mass matrix for a **periodic coefficient**. |
| `matM_ref.m`         | Computes the **reference mass matrix** on a fine mesh. |
| `matM_sigma.m`       | Computes the **mass matrix weighted by a spatially varying sigma coefficient**. |
| `matM_sigma_H_P1.m`  | Computes the weighted mass matrix on the **coarse mesh with P1 elements**. |
| `matM_sigma_per.m`   | Computes the weighted mass matrix for a **periodic sigma coefficient**. |
| `matM_sigma_ref.m`   | Computes the weighted mass matrix on a **fine reference mesh**. |
