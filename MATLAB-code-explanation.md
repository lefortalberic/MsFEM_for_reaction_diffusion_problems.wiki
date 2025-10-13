### MsFEM 1-Energy Group MATLAB1D Code Explanation

This wiki page provides an explanation of the code available at:  
[MATLAB1D/1EnergyGroup](https://github.com/lefortalberic/MsFEM/tree/main/MATLAB1D/1EnergyGroup)

which computes the **solution of a reaction-diffusion problem using the MsFEM approach** in the case of a **single energy group**,
and of the code is available at:  
[MATLAB1D/2EnergyGroups](https://github.com/lefortalberic/MsFEM/tree/main/MATLAB1D/2EnergyGroups)

which computes the **solution of a reaction-diffusion problem using the MsFEM approach** in the case of a **two energy group**.

---

### 1D Matlab Finite Element Matrices — English Descriptions

| File Name            | Description |
|----------------------|-------------|
| `matK.m`             | Computes the **stiffness matrix** using a given set of MsFEM basis functions. |
| `matM.m`             | Computes the **mass matrix** using a given set of MsFEM basis functions. |
| `matM_sigma.m`       | Computes the **mass matrix associated with the reaction term** using a given set of MsFEM basis functions. |
| `matK_homo.m`        | Computes the **stiffness matrix for a constant diffusion coefficient** (useful for H1 error calculations with A = 1). |
| `matK_per.m`         | Computes the **stiffness matrix for periodic boundary conditions**. |
| `matK_per_Psi.m`     | Computes the **stiffness matrix for periodic boundary conditions with diffusion coefficient (A^ε Ψ^ε)²**. |
| `matM_per.m`         | Computes the **mass matrix for periodic boundary conditions**. |
| `matM_sigma_per.m`   | Computes the **mass matrix for the reaction term under periodic boundary conditions**. |
| `matK_ref.m`         | Computes the **reference stiffness matrix** with P1 elements on the fine mesh. |
| `matM_ref.m`         | Computes the **reference mass matrix** with P1 elements on the fine mesh. |
| `matM_sigma_ref.m`   | Computes the **weighted mass matrix on the fine mesh** for the reaction term. |
