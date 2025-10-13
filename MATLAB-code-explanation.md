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
| `matK.m`             | Function that takes as input the set of MsFEM basis functions and returns the associated **stiffness matrix**. |
| `matK_homo.m`        | Computes the **stiffness matrix for a constant diffusion coefficient**. Useful, for example, to compute H1 errors by setting A = 1. |
| `matK_per.m`         | Computes the **stiffness matrix for periodic boundary conditions**. |
| `matK_per_Psi.m`     | Computes the stiffness matrix for periodic boundary conditions, but for the diffusion coefficient **A^ε Ψ²**. |
| `matK_ref.m`         | Computes the **reference stiffness matrix** with P1 elements on the fine mesh. |
| `matM.m`             | Function that takes as input the set of MsFEM basis functions and returns the associated **mass matrix**. |
| `matM_per.m`         | Computes the **mass matrix for periodic boundary conditions**. |
| `matM_ref.m`         | Computes the **reference mass matrix** with P1 elements on the fine mesh. |
| `matM_sigma.m`       | Function that takes as input the set of MsFEM basis functions and returns the **mass matrix associated with the reaction term**. |
| `matM_sigma_per.m`   | Computes the **mass matrix associated with the reaction term** for periodic boundary conditions. |
| `matM_sigma_ref.m`   | Computes the **weighted mass matrix** with P1 elements on the fine mesh. |
