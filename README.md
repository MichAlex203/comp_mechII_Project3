# Static and Dynamic Finite Element Analysis of Beams

**Computational Mechanics II – Project 3 (2025/26)**

A Python-based Finite Element Method (FEM) implementation for the static and dynamic analysis of an Euler–Bernoulli cantilever beam, including free vibration analysis and time-dependent harmonic loading.

---

## 1. Project Overview

This project develops a computational framework for analyzing the structural response of a cantilever beam using the Finite Element Method (FEM).

The implementation is based on the Euler–Bernoulli beam theory and uses two-node beam elements to model the bending behavior of the structure.

The analysis is divided into three main parts:

- **Part 1 – Static Analysis:** Calculation of the beam's displacement and rotation under a concentrated tip load, with comparison against the analytical solution.
- **Part 2 – Free Vibration:** Investigation of the beam's free vibration response and estimation of its fundamental natural frequency.
- **Part 3 – Dynamic Analysis:** Calculation of the beam's time-dependent response under harmonic excitation using the Newmark time integration method.

The project also includes postprocessing tools for visualizing the dynamic response through displacement plots and beam animation.

## 2. Theoretical Background

### Euler–Bernoulli Beam Theory

The analysis is based on the Euler–Bernoulli beam theory, which assumes that plane cross-sections remain plane and perpendicular to the neutral axis after deformation.

The formulation accounts for transverse displacement and cross-sectional rotation.

Each node has two degrees of freedom:

$$
\mathbf{d}_i =
\begin{bmatrix}
w_i & \theta_i
\end{bmatrix}^{T}
$$

where:

- $$w_i$$ is the transverse displacement.
- $$\theta_i$$ is the cross-sectional rotation.

### Finite Element Formulation

The beam is discretized into two-node Euler–Bernoulli beam elements.

Each element has four degrees of freedom, with the corresponding local stiffness matrix:

$$
\mathbf{k}_e =
\frac{EI}{L_e^3}
\begin{bmatrix}
12 & 6L_e & -12 & 6L_e \\
6L_e & 4L_e^2 & -6L_e & 2L_e^2 \\
-12 & -6L_e & 12 & -6L_e \\
6L_e & 2L_e^2 & -6L_e & 4L_e^2
\end{bmatrix}
$$

where:

- $$E$$ is Young's modulus.
- $$I$$ is the second moment of area.
- $$L_e$$ is the element length.

A consistent element mass matrix is also formulated to account for the beam's distributed mass.

The global equations of motion are:

$$
\mathbf{M}\ddot{\mathbf{u}}(t)
+
\mathbf{K}\mathbf{u}(t)
=
\mathbf{F}(t)
$$

where:

- $$\mathbf{M}$$ is the global mass matrix.
- $$\mathbf{K}$$ is the global stiffness matrix.
- $$\mathbf{u}(t)$$ is the displacement vector.
- $$\mathbf{F}(t)$$ is the external force vector.

## 3. Repository Structure

```text
comp_mechII_Project3/
│
├── assembler.py
├── main.py
├── newmark.py
├── postprocessing.py
├── static_solver.py
├── semfebeam.gif
│
└── README.md
```

### Main Python Modules

| File | Description |
|---|---|
| `main.py` | Main execution script coordinating the static, free vibration and dynamic analyses. The geometrical and material properties are defined in `main.py`.|
| `assembler.py` | Calculates the element stiffness and mass matrices, assembles the global matrices and applies boundary conditions. |
| `static_solver.py` | Implements the static solution, tip load vector and analytical cantilever beam solution. |
| `newmark.py` | Implements the Newmark time integration algorithm and natural frequency estimation. |
| `postprocessing.py` | Generates an animated GIF illustrating the beam's dynamic deformation. |
| `semfebeam.gif` | Example animation of the beam's dynamic response. |

## 4. Computational Workflow

### Part 1 – Static Analysis

The first part investigates the static bending response of the cantilever beam under a concentrated tip load.

The numerical solution is obtained by solving:

$$
\mathbf{K}\mathbf{u}=\mathbf{F}
$$

The FEM results for the free-end displacement and rotation are compared with the analytical Euler–Bernoulli beam solution.

For a cantilever beam subjected to a concentrated tip force:

$$
w(L)=\frac{PL^3}{3EI}
$$

$$
\theta(L)=\frac{PL^2}{2EI}
$$

The relative errors are calculated to evaluate the accuracy of the finite element approximation.

### Part 2 – Free Vibration Analysis

The second part examines the free vibration response of the beam.

The governing equation is:

$$
\mathbf{M}\ddot{\mathbf{u}}
+
\mathbf{K}\mathbf{u}
=0
$$

The initial displacement is taken from the static solution, while the initial velocity is set to zero.

The Newmark method is used to calculate the displacement history over time.

### Natural Frequency Estimation

The first natural frequency is estimated numerically by identifying successive positive peaks in the free-end displacement response.

The numerical result is compared with the analytical fundamental angular frequency of a uniform Euler–Bernoulli cantilever beam:

$$
\omega_1 =
1.875^2
\sqrt{\frac{EI}{\rho A L^4}}
$$

The percentage error between the numerical and analytical frequencies is also calculated.

### Part 3 – Dynamic Analysis

The third part investigates the forced dynamic response of the beam under harmonic excitation.

The governing equation becomes:

$$
\mathbf{M}\ddot{\mathbf{u}}(t)
+
\mathbf{K}\mathbf{u}(t)
=
\mathbf{F}(t)
$$

The analysis starts from zero initial displacement and zero initial velocity.

### Newmark Time Integration

The Newmark method is employed to solve the equations of motion numerically.

The integration parameters are:

| Parameter | Symbol | Value |
|---|---|---:|
| Time step | \(\Delta t\) | \(10^{-5}\) s |
| Integration parameter | \(\alpha\) | 0.25 |
| Integration parameter | \(\beta\) | 0.5 |
| Simulation duration | \(t_{\mathrm{end}}\) | 1.5 s |

The selected parameters correspond to the average acceleration Newmark scheme.

### Dynamic Response Visualization

The following quantities are investigated:

- Transverse displacement at the free end.
- Transverse displacement at the midpoint.
- Beam deformation over time.
- Phase diagram of free-end displacement versus velocity.
- Kinetic energy.
- Elastic strain energy.
- Total mechanical energy.

An animated GIF is also generated to illustrate the beam's deformation throughout the dynamic simulation.

## 5. Results and Postprocessing

The project produces numerical and graphical results for the structural response.

### Static Analysis

- Numerical free-end displacement.
- Numerical free-end rotation.
- Analytical displacement and rotation.
- Relative error calculations.

### Free Vibration

- Free-end displacement time history.
- Numerical natural frequency.
- Analytical natural frequency.
- Percentage error.

### Dynamic Analysis

- Free-end displacement versus time.
- Midpoint displacement versus time.
- Displacement-velocity phase diagram.
- Kinetic and elastic energy histories.
- Total mechanical energy history.
- Animated beam deformation.

### Beam Animation

The `postprocessing.py` module reconstructs the complete displacement field from the free degrees of freedom and generates an animated representation of the beam's transverse deformation.

The animation is saved in GIF format and can be viewed directly in a web browser or image viewer.

## 6. Input / Default Values

The structure under investigation is a circular cantilever beam, fixed at one end and free at the other.

### Default Input Parameters

| Parameter | Symbol | Value |
|---|---|---:|
| Young's modulus | \(E\) | 210 GPa |
| Material density | \(\rho\) | 7850 kg/m³ |
| Beam length | \(L\) | 2.0 m |
| Beam radius | \(R\) | 0.02 m |
| Cross-sectional area | \(A\) | \(\pi R^2\) |
| Second moment of area | \(I\) | \(\pi R^4/4\) |
| Number of elements | \(n_e\) | 8 |

The beam is assumed to have a uniform circular cross-section and homogeneous, isotropic, linearly elastic material properties.

### Boundary Conditions

The beam is modeled as a cantilever, with its left end fully constrained.

The displacement and rotation at the fixed end are prescribed as:

$$
w(0)=0
$$

$$
\theta(0)=0
$$

The corresponding constrained degrees of freedom are:

```python
fixed_dofs = [0, 1]
```

### Static Loading

A concentrated transverse force is applied at the free end:

$$
P=-1000\ \text{N}
$$

The static load vector is assembled with the external force acting on the transverse displacement degree of freedom at the last node.

### Dynamic Loading

For the dynamic analysis, a harmonic force is applied at the free end:

$$
P(t)=P_0\sin(\omega t)
$$

where:

- $$P_0=1000\ \text{N}$$ is the force amplitude.
- $$\omega$$ is the excitation angular frequency.

The excitation frequency is selected as:

$$
\omega=0.95\omega_1
$$

where $$\omega_1$$ is the numerically estimated fundamental natural frequency.

## 7. Installation and Requirements

The project is implemented in Python.
Install the required libraries using:

```bash
pip install numpy matplotlib pillow
```

Execute the main script:

```bash
python main.py
```

The script performs the three analysis stages sequentially:

1. Static analysis and analytical comparison.
2. Free vibration analysis and natural frequency estimation.
3. Harmonic dynamic analysis and beam animation.

The generated animation is saved as:

```text
semfebeam.gif
```

## 8. Authors and Course

**Course:** Computational Mechanics II  
**Academic Year:** 2025/2026  
**Project:** Project 3 – Dynamic Beam Analysis  
**Programming Language:** Python  
**Numerical Method:** Finite Element Method (FEM)  
**Time Integration:** Newmark Method

---

*This project was developed for academic purposes as part of the Computational Mechanics II course.*
