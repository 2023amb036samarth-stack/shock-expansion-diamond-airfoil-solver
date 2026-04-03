# shock-expansion-diamond-airfoil-solver
  C-based solver implementing shock–expansion theory to compute upstream Mach number over a diamond airfoil using Prandtl–Meyer relations and oblique shock equations.
# Shock–Expansion Solver for Diamond Airfoil (Compressible Flow)

This project implements a numerical solver in C for estimating upstream Mach number over a diamond airfoil using shock–expansion theory.

The solver uses classical compressible flow relations including:

• Prandtl–Meyer expansion function  
• θ–β–M oblique shock relation  
• Rayleigh Pitot relation  
• Weak shock solution selection  
• Bisection method for nonlinear equation solving  

---

## Objective

To compute upstream Mach number from measured Pitot pressure ratio over a diamond airfoil configuration.

---

## Governing Relations Implemented

The solver numerically evaluates:

### 1. Prandtl–Meyer Relation

Used to compute expansion fan turning effects.

### 2. Oblique Shock Equation

θ–β–M relation solved using bisection method.

### 3. Rayleigh Pitot Relation

Used to estimate upstream Mach number from stagnation pressure ratio.

---

## Numerical Method Used

Bisection root-finding method used to solve:

• shock angle  
• Mach inversion  
• expansion relations  

---

## Example Output

Example:

Input:

Pitot/static pressure ratio = 5.3

Output:

Upstream Mach number ≈ 2.18

---

## Applications

This solver can be used for:

• Supersonic wind tunnel data processing  
• Diamond airfoil analysis  
• Compressible aerodynamic studies  
• Undergraduate compressible flow coursework  

---

## Author

Samarth Kumar  
B.Tech Aerospace Engineering  
IIEST Shibpur
