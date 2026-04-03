/*
 * =========================================================================
 *  shock_expansion_solver.c
 *
 *  Finds the UPSTREAM MACH NUMBER M1 for a supersonic diamond airfoil
 *  using shock-expansion theory + Rayleigh Pitot formula.
 *
 *  Flow path (AoA = 0 example):
 *
 *        ┌────────────────────────────────────────────────────────┐
 *        │         ◄───── θ_front ──────►◄─── θ_rear ────►       │
 *        │                             /\                         │
 *        │   [1] M1 →──oblique shock──/ 2\──PM expansion──\      │
 *        │                           /    \                 \──[3]│
 *        │                          /      \                 M3   │
 *        │                         / M2     \────────[3]→NS→[4]  │
 *        │                        /          \          pitot Po4 │
 *        └────────────────────────────────────────────────────────┘
 *
 *  Given:   Po4 (pitot stagnation),  P3 (static in region 3)
 *           θ_front, θ_rear, angle of attack α
 *
 *  Strategy (4 steps):
 *   Step 1 — From Po4/P3 find M3 via Rayleigh Pitot (bisection)
 *   Step 2 — From M3 and θ_rear find TARGET M2 via inverse PM expansion
 *   Step 3 — Hit-and-trial: guess M1, compute β, compute M2_computed,
 *             tabulate and find bracket where M2_computed = M2_target
 *   Step 4 — Bisection refinement to high precision
 *
 *  Compile:  gcc shock_expansion_solver.c -o solver -lm
 *  Run:      ./solver
 * =========================================================================
 */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>

/* ─── Physical constants ─────────────────────────────────────────────── */
#define GAMMA   1.4                      /* specific heat ratio (air)    */
#define PI      3.14159265358979323846
#define NITER   8000                     /* bisection iterations          */

/* ─── Unit helpers ───────────────────────────────────────────────────── */
static double d2r(double d){ return d * PI / 180.0; }
static double r2d(double r){ return r * 180.0 / PI; }

/* =========================================================================
 *  AERODYNAMIC RELATIONS
 * ========================================================================= */

/*
 * Prandtl-Meyer function  ν(M)  in degrees.
 *
 *   ν(M) = √[(γ+1)/(γ-1)] · arctan(√[(γ-1)/(γ+1)·(M²-1)]) − arctan(√(M²-1))
 */
static double pm_nu(double M)
{
    if (M <= 1.0) return 0.0;
    double rad = sqrt((GAMMA+1.0)/(GAMMA-1.0)) *
                 atan(sqrt((GAMMA-1.0)/(GAMMA+1.0) * (M*M - 1.0)))
                 - atan(sqrt(M*M - 1.0));
    return r2d(rad);
}

/*
 * Mach number from PM angle ν (degrees).
 * pm_nu(M) is monotonically increasing → bisection is reliable.
 */
static double M_from_nu(double nu_deg)
{
    if (nu_deg <= 0.0) return 1.0;
    double lo = 1.0 + 1e-12, hi = 500.0, mid;
    for (int i = 0; i < NITER; i++) {
        mid = 0.5 * (lo + hi);
        pm_nu(mid) < nu_deg ? (lo = mid) : (hi = mid);
    }
    return 0.5 * (lo + hi);
}

/*
 * θ-β-M relation: find WEAK-shock angle β (degrees) for given M1 and θ (degrees).
 *
 *   tan θ = 2 cot β · (M1²sin²β − 1) / (M1²(γ + cos2β) + 2)
 *
 * Bisection over the weak-shock branch: β ∈ (μ, 90°).
 */
static double find_beta(double M1, double th_deg)
{
    double mu_deg = r2d(asin(1.0 / M1));   /* Mach angle */
    double lo = mu_deg + 1e-8, hi = 89.99999, mid;
    double T  = tan(d2r(th_deg));

    for (int i = 0; i < NITER; i++) {
        mid = 0.5 * (lo + hi);
        double b   = d2r(mid);
        double rhs = 2.0 / tan(b) * (M1*M1*sin(b)*sin(b) - 1.0)
                     / (M1*M1*(GAMMA + cos(2.0*b)) + 2.0);
        rhs > T ? (hi = mid) : (lo = mid);
    }
    return 0.5 * (lo + hi);
}

/*
 * Validate that the oblique shock solution is physically consistent.
 * Returns 1 if attached and valid, 0 otherwise.
 */
static int beta_valid(double M1, double beta_deg, double th_deg)
{
    double mu_deg = r2d(asin(1.0 / M1));
    if (beta_deg <= mu_deg + 0.01) return 0;   /* at or below Mach angle  */
    if (beta_deg >= 89.9)          return 0;   /* near normal shock        */

    /* Back-compute θ to check consistency */
    double b = d2r(beta_deg);
    double th_check = r2d(atan(2.0 / tan(b) * (M1*M1*sin(b)*sin(b) - 1.0)
                               / (M1*M1*(GAMMA + cos(2.0*b)) + 2.0)));
    if (fabs(th_check - th_deg) > 0.15) return 0;  /* mismatch → detached */
    return 1;
}

/*
 * M2 downstream of the oblique shock.
 *
 *   Mn1 = M1 sin β
 *   Mn2 = √[(1 + (γ-1)/2·Mn1²) / (γ·Mn1² − (γ-1)/2)]
 *   M2  = Mn2 / sin(β − θ)
 */
static double obl_M2(double M1, double beta_deg, double th_deg)
{
    double b   = d2r(beta_deg);
    double th  = d2r(th_deg);
    double Mn1 = M1 * sin(b);
    double Mn2 = sqrt((1.0 + 0.5*(GAMMA-1.0)*Mn1*Mn1)
                      / (GAMMA*Mn1*Mn1 - 0.5*(GAMMA-1.0)));
    return Mn2 / sin(b - th);
}

/*
 * Rayleigh Pitot formula: Po4/P3  for a normal shock at upstream Mach M3.
 *
 *   Po4/P3 = [(γ+1)M3²/2]^(γ/(γ-1))  /  [(2γM3² − (γ-1))/(γ+1)]^(1/(γ-1))
 *
 * This equals Po_stagnation_behind_shock / P_static_ahead.
 */
static double pitot_ratio(double M)
{
    double a = 0.5*(GAMMA+1.0)*M*M;
    double b = (2.0*GAMMA*M*M - (GAMMA-1.0)) / (GAMMA+1.0);
    return pow(a, GAMMA/(GAMMA-1.0)) / pow(b, 1.0/(GAMMA-1.0));
}

/*
 * Find M3 from a known Po4/P3 ratio using bisection.
 * pitot_ratio(M) is monotonically increasing for M > 1.
 */
static double M3_from_ratio(double ratio)
{
    if (ratio <= 1.0) return 1.0;
    double lo = 1.0 + 1e-12, hi = 500.0, mid;
    for (int i = 0; i < NITER; i++) {
        mid = 0.5 * (lo + hi);
        pitot_ratio(mid) < ratio ? (lo = mid) : (hi = mid);
    }
    return 0.5 * (lo + hi);
}

/* =========================================================================
 *  MAIN
 * ========================================================================= */
int main(void)
{
    printf("\n");
    printf("  ╔═══════════════════════════════════════════════════════════╗\n");
    printf("  ║     DIAMOND AIRFOIL — SHOCK-EXPANSION SOLVER             ║\n");
    printf("  ║     Upstream Mach M1  via  Hit-and-Trial Method          ║\n");
    printf("  ╚═══════════════════════════════════════════════════════════╝\n\n");

    /* ── 1. GEOMETRY ─────────────────────────────────────────────────── */
    double th_front, th_rear;
    printf("  ┌── GEOMETRY ───────────────────────────────────────────────┐\n");
    printf("  │  Front (leading-edge) wedge half-angle [deg] : ");
    scanf("%lf", &th_front);
    printf("  │  Rear  (shoulder)     wedge half-angle [deg] : ");
    scanf("%lf", &th_rear);
    printf("  └───────────────────────────────────────────────────────────┘\n\n");

    /* ── 2. PRESSURES ────────────────────────────────────────────────── */
    double Po4, P3;
    printf("  ┌── MEASURED PRESSURES ─────────────────────────────────────┐\n");
    printf("  │  Pitot stagnation pressure   Po4 : ");
    scanf("%lf", &Po4);
    printf("  │  Static pressure in region 3  P3 : ");
    scanf("%lf", &P3);
    printf("  └───────────────────────────────────────────────────────────┘\n\n");

    /* ── 3. ANGLE OF ATTACK ──────────────────────────────────────────── */
    double aoa;
    printf("  ┌── ANGLE OF ATTACK ────────────────────────────────────────┐\n");
    printf("  │  Angle of attack α  (0 if none)  [deg] : ");
    scanf("%lf", &aoa);
    printf("  └───────────────────────────────────────────────────────────┘\n\n");

    int surf = 0;
    if (fabs(aoa) > 1e-9) {
        printf("  ⚠  Non-zero AoA detected (α = %.3f°).\n", aoa);
        printf("     Upper/lower surfaces now have different shock and\n");
        printf("     expansion angles.  Which surface holds the pitot?\n");
        printf("       [0] Upper surface   |   [1] Lower surface\n");
        printf("  →  Choice: ");
        scanf("%d", &surf);
        printf("\n");

        printf("  AoA EFFECT ON EFFECTIVE ANGLES:\n");
        printf("    Upper: θ_front_eff = θ_front − α = %.3f − %.3f = %.3f°\n",
               th_front, aoa, th_front - aoa);
        printf("    Upper: θ_rear_eff  = θ_rear  + α = %.3f + %.3f = %.3f°\n",
               th_rear, aoa, th_rear + aoa);
        printf("    Lower: θ_front_eff = θ_front + α = %.3f + %.3f = %.3f°\n",
               th_front, aoa, th_front + aoa);
        printf("    Lower: θ_rear_eff  = θ_rear  − α = %.3f − %.3f = %.3f°\n\n",
               th_rear, aoa, th_rear - aoa);
    }

    /* ── 4. EFFECTIVE DEFLECTION ANGLES ──────────────────────────────── */
    double eff1, eff2;
    if (surf == 0) { eff1 = th_front - aoa;  eff2 = th_rear + aoa; }
    else           { eff1 = th_front + aoa;  eff2 = th_rear - aoa; }

    if (eff1 <= 0.0) {
        printf("  ERROR: Effective leading-edge deflection = %.3f° ≤ 0.\n", eff1);
        printf("         Reduce AoA or increase wedge angle.\n");
        return 1;
    }
    if (eff2 < 0.0) {
        printf("  WARNING: Effective expansion angle = %.3f° < 0.\n", eff2);
        printf("           Clamping to 0° (no expansion fan on this surface).\n\n");
        eff2 = 0.0;
    }

    double target = Po4 / P3;

    printf("  ┌── PROBLEM SUMMARY ────────────────────────────────────────┐\n");
    printf("  │  Given  Po4 / P3             = %.5f\n", target);
    printf("  │  Effective leading-edge  θ1  = %.4f °\n", eff1);
    printf("  │  Effective expansion     θ2  = %.4f °\n", eff2);
    printf("  │  Angle of attack         α   = %.4f °\n", aoa);
    printf("  │  Surface of pitot tube       = %s\n", surf ? "Lower" : "Upper");
    printf("  └───────────────────────────────────────────────────────────┘\n\n");

    /* =======================================================================
     *  STEP 1 — Find M3 backwards from Rayleigh Pitot formula
     * ======================================================================= */
    printf("  ══════════════════════════════════════════════════════════\n");
    printf("  STEP 1 : Rayleigh Pitot  →  find M3\n");
    printf("  ══════════════════════════════════════════════════════════\n");
    printf("  Formula: Po4/P3 = [(γ+1)M3²/2]^(γ/(γ-1))\n");
    printf("                  / [(2γM3²-(γ-1))/(γ+1)]^(1/(γ-1))\n\n");
    printf("  Solving Po4/P3 = %.5f via bisection...\n", target);

    double M3 = M3_from_ratio(target);
    printf("  → M3 = %.6f\n", M3);
    printf("  Verification: pitot_ratio(%.6f) = %.6f  (error = %+.2e)\n\n",
           M3, pitot_ratio(M3), pitot_ratio(M3) - target);

    /* =======================================================================
     *  STEP 2 — Find target M2 from PM expansion (backwards)
     * ======================================================================= */
    printf("  ══════════════════════════════════════════════════════════\n");
    printf("  STEP 2 : Prandtl-Meyer expansion  →  find target M2\n");
    printf("  ══════════════════════════════════════════════════════════\n");
    printf("  The expansion fan turns the flow by θ2 = %.4f°.\n", eff2);
    printf("  Working backwards:  ν(M2) = ν(M3) − θ2\n\n");

    double nu_M3 = pm_nu(M3);
    double nu_M2 = nu_M3 - eff2;

    printf("  ν(M3 = %.5f) = %.5f °\n", M3, nu_M3);
    printf("  ν(M2)        = %.5f − %.4f = %.5f °\n", nu_M3, eff2, nu_M2);

    if (nu_M2 < 0.0) {
        printf("  ERROR: ν(M2) = %.4f° < 0. Expansion angle is too large.\n", nu_M2);
        return 1;
    }
    double M2_target = M_from_nu(nu_M2);
    printf("  → TARGET M2  = %.6f\n\n", M2_target);

    /* =======================================================================
     *  STEP 3 — Hit-and-trial: sweep M1, compute M2, find bracket
     * ======================================================================= */
    printf("  ══════════════════════════════════════════════════════════\n");
    printf("  STEP 3 : Hit-and-Trial  (M1 scan, step = 0.1)\n");
    printf("  ══════════════════════════════════════════════════════════\n");
    printf("  Algorithm:\n");
    printf("    For each M1 guess:\n");
    printf("      (a) Solve θ-β-M for weak shock angle β\n");
    printf("      (b) Compute M2_computed from oblique shock relations\n");
    printf("      (c) Compute Error = M2_computed − M2_target\n");
    printf("      (d) Sign change in Error → bracket found\n\n");
    printf("  M2_target = %.6f   θ1 = %.4f°\n\n", M2_target, eff1);

    printf("  %-9s  %-10s  %-13s  %-13s  %-13s\n",
           "M1", "β [°]", "M2_computed", "M2_target", "Error");
    printf("  ─────────────────────────────────────────────────────────"
           "────────────────\n");

    double M1_lo = -1.0, M1_hi = -1.0;
    double prev_err = 1e99, prev_M1 = -1.0;
    int first_valid = 1, found = 0;

    for (double M1 = 1.1; M1 <= 30.0; M1 += 0.1)
    {
        /* compute β and check validity (shock must be attached) */
        double beta = find_beta(M1, eff1);
        if (!beta_valid(M1, beta, eff1)) {
            first_valid = 1;  /* reset if we skipped a row */
            continue;
        }

        double M2c = obl_M2(M1, beta, eff1);
        if (M2c < 1.0) { first_valid = 1; continue; }

        double err = M2c - M2_target;

        printf("  %-9.3f  %-10.4f  %-13.5f  %-13.5f  %+.6f\n",
               M1, beta, M2c, M2_target, err);

        /* detect sign change → bracket found, stop scan */
        if (!first_valid && err * prev_err < 0.0 && !found) {
            M1_lo = prev_M1;
            M1_hi = M1;
            found  = 1;
            break;
        }
        prev_err    = err;
        prev_M1     = M1;
        first_valid = 0;
    }
    printf("\n");

    if (!found) {
        printf("  ✗ No solution bracketed in M1 ∈ [1.1, 30.0].\n");
        printf("    Check your input values.\n");
        return 1;
    }

    printf("  ✓ Sign change detected between M1 = %.3f and M1 = %.3f\n\n",
           M1_lo, M1_hi);

    /* =======================================================================
     *  STEP 4 — Bisection refinement inside the bracket
     * ======================================================================= */
    printf("  ══════════════════════════════════════════════════════════\n");
    printf("  STEP 4 : Bisection refinement  [%.3f, %.3f]\n", M1_lo, M1_hi);
    printf("  ══════════════════════════════════════════════════════════\n\n");

    {
        double flo = obl_M2(M1_lo, find_beta(M1_lo, eff1), eff1) - M2_target;
        for (int i = 0; i < NITER; i++) {
            double mid  = 0.5 * (M1_lo + M1_hi);
            double bm   = find_beta(mid, eff1);
            double fm   = obl_M2(mid, bm, eff1) - M2_target;
            if (fabs(fm) < 1e-12) { M1_lo = M1_hi = mid; break; }
            fm * flo < 0.0 ? (M1_hi = mid) : (M1_lo = mid, flo = fm);
        }
    }

    /* ── Compute all region quantities at the solution ───────────── */
    double M1_sol    = 0.5 * (M1_lo + M1_hi);
    double beta_sol  = find_beta(M1_sol, eff1);
    double M2_sol    = obl_M2(M1_sol, beta_sol, eff1);
    double nu2_sol   = pm_nu(M2_sol);
    double nu3_sol   = nu2_sol + eff2;
    double M3_sol    = M_from_nu(nu3_sol);
    double ratio_sol = pitot_ratio(M3_sol);

    /* ── Print final answer ───────────────────────────────────────── */
    printf("  ╔═══════════════════════════════════════════════════════════╗\n");
    printf("  ║                     FINAL ANSWER                         ║\n");
    printf("  ╠═══════════════════════════════════════════════════════════╣\n");
    printf("  ║  Upstream Mach number   M1  = %-8.5f                 ║\n", M1_sol);
    printf("  ║  Oblique shock angle    β   = %-8.5f °               ║\n", beta_sol);
    printf("  ║  Mach after shock       M2  = %-8.5f                 ║\n", M2_sol);
    printf("  ║  ν(M2) PM angle             = %-8.5f °               ║\n", nu2_sol);
    printf("  ║  Mach after expansion   M3  = %-8.5f                 ║\n", M3_sol);
    printf("  ║  ν(M3) PM angle             = %-8.5f °               ║\n", nu3_sol);
    printf("  ╠═══════════════════════════════════════════════════════════╣\n");
    printf("  ║  Computed  Po4/P3  = %-8.5f                          ║\n", ratio_sol);
    printf("  ║  Given     Po4/P3  = %-8.5f                          ║\n", target);
    printf("  ║  Residual          = %-8.2e                          ║\n", ratio_sol - target);
    printf("  ╚═══════════════════════════════════════════════════════════╝\n\n");

    return 0;
}
