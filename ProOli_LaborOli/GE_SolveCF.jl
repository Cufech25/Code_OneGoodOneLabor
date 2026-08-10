#=================================================================#
# Counterfactual Solver: φ^U, φ^R fixed (from calibration)
#
# Strictly follows model4求解框架正确版.lyx Phase 2:
#   guess {W^U_ι, W^R_ι}, L^n_ι   (φ is EXOGENOUS from Phase 1)
#     → solve full model
#     → Δ: W^U_ι = (Y^U_κ/(φ^U_κ L^U))^{1/α} W^U
#     → Δ: L^n = (1/φ̄)(W^n)^φ
#
# Date: June 2026
# Author: Cheng Hong
#=================================================================#

using Printf

function GE_SolveCF(para::Para, prim::Prim, shock)
    @printf("\n========== Counterfactual: phi^U, phi^R Fixed ==========\n")

    # Apply shock and solve with fixed calibrated φ (mode = 1)
    eq_cf, check_cf = GE_SolveModel(para, prim, shock, 1)

    return eq_cf, check_cf
end
