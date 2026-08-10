#=================================================================#
# Autarky Counterfactual: 从基期输出加载phi, 只跑GE_SolveModel
#
# 【修改】不再重复GE_SolveCalibrate:
#   1. 加载基期保存的phi_U, phi_R
#   2. 求解基期均衡 (GE_SolveModel mode=0)
#   3. 应用autarky shock
#   4. 求解反事实均衡 (GE_SolveModel mode=1)
#   5. 比较福利并报告
#=================================================================#

cd(@__DIR__)

using Printf
using Random
using JLD2
using Statistics
using MAT

# Include dependencies
include("GE_DefinePara.jl")
include("GE_SimulateData.jl")
include("GE_CheckResult.jl")
include("GE_SolveModel.jl")

@printf("=============================================================\n")
@printf("  GE Model: Autarky反事实 (K=1 单市场)\n")
@printf("  【修改】加载基期phi, 不重复标定\n")
@printf("=============================================================\n")

#=================================================================#
# Step 1: Define Structural Parameters
#=================================================================#
@printf("\n>>> Step 1: Defining Parameters ...\n")
para = GE_DefinePara()

@printf("  gamma=%.1f, beta=%.1f, varphi=%.2f\n", para.gamma, para.beta, para.varphi)
@printf("  %d countries, K=%d, %d Chinese firms\n", para.N, para.K, para.I_total)

#=================================================================#
# Step 2: Load Calibrated phi from Baseline Output
#=================================================================#
phi_file = "/Users/HongCheng/Documents/1研究生/1论文/markdown/Output/基期输出/单产品单劳动力市场/calibrated_phi_ProOli_LaborOli.mat"

if !isfile(phi_file)
    error("基期phi文件不存在: $(phi_file)。请先运行 main_solve_GE.jl。")
end

@printf("\n>>> Step 2: Loading calibrated phi from baseline ...\n")
phi_data = MAT.matread(phi_file)
phi_U_cal = phi_data["phi_U"]
phi_R_cal = phi_data["phi_R"]
@printf("  phi_U (loaded): %.6f\n", phi_U_cal[1])
@printf("  phi_R (loaded): %.6f\n", phi_R_cal[1])

#=================================================================#
# Step 3: Load Primitives and Solve Baseline (mode=0, phi fixed)
#=================================================================#
@printf("\n>>> Step 3: Solving BASELINE equilibrium (非autarky, 实际赤字) ...\n")
Random.seed!(2026)
prim = GE_SimulateData(para)
prim.phi_U = [phi_U_cal[1]]
prim.phi_R = [phi_R_cal[1]]

@printf("  D = [%.4f, %.4f, %.4f]\n", para.D[1], para.D[2], para.D[3])
eq_base, check_base = GE_SolveModel(para, prim, nothing, 0, true)

#=================================================================#
# Step 4: Autarky Counterfactual: China trade blocked, D=0
#=================================================================#
@printf("\n>>> Step 4: Solving AUTARKY COUNTERFACTUAL (D=0) ...\n")

para.D = zeros(para.N)
@printf("  【Autarky】贸易赤字设为 D = [0, 0, 0]\n")

shock = Dict{Symbol,Any}()
shock[:d_hat] = ones(para.N, para.K, para.N)
for o = 1:para.N
    for dd = 1:para.N
        if o == dd; continue; end
        if o == 1 || dd == 1
            shock[:d_hat][o, :, dd] .= 1e10
        end
    end
end

eq_cf, check_cf = GE_SolveModel(para, prim, shock, 1, true; initial_eq=eq_base)

#=================================================================#
# Step 5: Welfare and Counterfactual Analysis
#=================================================================#
@printf("\n=============================================================\n")
@printf("  AUTARKY COUNTERFACTUAL RESULTS (D=0)\n")
@printf("=============================================================\n")

varphi_bar = para.varphi_bar
varphi_val = para.varphi

U_base = eq_base.I_total ./ eq_base.P_agg .- varphi_bar^(1/varphi_val) .* eq_base.L_agg.^(1 + 1/varphi_val) ./ (1 + 1/varphi_val)
U_cf   = eq_cf.I_total ./ eq_cf.P_agg .- varphi_bar^(1/varphi_val) .* eq_cf.L_agg.^(1 + 1/varphi_val) ./ (1 + 1/varphi_val)
welf_chg = (U_cf ./ U_base .- 1) * 100

@printf("\n  ---- Welfare Change (%%) ----\n")
@printf("    China (H):  %+.4f%%\n", welf_chg[1])
@printf("    USA   (U):  %+.4f%%\n", welf_chg[2])
@printf("    ROW   (R):  %+.4f%%\n", welf_chg[3])

real_inc_chg = (eq_cf.I_total ./ eq_cf.P_agg) ./ (eq_base.I_total ./ eq_base.P_agg) .- 1
@printf("\n  ---- Real Income Change (%%) ----\n")
@printf("    China (H):  %+.4f%%\n", real_inc_chg[1] * 100)
@printf("    USA   (U):  %+.4f%%\n", real_inc_chg[2] * 100)
@printf("    ROW   (R):  %+.4f%%\n", real_inc_chg[3] * 100)

price_chg = (eq_cf.P_agg ./ eq_base.P_agg .- 1) * 100
@printf("\n  ---- Price Index Change (%%) ----\n")
@printf("    China (H):  %+.4f%%\n", price_chg[1])
@printf("    USA   (U):  %+.4f%%\n", price_chg[2])
@printf("    ROW   (R):  %+.4f%%\n", price_chg[3])

wage_chg = (eq_cf.W_agg ./ eq_base.W_agg .- 1) * 100
@printf("\n  ---- Aggregate Wage Change (%%) ----\n")
@printf("    China (H):  %+.4f%%\n", wage_chg[1])
@printf("    USA   (U):  %+.4f%%\n", wage_chg[2])
@printf("    ROW   (R):  %+.4f%%\n", wage_chg[3])

@printf("\n  ---- Chinese Firm-Level Effects ----\n")
@printf("    Avg domestic markup:  %.4f -> %.4f  (%+.4f%%)\n",
    mean(eq_base.mu_HH), mean(eq_cf.mu_HH),
    (mean(eq_cf.mu_HH) / mean(eq_base.mu_HH) - 1) * 100)
@printf("    Avg labor markdown:   %.4f -> %.4f  (%+.4f%%)\n",
    mean(eq_base.mu_H), mean(eq_cf.mu_H),
    (mean(eq_cf.mu_H) / mean(eq_base.mu_H) - 1) * 100)

#=================================================================#
# Solver Performance
#=================================================================#
@printf("\n=============================================================\n")
@printf("  SOLVER PERFORMANCE\n")
@printf("=============================================================\n")
@printf("  Baseline:     %d outer iters, %.2f sec\n", eq_base.outer_iter, eq_base.elapsed)
@printf("  Counterfact:  %d outer iters, %.2f sec\n", eq_cf.outer_iter, eq_cf.elapsed)
@printf("  Checks passed (baseline):     %d  (max err = %.2e)\n", check_base.all_passed, check_base.max_error)
@printf("  Checks passed (counterfact):  %d  (max err = %.2e)\n", check_cf.all_passed, check_cf.max_error)
@printf("=============================================================\n")
