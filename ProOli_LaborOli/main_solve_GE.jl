#=================================================================#
# Main Driver: 基期均衡求解 + 保存结果
#   Model: CES + Bertrand Oligopoly (China)
#          + Monopolistic Competition (USA, ROW)
#
# 【修改】只求解基期均衡:
#   1. 参数定义 → 2. 加载基期数据 → 3. 标定phi^U, phi^R
#   4. 保存基期结果 (包括标定后的phi) 到 Output/基期输出/
#
# 【注意】反事实模拟请使用其他main_solve_*.jl文件,
#   它们直接加载保存的phi, 只跑GE_SolveModel, 不再重复标定
#
# Date: July 2026
# Author: Cheng Hong
#=================================================================#

cd(@__DIR__)

using Printf
using Random
using MAT

# Include all dependency files in order
include("GE_DefinePara.jl")
include("GE_SimulateData.jl")
include("GE_CheckResult.jl")
include("GE_SolveModel.jl")
include("GE_SolveCalibrate.jl")

@printf("=============================================================\n")
@printf("  GE Model: 基期均衡求解 (K=1 单市场)\n")
@printf("  China Product Market: Bertrand Oligopoly\n")
@printf("  【数据】工企生产率 + Exiobase贸易赤字 + CSV贸易成本\n")
@printf("=============================================================\n")

#=================================================================#
# Step 1: Define Structural Parameters
#=================================================================#
@printf("\n>>> Step 1: Defining Parameters ...\n")
para = GE_DefinePara()

@printf("  Elasticities:\n")
@printf("    gamma  (within-industry CES)   = %.1f\n", para.gamma)
@printf("    beta   (firm-level labor)      = %.1f\n", para.beta)
@printf("    varphi (aggregate Frisch)      = %.2f\n", para.varphi)
@printf("  Dimensions: %d countries, K=%d (单一行业), %d Chinese firms\n",
    para.N, para.K, para.I_total)
@printf("  Trade Deficit D: [%.4f, %.4f, %.4f]\n", para.D[1], para.D[2], para.D[3])

#=================================================================#
# Step 2: Load Baseline Primitives (含CSV贸易成本)
#=================================================================#
@printf("\n>>> Step 2: Loading Baseline Primitives ...\n")
prim = GE_SimulateData(para)

#=================================================================#
# Step 3: CALIBRATE phi^U and phi^R
#   (遵循LyX "外国在中国的销售额比例"公式)
#=================================================================#
@printf("\n>>> Step 3: Calibrating phi^U, phi^R ...\n")
@printf("  D = [%.4f, %.4f, %.4f]\n", para.D[1], para.D[2], para.D[3])
eq_base, check_base, phi_U_cal, phi_R_cal = GE_SolveCalibrate(para, prim)

@printf("\n>>> Calibration Results:\n")
@printf("  phi_U (calibrated): %.6f\n", phi_U_cal[1])
@printf("  phi_R (calibrated): %.6f\n", phi_R_cal[1])

#=================================================================#
# Step 4: Save Baseline Results to Output/基期输出/
#=================================================================#
output_dir = "/Users/HongCheng/Documents/1研究生/1论文/markdown/Output/基期输出/单产品单劳动力市场"
if !isdir(output_dir)
    mkpath(output_dir)
    @printf("\n>>> Created output directory: %s\n", output_dir)
end

# 保存基期均衡结果
output_file = joinpath(output_dir, "baseline_results_ProOli_LaborOli.mat")
matwrite(output_file, Dict(
    "eq_base" => eq_base,
    "check_base" => check_base,
    "phi_U_cal" => phi_U_cal,
    "phi_R_cal" => phi_R_cal,
    "para" => para,
    "prim" => prim,
))
@printf("\n>>> Baseline results saved to: %s\n", output_file)

# 同时单独保存标定后的phi (方便反事实文件快速加载)
phi_file = joinpath(output_dir, "calibrated_phi_ProOli_LaborOli.mat")
phi_U = phi_U_cal
phi_R = phi_R_cal
matwrite(phi_file, Dict("phi_U" => phi_U, "phi_R" => phi_R))
@printf("  Calibrated phi saved to: %s\n", phi_file)

#=================================================================#
# Step 5: 基期结果汇总
#=================================================================#
@printf("\n=============================================================\n")
@printf("  BASELINE EQUILIBRIUM RESULTS\n")
@printf("=============================================================\n")

# 各国汇总
@printf("\n  ---- Country-Level Summary ----\n")
@printf("  %-12s %10s %10s %10s %10s\n", "Country", "Wage", "Labor", "Income", "Price")
@printf("  %-12s %10.4f %10.2f %10.2f %10.4f\n",
    "China (H)", eq_base.W_H, eq_base.L_agg[1], eq_base.I_total[1], eq_base.P_agg[1])
@printf("  %-12s %10.4f %10.2f %10.2f %10.4f\n",
    "USA (U)", eq_base.W_U, eq_base.L_agg[2], eq_base.I_total[2], eq_base.P_agg[2])
@printf("  %-12s %10.4f %10.2f %10.2f %10.4f\n",
    "ROW (R)", eq_base.W_R, eq_base.L_agg[3], eq_base.I_total[3], eq_base.P_agg[3])

# 中国企业层面
@printf("\n  ---- Chinese Firm-Level Summary ----\n")
@printf("  Avg wage:         %.4f\n", mean(eq_base.w_H))
@printf("  Avg price:        %.4f\n", mean(eq_base.p_HH))
@printf("  Avg markup:       %.4f  (range: [%.4f, %.4f])\n",
    mean(eq_base.mu_HH), minimum(eq_base.mu_HH), maximum(eq_base.mu_HH))
@printf("  Avg markdown:     %.4f  (range: [%.4f, %.4f])\n",
    mean(eq_base.mu_H), minimum(eq_base.mu_H), maximum(eq_base.mu_H))
@printf("  Avg labor share:  %.6f\n", mean(eq_base.S_H))

# 贸易流向
@printf("\n  ---- Trade Flows ----\n")
china_exp_US = sum(eq_base.p_HU .* eq_base.c_HU)
china_exp_RW = sum(eq_base.p_HR .* eq_base.c_HR)
@printf("  China→USA exports:  %.2f\n", china_exp_US)
@printf("  China→ROW exports:  %.2f\n", china_exp_RW)
@printf("  China total exports: %.2f\n", china_exp_US + china_exp_RW)
@printf("  USA→China imports:  %.2f\n", eq_base.p_U_to[1] * eq_base.c_U_to[1])

#=================================================================#
# Solver Performance
#=================================================================#
@printf("\n=============================================================\n")
@printf("  SOLVER PERFORMANCE\n")
@printf("=============================================================\n")
@printf("  Baseline:  %d outer iters, %.2f sec\n", eq_base.outer_iter, eq_base.elapsed)
@printf("  Checks passed: %d  (max err = %.2e)\n", check_base.all_passed, check_base.max_error)
@printf("=============================================================\n")
