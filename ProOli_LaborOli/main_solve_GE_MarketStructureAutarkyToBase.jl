#=================================================================#
# Market Structure + Autarky: 9 combinations (vs fixed baseline)
#   Baseline: Oligopoly-Oligopoly, open trade (实际赤字)
#   Counterfactual: each market structure, China autarky (D=0)
#
# 【修改】从基期输出加载phi, 不重复标定
#=================================================================#

cd(@__DIR__)

using Printf
using Random
using JLD2
using XLSX
using Statistics

# Include dependencies
include("GE_DefinePara.jl")
include("GE_SimulateData.jl")
include("GE_CheckResult.jl")
include("GE_SolveModel.jl")

prod_list = ["oligopoly", "mono_comp", "perfect"]
labor_list = ["oligopoly", "mono_comp", "perfect"]
prod_label = ["Oligopoly", "Mono.Comp", "Perfect"]
labor_label = ["Oligopoly", "Mono.Comp", "Perfect"]

nP = length(prod_list); nL = length(labor_list)
results = Matrix{Any}(undef, nP, nL)

@printf("=============================================================\n")
@printf("  Market Structure x Autarky vs Fixed Baseline\n")
@printf("  Baseline: Oligopoly-Oligopoly, open trade (实际赤字)\n")
@printf("  【从基期加载phi, 不重复标定】\n")
@printf("=============================================================\n\n")

tic_total = time()

#=================================================================#
# Step 1: Load Calibrated phi from Baseline Output
#=================================================================#
phi_file = "/Users/HongCheng/Documents/1研究生/1论文/markdown/Output/基期输出/单产品单劳动力市场/calibrated_phi_ProOli_LaborOli.mat"
if !isfile(phi_file)
    error("基期phi文件不存在: $(phi_file)。请先运行 main_solve_GE.jl。")
end
phi_data = MAT.matread(phi_file)
phi_U_cal = phi_data["phi_U"]
phi_R_cal = phi_data["phi_R"]
@printf("Loaded phi_U=%.6f, phi_R=%.6f\n\n", phi_U_cal[1], phi_R_cal[1])

#=================================================================#
# Step 2: Solve Baseline (Oligopoly-Oligopoly, open trade)
#=================================================================#
para0 = GE_DefinePara()
para0.prod_mkt  = "oligopoly"
para0.labor_mkt = "oligopoly"
@printf("实际贸易赤字 D: [%.4f, %.4f, %.4f]\n", para0.D[1], para0.D[2], para0.D[3])

Random.seed!(2026)
prim0 = GE_SimulateData(para0)
prim0.phi_U = [phi_U_cal[1]]; prim0.phi_R = [phi_R_cal[1]]

eq_base, check_base = GE_SolveModel(para0, prim0, nothing, 0, true)
check_base.all_passed || error("固定开放基准均衡检查失败: max error=$(check_base.max_error)")

vb = para0.varphi_bar; vp = para0.varphi
U_base = eq_base.I_total ./ eq_base.P_agg .- vb^(1/vp) .* eq_base.L_agg.^(1+1/vp) ./ (1+1/vp)
WL_base = eq_base.W_agg[1] * eq_base.L_agg[1]
Pi_base = eq_base.Pi[1]
T_base  = eq_base.T[1]
I_base  = eq_base.I_total[1]
mkup_base = mean(eq_base.mu_HH)

@printf("Baseline: WL=%.3f Pi=%.3f T=%.3f I=%.3f markup=%.4f\n\n",
    WL_base, Pi_base, T_base, I_base, mkup_base)

#=================================================================#
# Step 3: Build Autarky Shock
#=================================================================#
shock = Dict{Symbol,Any}()
shock[:d_hat] = ones(3, 1, 3)
for o = 1:3
    for dd = 1:3
        if o == dd; continue; end
        if o == 1 || dd == 1; shock[:d_hat][o, :, dd] .= 1e10; end
    end
end

#=================================================================#
# Step 4: 3x3 Grid (Autarky for each market structure)
#=================================================================#
for ip = 1:nP
for il = 1:nL
    @printf(">>> Combo %d/9: Product=%s, Labor=%s\n",
        (ip-1)*nL+il, prod_list[ip], labor_list[il])

    para = deepcopy(para0)
    para.prod_mkt  = prod_list[ip]
    para.labor_mkt = labor_list[il]
    para.D = zeros(para.N)   # Autarky: D=0

    prim = deepcopy(prim0)

    @printf("    【Autarky】D=[0, 0, 0]\n")
    eq_aut, check_aut = GE_SolveModel(para, prim, shock, 1, false; initial_eq=eq_base)
    check_aut.all_passed || error("自给自足组合 $(prod_list[ip])-$(labor_list[il]) 检查失败: max error=$(check_aut.max_error)")

    U_aut = eq_aut.I_total ./ eq_aut.P_agg .- vb^(1/vp) .* eq_aut.L_agg.^(1+1/vp) ./ (1+1/vp)

    r = Dict{String,Any}()
    r["prod_mkt"] = prod_list[ip]
    r["labor_mkt"] = labor_list[il]
    r["welfare"]   = (U_aut[1]/U_base[1] - 1)*100
    r["real_inc"]  = (eq_aut.I_total[1]/eq_aut.P_agg[1])/(eq_base.I_total[1]/eq_base.P_agg[1]) - 1
    r["price_chg"] = eq_aut.P_agg[1]/eq_base.P_agg[1] - 1
    r["wage_chg"]  = eq_aut.W_agg[1]/eq_base.W_agg[1] - 1
    r["labor_chg"] = eq_aut.L_agg[1]/eq_base.L_agg[1] - 1
    r["markup_aut"]   = mean(eq_aut.mu_HH)
    r["markdown_aut"] = mean(eq_aut.mu_H)
    r["WL_aut"] = eq_aut.W_agg[1] * eq_aut.L_agg[1]
    r["Pi_aut"] = eq_aut.Pi[1]
    r["T_aut"]  = eq_aut.T[1]
    r["I_aut"]  = eq_aut.I_total[1]
    r["WL_chg"] = (r["WL_aut"]/WL_base - 1)*100
    r["Pi_chg"] = (r["Pi_aut"]/max(abs(Pi_base),1e-8) - 1)*100
    r["T_chg"]  = (r["T_aut"]/max(abs(T_base),1e-8) - 1)*100
    r["I_chg"]  = (r["I_aut"]/I_base - 1)*100

    results[ip, il] = r

    @printf("  aut: WL=%.2f Pi=%.2f I=%.2f | markup=%.4f | Δwelf=%+.2f%%\n",
        r["WL_aut"], r["Pi_aut"], r["I_aut"], r["markup_aut"], r["welfare"])
end
end

elapsed = time() - tic_total
@printf("\nTotal time: %.1f sec\n\n", elapsed)

## ========== SUMMARY TABLE ==========
@printf("====================================================================================================================\n")
@printf("  AUTARKY vs BASELINE (Oligopoly-Oligopoly, open trade) - China only\n")
@printf("====================================================================================================================\n")
@printf("%-12s %-12s | %8s | %8s | %8s %8s %8s %8s | %8s\n",
    "Product","Labor","Welfare","markup","RealInc","Labor","WL","Pi","I")
sep12 = repeat("-", 12); sep10 = repeat("-", 10); sep34 = repeat("-", 34)
@printf("%-12s %-12s-|%s|%s|%s|%s|\n", sep12, sep12, sep10, sep10, sep34, sep10)

for ip = 1:nP
for il = 1:nL
    r = results[ip, il]
    @printf("%-12s %-12s | %+7.2f%% | %7.4f | %+7.2f%% %+7.2f%% %+7.2f%% %+7.2f%% | %+7.2f%%\n",
        prod_label[ip], labor_label[il],
        r["welfare"], r["markup_aut"],
        r["real_inc"]*100, r["labor_chg"]*100, r["WL_chg"], r["Pi_chg"], r["I_chg"])
end
@printf("%-12s-%-12s-|%s|%s|%s|%s|\n", sep12, sep12, sep10, sep10, sep34, sep10)
end
@printf("====================================================================================================================\n")

## ========== EXPORT TO EXCEL ==========
out_dir = "/Users/HongCheng/Documents/1研究生/1论文/markdown/Output/counterfactual/单产品单劳动力市场"
if !isdir(out_dir); mkpath(out_dir); end

using DataFrames
T_data = DataFrame()
for ip = 1:nP
for il = 1:nL
    r = results[ip, il]
    push!(T_data, (
        Product       = r["prod_mkt"],
        Labor         = r["labor_mkt"],
        CN_Welfare    = r["welfare"],
        CN_RealInc    = r["real_inc"]*100,
        CN_Labor      = r["labor_chg"]*100,
        CN_Price      = r["price_chg"]*100,
        CN_Wage       = r["wage_chg"]*100,
        markup_aut    = r["markup_aut"],
        markdown_aut  = r["markdown_aut"],
        WL_aut        = r["WL_aut"],
        Pi_aut        = r["Pi_aut"],
        T_aut         = r["T_aut"],
        I_aut         = r["I_aut"],
        WL_chg        = r["WL_chg"],
        Pi_chg        = r["Pi_chg"],
        T_chg         = r["T_chg"],
        I_chg         = r["I_chg"],
    ))
end
end

out_file = joinpath(out_dir, "ProOli_LaborOli.xlsx")
sheet_name = "market_structure_autarky_vs_bas"
if isfile(out_file)
    XLSX.openxlsx(out_file, mode="rw") do xf
        sheet = sheet_name in XLSX.sheetnames(xf) ? xf[sheet_name] : XLSX.addsheet!(xf, sheet_name)
        XLSX.writetable!(sheet, T_data)
    end
else
    XLSX.writetable(out_file, sheet_name => T_data; overwrite=true)
end
@printf("\nResults exported to: %s\n", out_file)
