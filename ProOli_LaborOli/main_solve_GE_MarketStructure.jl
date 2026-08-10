#=================================================================#
# Market Structure Counterfactual: 9 combinations
#   Product market:  oligopoly | mono_comp | perfect
#   Labor market:    oligopoly | mono_comp | perfect
#
# 【修改】从基期输出加载phi, 不重复标定
#=================================================================#

cd(@__DIR__)

using Printf
using Random
using MAT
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
@printf("  Market Structure Experiments: 3x3 = 9 combinations\n")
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
# Step 2: Solve Baseline (Oligopoly-Oligopoly, mode=0)
#=================================================================#
para0 = GE_DefinePara()
para0.prod_mkt  = "oligopoly"
para0.labor_mkt = "oligopoly"
@printf("实际贸易赤字 D: [%.4f, %.4f, %.4f]\n", para0.D[1], para0.D[2], para0.D[3])

Random.seed!(2026)
prim0 = GE_SimulateData(para0)
prim0.phi_U = [phi_U_cal[1]]; prim0.phi_R = [phi_R_cal[1]]

eq_base, check_base = GE_SolveModel(para0, prim0, nothing, 0, true)
check_base.all_passed || error("市场结构基准均衡检查失败: max error=$(check_base.max_error)")

#=================================================================#
# Step 3: 3x3 Market Structure Grid
#=================================================================#
for ip = 1:nP
for il = 1:nL
    @printf(">>> Combo %d/9: Product=%s, Labor=%s\n",
        (ip-1)*nL+il, prod_list[ip], labor_list[il])

    para = deepcopy(para0)
    para.prod_mkt  = prod_list[ip]
    para.labor_mkt = labor_list[il]

    prim = deepcopy(prim0)

    # Solve (mode=0: no shock, just different market structure)
    eq_cf_i, check_cf_i = GE_SolveModel(para, prim, nothing, 0, false; initial_eq=eq_base)
    check_cf_i.all_passed || error("市场结构组合 $(prod_list[ip])-$(labor_list[il]) 检查失败: max error=$(check_cf_i.max_error)")

    # Welfare
    vb = para0.varphi_bar; vp = para0.varphi
    U_base = eq_base.I_total ./ eq_base.P_agg .- vb^(1/vp) .* eq_base.L_agg.^(1+1/vp) ./ (1+1/vp)
    U_cf   = eq_cf_i.I_total ./ eq_cf_i.P_agg .- vb^(1/vp) .* eq_cf_i.L_agg.^(1+1/vp) ./ (1+1/vp)
    welf_chg = (U_cf ./ U_base .- 1) * 100

    # Collect results
    r = Dict{String,Any}()
    r["prod_mkt"] = prod_list[ip]
    r["labor_mkt"] = labor_list[il]
    r["W_agg_base"] = eq_base.W_agg
    r["L_agg_base"] = eq_base.L_agg
    r["markup_cf"]   = mean(eq_cf_i.mu_HH)
    r["markdown_cf"] = mean(eq_cf_i.mu_H)
    r["welfare"] = welf_chg
    r["real_inc"] = ((eq_cf_i.I_total./eq_cf_i.P_agg)./(eq_base.I_total./eq_base.P_agg).-1)*100
    r["price_chg"] = (eq_cf_i.P_agg./eq_base.P_agg .- 1)*100
    r["wage_chg"] = (eq_cf_i.W_agg./eq_base.W_agg .- 1)*100
    r["labor_chg"] = (eq_cf_i.L_agg./eq_base.L_agg .- 1)*100
    r["exports_base"] = sum(eq_base.p_HU.*eq_base.c_HU) + sum(eq_base.p_HR.*eq_base.c_HR)
    r["exports_cf"]   = sum(eq_cf_i.p_HU.*eq_cf_i.c_HU) + sum(eq_cf_i.p_HR.*eq_cf_i.c_HR)
    r["export_chg"] = (r["exports_cf"]/r["exports_base"] - 1)*100

    r["WL_base"]  = eq_base.W_agg[1] * eq_base.L_agg[1]
    r["Pi_base"]  = eq_base.Pi[1]
    r["T_base"]   = eq_base.T[1]
    r["WL_cf"]    = eq_cf_i.W_agg[1] * eq_cf_i.L_agg[1]
    r["Pi_cf"]    = eq_cf_i.Pi[1]
    r["T_cf"]     = eq_cf_i.T[1]
    r["WL_chg"]   = (r["WL_cf"]/r["WL_base"] - 1)*100
    r["Pi_chg"]   = (r["Pi_cf"]/max(abs(r["Pi_base"]),1e-8) - 1)*100
    r["T_chg"]    = (r["T_cf"]/max(abs(r["T_base"]),1e-8) - 1)*100
    r["I_base"]   = eq_base.I_total[1]
    r["I_cf"]     = eq_cf_i.I_total[1]
    r["I_chg"]    = (r["I_cf"]/r["I_base"] - 1)*100

    results[ip, il] = r

    @printf("  CN: W=%.3f Pi=%.3f T=%.3f I=%.3f | markup=%.4f mkdn=%.4f\n",
        r["WL_cf"], r["Pi_cf"], r["T_cf"], r["I_cf"], r["markup_cf"], r["markdown_cf"])
end
end

elapsed = time() - tic_total
@printf("\nTotal time: %.1f sec\n\n", elapsed)

## ========== PRINT SUMMARY TABLE ==========
@printf("========================================================================================================================================\n")
@printf("  MARKET STRUCTURE RESULTS: Welfare, Employment & Income Decomposition (China)\n")
@printf("========================================================================================================================================\n")
@printf("%-12s %-12s | %8s %8s %8s | %8s %8s | %8s %8s %8s | %8s %8s %8s %8s\n",
    "Product","Labor","CN Welf","US Welf","ROW Welf","markup","markdown",
    "RealInc","CN Emp","US Emp",
    "WL","Pi","T","I_total")
sep12 = repeat("-", 12); sep27 = repeat("-", 27); sep18 = repeat("-", 18); sep26 = repeat("-", 26); sep32 = repeat("-", 32)
@printf("%-12s %-12s-|%s|%s|%s|%s|\n", sep12, sep12, sep27, sep18, sep26, sep32)

for ip = 1:nP
for il = 1:nL
    r = results[ip, il]
    @printf("%-12s %-12s | %+7.2f%% %+7.2f%% %+7.2f%% | %7.4f %7.4f | %+7.2f%% %+7.2f%% %+7.2f%% | %+7.2f%% %+7.2f%% %+7.2f%% %+7.2f%%\n",
        prod_label[ip], labor_label[il],
        r["welfare"][1], r["welfare"][2], r["welfare"][3],
        r["markup_cf"], r["markdown_cf"],
        r["real_inc"][1], r["labor_chg"][1], r["labor_chg"][2],
        r["WL_chg"], r["Pi_chg"], r["T_chg"], r["I_chg"])
end
@printf("%-12s-%-12s-|%s|%s|%s|%s|\n", sep12, sep12, sep27, sep18, sep26, sep32)
end
@printf("========================================================================================================================================\n")

## ========== EXPORT TO EXCEL ==========
out_dir = "/Users/HongCheng/Documents/1研究生/1论文/markdown/Output/counterfactual/单产品单劳动力市场"
if !isdir(out_dir); mkpath(out_dir); end

varNames = ["Product","Labor",
    "CN_Welfare","US_Welfare","ROW_Welfare",
    "CN_RealInc","CN_Inc", "CN_Labor",
    "markup","markdown",
    "WL_base","WL_cf","WL_chg",
    "Pi_base","Pi_cf","Pi_chg",
    "T_base","T_cf","T_chg"]
nCols = length(varNames)
nRows = nP * nL

# Build DataFrame for export
using DataFrames
T_data = DataFrame()
for ip = 1:nP
for il = 1:nL
    r = results[ip, il]
    push!(T_data, (
        Product   = r["prod_mkt"],
        Labor     = r["labor_mkt"],
        CN_Welfare = r["welfare"][1],
        US_Welfare = r["welfare"][2],
        ROW_Welfare = r["welfare"][3],
        CN_RealInc = r["real_inc"][1],
        CN_Inc     = r["I_chg"],
        CN_Labor   = r["labor_chg"][1],
        markup     = r["markup_cf"],
        markdown   = r["markdown_cf"],
        WL_base    = r["WL_base"],
        WL_cf      = r["WL_cf"],
        WL_chg     = r["WL_chg"],
        Pi_base    = r["Pi_base"],
        Pi_cf      = r["Pi_cf"],
        Pi_chg     = r["Pi_chg"],
        T_base     = r["T_base"],
        T_cf       = r["T_cf"],
        T_chg      = r["T_chg"],
    ))
end
end

out_file = joinpath(out_dir, "ProOli_LaborOli.xlsx")
sheet_name = "market_structure_results"
if isfile(out_file)
    XLSX.openxlsx(out_file, mode="rw") do xf
        sheet = sheet_name in XLSX.sheetnames(xf) ? xf[sheet_name] : XLSX.addsheet!(xf, sheet_name)
        XLSX.writetable!(sheet, T_data)
    end
else
    XLSX.writetable(out_file, sheet_name => T_data; overwrite=true)
end
@printf("\nResults exported to: %s\n", out_file)
