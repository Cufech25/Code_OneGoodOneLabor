#=================================================================##
# China Productivity Counterfactual
#   Baseline: Product-market oligopoly + labor-market oligopoly
#   Shock: multiply every Chinese firm's productivity by 100
#   Foreign productivity remains fixed at the calibrated baseline value
#=================================================================##

cd(@__DIR__)

using Printf
using Random
using MAT
using Statistics
using DataFrames
using XLSX

include("GE_DefinePara.jl")
include("GE_SimulateData.jl")
include("GE_CheckResult.jl")
include("GE_SolveModel.jl")

const PRODUCTIVITY_FACTOR = 100.0
const PHI_FILE = "/Users/HongCheng/Documents/1研究生/1论文/markdown/Output/基期输出/单产品单劳动力市场/calibrated_phi_ProOli_LaborOli.mat"
const OUTPUT_FILE = "/Users/HongCheng/Documents/1研究生/1论文/markdown/Output/counterfactual/单产品单劳动力市场/ProOli_LaborOli.xlsx"
const SHEET_NAME = "productivity_100x"

@printf("=============================================================\n")
@printf("  China Productivity Counterfactual: phi_H x %.0f\n", PRODUCTIVITY_FACTOR)
@printf("  Baseline: Product Oligopoly + Labor Oligopoly\n")
@printf("=============================================================\n\n")

isfile(PHI_FILE) || error("基期校准生产率文件不存在: $(PHI_FILE)。请先运行 main_solve_GE.jl。")
phi_data = MAT.matread(PHI_FILE)
phi_U_cal = phi_data["phi_U"]
phi_R_cal = phi_data["phi_R"]
@printf("Loaded calibrated foreign productivity: phi_U=%.6f, phi_R=%.6f\n",
    phi_U_cal[1], phi_R_cal[1])

# Baseline primitives and equilibrium.
para = GE_DefinePara()
para.prod_mkt = "oligopoly"
para.labor_mkt = "oligopoly"

Random.seed!(2026)
prim_base = GE_SimulateData(para)
prim_base.phi_U = [phi_U_cal[1]]
prim_base.phi_R = [phi_R_cal[1]]

@printf("\n>>> Solving ProOli_LaborOli baseline ...\n")
eq_base, check_base = GE_SolveModel(para, prim_base, nothing, 0, true)
check_base.all_passed || error("基准均衡检查失败: max error=$(check_base.max_error)")

# Productivity counterfactual. Only Chinese firm productivity changes.
prim_cf = deepcopy(prim_base)
prim_cf.phi_H .*= PRODUCTIVITY_FACTOR
prim_cf.phi[1:para.I_total] .= prim_cf.phi_H
ratio_check = prim_cf.phi_H ./ prim_base.phi_H
maximum(abs.(ratio_check .- PRODUCTIVITY_FACTOR)) < 1e-12 ||
    error("中国企业生产率冲击未正确施加")

@printf("\n>>> Solving productivity counterfactual (all phi_H x %.0f) ...\n", PRODUCTIVITY_FACTOR)
eq_cf, check_cf = GE_SolveModel(para, prim_cf, nothing, 1, true; initial_eq=eq_base)
check_cf.all_passed || error("生产率反事实均衡检查失败: max error=$(check_cf.max_error)")

# Welfare and summary statistics.
vb = para.varphi_bar
vp = para.varphi
U_base = eq_base.I_total ./ eq_base.P_agg .-
         vb^(1 / vp) .* eq_base.L_agg.^(1 + 1 / vp) ./ (1 + 1 / vp)
U_cf = eq_cf.I_total ./ eq_cf.P_agg .-
       vb^(1 / vp) .* eq_cf.L_agg.^(1 + 1 / vp) ./ (1 + 1 / vp)

pct_change(cf, base) = abs(base) > 1e-12 ? (cf / base - 1) * 100 : NaN

T_data = DataFrame(
    Metric=String[],
    Country=String[],
    Baseline=Float64[],
    Counterfactual=Float64[],
    ChangePercent=Float64[],
    Unit=String[],
)

function add_result!(metric, country, base, cf, unit)
    push!(T_data, (
        Metric=metric,
        Country=country,
        Baseline=Float64(base),
        Counterfactual=Float64(cf),
        ChangePercent=pct_change(cf, base),
        Unit=unit,
    ))
end

country_names = ["China", "USA", "ROW"]
for n = 1:para.N
    add_result!("Welfare", country_names[n], U_base[n], U_cf[n], "level")
    add_result!("Real income", country_names[n],
        eq_base.I_total[n] / eq_base.P_agg[n],
        eq_cf.I_total[n] / eq_cf.P_agg[n], "real units")
    add_result!("Aggregate wage", country_names[n], eq_base.W_agg[n], eq_cf.W_agg[n], "numeraire units")
    add_result!("Aggregate labor", country_names[n], eq_base.L_agg[n], eq_cf.L_agg[n], "labor units")
    add_result!("Price index", country_names[n], eq_base.P_agg[n], eq_cf.P_agg[n], "price units")
    add_result!("Nominal income", country_names[n], eq_base.I_total[n], eq_cf.I_total[n], "numeraire units")
    add_result!("Profit", country_names[n], eq_base.Pi[n], eq_cf.Pi[n], "numeraire units")
    add_result!("Tariff revenue", country_names[n], eq_base.T[n], eq_cf.T[n], "numeraire units")
end

add_result!("Average firm productivity", "China", mean(prim_base.phi_H), mean(prim_cf.phi_H), "productivity")
add_result!("Average firm wage", "China", mean(eq_base.w_H), mean(eq_cf.w_H), "numeraire units")
add_result!("Average domestic price", "China", mean(eq_base.p_HH), mean(eq_cf.p_HH), "price units")
add_result!("Average domestic markup", "China", mean(eq_base.mu_HH), mean(eq_cf.mu_HH), "ratio")
add_result!("Average labor markdown", "China", mean(eq_base.mu_H), mean(eq_cf.mu_H), "ratio")
add_result!("Total physical output", "China", sum(eq_base.y_H), sum(eq_cf.y_H), "quantity")
add_result!("Domestic sales value", "China", sum(eq_base.p_HH .* eq_base.c_HH), sum(eq_cf.p_HH .* eq_cf.c_HH), "numeraire units")
add_result!("Exports to USA", "China", sum(eq_base.p_HU .* eq_base.c_HU), sum(eq_cf.p_HU .* eq_cf.c_HU), "numeraire units")
add_result!("Exports to ROW", "China", sum(eq_base.p_HR .* eq_base.c_HR), sum(eq_cf.p_HR .* eq_cf.c_HR), "numeraire units")
add_result!("Imports from USA", "China", eq_base.p_U_to[1] * eq_base.c_U_to[1], eq_cf.p_U_to[1] * eq_cf.c_U_to[1], "numeraire units")
add_result!("Imports from ROW", "China", eq_base.p_R_to[1] * eq_base.c_R_to[1], eq_cf.p_R_to[1] * eq_cf.c_R_to[1], "numeraire units")

all(isfinite, T_data.Baseline) || error("基准结果中存在非有限值")
all(isfinite, T_data.Counterfactual) || error("反事实结果中存在非有限值")

@printf("\n=============================================================\n")
@printf("  PRODUCTIVITY COUNTERFACTUAL RESULTS\n")
@printf("=============================================================\n")
@printf("  China welfare:       %+.4f%%\n", pct_change(U_cf[1], U_base[1]))
@printf("  China real income:   %+.4f%%\n", pct_change(eq_cf.I_total[1] / eq_cf.P_agg[1], eq_base.I_total[1] / eq_base.P_agg[1]))
@printf("  China price index:   %+.4f%%\n", pct_change(eq_cf.P_agg[1], eq_base.P_agg[1]))
@printf("  China wage:          %+.4f%%\n", pct_change(eq_cf.W_agg[1], eq_base.W_agg[1]))
@printf("  China labor:         %+.4f%%\n", pct_change(eq_cf.L_agg[1], eq_base.L_agg[1]))
@printf("  China output:        %+.4f%%\n", pct_change(sum(eq_cf.y_H), sum(eq_base.y_H)))
@printf("  Avg markup:          %.6f -> %.6f\n", mean(eq_base.mu_HH), mean(eq_cf.mu_HH))
@printf("  Avg markdown:        %.6f -> %.6f\n", mean(eq_base.mu_H), mean(eq_cf.mu_H))
@printf("  Max clearing error:  baseline=%.2e, counterfactual=%.2e\n",
    check_base.max_error, check_cf.max_error)

# Append or refresh one dedicated sheet in the existing combined workbook.
mkpath(dirname(OUTPUT_FILE))
function format_productivity_sheet!(sheet)
    XLSX.setColumnWidth(sheet, "A"; width=28)
    XLSX.setColumnWidth(sheet, "B"; width=12)
    XLSX.setColumnWidth(sheet, "C:D"; width=18)
    XLSX.setColumnWidth(sheet, "E"; width=16)
    XLSX.setColumnWidth(sheet, "F"; width=18)
    XLSX.setFormat(sheet, "C2:D36"; format="#,##0.000000")
    XLSX.setFormat(sheet, "E2:E36"; format="#,##0.0000")
end

if isfile(OUTPUT_FILE)
    XLSX.openxlsx(OUTPUT_FILE, mode="rw") do xf
        sheet = SHEET_NAME in XLSX.sheetnames(xf) ? xf[SHEET_NAME] : XLSX.addsheet!(xf, SHEET_NAME)
        XLSX.writetable!(sheet, T_data)
        format_productivity_sheet!(sheet)
    end
else
    XLSX.writetable(OUTPUT_FILE, SHEET_NAME => T_data; overwrite=true)
    XLSX.openxlsx(OUTPUT_FILE, mode="rw") do xf
        format_productivity_sheet!(xf[SHEET_NAME])
    end
end

@printf("\nResults exported to: %s [%s]\n", OUTPUT_FILE, SHEET_NAME)
@printf("=============================================================\n")
