#=================================================================#
# Market Structure + Autarky: 9 combinations
#   Product market:  oligopoly | mono_comp | perfect
#   Labor market:    oligopoly | mono_comp | perfect
#   Counterfactual: China autarky (D=0) for each market structure
#
# 【修改】从基期输出加载phi, 不重复标定
#=================================================================#

cd(@__DIR__)

ENV["GKSwstype"] = "100"  # GR无窗口文件输出，避免命令行环境启动Qt

using Printf
using Random
using MAT
using XLSX
using Statistics
using Plots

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
@printf("  Market Structure x Autarky: 3x3 = 9 combinations\n")
@printf("  Counterfactual: China cut off from all trade (d -> 1e10)\n")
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
# Step 2: Build Autarky Shock
#=================================================================#
shock = Dict{Symbol,Any}()
shock[:d_hat] = ones(3, 1, 3)
for o = 1:3
    for dd = 1:3
        if o == dd; continue; end
        if o == 1 || dd == 1; shock[:d_hat][o, :, dd] .= 1e10; end
    end
end

# 所有组合共用同一份数据，只切换市场结构；避免重复读取15.5万行CSV。
para_template = GE_DefinePara()
prim_template = GE_SimulateData(para_template)
prim_template.phi_U = [phi_U_cal[1]]
prim_template.phi_R = [phi_R_cal[1]]
eq_open_warm = Ref{Union{Nothing,Eq}}(nothing)

#=================================================================#
# Step 3: 3x3 Market Structure Grid
#=================================================================#
for ip = 1:nP
for il = 1:nL
    @printf(">>> Combo %d/9: Product=%s, Labor=%s\n",
        (ip-1)*nL+il, prod_list[ip], labor_list[il])

    para = deepcopy(para_template)
    para.prod_mkt  = prod_list[ip]
    para.labor_mkt = labor_list[il]

    prim = deepcopy(prim_template)

    # ---- Open Trade Baseline (实际赤字) ----
    @printf("    【Open trade】实际赤字 D=[%.3f,%.3f,%.3f]\n", para.D[1], para.D[2], para.D[3])
    eq_open, check_open = GE_SolveModel(para, prim, nothing, 0, false; initial_eq=eq_open_warm[])
    check_open.all_passed || error("开放均衡 $(prod_list[ip])-$(labor_list[il]) 检查失败: max error=$(check_open.max_error)")
    eq_open_warm[] = eq_open

    # ---- Autarky (D=0) ----
    para_aut = deepcopy(para)
    para_aut.D = zeros(para.N)
    @printf("    【Autarky】D=[0, 0, 0]\n")
    eq_aut, check_aut = GE_SolveModel(para_aut, prim, shock, 1, false; initial_eq=eq_open)
    check_aut.all_passed || error("自给自足均衡 $(prod_list[ip])-$(labor_list[il]) 检查失败: max error=$(check_aut.max_error)")

    # ---- Welfare ----
    vb = para.varphi_bar; vp = para.varphi
    U_open = eq_open.I_total ./ eq_open.P_agg .- vb^(1/vp) .* eq_open.L_agg.^(1+1/vp) ./ (1+1/vp)
    U_aut = eq_aut.I_total ./ eq_aut.P_agg .- vb^(1/vp) .* eq_aut.L_agg.^(1+1/vp) ./ (1+1/vp)
    welf_chg = (U_aut ./ U_open .- 1) * 100

    # ---- Collect results ----
    r = Dict{String,Any}()
    r["prod_mkt"] = prod_list[ip]
    r["labor_mkt"] = labor_list[il]
    r["markup_open"]   = mean(eq_open.mu_HH)
    r["markdown_open"] = mean(eq_open.mu_H)
    r["markup_aut"]    = mean(eq_aut.mu_HH)
    r["markdown_aut"]  = mean(eq_aut.mu_H)
    r["welfare_chg"]   = welf_chg[1]
    r["real_inc_chg"]  = ((eq_aut.I_total[1]/eq_aut.P_agg[1])/(eq_open.I_total[1]/eq_open.P_agg[1])-1)*100
    r["price_chg"] = (eq_aut.P_agg[1]/eq_open.P_agg[1] - 1)*100
    r["wage_chg"]  = (eq_aut.W_agg[1]/eq_open.W_agg[1] - 1)*100
    r["labor_chg"] = (eq_aut.L_agg[1]/eq_open.L_agg[1] - 1)*100

    r["WL_open"] = eq_open.W_agg[1] * eq_open.L_agg[1]
    r["WL_aut"]  = eq_aut.W_agg[1] * eq_aut.L_agg[1]
    r["WL_chg"]  = (r["WL_aut"]/r["WL_open"] - 1)*100
    r["Pi_open"] = eq_open.Pi[1]
    r["Pi_aut"]  = eq_aut.Pi[1]
    r["Pi_chg"]  = (r["Pi_aut"]/max(abs(r["Pi_open"]),1e-8) - 1)*100
    r["T_open"]  = eq_open.T[1]
    r["T_aut"]   = eq_aut.T[1]
    r["T_chg"]   = (r["T_aut"]/max(abs(r["T_open"]),1e-8) - 1)*100
    r["I_open"]  = eq_open.I_total[1]
    r["I_aut"]   = eq_aut.I_total[1]
    r["I_chg"]   = (r["I_aut"]/r["I_open"] - 1)*100

    # Firm-level data for scatter plots
    r["phi_H"]             = prim.phi_H
    r["markup_open_vec"]   = eq_open.mu_HH
    r["markup_aut_vec"]    = eq_aut.mu_HH
    r["markdown_open_vec"] = eq_open.mu_H
    r["markdown_aut_vec"]  = eq_aut.mu_H

    results[ip, il] = r

    @printf("  open: WL=%.2f Pi=%.2f I=%.2f | aut: WL=%.2f Pi=%.2f I=%.2f | mkup %.4f->%.4f\n",
        r["WL_open"], r["Pi_open"], r["I_open"], r["WL_aut"], r["Pi_aut"], r["I_aut"],
        r["markup_open"], r["markup_aut"])
end
end

elapsed = time() - tic_total
@printf("\nTotal time: %.1f sec\n\n", elapsed)

## ========== PRINT SUMMARY TABLE ==========
@printf("==========================================================================================================================\n")
@printf("  AUTARKY vs OPEN TRADE by Market Structure (China only)\n")
@printf("==========================================================================================================================\n")
@printf("%-12s %-12s | %8s | %8s %8s | %8s %8s %8s %8s %8s %8s | %8s %8s\n",
    "Product","Labor","Welfare","mkup(open)","mkup(aut)",
    "RealInc","Labor","WL","Pi","T","I","T_open","T_aut")
sep12 = repeat("-", 12); sep10 = repeat("-", 10); sep18 = repeat("-", 18); sep40 = repeat("-", 40)
@printf("%-12s %-12s-|%s|%s|%s|%s|\n", sep12, sep12, sep10, sep18, sep40, sep18)

for ip = 1:nP
for il = 1:nL
    r = results[ip, il]
    @printf("%-12s %-12s | %+7.2f%% | %7.4f %7.4f | %+7.2f%% %+7.2f%% %+7.2f%% %+7.2f%% %+7.2f%% %+7.2f%% | %7.3f %7.3f\n",
        prod_label[ip], labor_label[il],
        r["welfare_chg"], r["markup_open"], r["markup_aut"],
        r["real_inc_chg"], r["labor_chg"], r["WL_chg"], r["Pi_chg"], r["T_chg"], r["I_chg"],
        r["T_open"], r["T_aut"])
end
@printf("%-12s-%-12s-|%s|%s|%s|%s|\n", sep12, sep12, sep10, sep18, sep40, sep18)
end
@printf("==========================================================================================================================\n")

## ========== EXPORT TO EXCEL ==========
out_dir = "/Users/HongCheng/Documents/1研究生/1论文/markdown/Output/counterfactual/单产品单劳动力市场"
if !isdir(out_dir); mkpath(out_dir); end

using DataFrames
T_data = DataFrame()
for ip = 1:nP
for il = 1:nL
    r = results[ip, il]
    push!(T_data, (
        Product          = r["prod_mkt"],
        Labor            = r["labor_mkt"],
        CN_Welfare_Chg   = r["welfare_chg"],
        CN_RealInc_Chg   = r["real_inc_chg"],
        CN_Labor_Chg     = r["labor_chg"],
        CN_Price_Chg     = r["price_chg"],
        CN_Wage_Chg      = r["wage_chg"],
        markup_open      = r["markup_open"],
        markup_aut       = r["markup_aut"],
        markdown_open    = r["markdown_open"],
        markdown_aut     = r["markdown_aut"],
        WL_open          = r["WL_open"],
        WL_aut           = r["WL_aut"],
        WL_chg           = r["WL_chg"],
        Pi_open          = r["Pi_open"],
        Pi_aut           = r["Pi_aut"],
        Pi_chg           = r["Pi_chg"],
        T_open           = r["T_open"],
        T_aut            = r["T_aut"],
        T_chg            = r["T_chg"],
        I_open           = r["I_open"],
        I_aut            = r["I_aut"],
        I_chg            = r["I_chg"],
    ))
end
end

out_file = joinpath(out_dir, "ProOli_LaborOli.xlsx")
sheet_name = "market_structure_autarky_result"
if isfile(out_file)
    XLSX.openxlsx(out_file, mode="rw") do xf
        sheet = sheet_name in XLSX.sheetnames(xf) ? xf[sheet_name] : XLSX.addsheet!(xf, sheet_name)
        XLSX.writetable!(sheet, T_data)
    end
else
    XLSX.writetable(out_file, sheet_name => T_data; overwrite=true)
end
@printf("\nResults exported to: %s\n", out_file)

## ========== MARKUP/MARKDOWN SCATTER PLOTS ==========
## 设计思路：K=1单市场中markup/markdown的跨企业差异极小（~千分之一），
## autarky-vs-trade散点图必然挤成一团。改用 log(phi_H) 做x轴（生产率跨9个数量级），
## 双色叠加 trade(蓝) vs autarky(红) 散点，自然铺开同时看清微小偏移。
##
## 【刻度显示】每个子图独立构建（各自设好 xticks/yticks），再组合成 layout。
## 避免 ticks! 在 layout 子图上的 GR backend 兼容问题。
graph_dir = "/Users/HongCheng/Documents/1研究生/1论文/markdown/Output/graph/单产品单劳动力市场"
if !isdir(graph_dir); mkpath(graph_dir); end

# 散点绘制参数（15万+企业，需要小标记+高透明度）
msize  = 1.5
malph  = 0.25
scol_trade = :steelblue
scol_aut   = :coral
tickfs     = 7

# ---- 遍历9个组合确定log(phi)的公共x轴范围 ----
phi_all = Float64[]
for ip = 1:nP, il = 1:nL
    append!(phi_all, results[ip, il]["phi_H"])
end
x_min = log(minimum(phi_all))
x_max = log(maximum(phi_all))

# x轴公共刻度
x_tv = round.(range(x_min, stop=x_max, length=6), digits=1)
x_tl = [@sprintf("%.1f", t) for t in x_tv]

# 辅助函数：为指定 market structure 构建一个独立的 scatter 子图
function build_subplot(r, xmin, xmax, x_tv, x_tl, ykey_open, ykey_aut,
                       ylabel_str, title_str, sc_trade, sc_aut; is_delta=false)
    log_phi = log.(r["phi_H"])
    y_open  = r[ykey_open]
    y_aut   = r[ykey_aut]

    # 确定 y 轴范围
    y_hi = max(maximum(y_open), maximum(y_aut))
    y_lo = min(minimum(y_open), minimum(y_aut))
    yr   = y_hi - y_lo
    pad  = max(yr * 0.3, 1e-5)
    y_lo, y_hi = y_lo - pad, y_hi + pad

    # 先画 Trade（蓝色），再画 Autarky（红色）
    p = scatter(log_phi, y_open,
        markercolor=sc_trade, markersize=msize, markerstrokewidth=0,
        alpha=malph, label="", legend=false,
        xlims=(xmin, xmax), ylims=(y_lo, y_hi),
        xticks=(x_tv, x_tl),   # 独立设置 x 轴刻度
        xlabel="log(Productivity)", ylabel=ylabel_str,
        title=title_str, framestyle=:box, tickfontsize=tickfs)

    scatter!(p, log_phi, y_aut,
        markercolor=sc_aut, markersize=msize, markerstrokewidth=0,
        alpha=malph, label="")

    # y 轴刻度：自适应小数位数
    yd = if yr < 1e-4; 7 elseif yr < 0.01; 6 elseif yr < 0.1; 5 else 4 end
    y_tv = range(y_lo, stop=y_hi, length=6)
    y_tl = [@sprintf("%.*f", yd, t) for t in y_tv]
    plot!(p, yticks=(y_tv, y_tl))

    if is_delta
        hline!(p, [0.0], linestyle=:dash, color=:black, linewidth=0.8)
    end
    return p
end

# ===================================================================
# Figure 1: Productivity vs Markup
# ===================================================================
subs1 = []
for ip = 1:nP, il = 1:nL
    r = results[ip, il]
    sub = build_subplot(r, x_min, x_max, x_tv, x_tl,
        "markup_open_vec", "markup_aut_vec",
        "Markup", "$(prod_label[ip]) × $(labor_label[il])",
        scol_trade, scol_aut)
    push!(subs1, sub)
end
p1 = plot(subs1..., layout=(nP, nL), size=(1600, 1300),
    plot_title="Markup vs Firm Productivity: Trade (blue) vs Autarky (red)",
    plot_titlefontsize=13, plot_titlefontweight=:bold)
savefig(p1, joinpath(graph_dir, "markup_phi_scatter_ProOli_LaborOli.png"))
@printf("Markup vs Productivity scatter saved to: %s\n",
    joinpath(graph_dir, "markup_phi_scatter_ProOli_LaborOli.png"))

# ===================================================================
# Figure 2: Productivity vs Markdown
# ===================================================================
subs2 = []
for ip = 1:nP, il = 1:nL
    r = results[ip, il]
    sub = build_subplot(r, x_min, x_max, x_tv, x_tl,
        "markdown_open_vec", "markdown_aut_vec",
        "Markdown", "$(prod_label[ip]) × $(labor_label[il])",
        scol_trade, scol_aut)
    push!(subs2, sub)
end
p2 = plot(subs2..., layout=(nP, nL), size=(1600, 1300),
    plot_title="Markdown vs Firm Productivity: Trade (blue) vs Autarky (red)",
    plot_titlefontsize=13, plot_titlefontweight=:bold)
savefig(p2, joinpath(graph_dir, "markdown_phi_scatter_ProOli_LaborOli.png"))
@printf("Markdown vs Productivity scatter saved to: %s\n",
    joinpath(graph_dir, "markdown_phi_scatter_ProOli_LaborOli.png"))

# ===================================================================
# Figure 3: Delta Markup vs Productivity
# ===================================================================
subs3 = []
for ip = 1:nP, il = 1:nL
    r = results[ip, il]
    # 对于 delta 图，用 r["markup_aut_vec"] .- r["markup_open_vec"]
    # 但 build_subplot 分别画两条线，这里需要单条线 —— 手写更简单
    log_phi = log.(r["phi_H"])
    d_markup = r["markup_aut_vec"] .- r["markup_open_vec"]
    y_hi = maximum(d_markup); y_lo = minimum(d_markup)
    yr = y_hi - y_lo; pad = max(yr * 0.3, 1e-6)
    y_lo, y_hi = y_lo - pad, y_hi + pad

    sub = scatter(log_phi, d_markup,
        markercolor=:darkblue, markersize=msize, markerstrokewidth=0,
        alpha=malph, label="", legend=false,
        xlims=(x_min, x_max), ylims=(y_lo, y_hi),
        xticks=(x_tv, x_tl),
        xlabel="log(Productivity)", ylabel="Δ Markup",
        title="$(prod_label[ip]) × $(labor_label[il])",
        framestyle=:box, tickfontsize=tickfs)
    hline!(sub, [0.0], linestyle=:dash, color=:black, linewidth=0.8)
    yd = if yr < 1e-4; 7 elseif yr < 0.01; 6 elseif yr < 0.1; 5 else 4 end
    y_tv = range(y_lo, stop=y_hi, length=6)
    y_tl = [@sprintf("%.2e", t) for t in y_tv]
    plot!(sub, yticks=(y_tv, y_tl))
    push!(subs3, sub)
end
p3 = plot(subs3..., layout=(nP, nL), size=(1600, 1300),
    plot_title="ΔMarkup vs Productivity: autarky − trade",
    plot_titlefontsize=13, plot_titlefontweight=:bold)
savefig(p3, joinpath(graph_dir, "delta_markup_phi_ProOli_LaborOli.png"))
@printf("ΔMarkup vs Productivity scatter saved to: %s\n",
    joinpath(graph_dir, "delta_markup_phi_ProOli_LaborOli.png"))

# ===================================================================
# Figure 4: Delta Markdown vs Productivity
# ===================================================================
subs4 = []
for ip = 1:nP, il = 1:nL
    r = results[ip, il]
    log_phi = log.(r["phi_H"])
    d_markdown = r["markdown_aut_vec"] .- r["markdown_open_vec"]
    y_hi = maximum(d_markdown); y_lo = minimum(d_markdown)
    yr = y_hi - y_lo; pad = max(yr * 0.3, 1e-6)
    y_lo, y_hi = y_lo - pad, y_hi + pad

    sub = scatter(log_phi, d_markdown,
        markercolor=:darkred, markersize=msize, markerstrokewidth=0,
        alpha=malph, label="", legend=false,
        xlims=(x_min, x_max), ylims=(y_lo, y_hi),
        xticks=(x_tv, x_tl),
        xlabel="log(Productivity)", ylabel="Δ Markdown",
        title="$(prod_label[ip]) × $(labor_label[il])",
        framestyle=:box, tickfontsize=tickfs)
    hline!(sub, [0.0], linestyle=:dash, color=:black, linewidth=0.8)
    yd = if yr < 1e-4; 7 elseif yr < 0.01; 6 elseif yr < 0.1; 5 else 4 end
    y_tv = range(y_lo, stop=y_hi, length=6)
    y_tl = [@sprintf("%.2e", t) for t in y_tv]
    plot!(sub, yticks=(y_tv, y_tl))
    push!(subs4, sub)
end
p4 = plot(subs4..., layout=(nP, nL), size=(1600, 1300),
    plot_title="ΔMarkdown vs Productivity: autarky − trade",
    plot_titlefontsize=13, plot_titlefontweight=:bold)
savefig(p4, joinpath(graph_dir, "delta_markdown_phi_ProOli_LaborOli.png"))
@printf("ΔMarkdown vs Productivity scatter saved to: %s\n",
    joinpath(graph_dir, "delta_markdown_phi_ProOli_LaborOli.png"))

@printf("\nAll scatter plots exported to: %s\n", graph_dir)
