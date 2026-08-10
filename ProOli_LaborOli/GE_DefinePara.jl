#=================================================================#
# This is the function to define structural parameters
# Date: July 2026
# Author: Cheng Hong
# Model: Nested CES with Oligopolistic Competition (China)
#        and Monopolistic Competition (USA, ROW)
#
# 【修改】单一行业市场: K=1, 所有企业在同一产品市场竞争
# 【修改】单一劳动力市场: 所有企业在同一劳动力市场竞争
# 【修改】企业生产率来自工企数据 firm_productivity_all.csv
# 【修改】贸易赤字来自 Exiobase 实际数据 (除以10000)
#=================================================================#

using Random
using Statistics
using CSV, DataFrames
using MAT
using Printf

# ===================================================================
# Shared Type Definitions (used across all files)
# ===================================================================

"""
    Para: Structural parameters for the GE model
"""
Base.@kwdef mutable struct Para
    # Elasticities
    gamma::Float64          = 4.0
    theta::Float64          = 2.0
    alpha::Float64          = 2.0
    beta::Float64           = 3.0
    varphi::Float64         = 0.25

    # Dimensions
    N::Int                  = 3
    K::Int                  = 1
    n_firms::Int            = 200_000

    # Firm productivity data
    phi_H_csv::Vector{Float64}  = Float64[]
    I_total::Int            = 0
    I_k::Int                = 0
    firm2ind::Vector{Int}   = Int[]
    indStart::Int           = 1

    # Trade deficit
    deficit_raw::Vector{Float64} = Float64[]
    D_scale::Float64        = 0.0
    D::Vector{Float64}      = Float64[]

    # Numerical tolerances
    tol_outer::Float64      = 1e-7
    tol_middle::Float64     = 1e-7
    tol_inner::Float64      = 1e-8
    max_iter::Float64       = 1e10
    max_iter_outer::Int     = 100000
    max_iter_middle::Int    = 100000
    max_iter_inner::Int     = 5000

    # Damping factors
    damp_wage::Float64      = 0.40
    damp_price::Float64     = 0.50
    damp_agg::Float64       = 0.50

    # Exogenous parameters
    varphi_bar::Float64     = 1.0
    mu_markup_F::Float64    = 0.0
    mu_markdown_F::Float64  = 0.0
    chi_F::Float64          = 0.0
    S_UH::Float64           = 0.0
    S_RH::Float64           = 0.0

    # Market structure
    prod_mkt::String        = "oligopoly"
    labor_mkt::String       = "oligopoly"
end

"""
    Prim: Baseline primitives for the model
"""
Base.@kwdef mutable struct Prim
    phi_H::Vector{Float64}  = Float64[]
    phi_U::Vector{Float64}  = Float64[]
    phi_R::Vector{Float64}  = Float64[]
    d::Array{Float64,3}     = zeros(0,0,0)
    tau::Array{Float64,3}   = zeros(0,0,0)
    W0::Vector{Float64}     = Float64[]
    L0::Vector{Float64}     = Float64[]
    phi::Vector{Float64}    = Float64[]
end

"""
    Eq: Equilibrium results from GE_SolveModel
"""
Base.@kwdef mutable struct Eq
    W_agg::Vector{Float64}      = Float64[]
    L_agg::Vector{Float64}      = Float64[]
    w_H::Vector{Float64}        = Float64[]
    p_HH::Vector{Float64}       = Float64[]
    p_HU::Vector{Float64}       = Float64[]
    p_HR::Vector{Float64}       = Float64[]
    P_agg::Vector{Float64}      = Float64[]
    c_HH::Vector{Float64}       = Float64[]
    c_HU::Vector{Float64}       = Float64[]
    c_HR::Vector{Float64}       = Float64[]
    y_H::Vector{Float64}        = Float64[]
    Y_U::Float64                = 0.0
    Y_R::Float64                = 0.0
    Pi::Vector{Float64}         = Float64[]
    T::Vector{Float64}          = Float64[]
    I_total::Vector{Float64}    = Float64[]
    S_H::Vector{Float64}        = Float64[]
    S_HH::Union{Nothing,Vector{Float64}} = nothing
    eta_H::Vector{Float64}      = Float64[]
    eta_HH::Vector{Float64}     = Float64[]
    mu_H::Vector{Float64}       = Float64[]
    mu_HH::Vector{Float64}      = Float64[]
    W_H::Float64                = 0.0
    W_U::Float64                = 0.0
    W_R::Float64                = 0.0
    p_U_to::Vector{Float64}     = Float64[]
    p_R_to::Vector{Float64}     = Float64[]
    c_U_to::Vector{Float64}     = Float64[]
    c_R_to::Vector{Float64}     = Float64[]
    phi_U_input::Float64        = 0.0
    phi_R_input::Float64        = 0.0
    outer_iter::Int             = 0
    middle_iter::Int            = 0
    inner_iter::Int             = 0
    elapsed::Float64            = 0.0
end

"""
    Check: Market clearing verification results
"""
Base.@kwdef mutable struct Check
    all_passed::Bool            = false
    max_error::Float64          = 0.0
    checks::Vector{Float64}     = Float64[]
    check3firm::Vector{Float64} = Float64[]
    check3sector::Vector{Float64} = Float64[]
    check3S::Float64            = 0.0
end

# ===================================================================
# GE_DefinePara function
# ===================================================================

function GE_DefinePara()
    para = Para()

    #-----------------------------------------------------------------#
    # 1. Elasticity Parameters (Literature-Standard Values)
    #-----------------------------------------------------------------#
    # gamma: within-industry substitution elasticity
    #   Broda & Weinstein (2006, QJE): median around 3-4
    #   Hsieh & Klenow (2009, QJE): sigma = 3 for China/India
    para.gamma = 4.0       # within-industry CES elasticity

    # theta: across-industry substitution elasticity
    #   【单层模型不使用】Oberfield & Raval (2021, Econometrica): around 1.2-1.5
    para.theta = 2.0       # 【单层CES未使用】across-industry CES elasticity

    # alpha: across-location labor supply elasticity
    #   【单层模型不使用】Berger, Herkenhoff & Mongey (2022, Econometrica): ~1.5-2.5
    para.alpha = 2.0       # 【单层CES未使用】across-location labor supply elasticity

    # beta: within-location (firm-level) labor supply elasticity
    #   Lamadon, Mogstad & Setzler (2022, Econometrica): ~2.5-3.5
    #   Card, Heining & Kline (2013, QJE): firm-level ~3-5
    para.beta = 3.0        # within-location labor supply elasticity

    # varphi: aggregate labor supply elasticity (Frisch)
    #   Chetty et al. (2011, AER): Frisch ~0.5-1.5
    #   Macro literature: often 1 or 2
    para.varphi = 0.25     # aggregate labor supply elasticity (Frisch)

    #-----------------------------------------------------------------#
    # 2. Market Structure Dimensions
    #    【修改】单一行业市场: K=1, 所有企业在同一产品市场竞争
    #-----------------------------------------------------------------#
    para.N = 3    # countries: [1=China/H, 2=USA/U, 3=ROW/R]
    para.K = 1    # 【修改】单一大市场: 只有1个行业

    #-----------------------------------------------------------------#
    # 2a. Load Firm Productivity from 工企数据
    #     【修改】从CSV读取真实企业生产率替代随机生成
    #     n_firms 大于当前样本数，因此默认使用全部企业
    #-----------------------------------------------------------------#
    data_dir = "/Users/HongCheng/Documents/1研究生/1论文/markdown/数据/工企数据"
    csv_file = joinpath(data_dir, "firm_productivity_all.csv")

    # 当前CSV有154,973家企业；设为更大的上限以默认载入全样本。
    # 若以后CSV扩充超过该上限，可继续调大此值。
    para.n_firms = 200_000

    if isfile(csv_file)
        @printf("  [GE_DefinePara] 读取企业生产率: %s\n", csv_file)
        T_prod = CSV.read(csv_file, DataFrame)
        phi_all = T_prod.phi   # 所有企业的生产率
        n_total = length(phi_all)
        @printf("  [GE_DefinePara] CSV中共 %d 家企业\n", n_total)

        # 仅当用户显式把n_firms调小到样本数以下时才抽样
        if para.n_firms < n_total
            Random.seed!(2026)  # 可复现
            idx_sample = Random.randperm(n_total)[1:para.n_firms]
            para.phi_H_csv = phi_all[idx_sample]
            @printf("  [GE_DefinePara] 随机抽样 %d 家企业 (可修改 para.n_firms 调整)\n", para.n_firms)
        else
            para.phi_H_csv = phi_all
            para.n_firms = n_total
        end
        para.I_total = length(para.phi_H_csv)
        @printf("  [GE_DefinePara] 使用 %d 家企业生产率\n", para.I_total)
        @printf("  [GE_DefinePara] phi 范围: [%.6f, %.6f], 均值: %.6f\n",
            minimum(para.phi_H_csv), maximum(para.phi_H_csv), mean(para.phi_H_csv))
    else
        error("找不到企业生产率文件: $csv_file")
    end

    # Number of Chinese firms (单一行业)
    para.I_k = para.I_total   # 【修改】所有企业在同一行业

    # Firm-to-industry mapping (all firms in industry 1 since K=1)
    para.firm2ind = ones(Int, para.I_total)

    # Industry-to-first-firm index (for fast lookup)
    para.indStart = 1

    #-----------------------------------------------------------------#
    # 2b. Load Trade Matrix from ROW42 Aggregation
    #     从三国贸易矩阵计算贸易赤字及中国进口份额
    #-----------------------------------------------------------------#
    trade_mat_file = "/Users/HongCheng/Documents/1研究生/1论文/markdown/Output/trade_matrix_total_ROW42国.csv"

    if isfile(trade_mat_file)
        @printf("  [GE_DefinePara] 读取ROW42国贸易矩阵: %s\n", trade_mat_file)
        trade_table = CSV.read(trade_mat_file, DataFrame)
        expected_rows = ["China_origin", "USA_origin", "ROW_origin"]
        actual_rows = String.(trade_table[!, "Row"])
        actual_rows == expected_rows || error("ROW42国贸易矩阵行顺序必须为 China_origin, USA_origin, ROW_origin")
        trade_matrix = Matrix{Float64}(trade_table[:, ["China_dest", "USA_dest", "ROW_dest"]])
        all(isfinite, trade_matrix) && all(>=(0.0), trade_matrix) || error("ROW42国贸易矩阵必须为有限的非负数")

        # 赤字 = 进口 - 出口；不含国内销售（对角线）。
        domestic_sales = [trade_matrix[i, i] for i = 1:para.N]
        exports = vec(sum(trade_matrix, dims=2)) - domestic_sales
        imports = vec(sum(trade_matrix, dims=1)) - domestic_sales
        deficit_raw = imports - exports

        # 【修改】缩放赤字使其与单层CES模型规模一致
        #   原始数据单位: 百万欧元, 模型WL约为1-10量级
        #   先除以10000转换为"亿欧元", 再除以额外因子使 D/GDP ≈ 1-5%
        D_scale = 10000.0 * 10000.0  # 10000(百万→亿) × 100(匹配模型规模)
        para.deficit_raw = deficit_raw / D_scale
        para.D_scale = D_scale   # 保存缩放因子供参考

        @printf("  [GE_DefinePara] 原始赤字 (百万欧元): [%.1f, %.1f, %.1f]\n",
            deficit_raw[1], deficit_raw[2], deficit_raw[3])
        @printf("  [GE_DefinePara] 模型赤字 (除以%.0f): [%.4f, %.4f, %.4f]\n",
            D_scale, para.deficit_raw[1], para.deficit_raw[2], para.deficit_raw[3])

        # 中国市场中美国、ROW产品的CES销售份额。
        china_market_sales = sum(trade_matrix[:, 1])
        china_market_sales > 0 || error("中国市场总销售额必须为正")
        para.S_UH = trade_matrix[2, 1] / china_market_sales
        para.S_RH = trade_matrix[3, 1] / china_market_sales
        @printf("  [GE_DefinePara] 中国进口份额: S_UH=%.10f, S_RH=%.10f\n",
            para.S_UH, para.S_RH)
    else
        @warn("找不到贸易矩阵文件: $trade_mat_file, 使用零赤字")
        para.deficit_raw = zeros(para.N)
    end

    # Set default trade deficit (用于非autarky场景)
    # autarky场景中会在main文件中覆盖为0
    para.D = copy(para.deficit_raw)
    @printf("  [GE_DefinePara] 默认贸易赤字 D = [%.4f, %.4f, %.4f]\n",
        para.D[1], para.D[2], para.D[3])

    #-----------------------------------------------------------------#
    # 3. Numerical Parameters
    #-----------------------------------------------------------------#
    # 全样本下总量约为抽样模型的数百倍，需要更严格的相对固定点容差，
    # 才能保证绝对市场出清误差仍低于1e-3。
    para.tol_outer  = 1e-7
    para.tol_middle = 1e-7
    para.tol_inner  = 1e-8
    para.max_iter   = 1e10     # (保留兼容) maximum iterations per loop

    # 【单层CES优化】分层最大迭代数, 防止不收敛时无限循环
    para.max_iter_outer  = 2_000  # 外循环: 外国工资更新
    para.max_iter_middle = 5_000  # 中循环: 中国企业工资和价格
    para.max_iter_inner  = 5_000  # 内循环: 利润和关税收入 (仅6个聚合未知量)

    # Damping factors (for iterative updating)
    para.damp_wage = 0.40      # wage damping
    para.damp_price = 0.50     # price damping
    para.damp_agg   = 0.50     # aggregate variable damping

    #-----------------------------------------------------------------#
    # 4. Exogenous Parameters
    #-----------------------------------------------------------------#
    # Aggregate labor supply shifter (normalized to 1)
    para.varphi_bar = 1.0

    # Constant markup/markdown for foreign (monopolistic competition)
    para.mu_markup_F = para.gamma / (para.gamma - 1)     # gamma/(gamma-1)
    para.mu_markdown_F = para.beta / (para.beta + 1)     # beta/(beta+1)
    para.chi_F = para.mu_markup_F / para.mu_markdown_F   # distortion factor
    #-----------------------------------------------------------------#
    # 5. China Market Structure (for counterfactual experiments)
    #-----------------------------------------------------------------#
    para.prod_mkt  = "oligopoly"    # Chinese product market structure
    para.labor_mkt = "oligopoly"    # Chinese labor market structure

    return para
end
