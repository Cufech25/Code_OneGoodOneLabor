#=================================================================#
# Core Fixed-Point Solver for the GE Model
#   Bertrand Oligopoly (China) + Monopolistic Competition (USA, ROW)
#
# 【K=1 单市场简化版】所有国内企业在同一产品市场和劳动力市场
#   无行业区分，删除accumarray和firm_k索引等冗余计算
#
# Solver structure:
#   OUTER  loop: {W^U, W^R}  (外国工资)
#   MIDDLE loop: {w^H_i, p^{H,H}_i}  (中国企业工资和价格)
#   INNER  loop: {Π^n, T^n}  (利润和关税收入)
#
# Date: July 2026
# Author: Cheng Hong
#=================================================================#

using Printf

function GE_SolveModel(para::Para, prim::Prim, shock=nothing, mode::Int=0,
                       verbose::Bool=true; initial_eq::Union{Nothing,Eq}=nothing)
    #=================================================================#
    # 0. Unpack Parameters and Primitives (K=1: 所有变量为标量)
    #=================================================================#
    N       = para.N
    I_total = para.I_total

    gamma   = para.gamma
    beta    = para.beta
    varphi  = para.varphi
    varphi_bar = para.varphi_bar

    tol_outer  = para.tol_outer
    tol_middle = para.tol_middle
    tol_inner  = para.tol_inner
    damp_w     = para.damp_wage
    damp_p     = para.damp_price
    damp_agg   = para.damp_agg

    max_iter_outer  = para.max_iter_outer
    max_iter_middle = para.max_iter_middle
    max_iter_inner  = para.max_iter_inner

    chi_F      = para.chi_F
    prod_mkt   = para.prod_mkt
    labor_mkt  = para.labor_mkt

    # Sync foreign market structure
    mu_markup_F   = para.mu_markup_F
    mu_markdown_F = para.mu_markdown_F
    if prod_mkt == "perfect"
        mu_markup_F = 1.0
    end
    if labor_mkt == "perfect"
        mu_markdown_F = 1.0
    end
    chi_F = mu_markup_F / mu_markdown_F

    phi_H = prim.phi_H
    phi_U = prim.phi_U[1]    # K=1: 标量
    phi_R = prim.phi_R[1]    # K=1: 标量

    # Apply counterfactual shock
    if mode == 1 && shock !== nothing
        if haskey(shock, :tau_hat)
            prim.tau = prim.tau .* shock[:tau_hat]
        end
        if haskey(shock, :d_hat)
            prim.d = prim.d .* shock[:d_hat]
        end
        if verbose
            @printf(">>> Counterfactual shock applied.\n")
        end
    end

    d   = prim.d
    tau = prim.tau
    D   = para.D

    #=================================================================#
    # 【K=1简化】预提取贸易成本为标量
    #   d(o,d) = d(o,1,d): 从origin o 到 destination d 的冰山成本
    #   tau(o,d) = tau(o,1,d): 关税因子
    #=================================================================#
    # 中国出口贸易成本 (标量)
    d_HU   = d[1, 1, 2]     # China→USA 冰山成本
    d_HR   = d[1, 1, 3]     # China→ROW 冰山成本
    tau_HU = tau[1, 1, 2]   # China→USA 关税因子
    tau_HR = tau[1, 1, 3]   # China→ROW 关税因子

    # 外国贸易成本矩阵 [N_origin, N_dest] 标量
    d_U_to = [d[2,1,1], d[2,1,2], d[2,1,3]]    # USA→[H, U, R]
    d_R_to = [d[3,1,1], d[3,1,2], d[3,1,3]]    # ROW→[H, U, R]
    tau_U_to = [tau[2,1,1], tau[2,1,2], tau[2,1,3]]
    tau_R_to = [tau[3,1,1], tau[3,1,2], tau[3,1,3]]

    #=================================================================#
    # 1. Outer Loop: Initialize Guesses
    #=================================================================#
    W_min_CN = max(1.0, max(-D[1], 0.0)^(1/(1+varphi)))
    W_min_US = max(1.0, max(-D[2], 0.0)^(1/(1+varphi)))
    W_min_RW = max(1.0, max(-D[3], 0.0)^(1/(1+varphi)))

    # 以ROW工资为计价物：固定ROW工资为1，其他工资相对给出。
    # 校准相邻步骤可复用上一轮均衡；冷启动仍使用原有猜测。
    warm_start = initial_eq !== nothing &&
                 length(initial_eq.w_H) == I_total &&
                 all(isfinite, initial_eq.w_H) &&
                 length(initial_eq.W_agg) == N
    W_R = 1.0
    W_U = warm_start ? max(initial_eq.W_U, 1e-6) : max(W_min_US, 1.0) * 1.5
    W_H = warm_start ? max(initial_eq.W_H, 1e-6) : max(W_min_CN, 1.0) * 1.5

    # 【K=1简化】W_agg = [W_H; W_U; W_R] 直接等于各国工资
    W_agg = [W_H; W_U; W_R]   # [N,1]
    # 总劳动供给由实际工资决定。冷启动时以 P=1 初始化；随后每轮均使用
    # 当前价格指数更新，因此不会将初始名义尺度带入均衡。
    P_agg = warm_start && length(initial_eq.P_agg) == N &&
            all(isfinite, initial_eq.P_agg) && all(>(0.0), initial_eq.P_agg) ?
            copy(initial_eq.P_agg) : ones(N)
    L_agg = (1 / varphi_bar) .* (W_agg ./ max.(P_agg, 1e-12)) .^ varphi

    # 中国企业初始工资: 均匀分布
    # 冷启动时将企业工资正规化，使CES聚合工资恰好等于W_H；否则同一个
    # 1.5企业工资猜测会让总工资随企业数机械膨胀。
    w_init = W_H / I_total ^ (1 / (1 + beta))
    w_H = warm_start ? copy(initial_eq.w_H) : fill(w_init, I_total)

    # p_HH 从FOC推导的初始值
    p_HH = warm_start && length(initial_eq.p_HH) == I_total && all(isfinite, initial_eq.p_HH) ?
           copy(initial_eq.p_HH) :
           (gamma / (gamma - 1)) .* (w_H ./ phi_H) .* ((beta + 1) / beta)

    Pi = warm_start && length(initial_eq.Pi) == N ? copy(initial_eq.Pi) : zeros(N)
    T  = warm_start && length(initial_eq.T) == N ? copy(initial_eq.T) : zeros(N)

    # Pre-initialize variables assigned inside loops (Julia while-loop scoping)
    c_HH = zeros(I_total)
    c_HU = zeros(I_total)
    c_HR = zeros(I_total)
    c_U_to = zeros(N)
    c_R_to = zeros(N)
    y_H = zeros(I_total)
    p_HU = zeros(I_total)
    p_HR = zeros(I_total)
    p_U_to = zeros(N)
    p_R_to = zeros(N)
    S_H = zeros(I_total)
    S_HH = zeros(I_total)
    eta_H = zeros(I_total)
    eta_HH = zeros(I_total)
    mu_H = zeros(I_total)
    mu_HH = zeros(I_total)
    Y_U = 0.0
    Y_R = 0.0

    # 大样本求解所需的工作向量只分配一次。
    w_H_old = similar(w_H)
    w_H_new = similar(w_H)
    p_HH_old = similar(p_HH)
    p_HH_new = similar(p_HH)
    mc_firm = similar(w_H)
    p_HH_neg = similar(w_H)
    p_HU_neg = similar(w_H)
    p_HR_neg = similar(w_H)

    if prod_mkt == "mono_comp"
        S_HH = Float64[]
        fill!(eta_HH, gamma)
        fill!(mu_HH, gamma / (gamma - 1))
    elseif prod_mkt == "perfect"
        S_HH = Float64[]
        fill!(eta_HH, 1e10)
        fill!(mu_HH, 1.0)
    end

    # 出口垄断竞争markup
    mu_markup_exp = gamma / (gamma - 1)

    outer_err  = 1.0
    outer_iter = 0
    residual_H_prev = 0.0
    relax_H = 10.0
    middle_iter = 0
    inner_iter = 0

    if verbose
        @printf("\n========== Single-Market K=1 Solver (Simplified) ==========\n")
        @printf("  gamma=%.1f, beta=%.1f, %d Chinese firms\n", gamma, beta, I_total)
        @printf("  Initial: W_H=%.4f, W_U=%.4f, W_R=%.4f\n", W_H, W_U, W_R)
        if mode == 0
            @printf("  Mode: BASELINE (phi from prim)\n")
        else
            @printf("  Mode: COUNTERFACTUAL (phi fixed)\n")
        end
    end
    t_start = time()

    tol_outer_s  = tol_outer
    tol_middle_s = tol_middle
    tol_inner_s  = tol_inner

    # Pre-allocate frequently used vectors
    I_total_f = Float64(I_total)
    one_minus_gamma = 1 - gamma
    one_plus_beta = 1 + beta
    gamma_minus_one = gamma - 1
    fast_gamma4 = gamma == 4.0
    fast_beta3 = beta == 3.0

    #=================================================================#
    # OUTER LOOP: 更新外国工资 {W_U, W_R}
    #=================================================================#
    while outer_err > tol_outer_s && outer_iter < max_iter_outer
        outer_iter += 1

        W_U_old = W_U
        W_R_old = W_R
        W_H_outer_old = W_H

        #-------------------------------------------------------------#
        # 1a. Aggregate Labor Supply
        #     L_agg(n) = (1/φ̄) * [W_agg(n) / P_agg(n)]^φ
        #-------------------------------------------------------------#
        W_agg = [W_H; W_U; W_R]
        L_agg = (1 / varphi_bar) .* (W_agg ./ max.(P_agg, 1e-12)) .^ varphi
        P_agg_outer_old = copy(P_agg)

        #-------------------------------------------------------------#
        # 1b. Foreign Firm Prices (K=1: 标量计算)
        #     p_foreign(o,d) = tau(o,d) * d(o,d) * chi_F * W_o / phi_o
        #-------------------------------------------------------------#
        mc_U = W_U / phi_U    # USA边际成本
        mc_R = W_R / phi_R    # ROW边际成本

        # 外国价格: p_foreign(origin, destination)
        p_U_to = tau_U_to .* d_U_to .* chi_F .* mc_U    # USA→[H,U,R]
        p_R_to = tau_R_to .* d_R_to .* chi_F .* mc_R    # ROW→[H,U,R]

        # 寡头产品市场每个外层首轮份额使用当前企业价格和新的外国价格
        # 重建中国价格指数，避免跨循环作用域丢失或沿用过期价格。
        if prod_mkt == "oligopoly"
            if fast_gamma4
                P_HH_init = 0.0
                @inbounds @simd for price in p_HH
                    inv_price = 1 / price
                    P_HH_init += inv_price * inv_price * inv_price
                end
            else
                P_HH_init = sum(x -> x ^ one_minus_gamma, p_HH)
            end
            P_CN = (P_HH_init + p_U_to[1]^one_minus_gamma +
                    p_R_to[1]^one_minus_gamma) ^ (1 / one_minus_gamma)
        end

        #-------------------------------------------------------------#
        # MIDDLE LOOP: 中国企业变量 {w_H, p_HH}
        #-------------------------------------------------------------#
        middle_err  = 1.0
        middle_iter = 0
        middle_err_prev = Inf
        inner_err  = 1.0
        inner_iter = 0

        while middle_err > tol_middle_s && middle_iter < max_iter_middle
            middle_iter += 1

            copyto!(w_H_old, w_H)
            copyto!(p_HH_old, p_HH)


            #---------------------------------------------------------#
            # 2a. China Aggregate Wage (K=1: 直接CES聚合)
            #     W_H = [Σ_i w_i^{1+β}]^{1/(1+β)}
            #---------------------------------------------------------#
            if fast_beta3
                wage_power_sum = 0.0
                @inbounds @simd for x in w_H
                    x2 = x * x
                    wage_power_sum += x2 * x2
                end
                W_H = sqrt(sqrt(wage_power_sum))
            else
                W_H = sum(x -> x ^ one_plus_beta, w_H) ^ (1 / one_plus_beta)
            end

            if isnan(W_H) || isinf(W_H)
                @warn("GE_SolveModel: W_H NaN/Inf at middle $middle_iter, outer $outer_iter")
                W_H = 1.0
            end

            #---------------------------------------------------------#
            # 2b. Firm-Level Labor Market Variables (K=1: 所有企业同一市场)
            #     S^H_i = (w_i / W_H)^{1+β}
            #     η^H_i = β * (1 - S^H_i)  单层CES
            #---------------------------------------------------------#
            inv_W_H = 1 / max(W_H, 1e-8)
            if fast_beta3
                @. S_H = ((w_H * inv_W_H) * (w_H * inv_W_H)) ^ 2
            else
                @. S_H = (w_H * inv_W_H) ^ one_plus_beta
            end

            if labor_mkt == "oligopoly"
                @. eta_H = max(beta * (1 - S_H), 0.001)
                @. mu_H = eta_H / (eta_H + 1)
            elseif labor_mkt == "mono_comp"
                fill!(eta_H, beta)
                fill!(mu_H, beta / (beta + 1))
            elseif labor_mkt == "perfect"
                fill!(eta_H, 1e10)
                fill!(mu_H, 1.0)
            else
                error("Unknown labor_mkt: $labor_mkt")
            end

            #---------------------------------------------------------#
            # 2c. Chinese Firm Domestic Market Shares and Markup
            #     S^{H,H}_i = (p_HH_i / P_CN)^{1-γ}
            #     η^{H,H}_i = γ * (1 - S^{H,H}_i)  单层CES
            #---------------------------------------------------------#
            if prod_mkt == "oligopoly"
                # 价格是中层固定点的独立猜测变量。先以当前猜测价格
                # 构造价格指数和市场份额，再由联合 FOC 计算价格目标值。
                if fast_gamma4
                    P_HH_sum = 0.0
                    @inbounds @simd for price in p_HH
                        inv_price = 1 / price
                        P_HH_sum += inv_price * inv_price * inv_price
                    end
                else
                    P_HH_sum = sum(x -> x ^ one_minus_gamma, p_HH)
                end
                P_CN = (P_HH_sum + p_U_to[1]^one_minus_gamma +
                        p_R_to[1]^one_minus_gamma) ^ (1 / one_minus_gamma)
                inv_P_CN = 1 / P_CN
                @. S_HH = (p_HH * inv_P_CN) ^ one_minus_gamma
                @. eta_HH = max(gamma * (1 - S_HH), 1.001)
                @. mu_HH = eta_HH / (eta_HH - 1)
            elseif prod_mkt == "mono_comp"
                # 常数弹性和markup已在循环外填充
            elseif prod_mkt == "perfect"
                # 完全竞争价格参数已在循环外填充
            else
                error("Unknown prod_mkt: $prod_mkt")
            end
            @. p_HH_new = w_H * (1 + eta_H) /
                           (phi_H * eta_H * max(1 - 1 / eta_HH, 1e-8))

            #---------------------------------------------------------#
            # 2d. Chinese Firm Export Prices
            #     p^{H,n}_i = tau * d * (μ_exp / μ^H_i) * (w_i / φ_i)
            #---------------------------------------------------------#
            @. mc_firm = w_H / phi_H
            @. p_HU = tau_HU * d_HU * (mu_markup_exp / mu_H) * mc_firm
            @. p_HR = tau_HR * d_HR * (mu_markup_exp / mu_H) * mc_firm

            #---------------------------------------------------------#
            # 2e. CES价格指数 (K=1: 标量聚合)
            #     P(d) = [Σ_sources p_source(d)^{1-γ}]^{1/(1-γ)}
            #---------------------------------------------------------#
            # 中国国内价格: CES聚合 [标量]
            if fast_gamma4
                sum_HH = 0.0; sum_HU = 0.0; sum_HR = 0.0
                @inbounds @simd for i in eachindex(p_HH)
                    inv_HH = 1 / p_HH[i]
                    inv_HU = 1 / p_HU[i]
                    inv_HR = 1 / p_HR[i]
                    sum_HH += inv_HH * inv_HH * inv_HH
                    sum_HU += inv_HU * inv_HU * inv_HU
                    sum_HR += inv_HR * inv_HR * inv_HR
                end
                P_HH_agg = cbrt(1 / sum_HH)
                P_HU_agg = cbrt(1 / sum_HU)
                P_HR_agg = cbrt(1 / sum_HR)
            else
                P_HH_agg = sum(x -> x ^ one_minus_gamma, p_HH) ^ (1 / one_minus_gamma)
                P_HU_agg = sum(x -> x ^ one_minus_gamma, p_HU) ^ (1 / one_minus_gamma)
                P_HR_agg = sum(x -> x ^ one_minus_gamma, p_HR) ^ (1 / one_minus_gamma)
            end

            # 各国价格指数 P(n): 综合所有来源的价格
            P_CN = (P_HH_agg^one_minus_gamma + p_U_to[1]^one_minus_gamma + p_R_to[1]^one_minus_gamma) ^ (1/one_minus_gamma)
            P_US = (P_HU_agg^one_minus_gamma + p_U_to[2]^one_minus_gamma + p_R_to[2]^one_minus_gamma) ^ (1/one_minus_gamma)
            P_RW = (P_HR_agg^one_minus_gamma + p_U_to[3]^one_minus_gamma + p_R_to[3]^one_minus_gamma) ^ (1/one_minus_gamma)
            P_agg = [P_CN; P_US; P_RW]

            # 当前中层工资和价格共同决定总劳动供给；更新后进入收入—需求
            # 固定点和企业工资反推，保证劳动市场对实际工资作出响应。
            W_agg = [W_H; W_U; W_R]
            L_agg = (1 / varphi_bar) .* (W_agg ./ max.(P_agg, 1e-12)) .^ varphi

            #---------------------------------------------------------#
            # INNER LOOP: 利润Π^n和关税收入T^n
            #---------------------------------------------------------#
            inner_err  = 1.0
            inner_iter = 0

            # Pre-compute values invariant within inner loop
            P_agg_pow = P_agg .^ gamma_minus_one
            P_CN_pow  = P_CN ^ gamma_minus_one
            P_US_pow  = P_US ^ gamma_minus_one
            P_RW_pow  = P_RW ^ gamma_minus_one
            if fast_gamma4
                @. p_HH_neg = inv((p_HH * p_HH) * (p_HH * p_HH))
                @. p_HU_neg = inv((p_HU * p_HU) * (p_HU * p_HU))
                @. p_HR_neg = inv((p_HR * p_HR) * (p_HR * p_HR))
            else
                @. p_HH_neg = p_HH ^ (-gamma)
                @. p_HU_neg = p_HU ^ (-gamma)
                @. p_HR_neg = p_HR ^ (-gamma)
            end
            p_U_neg  = p_U_to .^ (-gamma)
            p_R_neg  = p_R_to .^ (-gamma)

            # Pre-compute tariff revenue rates (fixed within inner loop)
            tariff_rate_U = (tau_U_to .- 1) ./ tau_U_to
            tariff_rate_R = (tau_R_to .- 1) ./ tau_R_to
            tau_HU_rate = (tau_HU - 1) / tau_HU
            tau_HR_rate = (tau_HR - 1) / tau_HR
            inv_tau_U = 1 ./ tau_U_to
            inv_tau_R = 1 ./ tau_R_to
            inv_tau_HU = 1 / tau_HU
            inv_tau_HR = 1 / tau_HR

            Pi_new = zeros(N)
            T_new  = zeros(N)
            I_inc  = zeros(N)

            # 企业需求对目的国收入是线性的。先汇总利润、工资成本和关税
            # 系数，使利润—关税固定点每次只更新6个聚合未知量；固定点收敛后
            # 再生成企业层需求。该变换与逐企业重复求和完全等价。
            rev_HH_sum = 0.0; rev_HU_sum = 0.0; rev_HR_sum = 0.0
            wl_HH_sum = 0.0; wl_HU_sum = 0.0; wl_HR_sum = 0.0
            @inbounds @simd for i in eachindex(w_H)
                rev_HH_sum += p_HH[i] * p_HH_neg[i]
                rev_HU_sum += p_HU[i] * p_HU_neg[i]
                rev_HR_sum += p_HR[i] * p_HR_neg[i]
                wl_HH_sum += mc_firm[i] * p_HH_neg[i]
                wl_HU_sum += mc_firm[i] * p_HU_neg[i]
                wl_HR_sum += mc_firm[i] * p_HR_neg[i]
            end
            rev_H_coef = [rev_HH_sum * P_CN_pow,
                          rev_HU_sum * P_US_pow * inv_tau_HU,
                          rev_HR_sum * P_RW_pow * inv_tau_HR]
            wl_H_coef = [wl_HH_sum * P_CN_pow,
                         d_HU * wl_HU_sum * P_US_pow,
                         d_HR * wl_HR_sum * P_RW_pow]
            profit_H_coef = rev_H_coef .- wl_H_coef

            demand_U_coef = p_U_neg .* P_agg_pow
            demand_R_coef = p_R_neg .* P_agg_pow
            profit_U_coef = (p_U_to .* inv_tau_U .- (W_U / phi_U) .* d_U_to) .* demand_U_coef
            profit_R_coef = (p_R_to .* inv_tau_R .- (W_R / phi_R) .* d_R_to) .* demand_R_coef
            tariff_coef = tariff_rate_U .* p_U_to .* demand_U_coef .+
                          tariff_rate_R .* p_R_to .* demand_R_coef
            tariff_coef[2] += tau_HU_rate * rev_HU_sum * P_US_pow
            tariff_coef[3] += tau_HR_rate * rev_HR_sum * P_RW_pow

            while inner_err > tol_inner_s && inner_iter < max_iter_inner
                inner_iter += 1
                Pi_old = Pi; T_old = T   # reference assignment (Pi,T reassigned below)

                # Total Income: I = W*L + Π + T + D
                I_inc .= max.(W_agg .* L_agg .+ Pi .+ T .+ D, 1e-8)

                # 与原逐企业计算相同的利润和关税收入固定点
                Pi_new[1] = sum(profit_H_coef .* I_inc)
                Pi_new[2] = sum(profit_U_coef .* I_inc)
                Pi_new[3] = sum(profit_R_coef .* I_inc)
                T_new .= tariff_coef .* I_inc

                # Convergence + damping
                inner_err = max(maximum(abs.(Pi_new .- Pi_old)), maximum(abs.(T_new .- T_old)))
                Pi .= (1 - damp_agg) .* Pi_old .+ damp_agg .* Pi_new
                T  .= (1 - damp_agg) .* T_old  .+ damp_agg .* T_new

                if any(isnan.(Pi)) || any(isinf.(Pi)) || any(isnan.(T)) || any(isinf.(T))
                    @warn("GE_SolveModel: Pi/T NaN/Inf at inner $inner_iter, middle $middle_iter, outer $outer_iter")
                    break
                end
            end  # INNER LOOP

            # 用收敛收入一次性恢复所有双边需求。
            I_inc .= max.(W_agg .* L_agg .+ Pi .+ T .+ D, 1e-8)
            c_U_to .= demand_U_coef .* I_inc
            c_R_to .= demand_R_coef .* I_inc
            c_HH .= p_HH_neg .* P_CN_pow .* I_inc[1]
            c_HU .= p_HU_neg .* P_US_pow .* I_inc[2]
            c_HR .= p_HR_neg .* P_RW_pow .* I_inc[3]

            #---------------------------------------------------------#
            # 2f. Chinese Firm Output (market clearing)
            #     y_i = c_HH_i + d^{H,U} * c_HU_i + d^{H,R} * c_HR_i
            #---------------------------------------------------------#
            @. y_H = c_HH + d_HU * c_HU + d_HR * c_HR

            #---------------------------------------------------------#
            # 2g. Update w_H from Labor Market Clearing (K=1: 所有企业同一市场)
            #     w_i = (y_i / (φ_i * L_agg(1)))^{1/β} * W_H
            #---------------------------------------------------------#
            L_H_total = L_agg[1]    # 中国总劳动供给
            if fast_beta3
                @. w_H_new = cbrt(y_H / max(phi_H * L_H_total, 1e-8)) * W_H
            else
                @. w_H_new = (y_H / max(phi_H * L_H_total, 1e-8)) ^ (1 / beta) * W_H
            end

            #---------------------------------------------------------#
            # Middle Convergence
            #---------------------------------------------------------#
            middle_err = 0.0
            @inbounds @simd for i in eachindex(w_H)
                middle_err = max(middle_err,
                    abs(w_H_new[i] - w_H_old[i]),
                    abs(p_HH_new[i] - p_HH_old[i]))
            end

            # 同时阻尼更新工资和国内价格，保持 Bertrand 价格—份额—markup
            # 固定点与工资固定点共同收敛。
            @. w_H = max((1 - damp_w) * w_H_old + damp_w * w_H_new, 1e-6)
            @. p_HH = max((1 - damp_p) * p_HH_old + damp_p * p_HH_new, 1e-6)

            # 更新W_H (使用阻尼后的w_H)
            if fast_beta3
                wage_power_sum = 0.0
                @inbounds @simd for x in w_H
                    x2 = x * x
                    wage_power_sum += x2 * x2
                end
                W_H = sqrt(sqrt(wage_power_sum))
            else
                W_H = sum(x -> x ^ one_plus_beta, w_H) ^ (1 / one_plus_beta)
            end

            # 停滞检测
            if middle_iter > 500 && middle_err >= middle_err_prev * 0.999
                break
            end
            middle_err_prev = middle_err

        end  # MIDDLE LOOP

        #=================================================================#
        # 1c. Foreign Output (Market Clearing)
        #     Y^n = Σ_d d(n,d) * c_foreign(n,d)
        #=================================================================#
        Y_U = sum(d_U_to .* c_U_to)
        Y_R = sum(d_R_to .* c_R_to)

        #=================================================================#
        # 1d. Update Foreign Wages (Labor Market Clearing)
        #     以ROW工资为计价物，固定W_R=1，只更新W_U；W_H由中国劳动市场内生决定
        #=================================================================#
        #W_R = W_R/W_R
        #W_U = W_U/W_R
        W_U_temp = W_U * (Y_U / max(phi_U * L_agg[2], 1e-8)) ^ (1 / beta)
        W_R_temp = W_R * (Y_R / max(phi_R * L_agg[3], 1e-8)) ^ (1 / beta)

        W_U_implied = W_U_temp / W_R_temp
        W_R_implied = 1.0

        if isnan(W_U_implied) || isinf(W_U_implied)
            @warn("GE_SolveModel: W_U_implied NaN/Inf at outer $outer_iter")
            break
        end

        #=================================================================#
        # 1e. Outer Convergence Check
        #=================================================================#
        # 中国总工资决定下一轮总劳动供给，必须与外国相对工资一起进入
        # 外层收敛判据。用对数残差避免企业规模改变后的量纲问题。
        residual_H = log(W_H / W_H_outer_old)
        residual_U = log(W_U_implied / W_U_old)
        residual_P = maximum(abs.(log.(P_agg ./ max.(P_agg_outer_old, 1e-12))))
        outer_err = max(abs(residual_H), abs(residual_U), residual_P)

        if outer_iter > 1
            if residual_H * residual_H_prev < 0 ||
               abs(residual_H) >= 0.995 * abs(residual_H_prev)
                relax_H = max(1.0, 0.5 * relax_H)
            elseif abs(residual_H) < 0.8 * abs(residual_H_prev)
                relax_H = min(10.0, 1.10 * relax_H)
            end
        end

        # Damped update
        W_U = (1 - damp_agg) * W_U_old + damp_agg * W_U_implied
        W_R = (1 - damp_agg) * W_R_old + damp_agg * W_R_implied

        # 对中国工资尺度的外层固定点做有界超松弛。所有企业工资按同一
        # 比例缩放，因此企业相对工资和劳动份额不变；下一轮会按原方程
        # 重新计算价格、需求和收入。
        if outer_err > tol_outer_s
            step_H = clamp(relax_H * residual_H, -1.00, 1.00)
            W_H_acc = W_H_outer_old * exp(step_H)
            scale_H = W_H_acc / W_H
            w_H .*= scale_H
            W_H = W_H_acc
        end
        residual_H_prev = residual_H
        #W_U = W_U_implied
        #W_R = W_R_implied
        W_agg = [W_H; W_U; W_R]
        L_agg = (1 / varphi_bar) .* (W_agg ./ max.(P_agg, 1e-12)) .^ varphi

        if verbose && (outer_iter == 1 || mod(outer_iter, 10) == 0)
            @printf("  Outer %4d: err=%.2e, middle=%d (err=%.2e), inner=%d (err=%.2e), W=[%.4f, %.4f, %.4f]\n",
                    outer_iter, outer_err, middle_iter, middle_err, inner_iter, inner_err, W_H, W_U, W_R)
            flush(stdout)
        end

    end  # OUTER LOOP

    elapsed = time() - t_start

    # 收敛状态报告
    if outer_iter >= max_iter_outer
        @printf("  [GE_SolveModel] WARNING: Outer loop hit max_iter=%d, err=%.2e\n", max_iter_outer, outer_err)
    end
    if middle_iter >= max_iter_middle
        @printf("  [GE_SolveModel] WARNING: Middle loop hit max_iter=%d\n", max_iter_middle)
    end

    if verbose
        @printf("========== Converged: %d outer iters, %.2f sec ==========\n", outer_iter, elapsed)
        @printf("  W_agg = [%.4f, %.4f, %.4f]\n", W_H, W_U, W_R)
        @printf("  L_agg = [%.2f, %.2f, %.2f]\n", L_agg[1], L_agg[2], L_agg[3])
    end

    if verbose && mode == 0
        @printf("  phi_U (input): %.3f\n", phi_U)
        @printf("  phi_R (input): %.3f\n", phi_R)
    end

    #=================================================================#
    # 2. Pack Equilibrium Results
    #=================================================================#
    eq = Eq()
    eq.W_agg     = W_agg
    eq.L_agg     = L_agg
    eq.w_H       = w_H
    eq.p_HH      = p_HH
    eq.p_HU      = p_HU
    eq.p_HR      = p_HR
    eq.P_agg     = P_agg
    eq.c_HH      = c_HH
    eq.c_HU      = c_HU
    eq.c_HR      = c_HR
    eq.y_H       = y_H
    eq.Y_U       = Y_U
    eq.Y_R       = Y_R
    eq.Pi        = Pi
    eq.T         = T
    eq.I_total   = max.(W_agg .* L_agg .+ Pi .+ T .+ D, 1e-8)
    eq.S_H       = S_H
    eq.S_HH      = S_HH
    eq.eta_H     = eta_H
    eq.eta_HH    = eta_HH
    eq.mu_H      = mu_H
    eq.mu_HH     = mu_HH
    eq.W_H       = W_H
    eq.W_U       = W_U
    eq.W_R       = W_R
    eq.p_U_to    = p_U_to
    eq.p_R_to    = p_R_to
    eq.c_U_to    = c_U_to
    eq.c_R_to    = c_R_to
    eq.phi_U_input = phi_U
    eq.phi_R_input = phi_R
    eq.outer_iter  = outer_iter
    eq.middle_iter = middle_iter
    eq.inner_iter  = inner_iter
    eq.elapsed   = elapsed

    #=================================================================#
    # 3. Market Clearing Checks
    #=================================================================#
    check = GE_CheckResult(para, prim, eq, verbose)

    return eq, check
end
