#=================================================================#
# Market Clearing Verification for the GE Model (K=1 Simplified)
#
# 【K=1简化版】所有检查适配新的eq结构 (标量贸易成本/价格)
#
# Date: July 2026
# Author: Cheng Hong
#=================================================================#

using Printf

function GE_CheckResult(para::Para, prim::Prim, eq::Eq, verbose::Bool=true)
    N = para.N
    gamma = para.gamma
    beta  = para.beta

    phi_H = prim.phi_H
    phi_U = prim.phi_U[1]    # K=1: 标量
    phi_R = prim.phi_R[1]    # K=1: 标量
    d     = prim.d
    tau   = prim.tau

    # Unpack equilibrium (K=1 simplified)
    W_agg  = eq.W_agg
    L_agg  = eq.L_agg
    w_H    = eq.w_H
    S_H    = eq.S_H
    p_HH   = eq.p_HH
    p_HU   = eq.p_HU
    p_HR   = eq.p_HR
    p_U_to = eq.p_U_to      # USA→[H,U,R]
    p_R_to = eq.p_R_to      # ROW→[H,U,R]
    c_HH   = eq.c_HH
    c_HU   = eq.c_HU
    c_HR   = eq.c_HR
    c_U_to = eq.c_U_to      # USA→[H,U,R]
    c_R_to = eq.c_R_to      # ROW→[H,U,R]
    y_H    = eq.y_H
    Y_U    = eq.Y_U
    Y_R    = eq.Y_R
    I_inc  = eq.I_total

    # 贸易成本 (K=1: 标量)
    d_HU   = d[1,1,2]
    d_HR   = d[1,1,3]
    tau_HU = tau[1,1,2]
    tau_HR = tau[1,1,3]
    d_U_to = [d[2,1,1], d[2,1,2], d[2,1,3]]
    d_R_to = [d[3,1,1], d[3,1,2], d[3,1,3]]
    tau_U_to = [tau[2,1,1], tau[2,1,2], tau[2,1,3]]
    tau_R_to = [tau[3,1,1], tau[3,1,2], tau[3,1,3]]

    if verbose
        @printf("\n================ Market Clearing Checks ================\n")
    end

    #-----------------------------------------------------------------#
    # Check 1: Chinese Firm Goods Market Clearing
    #   y_i = c_HH_i + d^{H,U} * c_HU_i + d^{H,R} * c_HR_i
    #-----------------------------------------------------------------#
    check1 = maximum(abs.(y_H .- (c_HH .+ d_HU .* c_HU .+ d_HR .* c_HR)))
    if verbose; @printf("  Check 1 (Chinese output = demand):  max err = %.4e\n", check1); end

    #-----------------------------------------------------------------#
    # Check 2: Foreign Goods Market Clearing
    #   Y^n = Σ_d d(n,d) * c_foreign(n,d)
    #-----------------------------------------------------------------#
    check2 = max(abs(Y_U - sum(d_U_to .* c_U_to)),
                 abs(Y_R - sum(d_R_to .* c_R_to)))
    if verbose; @printf("  Check 2 (Foreign output = demand):   max err = %.4e\n", check2); end

    #-----------------------------------------------------------------#
    # Check 3: Chinese Labor Market Clearing (Firm-level)
    #   l_i = (w_i / W_H)^β * L_agg(1)  劳动供给
    #   l_i = y_i / φ_i                  劳动需求
    #-----------------------------------------------------------------#
    W_H = eq.W_H
    labor_supply_i = (w_H ./ W_H) .^ beta .* L_agg[1]
    labor_demand_i = y_H ./ phi_H
    check3 = maximum(abs.(labor_supply_i .- labor_demand_i))
    if verbose; @printf("  Check 3 (China firm-level labor):      max err = %.4e\n", check3); end
    check3firm = labor_supply_i .- labor_demand_i

    # Check 31: China aggregate labor market
    #   CES聚合的劳动供给 = CES聚合的劳动需求 = L_agg(1)
    labor_supply_agg = sum(labor_supply_i .^ ((beta + 1) / beta)) ^ (beta / (beta + 1))
    labor_demand_agg = sum(labor_demand_i .^ ((beta + 1) / beta)) ^ (beta / (beta + 1))
    check31 = max(abs(labor_supply_agg - L_agg[1]), abs(labor_demand_agg - L_agg[1]))
    if verbose; @printf("  Check 31 (China aggregate labor mkt): max err = %.4e\n", check31); end
    check3sector = [labor_supply_agg - L_agg[1]; labor_demand_agg - L_agg[1]]

    # Check 32: labor market shares sum to 1
    check32 = abs(1 - sum(S_H))
    if verbose; @printf("  Check 32 (China labor mkt share sum): max err = %.4e\n", check32); end
    check3S = 1 - sum(S_H)

    #-----------------------------------------------------------------#
    # Check 4: Foreign Labor Market Clearing
    #   Y^n / φ^n = L_agg(n)
    #-----------------------------------------------------------------#
    check4 = max(abs(Y_U / phi_U - L_agg[2]), abs(Y_R / phi_R - L_agg[3]))
    if verbose; @printf("  Check 4 (Foreign labor CES clearing):  max err = %.4e\n", check4); end

    #-----------------------------------------------------------------#
    # Check 5: Labor Supply Equation
    #-----------------------------------------------------------------#
    L_supply = (1 / para.varphi_bar) .*
               (W_agg ./ max.(eq.P_agg, 1e-12)) .^ para.varphi
    check5 = maximum(abs.(L_agg .- L_supply))
    if verbose; @printf("  Check 5 (Labor supply equation):      max err = %.4e\n", check5); end

    #-----------------------------------------------------------------#
    # Check 6: Income-Expenditure Consistency
    #-----------------------------------------------------------------#
    exp_CN = sum(p_HH .* c_HH) + p_U_to[1] * c_U_to[1] + p_R_to[1] * c_R_to[1]
    exp_US = sum(p_HU .* c_HU) + p_U_to[2] * c_U_to[2] + p_R_to[2] * c_R_to[2]
    exp_RW = sum(p_HR .* c_HR) + p_U_to[3] * c_U_to[3] + p_R_to[3] * c_R_to[3]
    check6 = maximum(abs.([exp_CN; exp_US; exp_RW] .- I_inc))
    if verbose; @printf("  Check 6 (Income = Expenditure):       max err = %.4e\n", check6); end

    #-----------------------------------------------------------------#
    # Check 7: Global Trade Balance
    #-----------------------------------------------------------------#
    exp_CN_val = sum(p_HU .* c_HU ./ tau_HU) + sum(p_HR .* c_HR ./ tau_HR)
    exp_US_val = p_U_to[1] * c_U_to[1] / tau_U_to[1] + p_U_to[3] * c_U_to[3] / tau_U_to[3]
    exp_RW_val = p_R_to[1] * c_R_to[1] / tau_R_to[1] + p_R_to[2] * c_R_to[2] / tau_R_to[2]

    imp_CN_val = p_U_to[1] * c_U_to[1] / tau_U_to[1] + p_R_to[1] * c_R_to[1] / tau_R_to[1]
    imp_US_val = sum(p_HU .* c_HU ./ tau_HU) + p_R_to[2] * c_R_to[2] / tau_R_to[2]
    imp_RW_val = sum(p_HR .* c_HR ./ tau_HR) + p_U_to[3] * c_U_to[3] / tau_U_to[3]

    exports_all = [exp_CN_val; exp_US_val; exp_RW_val]
    imports_all = [imp_CN_val; imp_US_val; imp_RW_val]
    check7 = maximum(abs.(exports_all .- imports_all .+ para.D))
    if verbose; @printf("  Check 7 (Trade balance):              max err = %.4e\n", check7); end

    #-----------------------------------------------------------------#
    # Check 8: FOC for Chinese Domestic Prices
    #-----------------------------------------------------------------#
    # 将FOC两边除以eta_H后检验。该等式与原式完全等价，但不会在
    # 完全竞争近似eta_H=1e10时把机器舍入误差人为放大十个数量级。
    check8 = maximum(abs.(p_HH .* phi_H .* max.(1 .- 1 ./ eq.eta_HH, 1e-8)
        .- w_H .* (1 .+ eq.eta_H) ./ eq.eta_H))
    if verbose; @printf("  Check 8 (FOC domestic prices):        max err = %.4e\n", check8); end

    #-----------------------------------------------------------------#
    # Check 9: CES Price Index Internal Consistency
    #-----------------------------------------------------------------#
    P_HH_agg_chk = sum(p_HH .^ (1 - gamma)) ^ (1 / (1 - gamma))
    P_CN_chk = (P_HH_agg_chk^(1-gamma) + p_U_to[1]^(1-gamma) + p_R_to[1]^(1-gamma)) ^ (1/(1-gamma))
    check9 = abs(P_CN_chk - eq.P_agg[1])
    if verbose; @printf("  Check 9 (CES price aggregate):        max err = %.4e\n", check9); end

    #-----------------------------------------------------------------#
    # Summary
    #-----------------------------------------------------------------#
    check_all = [check1, check2, check3, check31, check32, check4, check5, check6, check7, check8, check9]
    check_pass = all(check_all .< 1e-3)

    if verbose
        @printf("--------------------------------------------------\n")
        if check_pass
            @printf("  ALL CHECKS PASSED (errors < 1e-3)\n")
        else
            @printf("  WARNING: Some checks exceed tolerance:\n")
            names = ["output=demand","foreign output","China firm labor","China location labor","share sum",
                     "foreign labor","labor supply","income=exp","trade balance",
                     "FOC price","CES agg"]
            for ii in 1:length(check_all)
                if check_all[ii] >= 1e-3
                    @printf("    Check %d (%s): %.4e\n", ii, names[ii], check_all[ii])
                end
            end
        end
        @printf("==================================================\n\n")
    end

    check = Check()
    check.all_passed = check_pass
    check.max_error  = maximum(check_all)
    check.checks = check_all
    check.check3firm = check3firm
    check.check3sector = check3sector
    check.check3S = check3S

    return check
end
