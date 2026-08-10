#=================================================================#
# Generate synthetic/real baseline data for the GE model
# Date: July 2026
# Author: Cheng Hong
#
# 【修改】phi_H 来自工企数据CSV (不再随机生成)
# 【修改】K=1 单一行业: phi_U, phi_R 为标量
# 【修改】L0 根据企业数量调整
# 【修改】d和tau从TradeCost_TZ_对称_3国.csv导入真实数据
#=================================================================#

using CSV, DataFrames
using Printf

function GE_SimulateData(para::Para)
    N = para.N;  K = para.K;  I_total = para.I_total

    #=================================================================#
    # 1. Firm-Level Productivities
    #    【修改】Chinese phi_H: 从CSV读取 (已在GE_DefinePara中加载)
    #    US/ROW phi: INITIAL GUESSES for calibration
    #=================================================================#
    # Chinese firms: from real data
    phi_H = para.phi_H_csv

    # US firms: representative (K=1 所以是标量)
    # 以上一轮全样本严格校准结果作为数值初值；GE_SolveCalibrate仍会根据
    # 当前贸易成本、目标份额和一般均衡重新求解，因此数据变化不会锁死结果。
    phi_U = fill(1452.84, K)
    #phi_U = fill(1, K)

    # ROW firms: representative (K=1 所以是标量)
    phi_R = fill(9717.45, K)
    #phi_R = fill(1, K)

    #=================================================================#
    # 2. Import Trade Costs from CSV
    #    【修改】从实际估计的贸易成本CSV导入d和tau
    #    CSV格式: origin, destination, c_ni, d_ni, tau_ni
    #=================================================================#
    trade_cost_file = "/Users/HongCheng/Documents/1研究生/1论文/markdown/Output/trade cost/trade cost TZ/TradeCost_TZ_对称_3国_直接三国回归.csv"

    if isfile(trade_cost_file)
        @printf("  [GE_SimulateData] 导入贸易成本: %s\n", trade_cost_file)
        TC = CSV.read(trade_cost_file, DataFrame)

        # 国家名称到索引的映射
        country_map = Dict("CHN" => 1, "USA" => 2, "ROW" => 3)

        # 初始化: 国内贸易成本=1, 关税=0
        d = ones(N, K, N)
        tau_rate = zeros(N, K, N)   # 关税税率 (小数)

        for i in 1:nrow(TC)
            o = country_map[TC.origin[i]]
            dd = country_map[TC.destination[i]]
            if o != dd   # 跨境贸易
                d[o, 1, dd] = TC.d_ni[i]
                tau_rate[o, 1, dd] = TC.tau_ni[i]
            end
        end

        # 模型中的tau = 1 + 关税税率 (关税因子)
        tau = 1.0 .+ tau_rate

        @printf("  [GE_SimulateData] 贸易成本导入完成\n")
        @printf("    冰山成本 d (CHN→USA, CHN→ROW, USA→CHN, ROW→CHN): [%.3f, %.3f, %.3f, %.3f]\n",
            d[1,1,2], d[1,1,3], d[2,1,1], d[3,1,1])
        @printf("    关税税率 (CHN→USA, CHN→ROW, USA→CHN, ROW→CHN): [%.2f%%, %.2f%%, %.2f%%, %.2f%%]\n",
            tau_rate[1,1,2]*100, tau_rate[1,1,3]*100, tau_rate[2,1,1]*100, tau_rate[3,1,1]*100)
    else
        error("找不到贸易成本文件: $trade_cost_file")
    end

    #=================================================================#
    # 3. Baseline Wage and Labor Initialization
    #    【修改】L0 根据企业数量成比例调整
    #=================================================================#
    # Initial guess: all wages = 1 (later solved endogenously)
    W0 = ones(N)

    # Labor endowment: scaled to match number of Chinese firms
    # 基准: 23 firms → L0 = [100; 80; 60]
    # 按企业数量比例缩放: scale = I_total / 23
    #scale_factor = I_total / 23
    #L0 = [100.0; 80.0; 60.0] * scale_factor
    L0 = ones(N)

    #=================================================================#
    # 4. Pack into Primitive Struct
    #=================================================================#
    prim = Prim()
    prim.phi_H = phi_H
    prim.phi_U = phi_U
    prim.phi_R = phi_R
    prim.d     = d
    prim.tau   = tau
    prim.W0    = W0
    prim.L0    = L0

    # Concatenate all productivities for convenience
    # phi: [I_total + 2*K, 1] = [phi_H; phi_U; phi_R]
    prim.phi = [phi_H; phi_U; phi_R]

    @printf("Simulated/loaded baseline data:\n")
    @printf("  【单一行业市场】K = %d\n", K)
    @printf("  Chinese firms: %d (from 工企数据 CSV)\n", I_total)
    @printf("  phi_H range: [%.6f, %.6f], mean: %.6f\n", minimum(phi_H), maximum(phi_H), mean(phi_H))
    @printf("  phi_U (initial guess): %.3f\n", phi_U[1])
    @printf("  phi_R (initial guess): %.3f\n", phi_R[1])
    #@printf("  Labor scale factor: %.1f\n", scale_factor)
    cross_border_mask = d .> 1.01
    if any(cross_border_mask)
        @printf("  Avg iceberg cost (cross-border): %.3f\n", mean(d[cross_border_mask]))
    end
    cross_border_tau = tau .> 1.001
    if any(cross_border_tau)
        @printf("  Avg tariff rate (cross-border): %.3f%%\n",
            mean(100 .* (tau[cross_border_tau] .- 1)))
    end

    return prim
end
