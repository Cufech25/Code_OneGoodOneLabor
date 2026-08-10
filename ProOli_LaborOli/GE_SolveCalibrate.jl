#=================================================================#
# Calibration Solver: Estimate phi^U and phi^R via Outermost Loop
#
# 【修改】严格参考"企业生产率估计.lyx"第2.1节公式:
#   φ^U = [(S^{U,H})^{-1} * [(1+τ^{U,H}) d^{U,H} w^U]^{1-γ} * (χ^{U,H})^{γ-1}
#          / ( Σ_i (w^H_i)^{1-γ}(χ^{H,H}_i φ^H_i)^{γ-1}
#            + [(1+τ^{U,H}) d^{U,H} w^U]^{1-γ} (χ^{U,H} φ^U)^{γ-1}
#            + [(1+τ^{R,H}) d^{R,H} w^R]^{1-γ} (χ^{R,H} φ^R)^{γ-1} ) ]^{1/(1-γ)}
#   φ^R 对称公式
#
# Date: July 2026
# Author: Cheng Hong
#=================================================================#

using Printf

function GE_SolveCalibrate(para::Para, prim::Prim)
    N = para.N;  K = para.K;  gamma = para.gamma

    #=================================================================#
    # 0. 提取贸易成本参数 (K=1 时为标量)
    #    τ = 关税因子 (1 + 关税税率)
    #    d = 冰山成本
    #    χ = 冰山成本 (= d)
    #=================================================================#
    # 从USA到China的贸易成本
    tau_UH = prim.tau[2, 1, 1]    # 关税因子 (1+rate)
    d_UH   = prim.d[2, 1, 1]      # 冰山成本

    # 从ROW到China的贸易成本
    tau_RH = prim.tau[3, 1, 1]    # 关税因子 (1+rate)
    d_RH   = prim.d[3, 1, 1]      # 冰山成本

    #=================================================================#
    # 1. Initial guesses for φ^U, φ^R (from prim)
    #=================================================================#
    phi_U = copy(prim.phi_U)     # [K,1] US productivity initial guess
    phi_R = copy(prim.phi_R)     # [K,1] ROW productivity initial guess

    # Calibration parameters
    max_cal_iter = 100
    tol_cal      = 1e-6
    damp_phi     = 0.70     # 对数生产率阻尼；运行中按残差方向自适应

    @printf("\n========== Calibration: Estimating phi^U, phi^R ==========\n")
    @printf("  Initial phi_U: %.3f\n", phi_U[1])
    @printf("  Initial phi_R: %.3f\n", phi_R[1])
    @printf("  Trade costs (USA→CHN): tau=%.4f, d=%.3f\n", tau_UH, d_UH)
    @printf("  Trade costs (ROW→CHN): tau=%.4f, d=%.3f\n", tau_RH, d_RH)
    @printf("  S_UH=%.6f, S_RH=%.6f\n", para.S_UH, para.S_RH)
    @printf("  phi damping: %.2f, max iterations: %d\n", damp_phi, max_cal_iter)
    flush(stdout)

    tic_cal = time()

    #=================================================================#
    # 2. Calibration while loop
    #=================================================================#
    cal_err  = Inf
    cal_iter = 0
    residual_prev = zeros(2)
    log_phi_prev = zeros(2)
    converged = false

    # Initialize eq and check (assigned inside while loop)
    eq = Eq()
    check = Check()
    warm_eq = nothing

    # 校准中间轮只用于更新两个外国生产率，可使用略松的均衡工作容差；
    # 生产率收敛后恢复用户设定的严格容差并完整重算一次。
    tol_outer_final = para.tol_outer
    tol_middle_final = para.tol_middle
    tol_inner_final = para.tol_inner
    para.tol_outer = max(tol_outer_final, 2e-6)
    para.tol_middle = max(tol_middle_final, 5e-7)
    para.tol_inner = max(tol_inner_final, 1e-8)

    # Pre-compute constants
    one_minus_gamma = 1 - gamma
    gamma_minus_one = gamma - 1

    while cal_err > tol_cal && cal_iter < max_cal_iter
        cal_iter += 1

        # Save old phi for convergence check
        phi_U_old = phi_U[1]
        phi_R_old = phi_R[1]

        # Update prim with current phi guess
        prim.phi_U = phi_U
        prim.phi_R = phi_R

        # 接近份额根以后，用最终严格均衡容差消除工作容差带来的残差噪声。
        if cal_iter > 1 && maximum(abs.(residual_prev)) < 1e-3
            para.tol_outer = tol_outer_final
            para.tol_middle = tol_middle_final
            para.tol_inner = tol_inner_final
        end

        # Solve full model with current φ (mode 0: fixed φ)
        # 生产率跨步过大时旧均衡可能比正规化冷启动更远；只在相邻步足够
        # 接近时热启动，避免大幅重标定阶段沿错误名义尺度缓慢漂移。
        use_warm = warm_eq !== nothing && maximum(abs.(residual_prev)) < 0.05 &&
                   max(abs(log(phi_U_old / warm_eq.phi_U_input)),
                       abs(log(phi_R_old / warm_eq.phi_R_input))) < 0.35
        eq_init = use_warm ? warm_eq : nothing
        eq, check = GE_SolveModel(para, prim, nothing, 0, false; initial_eq=eq_init)
        warm_eq = eq

        #=================================================================#
        # 3. Compute implied φ from equilibrium
        #    严格遵循LyX公式 (2.1 外国在中国的销售额比例)
        #
        #    φ^U = [ (S_UH)^{-1} * ((1+τ_UH)*d_UH*W_U)^{1-γ} * (χ_UH)^{γ-1}
        #           / denom ]^{1/(1-γ)}
        #
        #    denom = Σ_i (w^H_i)^{1-γ} * (χ_HH * φ^H_i)^{γ-1}    ← 国内企业
        #          + ((1+τ_UH)*d_UH*W_U)^{1-γ} * (χ_UH * φ^U)^{γ-1}   ← 美国企业
        #          + ((1+τ_RH)*d_RH*W_R)^{1-γ} * (χ_RH * φ^R)^{γ-1}   ← ROW企业
        #=================================================================#
        W_U = eq.W_agg[2]    # K=1: 标量
        W_R = eq.W_agg[3]    # K=1: 标量
        # 使用均衡求解器中的实际到岸价格口径。这样国内项自动包含企业
        # markup/markdown，外国项自动包含关税、冰山成本和chi_F，避免
        # 在校准器中重复拼装成本时发生口径错配。
        dom_term = sum(eq.p_HH .^ one_minus_gamma)
        US_term = eq.p_U_to[1] ^ one_minus_gamma
        RW_term = eq.p_R_to[1] ^ one_minus_gamma

        # 分母
        denom = dom_term + US_term + RW_term
        denom = max(denom, 1e-12)

        # 美国生产率隐含值
        # 分子: (S_UH)^{-1} * ((1+τ_UH)*d_UH*W_U)^{1-γ} * (χ_UH)^{γ-1}
        price_scale_U = eq.p_U_to[1] * phi_U_old
        num_U = (1 / para.S_UH) * price_scale_U ^ one_minus_gamma
        phi_U_implied = (num_U / denom) ^ (1 / one_minus_gamma)

        # ROW生产率隐含值
        price_scale_R = eq.p_R_to[1] * phi_R_old
        num_R = (1 / para.S_RH) * price_scale_R ^ one_minus_gamma
        phi_R_implied = (num_R / denom) ^ (1 / one_minus_gamma)

        #=================================================================#
        # 4. Convergence check in logs (scale-free relative residual)
        #=================================================================#
        residual = [log(phi_U_implied / phi_U_old),
                    log(phi_R_implied / phi_R_old)]
        cal_err = maximum(abs.(residual))
        share_U = US_term / denom
        share_R = RW_term / denom

        if cal_err <= tol_cal
            converged = true
            @printf("  Cal iter %3d: rel.err=%.2e  phi_U=%.6f  phi_R=%.6f  shares=[%.6f, %.6f]\n",
                    cal_iter, cal_err, phi_U_old, phi_R_old, share_U, share_R)
            break
        end

        # 若残差反向振荡则降低步长；方向稳定且残差下降时逐步放大。
        if cal_iter > 1
            if sum(residual .* residual_prev) < 0
                damp_phi = max(0.20, 0.5 * damp_phi)
            elseif maximum(abs.(residual)) < maximum(abs.(residual_prev))
                damp_phi = min(0.90, 1.15 * damp_phi)
            end
        end

        # 对数空间阻尼保证生产率始终为正。第二轮起优先使用最近两点的
        # 有界割线步；若斜率退化或方向异常，则自动退回阻尼固定点更新。
        log_phi_old = [log(phi_U_old), log(phi_R_old)]
        step = damp_phi .* clamp.(residual, -1.25, 1.25)
        if cal_iter > 1
            for j in 1:2
                denom_sec = residual[j] - residual_prev[j]
                if abs(denom_sec) > 1e-10
                    step_sec = -residual[j] * (log_phi_old[j] - log_phi_prev[j]) / denom_sec
                    if isfinite(step_sec) && step_sec * residual[j] > 0
                        step[j] = 0.90 * clamp(step_sec, -1.25, 1.25)
                    end
                end
            end
        end
        phi_U_new = phi_U_old * exp(step[1])
        phi_R_new = phi_R_old * exp(step[2])

        # Guard against extreme values
        phi_U_val = clamp(phi_U_new, 1e-8, 1e6)
        phi_R_val = clamp(phi_R_new, 1e-8, 1e6)
        phi_U = fill(phi_U_val, K)
        phi_R = fill(phi_R_val, K)

        if cal_iter == 1 || mod(cal_iter, 1) == 0
            @printf("  Cal iter %3d: rel.err=%.2e damp=%.2f  phi_U=%.4f->%.4f  phi_R=%.4f->%.4f  shares=[%.5f, %.5f]\n",
                cal_iter, cal_err, damp_phi,
                phi_U_old, phi_U[1], phi_R_old, phi_R[1], share_U, share_R)
            flush(stdout)
        end
        residual_prev .= residual
        log_phi_prev .= log_phi_old

    end  # calibration while loop

    if !converged
        para.tol_outer = tol_outer_final
        para.tol_middle = tol_middle_final
        para.tol_inner = tol_inner_final
        error("Calibration failed to satisfy tolerance after $cal_iter iterations (relative residual=$cal_err)")
    end

    # 最终均衡必须对应最终生产率，并满足完整严格容差。
    para.tol_outer = tol_outer_final
    para.tol_middle = tol_middle_final
    para.tol_inner = tol_inner_final
    prim.phi_U = phi_U
    prim.phi_R = phi_R
    eq, check = GE_SolveModel(para, prim, nothing, 0, false; initial_eq=warm_eq)
    check.all_passed || error("Calibrated equilibrium failed market-clearing checks (max error=$(check.max_error))")
    denom_final = sum(eq.p_HH .^ one_minus_gamma) +
                  eq.p_U_to[1]^one_minus_gamma + eq.p_R_to[1]^one_minus_gamma
    share_U_final = eq.p_U_to[1]^one_minus_gamma / denom_final
    share_R_final = eq.p_R_to[1]^one_minus_gamma / denom_final
    share_err = max(abs(log(share_U_final / para.S_UH)),
                    abs(log(share_R_final / para.S_RH)))
    share_err <= 5tol_cal || error("Final CES import shares miss targets (log error=$share_err)")
    elapsed_cal = time() - tic_cal
    @printf("  Calibration converged at iteration %d (relative err=%.2e)\n", cal_iter, cal_err)
    @printf("  Calibration complete: %d iterations, %.2f sec\n", cal_iter, elapsed_cal)
    @printf("  Final phi_U: %.3f\n", phi_U[1])
    @printf("  Final phi_R: %.3f\n", phi_R[1])
    @printf("  Final CES shares: USA=%.8f, ROW=%.8f\n", share_U_final, share_R_final)

    #=================================================================#
    # 5. Output calibrated φ
    #=================================================================#
    phi_U_cal = phi_U
    phi_R_cal = phi_R

    return eq, check, phi_U_cal, phi_R_cal
end
