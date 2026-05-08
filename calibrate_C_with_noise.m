% ==================== 辅助函数：基于预计算噪声数据的校准 ====================
function C_opt = calibrate_C_with_noise(Tnk_noise, n, nu, target_fpr)
    % Tnk_noise: N_sim × k_max 矩阵，每一行是一个噪声样本的 T_{n,k} 序列
    % n: 样本量
    % nu: 阈值指数（通常 0）
    % target_fpr: 目标虚报率
    
    C_candidates = 0:0.01:6;
    N_sim = size(Tnk_noise, 1);
    k_max_noise = size(Tnk_noise, 2);
    
    for i = 1:length(C_candidates)
        C = C_candidates(i);
        t_n = C * n^nu;
        
        % 对每个噪声样本计算 K_hat
        K_vals = zeros(N_sim, 1);
        for s = 1:N_sim
            Tnk_s = Tnk_noise(s, :);
            K_hat = 0;
            for k = 1:k_max_noise
                if Tnk_s(k) < t_n
                    K_hat = k - 1;
                    break;
                end
            end
            if K_hat == 0 && k == k_max_noise
                K_hat = k_max_noise;
            end
            K_vals(s) = K_hat;
        end
        
        fpr = mean(K_vals > 0);
        fprintf('C = %.2f, 虚报率 = %.3f\n', C, fpr);
        
        if fpr <= target_fpr
            C_opt = C;
            fprintf('选定 C = %.2f (虚报率 %.3f ≤ %.3f)\n', C, fpr, target_fpr);
            return;
        end
    end
    
    % 若未找到，返回最大 C
    C_opt = C_candidates(end);
    fprintf('警告：所有候选 C 的虚报率均 > %.3f，取最大 C = %.2f\n', target_fpr, C_opt);
end