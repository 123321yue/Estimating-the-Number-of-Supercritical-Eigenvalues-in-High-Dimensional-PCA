%% 使用bootstrap估计偏差
function bias_estimate = estimate_bias_by_bootstrap(Y, epsilon, B)
    % 使用bootstrap估计 λ₁(Σ̂) 的偏差
    
    [n, p] = size(Y);
    
    % 步骤1: 估计总体特征值 Λ̃
    tau_tilde = compute_tau_hat(Y, epsilon);
    tau_tilde = sort(tau_tilde, 'descend');
    %  估计λ̃₁
    lambda1_tilde = tau_tilde(1);
        
    % 步骤2: 生成bootstrap样本
    lambda1_star_vals = zeros(B, 1);
    
    parfor b = 1:B
        % 生成bootstrap数据
        Lambda_tilde = diag(tau_tilde);
        Y_star = randn(n, p) * sqrtm(Lambda_tilde);
        
        % 计算bootstrap样本的最大特征值
        Sigma_star = (1/n) * (Y_star' * Y_star);
        lambda_star = sort(eig(Sigma_star), 'descend');
        lambda1_star_vals(b) = lambda_star(1);
    end
    
    % bootstrap估计的偏差 = E*[λ₁(Σ̂*)] - λ̃₁
    % 其中 λ̃₁ 是截断后的估计
    bias_estimate = mean(lambda1_star_vals) - lambda1_tilde;
end
