%% 核心bootstrap算法 
function [Ln_star_vals, Gn_star_vals] = run_bootstrap_algorithm(Y, epsilon, B)
    % 运行bootstrap算法，返回B个bootstrap样本的统计量
    
    [n, p] = size(Y);
    
    % 步骤1: 估计总体特征值 Λ̃
    tau_tilde = compute_tau_hat(Y, epsilon);
    tau_tilde = sort(tau_tilde, 'descend');
    %  估计σ̃_n 和r̃_n
    [r_tilde, sigma_tilde] = compute_parameters(diag(tau_tilde), n, p);

    % 步骤2: 生成bootstrap样本
    Ln_star_vals = zeros(B, 1);
    Gn_star_vals = zeros(B, 1);
    
    parfor b = 1:B
        % 生成bootstrap数据（来自拟合的高斯分布）
        % Λ̃ = diag(λ̃₁,...,λ̃_p)
        Lambda_tilde = diag(tau_tilde);
        
        % 生成独立随机向量 y₁*,...,y_n* ~ N(0, Λ̃)
        Y_star = randn(n, p) * sqrtm(Lambda_tilde);
        
        % 计算bootstrap样本协方差矩阵
        Sigma_star = (1/n) * (Y_star' * Y_star);
        lambda_star = sort(eig(Sigma_star), 'descend');
        
        % 计算bootstrap版本的 L_n* 和 G_n*
        Ln_star_vals(b) = (n^(2/3) / sigma_tilde) * (lambda_star(1) - r_tilde);
        Gn_star_vals(b) = (n^(2/3) / sigma_tilde) * (lambda_star(1) - lambda_star(2));
    end
end