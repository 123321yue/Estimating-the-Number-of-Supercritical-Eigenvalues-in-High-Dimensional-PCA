function [Tn, xi_hat, sigma_tilde,tau_tilde] = compute_Tn(Y, epsilon)
    % 输入: Y为n×p数据矩阵，epsilon为分离参数
    % 输出: Tn统计量，以及估计的xi_hat和sigma_tilde
    
    [n, p] = size(Y);
    y_n = p/n;
    
    % 1. 计算样本协方差矩阵及其特征值
    Sigma_hat = (1/n) * (Y' * Y);
    lambda_hat = sort(eig(Sigma_hat), 'descend');
    lambda1 = lambda_hat(1);
    lambda2 = lambda_hat(2);
    
    % 2. 估计ξ_n 
    companion = (1/n) * (Y * Y');
    comp_eigs = sort(eig(companion), 'descend');
    if lambda1 > lambda2
        z = lambda1;
        s_tilde = sum(1 ./ (comp_eigs(2:end) - z))/n;
        xi_hat = -s_tilde;
    else
        z = lambda1 + 1;
        s_tilde = sum(1 ./ (comp_eigs(2:end) - z))/n;
        xi_hat = -s_tilde;
    end
    
    % 3. 使用QuEST估计总体特征值分布H_n
    [~, ~, tau_hat, ~, ~, ~, ~, ~] = QuESTimate(Y);
    b_tilde = 1 / (xi_hat * (1 + epsilon));
    tau_tilde = min(tau_hat, b_tilde);     % 对QuEST估计的特征值进行截断
    
    % 4. 估计σ_n
    integrand = ((tau_tilde * xi_hat) ./ (1 - tau_tilde * xi_hat)).^3;
    integral_term = mean(integrand);
    sigma_tilde_cubed = (1/xi_hat^3) * (1 + y_n * integral_term);
    sigma_tilde = sigma_tilde_cubed^(1/3);
    
    % 5. 计算T_n统计量
    Tn = (n^(2/3) / sigma_tilde) * (lambda1 - lambda2);
end