%% 计算真实参数 r_n 和 σ_n
function [r_n, sigma_n] = compute_parameters(Sigma, n, p)
    % 计算真实的 r_n 和 σ_n

    % 获取总体特征值（按降序排列）
    lambda = sort(eig(Sigma), 'descend');

    y_n = p / n;
    
    % 步骤1: 计算 ξ_{n,0}
    % 求解方程: (1/p) * Σ_{j=1}^{p} (λ_j * ξ / (1 - λ_j * ξ))² = n/p
    xi_n0 = compute_xi_n0(lambda, y_n);
    
    % 步骤2: 计算 r_n
    integrand = (lambda * xi_n0) ./ (1 - lambda * xi_n0);
    integral_term = mean(integrand);
    r_n = (1 / xi_n0) * (1 + y_n * integral_term);
    
    % 步骤3: 计算 σ_n
    integrand = ((lambda * xi_n0) ./ (1 - lambda * xi_n0)).^3;
    integral_term = mean(integrand);
    sigma_cubed = (1 / xi_n0^3) * (1 + y_n * integral_term);
    sigma_n = sigma_cubed^(1/3);
end