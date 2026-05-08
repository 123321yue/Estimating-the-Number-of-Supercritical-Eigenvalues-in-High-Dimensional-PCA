function tau_tilde = compute_tau_hat(Y, epsilon)
    % 输入: Y为n×p数据矩阵，epsilon为分离参数
    
    [n, p] = size(Y);
    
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

end