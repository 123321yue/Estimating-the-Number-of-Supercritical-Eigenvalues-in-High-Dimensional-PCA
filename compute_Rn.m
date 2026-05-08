function Rn = compute_Rn(Y, kappa)
    % 计算Onatski统计量 R_n(κ)
    
    % 计算样本协方差矩阵特征值
    [n, ~] = size(Y);
    Sigma_hat = (1/n) * (Y' * Y);
    lambda_hat = sort(eig(Sigma_hat), 'descend');
    
    % 计算最大比值
    ratios = zeros(kappa, 1);
    for j = 1:kappa
        numerator = lambda_hat(j) - lambda_hat(j+1);
        denominator = lambda_hat(j+1) - lambda_hat(j+2);
        if denominator > 0
            ratios(j) = numerator / denominator;
        else
            ratios(j) = 0;
        end
    end
    
    Rn = max(ratios);
end