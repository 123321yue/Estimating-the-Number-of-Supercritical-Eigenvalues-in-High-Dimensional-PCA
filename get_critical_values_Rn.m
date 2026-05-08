function critical_Rn = get_critical_values_Rn(kappa, alpha, N_sim)
    % 通过模拟获取临界值
    % R_n(κ)的临界值：需要(κ+2)维Tracy-Widom分布
    Rn_vals = zeros(N_sim, 1);
    for i = 1:N_sim
        N = 1000;
        G = randn(N);
        W = (G + G') / sqrt(2*N);
        eigW = sort(eig(W), 'descend');
        scaled_eigs = N^(2/3) * (eigW - 2);
        
        % 取前(κ+2)个特征值
        zeta = scaled_eigs(1:kappa+2);
        
        % 计算R_n(κ)
        ratios = zeros(kappa, 1);
        for j = 1:kappa
            numerator = zeta(j) - zeta(j+1);
            denominator = zeta(j+1) - zeta(j+2);
            if denominator > 0
                ratios(j) = numerator / denominator;
            else
                ratios(j) = 0;
            end
        end
        Rn_vals(i) = max(ratios);
    end
    critical_Rn = quantile(Rn_vals, 1-alpha);
end