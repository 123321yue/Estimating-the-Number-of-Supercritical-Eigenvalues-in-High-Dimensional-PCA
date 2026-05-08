function critical_Tn = get_critical_values_Tn(alpha, N_sim)
    % 通过模拟获取临界值
    % T_n的临界值：二维Tracy-Widom分布的差值分位数
    TW_diff = zeros(N_sim, 1);
    for i = 1:N_sim
        % 生成GOE矩阵 (使用较大的N近似)
        N = 1000;
        G = randn(N);
        W = (G + G') / sqrt(2*N);  % GOE矩阵
        
        % 计算特征值
        eigW = sort(eig(W), 'descend');
        
        % 计算归一化后的特征值
        scaled_eigs = N^(2/3) * (eigW - 2);
        
        % 取前两个的差值
        TW_diff(i) = scaled_eigs(1) - scaled_eigs(2);
    end
    critical_Tn = quantile(TW_diff, 1-alpha);
end