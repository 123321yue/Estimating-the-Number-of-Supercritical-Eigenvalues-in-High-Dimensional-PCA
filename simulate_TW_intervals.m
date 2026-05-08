function TW_intervals = simulate_TW_intervals(N_sim, k_max)
    % 模拟 k_max 个相邻间隔的 Tracy-Widom 分布
    % 输出: TW_intervals - N_sim × k_max 矩阵，每列对应一个间隔的模拟样本
    N = 500;  % GOE 矩阵大小
    TW_intervals = zeros(N_sim, k_max);
    for i = 1:N_sim
        G = randn(N);
        W = (G + G') / sqrt(2*N);
        e = sort(eig(W), 'descend');
        z = N^(2/3) * (e - 2);
        % 取前 k_max+1 个特征值，计算间隔
        for k = 1:k_max
            TW_intervals(i, k) = z(k) - z(k+1);
        end
    end
end