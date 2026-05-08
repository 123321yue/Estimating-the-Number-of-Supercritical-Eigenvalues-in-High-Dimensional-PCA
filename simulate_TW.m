function TW_diff = simulate_TW(N_sim)
    % 模拟二维 Tracy-Widom 的差值
    TW_diff = zeros(N_sim, 1);
    for i = 1:N_sim
        N = 1000; % 用大矩阵近似极限
        G = randn(N);
        W = (G + G') / sqrt(2*N); % GOE
        e = sort(eig(W), 'descend');
        z = N^(2/3) * (e - 2);
        TW_diff(i) = z(1) - z(2);
    end
end
