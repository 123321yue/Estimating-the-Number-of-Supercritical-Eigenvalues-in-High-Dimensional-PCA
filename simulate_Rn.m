function Rn_sim = simulate_Rn(kappa, N_sim)
    % 模拟 R_n(κ) 统计量
    Rn_sim = zeros(N_sim, 1);
    for i = 1:N_sim
        N = 1000;
        G = randn(N);
        W = (G + G') / sqrt(2*N);
        e = sort(eig(W), 'descend');
        z = N^(2/3) * (e - 2);
        z = z(1:kappa+2); % 取前 (κ+2) 个
        ratios = zeros(kappa, 1);
        for j = 1:kappa
            num = z(j) - z(j+1);
            den = z(j+1) - z(j+2);
            if den > 0
                ratios(j) = num / den;
            else
                ratios(j) = 0;
            end
        end
        Rn_sim(i) = max(ratios);
    end
end