function Y = generate_data_spiked(n, p, lambda1, dist_type)
    % 生成尖峰谱的数据
    % Σ = diag(λ₁, 1, ..., 1)
    
    Sigma = diag([lambda1, ones(1, p-1)]);
    Sigma_sqrt = sqrtm(Sigma);
    
    if strcmp(dist_type, 'normal')
        X = randn(n, p);
    elseif strcmp(dist_type, 't10')
        X = trnd(10, n, p) / sqrt(10/(10-2));
    else
        error('Unknown distribution type');
    end
    
    Y = X * Sigma_sqrt;
end