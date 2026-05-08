function Y = generate_data(n, p, lambda1, lambda2, lambda3)
    % 生成数据
    % Σ = diag(λ1, λ2, λ3, 1, ..., 1)
    Sigma = diag([lambda1, lambda2, lambda3, ones(1, p-3)]);
    Sigma_sqrt = sqrtm(Sigma);
    X = randn(n, p);    
    Y = X * Sigma_sqrt;
end
