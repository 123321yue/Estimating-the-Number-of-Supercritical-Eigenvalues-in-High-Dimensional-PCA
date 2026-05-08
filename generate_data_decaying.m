function Y = generate_data_decaying(n, p, lambda1, c, dist_type)
    % 生成衰减谱的数据
    % λ_j(Σ) = 1 for j=2,...,151, λ_j(Σ) = j^{-c} for j=152,...,p
    
    % 构造特征值向量
    eigenvalues = zeros(p, 1);
    eigenvalues(1) = lambda1;
    
    % 第2到151个特征值为1
    eigenvalues(2:min(151, p)) = 1;
    
    % 第152到p个特征值按j^{-c}衰减
    if p > 151
        j_vals = (152:p)';
        eigenvalues(152:p) = j_vals.^(-c);
    end
    
    % 确保特征值非负
    eigenvalues = max(eigenvalues, 1e-10);
    
    % 构造对角协方差矩阵
    Sigma = diag(eigenvalues);
    Sigma_sqrt = sqrt(Sigma);  % 对角矩阵的平方根就是元素开方
    
    % 生成X矩阵
    if strcmp(dist_type, 'normal')
        X = randn(n, p);
    elseif strcmp(dist_type, 't10')
        % 标准化的t_10分布
        X = trnd(10, n, p) / sqrt(10/(10-2));
    else
        error('Unknown distribution type');
    end
    
    % 生成Y
    Y = X * Sigma_sqrt;
end
