%% 分布近似实验
function result = run_distribution_approximation(exp, epsilon, B, m, b)
    % 运行分布近似实验
    % 输入:
    %   exp - 实验参数结构体
    %   epsilon - 分离参数
    %   B - bootstrap重抽样次数
    %   m - 真实分布计算样本数
    %   b - bootstrap评估样本数
    
    n = exp.n;
    p = exp.p;
    x_dist = exp.x_dist;
    Sigma_type = exp.type;
    
    % 生成总体协方差矩阵 Σ
    Sigma = generate_Sigma(p, Sigma_type);
    Sigma_sqrt = sqrtm(Sigma);
    
    % 存储真实统计量
    Ln_vals = zeros(m, 1);
    Gn_vals = zeros(m, 1);
    
    % 真实值计算所需的参数
    [r_n_true, sigma_n_true] = compute_parameters(Sigma, n, p);
    
    % 保存前b个Y矩阵用于bootstrap
    Y_cell = cell(b, 1);
    
    fprintf('  计算真实分布 (%d个样本)...\n', m);
    
    % 计算真实分布
    parfor i = 1:m
        % 生成数据
        X = generate_X(n, p, x_dist);
        Y = X * Sigma_sqrt;
        
        % 保存前b个Y矩阵用于bootstrap
        if i <= b
            temp_cell = cell(1);
            temp_cell{1} = Y;
            Y_cell{i} = temp_cell{1}; % 通过中间变量赋值
        end
        
        % 计算样本协方差矩阵及其特征值
        Sigma_hat = (1/n) * (Y' * Y);
        lambda_hat = sort(eig(Sigma_hat), 'descend');
        
        % 计算 L_n 和 G_n
        Ln_vals(i) = (n^(2/3) / sigma_n_true) * (lambda_hat(1) - r_n_true);
        Gn_vals(i) = (n^(2/3) / sigma_n_true) * (lambda_hat(1) - lambda_hat(2));
    end
    
    % 计算真实分布的统计量
    Ln_true_mean = mean(Ln_vals);
    Ln_true_std = std(Ln_vals);
    Ln_true_q95 = quantile(Ln_vals, 0.95);
    
    Gn_true_mean = mean(Gn_vals);
    Gn_true_std = std(Gn_vals);
    Gn_true_q95 = quantile(Gn_vals, 0.95);
    
    % 存储bootstrap结果
    Ln_boot_mean = zeros(b, 1);
    Ln_boot_std = zeros(b, 1);
    Ln_boot_q95 = zeros(b, 1);
    Gn_boot_mean = zeros(b, 1);
    Gn_boot_std = zeros(b, 1);
    Gn_boot_q95 = zeros(b, 1);

    fprintf('  进行bootstrap估计 (对前%d个样本，每个样本%d次重抽样)...\n', b, B);
    
    % 对前b个样本进行bootstrap
    parfor i = 1:b
        % 从已保存的Y矩阵中取出第i个
        Y = Y_cell{i};
        
        % 运行bootstrap算法
        [Ln_star_vals, Gn_star_vals] = run_bootstrap_algorithm(Y, epsilon, B);
        
        % 存储bootstrap统计量
        Ln_boot_mean(i) = mean(Ln_star_vals);
        Ln_boot_std(i) = std(Ln_star_vals);
        Ln_boot_q95(i) = quantile(Ln_star_vals, 0.95);
        
        Gn_boot_mean(i) = mean(Gn_star_vals);
        Gn_boot_std(i) = std(Gn_star_vals);
        Gn_boot_q95(i) = quantile(Gn_star_vals, 0.95);
    end
    
    % 计算覆盖概率（使用前b个样本的真实值和bootstrap分位数比较）
    coverage_Ln = mean(Ln_vals(1:b) <= Ln_boot_q95);
    coverage_Gn = mean(Gn_vals(1:b) <= Gn_boot_q95);
    
    % 汇总结果
    result = struct();
    result.Ln_true = struct('mean', Ln_true_mean, 'std', Ln_true_std, 'q95', Ln_true_q95);
    result.Gn_true = struct('mean', Gn_true_mean, 'std', Gn_true_std, 'q95', Gn_true_q95);
    result.Ln_boot = struct('mean', mean(Ln_boot_mean), 'mean_std', std(Ln_boot_mean), ...
                           'std', mean(Ln_boot_std), 'std_std', std(Ln_boot_std), ...
                           'coverage', coverage_Ln);
    result.Gn_boot = struct('mean', mean(Gn_boot_mean), 'mean_std', std(Gn_boot_mean), ...
                           'std', mean(Gn_boot_std), 'std_std', std(Gn_boot_std), ...
                           'coverage', coverage_Gn);
end