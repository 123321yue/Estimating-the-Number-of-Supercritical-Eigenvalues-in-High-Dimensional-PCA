%% 偏差估计实验
function result = run_bias_estimation(exp, epsilon, B, m, b)
    % 运行偏差估计实验
    % 输入:
    %   exp - 实验参数结构体
    %   epsilon - 分离参数
    %   B - bootstrap重抽样次数
    %   m - 真实分布计算样本数 (论文中为30000)
    %   b - bootstrap评估样本数 (论文中为600)

    n = exp.n;
    p = exp.p;
    x_dist = exp.x_dist;
    lambda1 = exp.lambda1;
    lambda2 = exp.lambda2;
    
    % 构造总体协方差矩阵 Σ = diag(λ₁, λ₂, 1,...,1)
    eigenvalues = ones(p, 1);
    eigenvalues(1) = lambda1;
    eigenvalues(2) = lambda2;
    Sigma = generate_Sigma2(p, diag(eigenvalues));
    Sigma_sqrt = sqrtm(Sigma);
    
    % 真实偏差: E[λ₁(Σ̂)] - λ₁(Σ)
    % 储存真实值
    lambda1_hat_vals = zeros(m, 1);
    % 保存前b个Y矩阵用于bootstrap
    Y_cell = cell(b, 1);
    
    fprintf('   计算真实偏差...\n');
    parfor i = 1:m
        X = generate_X(n, p, x_dist);
        Y = X * Sigma_sqrt;

        % 保存前b个Y矩阵用于bootstrap
        if i <= b
            temp_cell = cell(1);
            temp_cell{1} = Y;
            Y_cell{i} = temp_cell{1}; % 通过中间变量赋值
        end

        Sigma_hat = (1/n) * (Y' * Y);
        lambda_hat = sort(eig(Sigma_hat), 'descend');
        lambda1_hat_vals(i) = lambda_hat(1);
    end
    true_bias = mean(lambda1_hat_vals) - lambda1;
    
    bias_boot_vals = zeros(b, 1);
    
    fprintf('  进行bootstrap估计 (对前%d个样本，每个样本%d次重抽样)...\n', b, B);
    
    % 对前b个样本进行bootstrap估计
    parfor i = 1:b
        % 从已保存的Y矩阵中取出第i个
        Y = Y_cell{i};
        
        % 使用bootstrap估计偏差
        bias_boot_vals(i) = estimate_bias_by_bootstrap(Y, epsilon, B);
        
    end
    
    % 汇总结果
    result = struct();
    result.true_bias = true_bias;
    result.boot_bias_mean = mean(bias_boot_vals);
    result.boot_bias_std = std(bias_boot_vals);
end
