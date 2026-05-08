function main_bootstrap_experiments2()
       % 启动并行池
    if isempty(gcp('nocreate'))
        parpool('local'); % 使用本地核心
    end

    % 实验参数
    epsilon = 0.2;  % 分离参数
    B = 500;        % bootstrap重抽样次数
    m = 30000; % 真实分布计算样本数
    b = 600; % bootstrap评估样本数
    fprintf('\n\n实验2: 偏差估计 (Bias Estimation)\n');
    fprintf('参数: n=500, p=600, B=%d\n', B);
    
    % 偏差估计的实验设置
    bias_experiments = {
        struct('n', 500, 'p', 600, 'x_dist', 'N(0,1)', 'lambda1', 1.0, 'lambda2', 1.0);
        struct('n', 500, 'p', 600, 'x_dist', 'N(0,1)', 'lambda1', 1.1, 'lambda2', 1.0);
        struct('n', 500, 'p', 600, 'x_dist', 'N(0,1)', 'lambda1', 1.2, 'lambda2', 1.0);
        struct('n', 500, 'p', 600, 'x_dist', 'N(0,1)', 'lambda1', 1.2, 'lambda2', 1.1);
        struct('n', 500, 'p', 600, 'x_dist', 't10/√var(t10)', 'lambda1', 1.0, 'lambda2', 1.0);
        struct('n', 500, 'p', 600, 'x_dist', 't10/√var(t10)', 'lambda1', 1.1, 'lambda2', 1.0);
        struct('n', 500, 'p', 600, 'x_dist', 't10/√var(t10)', 'lambda1', 1.2, 'lambda2', 1.0);
        struct('n', 500, 'p', 600, 'x_dist', 't10/√var(t10)', 'lambda1', 1.2, 'lambda2', 1.1);
    };
    
    % 运行偏差估计实验
    results_bias = cell(length(bias_experiments), 1);
    for i = 1:length(bias_experiments)
        exp = bias_experiments{i};
        fprintf('\n实验: %s分布, λ1=%.1f, λ2=%.1f\n', ...
            exp.x_dist, exp.lambda1, exp.lambda2);
        
        results_bias{i} = run_bias_estimation(exp, epsilon, B, m, b);
    end
    
    % 显示结果
    display_bias_results(results_bias, bias_experiments);
end    
