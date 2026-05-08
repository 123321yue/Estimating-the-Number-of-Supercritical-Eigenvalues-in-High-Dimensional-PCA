function main_bootstrap_experiments1()
    % 启动并行池
    if isempty(gcp('nocreate'))
        parpool('local'); % 使用本地核心
    end

    % 实验参数
    epsilon = 0.2;  % 分离参数
    B = 500; % bootstrap重抽样次数
    m = 30000; % 真实分布计算样本数
    b = 600; % bootstrap评估样本数
    fprintf('分布近似实验 (Distributional Approximation)\n');
    fprintf('参数: n=500, p=300, B=%d\n', B);
    
    % 设置实验条件
    experiments = {
        struct('n', 500, 'p', 300, 'x_dist', 'N(0,1)', 'type', 'a');
        struct('n', 500, 'p', 300, 'x_dist', 'N(0,1)', 'type', 'b');
        struct('n', 500, 'p', 300, 'x_dist', 'N(0,1)', 'type', 'c');
        struct('n', 500, 'p', 300, 'x_dist', 't10/√var(t10)', 'type', 'a');
        struct('n', 500, 'p', 300, 'x_dist', 't10/√var(t10)', 'type', 'b');
        struct('n', 500, 'p', 300, 'x_dist', 't10/√var(t10)', 'type', 'c');
    };
    
    % 运行分布近似实验
    results_dist = cell(length(experiments), 1);
    for i = 1:length(experiments)
        exp = experiments{i};
        fprintf('\n实验 %d/%d: %s分布, Sigma类型: %s\n', ...
            i, length(experiments), exp.x_dist, exp.type);
        
        results_dist{i} = run_distribution_approximation(exp, epsilon, B, m, b);
    end
    
    % 显示结果
    display_distribution_results(results_dist, experiments);
end