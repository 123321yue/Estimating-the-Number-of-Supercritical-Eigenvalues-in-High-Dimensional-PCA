function main_experiment()
    % 设置参数
    n = 600;
    p = 400;
    epsilon = 0.2;
    alpha = 0.05;
    n_trials = 800;
    N_sim = 1000;  % 用于计算临界值的模拟次数

    % λ₁的取值范围
    lambda1_vals = linspace(1, 3.5, 11);
    n_lambda = length(lambda1_vals);
    
    % 获取临界值
    fprintf('计算临界值...\n');
    critical_Tn = get_critical_values_Tn(alpha, N_sim);
    critical_Rn1 = get_critical_values_Rn(1, alpha, N_sim);
    critical_Rn10 = get_critical_values_Rn(10, alpha, N_sim);
    
    fprintf('临界值:\n');
    fprintf('T_n: %.4f\n', critical_Tn);
    fprintf('R_n(1): %.4f\n', critical_Rn1);
    fprintf('R_n(10): %.4f\n', critical_Rn10);
    
    % 创建图形窗口
    figure('Position', [100, 100, 1200, 800]);
    
    % 实验1: 尖峰谱 + 正态分布 (左上)
    fprintf('\n实验1: 尖峰谱 + 正态分布\n');
    [rejection_Tn1, rejection_Rn1_1, rejection_Rn10_1] = ...
        run_experiment(n, p, epsilon, alpha, n_trials, ...
        lambda1_vals, critical_Tn, critical_Rn1, critical_Rn10, ...
        'spiked', 'normal',0);
    
    subplot(2, 2, 1);
    plot_experiment_results(lambda1_vals, rejection_Tn1, rejection_Rn1_1, rejection_Rn10_1, ...
        n, p, alpha, 'Spiked Spectrum with $x_{11} \sim \mathcal{N}(0,1)$', ...
        1.5129, 2.2693);  % 尖峰谱的H0和H1边界
    
    % 实验2: 尖峰谱 + t10分布 (右上)
    fprintf('\n实验2: 尖峰谱 + t10分布\n');
    [rejection_Tn2, rejection_Rn1_2, rejection_Rn10_2] = ...
        run_experiment(n, p, epsilon, alpha, n_trials, ...
        lambda1_vals, critical_Tn, critical_Rn1, critical_Rn10, ...
        'spiked', 't10',0);
    
    subplot(2, 2, 2);
    plot_experiment_results(lambda1_vals, rejection_Tn2, rejection_Rn1_2, rejection_Rn10_2, ...
        n, p, alpha, 'Spiked Spectrum with $x_{11} \sim t_{10}/\sqrt{\mathrm{var}(t_{10})}$', ...
        1.5129, 2.2693);  % 尖峰谱的H0和H1边界
    
    % 实验3: 衰减谱(c=1) + 正态分布 (左下)
    fprintf('\n实验3: 衰减谱(c=1) + 正态分布\n');
    [rejection_Tn3, rejection_Rn1_3, rejection_Rn10_3] = ...
        run_experiment(n, p, epsilon, alpha, n_trials, ...
        lambda1_vals, critical_Tn, critical_Rn1, critical_Rn10, ...
        'decaying', 'normal', 1.0);
    
    subplot(2, 2, 3);
    plot_experiment_results(lambda1_vals, rejection_Tn3, rejection_Rn1_3, rejection_Rn10_3, ...
        n, p, alpha, 'Decaying Spectrum with $x_{11} \sim \mathcal{N}(0,1)$, $c=1$', ...
        1.2505, 1.8758);  % 衰减谱c=1的H0和H1边界
    
    % 实验4: 衰减谱(c=0.5) + 正态分布 (右下)
    fprintf('\n实验4: 衰减谱(c=0.5) + 正态分布\n');
    [rejection_Tn4, rejection_Rn1_4, rejection_Rn10_4] = ...
        run_experiment(n, p, epsilon, alpha, n_trials, ...
        lambda1_vals, critical_Tn, critical_Rn1, critical_Rn10, ...
        'decaying', 'normal', 0.5);
    
    subplot(2, 2, 4);
    plot_experiment_results(lambda1_vals, rejection_Tn4, rejection_Rn1_4, rejection_Rn10_4, ...
        n, p, alpha, 'Decaying Spectrum with $x_{11} \sim \mathcal{N}(0,1)$, $c=0.5$', ...
        1.2507, 1.8760);  % 衰减谱c=0.5的H0和H1边界
    
    % 保存结果
    results_all = struct();
    results_all.lambda1_vals = lambda1_vals;
    results_all.exp1 = struct('Tn', rejection_Tn1, 'Rn1', rejection_Rn1_1, 'Rn10', rejection_Rn10_1);
    results_all.exp2 = struct('Tn', rejection_Tn2, 'Rn1', rejection_Rn1_2, 'Rn10', rejection_Rn10_2);
    results_all.exp3 = struct('Tn', rejection_Tn3, 'Rn1', rejection_Rn1_3, 'Rn10', rejection_Rn10_3);
    results_all.exp4 = struct('Tn', rejection_Tn4, 'Rn1', rejection_Rn1_4, 'Rn10', rejection_Rn10_4);
    
    save('all_experiment_results.mat', 'results_all');
    fprintf('\n所有实验完成。结果保存到 all_experiment_results.mat\n');
end
