%% 模拟实验：超临界特征值个数 K 估计的性能评估
clear; clc;

if isempty(gcp('nocreate'))
    parpool("Threads");
end

% ==================== 参数设置 ====================
p = 1000;                      % 维度
n = 3000;                     % 样本量
K_true = 5;                   % 真实超临界特征值个数
spike_strengths = [5.7,4.4,3.4,2.6,2];  % 尖峰强度（已通过方程确保超临界）
noise = 1;
epsilon = 0.2;                % 分离参数
n_repeat = 100;               % 重复次数

% 方法参数
alpha_seq = 0.05;             % 序贯检验显著性水平
nu_th = 1/3;                  % 阈值法指数
q_list = [0.01, 0.05, 0.1, 0.2, 0.3, 0.4];
k_max_sim = 15;               % 最大检查间隔数（应大于可能的最大 K）

% ==================== 预模拟 Tracy-Widom 间隔分布 ====================
fprintf('预模拟 Tracy-Widom 分布...\n');
N_sim_TW = 1000;
TW_intervals = simulate_TW_intervals(N_sim_TW, k_max_sim);

% ==================== 预校准阈值法常数 C ====================
fprintf('预校准阈值法常数 C...\n');
N_noise = 100;
Tnk_noise = zeros(N_noise, k_max_sim);
parfor s = 1:N_noise
    Y_noise = randn(n, p);
    Y_noise = Y_noise - mean(Y_noise, 1);
    sigma_tilde_noise = compute_sigma_tilde(Y_noise, epsilon);
    Sigma_hat_noise = (1/n) * (Y_noise' * Y_noise);
    lambda_noise = sort(eig(Sigma_hat_noise), 'descend');
    for k = 1:k_max_sim
        Tnk_noise(s, k) = (n^(2/3) / sigma_tilde_noise) * (lambda_noise(k) - lambda_noise(k+1));
    end
end
C_opt = zeros(length(q_list), 1);
for i = 1:length(q_list)
    C_opt(i) = calibrate_C_with_noise(Tnk_noise, n, nu_th, q_list(i));
end
fprintf('C_opt: '); fprintf('%.2f ', C_opt); fprintf('\n');

% ==================== 主实验循环 ====================
K_seq_all = zeros(n_repeat, 1);
K_th_all = zeros(n_repeat, length(q_list));
acc_seq = zeros(n_repeat, 1);          % 序贯检验准确率标志
acc_th = zeros(n_repeat, length(q_list)); % 阈值法准确率标志

for rep = 1:n_repeat
    if mod(rep, 20) == 0
        fprintf('进度: %d/%d\n', rep, n_repeat);
    end
    
    % 生成数据（尖峰协方差模型）
    tau = [spike_strengths, noise * ones(1, p - K_true)];
    Sigma = diag(tau);
    X = randn(n, p);
    Y = X * sqrtm(Sigma);
    Y = Y - mean(Y, 1);
    
    % 计算样本协方差及特征值
    Sigma_hat = (1/n) * (Y' * Y);
    lambda = sort(eig(Sigma_hat), 'descend');
    sigma_tilde = compute_sigma_tilde(Y, epsilon);
    
    Tnk = zeros(k_max_sim, 1);
    for k = 1:k_max_sim
        Tnk(k) = (n^(2/3) / sigma_tilde) * (lambda(k) - lambda(k+1));
    end
    
    % ---------- 序贯检验法 ----------
    p_vals = zeros(k_max_sim, 1);
    for k = 1:k_max_sim
        p_vals(k) = mean(TW_intervals(:, k) >= Tnk(k));
    end
    K_seq = 0;
    for k = 1:k_max_sim
        if p_vals(k) <= alpha_seq
            K_seq = k;
        else
            break;
        end
    end
    K_seq_all(rep) = K_seq;
    acc_seq(rep) = (K_seq == K_true);
    
    % ---------- 阈值法（多个 q）----------
    for i = 1:length(q_list)
        t_n = C_opt(i) * n^nu_th;
        K_th = 0;
        for k = 1:k_max_sim
            if Tnk(k) < t_n
                K_th = k - 1;
                break;
            end
        end
        if K_th == 0 && k == k_max_sim
            K_th = k_max_sim;
        end
        K_th_all(rep, i) = K_th;
        acc_th(rep, i) = (K_th == K_true);
    end
end

% ==================== 输出结果 ====================
fprintf('\n========== K 估计结果 (p=%d, n=%d, 真实K=%d) ==========\n', p, n, K_true);
fprintf('序贯检验: 平均K=%.2f, 偏差=%.2f, MSE=%.2f, 准确率=%.2f%%\n', ...
    mean(K_seq_all), mean(K_seq_all)-K_true, mean((K_seq_all-K_true).^2), mean(acc_seq)*100);
for i = 1:length(q_list)
    K_mean = mean(K_th_all(:, i));
    bias = K_mean - K_true;
    mse = mean((K_th_all(:, i) - K_true).^2);
    acc = mean(acc_th(:, i)) * 100;
    fprintf('阈值法 q=%.3f: 平均K=%.2f, 偏差=%.2f, MSE=%.2f, 准确率=%.2f%%\n', ...
        q_list(i), K_mean, bias, mse, acc);
end

