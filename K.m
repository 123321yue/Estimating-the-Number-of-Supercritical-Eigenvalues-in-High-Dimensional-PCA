%% 单个数据集的 K 值估计
clear; clc;

if isempty(gcp('nocreate'))
    parpool("Threads");
end

% ==================== 用户输入部分 ====================
filename = "D:\Ljy\planS\oxford_catdog_5000_32x32_gray_norm.csv";
epsilon = 0.2;
nu_th = 1/3;                             % 阈值法的 ν 值
target_fpr_list = [0.01,0.1];         % 多种目标虚报率
N_sim_noise = 100;                      % 噪声模拟次数
max_k = 100;                            % 最大检查间隔数
alpha = 0.05;                          % 序贯检验法控制水平

% ==================== 读取数据 ====================
fprintf('\n读取数据: %s\n', filename);
data = readmatrix(filename);
Y = data;
Y = Y - mean(Y, 1);
[n, p] = size(Y);
k_max = min(max_k, p-1);
fprintf('数据维度: n = %d, p = %d\n', n, p);

% ==================== 预模拟 TW 分布 ====================
N_sim_TW = 1000;
fprintf('模拟多维 Tracy-Widom 间隔分布...\n');
TW_intervals = simulate_TW_intervals(N_sim_TW, k_max);

% ==================== 计算数据集的 T_{n,k} 序列 ====================
fprintf('计算 T_{n,k} 序列...\n');
sigma_tilde = compute_sigma_tilde(Y, epsilon);
Sigma_hat = (1/n) * (Y' * Y);
lambda = sort(eig(Sigma_hat), 'descend');

Tnk = zeros(k_max, 1);
for k = 1:k_max
    Tnk(k) = (n^(2/3) / sigma_tilde) * (lambda(k) - lambda(k+1));
end

% ==================== 预计算噪声样本的 T_{n,k} 矩阵 ====================
fprintf('\n预计算 %d 个噪声样本的 T_{n,k} 序列...\n', N_sim_noise);
k_max_noise = k_max;   % 与数据集相同
Tnk_noise = zeros(N_sim_noise, k_max_noise);

parfor s = 1:N_sim_noise
    Y_noise = randn(n, p);
    Y_noise = Y_noise - mean(Y_noise, 1);
    sigma_tilde_noise = compute_sigma_tilde(Y_noise, epsilon);
    Sigma_hat_noise = (1/n) * (Y_noise' * Y_noise);
    lambda_noise = sort(eig(Sigma_hat_noise), 'descend');
    row = zeros(1, k_max_noise);
    for k = 1:k_max_noise
        row(k) = (n^(2/3) / sigma_tilde_noise) * (lambda_noise(k) - lambda_noise(k+1));
    end
    Tnk_noise(s, :) = row;
end

% ==================== 阈值法：对每个 target_fpr 进行校准 ====================
fprintf('\n========== 阈值法 (不同虚报率) ==========\n');
K_th_results = zeros(length(target_fpr_list), 1);
C_opt_results = zeros(length(target_fpr_list), 1);

for i = 1:length(target_fpr_list)
    target_fpr = target_fpr_list(i);
    fprintf('\n--- 目标虚报率 = %.3f ---\n', target_fpr);
    
    % 使用预计算的噪声数据校准 C
    C_opt = calibrate_C_with_noise(Tnk_noise, n, nu_th, target_fpr);
    C_opt_results(i) = C_opt;
    fprintf('选定 ν=%.2f, 最优 C=%.2f\n', nu_th, C_opt);
    
    % 计算阈值并估计 K_th
    t_n = C_opt * n^nu_th;
    K_th = 0;
    for k = 1:k_max
        if Tnk(k) < t_n
            K_th = k - 1;
            break;
        end
    end
    if K_th == 0 && k == k_max
        K_th = k_max;
    end
    K_th_results(i) = K_th;
    fprintf('阈值法 -> K_th = %d\n', K_th);
end

% ==================== 序贯检验法 ====================
p_vals = zeros(k_max, 1);
for k = 1:k_max
    p_vals(k) = mean(TW_intervals(:, k) >= Tnk(k));
end
fprintf('\n序贯检验法 (α=%.2f)...\n', alpha);
K_seq = 0;
for k = 1:k_max
    if p_vals(k) <= alpha
        K_seq = k;                    % 继续向前
    else
        break;                         % 一旦不显著，停止
    end
end
fprintf('序贯检验法 -> K_seq = %d (α=%.2f)\n', K_seq, alpha);

% ==================== 输出结果汇总 ====================
fprintf('\n================ 结果汇总 ================\n');
fprintf('数据集: %s\n', filename);
fprintf('n = %d, p = %d\n', n, p);
fprintf('序贯检验法 K_seq = %d (α=%.2f)\n', K_seq, alpha);
fprintf('\n阈值法结果:\n');
fprintf('目标虚报率\tC_opt\t\tK_th\n');
for i = 1:length(target_fpr_list)
    fprintf('%.3f\t\t%.2f\t\t%d\n', target_fpr_list(i), C_opt_results(i), K_th_results(i));
end


