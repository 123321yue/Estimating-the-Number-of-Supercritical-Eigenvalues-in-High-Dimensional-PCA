%% 数据集统计量检验与特征值谱绘图
clear; clc;

% ==================== 参数设置 ====================
epsilon = 0.2;
N_sim = 1000;                     % 模拟次数
filename = "D:\Ljy\planS\oxford_catdog_5000_32x32_gray_norm.csv"; % 数据文件

% ==================== 读取数据 ====================
fprintf('读取数据...\n');
data = readmatrix(filename);       % 假设无表头，纯数值
Y = data;                           % n × p
Y = Y - mean(Y, 1);                  % 中心化
[n, p] = size(Y);
fprintf('数据维度: n = %d, p = %d\n', n, p);

% ==================== 模拟零分布 ====================
fprintf('模拟零分布 (N_sim = %d)...\n', N_sim);
TW_diff = simulate_TW(N_sim);        % 二维 Tracy-Widom 差值
Rn1_sim = simulate_Rn(1, N_sim);     % R_n(1) 的零分布
Rn10_sim = simulate_Rn(10, N_sim);   % R_n(10) 的零分布

% ==================== 计算统计量 ====================
fprintf('计算统计量...\n');
Tn = compute_Tn(Y, epsilon);
Rn1 = compute_Rn(Y, 1);
Rn10 = compute_Rn(Y, 10);

fprintf('Tn = %.4f, Rn1 = %.4f, Rn10 = %.4f\n', Tn, Rn1, Rn10);

% ==================== 计算 p 值 ====================
p_Tn = mean(TW_diff >= Tn);
p_Rn1 = mean(Rn1_sim >= Rn1);
p_Rn10 = mean(Rn10_sim >= Rn10);

% ==================== 特征值谱绘图 ====================
fprintf('计算特征值谱...\n');
Sigma_hat = cov(Y);
latent = eig(Sigma_hat);
latent = sort(latent, 'descend');

% 绘制前500个特征值（若 p<500 则全部绘制）
k_plot = min(100, p);
figure;
plot(1:k_plot, latent(1:k_plot), 'o-', 'LineWidth', 1.5, 'MarkerSize', 3);
xlabel('特征值索引', 'FontSize', 12);
ylabel('特征值', 'FontSize', 12);
title(sprintf('特征值谱 (n=%d, 前%d个)', n, k_plot), 'FontSize', 13);
grid on;
saveas(gcf, 'eigenvalues.png');   % 保存图片

% ==================== 输出结果 ====================
fprintf('\n================ p-values ================\n');
fprintf('   n      T_n    R_n(1)  R_n(10)\n');
fprintf('%4d    %.3f    %.3f    %.3f\n', n, p_Tn, p_Rn1, p_Rn10);