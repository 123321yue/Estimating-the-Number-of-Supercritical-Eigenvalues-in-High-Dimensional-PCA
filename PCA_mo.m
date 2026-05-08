%% 模拟分类实验：估计 K 并进行 PCA 降维
clear; clc;
rng(2025);

if isempty(gcp('nocreate'))
    parpool("Threads");
end

% ==================== 参数设置 ====================
p = 800;                % 维度
n_per_class = 1200;     % 每类样本量
n_total = 2 * n_per_class;  % 总样本量
K = 5;             
spike_class0 = [5.7,4.4,3.4,2.6,2];   % 类别0尖峰强度
spike_class1 = [14.2,9.2,5.9,3.8,2.4];   % 类别1尖峰强度
noise = 1;
epsilon = 0.2;          % 分离参数
n_repeat = 100;         % 重复次数
train_ratio = 0.7;      % 训练集比例

% K估计相关参数
alpha_seq = 0.05;       % 序贯检验显著性水平
nu_th = 1/3;            % 阈值法指数
k_max_sim = 15;         % 最大检查间隔数

% 预设的 C 值
C_preset = [0.38,0.28];
C_01 = C_preset(1);     % q=0.01 对应的 C
C_01_loose = C_preset(2); % q=0.1 对应的 C

% ==================== 预模拟 Tracy-Widom 间隔分布 ====================
fprintf('预模拟 Tracy-Widom 分布...\n');
N_sim_TW = 1000;
TW_intervals = simulate_TW_intervals(N_sim_TW, k_max_sim);

% 定义分类器列表（包含名称和核函数）
classifiers = {
    'svm_linear', 'linear';
    'svm_rbf',    'rbf';
    'logistic',   '';
    'nb',         ''
};
n_classifiers = size(classifiers, 1);

% 用于存储每种分类器的准确率（维度 n_repeat x n_classifiers）
acc_orig_all = zeros(n_repeat, n_classifiers);
acc_seq_all = zeros(n_repeat, n_classifiers);
acc_th01_all = zeros(n_repeat, n_classifiers);
acc_th01_loose_all = zeros(n_repeat, n_classifiers);

% 存储每次重复的K估计值（可选）
K_seq_est = zeros(n_repeat, 1);
K_th01_est = zeros(n_repeat, 1);
K_th01_loose_est = zeros(n_repeat, 1);

% ==================== 主循环（按重复次数） ====================
offset_signal = 1;
for rep = 1:n_repeat
    if mod(rep, 10) == 0
        fprintf('进度: %d/%d\n', rep, n_repeat);
    end
    
    % ---------- 1. 生成二分类数据（协方差不同，均值不同） ----------
    Sigma0 = diag([spike_class0, noise * ones(1, p - K)]);
    Sigma1 = diag([spike_class1, noise * ones(1, p - K)]);
    X0 = randn(n_per_class, p) * sqrtm(Sigma0);
    X1 = randn(n_per_class, p) * sqrtm(Sigma1);
    offset_vec = zeros(1, p);
    offset_vec(1:K) = offset_signal;
    X1 = X1 + offset_vec;
    Y = [X0; X1];
    labels = [zeros(n_per_class,1); ones(n_per_class,1)];
    idx = randperm(n_total);
    Y = Y(idx, :);
    labels = labels(idx);
    labels = labels + 1;   % 转为 1/2
    
    % ---------- 2. 基于混合数据估计 K ----------
    Sigma_hat = (1/n_total) * (Y' * Y);
    lambda = sort(eig(Sigma_hat), 'descend');
    sigma_tilde = compute_sigma_tilde(Y, epsilon);
    
    Tnk = zeros(k_max_sim, 1);
    for k = 1:k_max_sim
        Tnk(k) = (n_total^(2/3) / sigma_tilde) * (lambda(k) - lambda(k+1));
    end
    
    % 序贯检验法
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
    K_seq_est(rep) = K_seq;
    
    % 阈值法（q=0.01 和 q=0.1）
    t_n01 = C_01 * n_total^nu_th;
    t_n01_loose = C_01_loose * n_total^nu_th;
    K_th01 = 0;
    K_th01_loose = 0;
    for k = 1:k_max_sim
        if Tnk(k) < t_n01 && K_th01 == 0
            K_th01 = k - 1;
        end
        if Tnk(k) < t_n01_loose && K_th01_loose == 0
            K_th01_loose = k - 1;
        end
    end
    if K_th01 == 0 && k == k_max_sim
        K_th01 = k_max_sim;
    end
    if K_th01_loose == 0 && k == k_max_sim
        K_th01_loose = k_max_sim;
    end
    K_th01_est(rep) = K_th01;
    K_th01_loose_est(rep) = K_th01_loose;
    
    % ---------- 3. PCA 降维（基于全体数据） ----------
    [coeff, score, ~] = pca(Y);
    
    % ---------- 4. 划分训练/测试集（固定划分，对所有分类器一致） ----------
    cv = cvpartition(labels, 'HoldOut', 1 - train_ratio);
    idxTrain = training(cv);
    idxTest = test(cv);
    labels_train = labels(idxTrain);
    labels_test = labels(idxTest);
    
    % ---------- 5. 对每个分类器分别评估 ----------
    for c = 1:n_classifiers
        classifier_name = classifiers{c,1};
        kernel = classifiers{c,2};
        
        % 确定基础类型（用于 train_classifier）
        if startsWith(classifier_name, 'svm')
            base_type = 'svm';
        else
            base_type = classifier_name;
        end
        
        % 原始高维数据分类
        mdl_orig = train_classifier(Y(idxTrain,:), labels_train, base_type, kernel);
        pred_orig = predict(mdl_orig, Y(idxTest,:));
        acc_orig_all(rep, c) = sum(pred_orig == labels_test) / length(labels_test);
        
        % 序贯检验降维分类
        K_use_seq = max(1, min(K_seq, size(score,2)));
        X_train_seq = score(idxTrain, 1:K_use_seq);
        X_test_seq = score(idxTest, 1:K_use_seq);
        mdl_seq = train_classifier(X_train_seq, labels_train, base_type, kernel);
        pred_seq = predict(mdl_seq, X_test_seq);
        acc_seq_all(rep, c) = sum(pred_seq == labels_test) / length(labels_test);
        
        % 阈值法 q=0.01 降维分类
        K_use_th01 = max(1, min(K_th01, size(score,2)));
        X_train_th01 = score(idxTrain, 1:K_use_th01);
        X_test_th01 = score(idxTest, 1:K_use_th01);
        mdl_th01 = train_classifier(X_train_th01, labels_train, base_type, kernel);
        pred_th01 = predict(mdl_th01, X_test_th01);
        acc_th01_all(rep, c) = sum(pred_th01 == labels_test) / length(labels_test);
        
        % 阈值法 q=0.1 降维分类
        K_use_loose = max(1, min(K_th01_loose, size(score,2)));
        X_train_loose = score(idxTrain, 1:K_use_loose);
        X_test_loose = score(idxTest, 1:K_use_loose);
        mdl_loose = train_classifier(X_train_loose, labels_train, base_type, kernel);
        pred_loose = predict(mdl_loose, X_test_loose);
        acc_th01_loose_all(rep, c) = sum(pred_loose == labels_test) / length(labels_test);
    end
end

% ==================== 输出结果 ====================
for c = 1:n_classifiers
    classifier_name = classifiers{c,1};
    kernel = classifiers{c,2};
    fprintf('\n========== 分类器: %s ', classifier_name);
    if startsWith(classifier_name, 'svm')
        fprintf('(核函数: %s) ', kernel);
    end
    fprintf('==========\n');
    fprintf('原始高维数据: 准确率 %.2f%% ± %.2f%%\n', mean(acc_orig_all(:,c))*100, std(acc_orig_all(:,c))*100);
    fprintf('序贯检验降维: 准确率 %.2f%% ± %.2f%%\n', mean(acc_seq_all(:,c))*100, std(acc_seq_all(:,c))*100);
    fprintf('阈值法 q=0.01 降维: 准确率 %.2f%% ± %.2f%%\n', mean(acc_th01_all(:,c))*100, std(acc_th01_all(:,c))*100);
    fprintf('阈值法 q=0.1 降维: 准确率 %.2f%% ± %.2f%%\n', mean(acc_th01_loose_all(:,c))*100, std(acc_th01_loose_all(:,c))*100);
end
fprintf('\n平均估计 K 值:\n');
fprintf('序贯检验: %.2f\n', mean(K_seq_est));
fprintf('阈值法 q=0.01: %.2f\n', mean(K_th01_est));
fprintf('阈值法 q=0.1: %.2f\n', mean(K_th01_loose_est));
