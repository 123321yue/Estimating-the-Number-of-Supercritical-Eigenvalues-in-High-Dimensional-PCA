%% PCA 降维与分类对比 
clear; clc;

% ==================== 用户输入部分 ====================
data_file = "D:\Ljy\planS\oxford_catdog_5000_32x32_gray_norm.csv";
label_file = "D:\Ljy\planS\oxford_catdog_labels_5000_32x32_gray_norm.csv";

% 已估计的 K 值
K_th_list = [2];          % 阈值法估计的 K 列表
K_seq = 8;                  % 序贯检验估计的 K

% 分类器选择: 'svm', 'logistic', 'nb'
classifier_type = 'logistic';    

% SVM 核函数（仅在 classifier_type='svm' 时有效）
svm_kernel = 'linear';      % 'linear', 'rbf', 'polynomial'

train_ratio = 0.7;          % 70% 训练，30% 测试

% ==================== 读取数据 ====================
fprintf('读取数据: %s\n', data_file);
Y = readmatrix(data_file);          % n × p
Y = Y - mean(Y, 1);
labels = csvread(label_file);       % n × 1
labels = labels + 1;                % 转为从1开始的标签

[n, p] = size(Y);
fprintf('数据维度: n = %d, p = %d\n', n, p);

% ==================== PCA 降维 ====================
fprintf('对整体数据进行 PCA...\n');
[coeff, score, latent] = pca(Y);

% ==================== 根据估计的 K 截取主成分 ====================
num_th = length(K_th_list);
Y_pca_th = cell(num_th, 1);
for i = 1:num_th
    K_use = max(1, K_th_list(i));
    Y_pca_th{i} = score(:, 1:K_use);
end
K_seq_use = max(1, K_seq);
Y_pca_seq = score(:, 1:K_seq_use);

% ==================== 划分训练集和测试集 ====================
cv = cvpartition(labels, 'HoldOut', 1 - train_ratio);
idxTrain = training(cv);
idxTest = test(cv);

labels_train = labels(idxTrain);
labels_test = labels(idxTest);

% 原始高维数据分类
Y_train_orig = Y(idxTrain, :);
Y_test_orig = Y(idxTest, :);
fprintf('\n原始高维数据分类 (分类器: %s)...\n', classifier_type);
mdl_orig = train_classifier(Y_train_orig, labels_train, classifier_type, svm_kernel);
pred_orig = predict(mdl_orig, Y_test_orig);
acc_orig = sum(pred_orig == labels_test) / length(labels_test);

% ==================== 阈值法降维分类 ====================
fprintf('\n========== 阈值法降维 ==========\n');
acc_th = zeros(num_th, 1);
for i = 1:num_th
    K_use = K_th_list(i);
    Y_train_pca = Y_pca_th{i}(idxTrain, :);
    Y_test_pca  = Y_pca_th{i}(idxTest, :);
    fprintf('阈值法降维 (K=%d)...\n', K_use);
    mdl = train_classifier(Y_train_pca, labels_train, classifier_type, svm_kernel);
    pred = predict(mdl, Y_test_pca);
    acc_th(i) = sum(pred == labels_test) / length(labels_test);
    fprintf('  准确率: %.4f\n', acc_th(i));
end

% ==================== 序贯检验降维分类 ====================
fprintf('\n========== 序贯检验降维 ==========\n');
Y_train_pca_seq = Y_pca_seq(idxTrain, :);
Y_test_pca_seq  = Y_pca_seq(idxTest, :);
fprintf('序贯检验降维 (K=%d)...\n', K_seq_use);
mdl_seq = train_classifier(Y_train_pca_seq, labels_train, classifier_type, svm_kernel);
pred_seq = predict(mdl_seq, Y_test_pca_seq);
acc_seq = sum(pred_seq == labels_test) / length(labels_test);

% ==================== 输出分类准确率对比 ====================
fprintf('\n================ 分类准确率对比 ================\n');
fprintf('原始高维数据: %.4f\n', acc_orig);
fprintf('\n阈值法降维结果:\n');
for i = 1:num_th
    fprintf('  K = %d : %.4f\n', K_th_list(i), acc_th(i));
end
fprintf('\n序贯检验降维 (K = %d): %.4f\n', K_seq_use, acc_seq);