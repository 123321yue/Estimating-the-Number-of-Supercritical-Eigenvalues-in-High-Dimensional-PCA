function mdl = train_classifier(X, y, classifier_type, svm_kernel)
    % 训练分类器
    % X: 训练特征矩阵 (n x p)
    % y: 标签向量 (n x 1)
    % classifier_type: 'svm', 'logistic', 'nb'
    % svm_kernel: 仅在 type='svm' 时使用
    switch classifier_type
        case 'svm'
            t = templateSVM('KernelFunction', svm_kernel);
            mdl = fitcecoc(X, y, 'Learners', t, 'Coding', 'onevsone');
        case 'logistic'
            t = templateLinear();
            mdl = fitcecoc(X, y, 'Learners', t, 'Coding', 'onevsone');
        case 'nb'
            mdl = fitcnb(X, y);
        otherwise
            error('未知的分类器类型: %s', classifier_type);
    end
end