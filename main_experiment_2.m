function main_experiment_2()
    % 设置参数
    n = 600;
    p = 400;
    epsilon = 0.2;
    n_trials = 800;
            
    % λ1, λ2, λ3的取值范围
    lambda = [1, 1, 1;
        1.25, 1.25, 1.25;
        1.25, 1.25, 1;
        1.3, 1.3, 1.3;
        1.3, 1.3, 1;
        1.5, 1.5, 1.3;
        1.5, 1.5, 1;
        2.5, 1.5, 1.3;
        3, 1.5, 1.3;
        3.5, 1.5, 1.3;
        4, 1.5, 1.3;
        4.5, 1.5, 1.3;
        5, 1.5, 1.3;
        4, 3, 1;
        5, 3, 1];
    
    % 存储结果
    rejection_Tn = zeros(15, 1);
    rejection_Rn1 = zeros(15, 1);
    rejection_Rn10 = zeros(15, 1);
    
    % 进行实验
    for i = 1:15
        lambda1 = lambda(i,1);
        lambda2 = lambda(i,2);
        lambda3 = lambda(i,3);
        fprintf('%d/%d: λ1=%.2f, λ2=%.2f, λ3=%.2f\n', i, 15, lambda1, lambda2, lambda3);
        
        count_Tn = 0;
        count_Rn1 = 0;
        count_Rn10 = 0;
        
        for trial = 1:n_trials
            % 生成数据
            Y = generate_data(n, p, lambda1, lambda2, lambda3);
            
            % 计算统计量
            Tn = compute_Tn(Y, epsilon);
            Rn1 = compute_Rn(Y, 1);
            Rn10 = compute_Rn(Y, 10);
            
            % 判断是否拒绝
            if Tn > 4.1001
                count_Tn = count_Tn + 1;
            end
            if Rn1 > 6.5587
                count_Rn1 = count_Rn1 + 1;
            end
            if Rn10 > 18.8429
                count_Rn10 = count_Rn10 + 1;
            end
        end
        
        % 计算拒绝概率
        rejection_Tn(i) = count_Tn / n_trials;
        rejection_Rn1(i) = count_Rn1 / n_trials;
        rejection_Rn10(i) = count_Rn10 / n_trials;
        fprintf(' rejection_Tn = %.2f, rejection_Rn1 = %.2f, rejection_Rn10 = %.2f\n', rejection_Tn(i), rejection_Rn1(i), rejection_Rn10(i));
    end
    
    % 保存结果
    results = table(lambda(:,1), lambda(:,2), lambda(:,3), rejection_Tn, rejection_Rn1, rejection_Rn10, ...
        'VariableNames', {'lambda1', 'lambda2', 'lambda3', 'Tn', 'Rn1', 'Rn10'});
    writetable(results, 'experiment_results2.csv');
end
