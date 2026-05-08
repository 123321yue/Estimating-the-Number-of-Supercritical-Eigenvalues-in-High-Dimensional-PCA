function [rejection_Tn, rejection_Rn1, rejection_Rn10] = ...
    run_experiment(n, p, epsilon, alpha, n_trials, lambda1_vals, ...
    critical_Tn, critical_Rn1, critical_Rn10, spectrum_type, dist_type, c)
    % 运行单个实验
    
    n_lambda = length(lambda1_vals);
    rejection_Tn = zeros(n_lambda, 1);
    rejection_Rn1 = zeros(n_lambda, 1);
    rejection_Rn10 = zeros(n_lambda, 1);
    
    for idx = 1:n_lambda
        lambda1 = lambda1_vals(idx);
        fprintf('  λ1 = %.2f (%d/%d)\n', lambda1, idx, n_lambda);
        
        count_Tn = 0;
        count_Rn1 = 0;
        count_Rn10 = 0;
        
        parfor trial = 1:n_trials
            % 生成数据
            if strcmp(spectrum_type, 'spiked')
                Y = generate_data_spiked(n, p, lambda1, dist_type);
            else
                Y = generate_data_decaying(n, p, lambda1, c, dist_type);
            end
            
            % 计算统计量
            Tn = compute_Tn(Y, epsilon);
            Rn1 = compute_Rn(Y, 1);
            Rn10 = compute_Rn(Y, 10);
            
            % 判断是否拒绝
            if Tn > critical_Tn
                count_Tn = count_Tn + 1;
            end
            if Rn1 > critical_Rn1
                count_Rn1 = count_Rn1 + 1;
            end
            if Rn10 > critical_Rn10
                count_Rn10 = count_Rn10 + 1;
            end
        end
        
        % 计算拒绝概率
        rejection_Tn(idx) = count_Tn / n_trials;
        rejection_Rn1(idx) = count_Rn1 / n_trials;
        rejection_Rn10(idx) = count_Rn10 / n_trials;
    end
end