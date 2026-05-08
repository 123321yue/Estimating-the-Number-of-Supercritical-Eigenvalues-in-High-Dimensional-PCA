function display_bias_results(results, experiments)
    % 显示分布近似结果
    
    fprintf('\n\n===== 表3: 偏差估计的bootstrap估计性能 =====\n');
    fprintf('%-10s %-15s %-20s\n', ...
        'x11分布', '(λ₁, λ₂)', ' E[λ₁(Σ̂)] - λ₁(Σ)');
    fprintf('%s\n', repmat('-', 70, 1));
    
    % 按分布分组显示
    dist_groups = {'N(0,1)', 't10/√var(t10)'};
    
    for d = 1:length(dist_groups)
        dist = dist_groups{d};
        fprintf('\n%s\n', dist);
        
        for i = 1:length(results)
            exp = experiments{i};
            res = results{i};
            
            if ~strcmp(exp.x_dist, dist)
                continue;
            end
            
            % 构造lambda_pair字符串
            lambda_pair = sprintf('(%.1f, %.1f)', exp.lambda1, exp.lambda2);

            % 真实值行
            fprintf('%-10s %-15s %-15.3f\n', ...
                '', lambda_pair, ...
                res. true_bias);
            
            % Bootstrap估计行
            fprintf('%-10s %-15s %-15s\n', ...
                '', '', ...
                sprintf('%.2f (%.2f)', res.boot_bias_mean, res.boot_bias_std));
        end
        if d < length(dist_groups)
            fprintf('%s\n', repmat('-', 70, 1));
        end
    end
end
