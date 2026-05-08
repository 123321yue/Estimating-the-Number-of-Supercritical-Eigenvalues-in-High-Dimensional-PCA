function display_distribution_results(results, experiments)
    % 显示分布近似结果（类似表2和表3）
    
    fprintf('\n\n===== 表1: L_n 的bootstrap估计性能 =====\n');
    fprintf('%-10s %-15s %-15s %-15s %-15s\n', ...
        'x11分布', 'Σ类型', 'E(L_n)', '√var(L_n)', 'P(L_n≤q_0.95)');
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
            
            % 真实值行
            fprintf('%-10s %-15s %-15.3f %-15.3f %-15.3f\n', ...
                '', exp.type, ...
                res.Ln_true.mean, ...
                res.Ln_true.std, ...
                res.Ln_true.q95);
            
            % Bootstrap估计行
            fprintf('%-10s %-15s %-15s %-15s %-15.3f\n', ...
                '', '', ...
                sprintf('%.3f (%.3f)', res.Ln_boot.mean, res.Ln_boot.mean_std), ...
                sprintf('%.3f (%.3f)', res.Ln_boot.std, res.Ln_boot.std_std), ...
                res.Ln_boot.coverage);
        end
        if d < length(dist_groups)
            fprintf('%s\n', repmat('-', 70, 1));
        end
    end
    
    fprintf('\n\n===== 表2: G_n 的bootstrap估计性能 =====\n');
    fprintf('%-10s %-15s %-15s %-15s %-15s\n', ...
        'x11分布', 'Σ类型', 'E(G_n)', '√var(G_n)', 'P(G_n≤q_0.95)');
    fprintf('%s\n', repmat('-', 70, 1));
    
    for d = 1:length(dist_groups)
        dist = dist_groups{d};
        fprintf('\n%s\n', dist);
        
        for i = 1:length(results)
            exp = experiments{i};
            res = results{i};
            
            if ~strcmp(exp.x_dist, dist)
                continue;
            end
            
            % 真实值行
            fprintf('%-10s %-15s %-15.3f %-15.3f %-15.3f\n', ...
                '', exp.type, ...
                res.Gn_true.mean, ...
                res.Gn_true.std, ...
                res.Gn_true.q95);
            
            % Bootstrap估计行
            fprintf('%-10s %-15s %-15s %-15s %-15.3f\n', ...
                '', '', ...
                sprintf('%.3f (%.3f)', res.Gn_boot.mean, res.Gn_boot.mean_std), ...
                sprintf('%.3f (%.3f)', res.Gn_boot.std, res.Gn_boot.std_std), ...
                res.Gn_boot.coverage);
        end
        if d < length(dist_groups)
            fprintf('%s\n', repmat('-', 70, 1));
        end
    end
end