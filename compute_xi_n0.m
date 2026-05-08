%% 计算 ξ_{n,0}
function xi_n0 = compute_xi_n0(lambda, y_n)
    % 求解方程: (1/p) * Σ_{j=1}^{p} (λ_j * ξ / (1 - λ_j * ξ))² = 1/y_n
    
    lambda_max = lambda(1);
    
    % ξ 的取值范围是 (0, 1/lambda_max)
    lower_bound = eps;
    upper_bound = 1/lambda_max - eps;
    
    % 定义目标函数
    function f_val = target_function(xi)
        term = (lambda * xi) ./ (1 - lambda * xi);
        f_val = mean(term.^2) - 1/y_n;
    end
    
    % 使用二分法求解
    max_iter = 1000;
    tol = 1e-12;
    
    for iter = 1:max_iter
        xi_mid = (lower_bound + upper_bound) / 2;
        f_mid = target_function(xi_mid);
        
        if abs(f_mid) < tol
            xi_n0 = xi_mid;
            return;
        end
        
        f_lower = target_function(lower_bound);
        
        if f_lower * f_mid < 0
            upper_bound = xi_mid;
        else
            lower_bound = xi_mid;
        end
    end
    
    % 如果未收敛，使用最后的中间值
    xi_n0 = (lower_bound + upper_bound) / 2;
    
    % 验证结果
    if xi_n0 <= 0 || xi_n0 >= 1/lambda_max
        error('ξ_n0 计算失败，超出有效范围');
    end
end