%% 生成X矩阵
function X = generate_X(n, p, dist_type)
    % 生成设计矩阵X
    
    switch dist_type
        case 'N(0,1)'
            X = randn(n, p);
            
        case 't10/√var(t10)'
            % 标准化的t_10分布
            X = trnd(10, n, p) / sqrt(10/(10-2));
            
        otherwise
            error('未知的分布类型');
    end
end
