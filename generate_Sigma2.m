%% 生成协方差矩阵
function Sigma = generate_Sigma2(p, Lambda)
    % 根据类型生成协方差矩阵：Σ = QΛQᵀ，其中Q是随机正交矩阵
    
    [Q, ~] = qr(randn(p, p)); % 通过QR分解生成随机正交矩阵 Q (p×p)
    
    % 确保Q是正交的（行列式为+1）
    if det(Q) < 0
        Q(:, 1) = -Q(:, 1);  % 翻转第一列符号使行列式为+1
    end

    % 构造协方差矩阵 Σ = QΛQᵀ
    Sigma = Q * Lambda * Q';
    
    % 验证 Σ 是对称正定的
    Sigma = (Sigma + Sigma') / 2;  % 确保对称性（由于浮点误差可能会有微小不对称）
end
