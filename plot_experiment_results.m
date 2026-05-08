function plot_experiment_results(lambda1_vals, rejection_Tn, rejection_Rn1, rejection_Rn10, ...
    n, p, alpha, title_str, H0_boundary, H1_boundary)
    % 绘制单个实验的结果
    % 输入:
    %   lambda1_vals - λ₁的取值
    %   rejection_Tn, rejection_Rn1, rejection_Rn10 - 拒绝概率
    %   n, p - 样本大小和维度
    %   alpha - 显著性水平
    %   title_str - 标题
    %   H0_boundary - H0区域的右边界
    %   H1_boundary - H1区域的左边界
    
    % 创建图形
    plot(lambda1_vals, rejection_Tn, '^-', 'LineWidth', 2, 'MarkerSize', 8);
    hold on;
    plot(lambda1_vals, rejection_Rn1, 'd-', 'LineWidth', 2, 'MarkerSize', 8);
    plot(lambda1_vals, rejection_Rn10, 'o-', 'LineWidth', 2, 'MarkerSize', 8);
    
    
    % 添加水平线表示名义水平
    yline(alpha, 'k:', 'LineWidth', 1.5);
    
    xlabel('$\lambda_1(\Sigma)$', 'Interpreter', 'latex', 'FontSize', 12);
    ylabel('Rejection Probability', 'FontSize', 12);
    title(title_str, 'Interpreter', 'latex', 'FontSize', 12);
    
    % 使用传入的H0和H1边界值标记区域
    y_limits = ylim;
    
    % H0区域（左侧绿色区域）
    h_H0_region = patch([min(lambda1_vals), H0_boundary, H0_boundary, min(lambda1_vals)], ...
        [y_limits(1), y_limits(1), y_limits(2), y_limits(2)], ...
        [0.9, 0.95, 0.9], 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    set(get(get(h_H0_region, 'Annotation'), 'LegendInformation'), 'IconDisplayStyle', 'off');
    
    % H1区域（右侧红色区域）
    h_H1_region = patch([H1_boundary, max(lambda1_vals), max(lambda1_vals), H1_boundary], ...
        [y_limits(1), y_limits(1), y_limits(2), y_limits(2)], ...
        [0.95, 0.9, 0.9], 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    set(get(get(h_H1_region, 'Annotation'), 'LegendInformation'), 'IconDisplayStyle', 'off');
    
    % 在边界处添加竖线 - 不显示在图例中
    h_H0_line = xline(H0_boundary, 'g--', 'LineWidth', 1, 'Alpha', 0.5);
    set(get(get(h_H0_line, 'Annotation'), 'LegendInformation'), 'IconDisplayStyle', 'off');
    
    h_H1_line = xline(H1_boundary, 'r--', 'LineWidth', 1, 'Alpha', 0.5);
    set(get(get(h_H1_line, 'Annotation'), 'LegendInformation'), 'IconDisplayStyle', 'off');
    
    uistack(findobj(gca, 'Type', 'line'), 'top');
    uistack(findobj(gca, 'Type', 'scatter'), 'top');
    h_legend = legend({'$\alpha=0.05$','$T_n$', '$R_n(1)$', '$R_n(10)$'}, ...
        'Interpreter', 'latex', 'Location', 'northwest', 'FontSize', 10);
    set(h_legend, 'Box', 'off');
    
    grid on;
    xlim([min(lambda1_vals), max(lambda1_vals)]);
    ylim([0, 1.05]);
    
    % 设置x轴刻度为0.25间隔
    xtick_start = ceil(min(lambda1_vals)/0.25)*0.25;
    xtick_end = floor(max(lambda1_vals)/0.25)*0.25;
    xticks(xtick_start:0.25:xtick_end);
    
    hold off;
end