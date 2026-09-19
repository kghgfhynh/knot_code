function [delta_ctrl, active_cols, local_rank_ok] = ...
    solve_local_control_adjustment( ...
    B, active_rows, active_cols, ...
    current_points, target_points, order)

%% ============================================================
% solve_local_control_adjustment
%
% 功能：
%   对局部控制点修正问题进行秩检查。
%
%   如果 B_local 秩亏：
%       1. 计算每个局部控制点的贡献
%       2. 删除贡献最小的控制点
%       3. 重新构造 B_local
%       4. 重新检查 rank
%
%   如果最终满列秩：
%       求解 delta_ctrl
%
%   如果一直无法得到满列秩：
%       放弃本次局部控制点调整
%
% 输入：
%   B              - 全局 B-spline 基函数矩阵
%   active_rows    - 高误差数据点对应的行索引
%   active_cols    - 初始局部控制点索引
%   current_points - 当前拟合曲线上的局部数据点
%   target_points  - 原始目标数据点
%   order          - B-spline 阶数
%
% 输出：
%   delta_ctrl     - 局部控制点修正量
%   active_cols    - 最终实际使用的局部控制点索引
%   local_rank_ok  - 是否成功得到满列秩 B_local
%
% ============================================================


%% ============================================================
% 1. 初始化
% ============================================================

delta_ctrl = [];

local_rank_ok = false;


%% ============================================================
% 2. 设置局部控制点最小数量
% ============================================================

min_local_ctrl = order;


%% ============================================================
% 3. 检查输入
% ============================================================

if isempty(active_rows)

    fprintf('⚠️ active_rows 为空，无法进行局部控制点调整。\n');

    return;

end


if isempty(active_cols)

    fprintf('⚠️ active_cols 为空，无法进行局部控制点调整。\n');

    return;

end


%% ============================================================
% 4. 开始检查局部 B_local
% ============================================================

while ~isempty(active_cols)

    %% --------------------------------------------------------
    % 当前局部 B-spline 矩阵
    % ---------------------------------------------------------

    B_local = B(active_rows, active_cols);


    n_local_data = size(B_local, 1);

    n_local_ctrl = size(B_local, 2);


    rank_B_local = rank(B_local);


    fprintf('\n');
    fprintf('----------------------------------------\n');
    fprintf('局部控制点秩检查\n');
    fprintf('----------------------------------------\n');

    fprintf('局部数据点数量 = %d\n', ...
        n_local_data);

    fprintf('局部控制点数量 = %d\n', ...
        n_local_ctrl);

    fprintf('B_local 尺寸 = %d × %d\n', ...
        size(B_local,1), ...
        size(B_local,2));

    fprintf('B_local rank = %d / %d\n', ...
        rank_B_local, ...
        n_local_ctrl);


    %% ========================================================
    % 5. 判断是否满列秩
    % ========================================================

    if rank_B_local == n_local_ctrl

        fprintf('✓ B_local 满列秩。\n');

        fprintf('✓ 可以进行局部控制点修正。\n');


        local_rank_ok = true;

        break;

    end


    %% ========================================================
    % 6. 当前 B_local 秩亏
    % ========================================================

    fprintf('⚠️ B_local 秩亏！\n');

    fprintf('⚠️ 缺少独立约束数量 = %d\n', ...
        n_local_ctrl - rank_B_local);


    %% ========================================================
    % 7. 检查是否还能继续删除控制点
    % ========================================================

    if n_local_ctrl <= min_local_ctrl

        fprintf('⚠️ 当前局部控制点数量已经达到最小值 %d。\n', ...
            min_local_ctrl);

        fprintf('⚠️ 仍然无法得到满列秩 B_local。\n');

        fprintf('⚠️ 放弃本次局部控制点调整。\n');

        local_rank_ok = false;

        break;

    end


    %% ========================================================
    % 8. 计算每个局部控制点的贡献
    %
    % 第 j 列：
    %
    %       B_local(:,j)
    %
    % 对应一个局部控制点的基函数。
    %
    % 使用 2 范数衡量该控制点在当前高误差区域
    % 中的总体影响程度。
    % ========================================================

    contribution = vecnorm(B_local, 2, 1);


    fprintf('\n');

    fprintf('当前局部控制点贡献：\n');


    for j = 1:n_local_ctrl

        fprintf( ...
            '控制点 %d: contribution = %.12g\n', ...
            active_cols(j), ...
            contribution(j));

    end


    %% ========================================================
    % 9. 找到贡献最小的控制点
    % ========================================================

    [min_contribution, remove_pos] = ...
        min(contribution);


    remove_ctrl = active_cols(remove_pos);


    fprintf('\n');

    fprintf('→ 删除贡献最小的局部控制点\n');

    fprintf('→ 控制点索引 = %d\n', ...
        remove_ctrl);

    fprintf('→ contribution = %.12g\n', ...
        min_contribution);


    %% ========================================================
    % 10. 删除该控制点
    % ========================================================

    active_cols(remove_pos) = [];


    fprintf('→ 删除后局部控制点数量 = %d\n', ...
        length(active_cols));

end


%% ============================================================
% 11. 如果最终仍然秩亏
% ============================================================

if ~local_rank_ok

    fprintf('\n');
    fprintf('========================================\n');
    fprintf('× 局部控制点矩阵最终仍然秩亏。\n');
    fprintf('× 不进行本次局部控制点修正。\n');
    fprintf('→ 返回主程序，后续进行 knot insertion。\n');
    fprintf('========================================\n');

    return;

end


%% ============================================================
% 12. 重新构造最终 B_local
% ============================================================

B_local = B(active_rows, active_cols);


%% ============================================================
% 13. 构造目标残差
% ============================================================

residual = target_points - current_points;


%% ============================================================
% 14. 最终再次检查 rank
% ============================================================

rank_B_local = rank(B_local);


fprintf('\n');
fprintf('========== 最终局部控制点修正矩阵 ==========\n');

fprintf('最终局部控制点数量 = %d\n', ...
    size(B_local,2));

fprintf('最终局部数据点数量 = %d\n', ...
    size(B_local,1));

fprintf('最终 B_local 尺寸 = %d × %d\n', ...
    size(B_local,1), ...
    size(B_local,2));

fprintf('最终 B_local rank = %d / %d\n', ...
    rank_B_local, ...
    size(B_local,2));


%% ============================================================
% 15. 求解局部控制点修正量
% ============================================================

delta_ctrl = B_local \ residual;


fprintf('✓ delta_ctrl 求解成功。\n');

fprintf('✓ 最终使用局部控制点：\n');

disp(active_cols(:)');

end