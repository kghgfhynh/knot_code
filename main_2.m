%%==========================================================================
%%版本2
%%==========================================================================
clc; clear; close all;


%% ============================================================
% 1. 扫描所有文件
% =============================================================
par_files = dir('para*.txt'); %寻找 para*.txt 文件
resample_files = dir('resample_points*.txt');
cpts_files = dir('POINTS*.txt');  % 原始曲线控制点文件
knot_files = dir('knots*.txt');   % 原始曲线节点向量文件
num_files = numel(par_files);  %计算数组中元素的数量

%% ============================================================
% 对 POINTS 文件排序
% =============================================================

% 对每一个 POINTS 文件，取出文件名，然后把文件名中的编号提取出来。
nums = zeros(length(cpts_files),1);
for i = 1:length(cpts_files)
    name = cpts_files(i).name;
    % 提取数字（比如 POINTS12.DAT → 12,这里一定要记得修改成 对应的文件后缀）
    nums(i) = sscanf(name, 'POINTS%d.txt');
end

% 按数字排序
[~, idx] = sort(nums);%按数字排序并得到排序索引

% 排序后的文件结构体
cpts_files = cpts_files(idx);%根据 idx 重新排列文件结构体
fprintf('找到 %d 组文件。\n', num_files);

%% ============================================================
% 对 para 文件排序
% =============================================================
nums1 = zeros(length(par_files),1);
for i = 1:length(par_files)
    name = par_files(i).name;
    % 提取数字（比如 POINTS12.DAT → 12）
    nums1(i) = sscanf(name, 'para%d.txt');
end

% 按数字排序
[~, idx1] = sort(nums1);%按数字排序并得到排序索引

% 排序后的文件结构体
par_files = par_files(idx1);%根据 idx 重新排列文件结构体

%% ============================================================
% 对 resample 文件排序
% =============================================================
nums2 = zeros(length(resample_files),1);
for i = 1:length(resample_files)
    name = resample_files(i).name;
    % 提取数字（比如 POINTS12.DAT → 12）
    nums2(i) = sscanf(name, 'resample_points%d.txt');
end

% 按数字排序
[~, idx2] = sort(nums2);%按数字排序并得到排序索引

% 排序后的文件结构体
resample_files = resample_files(idx2);%根据 idx 重新排列文件结构体


%% ============================================================
% 对 knot 文件排序
% =============================================================
nums3 = zeros(length(knot_files),1);
for i = 1:length(knot_files)
    name = knot_files(i).name;
    % 提取数字（比如 POINTS12.DAT → 12）
    nums3(i) = sscanf(name, 'knots%d.txt');
end

% 按数字排序
[~, idx3] = sort(nums3);%按数字排序并得到排序索引

% 排序后的文件结构体
knot_files = knot_files(idx3);%根据 idx 重新排列文件结构体v

%%以上是对输入数据的处理，包括读入和正确编号，需要注意是points文件后缀的修改







%% ============================================================
% 2. 参数设置
% =============================================================
order = 4;                  % 三次 B-spline
tol = 1e-3;                 % 平均参数对应点误差容差

number_knot_init = 8;       % gene_knot_fast 初始节点参数

max_adaptive_iter = 450;    % 整个自适应过程最大次数

max_local_cp_iter = 10;     % 单次局部控制点调整最多次数

min_error_reduction = 0.01; % 最小有效误差下降比例

max_knot_insert = 450;       % 最大局部插节点次数

high_error_ratio = 0.8;    % 高误差区域阈值

%% ============================================================
% 3. 保存所有文件的统计信息
% =============================================================

iteration_history_all = nan(num_files, 1);

final_r_all = nan(num_files, 1);

final_err_all = nan(num_files, 1);

final_err_max_all = nan(num_files, 1);

local_cp_iter_all = nan(num_files, 1);

knot_insert_all = nan(num_files, 1);

status_all = strings(num_files, 1);


%% ============================================================
% 4. 主循环
% =============================================================
for i = 1:num_files

    fprintf('\n========================================\n');
    fprintf('===== 处理第 %d 组文件 =====\n', i);
    fprintf('========================================\n');

    %% ========================================================
    % 4.1 读取输入数据
    % ========================================================
    us = load(par_files(i).name);

    ys = load(resample_files(i).name);
     
    [n, dim] = size(ys);

    %% ========================================================
    % 4.2 读取原始曲线
    % ========================================================
    ctrl_ref = load(cpts_files(i).name);

    knot_ref = load(knot_files(i).name);

    knot_ref = [knot_ref(1); knot_ref; knot_ref(end)];

    sp_ref = spmak(knot_ref', ctrl_ref');

    %% ========================================================
    % 4.3 初始化
    % ========================================================

    iter = 0;

    local_cp_total = 0;

    knot_insert_total = 0;

    err = inf;

    err_max = inf;

    abnormal = false;

    success = false;


    % 当前 knot
    knot = [];

    % 当前控制点
    ctrl = [];

    % 当前 spline
    sp = [];

    
    %% ========================================================
    % 保存误差历史
    % ========================================================

    err_history = [];

    err_max_history = [];

    knot_count_history = [];

    local_cp_history = [];

    knot_insert_history = [];

     %% ========================================================
     % 5. 第一次：使用 gene_knot_fast 得到粗节点
     % ========================================================
      
     fprintf('\n');
      fprintf('---------- 初始粗节点生成 ----------\n');

      [knot_candidate, deltaF] = ...
          gene_knot_fast(us, ys, order, number_knot_init);

      knot_candidate = sort(knot_candidate);

      fprintf('初始 Delta F = %.12g\n', deltaF);

      fprintf('初始 knot 数量参数 = %d\n', number_knot_init);

      fprintf('初始完整 knot vector 长度 = %d\n', ...
          length(knot_candidate));

      %% ========================================================
      % 6. 自适应拟合循环
      % ========================================================
      
      while iter < max_adaptive_iter

          iter = iter + 1;
          fprintf('\n');
          fprintf('------------------------------------------------------------\n');
          fprintf('自适应迭代 %d / %d\n',iter, max_adaptive_iter);
          fprintf('当前 knot 长度 = %d\n', length(knot_candidate));
          fprintf('当前局部控制点调整次数 = %d\n', local_cp_total);
          fprintf('当前局部插节点次数 = %d\n', knot_insert_total);
          
          %% ====================================================
          % 6.1 建立 B 矩阵
          % ====================================================

          B = spcol(knot_candidate, order, us);

          [nB, nBasis] = size(B);

           %% ====================================================
           % 6.2 检查秩亏
           % ====================================================

           rankB = rank(B);

           fprintf('B 尺寸 = %d × %d\n', nB, nBasis);

           fprintf('B rank = %d / %d\n', rankB, nBasis);


           if rankB < nBasis

               fprintf('\n');
               fprintf('!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n');
               fprintf('⚠️ 文件 %d 出现秩亏！\n', i);
               fprintf('⚠️ 当前自适应迭代 = %d\n', iter);
               fprintf('⚠️ B 矩阵尺寸 = %d × %d\n', nB, nBasis);
               fprintf('⚠️ B 矩阵秩 = %d / %d\n', rankB, nBasis);
               fprintf('⚠️ 立即停止当前文件以及后续文件。\n');
               fprintf('!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n');
               iteration_history_all(i) = iter;
               final_r_all(i) = length(knot_candidate);
               status_all(i) = "秩亏终止";
               abnormal = true;
               break;

           end

           %% ====================================================
           % 6.3 检查数值条件
           % ====================================================

           rcond_val = rcond(B' * B);

           fprintf('rcond(B''B) = %.3e\n', rcond_val);

           %% ====================================================
           % 6.4 最小二乘求控制点
           % ====================================================

           ctrl_candidate = (B' * B) \ (B' * ys);

           %% ====================================================
           % 6.5 建立 spline
           % ====================================================

           sp_candidate = spmak( knot_candidate, ctrl_candidate');

           %% ====================================================
           % 6.6 计算参数对应点误差
           % ====================================================

           ys_fit = fnval(sp_candidate, us)';

           err_list = vecnorm( ys_fit - ys, 2, 2);

           err = mean(err_list);

           err_max = max(err_list);

           %% ====================================================
           % 6.7 NaN / Inf 检查
           % ====================================================

           if ~isfinite(err) || ~isfinite(err_max)

               fprintf('\n');
               fprintf('!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n');
               fprintf('⚠️ 文件 %d 出现 NaN / Inf！\n', i);
               fprintf('⚠️ 当前迭代 = %d\n', iter);
               fprintf('⚠️ 当前平均误差 = %g\n', err);
               fprintf('⚠️ 当前最大误差 = %g\n', err_max);
               fprintf('⚠️ 程序停止。\n');
               fprintf('!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n');
               iteration_history_all(i) = iter;
               final_r_all(i) = length(knot_candidate);
               final_err_all(i) = err;
               final_err_max_all(i) = err_max;
               status_all(i) = "NaN/Inf终止";
               abnormal = true;
               break;

           end
            %% ====================================================
            % 6.8 保存当前结果
            % ====================================================

            knot = knot_candidate;

            ctrl = ctrl_candidate;

            sp = sp_candidate;


            err_history(end+1) = err;

            err_max_history(end+1) = err_max;

            knot_count_history(end+1) = length(knot);

            local_cp_history(end+1) = local_cp_total;

            knot_insert_history(end+1) = knot_insert_total;


            fprintf('当前平均误差 = %.12g\n', err);

            fprintf('当前最大误差 = %.12g\n', err_max);

            %% ====================================================
            % 6.9 判断是否达到误差要求
            % ====================================================

            if err <= tol

                fprintf('\n');
                fprintf('✓✓✓ 达到误差精度要求！\n');
                fprintf('✓ 平均误差 = %.12g\n', err);
                fprintf('✓ tol = %.12g\n', tol);
                fprintf('✓ 自适应迭代结束。\n');

                success = true;

                break;

            end

            %% ====================================================
            % 7. 找到高误差区域
            % ====================================================

            fprintf('\n');
            fprintf('当前误差仍然 > tol。\n');
            fprintf('开始寻找高误差区域...\n');

            %% ----------------------------------------------------
            % 最大误差位置（这个找到做什么）
            % -----------------------------------------------------

            [~, max_idx] = max(err_list);

            u_max_error = us(max_idx);

            e_max_point = err_list(max_idx);


            fprintf('最大误差点索引 = %d\n', max_idx);

            fprintf('最大误差点参数 u = %.12g\n', u_max_error);

            fprintf('该点误差 = %.12g\n', e_max_point);

            %% ====================================================
            % 7.1 找高误差数据
            % ====================================================

            high_error_mask = err_list >= high_error_ratio * err_max;

            high_error_idx = find(high_error_mask);

            if isempty(high_error_idx)

                high_error_idx = max_idx;

            end

            fprintf('高误差数据点数量 = %d\n', length(high_error_idx));

             %% ====================================================
             % 8. 局部控制点调整
             % ====================================================

             fprintf('\n');
             fprintf('========== 尝试局部控制点调整 ==========\n');

             old_err = err;

             old_err_max = err_max;

             ctrl_old = ctrl;

             local_success = false;

             %% ====================================================
             % 8.1 找到需要调整的控制点
             % ====================================================

             u_region = us(high_error_idx);


             % 对于每个控制点，判断它是否影响高误差区域
             %
             % B(i,j) != 0
             %
             % 表示第 j 个控制点会影响第 i 个数据点。
             % find的是需调整的局部控制点的索引

             active_rows = high_error_idx;


             active_cols = find( any(abs(B(active_rows,:)) > 1e-12, 1));


             fprintf('需要调整的局部控制点数量 = %d\n', length(active_cols));


             if isempty(active_cols)

                 fprintf('⚠️ 没有找到有效局部控制点。\n');

             else

                 %% =================================================
                 % 8.2 构造局部最小二乘问题并处理局部 B_local 秩亏
                 % =================================================
                 
                 current_points = ys_fit(active_rows,:);

                 target_points = ys(active_rows,:);

                 [delta_ctrl, active_cols, local_rank_ok] = ...
                     solve_local_control_adjustment( ...
                     B, ...
                     active_rows, ...
                     active_cols, ...
                     current_points, ...
                     target_points, ...
                     order);
                 if local_rank_ok

                 
                 %% =================================================
                 % 8.3 回溯步长
                 % =================================================

                 alpha = 1.0;

                 min_alpha = 1e-3;

                 backtrack_count = 0;


                 while alpha >= min_alpha

                     ctrl_test = ctrl_old;

                     ctrl_test(active_cols,:) = ...
                         ctrl_old(active_cols,:) + ...
                         alpha * delta_ctrl;


                     %% 建立测试 spline

                     sp_test = spmak( ...
                         knot_candidate, ...
                         ctrl_test');


                     %% 重新计算误差

                     ys_test = fnval( sp_test, us)';

                     err_list_test = vecnorm( ys_test - ys, 2, 2);

                     err_test = mean(err_list_test);

                     err_max_test = max(err_list_test);


                     fprintf( ...
                         'alpha = %.6g, 平均误差 = %.12g\n', ...
                         alpha, ...
                         err_test);


                     %% ------------------------------------------------
                     % 如果平均误差下降，则接受
                     % -------------------------------------------------

                     if err_test < old_err

                         ctrl = ctrl_test;

                         sp = sp_test;

                         err = err_test;

                         err_max = err_max_test;

                         err_list = err_list_test;

                         local_success = true;

                         break; % 这是跳出哪个循环？while？

                     end


                     %% ------------------------------------------------
                     % 否则减小 alpha
                     % -------------------------------------------------

                     alpha = alpha * 0.5;

                     backtrack_count = backtrack_count + 1;

                 end %这里可以减小通过调整控制点的误差的最小alpha在范围内

                 %% =================================================
                 % 8.4 判断局部调整结果
                 % =================================================

                 if local_success

                     local_cp_total = local_cp_total + 1;

                     reduction_ratio = (old_err - err) / old_err;

                     fprintf('\n');

                     fprintf('✓ 局部控制点调整成功。\n');

                     fprintf('✓ 使用局部控制点数量 = %d\n', ...
                         length(active_cols));

                     fprintf('✓ 最终 alpha = %.6g\n', ...
                         alpha);

                     fprintf('✓ 误差下降比例 = %.6f %%\n', ...
                         reduction_ratio * 100);


                     %% ------------------------------------------------
                     % 判断是不是已经达到 tol
                     % -------------------------------------------------

                     if err <= tol

                         fprintf('\n');
                         fprintf('✓ 局部控制点调整后达到 tol！\n');

                         success = true;

                         break;

                     end


                     %% ------------------------------------------------
                     % 判断误差下降是否明显
                     % -------------------------------------------------

                     if reduction_ratio >= min_error_reduction

                         fprintf( ...
                             '✓ 误差下降明显，继续进行局部控制点调整。\n');

                         continue;

                     else

                         fprintf( ...
                             '⚠️ 误差下降过小，认为局部控制点自由度不足。\n');

                     end

                 else

                     fprintf('\n');
                     fprintf('× 局部控制点调整没有使误差下降。\n');

                 end
                 else

                  %% =================================================
                  % 局部 B_local 无法恢复满列秩
                  % 直接跳过局部控制点调整
                  % 后面进入 knot insertion
                  % =================================================

                  fprintf('\n');
                  fprintf('× 本次局部控制点调整放弃。\n');
                  fprintf('→ 原因：无法构造满列秩 B_local。\n');
                  fprintf('→ 转入 knot insertion。\n');

                 end   % ← 关闭 if local_rank_ok

             end       % ← 关闭 if isempty(active_cols)

             %% ====================================================
             % 9. 局部控制点调整无效
             %    → 插入新 knot
             % ====================================================

             if ~local_success || ...
                     ((old_err - err) / old_err < min_error_reduction)
                 
                 fprintf('\n');
                 fprintf('========== 开始局部节点细化 ==========\n');

                 %% =================================================
                 % 9.1 根据 knot span 计算每个区间的误差
                 % =================================================

                 % 有效参数区间
                 %
                 % 对 clamped B-spline：
                 %
                 % knot(order) 到 knot(end-order+1)
                 %

                 valid_start = knot_candidate(order);

                 valid_end = knot_candidate(end-order+1);


                 span_errors = [];

                 span_left = [];

                 span_right = [];


                 for k = order : ...
                         length(knot_candidate)-order


                     left = knot_candidate(k);

                     right = knot_candidate(k+1);


                     if right <= left

                         continue;

                     end


                     idx_span = find( ...
                         us >= left & ...
                         us <= right); %在一个节点区间内的参数的索引


                     if isempty(idx_span)

                         continue;

                     end


                     % 在span_errors最后依次这个节点区间内参数对应的最大误差的值
                     span_errors(end+1) = ...
                         max(err_list(idx_span));


                     span_left(end+1) = left; %记录每个节点区间左边节点

                     span_right(end+1) = right;%记录每个节点区间右边节点
                 
                 end

                 %% =================================================
                 % 9.2 找最大误差 knot span
                 % =================================================

                 if isempty(span_errors)

                     fprintf('⚠️ 没有找到有效 knot span。\n');

                     abnormal = true;

                     status_all(i) = "无法找到细化区间";

                     break;

                 end


                 [~, max_span_idx] = ...
                     max(span_errors);


                 left = span_left(max_span_idx);

                 right = span_right(max_span_idx);


                 fprintf('最大误差 knot span：\n');

                 fprintf('[%.12g, %.12g]\n', ...
                     left, right);

                 fprintf('该区间最大误差 = %.12g\n', ...
                     span_errors(max_span_idx));

                 %% =================================================
                 % 9.3 在最大误差区间内选择新 knot
                 %
                 % 使用误差加权参数
                 % =================================================

                 idx_span = find( ...
                     us >= left & ...
                     us <= right);


                 if isempty(idx_span)

                     u_new = (left + right) / 2;

                 else

                     weights = err_list(idx_span);

                     u_values = us(idx_span);


                     if sum(weights) > 0

                         u_new = ...
                             sum(weights .* u_values) / ...
                             sum(weights);

                     else

                         u_new = ...
                             (left + right) / 2;

                     end

                 end

                  %% =================================================
                  % 9.4 防止新 knot 与已有 knot 重合
                  % =================================================

                  knot_tol = 1e-10;

                  if any(abs(knot_candidate - u_new) ...
                          < knot_tol)

                      fprintf( ...
                          '⚠️ 新 knot 与已有 knot 太接近。\n');

                      u_new = ...
                          (left + right) / 2;

                      if any(abs(knot_candidate - u_new) ...
                              < knot_tol)

                          fprintf( ...
                              '⚠️ 无法在该区间插入有效 knot。\n');

                          abnormal = true;

                          status_all(i) = ...
                              "无法插入新节点";

                          break;

                      end

                  end

                  %% =================================================
                  % 9.5 插入一个局部 knot
                  % =================================================

                  knot_candidate = ...
                      sort([knot_candidate(:); u_new]);


                  knot_insert_total = ...
                      knot_insert_total + 1;

                  fprintf('\n');

                  fprintf('✓ 插入局部 knot：u = %.12g\n', ...
                      u_new);

                  fprintf('✓ 当前 knot 长度 = %d\n', ...
                      length(knot_candidate));

                  %% =================================================
                  % 9.6 检查最大节点细化次数
                  % =================================================

                  if knot_insert_total >= max_knot_insert

                      fprintf('\n');
                      fprintf('⚠️ 达到最大局部插节点次数。\n');

                      break;

                  end

             end

      end

       %% ========================================================
       % 10. 保存最终统计信息
       % ========================================================

       iteration_history_all(i) = iter;

       local_cp_iter_all(i) = local_cp_total;

       knot_insert_all(i) = knot_insert_total;

       if ~isempty(knot)

           final_r_all(i) = length(knot);

           final_err_all(i) = err;

           final_err_max_all(i) = err_max;

       end

       %% ========================================================
       % 10.1 判断最终状态
       % ========================================================

       if success

           status_all(i) = "达到误差要求";

       elseif abnormal

           % 前面已经设置 status

       elseif iter >= max_adaptive_iter

           status_all(i) = "达到最大自适应迭代次数";

       elseif knot_insert_total >= max_knot_insert

           status_all(i) = "达到最大插节点次数";

       else

           status_all(i) = "正常结束";

       end

       %% ========================================================
       % 11. 如果异常，停止所有后续文件
       % ========================================================

       if abnormal

           fprintf('\n');
           fprintf('============================================================\n');
           fprintf('⚠️ 检测到异常，程序停止后续文件。\n');
           fprintf('============================================================\n');

           break;

       end

        %% ========================================================
        % 12. 输出最终结果
        % ========================================================

        fprintf('\n');
        fprintf('============================================================\n');
        fprintf('                 文件 %d 最终结果\n', i);
        fprintf('============================================================\n');

        fprintf('实际自适应迭代次数 = %d\n', ...
            iter);

        fprintf('最终 knot 长度 = %d\n', ...
            length(knot));

        fprintf('局部控制点调整次数 = %d\n', ...
            local_cp_total);

        fprintf('局部插节点次数 = %d\n', ...
            knot_insert_total);

        fprintf('最终平均误差 = %.12g\n', ...
            err);

        fprintf('最终最大误差 = %.12g\n', ...
            err_max);

        if err <= tol

            fprintf('✓ 最终满足 tol = %.12g\n', tol);

        else

            fprintf('⚠️ 最终仍未满足 tol = %.12g\n', tol);

        end


        %% ========================================================
        % 13. 输出最终 knot
        % ========================================================

        % fprintf('\n最终完整 knot vector:\n');
        % 
        % disp(knot(:));


        %% ========================================================
        % 14. 绘制误差变化
        % ========================================================

        figure;

        plot(err_history, '-*', ...
            'LineWidth', 1);

        xlabel('自适应迭代次数');

        ylabel('平均参数对应点误差');

        title(sprintf( ...
            '文件%d：自适应拟合误差', i));

        grid on;


        %% ========================================================
        % 15. 绘制拟合结果
        % ========================================================

        figure('Color','w');

        hold on;

        grid on;

        axis equal;


        plot( ...
            ys(:,1), ...
            ys(:,2), ...
            'ko', ...
            'MarkerSize', 2, ...
            'MarkerFaceColor', 'k', ...
            'DisplayName', '输入点');


        fnplt( ...
            sp_ref, ...
            'g--', ...
            2.5);


        fnplt( ...
            sp, ...
            'r-', ...
            1.5);


        legend( ...
            '输入点', ...
            '原始曲线', ...
            '拟合曲线', ...
            'Location', ...
            'best');


        title(sprintf( ...
            '文件%d拟合结果 (平均误差=%.6g)', ...
            i, err));


        %% ========================================================
        % 16. 保存最终 knot
        % ========================================================

        out_knot_name = ...
            sprintf('Adaptive_knot%d.txt', i-1);

        knot_col = knot(:);

        fid = fopen( out_knot_name, 'w');

        if fid == -1

            error( '无法创建文件: %s', out_knot_name);

        end

        fprintf( fid, '%.12f\n', knot_col);

        fclose(fid);

        fprintf( ...
            '✅ 已保存节点向量到文件: %s\n', ...
            out_knot_name);


        %% ========================================================
        % 17. 保存拟合控制点
        % ========================================================

        out_ctrl_name = sprintf('pointsfit%d.txt', i-1);

        fid = fopen( out_ctrl_name, 'w');

        if fid == -1

            error( '无法创建文件: %s', out_ctrl_name);

        end

        for j = 1:size(ctrl,1)

            fprintf( fid, '%10.6f,%10.6f,%10.6f\n', ctrl(j,1), ctrl(j,2), ctrl(j,3));

        end

        fclose(fid);

        fprintf( ...
            '✅ 已保存拟合控制点到文件: %s\n', ...
            out_ctrl_name);

    end


%% ============================================================
% 18. 输出所有文件最终统计表
% =============================================================

fprintf('\n\n');
fprintf('============================================================\n');
fprintf('                    所有文件最终统计\n');
fprintf('============================================================\n');


fprintf('\n');

fprintf('%8s %12s %12s %16s %16s %16s %20s\n', ...
    '文件', ...
    '自适应次数', ...
    'Knot长度', ...
    '局部CP调整', ...
    '插节点次数', ...
    '平均误差', ...
    '状态');


fprintf('%s\n', ...
    repmat('-',1,115));


for i = 1:num_files

    fprintf( ...
        '%8d %12d %12d %16d %16d %16.8e %20s\n', ...
        i, ...
        iteration_history_all(i), ...
        final_r_all(i), ...
        local_cp_iter_all(i), ...
        knot_insert_all(i), ...
        final_err_all(i), ...
        status_all(i));

end


fprintf('\n');

fprintf('程序全部结束。\n');





           
       
        


        
            
