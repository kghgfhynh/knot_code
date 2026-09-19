%%==========================================================================
%%初始版本代码，未加截断，会出现异常值
%%==========================================================================
% clc; clear; close all;
% 
% 
% %% === 1️⃣ 扫描所有文件 ===
% par_files = dir('para*.txt'); %寻找 para*.txt 文件
% resample_files = dir('resample_points*.txt');
% cpts_files = dir('POINTS*.DAT');  % 原始曲线控制点文件
% knot_files = dir('knots*.txt');   % 原始曲线节点向量文件
% num_files = numel(par_files);  %计算数组中元素的数量
% % 对每一个 POINTS 文件，取出文件名，然后把文件名中的编号提取出来。
% nums = zeros(length(cpts_files),1);
% for i = 1:length(cpts_files)
%     name = cpts_files(i).name;
%     % 提取数字（比如 POINTS12.DAT → 12,这里一定要记得修改成 对应的文件后缀）
%     nums(i) = sscanf(name, 'POINTS%d.DAT');
% end
% 
% % 按数字排序
% [~, idx] = sort(nums);%按数字排序并得到排序索引
% 
% % 排序后的文件结构体
% cpts_files = cpts_files(idx);%根据 idx 重新排列文件结构体
% fprintf('找到 %d 组文件。\n', num_files);
% 
% %%%%%%%%%%%
% nums1 = zeros(length(par_files),1);
% for i = 1:length(par_files)
%     name = par_files(i).name;
%     % 提取数字（比如 POINTS12.DAT → 12）
%     nums1(i) = sscanf(name, 'para%d.txt');
% end
% 
% % 按数字排序
% [~, idx1] = sort(nums1);%按数字排序并得到排序索引
% 
% % 排序后的文件结构体
% par_files = par_files(idx1);%根据 idx 重新排列文件结构体
% %%%%%%%%%%%%%%%
% nums2 = zeros(length(resample_files),1);
% for i = 1:length(resample_files)
%     name = resample_files(i).name;
%     % 提取数字（比如 POINTS12.DAT → 12）
%     nums2(i) = sscanf(name, 'resample_points%d.txt');
% end
% 
% % 按数字排序
% [~, idx2] = sort(nums2);%按数字排序并得到排序索引
% 
% % 排序后的文件结构体
% resample_files = resample_files(idx2);%根据 idx 重新排列文件结构体
% %%%%%%%%%%%%%%%%%%%%%%
% nums3 = zeros(length(knot_files),1);
% for i = 1:length(knot_files)
%     name = knot_files(i).name;
%     % 提取数字（比如 POINTS12.DAT → 12）
%     nums3(i) = sscanf(name, 'knots%d.txt');
% end
% 
% % 按数字排序
% [~, idx3] = sort(nums3);%按数字排序并得到排序索引
% 
% % 排序后的文件结构体
% knot_files = knot_files(idx3);%根据 idx 重新排列文件结构体v
% 
% %%以上是对输入数据的处理，包括读入和正确编号，需要注意是points文件后缀的修改
% 
% 
% %% === 2️⃣ 参数设置 ===
% order = 4;              % 样条阶数（4表示三次B样条）
% tol = 1e-4;             % 误差限，对应平均参数对应点几何误差容差。
% max_iter = 100;          % 最大迭代次数
% number_knot_init = 8;  % 初始节点数
% 
% %% === 3️⃣ 主循环 ===
% for i = 1:num_files
% 
%     fprintf('\n===== 处理第 %d 组文件 =====\n', i);
% 
%     % 读取输入参数文件与采样点
%     us = load(par_files(i).name);  %参数
%     ys = load(resample_files(i).name);  %坐标
% 
%     % 尺寸
%     [n, dim] = size(ys);
% 
%     % 初始化节点数与误差
%     number_knot = number_knot_init;
%     err = inf;
%     iter = 0;
% 
%     % === 读取原始曲线（用于误差评估） ===
%     ctrl_ref = load(cpts_files(i).name);
%     knot_ref = load(knot_files(i).name);
%     knot_ref = [knot_ref(1); knot_ref; knot_ref(end)]; %两端各补一个节点
%     knot_ref';
%     ctrl_ref;
%     sp_ref = spmak(knot_ref', ctrl_ref');  % 原始参考样条
% % figure('Color','w');
% %     hold on; grid on; axis equal;
% %     plot3(ys(:,1), ys(:,2),ys(:,3), 'ko');
% %     fnplt(sp_ref, 'r', 1);  % 原始曲线
%     % === 开始迭代拟合 ===
%     while err > tol && iter < max_iter  %拟合误差还太大或者没有超出迭代
%         iter = iter + 1;
% 
%         %% 1️⃣ 生成节点向量
%         % [knot, ~] = gene_knot_fast2(us, ys, order, number_knot);
%         % 计算每段的长度变化，作为权重函数
%         dy = vecnorm(diff(ys),2,2);
%         dy = [dy; dy(end)];
% 
%         [knot, ~] = gene_knot_fast2(us, dy, order, number_knot);
%         knot = sort(knot);
%         fprintf("knot(%d) = ", number_knot);
%         disp(knot');
% 
%         %% 2️⃣ 构造B样条基函数矩阵
%         B = spcol(knot, order, us);  % B 样条基函数个数 = 节点数 − 阶数，这个生成的是参数u在每个基函数处的值
%         sizeB = size(B);
%         fprintf("B size = %d × %d\n", sizeB(1), sizeB(2));
%         rankB = rank(B);%计算 B 的秩，B 矩阵中线性独立列/行的数量。如果不满秩？？
%         fprintf("rank(B) = %d\n", rankB);
% 
%         %% 3️⃣ 最小二乘解控制点
%         % 求解线性方程（超定方程组（点远多于基函数）
%         ctrl = (B' * B) \(B' * ys);  
% 
%         % 计算 B'B 的条件性
%         % rcond 接近 1 → 数值情况较好
%         % rcond 很小 → 矩阵可能病态
%         % rcond ≈ 0 → 非常接近奇异
%         rcond_val = rcond(B'*B); 
%         fprintf("rcond(B'B) = %g\n", rcond_val);
% 
%         %% 4️⃣ 使用spmak构造样条
%         sp = spmak(knot, ctrl');
% 
%         %% 5️⃣ 计算拟合误差（与原始曲线距离）
%         % 当前拟合曲线点
%         ys_fit = fnval(sp, us)';
% 
%         % 参数对应点之间的欧氏距离
%         err_list = vecnorm(ys_fit - ys, 2, 2);
% 
%         % 平均拟合误差
%         err = mean(err_list);
% 
%         % 最大拟合误差（建议同时记录）
%         err_max = max(err_list);
% 
%         fprintf('文件%d - 迭代%d: 节点=%d, 平均误差=%.6f, 最大误差=%.6f\n', ...
%             i, iter, number_knot, err, err_max);
% 
%         %% 6️⃣ 误差过大则增加节点数量
%         if err > tol
%             number_knot = number_knot + 1;
%         end
%     end
% 
%     %% === 结果保存与可视化 ===
%     figure('Color','w');
%     hold on; grid on; axis equal;
% 
%     plot(ys(:,1), ys(:,2), 'ko', ...
%     'MarkerSize', 1, ...
%     'MarkerFaceColor', 'k', ...
%     'DisplayName', '输入点');
% 
%     fnplt(sp_ref, 'g--', 2.5);
%     fnplt(sp, 'r-', 1.5);
% 
%    % 顺序必须对应：输入点、原始曲线、拟合曲线
%    legend('输入点', '原始曲线', '拟合曲线', 'Location', 'best'); 
%    title(sprintf('文件%d拟合结果 (误差=%.6f)', i, err));
% 
%     % 保存最终节点向量（每行一个数，6位小数）
%     out_knot_name = sprintf('Adaptive_knot%d.txt', i-1);
%     knot_col = knot(:);                % 确保为列向量
%     fid = fopen(out_knot_name, 'w');
%     if fid == -1
%         error('无法创建文件: %s', out_knot_name);
%     end
%     fprintf(fid, '%.6f\n', knot_col);  % 每行写一个数，保留6位小数
%     fclose(fid);
%     fprintf('✅ 已保存节点向量到文件: %s\n', out_knot_name)
% 
%     %% === 保存拟合控制点（3D，逗号分隔） ===
%     % 打印控制点
%     fprintf('\n===== 文件%d 拟合控制点 (%d个) =====\n', i, size(ctrl,1));
%     for j = 1:size(ctrl,1)
%         fprintf('   %7.4f,%9.4f,%9.4f\n', ctrl(j,1), ctrl(j,2), ctrl(j,3));
%     end
%     out_ctrl_name = sprintf('pointsfit%d.txt', i-1);
%     fid = fopen(out_ctrl_name, 'w');
%     if fid == -1
%         error('无法创建文件: %s', out_ctrl_name);
%     end
% 
%     for j = 1:size(ctrl,1)
%         fprintf(fid, '%10.4f,%10.4f,%10.4f\n', ctrl(j,1), ctrl(j,2), ctrl(j,3));
%     end
%     fclose(fid);
%     fprintf('✅ 已保存拟合控制点到文件: %s\n', out_ctrl_name);
% end







%==========================================================================
%版本1，加截断，有效改善异常值，但是达不到精度要求
%==========================================================================
clc; clear; close all;


%% === 1️⃣ 扫描所有文件 ===
par_files = dir('para*.txt'); %寻找 para*.txt 文件
resample_files = dir('resample_points*.txt');
cpts_files = dir('POINTS*.DAT');  % 原始曲线控制点文件
knot_files = dir('knots*.txt');   % 原始曲线节点向量文件
num_files = numel(par_files);  %计算数组中元素的数量
% 对每一个 POINTS 文件，取出文件名，然后把文件名中的编号提取出来。
nums = zeros(length(cpts_files),1);
for i = 1:length(cpts_files)
    name = cpts_files(i).name;
    % 提取数字（比如 POINTS12.DAT → 12,这里一定要记得修改成 对应的文件后缀）
    nums(i) = sscanf(name, 'POINTS%d.DAT');
end

% 按数字排序
[~, idx] = sort(nums);%按数字排序并得到排序索引

% 排序后的文件结构体
cpts_files = cpts_files(idx);%根据 idx 重新排列文件结构体
fprintf('找到 %d 组文件。\n', num_files);

%%%%%%%%%%%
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
%%%%%%%%%%%%%%%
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
%%%%%%%%%%%%%%%%%%%%%%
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







%% === 2️⃣ 参数设置 ===
order = 4;              % 样条阶数（4表示三次B样条）
tol = 1e-5;             % 误差限，对应平均参数对应点几何误差容差。
max_iter = 1000;          % 最大迭代次数
number_knot_init = 8;  % 初始节点数
%% ============================================================
%  保存所有文件的最终统计信息
% =============================================================

iteration_history_all = nan(num_files, 1);
final_r_all           = nan(num_files, 1);
final_err_all         = nan(num_files, 1);
final_err_max_all     = nan(num_files, 1);

status_all = strings(num_files, 1);
%% === 3️⃣ 主循环 ===
for i = 1:num_files

    fprintf('\n========================================\n');
    fprintf('===== 处理第 %d 组文件 =====\n', i);
    fprintf('========================================\n');

    %% === 读取输入参数文件与采样点 ===
    us = load(par_files(i).name);
    ys = load(resample_files(i).name);
     %% --------------------------------------------------------
    % 2. 检查输入数据是否存在 NaN / Inf
    % ---------------------------------------------------------

    % if any(~isfinite(us(:))) || any(~isfinite(ys(:)))
    % 
    %     fprintf('\n');
    %     fprintf('!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n');
    %     fprintf('⚠️ 文件 %d 输入数据出现 NaN / Inf！\n', i);
    %     fprintf('⚠️ 立即终止整个程序。\n');
    %     fprintf('!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n');
    %     fprintf('\n');
    % 
    %     break;
    % end

    [n, dim] = size(ys);

    %% === 初始化节点数与误差 ===
    number_knot = number_knot_init;
    err = inf;
    err_max = inf;
    iter = 0;

    %% === 读取原始曲线（用于误差评估） ===
    ctrl_ref = load(cpts_files(i).name);

    knot_ref = load(knot_files(i).name);
    knot_ref = [knot_ref(1); knot_ref; knot_ref(end)];

    sp_ref = spmak(knot_ref', ctrl_ref');

    % 用于保存每次有效拟合的结果
    knot_history = [];
    err_history = [];
    err_max_history = [];

     % 异常标志
    abnormal = false;


    %% === 开始迭代拟合 ===
    while err > tol && iter < max_iter

        iter = iter + 1;

        % fprintf('\n---------- 迭代 %d / %d ----------\n', ...
        %     iter, max_iter);
        % 
        % fprintf('当前节点数 r = %d\n', number_knot);


        %% 1️⃣ 生成节点向量

        % 根据特征函数生成自适应节点
        [knot_candidate, deltaF] = gene_knot_fast(us, ys, order, number_knot);

        knot_candidate = sort(knot_candidate);

        % fprintf('Delta F = %.12g\n', deltaF);
        % 
        % fprintf('生成节点:\n');
        % disp(knot_candidate');


        %% 2️⃣ 构造 B 样条基函数矩阵

        B = spcol(knot_candidate, order, us);

        [nB, nBasis] = size(B);

        % fprintf('B size = %d × %d\n', nB, nBasis);

         %% ----------------------------------------------------
        % 5.3 检查 B 矩阵是否秩亏
        %
        %     ★ 只要秩亏：
        %       1. 立即打印
        %       2. abnormal = true
        %       3. break 跳出 while
        %       4. while 后面的 if abnormal 再跳出 for
        %
        %     ★ 不增加 number_knot
        %     ★ 不进入下一轮
        % -----------------------------------------------------

        %% 3️⃣ 检查 B 是否秩亏

        rankB = rank(B);

        % fprintf('rank(B) = %d / %d\n', rankB, nBasis);

        if rankB < nBasis
                fprintf('\n');
                fprintf('!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n');
                fprintf('⚠️ 文件 %d 出现秩亏！\n', i);
                fprintf('⚠️ 当前迭代 = %d\n', iter);
                fprintf('⚠️ 当前节点参数 r = %d\n', number_knot);
                fprintf('⚠️ B 矩阵尺寸 = %d × %d\n', nB, nBasis);
                fprintf('⚠️ B 矩阵秩 = %d / %d\n', rankB, nBasis);
                fprintf('⚠️ 立即终止当前文件以及后续所有文件。\n');
                fprintf('!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n');

                %% 保存当前文件的统计信息
                iteration_history_all(i) = iter;
                 final_r_all(i) = length(knot_candidate);
                status_all(i) = "秩亏终止";

                abnormal = true;
                break;
        end


        % fprintf('✓ B 矩阵列满秩，接受当前节点方案。\n');
        % fprintf('knot长度 = %d\n', length(knot_candidate));
        % fprintf('B尺寸 = %d × %d\n', size(B,1), size(B,2));
        % fprintf('B秩 = %d\n', rankB);
        % fprintf('rcond(B''B) = %.3e\n', rcond(B' * B));


        %% 4️⃣ 检查 B'B 的数值条件

        rcond_val = rcond(B' * B);

        % fprintf('rcond(B''B) = %g\n', rcond_val);


        %% 5️⃣ 最小二乘求解控制点

        ctrl_candidate = (B' * B) \ (B' * ys);


        %% 6️⃣ 使用 spmak 构造样条

        sp_candidate = spmak( ...
            knot_candidate, ...
            ctrl_candidate');


        %% 7️⃣ 计算参数对应点误差

        ys_fit = fnval(sp_candidate, us)';

        % 每一个参数对应点的欧氏距离
        err_list = vecnorm(ys_fit - ys, 2, 2);

        % 平均误差
        err = mean(err_list);

        % 最大误差
        err_max = max(err_list);
        %% ----------------------------------------------------
        % 5.8 检查误差是否出现 NaN / Inf
        % -----------------------------------------------------

        if ~isfinite(err) || ~isfinite(err_max)
            fprintf('\n');
            fprintf('!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n');
            fprintf('⚠️ 文件 %d 出现 NaN / Inf！\n', i);
            fprintf('⚠️ 当前迭代 = %d\n', iter);
            fprintf('⚠️ 当前节点参数 r = %d\n', number_knot);
            fprintf('⚠️ 平均误差 = %g\n', err);
            fprintf('⚠️ 最大误差 = %g\n', err_max);
            fprintf('⚠️ 立即终止整个程序。\n');
            fprintf('!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n');

            %% 保存当前文件的统计信息
            iteration_history_all(i) = iter;
            final_r_all(i) = number_knot;
            final_err_all(i) = err;
            final_err_max_all(i) = err_max;
            status_all(i) = "NaN/Inf终止";

            abnormal = true;

            break;
        end


        % fprintf(['文件%d - 迭代%d: 节点=%d, ' ...
        %          '平均误差=%.12f, 最大误差=%.12f\n'], ...
        %     i, iter, number_knot, err, err_max);
        % 保存当前节点数量和误差
        knot_history(end+1) = number_knot;
        err_history(end+1) = err;
        err_max_history(end+1) = err_max;


        %% 8️⃣ 保存当前有效结果

        knot = knot_candidate;
        ctrl = ctrl_candidate;
        sp = sp_candidate;


        %% 9️⃣ 判断是否达到误差要求

        if err <= tol

            fprintf('✓ 达到误差精度要求：err <= tol\n');
            fprintf('✓ 停止迭代。\n');

            break;

        else

            fprintf('× 尚未达到误差精度要求：err > tol\n');

            % 只有没有达到 tol，才增加 r
            number_knot = number_knot + 1;

            fprintf('→ 增加节点数，下一次 r = %d\n', ...
                number_knot);

        end

    end

%% ========================================================
% 保存正常结束文件的统计信息（在文件循环内）
% ========================================================

iteration_history_all(i) = iter;

if ~isempty(knot)

    % 最终完整 knot vector 的节点总数
    final_r_all(i) = length(knot);

    final_err_all(i) = err;
    final_err_max_all(i) = err_max;

end

if err <= tol

    status_all(i) = "达到误差要求";

elseif iter >= max_iter

    status_all(i) = "达到最大迭代次数";

else

    status_all(i) = "正常结束";

end

%% ========================================================
    %  如果出现异常，停止整个 for
    % ========================================================

    if abnormal

        fprintf('\n');
        fprintf('============================================================\n');
        fprintf('⚠️ 检测到异常，程序停止。\n');
        fprintf('============================================================\n');

        break;
    end


    %% === 4️⃣ 迭代结束 ===

    fprintf('\n========================================\n');
    fprintf('===== 文件%d 迭代结束 =====\n', i);
    fprintf('========================================\n');

    fprintf('实际迭代次数 = %d\n', iter);
    fprintf('最终节点数量 r = %d\n', number_knot);
    fprintf('完整 knot vector 长度 = %d\n', length(knot));
    fprintf('最终平均误差 = %.12f\n', err);
    fprintf('最终最大误差 = %.12f\n', err_max);
    fprintf('最终 Delta F = %.12g\n', deltaF);

    fprintf('\n========================================\n');
    fprintf('最终完整 knot vector:\n');
    fprintf('========================================\n');

    knot_full = knot(:);

    fprintf('完整 knot vector 长度 = %d\n', length(knot_full));
    fprintf('完整 knot vector =\n');

for j = 1:length(knot_full)
    fprintf('knot(%d) = %.12f\n', j, knot_full(j));
end

    if err <= tol
        fprintf('✓ 最终结果满足误差精度 tol = %.6g\n', tol);
    else
        fprintf('⚠️ 达到最大迭代次数，但仍未满足误差精度。\n');
    end


    %% === 5️⃣ 结果可视化 ===
    figure;
    plot(knot_history, err_history, '-*', 'LineWidth', 1);
    xlabel('节点数量 r');
    ylabel('平均误差');
    title('节点数量与拟合误差');
    grid on;

    figure('Color','w');
    hold on;
    grid on;
    axis equal;

    plot(ys(:,1), ys(:,2), 'ko', ...
        'MarkerSize', 2, ...
        'MarkerFaceColor', 'k', ...
        'DisplayName', '输入点');

    fnplt(sp_ref, 'g--', 2.5);
    fnplt(sp, 'r-', 1.5);

    legend('输入点', '原始曲线', '拟合曲线', ...
        'Location', 'best');

    title(sprintf('文件%d拟合结果 (平均误差=%.6f)', ...
        i, err));


    %% === 6️⃣ 保存最终节点向量 ===

    out_knot_name = sprintf('Adaptive_knot%d.txt', i-1);

    knot_col = knot(:);

    fid = fopen(out_knot_name, 'w');

    if fid == -1
        error('无法创建文件: %s', out_knot_name);
    end

    fprintf(fid, '%.6f\n', knot_col);

    fclose(fid);

    fprintf('✅ 已保存节点向量到文件: %s\n', ...
        out_knot_name);


    % %% === 7️⃣ 保存最终拟合控制点 ===
    % 
    % fprintf('\n===== 文件%d 拟合控制点 (%d个) =====\n', ...
    %     i, size(ctrl,1));
    % 
    % for j = 1:size(ctrl,1)
    % 
    %     fprintf('   %7.4f,%9.4f,%9.4f\n', ...
    %         ctrl(j,1), ctrl(j,2), ctrl(j,3));
    % 
    % end

    out_ctrl_name = sprintf('pointsfit%d.txt', i-1);

    fid = fopen(out_ctrl_name, 'w');

    if fid == -1
        error('无法创建文件: %s', out_ctrl_name);
    end

    for j = 1:size(ctrl,1)

        fprintf(fid, '%10.4f,%10.4f,%10.4f\n', ...
            ctrl(j,1), ctrl(j,2), ctrl(j,3));

    end

    fclose(fid);

    fprintf('✅ 已保存拟合控制点到文件: %s\n', ...
        out_ctrl_name);

end
%% ============================================================
% 输出所有文件的最终统计结果
% =============================================================

fprintf('\n\n');
fprintf('============================================================\n');
fprintf('                  所有文件迭代统计\n');
fprintf('============================================================\n');

fprintf('%8s %12s %12s %18s %18s %20s\n', ...
    '文件', ...
    '迭代次数', ...
    '完整knot数', ...
    '平均误差', ...
    '最大误差', ...
    '状态');

fprintf('------------------------------------------------------------------------------------------\n');

for i = 1:num_files

    fprintf('%8d %12.0f %12.0f %18.10e %18.10e %20s\n', ...
        i, ...
        iteration_history_all(i), ...
        final_r_all(i), ...
        final_err_all(i), ...
        final_err_max_all(i), ...
        status_all(i));

end

fprintf('============================================================\n');