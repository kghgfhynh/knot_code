% function [knot, deltaFs] = gene_knot_fast( us, ys, order, number_knot)
% %Input arguments:
% % order:
% %    B-spline order (2 for linear, 3 for quadratic, etc.)
% % x_sample: 
% %    random sample
% % parameters_x
% %    parameters of x_sample
% % number_knot
% %  the number of knot
% %
% % Output arguments:
% % knott:
% %   the node vector
% 
% m =  length(ys);
% 
% 
% [ubar,fp] = discrete_fea(us, ys, order);
% 
% % 使用梯形积分公式估计累计分布函数
% FF(1) = 0.0;
% for i=1:length(ubar)-1
%     ss(i) = (ubar(i+1)-ubar(i))*0.5*(fp(i+1)+fp(i)); 
%     FF(i+1)= FF(i)+ ss(i);
% end
% 
% % % plot cd of feature functions
% % figure(3)
% % plot(ubar,FF)
% % title('Cumulative feature')
% % 
% % figure(4)
% % plot(ubar,FF)
% % title('Knot placement')
% 
% % compute deltaf
% deltaF = FF(end)/number_knot; 
% 
% % inverse 
% uindex(1) =1;
% uindex2(1) = 1; 
% knot = [];
% for j=1:number_knot-1
%     % tv = find(FF > deltaF*j);
%     % uindex(j+1) = tv(1);
%     %%%%%%%%%%%%%
% tv = find(FF > deltaF*j, 1);   % 只取第一个
% 
% if isempty(tv)
%     % 如果找不到，把 knot 放在最后一个之前的位置（最安全）
%     tv = length(FF);
% end
% 
% uindex(j+1) = tv;
% %%%%%%%%%%%
%     if(tv(1)>1)
%         uindex2(j+1) = tv(1)-1; 
%     else
%         uindex2(j+1) = tv(1); 
%     end
%     df = FF(tv(1))- deltaF*j;
%     uj = ubar(tv(1));
%     ui = ubar(tv(1)-1);
%     fi = fp(tv(1)-1);
%     fj = fp(tv(1));
%     % uu = (fj*ui-fi*uj+(uj-ui)*sqrt(fi^2+2.0*df*(fj-fi)/(uj-ui)))/(fj-fi);
%     % ---- 修复关键表达式避免 NaN/Inf ----
% du  = uj - ui; % 目标节点就在这个区间里寻找。
% dfp = fj - fi;
% 
% eps_small = 1e-12;
% 
% % 避免 0 除法
% if abs(du) < eps_small
%     du = eps_small;
% end
% if abs(dfp) < eps_small
%     dfp = eps_small;
% end
% 
% % sqrt 内表达式
% inside = fi^2 + 2.0*df*dfp/du;
% if inside < 0
%     inside = 0;     % 避免 sqrt(负数)
% end
% 
% % 最终 uu，原来的节点计算公式
% uu = (fj*ui - fi*uj + du * sqrt(inside)) / dfp;
% 
% % 避免产生 NaN/Inf
% if ~isfinite(uu)
%     uu = 0.5*(ui + uj);   % 回退方案：简单线性插值
% end
% % 2️⃣ ⭐ 局部区间限制（强烈推荐）
% uu = max(min(uu, uj), ui);
% 
% % 3️⃣ ⭐ 全局区间限制（防止整体漂移）
% u_min = ubar(1);
% u_max = ubar(end);
% uu = max(min(uu, u_max), u_min);
% 
%     knot = [knot uu];
% end
% 
% 
% 
% % repeat the fist and the last elements to order 
% for j= 1:order
%     knot = [ubar(1) knot];
%     knot = [knot ubar(length(ubar))];
% end
% 
% % store deltaFs 从 FF 中取出对应位置的累计特征值。
% deltaFs = FF(uindex);
% 
% for i=1:length(deltaFs)-1
%     zz(i) = deltaFs(i+1)-deltaFs(i);
% end










function [knot, deltaF] = gene_knot_fast(us, ys, order, r)
% Generate adaptive knots using feature-guided knot placement
%
% Input:
%   us    : parameter values
%   ys    : input data points
%   order : B-spline order p
%   r     : prescribed number of knots
%
% Output:
%   knot  : generated knot parameters
%   deltaF: feature increment used for knot placement


%% 1. Compute feature points
[ubar, fp] = discrete_fea(us, ys, order);

%% 2. Compute original feature integral
[f_trap, F_old] = feature_integral(ubar, fp);

%% 3. Compute the maximum original feature value
Fmax_old = F_old(end);

%% 4. Determine Delta F from the prescribed knot number
deltaF = Fmax_old / (r - 1);

%% 5. Density limiting
f_new = min(f_trap, deltaF);

%% 6. Compute the new cumulative feature function
F_new = [0, cumsum(f_new)];
% ===== Plot =====
figure;
plot(ubar, F_old, 'k-', 'LineWidth', 1.8);
hold on;
plot(ubar, F_new, 'r--', 'LineWidth', 1.8);

xlabel('$u$', 'Interpreter', 'latex');
ylabel('$F(u)$', 'Interpreter', 'latex');

legend({'Original cumulative feature function', ...
        'Truncated cumulative feature function'}, ...
        'Interpreter', 'latex', ...
        'Location', 'best');

grid on;
box on;

set(gca, 'FontSize', 11);
%% 7. Knot placement

% Target feature values:
% 0, DeltaF, 2*DeltaF, ...

targetF = 0:deltaF:F_new(end);

% Make sure that the final feature value is included
if targetF(end) < F_new(end)
    targetF = [targetF, F_new(end)];
end

% Allocate memory
knot_pos = zeros(1, length(targetF));

% First knot
knot_pos(1) = ubar(1);

% Inverse mapping from F_new to parameter u
for k = 2:length(targetF)

    F_target = targetF(k);

    % Final knot
    if F_target >= F_new(end)
        knot_pos(k) = ubar(end);
        continue;
    end

    % Find the interval containing F_target
    j = find(F_new <= F_target, 1, 'last');

    % Values at the two ends of the interval
    F1 = F_new(j);
    F2 = F_new(j+1);

    u1 = ubar(j);
    u2 = ubar(j+1);

    % Linear inverse interpolation
    knot_pos(k) = u1 + ...
        (F_target - F1) / (F2 - F1) * (u2 - u1);

end

%% 8. Construct complete clamped B-spline knot vector

knot = [ ...
    repmat(ubar(1), 1, order), ...
    knot_pos(2:end-1), ...
    repmat(ubar(end), 1, order) ...
];
end