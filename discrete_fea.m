% function [ubar,fp] = discrete_fea(us, ys, order,f)
% % the set of feature points {fi} at parameter locations{¯ui}
% %Input arguments:
% % N
% %    length(x_sample)
% % order:
% %    B-spline order (2 for linear, 3 for quadratic, etc.)
% % x_sample: 
% %    random sample
% %
% % Output arguments:
% %  parameters_U
% %      parameters
% %  feature_points
% %      feature  points
% 
% %in order to plot feature function
% % l0 = min(ys); 
% % r0 = max(ys);
% %area = gauss_Int(f,l0,r0,5);
% m = length(us);
% 
% 
% % compute   
% [us_d,ys_d] = discrete_derivative(us, ys, order);
% 
% ubar(1) = us(1);
% fp(1) = 0; 
% 
% for i=1:length(ys_d)
%     ubar(i+1) = us_d(i);
%     fp(i+1) = (norm(ys_d(i)))^(1.0/order);  
% end
% 
% ubar(m-order+2) = us(m);
% fp(m-order+2) = 0;
% % ubar
% % fp
% %fp=fp(2:end);
% % 
% % figure(2)
% % plot(ubar,fp)
% % title('Feature function')
% 












function [ubar,fp] = discrete_fea(us, ys, order)
% Compute the feature points defined by Eqs. (3.3)-(3.4)
%
% Input:
%   us    : parameter values
%   ys    : input data points
%   order : B-spline order p
%
% Output:
%   ubar  : parameter locations of feature points
%   fp    : feature function values


m = length(us);


% compute   
[us_d,ys_d] = discrete_derivative(us, ys, order);

% Number of interior feature points
num_feature = m - order;

% Allocate memory
ubar = zeros(1, num_feature + 2);
fp   = zeros(1, num_feature + 2);

% First endpoint
ubar(1) = us(1);
fp(1) = 0;

for i=1:num_feature
    ubar(i+1) = us_d(i);
    fp(i+1) = (norm(ys_d(i,:)))^(1.0/order);  
end

ubar(end) = us(m);
fp(end) = 0;

end
