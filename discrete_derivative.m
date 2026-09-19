function [us_d,ys_d] = discrete_derivative(us, ys, order);
% Input:
%   us : parameter values
%   ys : function values
%   order  : B-spline order
%
% Output:
%   us_d : parameter locations of the discrete derivative
%   ys_d : discrete (p-1)-th derivative values

N = length(us);

% i = 0; 
%for t = 1:N 
%    i = i + 1;
%    fy(i) = f(us(i))/area;
%end


us_t = us; 
ys_t = ys; 

%plot(us_t,ys_t)

for j=1:order
    for i=1:N-j
        us_t(i)=0.5*(us_t(i)+us_t(i+1));        
    end
    
    for i=1:N-j
        ys_t(i,:)=(ys_t(i+1,:)-ys_t(i,:))/(us(i+1)-us(i));
    end
    
    %for i=1:N-j
    %    fy(i)=(fy(i+1)-fy(i))/(us(i+1)-us(i));
    %end
    % figure(8+j)
    % plot(us_t,ys_t)
    % title('Derivative')
end

for i =1:N-order
    us_d(i) = us_t(i);
    ys_d(i,:) = ys_t(i,:);
end
end


%figure(8)
%plot(us_d,ys_d)