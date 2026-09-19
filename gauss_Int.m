function comp = gauss_Int(f, a, b, nn)


    if nn == 2
        s=[-1 1]/sqrt(3);
        wt=[1 1];        
    elseif nn == 3
        s = [-sqrt(3/5) 0 sqrt(3/5)];
        wt = [5 8 5]/9;
        
    elseif nn == 4        
        s = [   -sqrt((15+2*sqrt(30))/35),  -sqrt((15-2*sqrt(30))/35), ...
            sqrt((15-2*sqrt(30))/35),   sqrt((15+2*sqrt(30))/35)];
        wt = [  (90-5*sqrt(30))/180,    (90+5*sqrt(30))/180,...
            (90+5*sqrt(30))/180,    (90-5*sqrt(30))/180];
    elseif nn == 5        
        s(1)=.906179845938664 ; s(2)=.538469310105683;
        s(3)=.0;      s(4)=-s(2) ; s(5)=-s(1);
        wt(1)=.236926885056189 ; wt(2)=.478628670499366;
        wt(3)=.568888888888889 ; wt(4)=wt(2) ; wt(5)=wt(1);
    end
   % transform to  s \in[-1,1]
    s = (b-a)/2*s+(b+a)/2
    jac = (b-a)/2;% dx = jac * ds
    
    i = 0; 
    for t = 1:length(s)
        i = i + 1;
        ff(i) = f(s(i));
    end
   
    uf = wt.* ff .* jac;
    comp = sum(uf);
   
