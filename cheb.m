function [D,x,T]=cheb(N)
if N==0, D=0; x=1; return, end
% N=2;
x = cos (pi*(0:N)/N)'; 
c = [2; ones(N-1,1); 2].*(-1).^(0:N)';
X = repmat(x,1,N+1);
dX = X-X';                  
D  = (c*(1./c)')./(dX+(eye(N+1)));      % off-diagonal entries
D  = D - diag(sum(D')); 
T=zeros(N+1,N+1); T(1,:)=1; T(2,:)=x;
    for i=2:N
    T(i+1,:)=2*x'.*T(i,:)-T(i-1,:);
    end
    T=transpose(T);
