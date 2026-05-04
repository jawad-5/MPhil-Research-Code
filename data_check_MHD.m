function data_check_MHD(phi,e,s,M,A1,Pr,a,G)
clc,N = 60;
[D,x] = cheb(N); D2 = D^2;
D4=D2^2; 
D2 = D2(2:N,2:N);    S = diag([0; 1 ./(1-x(2:N).^2); 0]); 
D4 = (diag(1-x.^2)*D^4 - 8*diag(x)*D^3 - 12*D^2)*S;    
D4 = D4(2:N,2:N);
D = D(2:N,2:N);    
A=1;
%particle_properties
rp=5255; sigmap=5.62e-4; betap=7e-6; kp=0.58; cpp=650.59;
%fluid_properties
rf=1117.5; sigmaf=7.987e-3; betaf=0.00057; kf=0.2492; cpf=2382;

a1=1/(1-phi+phi*(rp/rf));
a2=1/((1-phi)^(2.5)*(1-phi+phi*(rp/rf)));
a3=1+(3*phi*((sigmap/sigmaf)-1))/(((sigmap/sigmaf)+2)+phi*((sigmap/sigmaf)-1));
a4=1-phi+phi*(((rp*betap)/(rf*betaf)));
a5=((kp+2*kf-2*phi*(kf-kp))/(kp+2*kf+phi*(kf-kp)))/(1-phi+phi*((rp*cpp)/(rf*cpf)));
if (phi==0)
w=sqrt((M^2+e*s^2)/(e*A1));
wb=(1/(M^2+e*s^2))*(x-sinh(w*x)/sinh(w));
wb2=-(w^2*sinh(w*x))/(sinh(w)*(M^2 + e*s^2));
else
% e=0.972;
% s=2;M=2;A1=10;
w=sqrt((e*(a2*s^2+a1*a3*M^2))/a2);
wb=((a1*a4)/(a2*s^2+a1*a3*M^2))*(x-sinh(w*x)/sinh(w));
wb2=((a1*a4)/(a2*s^2+a1*a3*M^2))*(-(w^2*sinh(w*x))/sinh(w));
end
% Pr=10;
% a=1.216;
% G=5184.2;
    I = eye(N-1);
    AA1=diag(wb(2:N))*(D2-(a^2)*I)-diag(wb2(2:N))*I+(((e^2)*1i)/(a*G))*((a2/e)*(D4+(a^4)*I-2*(a^2)*D2)-(a1*a3*M^2)*D2-(a2*s^2)*(D2-(a^2)*I)); 
    AA2=-(((e^2)*1i*(a1*a4))/(G*a))*D;
    AA3=I;
    AA4=diag(wb(2:N))*I+((a5*1i)/(Pr*G*a))*(D2-(a^2)*I);
    B1 = e*(D2-(a^2)*I);    B2 = zeros(N-1);    B3 = zeros(N-1);    B4 = I;
    AA = [AA1 AA2;AA3 AA4];    B = [B1 B2;B3 B4];    ee = eig(AA,B);
    [a1 b]= min(abs(imag(ee)));
    ee(b);
fprintf('%.5f\t%.4f\t%.4f\t%.6f\t%.15f\n',Pr,a,G,real(ee(b)),imag(ee(b)))
end