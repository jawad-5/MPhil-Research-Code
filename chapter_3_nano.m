%nano_chapter_3
clc,clear all,N = 60;
[D,x] = cheb(N); D2 = D^2; D2 = D2(2:N,2:N);    S = diag([0; 1 ./(1-x(2:N).^2); 0]);    
D4 = (diag(1-x.^2)*D^4 - 8*diag(x)*D^3 - 12*D^2)*S;    D4 = D4(2:N,2:N);
D = D(2:N,2:N);

phi=0.00;e=0.972; s=5;M=5; Pr=10;
%particle_properties
rp=5255; sigmap=5.62e-4; betap=7e-6; kp=0.58; cpp=650.59;
%fluid_properties
rf=1117.5; sigmaf=7.987e-3; betaf=0.00057; kf=0.2492; cpf=2382;

a1=1/(1-phi+phi*(rp/rf));
a2=1/((1-phi)^(2.5)*(1-phi+phi*(rp/rf)));
a3=1+(3*phi*((sigmap/sigmaf)-1))/(((sigmap/sigmaf)+2)+phi*((sigmap/sigmaf)-1));
a4=1-phi+phi*(((rp*betap)/(rf*betaf)));
a5=((kp+2*kf-2*phi*(kf-kp))/(kp+2*kf+phi*(kf-kp)))/(1-phi+phi*((rp*cpp)/(rf*cpf)));



loop=0.4:0.005:1.1;
loop1=6000:50:8000;

w=sqrt((e*(a2*s^2+a1*a3*M^2))/a2);
wb=((a1*a4)/(a2*s^2+a1*a3*M^2))*(x-sinh(w*x)/sinh(w));
wb2=((a1*a4)/(a2*s^2+a1*a3*M^2))*(-(w^2*sinh(w*x))/sinh(w));

for ii=1:length(loop1)
G=loop1(ii);
        parfor jj=1:length(loop)
a=loop(jj);%s=0;
I = eye(N-1);
    AA1=diag(wb(2:N))*(D2-(a^2)*I)-diag(wb2(2:N))*I+(((e^2)*1i)/(a*G))*((a2/e)*(D4+(a^4)*I-2*(a^2)*D2)-(a1*a3*M^2)*D2-(a2*s^2)*(D2-(a^2)*I)); 
    AA2=-(((e^2)*1i*(a1*a4))/(G*a))*D;
    AA3=I;
    AA4=diag(wb(2:N))*I+((a5*1i)/(Pr*G*a))*(D2-(a^2)*I);
    B1 = e*(D2-(a^2)*I);    B2 = zeros(N-1);    B3 = zeros(N-1);    B4 = I;
    AA = [AA1 AA2;AA3 AA4];    B = [B1 B2;B3 B4];    ee = eig(AA,B);
    if abs(real(ee))<=1e-4
s1=find(abs(ee)<=1e-4)
ee=ee(s1);
    [aa1 b]= min(abs(imag(ee)));
    FF(jj,:)=[loop(jj) G real(ee(b)) imag(ee(b))];
    ee(b);
    FF1(jj,:)=[loop(jj) G real(ee(b)) imag(ee(b))];
    else
[aa1 b]= min(abs(imag(ee)));
    FF(jj,:)=[loop(jj) G real(ee(b)) imag(ee(b))];
    ee(b);
    end
        end
if (isempty(find(abs(FF(:,3))<=1e-4))==0)
t=find(abs(FF(:,3))<=1e-4);
FF=FF(t,:);
end
[aa bb]=min(abs(FF(:,4)));cr_a(ii)=FF(bb,1);mg(ii,:)=[FF(bb,1) FF(bb,2) FF(bb,3) FF(bb,4)];mg1=mg;
fprintf('%.5f\t%.4f\t%.2f\t%.6f\t%.15f\n',Pr,mg(ii,1),mg(ii,2),mg(ii,3),1e5*mg(ii,4));
end
g3=mg;
re=find(abs(round(mg(:,end),12))<=1e-5);
    g3=mg(re,:);
    figure(1)
    hold on
    plot(g3(:,1),g3(:,2))


    % data_check_MHD(phi,e,s,M,A1,Pr,a,G)
    % data_check_MHD(0.04,0.973,5,3,1,30,1.158,1423.95)