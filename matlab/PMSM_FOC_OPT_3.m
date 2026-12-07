function Variable = PMSM_FOC_OPT_3(Parameter,Display_Enable)
R=Parameter(1);
L=Parameter(2);
P=Parameter(3);
W=Parameter(4);
Vm=Parameter(5);
Im=Parameter(6);
Ir=Parameter(7);
NI=Parameter(8);
NV=Parameter(9);
Tsim=Parameter(10);
KP_MIN=1e-2;
KP_MAX=1e2;
KI_MIN=KP_MIN*R/L;
KI_MAX=KP_MAX*R/L;
N_KP=100;
N_KI=100;
Ntotal=N_KP*N_KI;
X=(0:N_KP-1)'/N_KP;
Y=(0:N_KP-1)'/N_KP;
COST=zeros(N_KP,N_KI);
sz=size(COST);
COST_linear=zeros(N_KP*N_KI,1);
parfor n=1:Ntotal
    [x,y] = ind2sub(sz,n);
    KP=KP_MIN*exp(x/N_KP*log(KP_MAX/KP_MIN));
    KI=KI_MIN*exp(y/N_KI*log(KI_MAX/KI_MIN));
    Variable=[KP KI];
    COST_linear(n)=PMSM_FOC_FUN_3(Parameter,Variable,0);
end
COST=reshape(COST_linear,size(COST));
COST_FLT=imgaussfilt(log(COST),2);
OSR=10;
[X,Y] = meshgrid(0:N_KP-1,0:N_KI-1);
[Xq,Yq] = meshgrid(0:N_KP*OSR-1,0:N_KI*OSR-1);
Xq=Xq/OSR;
Yq=Yq/OSR;
COST_FLT_INTERP = interp2(X,Y,COST_FLT,Xq,Yq,'cubic');
if Display_Enable
    surf(Xq,Yq,COST_FLT_INTERP)
end
[M,I]=min(COST_FLT_INTERP,[],'all');
[X_opt,Y_opt]=ind2sub(size(COST_FLT_INTERP),I);
KP_opt=KP_MIN*exp(X_opt/N_KP/OSR*log(KP_MAX/KP_MIN));
KI_opt=KI_MIN*exp(Y_opt/N_KI/OSR*log(KI_MAX/KI_MIN));
Variable(1)=KP_opt;
Variable(2)=KI_opt;
end
