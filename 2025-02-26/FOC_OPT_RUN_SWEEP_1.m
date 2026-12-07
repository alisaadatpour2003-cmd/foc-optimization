% parpool;

%%%% Motor Parameters
R = 0.5;
L = 0.0002;
phi = 0.0044;
I_max= 8;
%%%%
%%%% Operating Point

Vmax = 12;
Iref = 5;
%%%%

%%%% Desired Simulation Time
tsim = 0.01;
%%%%

NI = 0.015;
NT = 0.01;

NI=0.015;
NT=0.01;



KP=1;
KI=3500;

KP_MIN=1e-2;
KP_MAX=1e2;

P=[R,L phi,W,Vmax,Iref,NI,NT,tsim,I_max];
V=[KP,KI];

% PMSM_FOC_FUN_FW_1(P,V,1);

Ir=Iref;
Im=I_max;
Vm=Vmax;
P=phi;

W_MPTV=(Vm*R)/(sqrt(R.^2*phi.^2-L.^2*Vm.^2));
Id_MTPV=-(W_MPTV.^2*L*P)/(R.^2+L.^2*W_MPTV.^2);

if abs(Id_MTPV)<Im
   W3_limit=(Vm*R)/(sqrt(R.^2*phi.^2-L.^2*Vm.^2));
else
     Iq=0;
     Id=-Im;
     a=(L.^2*(Id.^2+Iq.^2)+phi.^2+2*L*Id*phi);
     b=(2*R*phi*Iq);
     c=R.^2*(Id.^2+Iq.^2)-Vm.^2;
     W3_limit=(sqrt(b.^2-4*a*c)-b)/2/a;
end



len_W=20;
W_MAX=W3_limit;
W_SWP=(0:len_W-1)'/len_W*W_MAX;
KP_OPT_SWP=zeros(len_W,1);
KI_OPT_SWP=zeros(len_W,1);
COST_OPT_SWP=zeros(len_W,1);

P=[R,L phi,W,Vmax,Iref,NI,NT,tsim,I_max];
V=[KP,KI];

for SWP1=1:len_W
    W=W_SWP(SWP1);
    % m,n Y,X
    X=0:0.01:1; % KP
    Y=0:0.01:1; % KI*L/R
    M=length(Y);
    N=length(X);
    cost=zeros(M,N);
    P=[R,L phi,W,Vmax,Iref,NI,NT,tsim,I_max];
    V=[KP,KI];
    t=0;
    cost_opt=inf;
    grid_size=M*N;
    grid=zeros(grid_size,2);
    k=0;
    for m=1:M
        for n=1:N
            k=k+1;
            grid(k,:)=[m,n];
        end
    end
    prog=0;
    cost=zeros(M,N);
    cost_=zeros(M*N,1);
    global progress_counter;
    progress_counter=0;
    progress = parallel.pool.DataQueue;
    afterEach(progress, @(~) update_progress());
    div=floor(grid_size/100);
    for k=1:grid_size
        m_=grid(k,1);
        n_=grid(k,2);
        KP_=KP_MIN*exp(X(n_)*log(KP_MAX/KP_MIN));
        KI_=KP_MIN*exp(Y(m_)*log(KP_MAX/KP_MIN))*R/L;
        V_=[KP_,KI_];
        cost_(k) = PMSM_FOC_FUN_FW_1(P,V_,0);
        % if mod(k, div) == 0
        %     send(progress, 1);
        % end
    end
    k=0;
    for m=1:M
        for n=1:N
            k=k+1;
            cost(m,n)=cost_(k);
        end
    end
    cost_flt=imgaussfilt(log(cost),2);
    [min_val, linear_idx] = min(cost_flt(:));
    [m_opt, n_opt] = ind2sub(size(cost_flt), linear_idx);
    n_opt=min(n_opt,N-1);
    n_opt=max(n_opt,2);
    m_opt=min(m_opt,M-1);
    m_opt=max(m_opt,2);
    % surf(X,Y,log(cost))
    KP_OPT=mean(KP_MIN*exp(X(n_opt-1:n_opt+1)*log(KP_MAX/KP_MIN)));
    KI_OPT=mean(KP_MIN*exp(Y(m_opt-1:m_opt+1)*log(KP_MAX/KP_MIN))*R/L);
    % V=[KP_OPT,KI_OPT]
    % surf(X,Y,cost_flt)
    % total_cost = PMSM_FOC_FUN_FW_1(P,V,1)
    total_cost=PMSM_FOC_FUN_FW_1(P,V,0);

    KP_OPT_SWP(SWP1)=KP_OPT;
    KI_OPT_SWP(SWP1)=KI_OPT;
    COST_OPT_SWP(SWP1)=total_cost;
    fprintf('Progress: %.2f%%\n', (SWP1 / len_W) * 100);

end
tiledlayout(2,2)
nexttile
plot(W_SWP,KP_OPT_SWP)
title('KP')
nexttile
plot(W_SWP,KI_OPT_SWP)
title('KI')
nexttile
plot(W_SWP,COST_OPT_SWP)
title('COST')


function update_progress()
global progress_counter;
progress_counter = progress_counter + 1; % Increment global counter
fprintf('Progress: %.2f%%\n', (progress_counter / 100) * 100); % Display
end
