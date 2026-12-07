% Cost Function Definition
function COST = PMSM_FOC_FUN_FW_1(P,V,PLOT)
R = P(1);
L = P(2);
phi = P(3);
W = P(4);
Vmax = P(5);
Iref = P(6);
NI = P(7);
NT = P(8);
tsim = P(9);
I_max= P(10);

epsilon=10^-3;

KP=V(1);
KI=V(2);

% Simulation parameters
NV = 0.5;
ovr_cost = 0;
Fs = 20e3;
Ts = 1/Fs;
Lsim = floor(tsim/Ts);
Lrnd = 4;
A = [-R/L, W; -W, -R/L];
B = [1/L, 0, 0; 0, 1/L, -phi/L];
[Ad, Bd] = c2d(A, B, Ts);
COST = 0;

Id_mean=zeros(Lsim,1);
Id_max=zeros(Lsim,1);
Iq_mean=zeros(Lsim,1);
Iq_max=zeros(Lsim,1);
Vd_mean=zeros(Lsim,1);
Vd_max=zeros(Lsim,1);
Vq_mean=zeros(Lsim,1);
Vq_max=zeros(Lsim,1);
t=(0:Lsim-1)'*Ts;

Ir=Iref;
Im=I_max;

Vm=Vmax;
P=phi;


Idq_ref=zeros(2,1);

Iq = Iref;
a = (L^2*W^2 + R^2);
b = 2*L*phi*W^2;
c = Iq.^2*L.^2*W.^2 + Iq^2*R.^2 + 2*Iq*phi*R*W + phi.^2*W.^2 - Vmax.^2;
DELTA_1 = b^2 - 4*a*c;
%id=-sqrt(DELTA_1)-b/2*a;
id=+sqrt(DELTA_1)-b/2*a;

for SWP1=1:len_W
W=W_SWP(SWP1);

W1_m1=0;
W2_m1=0;
W3_m1=0;
W4_m1=0;
W5_m1=0;

Iq = Iref;
a = (L^2*W^2 + R^2);
b = 2*L*phi*W^2;
c = Iq.^2*L.^2*W.^2 + Iq^2*R.^2 + 2*Iq*phi*R*W + phi.^2*W.^2 - Vmax.^2;
DELTA_1 = b^2 - 4*a*c;
id=(+sqrt(DELTA_1)-b)/2/a;

if DELTA_1<0
    Id_MTPV=-(W.^2*L*P)/(R.^2+L.^2*W.^2);
    Iq_MTPV =(Vm*sqrt(R.^2+L.^2*W.^2)-(R*P*W))/(R.^2+L.^2*W.^2);
    if sqrt(Iq_MTPV.^2+Id_MTPV.^2)<Im
        Id=Id_MTPV;
        Iq=Iq_MTPV;
        a   =   L.^2*Id.^2      +    phi.^2      +   L.^2*Iq.^2   +   2*L*Id*phi;
        b   =   2*R*Iq*L*Id   +   2*R*Iq*phi  -   2*L*Iq*Id ;
        c   =   R.^2*Iq.^2      +   R.^2*Id.^2    -   Vmax.^2;
        W5_m1=(sqrt(b.^2-4*a*c)-b)/2/a;
        %W5_m2=(-sqrt(b.^2-4*a*c)-b)/2/a
        sector=5;

    else
        k=R.^2*Im.^2+L.^2*W.^2*Im.^2+P.^2*W.^2-Vm.^2;
        a=(4*L.^2*P.^2*W.^4+4*R.^2*P.^2*W.^2);
        b=(4*L*P*W.^2*k);
        c=k.^2-4*R.^2*Im.^2*P.^2*W.^2;
        DELTA_2=b.^2-4*a*c;
        if DELTA_2>0
            Id4b=(-sqrt(b.^2-4*a*c)-b)/2/a;%%%%%%%%%%%%%
            Id=Id4b;
            Iq=sqrt(Im.^2-Id4b.^2);
            sector=4;
        a   =   L.^2*Id.^2      +    phi.^2      +   L.^2*Iq.^2   +   2*L*Id*phi;
        b   =   2*R*Iq*L*Id   +   2*R*Iq*phi  -   2*L*Iq*Id ;
        c   =   R.^2*Iq.^2      +   R.^2*Id.^2    -   Vmax.^2;
        W4_m1=(sqrt(b.^2-4*a*c)-b)/2/a;
        %W4_m2=(-sqrt(b.^2-4*a*c)-b)/2/a

        else
        W_overspeed=Vm*R/sqrt(R^2*phi^2-L^2*Vm^2);
        display(W_overspeed);
        sector=-11

        end
   end
else
    if  id>0
    Id=0;
    Iq=Iref;
    sector=1;
        a   =   L.^2*Id.^2      +    phi.^2      +   L.^2*Iq.^2   +   2*L*Id*phi;
        b   =   2*R*Iq*L*Id   +   2*R*Iq*phi  -   2*L*Iq*Id ;
        c   =   R.^2*Iq.^2      +   R.^2*Id.^2    -   Vmax.^2;
        W1_m1=(sqrt(b.^2-4*a*c)-b)/2/a;
        %W1_m2=(-sqrt(b.^2-4*a*c)-b)/2/a
    else
    Iq=Iref;
    a=(L^2*W^2 + R^2);
    b=(2*L*P*W^2);
    c=Iq^2*L^2*W^2 + Iq^2*R^2 + 2*Iq*P*R*W + P^2*W^2 - Vm.^2;
    Id4b=(-sqrt(b.^2-4*a*c)-b)/2/a;
         if (sqrt(Id4b^2+Iq^2)<Im)
            Id=Id4b;
            Iq=Iref;
            sector=2;
        a   =   L.^2*Id.^2      +    phi.^2      +   L.^2*Iq.^2   +   2*L*Id*phi;
        b   =   2*R*Iq*L*Id   +   2*R*Iq*phi  -   2*L*Iq*Id ;
        c   =   R.^2*Iq.^2      +   R.^2*Id.^2    -   Vmax.^2;
        W2_m1=(sqrt(b.^2-4*a*c)-b)/2/a;
        %W2_m2=(-sqrt(b.^2-4*a*c)-b)/2/a
        else
            k=R.^2*Im.^2+L.^2*W.^2*Im.^2+P.^2*W.^2-Vm.^2;
            a=(4*L.^2*P.^2*W.^4+4*R.^2*P.^2*W.^2);
            b=(4*L*P*W.^2*k);
            c=k.^2-4*R.^2*Im.^2*P.^2*W.^2;
            DELTA_2=b.^2-4*a*c;
            Id3b=(-sqrt(b.^2-4*a*c)-b)/2/a;
            Iq=sqrt(Im.^2-Id3b.^2);
            if DELTA_2>0
                    Id=Id3b;
                    Iq=sqrt(Im.^2-Id3b.^2);
                    sector=3;
        a   =   L.^2*Id.^2      +    phi.^2      +   L.^2*Iq.^2   +   2*L*Id*phi;
        b   =   2*R*Iq*L*Id   +   2*R*Iq*phi  -   2*L*Iq*Id ;
        c   =   R.^2*Iq.^2      +   R.^2*Id.^2    -   Vmax.^2;
        W3_m1=(sqrt(b.^2-4*a*c)-b)/2/a;
        %W3_m2=(-sqrt(b.^2-4*a*c)-b)/2/a
             else
                  W_overspeed=Vm*R/sqrt(R^2*phi^2-L^2*Vm^2);
                  display(W_overspeed);

            end
        end
 end
end
end

if PLOT==1
    fprintf('Sector=%d', sector);
end

for m = 1:Lrnd
    % Initialize state vectors
    Idq = zeros(2, 1);
    Idq_z = zeros(2, 1);
    Udq_z = zeros(2, 1);
    Udq = zeros(2, 1);
    ITRdq = zeros(2, 1);
    PTRdq = zeros(2, 1);
    ITRt1=0;
    ITRr1=0;
    ITRt2=0;
    ITRr2=0;
    ovrmaxd = 0;
    ovrmaxq = 0;
    ovrmaxI = 0;

    % Initial conditions
    Udq_z(2) = W * phi;
    Udq(2) = W * phi;
    ITRdq(1) = 0;
    ITRdq(2) = W * phi;
    teta_dist = 2 * pi * m / 4;
    ITRdq = ITRdq + [cos(teta_dist); sin(teta_dist)] * NV;
    for n = 1:Lsim
        % Generate noise with the random stream
        tet_err = randn() * NT;
        Idq_err = randn(2, 1) * NI;
        co = cos(tet_err);
        so = sin(tet_err);
        rot = [co, -so; so, co];
        Idq_m = rot * (Idq_z + Idq_err);
        Edq = Idq_ref - Idq_m;

        [~,ITRr1]=cart2pol(ITRdq(1),ITRdq(2));
        % Integral term
        ITRdq = ITRdq + Edq.*KI * Ts;

        [ITRt2,ITRr2]=cart2pol(ITRdq(1),ITRdq(2));
        ITRr2=min(ITRr2,Vmax*2);

        % Proportional term
        PTRdq = Edq * KP;

        % Control output
        Udq = ITRdq + PTRdq ;

        % Voltage saturation and Anti Windup Protection
        if norm(Udq) > Vmax
            Udq = (Udq / norm(Udq)) * Vmax;
            ITRr2=ITRr1;
        end
        [ITRdq(1),ITRdq(2)] = pol2cart(ITRt2,ITRr2);

        % Motor model update
        Idq_z = Idq;
        Idq = Ad * Idq + Bd * [Udq_z; W];
        Udq_z = Udq;

        % Update maximum current tracking
        ovrmaxI = max(ovrmaxI, norm(Idq));

        % Accumulate cost (normalized)
        COST = COST + sum(Edq.^2) / (Lrnd * Lsim)*(n/Lsim).^2;

        if PLOT==1
            Id_mean(n)=Id_mean(n)+Idq(1)/Lrnd;
            Iq_mean(n)=Iq_mean(n)+Idq(2)/Lrnd;
            Vd_mean(n)=Vd_mean(n)+Udq(1)/Lrnd;
            Vq_mean(n)=Vq_mean(n)+Udq(2)/Lrnd;

            Id_max(n)=max(Id_max(n),abs(Idq(1)));
            Iq_max(n)=max(Iq_max(n),abs(Idq(2)));
            Vd_max(n)=max(Vd_max(n),abs(Udq(1)));
            Vq_max(n)=max(Vq_max(n),abs(Udq(2)));

            if m==1
                Iq_1(n)=Idq(2);
                I_1(n)=norm(Idq);
            end
            if m==2
                Iq_2(n)=Idq(2);
                I_2(n)=norm(Idq);
            end
            if m==3
                Iq_3(n)=Idq(2);
                I_3(n)=norm(Idq);
            end
            if m==4
                Iq_4(n)=Idq(2);
                I_4(n)=norm(Idq);
            end

        end
    end
    % Overcurrent penalties
    overcurrent_limit = I_max * 1.2;
    costovrI = ((max(ovrmaxI - overcurrent_limit, 0))^2) * ovr_cost;
    % COST = COST + (costovrI)/Lrnd;
end

% Total cost
COST = COST;

if PLOT==1
    % plot(t,Id_mean);
    % hold on
    % plot(t,Iq_mean);
    % plot(t,Vd_mean);
    % plot(t,Vq_mean);
    % plot(t,Id_max,'--');
    % plot(t,Iq_max,'--');
    % plot(t,Vd_max,'--');
    % plot(t,Vq_max,'--');
    % hold off
    % legend('Id_mean','Iq_mean','Vd_mean','Vq_mean','Id_max','Iq_max','Vd_max','Vq_max');

    plot(t,Iq_1,t,Iq_2,t,Iq_3,t,Iq_4);
    % plot(t,I_1,t,I_2,t,I_3,t,I_4);
end
end
