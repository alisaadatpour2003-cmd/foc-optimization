% Cost Function Definition
 function COST = PMSM_FOC_FUN_3(Parameter,Variable,Display_Enable)
% %% Initialization Stage
% % Input Parameters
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

Display_Enable=0;
KP=1.2;
KI=5000;

if Vm<R*Im
    if Display_Enable
        disp('Error: Vm<R*Im');
    end
    COST=inf;
    return;
end
if Ir>Im
    if Display_Enable
        disp('Error: Ir>Im');
    end
    COST=inf;
    return;
end
if (R<0)||(L<0)||(P<0)||(W<0)||(Vm<0)||(Im<0)||(Im<0)||(Ir<0)||(NI<0)||(Tsim<0)
    if Display_Enable
        disp('Error: Some parameters are negative');
    end
    COST=inf;
    return;
end
% Optimization Variables
% KP=Variable(1);
% KI=Variable(2);
% Fixed parameters
Fs = 20e3;
Ts = 1/Fs;
Lsim = floor(Tsim/Ts);
Lrnd = 8;
A = [-R/L, W; -W, -R/L];
B = [1/L, 0, 0; 0, 1/L, -P/L];
[Ad, Bd] = c2d(A, B, Ts);
COST = 0;
t=(0:Lsim-1)'*Ts;
%% Field Weakening Current Reference Generation
if Display_Enable
    tet=(0:100-1)'/100*2*pi;
    for n=1:100
        co=cos(tet(n));
        so=sin(tet(n));
        I1=[co;so]*Im;
        V=[co;so]*Vm;
        E=[0;P*W];
        Z=[R -L*W;L*W R];
        Y=inv(Z);
        I2=Y*V-Y*E;
        Ix1(n)=I1(1);
        Iy1(n)=I1(2);
        Ix2(n)=I2(1);
        Iy2(n)=I2(2);
    end
    plot(Ix1,Iy1,Ix2,Iy2)
    grid on
end
Vm=Vm*1;
Iq=Ir;
a = (L^2*W^2 + R^2);
b = 2*L*P*W^2;
c = (R^2+L^2*W^2)*Iq^2+ 2*Iq*P*R*W + P^2*W^2 - Vm^2;
delta = b^2 - 4*a*c;
Id=(+sqrt(delta)-b)/2/a;
if delta>0
    if Id>0
        Id=0;
        if Display_Enable
            disp("Speed Range: MTPA (nominal)");
        end
    else
        if norm([Id Iq])<Im
            if Display_Enable
                disp("Speed Range: FW-1");
            end
        else
            k=(R^2+L^2*W^2)*Im.^2+P^2*W^2-Vm^2;
            a=(4*L^2*P^2*W^4+4*R^2*P^2*W^2);
            b=(4*R*P*W*k);
            c=k^2-4*L^2*Im^2*P^2*W^4;
            delta=b.^2-4*a*c;
            Iq=(+sqrt(delta)-b)/2/a;
            Id=-sqrt(Im.^2-Iq^2);
            if delta>0
                if Display_Enable
                    disp("Speed Range: FW-2");
                end
            else
                if Display_Enable
                    disp("Speed Range: Over-Speed");
                end
            end
        end
    end
else
    Id=-(W^2*L*P)/(R.^2+L^2*W^2);
    Iq=(Vm*sqrt(R^2+L^2*W^2)-(R*P*W))/(R^2+L^2*W^2);
    if norm([Id Iq])<Im
        if Display_Enable
            disp("Speed Range: MTPV");
        end
    else
        k=(R^2+L^2*W^2)*Im.^2+P^2*W^2-Vm^2;
        a=(4*L^2*P^2*W^4+4*R^2*P^2*W^2);
        b=(4*R*P*W*k);
        c=k^2-4*L^2*Im^2*P^2*W^4;
        delta=b.^2-4*a*c;
        Iq=(+sqrt(delta)-b)/2/a;
        Id=-sqrt(Im.^2-Iq^2);
        if delta>0
            if Display_Enable
                disp("Speed Range: FW-2");
            end
        else
            if Display_Enable
                disp("Speed Range: Over-Speed");
            end
        end
    end
end
Vm=Vm/1;
if norm([Id Iq])>Im*1.01
    if Display_Enable
        disp('Error: |I|>Im');
    end
    COST=inf;
    return;
end
Vd=R*Id-L*W*Iq;
Vq=R*Iq+L*W*Id+P*W;
if norm([Vd Vq])>Vm*1.01
    if Display_Enable
        disp('Error: |V|>Vm');
    end
    COST=inf;
    return;
end
if Display_Enable
    hold on
    plot(Id,Iq,'*')
    hold off
end
Idq_ref=[Id;Iq];
%% Time Transient Simulation
if Display_Enable
    Id_log=zeros(size(t));
    Iq_log=zeros(size(t));
    Vd_log=zeros(size(t));
    Vq_log=zeros(size(t));
    ITRd_LOG=zeros(size(t));
    ITRq_LOG=zeros(size(t));
    Ed_log=zeros(size(t));
    Eq_log=zeros(size(t));
end
if P*W>Vm
    Iq=0;
    a = (L^2*W^2 + R^2);
    b = 2*L*P*W^2;
    c = P^2*W^2 - Vm^2;
    delta = b^2 - 4*a*c;
    Id=(+sqrt(delta)-b)/2/a;
else
    Iq=0;
    Id=0;
end
Vd=R*Id-L*W*Iq;
Vq=R*Iq+L*W*Id+P*W;
for m = 1:Lrnd
    % Initialize state vectors
    Idq = [Id;Iq];
    Idq_z = [Id;Iq];
    Udq_z = [Vd;Vq];
    ITRdq = [Vd;Vq];
    % Initial conditions
    % teta_dist = 2 * pi * (m+0) / Lrnd;
    Vdq=[Vd;Vq];
    VdqN=Vdq/norm(Vdq)*NV;
    if norm(Vdq)==0
        VdqN=[NV;0];
    end
    % ITRdq = ITRdq + [cos(teta_dist); sin(teta_dist)] * NV;
    ITRdq = ITRdq - VdqN;
    for n = 1:Lsim
        % Generate noise with the random stream
        Idq_m = Idq_z + randn(2, 1) * NI;
        Edq = Idq_ref - Idq_m;
        Edq_true = Idq_ref - Idq;
        ITRr1 = norm(ITRdq);
        ITRdq = ITRdq + Edq * KI * Ts;
        ITRr2 = norm(ITRdq);
        PTRdq = Edq * KP;
        Udq = ITRdq + PTRdq;
        Udqr = norm(Udq);
        if Udqr > Vm
            ITRdq = ITRdq / ITRr2 * min(ITRr1,Vm*2);
            if ITRr1==0
                ITRdq=[0;0];
            end
        else
            ITRdq = ITRdq / ITRr2 * min(ITRr2,Vm*2);
            if ITRr2==0
                ITRdq=[0;0];
            end
        end
        Udq = Udq / Udqr * min(Udqr,Vm);
        if Udqr==0
            Udq=[0;0];
        end
        Idq_z = Idq;
        Idq = Ad * Idq + Bd * [Udq_z; W];
        Udq_z = Udq;
        K_cost = 1 / (Lrnd * Lsim);
        COST = COST + norm(Edq_true) * K_cost;
        if Display_Enable
            Id_log(n)=Idq(1);
            Iq_log(n)=Idq(2);
            Vd_log(n)=Udq(1);
            Vq_log(n)=Udq(2);
            ITRd_LOG(n)=ITRdq(1);
            ITRq_LOG(n)=ITRdq(2);
            Ed_log(n)=Edq_true(1);
            Eq_log(n)=Edq_true(2);
        end
    end
end
if Display_Enable==1
    plot(t,Vd_log,t,Vq_log,t,Id_log,t,Iq_log,t,ITRd_LOG,t,ITRq_LOG,t,Ed_log,t,Eq_log)
    legend('Vd','Vq','Id','Iq','ITRd','ITRq','Ed','Eq')
    drawnow
end
if Display_Enable
    fprintf('COST= %f\n',COST)
end
  end
