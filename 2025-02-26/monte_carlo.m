clc;clear;

%%%%
N=1e3;
Rmax=100;
Lmax=1;
Pmax=1;
Imax=100;
Vm=24;
Iref = 5;

Vmax = Vm;
Ir=Iref;
Se=zeros(1,N);
Sa=zeros(1,N);

vm_check1=zeros(1,N);
vm_check2=zeros(1,N);
vm_check3=zeros(1,N);

for n=1:N
    R=rand()*Rmax;
    L=rand()*Lmax;
    P=rand()*Pmax;
    Im=rand()*Imax;
    phi = P;
    I_max= Im;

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

for SWP1=1:len_W
W=W_SWP(SWP1);
Iq = Iref;
a = (L.^2*W.^2 + R.^2);
b = 2*L*phi*W.^2;
c = Iq.^2*L.^2*W.^2 + Iq.^2*R.^2 + 2*Iq*phi*R*W + phi.^2*W.^2 - Vmax.^2;
DELTA_1 = b.^2 - 4*a*c;
id=(+sqrt(DELTA_1)-b)/2/a;
if DELTA_1<0
    Id_MTPV=-(W.^2*L*P)/(R.^2+L.^2*W.^2);
    Iq_MTPV =(Vm*sqrt(R.^2+L.^2*W.^2)-(R*P*W))/(R.^2+L.^2*W.^2);
    if sqrt(Iq_MTPV.^2+Id_MTPV.^2)<Im
        Id=Id_MTPV;
        Iq=Iq_MTPV;
        sector=2;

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
            sector=3;
        else
         disp("W_overspeed");
        sector=5;
        end
   end
else
    if  id>0
    Id=0;
    Iq=Iref;
    sector=1;
    else
    Iq=Iref;
    a=(L.^2*W.^2 + R.^2);
    b=(2*L*P*W.^2);
    c=Iq.^2*L.^2*W.^2 + Iq^2*R.^2 + 2*Iq*P*R*W + P.^2*W.^2 - Vm.^2;
    Id4b=(-sqrt(b.^2-4*a*c)-b)/2/a;
         if ((sqrt(Id4b.^2+Iq.^2))<Im)
            Id=Id4b;
            Iq=Iref;
            sector=3;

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
             else
                  disp("W_overspeed");
                  sector=5;
            end
        end
   end
end

if sector==1
    vd_ch1=0;
    vd_ch2=0;
    vd_ch3=0;
    vq_ch1=0;
    vq_ch2=0;
    vq_ch3=0;
  %display("Sector 1 is ok");
  state=1;
elseif sector==2
    epsilon=10^-3;
    Id_ch1=Id + epsilon ;
    Id_ch2=Id - epsilon ;
    Iq_ch=Iq+epsilon;

    vd_ch1 = R * Id_ch1 - L*W*Iq_ch;
    vq_ch1 = R * Iq_ch + L*W*Id_ch1 + phi*W;

    vd_ch2 = R * Id_ch2 - L*W*Iq_ch;
    vq_ch2 = R * Iq_ch + L*W*Id_ch2 + phi*W;

   vd_ch3 = R * Id - L*W*Iq_ch;
    vq_ch3 = R * Iq_ch + L*W*Id + phi*W;

    if ((sqrt(vd_ch1.^2+vq_ch1.^2))~=Vmax) && ((sqrt(vd_ch2.^2+vq_ch2.^2)) ~= Vmax) && ((sqrt(vd_ch3.^2+vq_ch3.^2)) ~= Vmax)
        %display("Sector 2 is ok");
        state=1;
    else
        disp("Sector 2 is Nok");
        state=0;
    end
elseif sector==3
    epsilon=50*10^-3;
    Id_ch1=Id + epsilon ;
    Id_ch2=Id - epsilon ;
    Iq_ch=Iq;
    vd_ch1 = R * Id_ch1 - L*W*Iq_ch;
    vq_ch1 = R * Iq_ch + L*W*Id_ch1 + phi*W;
    vd_ch2 = R * Id_ch2 - L*W*Iq_ch;
    vq_ch2 = R * Iq_ch + L*W*Id_ch2 + phi*W;
    if ((sqrt(vd_ch1.^2+vq_ch1.^2))~=Vmax) && ((sqrt(vd_ch2.^2+vq_ch2.^2)) ~= Vmax)
        %display("Sector 3 is ok");
        state=1;
    else
        disp("Sector 3 is Nok");
        state=0;
    end
elseif sector==4
    epsilon=50*10^-3;
    Id_ch1=Id + epsilon ;
    Id_ch2=Id - epsilon ;
    Iq_ch=Iq+ epsilon;
    vd_ch1 = R * Id_ch1 - L*W*Iq_ch;
    vq_ch1 = R * Iq_ch + L*W*Id_ch1 + phi*W;
    vd_ch2 = R * Id_ch2 - L*W*Iq_ch;
    vq_ch2 = R * Iq_ch + L*W*Id_ch2 + phi*W;
    if ((sqrt(vd_ch1.^2+vq_ch1.^2))~=Vmax) && ((sqrt(vd_ch2.^2+vq_ch2.^2)) ~= Vmax)
        %display("Sector 4 is ok");
        state=1;
    else
        disp("Sector 4 is Nok");
        state=0;
    end
elseif sector ==5
    vd_ch1=0;
    vd_ch2=0;
    vd_ch3=0;
    vq_ch1=0;
    vq_ch2=0;
    vq_ch3=0;
    disp("this Sector is beyond the conditions");
    state=5;
else
    disp("this  Sector is beyond conditions");
    state=6;
    vd_ch1=0;
    vd_ch2=0;
    vd_ch3=0;
    vq_ch1=0;
    vq_ch2=0;
    vq_ch3=0;
end

Se(n)=sector;
Sa(n)=state;
vm_check1(n)=sqrt(vd_ch1.^2+vq_ch1.^2);
vm_check2(n)=sqrt(vd_ch2.^2+vq_ch2.^2);
vm_check3(n)=sqrt(vd_ch3.^2+vq_ch3.^2);



datalogger=[ (sqrt(vd_ch1.^2+vq_ch1.^2)) , (sqrt(vd_ch2.^2+vq_ch2.^2)) , (sqrt(vd_ch3.^2+vq_ch3.^2)) , W , R , P , Im , L , sector , state ];
writematrix(datalogger, 'data.csv', 'WriteMode', 'append');
end

end
