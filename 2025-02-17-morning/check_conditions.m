clc;clear;

R = 0.5;
L = 0.0002;
phi = 0.0044;
I_max= 8;

%%%%

%%%% Operating Point

Vmax = 12;
Iref = 5;
Vmax = 12;
Ir=Iref;
Im=I_max;
Vm=Vmax;

P=phi;




Iq=0;
Id=-Im;
a=(L.^2*(Id.^2+Iq.^2)+phi.^2+2*L*Id*phi);
b=(2*R*phi*Iq);
c=R.^2*(Id.^2+Iq.^2)-Vm.^2;
W3_limit=((sqrt(b.^2-4*a*c)-b)/2/a);
% W3b=(-sqrt(b.^2-4*a*c)-b)/2/a
DELTA_22=b.^2-4*a*c;

if DELTA_22>0
W3_limit=((sqrt(b.^2-4*a*c)-b)/2/a);
% W3b=(-sqrt(b.^2-4*a*c)-b)/2/a;
else
    W3_limit=Vm*R/sqrt(R^2*phi^2-L^2*Vm^2);
end

len_W=20;
W_MAX=W3_limit;
W_SWP=(0:len_W-1)'/len_W*W_MAX;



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
vd_ch = R * Id - L*W*Iq;
vq_ch = R * Iq + L*W*Id + phi*W;
vmax_ch = sqrt(vd_ch^2 + vq_ch^2 );
Im_ch=sqrt(Iq^2+Id^2);
W_array=[vmax_ch,sector,W,Im_ch];
writematrix(W_array, 'data.csv', 'WriteMode', 'append');
end
