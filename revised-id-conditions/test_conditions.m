R = 0.5;
L = 0.0002;
phi = 0.0044;
I_max= 8;
%%%%
W= 2800;
%%%% Operating Point

Vmax = 12;
Iref = 5;
Ir=Iref;
Im=I_max;
epsilon=10^-3;

Vm=Vmax;
P=phi;

Idq_ref=zeros(2,1);

Iq = Iref;
a = (L^2*W^2 + R^2);
b = 2*L*phi*W^2;
c = Iq^2*L^2*W^2 + Iq^2*R^2 + 2*Iq*phi*R*W + phi^2*W^2 - Vmax^2;
DELTA_1 = b^2 - 4*a*c;
%id=-sqrt(DELTA_1)-b/2*a;
id=+sqrt(DELTA_1)-b/2*a;


Iq=Ir;
Id=0;
a=(L.^2*(Id.^2+Iq.^2)+P.^2+2*L*Id*P);
b=(2*R*P*Iq);
c=R.^2*(Id.^2+Iq.^2)-Vm.^2;
W1=(sqrt(b.^2-4*a*c)-b)/2/a;
% W1b=(-sqrt(b.^2-4*a*c)-b)/2/a

Iq=Ir;
Id=-sqrt(Im.^2-Iq.^2);
a=(L.^2*(Id.^2+Iq.^2)+P.^2+2*L*Id*P);
b=(2*R*P*Iq);
c=R.^2*(Id.^2+Iq.^2)-Vm.^2;
W2=(sqrt(b.^2-4*a*c)-b)/2/a;
% W2b=(-sqrt(b.^2-4*a*c)-b)/2/a

Iq=0;
Id=-Im;
a=(L.^2*(Id.^2+Iq.^2)+P.^2+2*L*Id*P);
b=(2*R*P*Iq);
c=R.^2*(Id.^2+Iq.^2)-Vm.^2;
W3=(sqrt(b.^2-4*a*c)-b)/2/a;
% W3b=(-sqrt(b.^2-4*a*c)-b)/2/a

if DELTA_1<0
                Id_MTPV=-(W.^2*L*P)/(R.^2+L.^2*W.^2);
                Iq_MTPV =(Vm*sqrt(R.^2+L.^2*W.^2)-(R*P*W))/(R.^2+L.^2*W.^2);
                if sqrt(Iq_MTPV.^2+Id_MTPV.^2)<Im
                Idq_ref(1)=Id_MTPV;
                Idq_ref(2)=Iq_MTPV;
                sector=5;
                else
                    k=R.^2*Im.^2+L.^2*W.^2*Im.^2+P.^2*W.^2-Vm.^2;
                    a=(4*L.^2*P.^2*W.^4+4*R.^2*P.^2*W.^2);
                    b=(4*L*P*W.^2*k);
                    c=k.^2-4*R.^2*Im.^2*P.^2*W.^2;
                    DELTA_2=b.^2-4*a*c;
                     %Id4a=(sqrt(b.^2-4*a*c)-b)/2/a;
                    Id4b_1=(-sqrt(b.^2-4*a*c)-b)/2/a;
                    Iq=sqrt(Im.^2-Id4b_1.^2);
                    Vd=R*Id4b_1-L*W*Iq;
                    Vq=R*Iq+L*W*Id4b_1 + phi * W;
                    if DELTA_2>0
                     Idq_ref(1)=Id4b_1;
                     Idq_ref(2)=sqrt(Im.^2-Id4b_1.^2);
                     sector=4;
                    else
                     W_overspeed=Vm*R/sqrt(R^2*phi^2-L^2*Vm^2);
                        display(W_overspeed);
                        end
                end
else
    if  id>0
        Idq_ref(1)=0;
        Idq_ref(2)=Iref;
        sector=1;
    else
        Iq=Ir;
        a=(L.^2*W.^2 + R.^2);
        b=(2*L*P*W.^2);
        c=Iq.^2*L.^2*W.^2 + Iq.^2*R.^2 + 2*Iq*P*R*W + P.^2*W.^2 - Vm.^2;
        %Id4a=(sqrt(b.^2-4*a*c)-b)/2/a;
        Id4b_2=(-sqrt(b.^2-4*a*c)-b)/2/a;
        Vd=R*Id4b_2-L*W*Iq;
        Vq=R*Iq+L*W*Id4b + phi * W;
        if (sqrt(Id4b_2^2+Iq^2)<Im)
            Idq_ref(1)=Id4b_2;
            Idq_ref(2)=Iref;
            sector=2;
        else
            k=R.^2*Im.^2+L.^2*W.^2*Im.^2+P.^2*W.^2-Vm.^2;
            a=(4*L.^2*P.^2*W.^4+4*R.^2*P.^2*W.^2);
            b=(4*L*P*W.^2*k);
            c=k.^2-4*R.^2*Im.^2*P.^2*W.^2;
            DELTA_2=b.^2-4*a*c;
            %Id3a=(sqrt(b.^2-4*a*c)-b)/2/a;
            Id3b=(-sqrt(b.^2-4*a*c)-b)/2/a;
            Iq=sqrt(Im.^2-Id3b.^2);
            Vd=R*Id3b - L*W*Iq;
            Vq=R*Iq+L*W*Id3b + phi * W;
            if DELTA_2>0
                    Idq_ref(1)=Id3b;
                    Idq_ref(2)=sqrt(Im.^2-Id3b.^2);
                    sector=3;
             else
                  W_overspeed=Vm*R/sqrt(R^2*phi^2-L^2*Vm^2);
                  display(W_overspeed);
            end
        end
    end
end








 Vd=R*Id-L*W*Iq;
 Vq=R*Iq+L*W*Id + phi * W;
if (Im - sqrt(Id^2+Iq^2) <= epsilon)&&(Vm-sqrt(Vd.^2+Vq.^2)<=epsilon)
    if sector==2
       display("okeye")
    elseif sector==3
        k=R.^2*Im.^2+L.^2*W.^2*Im.^2+P.^2*W.^2-Vm.^2;
        a=(4*L.^2*P.^2*W.^4+4*R.^2*P.^2*W.^2);
        b=(4*L*P*W.^2*k);
        c=k.^2-4*R.^2*Im.^2*P.^2*W.^2;
        Id=(-sqrt(b.^2-4*a*c)-b)/2/a;
        Iq=sqrt(Im.^2-Id.^2);
        Iq=abs(Iq)+epsilon;
        Id=-(abs(Id)-epsilon);
        Vd=R*Id - L*W*Iq;
        Vq=R*Iq+L*W*Id + phi * W;
        if sqrt(Vq^2+Vd^2)==Vm
                display("sector 3 Nok ")
        else
           display("sector 3 ok ")
        end

    elseif sector==4
        k=R.^2*Im.^2+L.^2*W.^2*Im.^2+P.^2*W.^2-Vm.^2;
        a=(4*L.^2*P.^2*W.^4+4*R.^2*P.^2*W.^2);
        b=(4*L*P*W.^2*k);
        c=k.^2-4*R.^2*Im.^2*P.^2*W.^2;
        Id=(-sqrt(b.^2-4*a*c)-b)/2/a;%%%%%%%%%%%%%
        Iq=sqrt(Im.^2-Id.^2);
        Iq=abs(Iq)+epsilon;
        Id=-(abs(Id)-epsilon);
        Vd=R*Id - L*W*Iq;
        Vq=R*Iq+L*W*Id + phi * W;
        if sqrt(Vq^2+Vd^2)==Vm
           display("sector 4 Nok ")
        else
           display("sector 4 ok ")
        end

    else
        display("Nay1")
    end
else
    display("Nay2")
end
