function W_MAX = PMSM_FOC_WMAX_3(Parameter, Display_Enable)
% Calculate the PMSM electrical speed limit from voltage and current limits.
R = Parameter(1);
L = Parameter(2);
P = Parameter(3);
Vm = Parameter(5);
Im = Parameter(6);

if Vm<R*Im
    if Display_Enable
        disp('Voltage is too low! Vm<R*Im')
    end
end
W_MAX=2000*2*pi;
W_MPTV=(Vm*R)/(sqrt(R^2*P^2-L^2*Vm^2));
Id_MTPV=-(W_MPTV^2*L*P)/(R^2+L^2*W_MPTV^2);
if Vm*L>R*P
    W_MPTV=inf;
    Id_MTPV=-P/L;
end
Iq=0;
Id=-Im;
a=(L^2*(Id^2+Iq^2)+P^2+2*L*Id*P);
b=(2*R*P*Iq);
c=R^2*(Id^2+Iq^2)-Vm^2;
delta=(b^2-4*a*c);
W_FW2=(sqrt(delta)-b)/2/a;
if abs(Id_MTPV)<Im
    W_MAX=W_MPTV;
    if W_MAX==inf
        if Display_Enable
            disp('Maximum MTPV Speed is Infinit! (Vm*L>R*P)')
        end
    end
else
    W_MAX=W_FW2;
end
if W_MAX>2000*2*pi
    if Display_Enable
        disp('Maximum Speed is too high!')
        fprintf('W(max): %f\n',W_MAX)
        fprintf('W(max) limited to: %f\n',2000*2*pi)
    end
    W_MAX=2000*2*pi;
else
    if Display_Enable
        fprintf('W(max): %f\n',W_MAX)
    end
end
end
