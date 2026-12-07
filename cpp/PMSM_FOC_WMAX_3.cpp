#include "functionsHandlers.h"



// Function to calculate maximum speed W_MAX for PMSM Field-Oriented Control
double PMSM_FOC_WMAX_3(const Eigen::VectorXd& Parameter, bool Display_Enable) {
    // Input validation: Check if Parameter has at least 10 elements
    if (Parameter.size() < 10) {
        throw std::invalid_argument("Parameter vector must contain at least 10 elements.");
    }

    // Extract parameters (MATLAB: R=Parameter(1); L=Parameter(2); etc.)
    double R = Parameter[0];    // Resistance
    double L = Parameter[1];    // Inductance
    double P = Parameter[2];    // Pole pairs or flux linkage
    double W = Parameter[3]; // Not used in calculations
    double Vm = Parameter[4];   // Voltage magnitude
    double Im = Parameter[5];   // Current magnitude
    double Ir = Parameter[6]; // Not used
    double NI = Parameter[7]; // Not used
    double NV = Parameter[8]; // Not used
    double Tsim = Parameter[9]; // Not used

    // Define constant pi


    // Check voltage condition (MATLAB: if Vm<R*Im)
    if (Vm < R * Im) {
        if (Display_Enable) {
            std::cout << "Voltage is too low! Vm < R*Im" << std::endl; // MATLAB: disp('Voltage is too low! Vm<R*Im')
        }
    }

    // Initialize W_MAX (MATLAB: W_MAX=2000*2*pi;)
    double W_MAX = 2000.0 * 2.0 * pi;

    // Calculate W_MPTV (MATLAB: W_MPTV=(Vm*R)/(sqrt(R^2*P^2-L^2*Vm^2));)
    double denom = R * R * P * P - L * L * Vm * Vm;
    double W_MPTV =(Vm * R) / std::sqrt(denom);

    // Calculate Id_MTPV (MATLAB: Id_MTPV=-(W_MPTV^2*L*P)/(R^2+L^2*W_MPTV^2);)
    double Id_MTPV = -(W_MPTV * W_MPTV * L * P) / (R * R + L * L * W_MPTV * W_MPTV);

    // Check condition to override W_MPTV and Id_MTPV (MATLAB: if Vm*L>R*P)
    if (Vm * L > R * P) {
        W_MPTV = std::numeric_limits<double>::infinity(); // MATLAB: W_MPTV=inf;
        Id_MTPV = -P / L;                                 // MATLAB: Id_MTPV=-P/L;
    }

    // Set current components (MATLAB: Iq=0; Id=-Im;)
    double Iq = 0.0;
    double Id = -Im;

    // Calculate quadratic coefficients (MATLAB: a=(L^2*(Id^2+Iq^2)+P^2+2*L*Id*P); etc.)
    double a = L * L * (Id * Id + Iq * Iq) + P * P + 2.0 * L * Id * P;
    double b = 2.0 * R * P * Iq;
    double c = R * R * (Id * Id + Iq * Iq) - Vm * Vm;

    // Calculate discriminant and W_FW2 (MATLAB: delta=(b^2-4*a*c); W_FW2=(sqrt(delta)-b)/2/a;)
    double delta = b * b - 4.0 * a * c;
    double W_FW2 =(std::sqrt(delta) - b) / (2.0 * a);


    // Determine W_MAX based on Id_MTPV (MATLAB: if abs(Id_MTPV)<Im)
    if (std::abs(Id_MTPV) < Im) {
        W_MAX = W_MPTV;
        if (!std::isfinite(W_MAX) && Display_Enable) {
            std::cout << "Maximum MTPV Speed is Infinit! (Vm*L > R*P)" << std::endl; // MATLAB: disp('Maximum MTPV Speed is Infinit! (Vm*L>R*P)')
        }
    } else {
        W_MAX = W_FW2;
    }

    // Limit W_MAX and display messages (MATLAB: if W_MAX>2000*2*pi)
    if (W_MAX > 2000.0 * 2.0 * pi) {
        if (Display_Enable) {
            std::cout << "Maximum Speed is too high!" << std::endl;           // MATLAB: disp('Maximum Speed is too high!')
            std::cout << "W(max): " << W_MAX << "\n";                         // MATLAB: fprintf('W(max): %f\n',W_MAX)
            std::cout << "W(max) limited to: " << 2000.0 * 2.0 * pi << "\n";  // MATLAB: fprintf('W(max) limited to: %f\n',2000*2*pi)
        }
        W_MAX = 2000.0 * 2.0 * pi;
    } else {
        if (Display_Enable) {
            std::cout << "W(max): " << W_MAX << "\n"; // MATLAB: fprintf('W(max): %f\n',W_MAX)
        }
    }

    return W_MAX;
}
