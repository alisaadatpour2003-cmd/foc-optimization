#include <iostream>
#include <Eigen/Dense>
#include <stdexcept>
#include <cmath>
#include <cassert>
#include <limits>
#include <unsupported/Eigen/MatrixFunctions> // For matrix exponential
#include <random>
#include <Eigen/Core>
#include "Eigen2Matlab.h"
#include "functionsHandlers.h"
#define pi 3.1415926535897932384626433832795
#define _2pi 6.283185307179586476925286766559

/// <summary>
/// e2m_any( Ad.data(), Ad.rows(), Ad.cols(), "myvvVec" )
/// </summary>
std::mt19937 gen(1404);
inline double randn(std::mt19937& gen) {
    static bool phase = false;
    static std::uniform_real_distribution<> dist(0.0, 1.0);
    static double u1, u2, r;
    phase = !phase;
    if (phase) {
        u1 = dist(gen);
        u2 = dist(gen);
        r = std::sqrt(-2.0 * std::log(u1));
        return  r * std::cos(2.0 * pi * u2);
    }
    else {
        return  r * std::sin(2.0 * pi * u2);
    }
}

// Function to compute discrete-time matrices Ad and Bd (replacing MATLAB's c2d with ZOH method)
void computeDiscreteMatrices(const Eigen::MatrixXd& A, const Eigen::MatrixXd& B, double Ts,
    Eigen::MatrixXd& Ad, Eigen::MatrixXd& Bd) {
    Ad = (A * Ts).exp(); // Matrix exponential for Ad
    Eigen::MatrixXd I = Eigen::MatrixXd::Identity(A.rows(), A.cols());
    Bd = A.inverse() * (Ad - I) * B; // Compute Bd assuming A is invertible
}

using namespace Eigen;
using namespace std;

double PMSM_FOC_FUN_3(const Eigen::VectorXd& Parameter, const Eigen::VectorXd& Variable, bool Display_Enable) {
    // Initialization Stage
    double R = Parameter(0);
    double L = Parameter(1);
    double P = Parameter(2);
    double W = Parameter(3);
    double Vm = Parameter(4);
    double Im = Parameter(5);
    double Ir = Parameter(6);
    double NI = Parameter(7);
    double NV = Parameter(8);
    double Tsim = Parameter(9);
    // Error Checking
    if (Vm < R * Im) {
        if (Display_Enable) {
            cout << "Error: Vm < R * Im" << endl;
        }
        return std::numeric_limits<double>::infinity();
    }

    if (Ir > Im) {
        if (Display_Enable) {
            cout << "Error: Ir > Im" << endl;
        }
        return std::numeric_limits<double>::infinity();
    }

    if (R < 0 || L < 0 || P < 0 || W < 0 || Vm < 0 || Im < 0 || Ir < 0 || NI < 0 || Tsim < 0) {
        if (Display_Enable) {
            std::cout << "Error: Some parameters are negative" << std::endl;
        }
        return std::numeric_limits<double>::infinity();
    }

    // Optimization Variables
    double KP = Variable(0);
    double KI = Variable(1);
    // Fixed parameters
    double Fs = 20e3;
    double Ts = 1 / Fs;
    int Lsim = (int)floor(Tsim / Ts);  // Number of simulation steps
    int Lrnd = 8;
    // Define system matrices (MATLAB: A = [-R/L, W; -W, -R/L];)
    Eigen::MatrixXd A(2, 2);
    A << -R / L, W,
        -W, -R / L;

    // (MATLAB: B = [1/L, 0, 0; 0, 1/L, -P/L];)
    Eigen::MatrixXd B(2, 3);
    B << 1 / L, 0, 0,
        0, 1 / L, -P / L;


    // Discretize the system (MATLAB: [Ad, Bd] = c2d(A, B, Ts);)
    Eigen::MatrixXd Ad(2, 2);
    Eigen::MatrixXd Bd(2, 3);
    computeDiscreteMatrices(A, B, Ts, Ad, Bd);

    // Initialize cost (MATLAB: COST = 0;)
    double COST = 0.0;




    //************************************************************************************************ */
    Eigen::VectorXd t;
    // Plotting loop for visualization (MATLAB: if Display_Enable ... tet=(0:100-1)'/100*2*pi;)
    if (Display_Enable) {
        const int N = 100;
        Eigen::VectorXd tet = Eigen::VectorXd::LinSpaced(N, 0, (N - 1) * 2 * pi / N);
        Eigen::VectorXd Ix1 = Eigen::VectorXd::Zero(N);
        Eigen::VectorXd Ix2 = Eigen::VectorXd::Zero(N);
        Eigen::VectorXd Iy1 = Eigen::VectorXd::Zero(N);
        Eigen::VectorXd Iy2 = Eigen::VectorXd::Zero(N);
        // Time vector (MATLAB: t = (0:Lsim-1)'*Ts;)
        t = Eigen::VectorXd::LinSpaced(Lsim, 0, (Lsim - 1) * Ts);
        for (int n = 0; n < N; ++n) {
            double co = std::cos(tet(n));
            double so = std::sin(tet(n));

            // I1 = [co; so] * Im (MATLAB)
            Eigen::Vector2d I1 = Im * Eigen::Vector2d(co, so);

            // V = [co; so] * Vm (MATLAB)
            Eigen::Vector2d V = Vm * Eigen::Vector2d(co, so);

            // E = [0; P*W] (MATLAB)
            Eigen::Vector2d E(0, P * W);

            // Z = [R -L*W; L*W R] (MATLAB)
            Eigen::Matrix2d Z;
            Z << R, -L * W,
                L* W, R;

            // Y = inv(Z) (MATLAB)
            Eigen::Matrix2d Y = Z.inverse();

            // I2 = Y*V - Y*E (MATLAB)
            Eigen::Vector2d I2 = Y * V - Y * E;

            // Store results (MATLAB: Ix1(n)=I1(1); etc.)
            Ix1[n] = I1(0);
            Iy1[n] = I1(1);
            Ix2[n] = I2(0);
            Iy2[n] = I2(1);
        }
    }

    // MATLAB: plot(Ix1, Iy1, Ix2, Iy2); grid on
    // Note: Plotting not implemented here; use a library like Matplotlib via Python interop if needed
    //std::cout << "Plotting Ix1, Iy1, Ix2, Iy2 (visualization skipped in console)" << std::endl;
    // MATLAB: Vm = Vm*1; (no-op, skipped)
    double Iq = Ir; // MATLAB: Iq = Ir;
    Vm = Vm * 1.0;

    // Quadratic equation coefficients (MATLAB: a = (L^2*W^2 + R^2); etc.)
    double a = L * L * W * W + R * R;
    double b = 2 * L * P * W * W;
    double c = (R * R + L * L * W * W) * Iq * Iq + 2 * Iq * P * R * W + P * P * W * W - Vm * Vm;
    double delta = b * b - 4 * a * c;
    double Id = (std::sqrt(delta) - b) / (2 * a);

    if (delta > 0) {
        if (Id > 0) {
            Id = 0;
            if (Display_Enable) {
                std::cout << "Speed Range: MTPA (nominal)" << std::endl;
            }
        }
        else {
            Eigen::Vector2d IdIq(Id, Iq);
            if (IdIq.norm() < Im) {
                if (Display_Enable) {
                    std::cout << "Speed Range: FW-1" << std::endl;
                }
            }
            else {
                double k = (R * R + L * L * W * W) * Im * Im + P * P * W * W - Vm * Vm;
                a = 4 * L * L * P * P * W * W * W * W + 4 * R * R * P * P * W * W;
                b = 4 * R * P * W * k;
                c = k * k - 4 * L * L * Im * Im * P * P * W * W * W * W;
                delta = b * b - 4 * a * c;
                Iq = (std::sqrt(delta) - b) / (2 * a);
                Id = -std::sqrt(Im * Im - Iq * Iq);
                if (delta > 0) {
                    if (Display_Enable) {
                        std::cout << "Speed Range: FW-2" << std::endl;
                    }
                }
                else {
                    if (Display_Enable) {
                        std::cout << "Speed Range: Over-Speed" << std::endl;
                    }
                }
            }
        }
    }
    else {
        Id = -(W * W * L * P) / (R * R + L * L * W * W);
        Iq = (Vm * std::sqrt(R * R + L * L * W * W) - (R * P * W)) / (R * R + L * L * W * W);
        Eigen::Vector2d IdIq(Id, Iq);
        if (IdIq.norm() < Im) {
            if (Display_Enable) {
                std::cout << "Speed Range: MTPV" << std::endl;
            }
        }
        else {
            double k = (R * R + L * L * W * W) * Im * Im + P * P * W * W - Vm * Vm;
            a = 4 * L * L * P * P * W * W * W * W + 4 * R * R * P * P * W * W;
            b = 4 * R * P * W * k;
            c = k * k - 4 * L * L * Im * Im * P * P * W * W * W * W;
            delta = b * b - 4 * a * c;
            Iq = (std::sqrt(delta) - b) / (2 * a);
            Id = -std::sqrt(Im * Im - Iq * Iq);
            if (delta > 0) {
                if (Display_Enable) {
                    std::cout << "Speed Range: FW-2" << std::endl;
                }
            }
            else {
                if (Display_Enable) {
                    std::cout << "Speed Range: Over-Speed" << std::endl;
                }
            }
        }
    }

    Eigen::Vector2d I(Id, Iq);  // Create vector [Id, Iq]
    if (I.norm() > Im * 1.01) {
        if (Display_Enable) {
            std::cout << "Error: |I|>Im" << std::endl;  // Equivalent to disp('Error: |I|>Im')
        }
        return std::numeric_limits<double>::infinity();  // Equivalent to COST = inf
    }

    // MATLAB: Vd = R * Id - L * W * Iq;
    // Vq = R * Iq + L * W * Id + P * W;
    double Vd = R * Id - L * W * Iq;
    double Vq = R * Iq + L * W * Id + P * W;

    // MATLAB: if norm([Vd Vq]) > Vm * 1.01
    Eigen::Vector2d V(Vd, Vq);  // Create vector [Vd, Vq]
    if (V.norm() > Vm * 1.01) {  // Using param.Vm directly
        if (Display_Enable) {
            std::cout << "Error: |V|>Vm" << std::endl;  // Equivalent to disp('Error: |V|>Vm')
        }
        return std::numeric_limits<double>::infinity();  // Equivalent to COST = inf
    }
    // Code line 149-153
    // Matlab code: Idq_ref = [Id; Iq];
    // Here we create a column vector equivalent using std::vector.
    Eigen::Vector2d Idq_ref(Id, Iq);

    //************************************************************************************************************************* */
// Initialize logs if display is enabled (MATLAB: Id_log=zeros(size(t));)
    Eigen::VectorXd Id_log, Iq_log, Vd_log, Vq_log, ITRd_LOG, ITRq_LOG, Ed_log, Eq_log;
    if (Display_Enable) {
        Id_log.setZero(Lsim);
        Iq_log.setZero(Lsim);
        Vd_log.setZero(Lsim);
        Vq_log.setZero(Lsim);
        ITRd_LOG.setZero(Lsim);
        ITRq_LOG.setZero(Lsim);
        Ed_log.setZero(Lsim);
        Eq_log.setZero(Lsim);
    }

    // Initial condition computation (MATLAB: if P*W>Vm ...)
    if (P * W > Vm) {
        Iq = 0.0;
        double a = L * L * W * W + R * R;
        double b = 2 * L * P * W * W;
        double c = P * P * W * W - Vm * Vm;
        double delta = b * b - 4 * a * c;
        if (delta < 0) {
            throw std::runtime_error("Negative delta in quadratic equation");
        }
        Id = (std::sqrt(delta) - b) / (2 * a);
    }
    else {
        Iq = 0.0;
        Id = 0.0;
    }
    Vd = R * Id - L * W * Iq;  // (MATLAB: Vd=R*Id-L*W*Iq;)
    Vq = R * Iq + L * W * Id + P * W;  // (MATLAB: Vq=R*Iq+L*W*Id+P*W;)


    // Outer simulation loop (MATLAB: for m = 1:Lrnd)
    for (int m = 0; m < Lrnd; ++m) {
        // Initialize state vectors (MATLAB: Idq = [Id;Iq];)
        Eigen::Vector2d Idq(Id, Iq);
        Eigen::Vector2d Idq_z = Idq;
        Eigen::Vector2d Udq_z(Vd, Vq);
        Eigen::Vector2d ITRdq = Udq_z;

        // Initial conditions (MATLAB: Vdq=[Vd;Vq]; VdqN=Vdq/norm(Vdq)*NV;)
        Eigen::Vector2d Vdq(Vd, Vq);
        double Vdq_norm = Vdq.norm();
        Eigen::Vector2d VdqN;
        VdqN = Vdq / Vdq_norm * NV;
        if (Vdq_norm == 0.0) {
            VdqN = Eigen::Vector2d(NV, 0.0);  // (MATLAB: if norm(Vdq)==0)
        }
        ITRdq -= VdqN;  // (MATLAB: ITRdq = ITRdq - VdqN;)

        // Inner simulation loop (MATLAB: for n = 1:Lsim)
        for (int n = 0; n < Lsim; ++n) {
            // Generate noise (MATLAB: Idq_m = Idq_z + randn(2,1) * NI;)
            Eigen::Vector2d noise(randn(gen), randn(gen));
            Eigen::Vector2d Idq_m = Idq_z + noise * NI;
            // Control errors (MATLAB: Edq = Idq_ref - Idq_m;)
            Eigen::Vector2d Edq = Idq_ref - Idq_m;
            Eigen::Vector2d Edq_true = Idq_ref - Idq;

            // Control law (MATLAB: ITRr1 = norm(ITRdq); ...)
            double ITRr1 = ITRdq.norm();
            ITRdq += Edq * KI * Ts;
            double ITRr2 = ITRdq.norm();
            Eigen::Vector2d PTRdq = Edq * KP;
            Eigen::Vector2d Udq = ITRdq + PTRdq;
            double Udqr = Udq.norm();

            // Voltage limiting (MATLAB: if Udqr > Vm ...)
            if (Udqr > Vm) {
                ITRdq = ITRdq / ITRr2 * std::min(ITRr1, Vm * 2);
                if (ITRr1 == 0.0) {
                    ITRdq.setZero();  // (MATLAB: ITRdq=[0;0];)
                }
            }
            else {
                ITRdq = ITRdq / ITRr2 * std::min(ITRr2, Vm * 2);
                if (ITRr2 == 0.0) {
                    ITRdq.setZero();
                }
            }

            Udq = Udq / Udqr * std::min(Udqr, Vm);
            if (Udqr == 0.0) {
                Udq.setZero();  // (MATLAB: Udq=[0;0];)
            }

            // State update (MATLAB: Idq = Ad * Idq + Bd * [Udq_z; W];)
            Idq_z = Idq;
            Eigen::Vector3d input;
            input << Udq_z, W;
            Idq = Ad * Idq + Bd * input;
            Udq_z = Udq;

            // Cost accumulation (MATLAB: COST = COST + norm(Edq_true) * K_cost;)
            double K_cost = 1.0 / (Lrnd * Lsim);
            COST += Edq_true.norm() * K_cost;

            // Log data if enabled (MATLAB: Id_log(n)=Idq(1);)
            if (Display_Enable) {
                Id_log(n) = Idq(0);
                Iq_log(n) = Idq(1);
                Vd_log(n) = Udq(0);
                Vq_log(n) = Udq(1);
                ITRd_LOG(n) = ITRdq(0);
                ITRq_LOG(n) = ITRdq(1);
                Ed_log(n) = Edq_true(0);
                Eq_log(n) = Edq_true(1);

            }
        }
    }
    if (Display_Enable) {
        e2mv(Id_log, "Id_log");
        e2mv(Iq_log, "Iq_log");
        e2mv(Vd_log, "Vd_log");
        e2mv(Vq_log, "Vq_log");
        e2mv(ITRd_LOG, "ITRd_LOG");
        e2mv(ITRq_LOG, "ITRq_LOG");
        e2mv(Ed_log, "Ed_log");
        e2mv(Eq_log, "Eq_log");
        e2mv(t, "t");
        matlab_excute("plot(t,Vd_log,t,Vq_log,t,Id_log,t,Iq_log,t,ITRd_LOG,t,ITRq_LOG,t,Ed_log,t,Eq_log)");
        matlab_excute("legend('Vd', 'Vq', 'Id', 'Iq', 'ITRd', 'ITRq', 'Ed', 'Eq')");
        matlab_excute("drawnow");


    }

    return COST;
}
