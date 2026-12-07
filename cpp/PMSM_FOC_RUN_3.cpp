#include "functionsHandlers.h"



int main() {
    using namespace std::chrono;

    //Engine_Connect();
    // Define parameters (MATLAB: R=0.1; L=200e-6; etc.)
    double R = 0.1;
    double L = 200e-6;
    double P = 0.0044;
    double W = 3000;  // Initial value, updated in loop
    double Vm = 24 / std::sqrt(3);
    double Im = 7;
    double Ir = 5;
    double NI = 0.02;
    double NV = 0;
    double Tsim = 20e-3;

    // Create Parameter vector (MATLAB: Parameter=[R,L,P,W,Vm,Im,Ir,NI,NV,Tsim])
    Eigen::VectorXd Parameter(10);
    Parameter << R, L, P, W, Vm, Im, Ir, NI, NV, Tsim;

    // Define initial variables (MATLAB: Variable=[KP,KI])
    double KP = 1.2;
    double KI = 5000;
    Eigen::VectorXd Variable(2);
    Variable << KP, KI;

    // Get maximum W (MATLAB: Wm=PMSM_FOC_WMAX_3(Parameter,1))
    double Wm = PMSM_FOC_WMAX_3(Parameter, 0);

    // Initial function call (MATLAB: PMSM_FOC_FUN_3(Parameter,Variable,1))
    auto start = high_resolution_clock::now();
    //#pragma omp parallel for
    for (int n=0; n < 10000; n++) {
    PMSM_FOC_FUN_3(Parameter, Variable, 0);
    }
    auto end = high_resolution_clock::now();

    duration<double, std::micro> duration_us = end - start;
    std::cout << "Time: " << duration_us.count() << " us\n";
    getchar();
    return 0;


    // Define number of points (MATLAB: NW=20)
    int NW = 20;

    // Create W_List (MATLAB: W_List=(0:NW-1)'/NW*Wm)
    double high = Wm * (NW - 1.0) / NW;  // Last value is Wm*(NW-1)/NW
    Eigen::VectorXd W_List = Eigen::VectorXd::LinSpaced(NW, 0, high);

    // Preallocate result arrays (MATLAB: zeros(NW,2) and zeros(NW,1))
    Eigen::MatrixXd Optimum_Variable(NW, 2);  // NW x 2 matrix
    Eigen::VectorXd KP_OPT(NW , 1);
    Eigen::VectorXd KI_OPT(NW , 1);
    Eigen::VectorXd COST(NW , 1);


    for (int n = 0; n < NW; ++n) {
        double W = W_List[n];
        std::vector<double> Parameter = { R, L, P, W, Vm, Im, Ir, NI, NV, Tsim };

        // Optimization step
        std::vector<double> result = PMSM_FOC_OPT_3(Parameter, 0);
        if (result.size() != 2)
            throw std::runtime_error("Optimization result is invalid.");

        KP_OPT[n] = result[0];
        KI_OPT[n] = result[1];

        // --- Convert Parameter to Eigen::VectorXd ---
        Eigen::VectorXd paramVec =
        Eigen::Map<const Eigen::VectorXd>(Parameter.data(), Parameter.size());
        Eigen::VectorXd Optimum_Variable =
        Eigen::Map<const Eigen::VectorXd>(result.data(), result.size());

        // Cost function evaluation
        COST[n] = PMSM_FOC_FUN_3(paramVec, Optimum_Variable, 0);

        // Display progress
        double progress = static_cast<double>(n + 1) / NW * 100.0;
        std::cout << "Progress: " << static_cast<int>(progress) << "%" << std::endl;
    }


}
