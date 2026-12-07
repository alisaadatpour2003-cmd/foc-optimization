
//#include "mex.h"
#include "functionsHandlers.h"
using Eigen::MatrixXd;
using Eigen::VectorXd;
using namespace std;
// Declaration of external function (assumed to be defined elsewhere)//
// double PMSM_FOC_FUN_3(const std::vector<double>& Parameter, const std::vector<double>& Variable, int arg);

// Gaussian filter function
void calc_filter(double kernel[][5]) {
    double sigma = 1.0;
    double p, q = 2.0 * sigma * sigma;
    double sum = 0.0;
    const double PI = 3.141592653589793; // More precise PI value
    for (int x = -2; x <= 2; x++) {
        for (int y = -2; y <= 2; y++) {
            p = sqrt(x * x + y * y);
            kernel[x + 2][y + 2] = (exp(-(p * p) / q)) / (PI * q);
            sum += kernel[x + 2][y + 2];
        }
    }

    for (int i = 0; i < 5; i++)
        for (int j = 0; j < 5; j++)
            kernel[i][j] /= sum;
}


// Renamed bilinear interpolation to avoid overload clash
// Performs bilinear interpolation at a single query point (xq, yq)
double interp2_bilinear(const VectorXd& X,
    const VectorXd& Y,
    const MatrixXd& V,
    double xq,
    double yq)
{
    // Clamp query to grid bounds
    xq = std::min(std::max(xq, X[0]), X[X.size() - 1]);
    yq = std::min(std::max(yq, Y[0]), Y[Y.size() - 1]);

    // Find i such that X[i] <= xq <= X[i+1]
    auto itx = std::upper_bound(X.data(), X.data() + X.size(), xq);
    int i = std::max(int(itx - X.data()) - 1, 0);
    i = std::min(i, int(X.size()) - 2);

    // Find j such that Y[j] <= yq <= Y[j+1]
    auto ity = std::upper_bound(Y.data(), Y.data() + Y.size(), yq);
    int j = std::max(int(ity - Y.data()) - 1, 0);
    j = std::min(j, int(Y.size()) - 2);

    // Corner grid values
    double x1 = X[i], x2 = X[i + 1];
    double y1 = Y[j], y2 = Y[j + 1];
    double v11 = V(j, i);
    double v12 = V(j, i + 1);
    double v21 = V(j + 1, i);
    double v22 = V(j + 1, i + 1);

    // Compute fractions
    double fx = (xq - x1) / (x2 - x1);
    double fy = (yq - y1) / (y2 - y1);

    // Bilinear interpolation formula
    return (1 - fx) * (1 - fy) * v11 +
        fx * (1 - fy) * v12 +
        (1 - fx) * fy * v21 +
        fx * fy * v22;
}

// Grid interpolation using the renamed bilinear function
MatrixXd interp2_grid_bilinear(const VectorXd& X,
    const VectorXd& Y,
    const MatrixXd& V,
    const VectorXd& Xq,
    const VectorXd& Yq)
{
    int rows = Yq.size();
    int cols = Xq.size();
    MatrixXd Vq(rows, cols);

    for (int r = 0; r < rows; ++r) {
        for (int c = 0; c < cols; ++c) {
            Vq(r, c) = interp2_bilinear(X, Y, V, Xq[c], Yq[r]);
        }
    }
    return Vq;
}


// Main function equivalent to MATLAB's PMSM_FOC_OPT_3
std::vector<double> PMSM_FOC_OPT_3(const std::vector<double>& Parameter, bool Display_Enable) {
    // Input validation
    if (Parameter.size() != 10) {
        throw std::invalid_argument("Parameter must contain exactly 10 elements.");
    }

    // Extract parameters (MATLAB: R=Parameter(1); etc.)
    double R = Parameter[0];
    double L = Parameter[1];
    double P = Parameter[2];
    double W = Parameter[3];
    double Vm = Parameter[4];
    double Im = Parameter[5];
    double Ir = Parameter[6];
    double NI = Parameter[7];
    double NV = Parameter[8];
    double Tsim = Parameter[9];

    // Define constants (MATLAB: KP_MIN=1e-2; etc.)
    const double KP_MIN = 1e-2;
    const double KP_MAX = 1e2;
    const double KI_MIN = KP_MIN * R / L;
    const double KI_MAX = KP_MAX * R / L;
    const int N_KP = 100;
    const int N_KI = 100;
    const int Ntotal = N_KP * N_KI;

    // Grid indices (MATLAB: X=(0:N_KP-1)'/N_KP;)
    VectorXd X = VectorXd::LinSpaced(N_KP, 0, N_KP - 1) / N_KP;
    VectorXd Y = VectorXd::LinSpaced(N_KI, 0, N_KI - 1) / N_KI;

    // Initialize cost matrices (MATLAB: COST=zeros(N_KP,N_KI);)
    MatrixXd COST(N_KP, N_KI);
    std::vector<double> COST_linear(Ntotal);

    // Parallel loop (MATLAB: parfor n=1:Ntotal)
#pragma omp parallel for
    for (int n = 0; n < Ntotal; ++n) {
        // Convert linear index to 2D (MATLAB: [x,y] = ind2sub(sz,n);)
        int x = n / N_KI; // 0-based indexing
        int y = n % N_KI;
        assert(x < N_KP && y < N_KI);

        // Compute KP and KI (MATLAB: KP=KP_MIN*exp(...);)
        double KP = KP_MIN * std::exp(X(x) * std::log(KP_MAX / KP_MIN));
        double KI = KI_MIN * std::exp(Y(y) * std::log(KI_MAX / KI_MIN));
        std::vector<double> Variable = { KP, KI };

        // Evaluate cost (MATLAB: COST_linear(n)=PMSM_FOC_FUN_3(...);)
     //COST_linear[n] = PMSM_FOC_FUN_3(Parameter, Variable, 0);
    }

    // Reshape (MATLAB: COST=reshape(COST_linear,size(COST));)
    COST = Eigen::Map<MatrixXd>(COST_linear.data(), N_KP, N_KI);

    // Gaussian filter on log(COST) (MATLAB: COST_FLT=imgaussfilt(log(COST),2);)
    // Apply Gaussian filter to COST (logarithmic scale)
    Eigen::MatrixXd COST_FLT = COST.unaryExpr([](double v) { return exp(v); });

    // Create and compute the 5x5 Gaussian kernel
    double kernel[5][5];
    calc_filter(kernel);

    // Apply Gaussian filter with replicate padding
    Eigen::MatrixXd COST_FLT_SMOOTHED(N_KP, N_KI);
    for (int i = 0; i < N_KP; ++i) {
        for (int j = 0; j < N_KI; ++j) {
            double sum = 0.0;
            for (int m = 0; m < 5; ++m) {
                for (int n = 0; n < 5; ++n) {
                    int ii = i + m - 2;
                    int jj = j + n - 2;
                    ii = std::max(0, std::min(ii, N_KP - 1));
                    jj = std::max(0, std::min(jj, N_KI - 1));
                    sum += kernel[m][n] * COST_FLT(ii, jj);
                }
            }
            COST_FLT_SMOOTHED(i, j) = sum;
        }
    }
    // Interpolation grid (MATLAB: [X,Y] = meshgrid(...);)
    const int OSR = 10;

    // Interpolate (MATLAB: COST_FLT_INTERP = interp2(...);)

    VectorXd Xq_base = VectorXd::LinSpaced(N_KP * OSR, 0, N_KP * OSR - 1) / OSR;
    VectorXd Yq_base = VectorXd::LinSpaced(N_KI * OSR, 0, N_KI * OSR - 1) / OSR;

    // Interpolate (MATLAB: COST_FLT_INTERP = interp2(...);)

    MatrixXd COST_FLT_INTERP = interp2_grid_bilinear(X, Y, COST_FLT_SMOOTHED, Xq_base, Yq_base);

    // Display (MATLAB: if Display_Enable, surf(...); end)
    if (Display_Enable) {
        std::cout << "Surface plot display requested (placeholder).\n";
        // TODO: Implement surface plot with a library like Matplotlib-cpp
        // e.g., surf(Xq_base, Yq_base, COST_FLT_INTERP);
    }

    // Find minimum (MATLAB: [M,I]=min(COST_FLT_INTERP,[],'all');)
    MatrixXd::Index minRow, minCol;
    double M = COST_FLT_INTERP.minCoeff(&minRow, &minCol);
    int X_opt = static_cast<int>(minRow);
    int Y_opt = static_cast<int>(minCol);

    // Compute optimal values (MATLAB: KP_opt=KP_MIN*exp(...);)
    double KP_opt = KP_MIN * std::exp(static_cast<double>(X_opt) / (N_KP * OSR) * std::log(KP_MAX / KP_MIN));
    double KI_opt = KI_MIN * std::exp(static_cast<double>(Y_opt) / (N_KI * OSR) * std::log(KI_MAX / KI_MIN));

    // Return result (MATLAB: Variable(1)=KP_opt; Variable(2)=KI_opt;)
    return { KP_opt, KI_opt };
}
