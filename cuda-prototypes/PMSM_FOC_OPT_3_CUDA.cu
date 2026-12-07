#include <cuda_runtime.h>
#include <device_launch_parameters.h>
#include <Eigen/Dense>
#include <vector>
#include <cmath>
#include <iostream>
#include <stdexcept>

using Eigen::MatrixXd;
using Eigen::VectorXd;

// -----------------------------------------------------------------------------
// Error‐checking macro
// -----------------------------------------------------------------------------
#define CUDA_CHECK(err) \
    do { \
        cudaError_t __err = (err); \
        if (__err != cudaSuccess) { \
            std::cerr << "CUDA error: " << cudaGetErrorString(__err) \
                      << " at " << __FILE__ << ":" << __LINE__ << std::endl; \
            std::exit(EXIT_FAILURE); \
        } \
    } while(0)

// -----------------------------------------------------------------------------
// Constant memory for 5x5 Gaussian kernel
// -----------------------------------------------------------------------------
__constant__ double d_kernel_const[25];

// -----------------------------------------------------------------------------
// Device prototype of your cost function.
// Must provide a __device__ version of PMSM_FOC_FUN_3.
// -----------------------------------------------------------------------------
__device__
double device_PMSM_FOC_FUN_3(const double* d_Parameter,
                               const double* d_Variable,
                               int flag);

// -----------------------------------------------------------------------------
// Kernel 1: compute COST_linear in parallel
// -----------------------------------------------------------------------------
__global__
void computeCostKernel(const double* d_Parameter,
                       double*       d_COST_linear,
                       int           N_KP,
                       int           N_KI,
                       double        KP_MIN,
                       double        logKPratio,
                       double        KI_MIN,
                       double        logKIratio)
{
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    int Ntotal = N_KP * N_KI;
    if (idx >= Ntotal) return;

    int x = idx / N_KI;
    int y = idx % N_KI;

    double Xnorm = double(x) / N_KP;
    double Ynorm = double(y) / N_KI;

    double KP = KP_MIN * exp(Xnorm * logKPratio);
    double KI = KI_MIN * exp(Ynorm * logKIratio);

    double var[2] = {KP, KI};
    double cost = device_PMSM_FOC_FUN_3(d_Parameter, var, 0);

    d_COST_linear[idx] = cost;
}

// -----------------------------------------------------------------------------
// Kernel 2: 5x5 Gaussian smoothing using shared memory
// -----------------------------------------------------------------------------
#define TILE_SIZE 16
__global__
void smoothKernelShared(const double* d_INPUT,
                        double*       d_OUTPUT,
                        int           N_KP,
                        int           N_KI)
{
    // tile plus halo of 2
    __shared__ double tile[TILE_SIZE + 4][TILE_SIZE + 4];

    int tx = threadIdx.x;
    int ty = threadIdx.y;
    int i  = blockIdx.y * TILE_SIZE + ty;
    int j  = blockIdx.x * TILE_SIZE + tx;

    // global indices for copy
    int start_i = blockIdx.y * TILE_SIZE - 2;
    int start_j = blockIdx.x * TILE_SIZE - 2;

    // load tile with halo
    for(int dy = 0; dy < 5; ++dy) {
        for(int dx = 0; dx < 5; ++dx) {
            int gi = start_i + ty + dy;
            int gj = start_j + tx + dx;
            gi = min(max(gi, 0), N_KP - 1);
            gj = min(max(gj, 0), N_KI - 1);
            tile[ty + dy][tx + dx] = d_INPUT[gi * N_KI + gj];
        }
    }
    __syncthreads();

    if (i < N_KP && j < N_KI) {
        double sum = 0.0;
        for(int m = 0; m < 5; ++m) {
            for(int n = 0; n < 5; ++n) {
                sum += d_kernel_const[m * 5 + n] *
                       tile[ty + m][tx + n];
            }
        }
        d_OUTPUT[i * N_KI + j] = sum;
    }
}

// -----------------------------------------------------------------------------
// Host wrapper
// -----------------------------------------------------------------------------
std::vector<double> PMSM_FOC_OPT_3_CUDA(const std::vector<double>& Parameter,
                                        bool Display_Enable)
{
    if (Parameter.size() != 10)
        throw std::invalid_argument("Parameter must contain exactly 10 elements.");

    // unpack parameters
    double R    = Parameter[0];
    double L    = Parameter[1];
    double P    = Parameter[2];
    double W    = Parameter[3];
    double Vm   = Parameter[4];
    double Im   = Parameter[5];
    double Ir   = Parameter[6];
    double NI   = Parameter[7];
    double NV   = Parameter[8];
    double Tsim = Parameter[9];

    const double KP_MIN   = 1e-2;
    const double KP_MAX   = 1e2;
    const double KI_MIN   = KP_MIN * R / L;
    const double KI_MAX   = KP_MAX * R / L;
    const int    N_KP     = 100;
    const int    N_KI     = 100;
    const int    Ntotal   = N_KP * N_KI;
    const double logKPratio = std::log(KP_MAX / KP_MIN);
    const double logKIratio = std::log(KI_MAX / KI_MIN);

    // 1) Allocate pinned host memory
    double* h_COST_linear = nullptr;
    CUDA_CHECK(cudaMallocHost(&h_COST_linear, Ntotal * sizeof(double)));

    // 2) Copy parameters to device
    double* d_Parameter = nullptr;
    CUDA_CHECK(cudaMalloc(&d_Parameter, 10 * sizeof(double)));
    CUDA_CHECK(cudaMemcpy(d_Parameter, Parameter.data(),
                          10 * sizeof(double), cudaMemcpyHostToDevice));

    // 3) Launch cost kernel
    double* d_COST_linear = nullptr;
    CUDA_CHECK(cudaMalloc(&d_COST_linear, Ntotal * sizeof(double)));
    int threads1 = 256;
    int blocks1  = (Ntotal + threads1 - 1) / threads1;
    computeCostKernel<<<blocks1, threads1>>>(
        d_Parameter, d_COST_linear,
        N_KP, N_KI,
        KP_MIN, logKPratio,
        KI_MIN, logKIratio
    );
    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaDeviceSynchronize());

    // 4) Copy back cost
    CUDA_CHECK(cudaMemcpy(h_COST_linear, d_COST_linear,
                          Ntotal * sizeof(double), cudaMemcpyDeviceToHost));

    // 5) Map to Eigen row-major
    using RowMajorMap = Eigen::Map<
        Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>
    >;
    MatrixXd COST = RowMajorMap(h_COST_linear, N_KP, N_KI);

    // 6) Exponentiate
    MatrixXd COST_FLT = COST.unaryExpr([](double v){ return std::exp(v); });

    // 7) Build and upload Gaussian kernel to constant memory
    double h_kernel[25];
    {
        double sum = 0.0, sigma = 1.0, q = 2.0 * sigma * sigma;
        const double PI = 3.141592653589793;
        for (int x=-2; x<=2; ++x) {
            for (int y=-2; y<=2; ++y) {
                double p = std::sqrt(x*x + y*y);
                double val = std::exp(-(p*p)/q)/(PI*q);
                h_kernel[(x+2)*5 + (y+2)] = val;
                sum += val;
            }
        }
        for (int i=0; i<25; ++i) h_kernel[i] /= sum;
    }
    CUDA_CHECK(cudaMemcpyToSymbol(d_kernel_const,
                                  h_kernel, 25 * sizeof(double)));

    // 8) Copy COST_FLT to device
    double* d_INPUT  = nullptr;
    double* d_OUTPUT = nullptr;
    CUDA_CHECK(cudaMalloc(&d_INPUT,  Ntotal * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_OUTPUT, Ntotal * sizeof(double)));
    CUDA_CHECK(cudaMemcpy(d_INPUT, COST_FLT.data(),
                          Ntotal * sizeof(double), cudaMemcpyHostToDevice));

    // 9) Launch shared-memory smoothing kernel
    dim3 block2d(TILE_SIZE, TILE_SIZE);
    dim3 grid2d((N_KI + TILE_SIZE - 1)/TILE_SIZE,
                 (N_KP + TILE_SIZE - 1)/TILE_SIZE);
    smoothKernelShared<<<grid2d, block2d>>>(
        d_INPUT, d_OUTPUT, N_KP, N_KI
    );
    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaDeviceSynchronize());

    // 10) Copy back smoothed cost
    MatrixXd COST_FLT_SMOOTHED(N_KP, N_KI);
    CUDA_CHECK(cudaMemcpy(COST_FLT_SMOOTHED.data(), d_OUTPUT,
                          Ntotal * sizeof(double), cudaMemcpyDeviceToHost));

    // 11) Interpolation on host (optional GPU)
    const int OSR = 10;
    VectorXd X   = VectorXd::LinSpaced(N_KP, 0, N_KP-1)   / N_KP;
    VectorXd Y   = VectorXd::LinSpaced(N_KI, 0, N_KI-1)   / N_KI;
    VectorXd Xq  = VectorXd::LinSpaced(N_KP*OSR, 0, N_KP*OSR-1)/OSR;
    VectorXd Yq  = VectorXd::LinSpaced(N_KI*OSR, 0, N_KI*OSR-1)/OSR;
    MatrixXd COST_FLT_INTERP(N_KP*OSR, N_KI*OSR);
    for (int ix=0; ix<Xq.size(); ++ix)
        for (int iy=0; iy<Yq.size(); ++iy)
            COST_FLT_INTERP(ix,iy)
                = interp2(X, Y, COST_FLT_SMOOTHED, Xq[ix], Yq[iy]);

    if (Display_Enable)
        std::cout << "Surface plot placeholder\n";

    // 12) Find minimum
    Eigen::Index minR, minC;
    COST_FLT_INTERP.minCoeff(&minR, &minC);
    double KP_opt = KP_MIN * std::exp(double(minR)/(N_KP*OSR) * logKPratio);
    double KI_opt = KI_MIN * std::exp(double(minC)/(N_KI*OSR) * logKIratio);

    // 13) Cleanup
    cudaFreeHost(h_COST_linear);
    cudaFree(d_Parameter);
    cudaFree(d_COST_linear);
    cudaFree(d_INPUT);
    cudaFree(d_OUTPUT);

    return {KP_opt, KI_opt};
}

int main() {
    std::vector<double> P(10, 0.0); // example parameters
    auto opt = PMSM_FOC_OPT_3_CUDA(P, true);
    std::cout << "KP*: " << opt[0] << ", KI*: " << opt[1] << std::endl;
    return 0;
}
