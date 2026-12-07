#include <iostream>
#include <vector>
#include <cmath>
#include <stdexcept>

// CUDA-specific includes
#include <cuda_runtime.h>

// Host function declarations (assumed implemented elsewhere)
double PMSM_FOC_WMAX_3(const std::vector<double>& Parameter, int flag);
double PMSM_FOC_FUN_3(const std::vector<double>& Parameter, const std::vector<double>& Variable, int flag);
std::vector<double> PMSM_FOC_OPT_3(const std::vector<double>& Parameter, int flag);

// Device function declarations (assumed implemented elsewhere for GPU execution)
__device__ void device_PMSM_FOC_OPT_3(const double Parameter[10], int flag, double result[2]);
__device__ double device_PMSM_FOC_FUN_3(const double Parameter[10], const double Variable[2], int flag);

// CUDA kernel for parallel optimization
__global__ void optimization_kernel(
    const double* W_List,         // Input: Array of W values
    double* Optimum_Variable,     // Output: Optimal variables (KP, KI) flattened as [KP0, KI0, KP1, KI1, ...]
    double* COST,                 // Output: Cost values
    double R, double L, double P, double Vm, double Im, double Ir, double NI, double NV, double Tsim, // Constant parameters
    int NW                        // Number of W values
) {
    int n = blockIdx.x * blockDim.x + threadIdx.x;
    if (n < NW) {
        // Each thread constructs its Parameter array with its specific W
        double W = W_List[n];
        double Parameter[10] = {R, L, P, W, Vm, Im, Ir, NI, NV, Tsim};
        double result[2]; // To store KP and KI

        // Perform optimization
        device_PMSM_FOC_OPT_3(Parameter, 0, result);

        // Store results in global memory (flattened array)
        Optimum_Variable[2 * n] = result[0];     // KP
        Optimum_Variable[2 * n + 1] = result[1]; // KI

        // Evaluate cost function
        COST[n] = device_PMSM_FOC_FUN_3(Parameter, result, 0);
    }
}

int main() {
    // Define parameters
    double R = 0.1;
    double L = 200e-6;
    double P = 0.0044;
    double W = 3000; // Initial value, updated in loop
    double Vm = 24 / std::sqrt(3);
    double Im = 7;
    double Ir = 5;
    double NI = 0.02;
    double NV = 0;
    double Tsim = 20e-3;

    // Initial Parameter vector for host-side computations
    std::vector<double> Parameter = {R, L, P, W, Vm, Im, Ir, NI, NV, Tsim};

    // Initial Variable vector
    std::vector<double> Variable = {1.2, 5000}; // KP, KI

    // Compute maximum W (host-side)
    double Wm = PMSM_FOC_WMAX_3(Parameter, 1);

    // Initial function call (host-side)
    PMSM_FOC_FUN_3(Parameter, Variable, 1);

    // Define number of points
    const int NW = 20;

    // Create W_List
    double* W_List = new double[NW];
    for (int i = 0; i < NW; ++i) {
        W_List[i] = static_cast<double>(i) / NW * Wm;
    }

    // Allocate host arrays for results
    double* Optimum_Variable = new double[NW * 2]; // Flattened: [KP0, KI0, KP1, KI1, ...]
    double* COST = new double[NW];

    // Device pointers
    double *d_W_List, *d_Optimum_Variable, *d_COST;

    // Allocate GPU memory
    cudaError_t err;
    err = cudaMalloc(&d_W_List, NW * sizeof(double));
    if (err != cudaSuccess) {
        std::cerr << "cudaMalloc d_W_List failed: " << cudaGetErrorString(err) << std::endl;
        exit(EXIT_FAILURE);
    }
    err = cudaMalloc(&d_Optimum_Variable, NW * 2 * sizeof(double));
    if (err != cudaSuccess) {
        std::cerr << "cudaMalloc d_Optimum_Variable failed: " << cudaGetErrorString(err) << std::endl;
        cudaFree(d_W_List);
        exit(EXIT_FAILURE);
    }
    err = cudaMalloc(&d_COST, NW * sizeof(double));
    if (err != cudaSuccess) {
        std::cerr << "cudaMalloc d_COST failed: " << cudaGetErrorString(err) << std::endl;
        cudaFree(d_W_List);
        cudaFree(d_Optimum_Variable);
        exit(EXIT_FAILURE);
    }

    // Copy input data to GPU
    err = cudaMemcpy(d_W_List, W_List, NW * sizeof(double), cudaMemcpyHostToDevice);
    if (err != cudaSuccess) {
        std::cerr << "cudaMemcpy H2D W_List failed: " << cudaGetErrorString(err) << std::endl;
        cudaFree(d_W_List);
        cudaFree(d_Optimum_Variable);
        cudaFree(d_COST);
        exit(EXIT_FAILURE);
    }

    // Configure kernel launch: 256 threads per block, enough blocks to cover NW
    const int threadsPerBlock = 256;
    const int numBlocks = (NW + threadsPerBlock - 1) / threadsPerBlock;

    // Launch kernel
    optimization_kernel<<<numBlocks, threadsPerBlock>>>(
        d_W_List, d_Optimum_Variable, d_COST,
        R, L, P, Vm, Im, Ir, NI, NV, Tsim, NW
    );

    // Synchronize to ensure kernel completion
    err = cudaDeviceSynchronize();
    if (err != cudaSuccess) {
        std::cerr << "Kernel launch or synchronization failed: " << cudaGetErrorString(err) << std::endl;
        cudaFree(d_W_List);
        cudaFree(d_Optimum_Variable);
        cudaFree(d_COST);
        exit(EXIT_FAILURE);
    }

    // Check for kernel execution errors
    err = cudaGetLastError();
    if (err != cudaSuccess) {
        std::cerr << "Kernel execution error: " << cudaGetErrorString(err) << std::endl;
        cudaFree(d_W_List);
        cudaFree(d_Optimum_Variable);
        cudaFree(d_COST);
        exit(EXIT_FAILURE);
    }

    // Copy results back to host
    err = cudaMemcpy(Optimum_Variable, d_Optimum_Variable, NW * 2 * sizeof(double), cudaMemcpyDeviceToHost);
    if (err != cudaSuccess) {
        std::cerr << "cudaMemcpy D2H Optimum_Variable failed: " << cudaGetErrorString(err) << std::endl;
        cudaFree(d_W_List);
        cudaFree(d_Optimum_Variable);
        cudaFree(d_COST);
        exit(EXIT_FAILURE);
    }
    err = cudaMemcpy(COST, d_COST, NW * sizeof(double), cudaMemcpyDeviceToHost);
    if (err != cudaSuccess) {
        std::cerr << "cudaMemcpy D2H COST failed: " << cudaGetErrorString(err) << std::endl;
        cudaFree(d_W_List);
        cudaFree(d_Optimum_Variable);
        cudaFree(d_COST);
        exit(EXIT_FAILURE);
    }

    // Free GPU memory
    cudaFree(d_W_List);
    cudaFree(d_Optimum_Variable);
    cudaFree(d_COST);

    // Display progress and store results as in original code
    Eigen::MatrixXd Optimum_Variable_Matrix(NW, 2);
    Eigen::VectorXd KP_OPT(NW);
    Eigen::VectorXd KI_OPT(NW);
    Eigen::VectorXd COST_Vector(NW);

    for (int n = 0; n < NW; ++n) {
        // Map flattened array to matrix and vectors
        Optimum_Variable_Matrix(n, 0) = Optimum_Variable[2 * n];
        Optimum_Variable_Matrix(n, 1) = Optimum_Variable[2 * n + 1];
        KP_OPT[n] = Optimum_Variable[2 * n];
        KI_OPT[n] = Optimum_Variable[2 * n + 1];
        COST_Vector[n] = COST[n];

        // Display progress
        double progress = static_cast<double>(n + 1) / NW * 100.0;
        std::cout << "Progress: " << static_cast<int>(progress) << "%" << std::endl;
    }

    // Clean up host memory
    delete[] W_List;
    delete[] Optimum_Variable;
    delete[] COST;

    return 0;
}
