// CUDA program to compute maximum speed W_MAX for multiple PMSM parameter sets in parallel

#include <iostream>
#include <cmath>
#include <limits>
#include <stdexcept>

// CUDA kernel to compute W_MAX for each parameter set
__global__ void compute_W_MAX(const double* parameters, double* W_MAX, int N) {
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx < N) {
        // Extract parameters for this thread (assuming each set has 10 doubles)
        double R = parameters[idx * 10 + 0];  // Resistance
        double L = parameters[idx * 10 + 1];  // Inductance
        double P = parameters[idx * 10 + 2];  // Pole pairs or flux linkage
        double Vm = parameters[idx * 10 + 4]; // Voltage magnitude
        double Im = parameters[idx * 10 + 5]; // Current magnitude

        // Calculate W_MPTV
        double denom = R * R * P * P - L * L * Vm * Vm;
        double W_MPTV = (Vm * R) / sqrt(denom); // May be NaN if denom <= 0

        // Calculate Id_MTPV
        double Id_MTPV = -(W_MPTV * W_MPTV * L * P) / (R * R + L * L * W_MPTV * W_MPTV);

        // Override if Vm * L > R * P
        if (Vm * L > R * P) {
            W_MPTV = INFINITY;
            Id_MTPV = -P / L;
        }

        // Set current components
        double Iq = 0.0;
        double Id = -Im;

        // Calculate W_FW2 coefficients
        double a = L * L * (Id * Id + Iq * Iq) + P * P + 2.0 * L * Id * P;
        double b = 2.0 * R * P * Iq;
        double c = R * R * (Id * Id + Iq * Iq) - Vm * Vm;

        // Calculate discriminant and W_FW2
        double delta = b * b - 4.0 * a * c;
        double W_FW2 = (delta >= 0) ? (sqrt(delta) - b) / (2.0 * a) : 0.0;

        // Determine W_MAX
        if (fabs(Id_MTPV) < Im) {
            W_MAX[idx] = W_MPTV; // May be infinite
        } else {
            W_MAX[idx] = W_FW2;
        }
    }
}

// Host function to compute W_MAX for multiple parameter sets
void PMSM_FOC_WMAX_3_CUDA(const double* h_parameters, double* h_W_MAX, int N, bool Display_Enable) {
    // Validate input
    if (N <= 0) {
        throw std::invalid_argument("Number of parameter sets must be positive.");
    }

    // CUDA device pointers
    double *d_parameters, *d_W_MAX;

    // Allocate GPU memory
    cudaError_t err = cudaMalloc(&d_parameters, N * 10 * sizeof(double));
    if (err != cudaSuccess) {
        throw std::runtime_error("Failed to allocate device memory for parameters: " + std::string(cudaGetErrorString(err)));
    }
    err = cudaMalloc(&d_W_MAX, N * sizeof(double));
    if (err != cudaSuccess) {
        cudaFree(d_parameters);
        throw std::runtime_error("Failed to allocate device memory for W_MAX: " + std::string(cudaGetErrorString(err)));
    }

    // Copy parameters from host to device
    err = cudaMemcpy(d_parameters, h_parameters, N * 10 * sizeof(double), cudaMemcpyHostToDevice);
    if (err != cudaSuccess) {
        cudaFree(d_parameters);
        cudaFree(d_W_MAX);
        throw std::runtime_error("Failed to copy parameters to device: " + std::string(cudaGetErrorString(err)));
    }

    // Configure kernel launch: 256 threads per block
    int threads_per_block = 256;
    int num_blocks = (N + threads_per_block - 1) / threads_per_block;

    // Launch kernel
    compute_W_MAX<<<num_blocks, threads_per_block>>>(d_parameters, d_W_MAX, N);

    // Check for kernel launch errors
    err = cudaGetLastError();
    if (err != cudaSuccess) {
        cudaFree(d_parameters);
        cudaFree(d_W_MAX);
        throw std::runtime_error("Kernel launch failed: " + std::string(cudaGetErrorString(err)));
    }

    // Synchronize to ensure kernel completion
    err = cudaDeviceSynchronize();
    if (err != cudaSuccess) {
        cudaFree(d_parameters);
        cudaFree(d_W_MAX);
        throw std::runtime_error("Device synchronization failed: " + std::string(cudaGetErrorString(err)));
    }

    // Copy results back to host
    err = cudaMemcpy(h_W_MAX, d_W_MAX, N * sizeof(double), cudaMemcpyDeviceToHost);
    if (err != cudaSuccess) {
        cudaFree(d_parameters);
        cudaFree(d_W_MAX);
        throw std::runtime_error("Failed to copy results to host: " + std::string(cudaGetErrorString(err)));
    }

    // Free GPU memory
    cudaFree(d_parameters);
    cudaFree(d_W_MAX);

    // Handle display logic on host
    if (Display_Enable) {
        const double pi = 3.141592653589793;
        const double W_LIMIT = 2000.0 * 2.0 * pi;

        for (int i = 0; i < N; ++i) {
            // Extract parameters
            double R = h_parameters[i * 10 + 0];
            double L = h_parameters[i * 10 + 1];
            double P = h_parameters[i * 10 + 2];
            double Vm = h_parameters[i * 10 + 4];
            double Im = h_parameters[i * 10 + 5];
            double W_MAX = h_W_MAX[i];

            // Check voltage condition
            if (Vm < R * Im) {
                std::cout << "Voltage is too low! Vm < R*Im" << std::endl;
            }

            // Check for infinite W_MAX
            if (std::isinf(W_MAX)) {
                std::cout << "Maximum MTPV Speed is Infinit! (Vm*L > R*P)" << std::endl;
            }

            // Limit W_MAX and display messages
            if (W_MAX > W_LIMIT || std::isinf(W_MAX)) {
                std::cout << "Maximum Speed is too high!" << std::endl;
                std::cout << "W(max): " << W_MAX << "\n";
                std::cout << "W(max) limited to: " << W_LIMIT << "\n";
                h_W_MAX[i] = W_LIMIT; // Update output array
            } else {
                std::cout << "W(max): " << W_MAX << "\n";
            }
        }
    }
}

// Example usage
int main() {
    // Example with 2 parameter sets
    double h_parameters[] = {
        0.1, 0.001, 1.0, 0.0, 10.0, 5.0, 0.0, 0.0, 0.0, 0.0, // Set 1
        0.2, 0.002, 2.0, 0.0, 20.0, 10.0, 0.0, 0.0, 0.0, 0.0  // Set 2
    };
    int N = 2;
    double* h_W_MAX = new double[N];
    bool Display_Enable = true;

    try {
        PMSM_FOC_WMAX_3_CUDA(h_parameters, h_W_MAX, N, Display_Enable);
        std::cout << "\nComputed W_MAX values:\n";
        for (int i = 0; i < N; ++i) {
            std::cout << "Set " << i << ": " << h_W_MAX[i] << "\n";
        }
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        delete[] h_W_MAX;
        return 1;
    }

    delete[] h_W_MAX;
    return 0;
}
