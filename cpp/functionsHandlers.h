#pragma once
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <vector>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <array>
#include <Eigen/Dense>
#include <algorithm>
//#include <omp.h>
#include <chrono>
#include <cassert>
#include <unsupported/Eigen/MatrixFunctions> // For matrix exponential
#include <random>
#include <Eigen/Core>
#include "Eigen2Matlab.h"
#include <math.h>
#include <vector>

#define pi 3.1415926535897932384626433832795
#define _2pi 6.283185307179586476925286766559


using Eigen::MatrixXd;
using Eigen::VectorXd;

//std::vector<double> PMSM_FOC_OPT_3(const std::vector<double>& Parameter, bool Display_Enable);
double PMSM_FOC_WMAX_3(const Eigen::VectorXd& Parameter, bool Display_Enable);
double PMSM_FOC_FUN_3(const VectorXd& Parameter, const VectorXd& Variable, bool Display_Enable);
std::vector<double> PMSM_FOC_OPT_3(const std::vector<double>& Parameter, bool Display_Enable);

void calc_filter(double kernel[][5]);
void computeDiscreteMatrices(const Eigen::MatrixXd& A, const Eigen::MatrixXd& B, double Ts, Eigen::MatrixXd& Ad, Eigen::MatrixXd& Bd);
inline double randn(std::mt19937& gen);
MatrixXd interp2_grid_bilinear(const VectorXd& X,
    const VectorXd& Y,
    const MatrixXd& V,
    const VectorXd& Xq,
    const VectorXd& Yq);
