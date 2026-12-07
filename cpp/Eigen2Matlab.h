#pragma once
#include <Eigen/Dense>
#include <Eigen/Core>

#include "MatlabDataArray.hpp"
#include <cmath>
#include <omp.h>
#include <memory>
#include <string>
#include "MatlabEngine.hpp"
#include <unsupported/Eigen/MatrixFunctions>


extern matlab::data::ArrayFactory factory;
extern std::unique_ptr<matlab::engine::MATLABEngine> matlab_engine;
void e2m_any(const double* data, size_t rows, size_t cols, const char* matlabVarName);
void Engine_Connect(void);
void e2m(const Eigen::MatrixXd& matrix, const char* matlabVarName);
void e2mv(const Eigen::VectorXd& vector, const char* matlabVarName);
void m2e(Eigen::MatrixXd& matrix, const char* matlabVarName);
void hold_on();
void hold_off();
void e2mplot(const Eigen::VectorXd& vector_x, const Eigen::VectorXd& vector_y);
void matlab_excute(const char* str);
