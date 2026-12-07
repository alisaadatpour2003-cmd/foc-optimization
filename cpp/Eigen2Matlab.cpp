#include "Eigen2Matlab.h"

matlab::data::ArrayFactory factory;
std::unique_ptr<matlab::engine::MATLABEngine> matlab_engine;
void Engine_Connect(void) { matlab_engine = matlab::engine::connectMATLAB(); }
void e2m(const Eigen::MatrixXd& matrix, const char* matlabVarName) {
    size_t rows = matrix.rows();
    size_t cols = matrix.cols();
    matlab::data::TypedArray<double> matlabArray = factory.createArray<double>({ rows, cols });
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
            matlabArray[i][j] = matrix(i, j);
        }
    }
    matlab_engine->setVariable(matlabVarName, std::move(matlabArray));
}
void matlab_excute(const char* str) {
    std::u16string utf16str = std::wstring_convert<std::codecvt_utf8_utf16<char16_t>, char16_t>{}.from_bytes(str);
    matlab_engine->eval(utf16str);
}
void e2mv(const Eigen::VectorXd& vector, const char* matlabVarName) {
    size_t rows = vector.rows();
    size_t cols = vector.cols();
    matlab::data::TypedArray<double> matlabArray = factory.createArray<double>({ rows, cols });
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
            matlabArray[i][j] = vector(i, j);
        }
    }
    matlab_engine->setVariable(matlabVarName, std::move(matlabArray));
}
void m2e(Eigen::MatrixXd& matrix, const char* matlabVarName) {
    matlab::data::TypedArray<double> matlabMatrix = matlab_engine->getVariable(matlabVarName);
    size_t rows = matlabMatrix.getDimensions()[0];
    size_t cols = matlabMatrix.getDimensions()[1];
    matrix.resize(rows, cols);
    for (size_t i = 0; i < rows; ++i) {
        for (size_t j = 0; j < cols; ++j) {
            matrix(i, j) = matlabMatrix[i][j];
        }
    }
}
void hold_on() { matlab_engine->eval(u"hold on"); }
void hold_off() { matlab_engine->eval(u"hold off"); }
void e2mplot(const Eigen::VectorXd& vector_x, const Eigen::VectorXd& vector_y) {
    size_t size_x = vector_x.size();
    size_t size_y = vector_y.size();
    matlab::data::TypedArray<double> matlabArray_x = factory.createArray<double>({ size_x, 1 });
    matlab::data::TypedArray<double> matlabArray_y = factory.createArray<double>({ size_y, 1 });
    for (int i = 0; i < size_x; ++i) {
        matlabArray_x[i][0] = vector_x(i);
    }
    for (int i = 0; i < size_x; ++i) {
        matlabArray_y[i][0] = vector_y(i);
    }
    matlab_engine->setVariable(u"vector_x_fromcpp", std::move(matlabArray_x));
    matlab_engine->setVariable(u"vector_y_fromcpp", std::move(matlabArray_y));
    matlab_engine->eval(u"plot(vector_x_fromcpp,vector_y_fromcpp)");
}

void e2m_any(const double* data,size_t rows,size_t cols,const char* matlabVarName){
auto A = factory.createArray<double>({ rows, cols });
for (size_t i = 0; i < rows; ++i)
for (size_t j = 0; j < cols; ++j)
   A[i][j] = data[i*cols + j];
// convert to std::string just once
matlab_engine->setVariable(matlabVarName, std::move(A));
}
