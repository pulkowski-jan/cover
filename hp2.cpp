#include <capd/map/lib.h>
#include <capd/vectalg/lib.h>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include "capd/capdlib.h"
#include "capd/matrixAlgorithms/capd2alglib.h"
#include "capd/matrixAlgorithms/floatMatrixAlgorithms.h"

using namespace capd;

IVector onSection(const IVector& u) {
    IVector x(3);
    x[0] = u[0];
    x[1] = u[1];
    x[2] = interval(9);
    return x;
}

IVector pi_xy(const IVector& x) {
    // Project a 3D return enclosure to the two free coordinates of z=9.
    IVector u(2);
    u[0] = x[0];
    u[1] = x[1];
    return u;
}

DMatrix runNewtonsMethod(DVector& start, DOdeSolver& solver, DCoordinateSection& section, double tolerance);
void realEigensystem(const DMatrix& A, DVector& eigenvalues, DMatrix& eigenvectors);
IMatrix coordinateMatrix(const DVector& eigenvalues, const DMatrix& eigenvectors);

int main() {
  std::cin.tie(0);
  std::cout << std::setprecision(10);
  std::string formula = "var:x,y,z;fun:"
                        "x*(1-x)-5*x*y/(1+3*x),"
                        "5*x*y/(1+3*x)-y*z/(10*(1+2*y))-2*y/5,"
                        "y*z/(10*(1+2*y))-z/100;";
  IMap vf(formula);
  IOdeSolver solver(vf, 30);
  solver.setAbsoluteTolerance(1e-14);
  solver.setRelativeTolerance(1e-14);
  solver.setMaxStep(interval(1) / 4);
  ICoordinateSection section(3, 2, interval(9));
  IPoincareMap pm(solver, section, poincare::PlusMinus);
  DVector dc{0.965, 0.027};
  DMatrix A(2, 2);
  // NEWTON
  {
    DMap dvf(formula);
    DOdeSolver dSolver(dvf, 8);
    dSolver.setAbsoluteTolerance(1e-11);
    dSolver.setRelativeTolerance(1e-11);
    dSolver.setMaxStep(0.25);
    DCoordinateSection dSection(3, 2, 9);
    A = runNewtonsMethod(dc, dSolver, dSection, 1e-10);
  }

  IVector c(dc);

  DVector eigenvalues(2);
  DMatrix eigenvectors(2, 2);
  realEigensystem(A, eigenvalues, eigenvectors);
  IMatrix C = coordinateMatrix(eigenvalues, eigenvectors);
  IMatrix Ci = matrixAlgorithms::gaussInverseMatrix(C);

  std::cout << "c = " << c << std::endl;
  std::cout << "C = " << C << std::endl;

  const auto r = interval(1) / 100000000;

  IVector B {interval(-1, 1), interval(-1, 1)};
  const IVector X = c + C * (r * B);
  C0HOTripletonSet centerSet(onSection(c));
  interval centerTime;
  const IVector Pc = pm(centerSet, centerTime);
  const IVector g0 = (interval(1) / r) * (Ci * (pi_xy(Pc) - c));
  C1HORect2Set set(onSection(X));
  interval returnTime;
  IMatrix flowDerivative(3, 3);
  const IVector PX = pm(set, flowDerivative, returnTime);
  IMatrix fullDP = pm.computeDP(PX, flowDerivative, returnTime);
  IMatrix DP(2, 2);
  for (int i = 0; i < 2; ++i) {
    for (int j = 0; j < 2; ++j) {
      DP[i][j] = fullDP[i][j];
    }
  }
  const IMatrix D = Ci * DP * C;
  IVector left(2), right(2);
  left[0] = interval(-1);
  left[1] = interval(-1, 1);
  right[0] = interval(1);
  right[1] = interval(-1, 1);
  const IVector imageLeft = g0 + D * left;
  const IVector imageRight = g0 + D * right;
  const IVector imageBox = g0 + D * B;

  const bool exit =
      (imageLeft[0].rightBound() < -1. && imageRight[0].leftBound() > 1.) ||
      (imageLeft[0].leftBound() > 1. && imageRight[0].rightBound() < -1.);
  const bool entryAvoided =
      imageBox[1].leftBound() > -1. && imageBox[1].rightBound() < 1.;
  const bool covering = exit && entryAvoided;
  std::cout << "left: " << imageLeft << std::endl;
  std::cout << "right: " << imageRight << std::endl;
  std::cout << "box: " << imageBox << std::endl;
  std::cout << "Self-covering: " << (covering ? "satisfied" : "unsatisfied")
            << std::endl;
  IMatrix M(2, 2);
  M[0][0] = sqr(D[0][0]) - sqr(D[1][0]) - 1;
  M[0][1] = D[0][0] * D[0][1] - D[1][0] * D[1][1];
  M[1][0] = M[0][1];
  M[1][1] = sqr(D[0][1]) - sqr(D[1][1]) + 1;
  const interval epsilon = interval(1) / 2;
  const interval firstMinor = M[0][0] - epsilon;
  const interval secondMinor = firstMinor * (M[1][1] - epsilon) - sqr(M[0][1]);
  const bool cones =
      firstMinor.leftBound() > 0. && secondMinor.leftBound() > 0.;
  std::cout << "Cone condition: " << (cones ? "satisfied" : "unsatisfied")
            << std::endl;
}

DMatrix runNewtonsMethod(DVector& pt, DOdeSolver& solver, DCoordinateSection& section, double tolerance) {
    const int maxIterations = 10;
    DPoincareMap pm(solver, section, poincare::PlusMinus);
    DMatrix DP(3, 3);

    for (int iteration = 0; iteration < maxIterations; ++iteration) {
        DVector onSectionPt(3);
        onSectionPt[0] = pt[0];
        onSectionPt[1] = pt[1];
        onSectionPt[2] = 9;
        double returnTime = 0.0;
        DMatrix flowDerivative(3, 3);
        const DVector Pc = pm(onSectionPt, flowDerivative, returnTime);
        DP = pm.computeDP(Pc, flowDerivative, returnTime);


        DVector f {Pc[0] - pt[0], Pc[1] - pt[1]};

        if (f.euclNorm() < tolerance) {
            DMatrix result(2, 2);
            for (int i = 0; i < 2; ++i) {
                for (int j = 0; j < 2; ++j) {
                    result[i][j] = DP[i][j];
                }
            }
            return result;
        }

        DMatrix D(2, 2);
        for (int i = 0; i < 2; ++i) {
            for (int j = 0; j < 2; ++j) {
                D[i][j] = DP[i][j];
                if (i == j) {
                    D[i][j] -= 1.0;
                }
            }
        }

        DVector delta = matrixAlgorithms::gaussInverseMatrix(D) * f;

        pt[0] = pt[0] - delta[0];
        pt[1] = pt[1] - delta[1];
    }
    throw std::logic_error("Newtons method did not find the stationary point");
}

IMatrix coordinateMatrix(const DVector& eigenvalues, const DMatrix& eigenvectors) {
    IMatrix C(2, 2);
    C[0][0] = C[0][1] = 1.;
    int unstableDimension;
    if (std::abs(eigenvalues[0]) > std::abs(eigenvalues[1])) {
        unstableDimension = 0;
    } else {
        unstableDimension = 1;
    }
    int stableDimension = 1 - unstableDimension;
    C[1][0] = interval(eigenvectors[1][unstableDimension]) / interval(eigenvectors[0][unstableDimension]);
    C[1][1] = interval(eigenvectors[1][stableDimension]) / interval(eigenvectors[0][stableDimension]);
    return C;
}

void realEigensystem(const DMatrix& A, DVector& eigenvalues, DMatrix& eigenvectors) {
    DVector eigenReal(2), eigenImag(2);
    DMatrix vectorsReal(2, 2), vectorsImag(2, 2);
    alglib::computeEigenvaluesAndEigenvectors(A, eigenReal, eigenImag,
                                              vectorsReal, vectorsImag);
    if (eigenImag[0] != 0.0 || eigenImag[1] != 0.0) {
        throw std::domain_error("Complex eigenvalues.");
    }
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            if (vectorsImag[i][j] != 0.0) {
                throw std::domain_error("Complex eigenvectors.");
            }
        }
    }
    eigenvalues = eigenReal;
    eigenvectors = vectorsReal;
}
