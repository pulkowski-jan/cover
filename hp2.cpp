#include <cmath>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include "capd/capdlib.h"

using namespace capd;

const auto r = interval(1) / 10000000;

IVector onSection(const IVector& u);
IVector pi_xy(const IVector& x);
DMatrix runNewtonsMethod(DVector& start, DOdeSolver& solver, DCoordinateSection& section, double tolerance);
void realEigensystem(const DMatrix& A, DVector& eigenvalues, DMatrix& eigenvectors);
IMatrix coordinateMatrix(const DVector& eigenvalues, const DMatrix& eigenvectors);
IVector checkCoveringRelation(const IVector &centerCoordinates,
                           const IMatrix &derivativeCoordinatesBound);
void checkUniformConeCondition(const IMatrix &derivativeCoordinatesBound, interval coeffitient);
IVector checkPeriodicOrbit(std::string &formula, IPoincareMap &pm, DVector &dc, IMatrix& C);

int main() {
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
  DVector dc1{0.965, 0.027};
  IMatrix C1(2, 2);
  auto image1 = checkPeriodicOrbit(formula, pm, dc1, C1);
  IVector c1 {dc1[0], dc1[1]};
  DVector dc2{0.973, 0.022};
  IMatrix C2(2, 2);
  auto image2 = checkPeriodicOrbit(formula, pm, dc2, C2);
  IVector c2 {dc2[0], dc2[1]};
  DVector dc3{0.977, 0.017};
  IMatrix C3(2, 2);
  auto image3 = checkPeriodicOrbit(formula, pm, dc3, C3);
  IVector c3 {dc3[0], dc3[1]};
  std::cout << "1: " << C1 * r * image1 + c1 << std::endl;
  std::cout << "2: " << C2 * r * image2 + c2 << std::endl;
  std::cout << "3: " << C3 * r * image3 + c3 << std::endl;
}

IVector checkPeriodicOrbit(std::string &formula, IPoincareMap &pm, DVector &dc, IMatrix& C) {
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

  IVector center(dc);

  DVector eigenvalues(2);
  DMatrix eigenvectors(2, 2);
  realEigensystem(A, eigenvalues, eigenvectors);
  C = coordinateMatrix(eigenvalues, eigenvectors);
  IMatrix Ci = matrixAlgorithms::gaussInverseMatrix(C);

  std::cout << "c = " << center << std::endl;
  std::cout << "C = " << C << std::endl;

  const IVector coordinatesBox {interval (-1, 1), interval(-1, 1)};
  const IVector hSetSupportProjection = center + C * (r * coordinatesBox);
  C0HOTripletonSet centerSet(onSection(center));
  interval centerTime;
  const IVector centerReturn = pm(centerSet, centerTime);
  const IVector centerCoordinates =
      (interval(1) / r) * (Ci * (pi_xy(centerReturn) - center));
  C1HORect2Set hSetSupport(onSection(hSetSupportProjection));
  interval returnTime;
  IMatrix flowDerivative(3, 3);
  const IVector PX = pm(hSetSupport, flowDerivative, returnTime);
  IMatrix fullDP = pm.computeDP(PX, flowDerivative, returnTime);
  IMatrix derivativeBound(2, 2);
  for (int i = 0; i < 2; ++i) {
    for (int j = 0; j < 2; ++j) {
      derivativeBound[i][j] = fullDP[i][j];
    }
  }
  const IMatrix derivativeCoordinatesBound = Ci * derivativeBound * C;
  const IVector boxImage =
      checkCoveringRelation(centerCoordinates, derivativeCoordinatesBound);
  checkUniformConeCondition(derivativeCoordinatesBound, interval(1.) / 2);
  return boxImage;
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

IVector checkCoveringRelation(const IVector &centerCoordinates,
                           const IMatrix &derivativeCoordinatesBound) {
    const IVector left {interval(-1), interval(-1, 1)};
    const IVector right{interval(1), interval(-1, 1)};
    const IVector box {interval(-1, 1), interval(-1, 1)};
    const IVector imageLeft = centerCoordinates + derivativeCoordinatesBound * left;
    const IVector imageRight = centerCoordinates + derivativeCoordinatesBound * right;
    const IVector imageBox = centerCoordinates + derivativeCoordinatesBound * box;

    const bool exitOutside =
        (imageLeft[0].rightBound() < -1. && imageRight[0].leftBound() > 1.) ||
        (imageLeft[0].leftBound() > 1. && imageRight[0].rightBound() < -1.);
    const bool entryAvoided =
        imageBox[1].leftBound() > -1. && imageBox[1].rightBound() < 1.;
    std::cout << "left: " << imageLeft << std::endl;
    std::cout << "right: " << imageRight << std::endl;
    std::cout << "box: " << imageBox << std::endl;
    if (!exitOutside || !entryAvoided) {
        throw std::logic_error("Self-covering unsatisfied");
    }
    return imageBox;
}

void checkUniformConeCondition(const IMatrix &derivativeCoordinatesBound, interval coeffitient) {
    IMatrix M(2, 2);
    M[0][0] = sqr(derivativeCoordinatesBound[0][0]) -
        sqr(derivativeCoordinatesBound[1][0]) - 1;
    M[0][1] =
        derivativeCoordinatesBound[0][0] * derivativeCoordinatesBound[0][1] -
        derivativeCoordinatesBound[1][0] * derivativeCoordinatesBound[1][1];
    M[1][0] = M[0][1];
    M[1][1] = sqr(derivativeCoordinatesBound[0][1]) -
        sqr(derivativeCoordinatesBound[1][1]) + 1;
    const interval firstMinor = M[0][0] - coeffitient;
    const interval secondMinor =
        firstMinor * (M[1][1] - coeffitient) - sqr(M[0][1]);
    if (firstMinor.leftBound() <= 0. || secondMinor.leftBound() <= 0.) {
        throw std::logic_error("Cone condition unsatisfied");
    }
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

IVector onSection(const IVector& u) {
    IVector x(3);
    x[0] = u[0];
    x[1] = u[1];
    x[2] = interval(9);
    return x;
}

IVector pi_xy(const IVector& x) {
    IVector u(2);
    u[0] = x[0];
    u[1] = x[1];
    return u;
}
