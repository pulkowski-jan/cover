#include <cmath>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include "capd/capdlib.h"

using namespace capd;

const auto r = interval(1) / 100000000;

static IVector embedOnSection(const IVector& u);

static IVector projectR2(const IVector& x);

static DMatrix runNewtonsMethod(DVector& pt, DOdeSolver& solver, DCoordinateSection& section,
                                double tolerance);

static void realEigensystem(const DMatrix& A, DVector& eigenvalues, DMatrix& eigenvectors);

static IMatrix coordinateMatrix(const DVector& eigenvalues, const DMatrix& eigenvectors);

static void checkUniformConeCondition(const IMatrix& derivativeCoordinatesBound,
                                      const interval& coefficient);

static std::vector<IVector> checkPeriodicOrbit(DOdeSolver& dSolver, IPoincareMap& pm, DVector& dc,
                                               IMatrix& C);

static void checkCoveringRelation(const IVector& imageLeft, const IVector& imageRight,
                                  const IVector& imageBox);

static IMatrix hSetMapReturn(IPoincareMap& pm, const IMatrix& C, const IMatrix& Ci,
                             const IVector& centerCoordinates, const IVector& hSetSupport,
                             IVector& imageLeft, IVector& imageRight, IVector& imageBox);

static void hSetMapReturn(IPoincareMap& pm, const IMatrix& C, const IMatrix& Ci,
                          const IVector& centerCoordinates, const IVector& hSetSupport,
                          IVector& box);

int main() {
    std::cout << std::setprecision(10);
    std::string formula = "var:x,y,z;fun:" "x*(1-x)-5*x*y/(1+3*x),"
            "5*x*y/(1+3*x)-y*z/(10*(1+2*y))-2*y/5," "y*z/(10*(1+2*y))-z/100;";
    IMap vf(formula);
    IOdeSolver solver(vf, 30);
    solver.setAbsoluteTolerance(1e-14);
    solver.setRelativeTolerance(1e-14);
    solver.setMaxStep(interval(1) / 4);
    DMap dvf(formula);
    DOdeSolver dSolver(dvf, 8);
    dSolver.setAbsoluteTolerance(1e-11);
    dSolver.setRelativeTolerance(1e-11);
    dSolver.setMaxStep(0.25);
    ICoordinateSection section(3, 2, interval(9));
    IPoincareMap pm(solver, section, poincare::PlusMinus);
    DVector dc1{0.965, 0.027};
    IMatrix C1(2, 2);
    auto bc1 = checkPeriodicOrbit(dSolver, pm, dc1, C1);
    IVector c1{dc1[0], dc1[1]};
    const IMatrix Ci1 = matrixAlgorithms::gaussInverseMatrix(C1);
    DVector dc2{0.973, 0.022};
    IMatrix C2(2, 2);
    auto bc2 = checkPeriodicOrbit(dSolver, pm, dc2, C2);
    IVector c2{dc2[0], dc2[1]};
    const IMatrix Ci2 = matrixAlgorithms::gaussInverseMatrix(C2);
    DVector dc3{0.977, 0.017};
    IMatrix C3(2, 2);
    auto bc3 = checkPeriodicOrbit(dSolver, pm, dc3, C3);
    IVector c3{dc3[0], dc3[1]};
    const IMatrix Ci3 = matrixAlgorithms::gaussInverseMatrix(C3);

    auto& box = bc1[0];
    auto& cReturn = bc1[1];
    auto& c= c1;
    auto& C = C1;
    auto& Ci = Ci1;
    for (int i = 2; i < 10; ++i) {
        std::cout << i - 1 << ": " << C * r * box + c << std::endl;
        c = projectR2(cReturn);
        C0HOTripletonSet centerSet(embedOnSection(c));
        interval centerTime;
        cReturn = pm(centerSet, centerTime);
        const IVector centerCoordinates = (interval(1) / r) * (Ci * (projectR2(cReturn) - c));
        const IVector hSetSupport = c + C * (r * box);
        hSetMapReturn(pm, C, Ci, centerCoordinates, hSetSupport, box);
    }
}

std::vector<IVector> checkPeriodicOrbit(DOdeSolver& dSolver, IPoincareMap& pm, DVector& dc,
                                        IMatrix& C) {
    DMatrix A(2, 2);
    // NEWTON
    {
        DCoordinateSection dSection(3, 2, 9);
        A = runNewtonsMethod(dc, dSolver, dSection, 1e-10);
    }

    const IVector center(dc);

    DVector eigenvalues(2);
    DMatrix eigenvectors(2, 2);
    realEigensystem(A, eigenvalues, eigenvectors);
    C = coordinateMatrix(eigenvalues, eigenvectors);
    const IMatrix Ci = matrixAlgorithms::gaussInverseMatrix(C);

    std::cout << "c = " << center << std::endl;
    std::cout << "C = " << C << std::endl;

    const IVector coordinatesBox{interval(-1, 1), interval(-1, 1)};
    const IVector hSetSupport = center + C * (r * coordinatesBox);
    C0HOTripletonSet centerSet(embedOnSection(center));
    interval centerTime;
    const IVector centerReturn = pm(centerSet, centerTime);
    const IVector centerCoordinates = (interval(1) / r) * (Ci * (projectR2(centerReturn) - center));
    IVector imageLeft{interval(-1), interval(-1, 1)};
    IVector imageRight{interval(1), interval(-1, 1)};
    IVector imageBox{interval(-1, 1), interval(-1, 1)};
    const IMatrix derivativeCoordinatesBound = hSetMapReturn(
        pm, C, Ci, centerCoordinates, hSetSupport, imageLeft, imageRight, imageBox);
    checkCoveringRelation(imageLeft, imageRight, imageBox);
    checkUniformConeCondition(derivativeCoordinatesBound, interval(1.) / 2);
    return {imageBox, centerReturn};
}

DMatrix runNewtonsMethod(DVector& pt, DOdeSolver& solver, DCoordinateSection& section,
                         const double tolerance) {
    constexpr int maxIterations = 10;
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


        DVector f{Pc[0] - pt[0], Pc[1] - pt[1]};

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

void checkCoveringRelation(const IVector& imageLeft, const IVector& imageRight,
                           const IVector& imageBox) {
    const bool exitOutside = (imageLeft[0].rightBound() < -1. && imageRight[0].leftBound() > 1.) ||
                             (imageLeft[0].leftBound() > 1. && imageRight[0].rightBound() < -1.);
    const bool entryAvoided = imageBox[1].leftBound() > -1. && imageBox[1].rightBound() < 1.;
    std::cout << "left: " << imageLeft << std::endl;
    std::cout << "right: " << imageRight << std::endl;
    std::cout << "box: " << imageBox << std::endl;
    if (!exitOutside || !entryAvoided) {
        throw std::logic_error("Self-covering unsatisfied");
    }
}

void checkUniformConeCondition(const IMatrix& derivativeCoordinatesBound,
                               const interval& coefficient) {
    IMatrix M(2, 2);
    M[0][0] = sqr(derivativeCoordinatesBound[0][0]) - sqr(derivativeCoordinatesBound[1][0]) - 1;
    M[0][1] = derivativeCoordinatesBound[0][0] * derivativeCoordinatesBound[0][1] -
              derivativeCoordinatesBound[1][0] * derivativeCoordinatesBound[1][1];
    M[1][0] = M[0][1];
    M[1][1] = sqr(derivativeCoordinatesBound[0][1]) - sqr(derivativeCoordinatesBound[1][1]) + 1;
    const interval firstMinor = M[0][0] - coefficient;
    const interval secondMinor = firstMinor * (M[1][1] - coefficient) - sqr(M[0][1]);
    if (firstMinor.leftBound() <= 0. || secondMinor.leftBound() <= 0.) {
        throw std::logic_error("Cone condition unsatisfied");
    }
}

void hSetMapReturn(IPoincareMap& pm, const IMatrix& C, const IMatrix& Ci,
                   const IVector& centerCoordinates, const IVector& hSetSupport, IVector& box) {
    IVector left{interval(-1), interval(-1, 1)};
    IVector right{interval(1), interval(-1, 1)};
    hSetMapReturn(pm, C, Ci, centerCoordinates, hSetSupport, left, right, box);
}

IMatrix hSetMapReturn(IPoincareMap& pm, const IMatrix& C, const IMatrix& Ci,
                      const IVector& centerCoordinates, const IVector& hSetSupport, IVector& left,
                      IVector& right, IVector& box) {
    C1HORect2Set hSet(embedOnSection(hSetSupport));
    interval returnTime;
    IMatrix flowDerivative(3, 3);
    const IVector PX = pm(hSet, flowDerivative, returnTime);
    const IMatrix fullDP = pm.computeDP(PX, flowDerivative, returnTime);
    const IMatrix derivativeBound(2, 2);
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            derivativeBound[i][j] = fullDP[i][j];
        }
    }
    IMatrix derivativeCoordinatesBound = Ci * derivativeBound * C;
    left = centerCoordinates + derivativeCoordinatesBound * left;
    right = centerCoordinates + derivativeCoordinatesBound * right;
    box = centerCoordinates + derivativeCoordinatesBound * box;
    return derivativeCoordinatesBound;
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
    C[1][0] = interval(eigenvectors[1][unstableDimension]) / interval(
                  eigenvectors[0][unstableDimension]);
    C[1][1] = interval(eigenvectors[1][stableDimension]) / interval(
                  eigenvectors[0][stableDimension]);
    return C;
}

void realEigensystem(const DMatrix& A, DVector& eigenvalues, DMatrix& eigenvectors) {
    DVector eigenReal(2), eigenImag(2);
    DMatrix vectorsReal(2, 2), vectorsImag(2, 2);
    alglib::computeEigenvaluesAndEigenvectors(A, eigenReal, eigenImag, vectorsReal, vectorsImag);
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

IVector embedOnSection(const IVector& u) {
    return {u[0], u[1], interval(9)};
}

IVector projectR2(const IVector& x) {
    return {x[0], x[1]};
}
