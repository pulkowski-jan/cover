#include <cmath>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include "capd/capdlib.h"
#include "hSet.h"
#include "hSetBuilder.h"

using namespace capd;

const auto r = interval(1) / 100000000;

static IVector embedOnSection(const IVector& u);

static IVector projectR2(const IVector& x);

static CoordinatesBoxSet checkPeriodicOrbit(IPoincareMap& pm, const CoordinatesBoxSet& hSet);

static CoordinatesBoxSet buildHyperbolicSet(DOdeSolver& dSolver, DVector dc);

static CoordinatesBoxSet hyperbolizeToTheRight(const CoordinatesBoxSet& set);
static CoordinatesBoxSet hyperbolizeToTheLeft(const CoordinatesBoxSet& set);

int main() {
    std::cout << std::setprecision(10);
    std::string formula = "var:x,y,z;fun:" "x*(1-x)-5*x*y/(1+3*x),"
            "5*x*y/(1+3*x)-y*z/(10*(1+2*y))-2*y/5," "y*z/(10*(1+2*y))-z/100;";
    IMap vf(formula);
    IOdeSolver solver(vf, 30);
    solver.setAbsoluteTolerance(1e-14);
    solver.setRelativeTolerance(1e-14);
    solver.setMaxStep(interval(1) /4);
    DMap dvf(formula);
    DOdeSolver dSolver(dvf, 8);
    dSolver.setAbsoluteTolerance(1e-11);
    dSolver.setRelativeTolerance(1e-11);
    dSolver.setMaxStep(0.25);
    ICoordinateSection section(3, 2, interval(9));
    IPoincareMap pm(solver, section, poincare::PlusMinus);
    const auto hSet1 = buildHyperbolicSet(dSolver, {0.965, 0.027});
    const auto hSet2 = buildHyperbolicSet(dSolver, {0.973, 0.022});
    const auto hSet3 = buildHyperbolicSet(dSolver, {0.977, 0.017});
    auto hSet1Image = checkPeriodicOrbit(pm, hSet1);
    auto hSet2Image = checkPeriodicOrbit(pm, hSet2);
    auto hSet3Image = checkPeriodicOrbit(pm, hSet3);
    std::cout << "Self-coverings satisfied" << std::endl;
    auto prevSet = hSet3;
    auto image = prevSet.transform(pm);
        std::cout << prevSet.translateFromCoordinates(prevSet.getSupportBox()) << std::endl;
    for (int i = 0; i < 100; ++i) {
        std::cout << i << "\n";
        if (prevSet.checkCoveringRelation(pm, hSet1)) {
            std::cout << "Covering 1 -> 2 verified using " + std::to_string(i) + " intermediate "
                    "sets";
        }
        auto hSet = hyperbolizeToTheRight(image);
        if (!prevSet.checkCoveringRelation(pm, hSet)) {
            throw std::logic_error("Covering failed at iteration: " + std::to_string(i));
        }
        std::cout << hSet.translateFromCoordinates(hSet.getSupportBox()) << std::endl;
        prevSet = hSet;
        image = prevSet.transform(pm);
    }
}

static DMatrix runNewtonsMethod(DVector& pt, DOdeSolver& solver, DCoordinateSection& section,
                                double tolerance);

static void realEigensystem(const DMatrix& A, DVector& eigenvalues, DMatrix& eigenvectors);

static IMatrix coordinateMatrix(const DVector& eigenvalues, const DMatrix& eigenvectors);

static void checkUniformConeCondition(const IMatrix& derivativeCoordinatesBound,
                                      const interval& coefficient);

CoordinatesBoxSet hyperbolizeToTheRight(const CoordinatesBoxSet& set) {
    auto hSetBuilder = set.toBuilder();
    const auto a = set.getRightUnstableBoundary()[0].leftBound();
    const auto b = set.getSupportBox()[1].abs().rightBound();
    if (!(a > 1.0) || !(b > 0.0)) {
        throw std::invalid_argument(
            "Expected " + std::to_string(a) + " > 1 and " + std::to_string(b) + " > 0");
    }
    const auto coefA = ((interval(a) - interval(1)) / interval(6)).leftBound();
    const auto coefB = (interval(b) + interval(1)).rightBound();
    for (int i = 0; i < 2; ++i) {
        hSetBuilder.homeomorphismMatrix[i][0] *= coefA;
        hSetBuilder.homeomorphismMatrix[i][1] *= coefB;
    }
    if (!(coefA > 0.0)) {
        throw std::runtime_error("Horizontal radius is not positive");
    }
    hSetBuilder.center = set.translateFromCoordinates({1. + (a - 1.) * 0.5, 0.});
    hSetBuilder.supportBox = COORDINATES_BOX;
    hSetBuilder.leftUnstableBoundary = LEFT_UNSTABLE_BOUNDARY;
    hSetBuilder.rightUnstableBoundary = RIGHT_UNSTABLE_BOUNDARY;
    return hSetBuilder.build();
}

CoordinatesBoxSet hyperbolizeToTheLeft(const CoordinatesBoxSet& set) {
    auto hSetBuilder = set.toBuilder();
    const auto a = set.getLeftUnstableBoundary()[0].rightBound();
    const auto b = set.getSupportBox()[1].abs().rightBound();
    if (!(a < -1.0) || !(b > 0.0)) {
        throw std::invalid_argument(
            "Expected " + std::to_string(a) + " < -1 and " + std::to_string(b) + " > 0");
    }
    const auto coefA = ((interval(a).abs() - interval(1)) / interval(6)).leftBound();
    const auto coefB = (interval(b) + interval(1)).rightBound();
    for (int i = 0; i < 2; ++i) {
        hSetBuilder.homeomorphismMatrix[i][0] *= coefA;
        hSetBuilder.homeomorphismMatrix[i][1] *= coefB;
    }
    if (!(coefA > 0.0)) {
        throw std::runtime_error("Horizontal radius is not positive");
    }
    hSetBuilder.center = set.translateFromCoordinates({-1. - (a + 1.) * 0.5, 0.});
    hSetBuilder.supportBox = COORDINATES_BOX;
    hSetBuilder.leftUnstableBoundary = LEFT_UNSTABLE_BOUNDARY;
    hSetBuilder.rightUnstableBoundary = RIGHT_UNSTABLE_BOUNDARY;
    return hSetBuilder.build();
}

CoordinatesBoxSet buildHyperbolicSet(DOdeSolver& dSolver, DVector dc) {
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
    IMatrix C = coordinateMatrix(eigenvalues, eigenvectors);
    return {C, center, r, embedOnSection, projectR2};
}

CoordinatesBoxSet checkPeriodicOrbit(IPoincareMap& pm, const CoordinatesBoxSet& hSet) {
    if (!hSet.isHyperbolic()) {
        throw std::logic_error("Given set is not an hSet.");
    }
    IMatrix derivativeCoordinatesBound(2, 2);
    auto hSetImage = hSet.transform(pm, derivativeCoordinatesBound);
    bool selfCovering = hSetImage.covers(hSet) != 0;
    if (!selfCovering) {
        throw std::logic_error("Self-covering unsatisfied");
    }
    checkUniformConeCondition(derivativeCoordinatesBound, interval(1.) / 2);
    return hSetImage;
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
