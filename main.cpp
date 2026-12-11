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

static CoordinatesBoxSet spanHyperbolicSet(const DVector& dc, const DMatrix& A);

static double calculateUnstableCorrection(const Interval& left, const Interval& right);

static double calculateStableCorrection(const Interval& box);

static void buildHyperbolicSets(DMap dvf, CoordinatesBoxSet& hSet1, CoordinatesBoxSet& hSet2, CoordinatesBoxSet& hSet3) ;

int main() {
    std::cout << std::setprecision(10);
    std::string formula = "var:x,y,z;fun:"
            "x*(1-x)-5*x*y/(1+3*x),"
            "5*x*y/(1+3*x)-y*z/(10*(1+2*y))-2*y/5,"
            "y*z/(10*(1+2*y))-z/100;";
    DMap dvf(formula);
    IMap vf(formula);

    CoordinatesBoxSet hSet1;
    CoordinatesBoxSet hSet2;
    CoordinatesBoxSet hSet3;
    buildHyperbolicSets(dvf, hSet1, hSet2, hSet3);

    IOdeSolver solver(vf, 30);
    solver.setAbsoluteTolerance(1e-14);
    solver.setRelativeTolerance(1e-14);
    solver.setMaxStep(interval(1) / 4);
    ICoordinateSection section(3, 2, interval(9));
    IPoincareMap pm(solver, section, poincare::PlusMinus);
    auto hSet1Image = checkPeriodicOrbit(pm, hSet1);
    auto hSet2Image = checkPeriodicOrbit(pm, hSet2);
    auto hSet3Image = checkPeriodicOrbit(pm, hSet3);
    std::cout << "Self-coverings satisfied" << std::endl;

    DOdeSolver dSolver(dvf, 30);
    dSolver.setAbsoluteTolerance(1e-14);
    dSolver.setRelativeTolerance(1e-14);
    dSolver.setMaxStep(0.25);
    DCoordinateSection dSection(3, 2, 9);
    DPoincareMap dpm(dSolver, dSection, poincare::PlusMinus);

    auto prevSet = hSet1;
    auto builder = prevSet.toBuilder();
    builder.center = prevSet.translateFromCoordinates({0.9, 0});
    auto hSet = builder.build();
    DVector pt {
        hSet.getCenter()[0].mid().rightBound(), hSet.getCenter()[1].mid().rightBound(), 9
    };
    DMatrix DP(2, 2);

    int i = 0;
    CoordinatesBoxSet image;
    while (!prevSet.checkCoveringRelation(pm, hSet2, image) && !prevSet.checkCoveringRelation(pm, hSet3, image)) {
        if (i >= 1000) {
            throw std::logic_error(
                "Covering chain not found after " + std::to_string(i) + " iterations."
            );
        }
        std::cout << ++i << "\n";
        if (!prevSet.checkCoveringRelation(pm, hSet, image)) {
            auto retryBuilder = hSet.toBuilder();
            double unstableCorrection = calculateUnstableCorrection(
                image.getLeftUnstableBoundary()[0],
                image.getRightUnstableBoundary()[0]
            );
            double stableCorrection = calculateStableCorrection(image.getSupportBox()[1]);
            IMatrix correction {{unstableCorrection, 0}, {0, stableCorrection}};
            retryBuilder.homeomorphismMatrix = retryBuilder.homeomorphismMatrix * correction;
            hSet = retryBuilder.build();
            if (!prevSet.checkCoveringRelation(pm, hSet, image)) {
                std::cout << "Covering set: " << image.getSupportBox()[1]
                << "; left unstable boundary: " << image.getLeftUnstableBoundary()[0]
                << "; right unstable boundary: " << image.getRightUnstableBoundary()[0] << std::endl;
                throw std::logic_error("Covering chain failed at iteration: " + std::to_string(i));
            }
        }
        prevSet = hSet;
        DMatrix D(3, 3);
        double rt = 0.0;
        pt = dpm(pt, D, rt);
        D = dpm.computeDP(pt, D, rt);
        for (int j = 0; j < 2; ++j) {
            for (int k = 0; k < 2; ++k) {
                DP[k][j] = D[k][j];
            }
        }
        hSet = spanHyperbolicSet({pt[0], pt[1]}, DP);
    }

    if (prevSet.checkCoveringRelation(pm, hSet2, image)) {
        std::cout << "Covering 1 -> 2 verified using " + std::to_string(i) + " intermediate sets\n";
    }
    if (prevSet.checkCoveringRelation(pm, hSet3, image)) {
        std::cout << "Covering 1 -> 3 verified using " + std::to_string(i) + " intermediate sets\n";
    }
}


static IMatrix coordinateMatrix(const DVector& eigenvalues, const DMatrix& eigenvectors) {
    IMatrix C(2, 2);
    int unstableDimension;
    if (std::abs(eigenvalues[0]) > std::abs(eigenvalues[1])) {
        unstableDimension = 0;
    } else {
        unstableDimension = 1;
    }
    const int stableDimension = 1 - unstableDimension;
    C[0][0] = C[0][1] = 1.;
    C[1][0] = eigenvectors[1][unstableDimension] / eigenvectors[0][unstableDimension];
    C[1][1] = eigenvectors[1][stableDimension] / eigenvectors[0][stableDimension];
    return C;
}

static void realEigensystem(const DMatrix& A, DVector& eigenvalues, DMatrix& eigenvectors) {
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

void buildHyperbolicSets(DMap dvf, CoordinatesBoxSet& hSet1, CoordinatesBoxSet& hSet2, CoordinatesBoxSet& hSet3) {
    DOdeSolver dSolver(dvf, 8);
    dSolver.setAbsoluteTolerance(1e-11);
    dSolver.setRelativeTolerance(1e-11);
    dSolver.setMaxStep(0.25);
    hSet1 = buildHyperbolicSet(dSolver, {0.965, 0.027});
    hSet2 = buildHyperbolicSet(dSolver, {0.973, 0.022});
    hSet3 = buildHyperbolicSet(dSolver, {0.977, 0.017});
}


CoordinatesBoxSet spanHyperbolicSet(const DVector& dc, const DMatrix& A) {
    const IVector center(dc);
    DVector eigenvalues(2);
    DMatrix eigenvectors(2, 2);
    realEigensystem(A, eigenvalues, eigenvectors);
    const IMatrix C = coordinateMatrix(eigenvalues, eigenvectors);
    return {C, center, r, embedOnSection, projectR2};
}

double calculateUnstableCorrection(const Interval& left, const Interval& right) {
    double factor;
    constexpr double margin = 1 + 1e-6;
    if (left.rightBound() < 0.0 && right.leftBound() > 0.0) {
        factor = std::min(-left.rightBound(), right.leftBound()) / margin;
    } else if (right.rightBound() < 0.0 && left.leftBound() > 0.0) {
        factor = std::min(left.leftBound(), -right.rightBound()) / margin;
    } else {
        return 1;
    }
    return std::min(factor, 1.);
}


double calculateStableCorrection(const Interval& box) {
    constexpr double margin = 1 + 1e-6;
    if (box.leftBound() <= -1.0 || box.rightBound() >= 1.0) {
        return std::max(std::abs(box.leftBound()), std::abs(box.rightBound())) * margin;
    }
    return 1;
}

static DMatrix runNewtonsMethod(DVector& pt, DOdeSolver& solver, DCoordinateSection& section,
                                double tolerance);
static void checkUniformConeCondition(const IMatrix& derivativeCoordinatesBound,
                                      const interval& coefficient);

CoordinatesBoxSet buildHyperbolicSet(DOdeSolver& dSolver, DVector dc) {
    DMatrix A(2, 2);
    // NEWTON
    {
        DCoordinateSection dSection(3, 2, 9);
        A = runNewtonsMethod(dc, dSolver, dSection, 1e-10);
    }

    return spanHyperbolicSet(dc, A);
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


IVector embedOnSection(const IVector& u) {
    return {u[0], u[1], interval(9)};
}

IVector projectR2(const IVector& x) {
    return {x[0], x[1]};
}
