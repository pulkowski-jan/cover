#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

#include "hSet.h"
#include "hSetBuilder.h"
#include "capd/capdlib.h"
#include "capd/mpcapdlib.h"
#define ITERATIONS_LIMIT 30
#define RUN1TO3 !true
#define RUN3TO1 !true
#define RUN3TO2 !true
#define RUN2TO1 true

using namespace capd;


const auto r = interval(1) / 1000000000;

static CoordBoxSet* buildHyperbolicSets(DMap dvf, const DVector* startingPoints, size_t n);

static void checkPeriodicOrbit(IPoincareMap& pm, const CoordBoxSet& hSet);

static std::vector<CoordBoxSet> buildCoveringChain(double startUnstableOffset, const CoordBoxSet& startSet,
                                      const CoordBoxSet& targetSet, IPoincareMap pm,
                                      DPoincareMap dpm,  size_t chainLengthLimit=ITERATIONS_LIMIT);

static CoordBoxSet spanHyperbolicSet(const DVector& dc, const DMatrix& A);

static CoordBoxSet nextHyperbolicSet(const CoordBoxSet& hSet, DVector& pt, IPoincareMap& pm,
                                     DPoincareMap& dpm);

static double findStartUnstableOffset(const CoordBoxSet& startSet, const CoordBoxSet& shiftedSet, const CoordBoxSet& targetSet,
                                    IPoincareMap& pm, DPoincareMap& dpm);

static int signum(const double x) {
    if (x == 0.) {
        return 0;
    }
    if (x > 0.) {
        return 1;
    }
    return -1;
}

int main() {
    std::cout << std::setprecision(18);
    std::string formula = "var:x,y,z;fun:" "x*(1-x)-5*x*y/(1+3*x),"
            "5*x*y/(1+3*x)-y*z/(10*(1+2*y))-2*y/5," "y*z/(10*(1+2*y))-z/100;";
    DMap dvf(formula);
    IMap vf(formula);

    IOdeSolver solver(vf, 30);
    solver.setAbsoluteTolerance(1e-14);
    solver.setRelativeTolerance(1e-14);
    solver.setMaxStep(interval(1) / 4);
    ICoordinateSection section(3, 2, interval(9));
    IPoincareMap pm(solver, section, poincare::PlusMinus);
    DOdeSolver dSolver(dvf, 30);
    dSolver.setAbsoluteTolerance(1e-14);
    dSolver.setRelativeTolerance(1e-14);
    dSolver.setMaxStep(0.25);
    DCoordinateSection dSection(3, 2, 9);
    DPoincareMap dpm(dSolver, dSection, poincare::PlusMinus);

    DVector pts[3]{{0.965, 0.027}, {0.973, 0.022}, {0.977, 0.017}};
    const auto* hSets = buildHyperbolicSets(dvf, pts, 3);
    for (int i = 0; i < 3; ++i) {
        checkPeriodicOrbit(pm, hSets[i]);
    }
    std::cout << "Self-coverings satisfied" << std::endl;
    const CoordBoxSet& hyperbolicSet1 = hSets[0];
    const CoordBoxSet& hyperbolicSet2 = hSets[1];
    const CoordBoxSet& hyperbolicSet3 = hSets[2];

    if constexpr (RUN1TO3) {
        const double unstableOffset = 0.599627689123110041;
        const auto coveringChain = buildCoveringChain(
            unstableOffset, hyperbolicSet1, hyperbolicSet3, pm, dpm);
        for (const auto& hSet : coveringChain) {
            std::cout << hSet << "\n";
        }
        const auto& coveringChainTail = coveringChain.back();
        if (coveringChainTail.checkCoveringRelation(pm, hyperbolicSet3)) {
            std::cout << "Covering chain 1 -> 3 verified.\n";
        } else {
            throw std::logic_error("Covering chain 1 -> 3 not found.");
        }
    }

    if constexpr (RUN3TO1) {
        const double unstableOffset = 0.77311248779296915;
        const auto coveringChain = buildCoveringChain(unstableOffset, hyperbolicSet3,
                                                          hyperbolicSet1, pm, dpm);
        for (const auto& hSet : coveringChain) {
            std::cout << hSet << "\n";
        }
        const auto& coveringChainTail = coveringChain.back();
        if (coveringChainTail.checkCoveringRelation(pm, hyperbolicSet1)) {
            std::cout << "Covering chain 3 -> 1 verified.\n";
        } else {
            throw std::logic_error("Covering chain 3 -> 1 not found.");
        }
    }


    if constexpr (RUN3TO2) {
        const double unstableOffset = 0.601403045654297252;
        const auto coveringChain = buildCoveringChain(
            unstableOffset, hyperbolicSet3, hyperbolicSet2, pm, dpm);
        for (const auto& hSet : coveringChain) {
            std::cout << hSet << "\n";
        }
        const auto& coveringChainTail = coveringChain.back();
        if (coveringChainTail.checkCoveringRelation(pm, hyperbolicSet2)) {
            std::cout << "Covering chain 3 -> 2 verified.\n";
        } else {
            throw std::logic_error("Covering chain 3 -> 2 not found.");
        }
    }

    if constexpr (RUN2TO1) {
        /*const double firstUnstableOffset = 0.793685794191990035;
        auto coveringChain = buildCoveringChain(
            firstUnstableOffset, hyperbolicSet2, hyperbolicSet1, pm, dpm, 10);
        const auto coveringChainLast = coveringChain.back();
        coveringChain.pop_back();
        std::cout << "Offset 2:\n";*/
        double secondUnstableOffset = findStartUnstableOffset(
            hyperbolicSet2, hyperbolicSet2, hyperbolicSet1, pm, dpm);
        auto coveringChain = buildCoveringChain(
            secondUnstableOffset, hyperbolicSet2, hyperbolicSet1, pm, dpm, 10);
        /*
        auto builder = coveringChainLast.toBuilder();
        builder.center = coveringChainLast.translateFromCoordinates({secondUnstableOffset, 0});
        auto replacementSet = builder.build();

        auto coveringChainTail = buildCoveringChain(
            0., replacementSet, hyperbolicSet1, pm, dpm, 10);
        */
        for (const auto& hSet : coveringChain) {
            std::cout << hSet << "\n";
        }
        if (coveringChain.back().checkCoveringRelation(pm, hyperbolicSet1)) {
            std::cout << "Covering chain 2 -> 1 verified.\n";
        } else {
            throw std::logic_error("Covering chain 2 -> 1 not found.");
        }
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

static IVector embedOnSection(const IVector& u) {
    return {u[0], u[1], interval(9)};
}

static IVector projectR2(const IVector& x) {
    return {x[0], x[1]};
}

CoordBoxSet spanHyperbolicSet(const DVector& dc, const DMatrix& A) {
    const IVector center(dc);
    DVector eigenvalues(2);
    DMatrix eigenvectors(2, 2);
    realEigensystem(A, eigenvalues, eigenvectors);
    const IMatrix C = coordinateMatrix(eigenvalues, eigenvectors);
    return {C, center, r, embedOnSection, projectR2};
}

static double calculateUnstableCorrection(const Interval& left, const Interval& right) {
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


static double calculateStableCorrection(const Interval& box) {
    constexpr double margin = 1 + 1e-6;
    if (box.leftBound() <= -1.0 || box.rightBound() >= 1.0) {
        return std::max(std::abs(box.leftBound()), std::abs(box.rightBound())) * margin;
    }
    return 1;
}

CoordBoxSet nextHyperbolicSet(const CoordBoxSet& hSet, DVector& pt, IPoincareMap& pm,
                              DPoincareMap& dpm) {
    DMatrix D(3, 3);
    double rt = 0.0;
    pt = dpm(pt, D, rt);
    D = dpm.computeDP(pt, D, rt);
    DMatrix DP(2, 2);
    for (int j = 0; j < 2; ++j) {
        for (int k = 0; k < 2; ++k) {
            DP[k][j] = D[k][j];
        }
    }
    CoordBoxSet set = spanHyperbolicSet({pt[0], pt[1]}, DP);
    if (CoordBoxSet img; !hSet.checkCoveringRelation(pm, set, img)) {
        auto retryBuilder = set.toBuilder();
        double unstableCorrection = calculateUnstableCorrection(
            img.getLeftUnstableBoundary()[0], img.getRightUnstableBoundary()[0]);
        double stableCorrection = calculateStableCorrection(img.getSupportBox()[1]);
        IMatrix correction{{unstableCorrection, 0}, {0, stableCorrection}};
        retryBuilder.homeomorphismMatrix = retryBuilder.homeomorphismMatrix * correction;
        set = retryBuilder.build();
    }
    return set;
}

std::vector<CoordBoxSet> buildCoveringChain(double startUnstableOffset, const CoordBoxSet& startSet,
                               const CoordBoxSet& targetSet, IPoincareMap pm, DPoincareMap dpm, size_t chainLengthLimit) {
    std::vector<CoordBoxSet> result {startSet};
    auto hSet = startSet;
    CoordBoxSet nextSet;
    if (startUnstableOffset != 0.) {
        auto builder = hSet.toBuilder();
        builder.center = hSet.translateFromCoordinates({startUnstableOffset, 0});
        nextSet = builder.build();
    } else {
        DVector pt {
          hSet.getCenter()[0].mid().rightBound(),
          hSet.getCenter()[1].mid().rightBound(),
            9
        };
        nextSet = nextHyperbolicSet(hSet, pt, pm, dpm);
    }

    DVector pt{
        nextSet.getCenter()[0].mid().rightBound(), nextSet.getCenter()[1].mid().rightBound(), 9
    };
    for (int i = 0; i < chainLengthLimit && !hSet.checkCoveringRelation(pm, targetSet); ++i) {
        if (!hSet.checkCoveringRelation(pm, nextSet)) {
            throw std::logic_error("Covering chain failed at iteration: " + std::to_string(i));
        }
        hSet = nextSet;
        result.push_back(hSet);
        nextSet = nextHyperbolicSet(hSet, pt, pm, dpm);
    }
    return result;
}

static DMatrix runNewtonsMethod(DVector& pt, DOdeSolver& solver, DCoordinateSection& section,
                                double tolerance);

static void checkUniformConeCondition(const IMatrix& derivativeCoordinatesBound,
                                      const interval& coefficient);

static CoordBoxSet buildHyperbolicSet(DOdeSolver& dSolver, DVector dc) {
    DCoordinateSection dSection(3, 2, 9);
    DMatrix A(2, 2);
    A = runNewtonsMethod(dc, dSolver, dSection, 1e-10);
    return spanHyperbolicSet(dc, A);
}

CoordBoxSet* buildHyperbolicSets(DMap dvf, const DVector* startingPoints, size_t n) {
    DOdeSolver dSolver(dvf, 8);
    dSolver.setAbsoluteTolerance(1e-11);
    dSolver.setRelativeTolerance(1e-11);
    dSolver.setMaxStep(0.25);
    auto* hSets = new CoordBoxSet[n];
    for (size_t i = 0; i < n; ++i) {
        hSets[i] = buildHyperbolicSet(dSolver, startingPoints[i]);
    }
    return hSets;
}

void checkPeriodicOrbit(IPoincareMap& pm, const CoordBoxSet& hSet) {
    if (!hSet.isHyperbolic()) {
        throw std::logic_error("Given set is not an hSet.");
    }
    IMatrix derivativeCoordinatesBound(2, 2);
    const auto hSetImage = hSet.transform(pm, derivativeCoordinatesBound);
    if (!hSetImage.covers(hSet)) {
        throw std::logic_error("Self-covering unsatisfied");
    }
    checkUniformConeCondition(derivativeCoordinatesBound, interval(1.) / 2);
}

DMatrix runNewtonsMethod(DVector& pt, DOdeSolver& solver, DCoordinateSection& section,
                         const double tolerance) {
    DPoincareMap pm(solver, section, poincare::PlusMinus);
    DMatrix DP(3, 3);

    for (int iteration = 0; iteration < ITERATIONS_LIMIT; ++iteration) {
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

double findStartUnstableOffset(const CoordBoxSet& startSet, const CoordBoxSet& shiftedSet, const CoordBoxSet& targetSet,
                                    IPoincareMap& pm, DPoincareMap& dpm) {
    double high = 0.9;
    double low =  0.1;
    IVector piHigh = shiftedSet.translateFromCoordinates({high, 0.});
    IVector piLow = shiftedSet.translateFromCoordinates({low, 0.});
    DVector ptHigh{piHigh[0].rightBound(), piHigh[1].rightBound(), 9.};
    DVector ptLow{piLow[0].leftBound(), piLow[1].leftBound(), 9.};
    int steps = -1;
    for (int i = 0; i < ITERATIONS_LIMIT && steps == -1; ++i) {
        CoordBoxSet i1, i2;
        auto h = targetSet.translateToCoordinates({ptHigh[0], ptHigh[1]});
        auto l = targetSet.translateToCoordinates({ptLow[0], ptLow[1]});
        if (signum(l[0].rightBound()) != signum(h[0].leftBound())) {
            steps = i;
            if (l[0].leftBound() > 0) {
                std::swap(low, high);
            }
        } else {
            ptHigh = dpm(ptHigh);
            ptLow = dpm(ptLow);
        }
    }
    if (steps == -1) {
        throw std::logic_error("Steps not found.");
    } else {
        std::cout << "steps: " << steps << "\n";
    }
    int failure = 0;
    do {
        double middle = (high + low) / 2;
        if (middle == low || middle == high) {
            failure = 1;
        }
        std::cout << low << " | " << middle << " | " << high << std::endl;
        auto hSet = startSet;
        auto builder = shiftedSet.toBuilder();
        builder.center = shiftedSet.translateFromCoordinates({middle, 0});
        auto nextSet = builder.build();
        DVector pt{nextSet.getCenter()[0].mid().rightBound(),
        nextSet.getCenter()[1].mid().rightBound(), 9};
        if (CoordBoxSet img; !hSet.checkCoveringRelation(pm, nextSet, img)) {
            auto retryBuilder = nextSet.toBuilder();
            double unstableCorrection = calculateUnstableCorrection(
                img.getLeftUnstableBoundary()[0], img.getRightUnstableBoundary()[0]);
            double stableCorrection = calculateStableCorrection(img.getSupportBox()[1]);
            IMatrix correction{{unstableCorrection, 0}, {0, stableCorrection}};
            retryBuilder.homeomorphismMatrix = retryBuilder.homeomorphismMatrix * correction;
            nextSet = retryBuilder.build();
        }
        for (int i = 0; i < steps; ++i) {
            if (CoordBoxSet s; !hSet.checkCoveringRelation(pm, nextSet, s)) {
                std::cout << s;
                throw std::logic_error("Covering chain failed at iteration: " +
                                     std::to_string(i));
            }
            hSet = nextSet;
            nextSet = nextHyperbolicSet(hSet, pt, pm, dpm);
        }
        CoordBoxSet i;
        nextSet.checkCoveringRelation(pm, targetSet, i);
        std::cout << i << "\n\n";
        if (i.getLeftUnstableBoundary()[0].leftBound() > 0) {
            high = middle;
        } else if (i.getRightUnstableBoundary()[0].rightBound() < 0) {
            low = middle;
        } else if (i.getLeftUnstableBoundary()[0].rightBound() < 0 && i.getRightUnstableBoundary()[0].leftBound() > 0) {
            return middle;
        } else {
            failure = 2;
        }
    } while (!failure);
    switch (failure) {
        case 1:
            throw std::domain_error("Out of precision.");
        case 2:
            throw std::logic_error("Covering status could not be determined.");
        default:
            throw std::logic_error("Unknown error.");
    };
}
