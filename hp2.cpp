#include <cmath>
#include <iostream>
#include "capd/capdlib.h"
#include "capd/matrixAlgorithms/capd2alglib.h"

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

int main() {
    IMap vf(
        "var:x,y,z;fun:" "x*(1-x)-5*x*y/(1+3*x)," "5*x*y/(1+3*x)-y*z/(10*(1+2*y))-2*y/5,"
        "y*z/(10*(1+2*y))-z/100;");
    IOdeSolver solver(vf, 30);
    solver.setAbsoluteTolerance(1e-14);
    solver.setRelativeTolerance(1e-14);
    solver.setMaxStep(interval(1) / 4);
    ICoordinateSection section(3, 2, interval(9));
    IPoincareMap pm(solver, section, poincare::PlusMinus);
    IVector c(2);
    c[0] = interval(0.965);
    c[1] = interval(0.027);

    // NEWTON
    const double tolerance = 1e-12;
    const int maxIterations = 100;
    IMatrix fullDP(3, 3);

    for (int iteration = 0; iteration < maxIterations; ++iteration) {
        C1HORect2Set set(onSection(c));

        interval returnTime;
        IMatrix flowDerivative(3, 3);

        const IVector Pc = pm(set, flowDerivative, returnTime);
        fullDP = pm.computeDP(Pc, flowDerivative, returnTime);

        const auto f0 = Pc[0] - c[0];
        const auto f1 = Pc[1] - c[1];

        if (double norm = std::hypot(f0.abs().rightBound(), f1.abs().rightBound());
            norm < tolerance) {
            break;
        }


        const auto d00 = (fullDP[0][0] - 1.0);
        const auto d01 = (fullDP[0][1]);
        const auto d10 = (fullDP[1][0]);
        const auto d11 = (fullDP[1][1] - 1.0);

        const auto det = d00 * d11 - d01 * d10;

        if (!std::isfinite(det.abs().rightBound()) || (det.contains(0.0))) {
            return 1;
        }

        const auto dx = (d11 * f0 - d01 * f1).mid() / det.mid();
        const auto dy = (d00 * f1 - d10 * f0).mid() / det.mid();

        c[0] = c[0] - dx;
        c[1] = c[1] - dy;

        if (iteration == maxIterations - 1) {
            return 2;
        }
    }
    c[0] = interval(c[0].mid());
    c[1] = interval(c[1].mid());
    std::cout << "c = " << c << std::endl;

    DMatrix A(2, 2);
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            A[i][j] = fullDP[i][j].mid().rightBound();
        }
    }
    DVector eigenReal(2), eigenImag(2);
    DMatrix vectorsReal(2, 2), vectorsImag(2, 2);

    alglib::computeEigenvaluesAndEigenvectors(A, eigenReal, eigenImag, vectorsReal, vectorsImag);

    if (eigenImag[0] != 0.0 || eigenImag[1] != 0.0) {
        return 3;
    }
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            if (vectorsImag[i][j] != 0.0) {
                return 4;
            }
        }
    }

    IMatrix C(2, 2);
    C[0][0] = C[0][1] = 1;
    if (std::abs(eigenReal[0]) > std::abs(eigenReal[1])) {
        C[1][0] = interval(vectorsReal[1][0]) / interval(vectorsReal[0][0]);
        C[1][1] = interval(vectorsReal[1][1]) / interval(vectorsReal[0][1]);
    } else {
        C[1][1] = interval(vectorsReal[1][0]) / interval(vectorsReal[0][0]);
        C[1][0] = interval(vectorsReal[1][1]) / interval(vectorsReal[0][1]);
    }
    std::cout << "C = " << C << std::endl;
    const auto detC = C[0][0] * C[1][1] - C[0][1] * C[1][0];
    IMatrix Ci(2, 2);
    Ci[0][0] = C[1][1] / detC;
    Ci[0][1] = -C[0][1] / detC;
    Ci[1][0] = -C[1][0] / detC;
    Ci[1][1] = C[0][0] / detC;
    const interval r = interval(1) / 100000000;

    IVector B(2);
    B[0] = B[1] = interval(-1, 1);
    const IVector X = c + C * (r * B);
    C0HOTripletonSet centerSet(onSection(c));
    interval centerTime;
    const IVector Pc = pm(centerSet, centerTime);
    const IVector g0 = (interval(1) / r) * (Ci * (pi_xy(Pc) - c));
    C1HORect2Set set(onSection(X));
    interval returnTime;
    IMatrix flowDerivative(3, 3);
    const IVector PX = pm(set, flowDerivative, returnTime);
    const interval finalNormalSpeed = vf(PX)[2];
    fullDP = pm.computeDP(PX, flowDerivative, returnTime);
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

    const bool exit = (imageLeft[0].rightBound() < -1. && imageRight[0].leftBound() > 1.) || (
                          imageLeft[0].leftBound() > 1. && imageRight[0].rightBound() < -1.);
    const bool entryAvoided = imageBox[1].leftBound() > -1. && imageBox[1].rightBound() < 1.;
    const bool covering = exit && entryAvoided;
    std::cout << "left: " << imageLeft << std::endl;
    std::cout << "right: " << imageRight << std::endl;
    std::cout << "box: " << imageBox << std::endl;
    std::cout << "Self-covering: " << (covering ? "satisfied" : "unsatisfied") << std::endl;
    IMatrix M(2, 2);
    M[0][0] = sqr(D[0][0]) - sqr(D[1][0]) - 1;
    M[0][1] = D[0][0] * D[0][1] - D[1][0] * D[1][1];
    M[1][0] = M[0][1];
    M[1][1] = sqr(D[0][1]) - sqr(D[1][1]) + 1;
    const interval epsilon = interval(1) / 2;
    const interval firstMinor = M[0][0] - epsilon;
    const interval secondMinor = firstMinor * (M[1][1] - epsilon) - sqr(M[0][1]);
    const bool cones = firstMinor.leftBound() > 0. && secondMinor.leftBound() > 0.;
    std::cout << "Cone condition: " << (cones ? "satisfied" : "unsatisfied") << std::endl;
}
