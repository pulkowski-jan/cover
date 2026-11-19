// Hastings-Powell: the middle candidate from Figure 6 of the supplied poster.
// A standalone CAPD proof by a SELF-COVERING RELATION and a CONE CONDITION.
// No interval-Newton or Krawczyk test is used or needed by this program.
// Exit status 0 means every required interval inequality was verified.
//
// READING GUIDE
// -------------
// 1. Define the ODE and its first downward return to z=9.
// 2. Put a small parallelogram N around a numerical candidate on that section.
// 3. Integrate the center and the WHOLE set, including variational equations.
// 4. Compute a uniform interval enclosure D of the return-map derivative.
// 5. Use the mean-value form g(W) subset [g(0)] + D*W for three image bounds.
// 6. Check those bounds imply a covering homotopy for ALL homotopy parameters.
// 7. Check the uniform quadratic cone condition using Sylvester's criterion.
// 8. Report the existence/uniqueness conclusion.
//
// NOTATION (all indices in the C++ arrays start at 0)
// ------------------------------------------------
// phi(t,p)  = ODE flow; f = its vector field; tau(p) = first return time.
// P         = (x,y) coordinates of phi(tau(p),(p_x,p_y,9)).
// c         = fixed approximate section point, not assumed to be periodic.
// B         = [-1,1]^2, with coordinates w=(u,s).
// C         = exact rational change of basis; Ci encloses its exact inverse.
// r         = 10^(-8); N = c + r*C*B is the physical section parallelogram.
// X         = axis-parallel interval enclosure of N, used by the integrator.
// g         = normalized map C^(-1)*(P(c+r*C*w)-c)/r.
// g0        = an interval vector CONTAINING the exact value g(0).
// D         = an interval matrix CONTAINING every derivative Dg(w), w in B.
// Q(v)      = v_u^2-v_s^2, or the matrix diag(1,-1).
// M         = a symmetric interval enclosure of A^T*Q*A-Q for every A in D.
//
// CAPD interval objects represent sets of real numbers. For example,
// I.rightBound()<-1 proves that EVERY real number in I is less than -1.
// Matrix/vector products below use outward-rounded interval arithmetic.

#include "capd/capdlib.h"
#include <iomanip>
#include <iostream>
#include <stdexcept>

#ifdef __FAST_MATH__
#error "Fast-math is incompatible with this interval proof."
#endif

using namespace capd;

namespace {
void require(bool condition, const char* message) {
  // Failed validation means "not verified", never a mathematical conclusion
  // that the orbit does not exist. The exception produces a nonzero exit code.
  if (!condition) throw std::runtime_error(message);
}

IVector onSection(const IVector& u) {
  // Embed a 2D section point/box into 3D phase space. The third coordinate is
  // the singleton interval [9,9], so the whole initial set is on the section.
  IVector x(3);
  x[0] = u[0];
  x[1] = u[1];
  x[2] = interval(9);
  return x;
}

IVector xy(const IVector& x) {
  // Project a 3D return enclosure to the two free coordinates of z=9.
  IVector u(2);
  u[0] = x[0];
  u[1] = x[1];
  return u;
}
} // namespace

int main() {
  int exitCode = 0;
  std::cout << std::setprecision(17);
  try {
    // Integer constants and interval divisions enclose the exact rational
    // coefficients a2=1/10, d1=2/5, d2=1/100 appearing in the poster.
    IMap vf(
        "var:x,y,z;fun:"
        "x*(1-x)-5*x*y/(1+3*x),"
        "5*x*y/(1+3*x)-y*z/(10*(1+2*y))-2*y/5,"
        "y*z/(10*(1+2*y))-z/100;");

    // Taylor order 30 and the tolerances control the validated integrator's
    // work. A tolerance alone is not an error certificate: CAPD must enclose
    // truncation/rounding errors and succeed on the entire initial set.
    IOdeSolver solver(vf, 30);
    solver.setAbsoluteTolerance(1e-14);
    solver.setRelativeTolerance(1e-14);
    solver.setMaxStep(interval(1)/4);
    // (dimension, coordinate index, section value): index 2 means z.
    // PlusMinus chooses crossings of z-9 from positive to negative. Starting
    // on the section, the return routine leaves it before finding the return;
    // it does not count the starting point as a period-zero orbit.
    ICoordinateSection section(3, 2, interval(9));
    IPoincareMap pm(solver, section, poincare::PlusMinus);

    // Exact definition of the h-set in section coordinates:
    //     N = c + r*C*B,   B=[-1,1]^2,   r=1/100000000,
    //     C = [  1       1    ],
    //         [ -153/200 -7/1000 ].
    // Coordinate 0 is unstable/exit; coordinate 1 is stable/entry.
    // The center consists of the exact binary numbers below. No assumption
    // that it is already a fixed point enters the proof.
    // C's first column approximately follows the expanding eigenvector;
    // its second approximately follows the contracting eigenvector.
    // Their accuracy is only a design choice: the later interval tests prove
    // the result for this explicit C, without trusting numerical eigenvectors.
    IVector c(2), B(2);
    c[0] = interval(0.9724570397050595);
    c[1] = interval(0.02091052012468872);
    B[0] = B[1] = interval(-1, 1);
    const interval r = interval(1)/100000000;

    IMatrix C(2, 2), Ci(2, 2);
    C[0][0] = C[0][1] = interval(1);
    C[1][0] = -interval(153)/200;
    C[1][1] = -interval(7)/1000;

    // C is one exact rational matrix (not an uncertain coordinate system).
    // det(C)=379/500, and its exact inverse is enclosed as follows.
    const interval detC = interval(379)/500;
    require(detC.leftBound() > 0., "The coordinate matrix is singular.");
    Ci[0][0] = -interval(7)/758;
    Ci[0][1] = -interval(1000)/758;
    Ci[1][0] = interval(765)/758;
    Ci[1][1] = interval(1000)/758;

    // X is an axis-parallel interval enclosure of the full parallelogram N.
    // Validating over X also covers every line segment inside N.
    // Interval matrix multiplication forgets correlations between x and y,
    // so X is a rectangle somewhat larger than N. This enlarges bounds but
    // is safe: all initial points needed by the proof are still enclosed.
    const IVector X = c + C*(r*B);
    require(X[0].leftBound() > 0. && X[1].leftBound() > 0.,
            "The initial set is not positive.");
    const interval initialNormalSpeed = vf(onSection(X))[2];
    // The normal vector to z=9 is e_z. Thus f_z is the normal speed, and
    // a strictly negative upper endpoint proves uniform transversality.
    require(initialNormalSpeed.rightBound() < 0.,
            "Initial crossing is not uniformly downward.");

    // The normalized return map is
    //     g(w) = C^{-1} (P(c+r*C*w)-c) / r.
    // First enclose its value at w=0.
    // A separate center integration is useful: directly subtracting c from
    // the propagated full box would lose the center/linear-part separation.
    C0HOTripletonSet centerSet(onSection(c));
    interval centerTime;
    const IVector Pc = pm(centerSet, centerTime);
    const IVector g0 = (interval(1)/r)*(Ci*(xy(Pc)-c));
    // Even if the numerical candidate is extremely accurate, keep the entire
    // interval g0: neither P(c)=c nor g(0)=0 has been assumed or established.

    // Rigorous C1 integration over all of X x {9}.
    // CAPD propagates the ODE together with V'=Df(phi)*V, V(0)=I, enclosing
    // the solution and its derivative for EVERY starting point in X x {9}.
    // This is one set integration, not a grid of independently sampled points.
    C1HORect2Set set(onSection(X));
    interval returnTime;
    IMatrix flowDerivative(3, 3);
    const IVector PX = pm(set, flowDerivative, returnTime);
    require(returnTime.leftBound() > 0., "Return time is not positive.");
    const interval finalNormalSpeed = vf(PX)[2];
    require(finalNormalSpeed.rightBound() < 0.,
            "Final crossing is not uniformly downward.");

    // Correct the FLOW derivative for the variable hitting time, then take
    // the x,y block. Using flowDerivative directly would be incorrect.
    //
    // WHY A RETURN-TIME CORRECTION IS NEEDED
    // Different initial points generally hit z=9 at different times tau(p).
    // Differentiating phi(tau(p),p) gives D_p phi + f(P(p))*D tau(p).
    // Differentiating its section equation e_z^T phi(tau(p),p)=9 gives
    //
    //     D tau(p) = - e_z^T D_p phi / f_z(P(p)).
    //
    // Hence the full 3D return derivative is
    //     (I - f(P(p))*e_z^T/f_z(P(p))) * D_p phi.
    // computeDP encloses this expression. Its first two rows/columns give
    // the derivative of the 2D section map P in the free (x,y) variables.
    const IMatrix fullDP = pm.computeDP(PX, flowDerivative, returnTime);
    IMatrix DP(2, 2);
    for (int i=0; i<2; ++i)
      for (int j=0; j<2; ++j)
        DP[i][j] = fullDP[i][j];

    // D encloses Dg(w) for all w in B, as well as every averaged derivative
    // along a line segment in B, because an interval matrix is convex.
    // By the chain rule, Dg(w)=(1/r)*C^(-1)*DP(c+r*C*w)*(r*C).
    // The two scalar factors r cancel, leaving C^(-1)*DP*C.
    const IMatrix D = Ci*DP*C;

    // COVERING: the mean-value formula g(w) in g0 + D*w gives rigorous
    // enclosures on both exit faces and on the whole stable coordinate.
    //
    // HOW THE MEAN-VALUE FORM IS CALCULATED
    // ------------------------------------
    // For one exact w in B, the fundamental theorem of calculus gives
    //
    //   g(w) = g(0) + A_w*w,
    //   A_w  = integral_0^1 Dg(theta*w) dtheta.
    //
    // Since theta*w stays in the convex box B, every integrand belongs to D.
    // Each entry of A_w is an average of numbers in the corresponding entry
    // interval of D, and therefore A_w belongs to the SAME interval matrix D.
    // Consequently, for ANY interval subbox W of B,
    //
    //   {g(w): w in W} subset g0 + D*W.
    //
    // No numerical quadrature of this integral is needed. There is also no
    // claim of one common intermediate point with A_w=Dg(that point), which
    // would in general be an invalid vector-valued mean-value argument.
    // Although A_w and w are correlated, treating them independently in D*W
    // only enlarges the enclosure. The formula is valid also when 0 is not
    // in W, since the derivative was bounded on all of B along [0,w].
    //
    // For D=(d_ij), the three scalar bounds used below are explicitly
    //
    //   left_u  = g0[0] - D[0][0] + D[0][1]*[-1,1],
    //   right_u = g0[0] + D[0][0] + D[0][1]*[-1,1],
    //   all_s   = g0[1] + D[1][0]*[-1,1] + D[1][1]*[-1,1].
    //
    // The vector formulas implement these scalar formulas and also compute
    // the other coordinate. Only the components needed for covering are
    // tested. The edge images do not require additional ODE integrations.
    IVector left(2), right(2);
    left[0] = interval(-1); left[1] = interval(-1, 1);
    right[0] = interval(1); right[1] = interval(-1, 1);
    const IVector imageLeft = g0 + D*left;
    const IVector imageRight = g0 + D*right;
    const IVector imageBox = g0 + D*B;

    const bool exitLeft = imageLeft[0].rightBound() < -1.;
    const bool exitRight = imageRight[0].leftBound() > 1.;
    const bool entryAvoided = imageBox[1].leftBound() > -1.
                          && imageBox[1].rightBound() < 1.;
    const bool covering = exitLeft && exitRight && entryAvoided;

    // HOW THESE THREE TESTS VERIFY THE ENTIRE HOMOTOPY
    // ------------------------------------------------
    // Use alpha for the homotopy parameter, to distinguish it from ODE time:
    //
    //   h_alpha(u,s) = ((1-alpha)*g_u(u,s)+2*alpha*u,
    //                   (1-alpha)*g_s(u,s)),    alpha in [0,1].
    //
    // (H0) h_0=g, and h is continuous because the validated return map is C1.
    //
    // (H1) EXIT AVOIDANCE: on u=-1, exitLeft proves g_u(-1,s)<-1.
    //      Thus h_alpha,u(-1,s) is a convex combination of a number <-1
    //      and -2. It is <-1 for EVERY alpha, including both endpoints.
    //      Similarly, exitRight proves h_alpha,u(1,s)>1 for EVERY alpha.
    //      Therefore h([0,1], {-1,1} x [-1,1]) is disjoint from B.
    //
    // (H2) ENTRY AVOIDANCE: entryAvoided proves -1<g_s(u,s)<1 on ALL B.
    //      Multiplication by 1-alpha in [0,1] keeps it strictly in (-1,1).
    //      Therefore h([0,1],B) misses [-1,1] x {-1,1}.
    //      Bounding only the images of the top/bottom edges would not be
    //      enough for this defining covering condition; we bound all of B.
    //
    // (H3) TERMINAL MAP AND DEGREE: h_1(u,s)=(2u,0). Its unstable map
    //      a(u)=2u takes the boundary {-1,1} outside [-1,1], has its only
    //      zero at u=0, and has positive derivative. Its degree is +1.
    //
    // These arguments cover the continuum alpha in [0,1] analytically.
    // There is no mesh of homotopy parameters and no unchecked gap between
    // samples. The three Boolean tests above are the complete numerical
    // part of this specific explicit self-covering homotopy.
    // The covering theorem for the one-link cycle N --P--> N then yields
    // a fixed point in int(N). Cones are not needed for this existence step.

    // CONES: Q=diag(1,-1). Enclose M=A^T*Q*A-Q for EVERY A in D.
    // The symmetric formula below preserves symmetry explicitly.
    // For A=[[a,b],[c,d]], this exact symmetric matrix is
    //     [[a*a-c*c-1, a*b-c*d], [a*b-c*d, b*b-d*d+1]].
    // Evaluating this polynomial on the entry intervals of D encloses its
    // value for every possible A. sqr(I) encloses the true squares of points
    // of I, including a zero lower bound when I crosses zero.
    IMatrix M(2, 2);
    M[0][0] = sqr(D[0][0]) - sqr(D[1][0]) - 1;
    M[0][1] = D[0][0]*D[0][1] - D[1][0]*D[1][1];
    M[1][0] = M[0][1];
    M[1][1] = sqr(D[0][1]) - sqr(D[1][1]) + 1;

    // A quantitative margin: certify M - (1/2)*I positive definite
    // by Sylvester's criterion, with outward-rounded interval minors.
    // For a real symmetric 2x2 matrix S, positivity is equivalent to
    // S[0][0]>0 and det(S)>0. We enclose these two quantities uniformly
    // for S=A^T*Q*A-Q-(1/2)*I and test their LOWER interval endpoints.
    // The positive-definite order here is an inequality of quadratic forms,
    // not entrywise positivity (off-diagonal entries may have either sign).
    const interval epsilon = interval(1)/2;
    const interval firstMinor = M[0][0]-epsilon;
    const interval secondMinor = firstMinor*(M[1][1]-epsilon)-sqr(M[0][1]);
    const bool cones = firstMinor.leftBound() > 0.
                    && secondMinor.leftBound() > 0.;

    std::cout << "Hastings-Powell: self-covering and cones; z=9, z'<0\n"
              << "c = " << c << "\n"
              << "r = " << r << "\n"
              << "C = " << C << "\n"
              << "enclosing box X = " << X << "\n"
              << "g(0) = " << g0 << "\n"
              << "Dg(B) subset D = " << D << "\n"
              << "g_u(left exit face) = " << imageLeft[0] << "\n"
              << "g_u(right exit face) = " << imageRight[0] << "\n"
              << "g_s(B) = " << imageBox[1] << "\n"
              << "A^T Q A - Q subset M = " << M << "\n"
              << "epsilon = " << epsilon << "\n"
              << "first minor of M-epsilon*I = " << firstMinor << "\n"
              << "second minor of M-epsilon*I = " << secondMinor << "\n"
              << "return time over X = " << returnTime << "\n"
              << "initial z' = " << initialNormalSpeed << "\n"
              << "final z' = " << finalNormalSpeed << "\n";

    require(covering, "Self-covering inequalities failed.");
    // The exact numerical evidence for H1/H2 has been printed above;
    // H0/H3 and the all-alpha implications are the elementary arguments
    // documented next to the three Boolean checks.
    std::cout << "VERIFIED: N P-covers N with unstable dimension 1 and degree +1.\n"
              << "VERIFIED: a fixed point of P exists in the interior of N.\n";

    require(cones, "Uniform cone condition failed.");
    // For distinct v,w in B, their averaged derivative belongs to D. Thus
    // Q(g(v)-g(w))-Q(v-w) > (1/2)*||v-w||_2^2 > 0.
    // Two fixed points would contradict this inequality. At the fixed point,
    // the same strict Lyapunov inequality, with inertia(Q)=(1,1), certifies
    // a hyperbolic saddle (one stable and one unstable direction).
    // More explicitly, use
    //   A_vw = integral_0^1 Dg(w+theta*(v-w)) dtheta in D,
    // so g(v)-g(w)=A_vw*(v-w). The cone test for EVERY A in D gives
    // the two-point inequality, not just an infinitesimal inequality at c.
    // If v,w were distinct fixed points, its left side would be zero.
    // Positive return time and nonzero normal speed make the resulting
    // flow solution nonconstant. Positivity follows from the invariant
    // positive octant (each ODE component has its own coordinate as a factor).
    std::cout << "VERIFIED: A^T Q A - Q > (1/2) I for every A in D.\n"
              << "VERIFIED: the fixed point in N is unique and a hyperbolic saddle.\n"
              << "VERIFIED: its trajectory is a nonconstant positive periodic orbit.\n";
    std::cout.flush();
  } catch (const std::exception& e) {
    exitCode = 1;
    std::cerr << "NOT VERIFIED: " << e.what() << "\n";
  } catch (...) {
    exitCode = 2;
    std::cerr << "NOT VERIFIED: unknown exception.\n";
  }
  return exitCode;
}
