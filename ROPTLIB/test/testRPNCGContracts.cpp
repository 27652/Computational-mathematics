/* Regression tests for the manifold/solver boundary, independent of SPCA. */
#include <cstring>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include "Manifolds/Manifold.h"
#include "Manifolds/Stiefel.h"
#include "Others/randgen.h"
#include "Solvers/RPNCG.h"

using namespace ROPTLIB;

namespace {

void Require(bool condition, const char *message)
{
    if (!condition) throw std::runtime_error(message);
}

template<class Exception, class Function>
void RequireThrows(Function function, const char *message)
{
    try { function(); }
    catch (const Exception &) { return; }
    throw std::runtime_error(message);
}

void RequireNear(const Vector &actual, const Vector &expected, realdp tolerance,
    const char *message)
{
    const realdp error = (actual - expected).Fnorm();
    Require(std::isfinite(error) && error <= tolerance * (1 + expected.Fnorm()), message);
}

/* A test-only plane {(a,b,0)}; intentionally no curvature override. */
class TestPlane : public Manifold {
public:
    TestPlane()
    {
        HasHHR = false;
        IsIntrApproach = false;
        name.assign("TestPlane");
        IntrinsicDim = 2;
        ExtrinsicDim = 3;
        EMPTYINTR = Vector(2);
        EMPTYEXTR = Vector(3);
        EMPTYNORINTR = Vector(1);
    }

    Variable RandominManifold(void) const override
    {
        Variable x(3);
        x.RandGaussian();
        x[2] = 0;
        return x;
    }

    Vector &ExtrProjection(const Variable &x, const Vector &eta, Vector *result) const override
    {
        *result = eta;
        result->ObtainWritePartialData()[2] = 0;
        return *result;
    }

    Vector &ObtainNorVerIntr(const Variable &x, const Vector &eta, Vector *result) const override
    {
        result->ObtainWriteEntireData()[0] = eta[2];
        return *result;
    }

    Vector &ObtainNorVerExtr(const Variable &x, const Vector &eta, Vector *result) const override
    {
        result->SetToZeros();
        result->ObtainWritePartialData()[2] = eta[0];
        return *result;
    }

    Vector &EucGradToGrad(const Variable &x, const Vector &eta, const Problem *prob,
        Vector *result) const override
    {
        return ExtrProjection(x, eta, result);
    }

    Vector &EucHvToHv(const Variable &x, const Vector &eta, const Vector &Hv,
        const Problem *prob, Vector *result) const override
    {
        return ExtrProjection(x, Hv, result);
    }
};

/* Flatness must be provided explicitly, not inferred by the base class. */
class FlatTestPlane : public TestPlane {
public:
    mutable integer curvatureCalls = 0;

    Vector &WeingartenExtr(const Variable &x, const Vector &eta, const Vector &normal,
        Vector *result) const override
    {
        ++curvatureCalls;
        result->SetToZeros();
        return *result;
    }
};

class QuadraticProblem : public Problem {
public:
    mutable integer hessianCalls = 0;

    realdp f(const Variable &x) const override { return 0.5 * x.DotProduct(x); }

    Vector &EucGrad(const Variable &x, Vector *result) const override
    {
        *result = x;
        return *result;
    }

    Vector &EucHessianEta(const Variable &x, const Vector &eta, Vector *result) const override
    {
        ++hessianCalls;
        *result = eta;
        return *result;
    }
};

void TestStiefelCurvature(integer n, integer p)
{
    Stiefel manifold(n, p);
    manifold.ChooseParamsSet4();
    const Variable x = manifold.RandominManifold();
    Vector multiplier = manifold.GetEMPTYNORINTR();
    multiplier.RandGaussian();
    Vector normal = manifold.GetEMPTYEXTR();
    manifold.ObtainNorVerExtr(x, multiplier, &normal);
    Vector ambient = manifold.GetEMPTYEXTR();
    ambient.RandGaussian();
    Vector tangent = manifold.GetEMPTYEXTR();
    manifold.ExtrProjection(x, ambient, &tangent);

    const Manifold &generic = manifold;
    for (integer test = 0; test < 2; ++test)
    {
        const Vector eta = test == 0 ? tangent : ambient;
        Vector curvature = manifold.GetEMPTYEXTR();
        generic.WeingartenExtr(x, eta, normal, &curvature);

        const Vector cross = eta.GetTranspose() * normal;
        const Vector first = eta * (x.GetTranspose() * normal);
        const Vector second = x * ((cross + cross.GetTranspose()) * 0.5);
        RequireNear(curvature, -1.0 * (first + second), 1e-13,
            "Stiefel curvature differs from the legacy ambient formula");

        Vector Hv = manifold.GetEMPTYEXTR();
        Hv.RandGaussian();
        const Vector oldBB = Hv + first + second;
        RequireNear(Hv - curvature, oldBB, 1e-13,
            "Hessian-minus-curvature has the wrong multiplier sign");

        // Differentiate the ambient polynomial P_X(N), without retraction.
        const realdp step = 1e-6;
        const Variable plus = x + step * eta, minus = x - step * eta;
        Vector projectedPlus = manifold.GetEMPTYEXTR();
        Vector projectedMinus = manifold.GetEMPTYEXTR();
        manifold.ExtrProjection(plus, normal, &projectedPlus);
        manifold.ExtrProjection(minus, normal, &projectedMinus);
        const Vector difference = (projectedPlus - projectedMinus) * (0.5 / step);
        RequireNear(curvature, difference, 1e-8,
            "Stiefel curvature fails the projection-derivative check");
    }

    // eta=x is purely normal: projecting either eta or the output loses -2N.
    Vector curvature = manifold.GetEMPTYEXTR();
    generic.WeingartenExtr(x, x, normal, &curvature);
    RequireNear(curvature, -2.0 * normal, 1e-13,
        "The non-tangent ambient extension was projected away");
}

void TestUnsupportedManifold()
{
    TestPlane manifold;
    const Variable x = manifold.RandominManifold();
    Vector zero = manifold.GetEMPTYEXTR(), result = manifold.GetEMPTYEXTR();
    zero.SetToZeros();
    RequireThrows<std::logic_error>([&]() {
        manifold.WeingartenExtr(x, zero, zero, &result);
    }, "Missing curvature silently returned a result");

    QuadraticProblem problem;
    problem.SetDomain(&manifold);
    RequireThrows<std::logic_error>([&]() {
        RPNCG solver(&problem, &x);
    }, "RPNCG accepted a manifold without curvature support");

    Stiefel intrinsic(5, 2);
    intrinsic.ChooseParamsSet3();
    const Variable stiefelX = intrinsic.RandominManifold();
    problem.SetDomain(&intrinsic);
    RequireThrows<std::invalid_argument>([&]() {
        RPNCG solver(&problem, &stiefelX);
    }, "RPNCG accepted intrinsic coordinates");
}

void TestGenericProblemAndParameters()
{
    FlatTestPlane manifold;
    QuadraticProblem problem;
    problem.SetDomain(&manifold);
    const Variable x = manifold.RandominManifold();
    RPNCG solver(&problem, &x);
    solver.Verbose = NOOUTPUT;

    RequireThrows<std::invalid_argument>([&]() { solver.Run(); },
        "RPNCG did not require an explicit initial proximal step");
    const realdp invalidSteps[] = {0, -1, std::numeric_limits<realdp>::infinity(),
        std::numeric_limits<realdp>::quiet_NaN()};
    for (size_t k = 0; k < sizeof(invalidSteps) / sizeof(invalidSteps[0]); ++k)
    {
        solver.InitialProxStep = invalidSteps[k];
        RequireThrows<std::invalid_argument>([&]() { solver.Run(); },
            "RPNCG accepted a nonpositive or nonfinite initial step");
    }

    PARAMSMAP params;
    params["InitialProxStep"] = 0.5;
    params["SMlambda"] = 0.3;
    params["SMnu"] = 0.95;
    params["SMtol"] = 1e-12;
    params["SMCGtol"] = 0.05;
    params["SMeta1"] = 0.1;
    params["SMeta2"] = 0.8;
    params["SMgamma1"] = 2;
    params["SMgamma2"] = 4;
    params["SMbeta"] = 0.2;
    params["SMmaxiter"] = 50;
    params["SMCGmaxiter"] = 12;
    params["SMwindow"] = 3;
    solver.SetParams(params);
    Require(solver.InitialProxStep == 0.5 && solver.SMlambda == 0.3 &&
        solver.SMnu == 0.95 && solver.SMtol == 1e-12 && solver.SMCGtol == 0.05 &&
        solver.SMeta1 == 0.1 && solver.SMeta2 == 0.8 && solver.SMgamma1 == 2 &&
        solver.SMgamma2 == 4 && solver.SMbeta == 0.2 && solver.SMmaxiter == 50 &&
        solver.SMCGmaxiter == 12 && solver.SMwindow == 3,
        "SetParams did not forward the initial step and SSN settings");
    solver.CheckParams();
    solver.SMwindow = 0;
    RequireThrows<std::invalid_argument>([&]() { solver.CheckParams(); },
        "CheckParams accepted an empty SSN history window");
    solver.SMwindow = 3;

    Require(std::isfinite(solver.ProxResidual(x, 0.5)),
        "Generic proximal residual must be finite");
    solver.Max_Iteration = 100;
    solver.Tolerance = 1e-12;
    solver.Run();
    const Variable optimum = solver.GetXopt();
    Require(optimum.Fnorm() < 1e-10 && optimum[2] == 0,
        "Generic non-SPCA quadratic failed to converge on the test plane");
    Require(problem.hessianCalls > 0 && manifold.curvatureCalls > 1,
        "The generic solver bypassed the Hessian or curvature interface");
    const realdp residual = solver.ProxResidual(optimum, 0.5);
    Require(std::isfinite(residual) && residual < 1e-10,
        "Generic proximal residual is invalid");
}

} // namespace

int main()
{
    try
    {
        genrandseed(23);
        TestStiefelCurvature(5, 1);
        TestStiefelCurvature(7, 3);
        TestUnsupportedManifold();
        TestGenericProblemAndParameters();
        std::cout << "RPNCG interface contracts: PASS" << std::endl;
        return 0;
    }
    catch (const std::exception &error)
    {
        std::cerr << "RPNCG interface contracts: FAIL: " << error.what() << std::endl;
        return 1;
    }
}
