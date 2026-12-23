/* C++ translation of the MATLAB RPN-CG reference implementation. */
#include "Solvers/RPNCG.h"
#include <cmath>
#include <algorithm>
#include <limits>
#include <stdexcept>

/*Define the namespace*/
namespace ROPTLIB{

    // helper for MATLAB/Fortran column-major linear indexing.
    static inline integer cmidx(integer row, integer col, integer nrows)
    {
        return row + col * nrows;
    }

    // gather v(ids) using 0-based linear indices. This replaces the old
    // std::vector<realdp> gather().
    static Vector GatherVector(const Vector &v, const std::vector<integer> &ids)
    {
        Vector out(static_cast<integer>(ids.size()));
        const realdp *vptr = v.ObtainReadData();
        realdp *outptr = out.ObtainWriteEntireData();

        for (integer k = 0; k < static_cast<integer>(ids.size()); ++k)
            outptr[k] = vptr[ids[k]];

        return out;
    }

    static Vector MakeScalarWeight(realdp value)
    {
        Vector weight(1);
        weight.ObtainWriteEntireData()[0] = value;
        return weight;
    }

    static Vector ProxAt(const Vector &B, const Vector &weight, const Problem *prob)
    {
        Vector result(B);
        prob->ProxW(B, weight, &result);
        return result;
    }

    static Vector JacobianAt(const Vector &B, const Vector &eta, const Vector &weight,
        const Problem *prob)
    {
        Vector result(eta);
        prob->CalJW(B, eta, weight, &result);
        return result;
    }

    // Restrict the manifold's normal-space basis to the active entries.
    static Vector BuildBbar(const Manifold *manifold, const Variable &x,
        const std::vector<integer> &id1);

    RPNCG::~RPNCG() = default;

    void RPNCG::UpdateData()
    {
        /* No quasi-Newton state to update. */
    };

    void RPNCG::PrintInfo()
    {
        SolversNSM::PrintInfo();
    };

    void RPNCG::PrintFinalInfo()
    {
        printf("Iter:%d,f:%.10e,ndir:%.3e,err:%.3e,time:%.3e,nf:%d,ng:%d,nH:%d,nR:%d,SSN:%d,tCG:%d\n",
            iter, f1, ndir1, lastError, ComTime, nf, ng, nH, nR, totalSSN, totalTCG);
    };

    void RPNCG::SetDefaultParams()
    {
        SolversNSM::SetDefaultParams();
        tau = 1e2;
        rho1 = 1e-3;
        rho2 = 0.5;
        w1 = 1.1;
        w2 = 0.9;
        gamma = 0.01;
        vartheta = 0.01;
        theta = 0.5;
        kappa = 0.1;
        Max_Inner_Iter = 0;
        InitialProxStep = std::numeric_limits<realdp>::quiet_NaN();
        SMlambda = 0.2;
        SMnu = 0.99;
        SMtol = 1e-11;
        SMCGtol = 0.1;
        SMeta1 = 0.2;
        SMeta2 = 0.75;
        SMgamma1 = 3.0;
        SMgamma2 = 5.0;
        SMbeta = 0.1;
        SMmaxiter = 1000;
        SMCGmaxiter = 30;
        SMwindow = 5;
        max_innit = 0;
        totalSSN = totalTCG = 0;
        lastError = std::numeric_limits<realdp>::infinity();
        SolverName.assign("RPNCG");
    };

    RPNCG::RPNCG(const Problem *prob, const Variable *initialx)
    {
        Initialization(prob, initialx);
    };

    void RPNCG::SetProbX(const Problem *prob, const Variable *initialx)
    {
        SolversNSM::SetProbX(prob, initialx);
        prob->SetUseGrad(true);
        prob->SetUseHess(true);
        if (Mani->GetIsIntrinsic())
            throw std::invalid_argument("RPNCG requires extrinsic coordinates");
        Vector zero = Mani->GetEMPTYEXTR(), curvature = Mani->GetEMPTYEXTR();
        zero.SetToZeros();
        Mani->WeingartenExtr(*initialx, zero, zero, &curvature);
    };

    void RPNCG::SetParams(PARAMSMAP params)
    {
        SolversNSM::SetParams(params);
        for (PARAMSMAP::const_iterator it = params.begin(); it != params.end(); ++it)
        {
            const std::string &key = it->first;
            const realdp value = it->second;
            if (key == "tau") tau = value;
            else if (key == "gamma") gamma = value;
            else if (key == "vartheta") vartheta = value;
            else if (key == "rho1") rho1 = value;
            else if (key == "rho2") rho2 = value;
            else if (key == "w1") w1 = value;
            else if (key == "w2") w2 = value;
            else if (key == "theta") theta = value;
            else if (key == "kappa") kappa = value;
            else if (key == "Max_Inner_Iter") Max_Inner_Iter = static_cast<integer>(value);
            else if (key == "InitialProxStep") InitialProxStep = value;
            else if (key == "SMlambda") SMlambda = value;
            else if (key == "SMnu") SMnu = value;
            else if (key == "SMtol") SMtol = value;
            else if (key == "SMCGtol") SMCGtol = value;
            else if (key == "SMeta1") SMeta1 = value;
            else if (key == "SMeta2") SMeta2 = value;
            else if (key == "SMgamma1") SMgamma1 = value;
            else if (key == "SMgamma2") SMgamma2 = value;
            else if (key == "SMbeta") SMbeta = value;
            else if (key == "SMmaxiter") SMmaxiter = static_cast<integer>(value);
            else if (key == "SMCGmaxiter") SMCGmaxiter = static_cast<integer>(value);
            else if (key == "SMwindow") SMwindow = static_cast<integer>(value);
        }
    };

    void RPNCG::CheckParams(void)
    {
        SolversNSM::CheckParams();
        if (!(tau > 0 && gamma > 0 && vartheta > 0 && rho1 > 0 && rho1 < 1 &&
            rho2 > 0 && rho2 < 1 && w1 > 1 && w2 > 0 && w2 < 1 &&
            theta > 0 && kappa > 0 && kappa < 1 && Max_Inner_Iter >= 0 &&
            std::isfinite(InitialProxStep) && InitialProxStep > 0 &&
            std::isfinite(SMlambda) && SMlambda > 0 &&
            std::isfinite(SMnu) && SMnu > 0 && SMnu < 1 &&
            std::isfinite(SMtol) && SMtol > 0 &&
            std::isfinite(SMCGtol) && SMCGtol > 0 &&
            std::isfinite(SMeta1) && SMeta1 > 0 &&
            std::isfinite(SMeta2) && SMeta2 >= SMeta1 &&
            std::isfinite(SMgamma1) && SMgamma1 > 0 &&
            std::isfinite(SMgamma2) && SMgamma2 > 0 &&
            std::isfinite(SMbeta) && SMbeta > 0 &&
            SMmaxiter > 0 && SMCGmaxiter > 0 && SMwindow > 0 &&
            Tolerance > 0 && Max_Iteration > 0 && OutputGap > 0))
        throw std::invalid_argument("Invalid RPNCG parameters");
        printf("RPNCG: tau:%g gamma:%g vartheta:%g rho1:%g rho2:%g w1:%g w2:%g theta:%g kappa:%g Max_Inner_Iter:%d\n",
            tau, gamma, vartheta, rho1, rho2, w1, w2, theta, kappa, Max_Inner_Iter);
        printf("InitialProxStep:%g SMlambda:%g SMnu:%g SMtol:%g SMCGtol:%g SMmaxiter:%d SMCGmaxiter:%d SMwindow:%d\n",
            InitialProxStep, SMlambda, SMnu, SMtol, SMCGtol, SMmaxiter, SMCGmaxiter, SMwindow);
    };

    realdp RPNCG::ProxResidual(const Variable &x, realdp t) const
    {
        Variable y(x);
        Prob->f(y); /* prepare the gradient cache */
        Vector egf(y.Getrow(), y.Getcol()), D = Mani->GetEMPTYNORINTR();
        D.SetToZeros();
        Prob->EucGrad(y, &egf);
        integer inneriter = 0;
        Vector v = FindDir(y, egf, t, &D, 1e-24, &inneriter);
        return v.Fnorm() / t;
    };

    void RPNCG::Run(void)
    {
        if (!std::isfinite(InitialProxStep) || InitialProxStep <= 0)
            throw std::invalid_argument("RPNCG requires a positive finite InitialProxStep");
        SolversNSM::Run();
        nf = ng = nH = nR = nV = nVp = 0;
        totalSSN = totalTCG = lengthSeries = 0;
        realdp err = std::numeric_limits<realdp>::infinity();

        /* Cache g at the current iterate; each trial refreshes g2. */
        const realdp smooth1 = Prob->f(x1);
        realdp g1 = Prob->g(x1), g2 = g1;
        f1 = smooth1 + g1;
        nf++;
        f2 = f1;

        Vector egf(x1.Getrow(), x1.Getcol());
        Prob->EucGrad(x1, &egf);
        ng++;

        realdp t = InitialProxStep;
        realdp t0 = t;

        integer flag = 0;
        RPNCGTCGStatus status = RPNCG_EARLY1; // initialize before first status check

        const integer n = x1.Getrow();
        const integer r =x1.Getcol();

        Vector Dinitial = Mani->GetEMPTYNORINTR();
        Dinitial.SetToZeros();

        realdp nv = 1;
        realdp nu = 1;

        //inner tolence
        realdp innertol =
        std::max(static_cast<realdp>(1e-13),
            std::min(SMtol,
            static_cast<realdp>(1e-3) * std::sqrt(Tolerance) * t * t));

        iter = 0;
        ndir0 = 0;
        ndir1 = 1;

        Variable xold;
        Vector uold;
        realdp fold = f1;
        realdp nuold = 0;
        realdp nvold = 0;

        if (Verbose >= ITERRESULT)
        {
            funSeries.SetToZeros(); timeSeries.SetToZeros(); dirSeries.SetToZeros();
            funSeries[0] = f1; timeSeries[0] = 0; dirSeries[0] = 0;
            lengthSeries = 1;
        }
        auto evaluateTrial = [&]() {
            const realdp smooth2 = Prob->f(x2);
            g2 = Prob->g(x2);
            f2 = smooth2 + g2;
            nf++;
        };
        std::vector<integer> id1, id2;
        id1.reserve(x1.Getlength());
        id2.reserve(x1.Getlength());

        while ((err > Tolerance || iter < Min_Iteration) && iter < Max_Iteration &&
            static_cast<realdp>(getTickCount() - starttime) / CLK_PS <= TimeBound)
        {

            //innertol
            innertol = std::min(std::max(static_cast<realdp>(1e-30), nv * nv * static_cast<realdp>(1e-8)), innertol);

            if (status >= 4)
                innertol = std::min(std::max(static_cast<realdp>(1e-30), nv * nv * nv), innertol);

            integer ssn_iter = 0;
            //find dir - compute search direction using semi-smooth Newton-CG method
            Vector v = FindDir(
                x1, egf, t, &Dinitial, innertol, &ssn_iter
            );
            // nv = norm(v) - Frobenius norm of the search direction
            totalSSN += ssn_iter;
            nv = v.Fnorm();
            // SSN uses native normal coordinates; the quadratic model uses
            // the opposite (paper) sign for the normal multiplier.
            Vector Blambda = Mani->GetEMPTYEXTR();
            Mani->ObtainNorVerExtr(x1, Dinitial, &Blambda);
            Blambda.ScalarTimesThis(-1.0);
            const Vector xPlusV = x1 + v;

            const realdp *xData = x1.ObtainReadData();
            const realdp *xvData = xPlusV.ObtainReadData();

            id1.clear();
            id2.clear();

            for (integer k = 0; k < x1.Getlength(); ++k)
            {
                if (xvData[k] != 0 && std::abs(xData[k]) >= nv)
                    id1.push_back(k);
                else
                    id2.push_back(k);
            }

            const integer num1 = static_cast<integer>(id1.size()); // avoid undefined ToIntegerSize
            const integer num2 = static_cast<integer>(id2.size()); // avoid undefined ToIntegerSize

            max_innit = static_cast<integer>(std::lround(1.2 * num1));
            if (Max_Inner_Iter > 0) max_innit = std::min(max_innit, Max_Inner_Iter);

            // Solve the constrained quadratic subproblem; only active entries change.
            integer tcg_iter = 0;
            Vector w = tCG(x1, egf, v, nv, id1, id2, Blambda, t, g1,
                &tcg_iter, &status);
            totalTCG += tcg_iter;
            Vector u(v);
            realdp *uptr = u.ObtainWritePartialData();
            const realdp *wptr = w.ObtainReadData();
            for (integer i = 0; i < num1; ++i)
                uptr[id1[i]] += wptr[i];

            nu = u.Fnorm(); // MATLAB nu = norm(u, 'fro')

            //update t
            if ((static_cast<realdp>(4.0) + static_cast<realdp>(1.0) / t) * nu < nv || status == 0)
                t = std::max(t0, w2 * t);
            else if (status <= 4)
                t = w1 * t;

            if (Verbose >= ITERRESULT && ((iter + 1) % OutputGap == 0))
            {
                printf("iter:%d, ssn_iter:%d, inner_it:%d, status:%d, t:%e, tau:%e\n",
                    iter + 1, ssn_iter, tcg_iter, status, t, tau);
                printf("iter:%d, f:%e, nv:%e, nu:%e, nonzero:%d, zero:%d\n",
                    iter + 1, f1, nv, nu, num1, num2); // use defined counters
            }

            integer btiter = 0;

            if (status >= 5 || flag == 1)
            {
                flag = flag + 1;

                if (flag == 1)
                {
                    Mani->Retraction(x1, u, &x2);
                    nR++;
                    evaluateTrial();

                    xold = x1;
                    fold = f1;
                    uold = u;
                    nuold = nu;
                    nvold = nv;
                }
                else
                {
                    flag = 0;

                    Mani->Retraction(x1, u, &x2);
                    nR++;
                    evaluateTrial();

                    if (f2 > fold - rho1 * nvold * nvold)
                    {
                        realdp alpha = 1;
                        Vector au = uold*alpha;
                        Mani->Retraction(xold, au, &x2);
                        nR++;
                        evaluateTrial();

                        btiter = 0;
                        while (f2 > fold - rho1 * alpha * nuold * nuold && btiter < 3)
                        {
                            alpha *= rho2;
                            au = uold* alpha;
                            Mani->Retraction(xold, au, &x2);
                            nR++;
                            evaluateTrial();
                            btiter++;
                        }
                    }
                }
            }
            else
            {
                flag = 0;

                realdp alpha = 1;
                Vector au = u*alpha;
                Mani->Retraction(x1, au, &x2);
                nR++;
                evaluateTrial();

                btiter = 0;
                const realdp normDsquared = nu * nu;

                while (f2 > f1 - rho1 * alpha * normDsquared && btiter < 3)
                {
                    alpha *= rho2;
                    au = u* alpha;
                    Mani->Retraction(x1, au, &x2);
                    nR++;
                    evaluateTrial();
                    btiter++;
                }
            }

            Vector gf2(n, r);
            Prob->EucGrad(x2, &gf2);
            ng++;

            err = std::min(nv, nu);
            lastError = err;
            iter++;

            ndir1 = nv;
            if (ndir0 == 0)
                ndir0 = ndir1;

            if (std::isnan(f2) || std::isinf(f2))
            {
                printf("RPNCG stopped: new function value is NaN or Inf.\n");
                break;
            }

            if (Verbose >= ITERRESULT)
            {
                if (iter % OutputGap == 0)
                {
                    printf("iter:%d, f:%e, nv:%e, nu:%e, btiter:%d, time:%f, innertol:%e\n",
                        iter, f2, nv, nu, btiter,
                        static_cast<realdp>(getTickCount() - starttime) / CLK_PS,
                        innertol);
                }

            }

            if (Verbose >= ITERRESULT)
            {
                funSeries[iter] = f2;
                timeSeries[iter] = static_cast<realdp>(getTickCount() - starttime) / CLK_PS;
                dirSeries[iter] = nv;
                lengthSeries = iter + 1;
            }
            const bool userstop = StopPtr != nullptr &&
            StopPtr(x2, funSeries, lengthSeries, ndir1, ndir0, Prob, this);
            x1 = x2;
            f1 = f2;
            g1 = g2;
            egf = gf2;
            if (userstop) break;

        }

        ComTime = static_cast<realdp>(getTickCount() - starttime) / CLK_PS;
        if (Verbose >= FINALRESULT) PrintFinalInfo();

    }

    // Blambda is already converted to the paper's sign convention in Run().
    Vector RPNCG::ApplyBB(const Vector &y, const Variable &x, const Vector &Blambda)
    {
        Vector Hv = Mani->GetEMPTYEXTR(), Wv = Mani->GetEMPTYEXTR();
        Prob->EucHessianEta(x, y, &Hv); nH++;
        Mani->WeingartenExtr(x, y, Blambda, &Wv);
        return Hv - Wv;
    }

    // FindDir - semi-smooth Newton-CG method for finding search direction
    // Solve the tangent-space proximal subproblem for the direction v.

    Vector RPNCG::FindDir(
        const Variable &x,
        const Vector &egf,
        realdp t,
        Vector *Dinitial,
        realdp innertol,
        integer *inneriter
    ) const
    {
        if (t <= 0 || Dinitial == nullptr || inneriter == nullptr)
            throw std::invalid_argument("RPNCG::FindDir: invalid step size or output pointer");

        const realdp lambda0 = SMlambda, nu = SMnu, cg_tol = SMCGtol;
        const realdp eta1 = SMeta1, eta2 = SMeta2;
        const realdp gamma1 = SMgamma1, gamma2 = SMgamma2, beta = SMbeta;
        const integer max_newton = SMmaxiter, max_cg = SMCGmaxiter;

        const Vector weight = MakeScalarWeight(static_cast<realdp>(1.0) / t);
        Vector z(*Dinitial);
        auto makeB = [&](const Vector &multiplier) -> Vector {
            Vector normal = Mani->GetEMPTYEXTR();
            Mani->ObtainNorVerExtr(x, multiplier, &normal);
            return x - t * (egf - normal);
        };
        /* Keep the proximal direction belonging to each candidate multiplier. */
        auto residual = [&](const Vector &B, Vector &direction) -> Vector {
            direction = ProxAt(B, weight, Prob) - x;
            Vector F = Mani->GetEMPTYNORINTR();
            Mani->ObtainNorVerIntr(x, direction, &F);
            return F;
        };
        auto jacobian = [&](const Vector &B, const Vector &direction) -> Vector {
            Vector normal = Mani->GetEMPTYEXTR();
            Mani->ObtainNorVerExtr(x, direction, &normal);
            Vector mapped = JacobianAt(B, normal, weight, Prob);
            Vector result = Mani->GetEMPTYNORINTR();
            Mani->ObtainNorVerIntr(x, mapped, &result);
            result.ScalarTimesThis(t);
            return result;
        };

        Vector B = makeB(z);
        Vector acceptedDirection;
        Vector F = residual(B, acceptedDirection);
        realdp normF = F.Fnorm();
        const integer q = SMwindow; // nonmonotone window used in driver_rpncg.m
        std::vector<realdp> recent(static_cast<size_t>(q), 0);
        recent[static_cast<size_t>(q - 1)] = normF;
        realdp regularization = lambda0;
        integer iterations = 0;

        while (normF * normF > innertol && iterations < max_newton)
        {
            const realdp mu = regularization * std::max(std::min(normF, static_cast<realdp>(0.1)), static_cast<realdp>(1e-11));
            Vector d(z);
            d.SetToZeros();
            Vector cg_r(-1.0 * F);
            Vector cg_p(cg_r);
            realdp rr = cg_r.DotProduct(cg_r);
            const realdp cg_rhs_scale = regularization * normF;
            integer cg_iterations = 0;

            // The MATLAB stopping test is relative to ||d||, with d initialized
            // at zero.  Its first threshold is therefore zero; perform the first
            // CG step explicitly before applying that test.
            if (rr > 0)
            {
                Vector Ad = jacobian(B, cg_p) + mu * cg_p;
                const realdp denom = cg_p.DotProduct(Ad);
                if (denom > 0 && std::isfinite(denom))
                {
                    const realdp alpha = rr / denom;
                    d = d + alpha * cg_p;
                    cg_r = cg_r - alpha * Ad;
                    const realdp rr_new = cg_r.DotProduct(cg_r);
                    if (rr > std::numeric_limits<realdp>::min())
                        cg_p = cg_r + (rr_new / rr) * cg_p;
                    rr = rr_new;
                    ++cg_iterations;
                }
            }

            while (std::sqrt(rr) > cg_tol * std::min(cg_rhs_scale * d.Fnorm(), static_cast<realdp>(1.0)) && cg_iterations < max_cg)
            {
                Vector Ad = jacobian(B, cg_p) + mu * cg_p;
                const realdp denom = cg_p.DotProduct(Ad);
                if (!(denom > 0) || !std::isfinite(denom))
                    break;
                const realdp alpha = rr / denom;
                d = d + alpha * cg_p;
                cg_r = cg_r - alpha * Ad;
                const realdp rr_new = cg_r.DotProduct(cg_r);
                if (rr <= std::numeric_limits<realdp>::min())
                    break;
                cg_p = cg_r + (rr_new / rr) * cg_p;
                rr = rr_new;
                ++cg_iterations;
            }

            Vector ztrial = z + d;
            Vector Btrial = makeB(ztrial);
            Vector trialDirection;
            Vector Ftrial = residual(Btrial, trialDirection);
            const realdp normTrial = Ftrial.Fnorm();

            if (normTrial < nu * *std::max_element(recent.begin(), recent.end()))
            {
                z = ztrial;
                B = Btrial;
                F = Ftrial;
                acceptedDirection = trialDirection;
                normF = normTrial;
                recent[static_cast<size_t>(iterations % q)] = normF;
            }
            else
            {
                const realdp dnorm2 = d.DotProduct(d);
                realdp rho = -Ftrial.DotProduct(d) / std::max(dnorm2, static_cast<realdp>(1e-30));
                if (rho >= eta1 && normTrial > 0)
                {
                    Vector v = z - (Ftrial.DotProduct(z - ztrial) / (normTrial * normTrial)) * Ftrial;
                    Vector Bv = makeB(v);
                    Vector safeguardDirection;
                    Vector Fv = residual(Bv, safeguardDirection);
                    if (Fv.Fnorm() <= normF)
                    {
                        z = v; B = Bv; F = Fv; normF = F.Fnorm();
                        acceptedDirection = safeguardDirection;
                    }
                    else
                    {
                        z = z - beta * F;
                        B = makeB(z); F = residual(B, acceptedDirection); normF = F.Fnorm();
                    }
                }
                if (rho >= eta2)
                    regularization = std::max(regularization / 4, static_cast<realdp>(1e-5));
                else if (rho >= eta1)
                    regularization *= (1 + gamma1) / 2;
                else
                    regularization *= (gamma1 + gamma2) / 2;
            }
            ++iterations;
        }

        *Dinitial = z;
        *inneriter = iterations;
        return acceptedDirection;
    }

    // tCG - Truncated Conjugate Gradient for solving the RPN-CG subproblem
    // Solves: min l_x^T w + 0.5 w^T BB_1 w s.t. Bx_bar^T w = 0
    // Uses early stopping conditions and adaptive convergence criteria
    Vector RPNCG::tCG(
        const Variable &x,
        const Vector &egf,
        const Vector &v,
        realdp nv,
        const std::vector<integer> &id1, // match RPNCG.h and Run()
        const std::vector<integer> &id2, // match RPNCG.h and Run()
        const Vector &Blambda,
        realdp t,
        realdp gx,
        integer *inner_it,
        RPNCGTCGStatus *status
    )
    {
        // Initialize status to max iteration
        *status = RPNCG_MAXITER;
        *inner_it = 0;

        const integer n = v.Getrow();
        const integer r = v.Getcol();

        const integer id1_size = static_cast<integer>(id1.size()); // std::vector size
        const integer id2_size = static_cast<integer>(id2.size()); // std::vector size

        // With no active entries the constrained Newton correction has no
        // variables, but MATLAB still evaluates the two early stopping tests.
        // Keep the test here so the empty active set does not bypass the
        // model-decrease check, and avoid constructing a 0-by-d BLAS operand.
        if (id1_size == 0)
        {
            const Vector z = ApplyBB(v, x, Blambda);
            const realdp tol1 = v.DotProduct(z) + tau * nv * nv;

            Variable xPlusV(x);
            xPlusV = x + v;
            const realdp tol2 = egf.DotProduct(v)
                + 0.5 * tol1
                + Prob->g(xPlusV) - gx;

            if (tol2 > 0)
                *status = RPNCG_EARLY1;
            else if (tol1 < gamma * nv * nv)
                *status = RPNCG_EARLY2;
            else
                *status = RPNCG_MAXITER;

            return Vector(0);
        }

        // MATLAB v_bar = v(id1), v_hat = v(id2).
        Vector v_bar = GatherVector(v, id1);
        Vector v_hat = GatherVector(v, id2);

        // z = BB(v)
        Vector z = ApplyBB(v, x, Blambda);

        // tau_nv_hat_2 = tau * sum(v_hat.^2)
        const realdp nv_hat = v_hat.Fnorm();
        realdp tau_nv_hat_2 = tau * nv_hat * nv_hat; // v_hat is already gathered

        // v_Bv = v(:)' * z(:)
        realdp v_Bv = v.DotProduct(z);

        // tol1 = v_Bv + tau_nv_hat_2
        realdp tol1 = v_Bv + tau_nv_hat_2;

        // tol2 = trace(gf' * v) + 0.5 * tol1
        // Since egf and v are vectors, trace(egf^T * v) = egf^T * v = dot product
        realdp trace_egfv = egf.DotProduct(v);  // Computes dot product
        // G_x(v)-G_x(0), including the nonsmooth part.  Omitting these terms
        // changes the first tCG acceptance test for sparse objectives.
        Variable xPlusV(x);
        xPlusV = x + v;
        realdp tol2 = trace_egfv + 0.5 * tol1
        + Prob->g(xPlusV) - gx;

        // Early stopping check 1: G_x(v) > G_x(0)
        if (tol2 > 0)
        {
            *status = RPNCG_EARLY1;
            Vector result(id1_size);
            result.SetToZeros();
            return result;
        }

        // Early stopping check 2
        realdp nv_squared = nv * nv;
        if (tol1 < gamma * nv_squared)
        {
            *status = RPNCG_EARLY2;
            Vector result(id1_size);
            result.SetToZeros();
            return result;
        }

        const integer normalDim = Mani->GetEMPTYNORINTR().Getlength();
        Vector Bbar, BbarT, Dinv;
        if (normalDim > 0)
        {
            Bbar = BuildBbar(Mani, x, id1);
            BbarT = Bbar.GetTranspose();
            Vector D = BbarT * Bbar;

            // Dinv = pinv(D); keep the existing singular-value threshold.
            D.SVDDecom();
            Vector invS = D.Field("_S");
            realdp *inv = invS.ObtainWritePartialData();
            for (integer k = 0; k < invS.Getlength(); ++k)
                inv[k] = inv[k] < 1e-8 ? 0 : 1 / inv[k];
            Dinv = D.Field("_Vt").GetTranspose() *
                invS.GetDiagTimesM(D.Field("_U").GetTranspose());
        }

        // Projection function P_x(eta) = eta - Bbar * (Dinv * (Bbar' * eta))
        // projects eta onto the null space of Bbar
        auto Px = [&](const Vector &eta) -> Vector {
            if (normalDim == 0)
                return eta;
            Vector Bt_eta = BbarT * eta;
            Vector Dinv_Bt_eta = Dinv * Bt_eta;
            Vector B_Dinv_Bt_eta = Bbar * Dinv_Bt_eta;
            return eta - B_Dinv_Bt_eta;
        };

        // l_x = -1/t * v_bar + z(id1) - linear term for CG subproblem
        Vector z_slice = GatherVector(z, id1); // MATLAB z(id1), not z(1:id1_size)
        Vector l_x = (-1.0 / t) * v_bar + z_slice; // use gathered v_bar directly

        // Initialize CG variables for truncated CG
        Vector w(id1_size);
        w.SetToZeros();

        Vector r_cg = Px(l_x);  // initial residual
        Vector o = r_cg * (-1.0);  // search direction
        const realdp norm_r0 = r_cg.Fnorm();
        realdp delta = norm_r0 * norm_r0;
        realdp r_r = delta;
        const realdp forcing = std::pow(norm_r0, theta);
        const realdp threshold = std::min(forcing, kappa);

        Vector tt = z;
        Vector VV(n, r), p(id1_size), d_vec(v);
        VV.SetToZeros();

        // CG iterations - main loop of truncated CG algorithm
        for (integer j = 0; j < max_innit; j++)
        {
            *inner_it = j + 1;

            // Build VV: zero matrix with ||    VV(id1) = o    ||- trial direction
            realdp *VVptr = VV.ObtainWritePartialData();
            const realdp *optr = o.ObtainReadData();
            for (integer i = 0; i < id1_size; i++)
            {
                VVptr[id1[i]] = optr[i];
            }

            // ppp = BB(VV) - apply BB operator to trial direction
            Vector ppp = ApplyBB(VV, x, Blambda);

            // p = ppp(id1) - restrict to id1 subspace
            const realdp *pppptr = ppp.ObtainReadData();
            realdp *pptr = p.ObtainWriteEntireData();
            for (integer i = 0; i < id1_size; i++)
            {
                pptr[i] = pppptr[id1[i]];
            }

            // o_q = o(:)' * p(:) - curvature condition
            realdp o_q = o.DotProduct(p);

            // Negative curvature check - if insufficient positive curvature, stop
            if (o_q <= vartheta * delta)
            {
                *status = RPNCG_NEGATIVE_CURVATURE;
                break;
            }

            // Compute step size alpha - using Fletcher-Reeves formula
            realdp alpha = r_r / o_q;

            // Update w - new iterate (manual loop required since we're updating specific elements)
            Vector w_old = w;

            w=w+alpha*o;

            // Update residual: r = r + alpha * q, where q = P_x(p) - projected search direction
            Vector q = Px(p);
            r_cg = r_cg + alpha * q;

            // Inactive entries remain unchanged, equal to v.
            realdp *dptr = d_vec.ObtainWritePartialData();
            const realdp *vbarptr = v_bar.ObtainReadData();
            const realdp *wptr = w.ObtainReadData();
            for (integer k = 0; k < id1_size; ++k)
                dptr[id1[k]] = vbarptr[k] + wptr[k];

            // Update tt - track accumulated quadratic form
            tt = tt + alpha * ppp;
            // MATLAB reuses variable name t for tt here; C++ keeps scalar t unchanged.

            // err_1 = d(:)' * tt(:) + tau_nv_hat_2 - energy condition 1
            realdp err_1 = d_vec.DotProduct(tt) + tau_nv_hat_2;

            // err_2 = gf(:)' * d(:) + 0.5 * err_1 - energy condition 2 (gradient condition)
            Variable xPlusD(x);
            xPlusD = x + d_vec;
            realdp err_2 = egf.DotProduct(d_vec) + 0.5 * err_1
            + Prob->g(xPlusD) - gx;

            // Early stopping check 3 - if energy conditions violated, backtrack
            const realdp d_norm = d_vec.Fnorm();
            realdp d_norm_squared = d_norm * d_norm;

            if (err_1 < gamma * d_norm_squared || err_2 > 0)
            {
                w = w_old;
                *status = RPNCG_EARLY3;
                break;
            }

            // Update residual norm - monitor convergence
            realdp rold_rold = r_r;
            const realdp norm_r = r_cg.Fnorm();
            r_r = norm_r * norm_r;

            // Check convergence - linear vs superlinear
            if (norm_r <= norm_r0 * threshold)
            {
                if (kappa < forcing)
                {
                    *status = RPNCG_LINEAR;      // kappa stopping condition
                } else {
                    *status = RPNCG_SUPERLINEAR; // theta stopping condition
                }
                break;
            }

            // Update search direction
            realdp beta = r_r / rold_rold;
            o = (-1.0) * r_cg + beta * o; // r_cg and o are already id1-sized vectors
            delta = r_r + beta * beta * delta;  // update direction norm

            *inner_it = j + 1;
        }

        // If max iteration reached, return zero solution
        if (*status == RPNCG_MAXITER)
        {
            Vector result(id1_size);
            result.SetToZeros();
            return result;
        }

        return w;  // converged solution from CG
    }

    static Vector BuildBbar(const Manifold *manifold, const Variable &x,
        const std::vector<integer> &id1)
    {
        const integer id1_size = static_cast<integer>(id1.size());
        Vector ei = manifold->GetEMPTYNORINTR();
        const integer normalDim = ei.Getlength();
        Vector Bbar(id1_size, normalDim);
        realdp *bptr = Bbar.ObtainWriteEntireData();
        Vector Bi = manifold->GetEMPTYEXTR();

        for (integer basis = 0; basis < normalDim; ++basis)
        {
            ei.SetToZeros();
            ei.ObtainWritePartialData()[basis] = 1.0;
            manifold->ObtainNorVerExtr(x, ei, &Bi);
            const realdp *biptr = Bi.ObtainReadData();
            for (integer k = 0; k < id1_size; ++k)
                bptr[cmidx(k, basis, id1_size)] = biptr[id1[k]];
        }

        return Bbar;
    }

}; /*end of ROPTLIB namespace*/
