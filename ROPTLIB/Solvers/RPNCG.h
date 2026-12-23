/*
This file defines the Riemannian proximal Newton-CG method (RPN-CG).
The implementation is translated from the MATLAB RPN-CG reference code.
Solvers --> SolversNSM --> RPNCG
*/

#ifndef RPNCG_H
#define RPNCG_H

#include "Solvers/SolversNSM.h"
#include <vector>

namespace ROPTLIB{

    enum RPNCGTCGStatus { RPNCG_MAXITER = -1, RPNCG_EARLY1 = 0,
        RPNCG_EARLY2, RPNCG_NEGATIVE_CURVATURE, RPNCG_EARLY3,
        RPNCG_LINEAR, RPNCG_SUPERLINEAR };

    class RPNCG : public SolversNSM{
    public:
        RPNCG(const Problem *prob, const Variable *initialx);
        virtual ~RPNCG();
        virtual void Run(void);
        virtual void SetDefaultParams(void);
        virtual void SetParams(PARAMSMAP params);
        virtual void CheckParams(void);

        /* Algorithm parameters. Max_Inner_Iter = 0 uses the MATLAB adaptive limit. */
        realdp gamma, rho1, rho2, w1, w2, theta, kappa, vartheta, tau;
        integer Max_Inner_Iter;

        /* Caller-supplied initial proximal step (e.g. 1/L). */
        realdp InitialProxStep;
        /* SSN settings; SMtol caps the initial squared-residual tolerance. */
        realdp SMlambda, SMnu, SMtol, SMCGtol;
        realdp SMeta1, SMeta2, SMgamma1, SMgamma2, SMbeta;
        integer SMmaxiter, SMCGmaxiter, SMwindow;

        inline integer GetSSNIter(void) const { return totalSSN; };
        inline integer GetTCGIter(void) const { return totalTCG; };
        inline realdp GetLastError(void) const { return lastError; };

        /* A common, fixed-step proximal direction diagnostic, outside timed runs. */
        realdp ProxResidual(const Variable &x, realdp t) const;

    protected:
        virtual void SetProbX(const Problem *prob, const Variable *initialx);
        virtual void UpdateData(void);
        virtual void PrintInfo(void);
        virtual void PrintFinalInfo(void);

    private:
        integer max_innit, totalSSN, totalTCG;
        realdp lastError;
        Vector FindDir(const Variable &x, const Vector &egf, realdp t,
            Vector *Dinitial, realdp innertol, integer *inneriter) const;
        Vector ApplyBB(const Vector &y, const Variable &x, const Vector &Blambda);
        Vector tCG(const Variable &x, const Vector &egf, const Vector &v,
            realdp nv, const std::vector<integer> &id1,
            const std::vector<integer> &id2, const Vector &Blambda,
            realdp t, realdp gx, integer *inner_it,
            RPNCGTCGStatus *status);
    };
}; /* end of ROPTLIB namespace */

#endif /* end of RPNCG_H */
