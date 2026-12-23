/* Identical SPCA data and initial point for all C++ solvers. */
#include "Problems/StieSPCA.h"
#include "Solvers/RPNCG.h"
#include "Solvers/IRPG.h"
#include "Solvers/IARPG.h"
#include "Others/randgen.h"
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
using namespace ROPTLIB;

class CountedSPCA : public StieSPCA {
public:
    mutable long cf=0, cg=0, cgrad=0, ch=0, cp=0, cj=0;
    CountedSPCA(Vector B, realdp lambda, integer n, integer m, integer p)
        : StieSPCA(B, lambda, n, m, p, 1) {}
    realdp f(const Variable &x) const override { ++cf; return StieSPCA::f(x); }
    realdp g(const Variable &x) const override { ++cg; return StieSPCA::g(x); }
    Vector &EucGrad(const Variable &x, Vector *r) const override
        { ++cgrad; return StieSPCA::EucGrad(x,r); }
    Vector &EucHessianEta(const Variable &x,const Vector &v,Vector *r) const override
        { ++ch; return StieSPCA::EucHessianEta(x,v,r); }
    Vector &ProxW(const Vector &x,const Vector &w,Vector *r) const override
        { ++cp; return StieSPCA::ProxW(x,w,r); }
    Vector &CalJW(const Vector &x,const Vector &v,const Vector &w,Vector *r) const override
        { ++cj; return StieSPCA::CalJW(x,v,w,r); }
};
class CountedStiefel : public Stiefel {
public:
    mutable long cr=0;
    CountedStiefel(integer n,integer p): Stiefel(n,p) {}
    Variable &Retraction(const Variable &x,const Vector &v,Variable *r) const override
        { ++cr; return Stiefel::Retraction(x,v,r); }
};
void saveMatrix(const char *name,const Vector &v) {
    std::ofstream f(name);
    f << std::setprecision(17);
    for(integer i=0;i<v.Getrow();++i) {
        for(integer j=0;j<v.Getcol();++j) {
            if(j) f << ',';
            f << v[i+j*v.Getrow()];
        }
        f << '\n';
    }
}
template<class Solver>
void setInitialProxStep(Solver &, realdp) {}
template<>
void setInitialProxStep(RPNCG &solver, realdp L) { solver.InitialProxStep = 1.0 / L; }
template<class Solver>
void benchmark(const char *name,const Vector &B,const Variable &X0,int repeat,std::ofstream &csv) {
    CountedStiefel domain(X0.Getrow(),X0.Getcol()); domain.ChooseParamsSet4();
    CountedSPCA prob(B,0.8,B.Getcol(),B.Getrow(),X0.Getcol()); prob.SetDomain(&domain);
    Solver solver(&prob,&X0);
    setInitialProxStep(solver, prob.L);
    solver.Max_Iteration=1000; solver.Tolerance=1e-6;
    solver.Stop_Criterion=NSM_DIR_F; solver.Verbose=ITERRESULT; solver.OutputGap=100000;
    auto start=std::chrono::steady_clock::now();
    solver.Run();
    double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    long f=prob.cf,g=prob.cg,grad=prob.cgrad,h=prob.ch,prox=prob.cp,jac=prob.cj,r=domain.cr;
    Variable X=solver.GetXopt();
    double objective=prob.f(X)+prob.g(X);
    Vector E=X.GetTranspose()*X;
    for(integer i=0;i<E.Getrow();++i) E[i+i*E.Getrow()]-=1;
    integer zeros=0;
    for(integer i=0;i<X.Getlength();++i) if(std::abs(X[i])<1e-5) ++zeros;
    RPNCG diagnostic(&prob,&X);
    double residual=diagnostic.ProxResidual(X,1/prob.L);
    csv << std::setprecision(17)<<name<<','<<repeat<<','<<solver.GetIter()<<','<<elapsed<<','<<objective<<','<<residual<<','<<E.Fnorm()<<','<<double(zeros)/X.Getlength()<<','<<f<<','<<g<<','<<grad<<','<<h<<','<<prox<<','<<jac<<','<<r<<'\n';
    csv.flush();
}
int main() {
    const integer n=800,m=50,p=5;
    genrandseed(2);
    Vector B(m,n); B.RandGaussian();
    realdp *b=B.ObtainWritePartialData();
    for(integer i=0;i<n;++i) {
        realdp mean=0,norm=0;
        for(integer j=0;j<m;++j) mean+=b[j+i*m]; mean/=m;
        for(integer j=0;j<m;++j) { b[j+i*m]-=mean; norm+=b[j+i*m]*b[j+i*m]; }
        for(integer j=0;j<m;++j) b[j+i*m]/=std::sqrt(norm);
    }
    Stiefel domain(n,p); domain.ChooseParamsSet4();
    Variable X0=domain.RandominManifold();
    saveMatrix("B.csv",B); saveMatrix("X0.csv",X0);
    std::ofstream csv("cpp_results.csv");
    csv<<"method,repeat,iter,seconds,objective,prox_residual,feasibility,sparsity,nf,ng_nonsmooth,ngrad,nH,nprox,njac,nR\n";
    for(int i=1;i<=3;++i) {
        benchmark<RPNCG>("RPNCG",B,X0,i,csv);
        benchmark<IRPG>("IRPG",B,X0,i,csv);
    }
}
