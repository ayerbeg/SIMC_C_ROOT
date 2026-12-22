// src/reactions/sidis/SidisProduction.cpp — see include/simc/reactions/SidisProduction.h.
// The "sidis_production" reaction, semi-inclusive (e,e'pi)X / (e,e'K)X: the hadron momentum is generated (no two-body
// solution) and the weight is the peepiX cross section.
// Fortran: simc_gfortran/event.f (generate, complete_ev, complete_main: doing_semi branches).
// Operation order follows the Fortran source; x**2 is x*x, r**3 is (r*r)*r (D-024).
#include "simc/reactions/SidisProduction.h"

#include <cmath>
#include <stdexcept>

#include "simc/core/Errors.h"
#include "simc/core/Registry.h"
#include "simc/core/SimcConstants.h"
#include "simc/physics/pion/PizeroDecay.h"
#include "simc/physics/sidis/SidisModel.h"
#include "simc/setup/KinematicsUtils.h"
#include "simc/stages/IRandom.h"

namespace simc {
namespace reactions {

namespace {
inline double sq(double x) { return x * x; }
// gfortran MAX/MIN of two reals: mvar = a; if (b > mvar || isnan(mvar)) mvar = b  (resp. b < mvar)
inline double fmaxF(double a, double b) { return (b > a || std::isnan(a)) ? b : a; }
inline double fminF(double a, double b) { return (b < a || std::isnan(a)) ? b : a; }
}  // namespace

SidisProduction::SidisProduction(std::string name) : PionProduction(std::move(name), false) { doingSemi_ = true; }

// Fortran: event.f:generate (l.214-428) after the beam part (StandardBeam), doing_semi branches.
bool SidisProduction::generate(MainEvent& main, Event& vertex, Event& orig, IRandom& rng) {
    using constants::Mn;
    using constants::Mp;
    using constants::pi;
    const RunSetup& s = setup();
    const ReactionFlags& f = s.flags;
    const GenLimits& gen = s.limits.gen;

    bool success = false;
    main.weights.gen_weight = 1.0;

    // Generate Electron Angles (all cases) (l.276-277)
    vertex.e.yptar = gen.e.yptar.min + rng.uniform() * (gen.e.yptar.max - gen.e.yptar.min);
    vertex.e.xptar = gen.e.xptar.min + rng.uniform() * (gen.e.xptar.max - gen.e.xptar.min);
    // Generate Hadron Angles (l.280-286)
    vertex.p.yptar = gen.p.yptar.min + rng.uniform() * (gen.p.yptar.max - gen.p.yptar.min);
    vertex.p.xptar = gen.p.xptar.min + rng.uniform() * (gen.p.xptar.max - gen.p.xptar.min);

    // Generate Hadron Momentum (semi-inclusive production) (l.289-298)
    {
        const double Emin = fmaxF(gen.p.E.min, gen.sumEgen.min - gen.e.E.max);
        const double Emax = fminF(gen.p.E.max, gen.sumEgen.max - gen.e.E.min);
        if (Emin > Emax) return false;   // goto 100
        main.weights.gen_weight = main.weights.gen_weight * (Emax - Emin) / (gen.p.E.max - gen.p.E.min);
        vertex.p.E = Emin + rng.uniform() * (Emax - Emin);
        vertex.p.P = std::sqrt(sq(vertex.p.E) - s.reaction.Mh2);
        vertex.p.delta = 100. * (vertex.p.P - s.arms.p.P) / s.arms.p.P;
    }

    // Generate Electron Energy (l.301-317): no sumEgen adjustment on the semi branch
    {
        const double Emin = gen.e.E.min;
        const double Emax = gen.e.E.max;
        if (Emin > Emax) return false;
        main.weights.gen_weight = main.weights.gen_weight * (Emax - Emin) / (gen.e.E.max - gen.e.E.min);
        vertex.e.E = Emin + rng.uniform() * (Emax - Emin);
        vertex.e.P = vertex.e.E;
        vertex.e.delta = 100. * (vertex.e.P - s.arms.e.P) / s.arms.e.P;
    }

    // physics angles (l.322-325)
    PhysicsAngles(s.arms.e.theta, s.arms.e.phi, vertex.e.xptar, vertex.e.yptar, vertex.e.theta, vertex.e.phi, log_);
    PhysicsAngles(s.arms.p.theta, s.arms.p.phi, vertex.p.xptar, vertex.p.yptar, vertex.p.theta, vertex.p.phi, log_);

    // Fermi momentum (l.329-372): for semi only doing_deutsemi (drawn whatever do_fermi; peepiX uses it only with
    // do_fermi). FORTRAN-DIFF-CANDIDATE(D-051 F10): no Fermi momentum for A > 2 (doing_hesemi is not in the list).
    simc::FermiMomentum& F = main.fermi;
    F.pfer = 0.0;
    F.pferx = 0.0;
    F.pfery = 0.0;
    F.pferz = 0.0;
    vertex.Em = 0.0;
    F.efer = s.targ.Mtar_struck;
    if (f.doing_deutsemi) {
        const std::vector<double>& pval = s.reaction.pdist.pval;
        const std::vector<double>& mprob = s.reaction.pdist.mprob;
        const int nump = static_cast<int>(pval.size());
        if (nump < 1) throw std::logic_error("reaction '" + name_ + "': no momentum distribution in the set-up");
        auto PV = [&](int i) { return pval[static_cast<std::size_t>(i - 1)]; };
        auto MP = [&](int i) { return mprob[static_cast<std::size_t>(i - 1)]; };
        const double ranprob = rng.uniform();
        int ii = 1;
        while (ranprob > MP(ii) && ii < nump) ii = ii + 1;
        double pferlo, pferhi;
        if (ii == 1)
            pferlo = 0;
        else
            pferlo = (PV(ii - 1) + PV(ii)) / 2;
        if (ii == nump)
            pferhi = PV(nump);
        else
            pferhi = (PV(ii) + PV(ii + 1)) / 2;
        F.pfer = pferlo + (pferhi - pferlo) * rng.uniform();
        const double ranth1 = rng.uniform() * 2. - 1.0;
        const double ranth = std::acos(ranth1);
        const double ranph = rng.uniform() * 2. * pi;
        F.pferx = std::sin(ranth) * std::cos(ranph);
        F.pfery = std::sin(ranth) * std::sin(ranph);
        F.pferz = std::cos(ranth);
        vertex.Em = Mp + Mn - s.targ.M;   // Em = binding energy
        const double m_spec = s.targ.M - s.targ.Mtar_struck + vertex.Em;
        F.efer = s.targ.M - std::sqrt(sq(m_spec) + sq(F.pfer));
    }

    // l.380-393
    success = completeEv(main, vertex, rng);
    main.weights.sigcc = 1.0;
    if (!success) return false;
    main.Trec = vertex.Trec;

    // l.400-415
    if (s.rad.using_rad) {
        success = radiator_->radiate(main, vertex, orig, rng, completeEvFn());
    } else {
        success = true;
        orig = vertex;
    }
    return success;
}

// Fortran: event.f:complete_ev (l.432-1054), doing_semi branch.
bool SidisProduction::completeEv(MainEvent& main, Event& vertex, IRandom& rng) {
    using constants::Mp;
    using constants::Mpi0;
    const RunSetup& s = setup();
    const ReactionFlags& f = s.flags;

    main.weights.jacobian = 1.0;   // l.498

    electronDirection(vertex);   // l.504-511
    hadronDirection(vertex);
    virtualPhoton(vertex);       // the q vector (l.530-539)

    // semi: no p-side block (the hadron was generated). Pion/kaon stuff (l.723-786), pizero_decay (l.899-901)
    pionMainKinematics(main, vertex);
    if (f.using_tgt_field) polarizedTargetAngles(main, vertex);   // l.796-896
    if (f.doing_pizero) {
        const pion::PizeroDecayResult g = pion::pizeroDecay(vertex, s.reaction.Mh, rng, log_);
        if (g.success) {
            main.output.gamma1 = g.gamma1;
            main.output.gamma2 = g.gamma2;
        }
    }

    // l.914-926
    vertexMissingMomentum(s, vertex);

    // l.952-954 (Trec and Mrec are not assigned on the semi branch)
    vertex.Pm = vertex.Pmiss;
    vertex.Em = vertex.Emiss;
    if (s.corrections.pmper_current_pm) {
        // FORTRAN-BUG(D-051 F9, as D-033 F5): original Fortran event.f:922: `vertex%PmPer = sqrt( max(0.e0, vertex%Pm**2 -
        // ...) )` is computed BEFORE vertex%Pm = vertex%Pmiss (l.952), i.e. from the previous try's Pm; corrected because
        // PmPer is the component of this event's missing momentum.
        vertex.PmPer = std::sqrt(fmaxF(0.e0, sq(vertex.Pm) - sq(vertex.PmPar) - sq(vertex.PmOop)));
    }

    // l.961-977: krel is not assigned on the semi branch; FORTRAN-QUIRK: ntup%krel = the SAVEd local krel
    main.output.krel = krel_;

    // l.979-988: the missing mass must be above the two-pion threshold.
    // FORTRAN-DIFF-CANDIDATE(D-051 F8): (Mp+Mpi0)^2 for every hadron (also kaons), with Mtar_struck, no Fermi motion.
    if (sq(s.targ.Mtar_struck + vertex.nu - vertex.p.E) - sq(vertex.Pmiss) < sq(Mp + Mpi0)) return false;

    // l.990-996
    vertex.zhad = vertex.p.E / vertex.nu;
    const double c = std::cos(main.reaction.theta_pq);
    vertex.pt2 = sq(vertex.p.P) * (1.0 - c * c);
    if (vertex.zhad > 1.0) {
        // upstream event.f:996 (e4dd175) prints this line for every such try
        if (log_) *log_ << " WARNING! z=E/nu>1.0. This should never happen. Setting success to .false.\n";
        return false;
    }

    // l.1013-1024: 1/cos**3(theta-theta0) for both arms
    electronAngleJacobian(main, vertex);
    hadronAngleJacobian(main, vertex);

    targetTraversals(main, vertex, s.reaction.Mh, rng);   // l.1029-1040

    radiator_->initEvent(main, vertex);   // l.1045 radc_init_ev
    return true;
}

// Fortran: event.f:complete_main (l.1363-1569), doing_semi branch.
bool SidisProduction::completeMain(bool force_sigcc, MainEvent& main, const Event& vertex, const Event& /*vertex0*/,
                                   const Event& recon) {
    if (!physics_) throw std::logic_error("reaction '" + name_ + "': no physics model (StageContext::physics)");
    const RunSetup& s = setup();
    // ntup%mm, mmA, t of complete_recon_ev (event.f:1323-1335, COMMON /ntuple_variables/)
    main.output.mm = reconNtup_.mm;
    main.output.mmA = reconNtup_.mmA;
    main.output.t = reconNtup_.t;

    main.weights.SF_weight = 1.0;   // l.1397-1398
    if (main.weights.SF_weight <= 0 && !force_sigcc) return false;   // l.1436

    const double tgtweight = 1.0;   // l.1444 (not set on the semi branch: the nucleon sum is inside peepiX)
    // l.1521 peepiX(vertex, vertex0, main, survivalprob, .FALSE.)
    main.weights.sigcc = physics_->sigccMain(vertex, main);
    // complete_main's SAVEd survivalprob: peepiX sets it when the decay is not simulated (and not below its threshold)
    if (auto* sm = dynamic_cast<sidis::SidisModel*>(physics_))
        survivalprob_ = sm->survivalProbability();
    else if (!s.reaction.doing_decay)
        survivalprob_ = main.output.decdist;
    main.weights.sigcc_recon = physics_->sigccRecon(recon, main);   // l.1522: 1.0
    main.output.dilu = 1.0;                                     // l.1525

    // Coulomb focusing factor (l.1533-1535)
    if (mainCtx_.using_Coulomb) {
        const double c = 1.0 + mainCtx_.Coulomb_ave / mainCtx_.Ebeam;
        main.weights.sigcc = main.weights.sigcc * (c * c);
    }

    // l.1557-1561
    main.weights.weight = main.weights.SF_weight * main.weights.jacobian * main.weights.gen_weight * main.weights.sigcc;
    main.weights.weight = main.weights.weight * tgtweight;
    if (s.flags.doing_semika && !s.reaction.doing_decay) main.weights.weight = main.weights.weight * survivalprob_;
    return true;
}

SIMC_REGISTER(IReaction, "sidis_production", SidisProduction)

}  // namespace reactions
}  // namespace simc
