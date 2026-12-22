// src/reactions/rho/RhoProduction.cpp — see include/simc/reactions/RhoProduction.h.
// The "rho_production" reaction, exclusive (e,e'rho) on H/D/3He with rho -> pi+ pi-: the rho mass is drawn from a
// Breit-Wigner, the rho is decayed and one pion goes to the hadron arm.
// Fortran: simc_gfortran/event.f (generate, complete_ev, complete_main: doing_rho branches), generate_rho.f, rho_decay.f.
// Operation order follows the Fortran source; x**2 is x*x, r**3 is (r*r)*r (D-024).
#include "simc/reactions/RhoProduction.h"

#include <cmath>
#include <stdexcept>

#include "simc/core/Errors.h"
#include "simc/core/Registry.h"
#include "simc/core/SimcConstants.h"
#include "simc/material/FortranFormat.h"
#include "simc/physics/rho/RhoModel.h"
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

RhoProduction::RhoProduction(std::string name) : PionProduction(std::move(name), false) { doingRho_ = true; }

void RhoProduction::init(const StageContext& ctx) {
    PionProduction::init(ctx);
    const RunSetup& s = ctx.setup;
    const auto problems = rho::checkSupported(s);
    if (!problems.empty()) {
        for (const auto& p : problems)
            if (rho::isNotPortedProblem(p)) throw NotPorted("reaction '" + name_ + "': " + p);
        throw std::invalid_argument("reaction '" + name_ + "': " + problems.front());
    }
    gcfg_ = rho::makeGenerateRhoConfig(s);
    dcfg_ = rho::makeRhoDecayConfig(s);
    reconMh2_ = s.reaction.Mh2;   // calculate_central's complete_recon_ev: Mh2 = Mrho2 (dbase.f:221)
    fixStaleAngle_ = s.corrections.rho_stale_angle;            // D-057 F1
    decayOnlyOnSuccess_ = s.corrections.rho_decay_on_success;  // D-057 F2
}

void RhoProduction::initHadronMass(MainEvent& main) const {
    if (main.hadronMassPerTry) return;
    const RunSetup& s = setup();
    main.hadronMass = HadronMass{s.reaction.Mh, s.reaction.Mh2, s.reaction.Mh2_final};
    main.hadronMassPerTry = true;
}

// Fortran: event.f:generate (l.214-428) after the beam part (StandardBeam), doing_rho branches.
bool RhoProduction::generate(MainEvent& main, Event& vertex, Event& orig, IRandom& rng) {
    using constants::Mn;
    using constants::Mp;
    using constants::pi;
    const RunSetup& s = setup();
    const ReactionFlags& f = s.flags;
    const GenLimits& gen = s.limits.gen;
    initHadronMass(main);
    main.hadronMass.Mh2_final = main.hadronMass.Mh2;   // simc.f:174 (per try, before generate)

    bool success = false;
    main.weights.gen_weight = 1.0;   // l.216-217
    lastCompleteEvOk_ = lastRadSuccess_ = lastDecayCalled_ = lastDecaySuccess_ = false;
    lastDecayNUnif_ = 0;

    // Generate Electron Angles (l.276-277). No hadron angles for doing_rho (l.280-286).
    vertex.e.yptar = gen.e.yptar.min + rng.uniform() * (gen.e.yptar.max - gen.e.yptar.min);
    vertex.e.xptar = gen.e.xptar.min + rng.uniform() * (gen.e.xptar.max - gen.e.xptar.min);

    // Generate Electron Energy (l.300-316): within the sumEgen window as for pion production
    double Emin = gen.e.E.min;
    double Emax = gen.e.E.max;
    Emin = fmaxF(Emin, gen.sumEgen.min);
    Emax = fminF(Emax, gen.sumEgen.max);
    if (Emin > Emax) return false;   // goto 100 (no rho_decay)
    main.weights.gen_weight = main.weights.gen_weight * (Emax - Emin) / (gen.e.E.max - gen.e.E.min);
    vertex.e.E = Emin + rng.uniform() * (Emax - Emin);
    vertex.e.P = vertex.e.E;
    vertex.e.delta = 100. * (vertex.e.P - s.arms.e.P) / s.arms.e.P;

    // physics angles (l.322-325). FORTRAN-QUIRK(D-057 F1): the hadron slopes are the previous rho's lab theta/phi
    // (generate_rho.f:123-124), see completeEv for the correction.
    PhysicsAngles(s.arms.e.theta, s.arms.e.phi, vertex.e.xptar, vertex.e.yptar, vertex.e.theta, vertex.e.phi, log_);
    PhysicsAngles(s.arms.p.theta, s.arms.p.phi, vertex.p.xptar, vertex.p.yptar, vertex.p.theta, vertex.p.phi, log_);

    // Fermi block (l.329-372). COMMON /pfermi/ = main.fermi.
    simc::FermiMomentum& F = main.fermi;
    F.pfer = 0.0;
    F.pferx = 0.0;
    F.pfery = 0.0;
    F.pferz = 0.0;
    vertex.Em = 0.0;
    F.efer = s.targ.Mtar_struck;
    if (f.doing_deutrho || f.doing_herho) {
        // FORTRAN-DIFF-CANDIDATE(D-057 F4): dbase.f:563/594 load no momentum distribution (nump = 0) and no 3He spectral
        // function for doing_deutrho/herho: the loop below stops at ii = 1 and pferlo = pferhi = 0 (the unloaded
        // pval), so pfer = 0 for every event although 4 uniforms are drawn (a nucleon at rest; kept in both modes).
        const double ranprob = rng.uniform();
        (void)ranprob;                         // do while (ranprob.gt.mprob(ii) .and. ii.lt.nump): ii = 1
        const double pferlo = 0;               // ii.eq.1
        const double pferhi = (0. + 0.) / 2;   // (pval(1)+pval(2))/2 of the unloaded table (ii.ne.nump = 0)
        F.pfer = pferlo + (pferhi - pferlo) * rng.uniform();
        const double ranth1 = rng.uniform() * 2. - 1.0;
        const double ranth = std::acos(ranth1);
        const double ranph = rng.uniform() * 2. * pi;
        F.pferx = std::sin(ranth) * std::cos(ranph);
        F.pfery = std::sin(ranth) * std::sin(ranph);
        F.pferz = std::cos(ranth);
        if (f.doing_deutrho) {   // Em = binding energy (l.362-366)
            vertex.Em = Mp + Mn - s.targ.M;
            const double m_spec = s.targ.M - s.targ.Mtar_struck + vertex.Em;
            F.efer = s.targ.M - std::sqrt(sq(m_spec) + sq(F.pfer));
        }
        if (f.doing_herho) {   // l.368-371: generate_em(pfer, vertex%Em) on the EMPTY 3He table (sf_lookup.f:195-245)
            // FORTRAN-DIFF-CANDIDATE(D-057 F4): generate_em draws 2 uniforms (ranprob and the Em smearing) and returns
            // Em = Emval(ind) + dEm(ind)*(u - 0.5) = 0 from the unloaded table (the Fortran reads its arrays out of bounds,
            // sf_lookup Pmval(0)); SIMC++ evaluates the same result without reading the table (both modes).
            (void)rng.uniform();
            vertex.Em = 0.0 + 0.0 * (rng.uniform() - 0.5);
            const double m_spec = s.targ.M - s.targ.Mtar_struck + vertex.Em;   // = M^*_{A-1}
            F.efer = s.targ.M - std::sqrt(sq(m_spec) + sq(F.pfer));
        }
    }

    // l.380-393
    success = completeEv(main, vertex, rng);
    main.weights.sigcc = 1.0;
    if (!success) return false;   // goto 100 (no rho_decay)
    lastCompleteEvOk_ = true;
    main.Trec = vertex.Trec;

    // l.400-415
    if (s.rad.using_rad) {
        // FORTRAN-DIFF-CANDIDATE(D-024): orig keeps the previous try's values when generate_rad fails.
        success = radiator_->radiate(main, vertex, orig, rng, completeEvFn());
        lastRadSuccess_ = success;
    } else {
        success = true;
        orig = vertex;
    }

    // l.417-422: decay the rho before the spectrometers
    success = decay(main, orig, success, rng);
    reconMh2_ = main.hadronMass.Mh2;
    return success;
}

// Fortran: event.f:420-422
bool RhoProduction::decay(MainEvent& main, Event& orig, bool success, IRandom& rng) {
    if (decayOnlyOnSuccess_ && !success) {
        // FORTRAN-BUG(D-057 F2): original Fortran event.f:420-422 `if(doing_rho) then call rho_decay(orig,spec%p%P,
        // main%epsilon,success)` for every try that reaches it, also after a failed generate_rad: rho_decay then decays
        // the PREVIOUS try's orig (3.4 % of the tries), draws 1+2k uniforms and may set Mh = Mpi; corrected because a
        // failed try has nothing to decay. No weight changes; the random stream differs from the Fortran's after the
        // first such try (those uniforms are no longer drawn), and Mh/Mh2/ntup%rhotheta/orig keep their values.
        return false;
    }
    const rho::RhoDecayResult r =
        rho::rhoDecay(orig, setup().arms.p.P, main.reaction.epsilon, success, main.hadronMass, main.output, dcfg_, rng,
                      log_);
    lastDecayCalled_ = true;
    lastDecaySuccess_ = r.success;
    lastDecayNUnif_ = r.n_uniform;
    return r.success;
}

// Fortran: event.f:complete_ev (l.432-1052), doing_rho branches.
bool RhoProduction::completeEv(MainEvent& main, Event& vertex, IRandom& rng) {
    const RunSetup& s = setup();
    const ReactionFlags& f = s.flags;
    const simc::FermiMomentum& F = main.fermi;
    initHadronMass(main);

    main.weights.jacobian = 1.0;   // l.498

    electronDirection(vertex);   // l.504-511 (vertex%up is not set for doing_rho)
    virtualPhoton(vertex);       // the q vector (l.528-539)

    // l.701-708: generate the rho in 4pi in the CM
    const rho::GenerateRhoResult g = rho::generateRho(vertex, F, main.hadronMass, main.output.rhomass, gcfg_, rng);
    if (!g.success) return false;

    // l.723-786 (t and tmin with the COMMON Mh2 = the BW mass of this try)
    pionMainKinematics(main, vertex, main.hadronMass.Mh2);
    if (setup().flags.using_tgt_field) polarizedTargetAngles(main, vertex);   // l.796-896

    // l.914-926. FORTRAN-QUIRK: vertex%Pm is never assigned on the rho branch (PmPer uses the stale value, 0 in a run).
    vertexMissingMomentum(s, vertex);

    // l.947-951 (vertex%Mrec, vertex%Pm never assigned on the rho branch)
    if (f.doing_hydrho) {
        vertex.Trec = 0.0;
    } else if (f.doing_deutrho || f.doing_herho) {
        vertex.Trec = std::sqrt(sq(vertex.Mrec) + sq(vertex.Pm)) - vertex.Mrec;
    }

    // krel (l.960-977): SAVEd local, never set for H
    if (f.doing_deutrho)
        krelDeuteron(vertex, s.targ.Mrec_struck);
    else if (f.doing_herho)
        krelHelium(vertex, F);
    main.output.krel = krel_;

    // upstream event.f:990-991 (e4dd175): z and pt^2 of the vertex are computed for every reaction (no random numbers).
    // main.reaction.theta_pq is the value of the meson block (event.f:727), i.e. the previous value for the (e,e'p)
    // branches.
    vertex.zhad = vertex.p.E / vertex.nu;
    vertex.pt2 = sq(vertex.p.P) * (1.0 - sq(std::cos(main.reaction.theta_pq)));

    // l.1013-1022: the electron 1/cos**3 only ("we generate rho's in 4pi ... we don't need no stinkin' Jacobian")
    electronAngleJacobian(main, vertex);

    if (fixStaleAngle_) {
        // FORTRAN-BUG(D-057 F1): original Fortran event.f:325 + 1034: `call physics_angles(spec%p%theta,spec%p%phi,
        // vertex%p%xptar,vertex%p%yptar,vertex%p%theta,vertex%p%phi)` runs in generate on the slopes left by the
        // PREVIOUS try's generate_rho (which stores the rho's lab theta and phi there, generate_rho.f:123-124), and
        // trip_thru_target(3) uses that vertex%p%theta; corrected because the energy loss and the thickness (teff(3),
        // used for the decay pion's multiple scattering) belong to this rho: its lab angles are used.
        vertex.p.theta = vertex.p.xptar;   // acos(pz/p)
        vertex.p.phi = vertex.p.yptar;     // atan2(py, px)
    }

    // l.1031-1040: trip_thru_target 2 and 3 (tail 3 with the rho energy and the BW mass)
    targetTraversals(main, vertex, main.hadronMass.Mh, rng);

    radiator_->initEvent(main, vertex);   // l.1045 radc_init_ev
    return true;
}

// Fortran: event.f:complete_main (l.1363-1569), doing_rho branch.
bool RhoProduction::completeMain(bool force_sigcc, MainEvent& main, const Event& vertex, const Event& /*vertex0*/,
                                 const Event& recon) {
    if (!physics_) throw std::logic_error("reaction '" + name_ + "': no physics model (StageContext::physics)");
    const RunSetup& s = setup();
    // ntup%mm, mmA, t of complete_recon_ev (COMMON /ntuple_variables/)
    main.output.mm = reconNtup_.mm;
    main.output.mmA = reconNtup_.mmA;
    main.output.t = reconNtup_.t;

    main.weights.SF_weight = 1.0;   // l.1397-1398
    if (main.weights.SF_weight <= 0 && !force_sigcc) return false;

    main.weights.sigcc = physics_->sigccMain(vertex, main);         // l.1516 peerho(vertex, main)
    main.weights.sigcc_recon = physics_->sigccRecon(recon, main);   // l.1517: 1.0
    const double tgtweight = s.targ.Z + s.targ.N;           // l.1518

    // Coulomb focusing factor (l.1533-1535)
    if (mainCtx_.using_Coulomb) main.weights.sigcc = main.weights.sigcc * sq(1.0
                                                                             + mainCtx_.Coulomb_ave / mainCtx_.Ebeam);

    // l.1557-1559
    main.weights.weight = main.weights.SF_weight * main.weights.jacobian * main.weights.gen_weight * main.weights.sigcc;
    main.weights.weight = main.weights.weight * tgtweight;
    return true;
}

SIMC_REGISTER(IReaction, "rho_production", RhoProduction)

}  // namespace reactions
}  // namespace simc
