// src/reactions/EventChain.cpp — see include/simc/reactions/EventChain.h.
// Reaction-independent pieces of the event chain shared by every IReaction: the beam + reaction generate step, the
// (e,e'p)/phase-space weight assembly of complete_main, the limits_update bookkeeping (the CONTRIB/slop ranges printed
// in the .hist), their merge for the parallel loop, and the transformation to the photon-nucleon c.m. frame
// (jacobians.f) used by the meson-production cross sections.
#include "simc/reactions/EventChain.h"

#include <cmath>
#include <cstdio>
#include <ostream>
#include <stdexcept>
#include <utility>

#include "simc/core/Errors.h"
#include "simc/core/SimcConstants.h"
#include "simc/setup/KinematicsUtils.h"

namespace simc {
namespace reactions {

namespace {
inline double sq(double x) { return x * x; }
// gfortran MAX/MIN of two reals: the second argument wins when the first is NaN (not std::fmax/fmin semantics)
inline double fmaxF(double a, double b) { return (b > a || std::isnan(a)) ? b : a; }
inline double fminF(double a, double b) { return (b < a || std::isnan(a)) ? b : a; }
}  // namespace

// Fortran: event.f:generate = the beam part (vertex position, raster, beam energy loss) then the reaction part.
bool generateEvent(IBeam& beam, IReaction& reaction, MainEvent& main, Event& vertex, Event& orig, IRandom& rng) {
    beam.generate(main, vertex, rng);                    // event.f:150-212
    return reaction.generate(main, vertex, orig, rng);   // event.f:214-428
}

MainContext MainContext::FromSetup(const RunSetup& s) {
    MainContext c;
    c.flags = s.flags;
    c.using_Coulomb = s.targ.using_Coulomb;
    c.Coulomb_ave = s.targ.Coulomb.ave;
    c.Ebeam = s.beam.Ebeam;
    return c;
}

// Fortran: event.f:complete_main (l.1432-1563), after the SF weight (l.1397-1430, IReaction::completeMain)
bool assembleWeight(bool force_sigcc, MainEvent& main, const Event& vertex, const Event& vertex0, const Event& recon,
                    IPhysicsModel& model, const MainContext& ctx, double tgtweight) {
    (void)vertex0;   // used only by the semi-inclusive model (peepiX)
    const ReactionFlags& f = ctx.flags;
    // ... if we have come up with weight<=0, quit now unless FORCE_SIGCC is on (l.1436). NaN passes, as in the Fortran.
    if (main.weights.SF_weight <= 0 && !force_sigcc) return false;

    // Cross section (l.1444-1529)
    if (f.doing_phsp) {
        main.weights.sigcc = 1.0;
        main.weights.sigcc_recon = 1.0;
    } else if (f.doing_hyd_elast || f.doing_nuc_elast || f.doing_deuterium || f.doing_heavy) {   // + l.1457 (20d46fc)
        main.weights.sigcc = model.sigcc(vertex, main);
        main.weights.sigcc_recon = model.sigccRecon(recon, main);
    } else {
        // (the meson-production reactions assemble their own weight and never come here)
        throw NotPorted("assembleWeight: the pion/kaon/delta/rho/semi weights are assembled by their own reactions");
    }

    // Coulomb focusing factor (l.1533-1535)
    if (ctx.using_Coulomb) main.weights.sigcc = main.weights.sigcc * sq(1.0 + ctx.Coulomb_ave / ctx.Ebeam);

    // l.1557-1560
    main.weights.weight = main.weights.SF_weight * main.weights.jacobian * main.weights.gen_weight * main.weights.sigcc;
    main.weights.weight = main.weights.weight * tgtweight;
    return true;
}

// Fortran: event.f:update_range (l.95-108)
void updateRange(double val, Range& range) {
    range.lo = fminF(range.lo, val);
    range.hi = fmaxF(range.hi, val);
}

// Fortran: event.f:update_slop_range (l.112-125)
void updateSlopRange(double val, SlopItem& slop) {
    slop.lo = fminF(slop.lo, val);
    slop.hi = fmaxF(slop.hi, val);
}

// Parallel event loop (EventChain.h): the ranges of a worker merged into the run's (min of the lows, max of the highs).
void mergeRange(Range& into, const Range& w) {
    into.lo = fminF(into.lo, w.lo);
    into.hi = fmaxF(into.hi, w.hi);
}

void mergeSlopRange(SlopItem& into, const SlopItem& w) {
    into.lo = fminF(into.lo, w.lo);
    into.hi = fmaxF(into.hi, w.hi);
}

void mergeContrib(Contrib& a, const Contrib& b) {
    auto arm = [](ArmRange& x, const ArmRange& y) {
        mergeRange(x.delta, y.delta);
        mergeRange(x.yptar, y.yptar);
        mergeRange(x.xptar, y.xptar);
        mergeRange(x.z, y.z);
    };
    arm(a.gen.e, b.gen.e);
    arm(a.gen.p, b.gen.p);
    mergeRange(a.gen.Trec, b.gen.Trec);
    mergeRange(a.gen.sumEgen, b.gen.sumEgen);
    mergeRange(a.tru.e.E, b.tru.e.E);
    mergeRange(a.tru.e.yptar, b.tru.e.yptar);
    mergeRange(a.tru.e.xptar, b.tru.e.xptar);
    mergeRange(a.tru.p.E, b.tru.p.E);
    mergeRange(a.tru.p.yptar, b.tru.p.yptar);
    mergeRange(a.tru.p.xptar, b.tru.p.xptar);
    mergeRange(a.tru.Em, b.tru.Em);
    mergeRange(a.tru.Pm, b.tru.Pm);
    mergeRange(a.tru.Trec, b.tru.Trec);
    arm(a.SP.e, b.SP.e);
    arm(a.SP.p, b.SP.p);
    mergeRange(a.vertex.Trec, b.vertex.Trec);
    mergeRange(a.vertex.Em, b.vertex.Em);
    mergeRange(a.vertex.Pm, b.vertex.Pm);
    for (std::size_t i = 0; i < a.rad.Egamma.size(); ++i) mergeRange(a.rad.Egamma[i], b.rad.Egamma[i]);
    mergeRange(a.rad.Egamma_total, b.rad.Egamma_total);
}

void mergeSlops(Slops& a, const Slops& b) {
    mergeSlopRange(a.total.Em, b.total.Em);
    mergeSlopRange(a.total.Pm, b.total.Pm);
    for (auto [x, y] : {std::pair<Slops::Arm*, const Slops::Arm*>{&a.MC.e, &b.MC.e}, {&a.MC.p, &b.MC.p}}) {
        mergeSlopRange(x->delta, y->delta);
        mergeSlopRange(x->yptar, y->yptar);
        mergeSlopRange(x->xptar, y->xptar);
    }
}

// Fortran: event.f:limits_update (l.1-91): the observed ranges of the generated, true, spectrometer and vertex
// quantities of the contributing events (the .hist CONTRIB block) and of the slops.
void limitsUpdate(const MainEvent& main, const Event& vertex, const Event& orig, const Event& recon,
                  const ReactionFlags& f, const std::array<double, 3>& Egamma_used, Contrib& contrib, Slops& slop,
                  bool rho_gen_from_orig) {
    // FORTRAN-BUG(D-057 F18): original Fortran event.f:22-24 update_range(vertex%p%delta/yptar/xptar, contrib%gen%p ...):
    // for doing_rho vertex%p is the rho with its lab theta/phi in the slope fields ('Limiting VERTEX P arm' lines of
    // the .hist); corrected: the decay pion (orig%p).
    const ArmFull& hp = GeneratedHadronArm(rho_gen_from_orig, vertex, orig);
    // GENERATION values
    updateRange(vertex.e.delta, contrib.gen.e.delta);
    updateRange(vertex.e.yptar, contrib.gen.e.yptar);
    updateRange(vertex.e.xptar, contrib.gen.e.xptar);
    updateRange(hp.delta, contrib.gen.p.delta);
    updateRange(hp.yptar, contrib.gen.p.yptar);
    updateRange(hp.xptar, contrib.gen.p.xptar);
    updateRange(main.Trec, contrib.gen.Trec);
    if (f.doing_deuterium || f.doing_pion || f.doing_kaon || f.doing_delta || f.doing_rho)
        updateRange(vertex.e.E - main.target.Ein_shift, contrib.gen.sumEgen);
    else
        updateRange(vertex.e.E + vertex.p.E - main.target.Ein_shift, contrib.gen.sumEgen);

    // TRUE values (FORTRAN-QUIRK: orig%e%xptar is updated twice, l.36/38)
    updateRange(orig.e.E - main.target.Ee_shift, contrib.tru.e.E);
    updateRange(orig.e.xptar, contrib.tru.e.xptar);
    updateRange(orig.e.yptar, contrib.tru.e.yptar);
    updateRange(orig.e.xptar, contrib.tru.e.xptar);
    updateRange(orig.p.E, contrib.tru.p.E);
    updateRange(orig.p.yptar, contrib.tru.p.yptar);
    updateRange(orig.p.xptar, contrib.tru.p.xptar);
    updateRange(orig.Em - main.target.Ein_shift + main.target.Ee_shift, contrib.tru.Em);
    updateRange(orig.Pm, contrib.tru.Pm);
    updateRange(orig.Trec, contrib.tru.Trec);

    // SPECTROMETER values
    updateRange(main.arms.SP.e.delta, contrib.SP.e.delta);
    updateRange(main.arms.SP.e.yptar, contrib.SP.e.yptar);
    updateRange(main.arms.SP.e.xptar, contrib.SP.e.xptar);
    updateRange(main.arms.SP.p.delta, contrib.SP.p.delta);
    updateRange(main.arms.SP.p.yptar, contrib.SP.p.yptar);
    updateRange(main.arms.SP.p.xptar, contrib.SP.p.xptar);

    // VERTEX values
    updateRange(vertex.Trec, contrib.vertex.Trec);
    updateRange(vertex.Em, contrib.vertex.Em);
    updateRange(vertex.Pm, contrib.vertex.Pm);

    // RADIATION
    for (int i = 0; i < 3; ++i) updateRange(Egamma_used[i], contrib.rad.Egamma[i]);   // Fortran Egamma_used(i+1)
    updateRange(Egamma_used[0] + Egamma_used[1] + Egamma_used[2], contrib.rad.Egamma_total);

    // MC slops
    updateSlopRange(main.arms.RECON.e.delta - main.arms.SP.e.delta, slop.MC.e.delta);
    updateSlopRange(main.arms.RECON.e.yptar - main.arms.SP.e.yptar, slop.MC.e.yptar);
    updateSlopRange(main.arms.RECON.e.xptar - main.arms.SP.e.xptar, slop.MC.e.xptar);
    updateSlopRange(main.arms.RECON.p.delta - main.arms.SP.p.delta, slop.MC.p.delta);
    updateSlopRange(main.arms.RECON.p.yptar - main.arms.SP.p.yptar, slop.MC.p.yptar);
    updateSlopRange(main.arms.RECON.p.xptar - main.arms.SP.p.xptar, slop.MC.p.xptar);
    // total slops
    updateSlopRange(recon.Em - (orig.Em - main.target.Ein_shift + main.target.Ee_shift), slop.total.Em);
    updateSlopRange(std::fabs(recon.Pm) - std::fabs(orig.Pm), slop.total.Pm);
}

namespace {
// Angles of the hadron and of the Fermi momentum to q, and of the hadron around q (jacobians.f names).
struct LabAngles {
    double tcos{0}, tsin{0}, tfcos{0}, tfsin{0}, cospq{0}, sinpq{0};
};

// Fortran: jacobians.f:transform_to_cm (l.57-66)
LabAngles labAngles(const Event& v, const MainEvent& main, double pferx, double pfery, double pferz) {
    LabAngles a;
    a.tcos = v.up.x * v.uq.x + v.up.y * v.uq.y + v.up.z * v.uq.z;
    if (a.tcos - 1. > 0. && a.tcos - 1. < 1.e-8) a.tcos = 1.0;
    a.tsin = std::sqrt(1. - sq(a.tcos));
    a.tfcos = pferx * v.uq.x + pfery * v.uq.y + pferz * v.uq.z;
    if (a.tfcos - 1. > 0. && a.tfcos - 1. < 1.e-8) a.tfcos = 1.0;
    a.tfsin = std::sqrt(1. - sq(a.tfcos));
    a.cospq = std::cos(main.reaction.phi_pq);
    a.sinpq = std::sin(main.reaction.phi_pq);
    return a;
}

// The Fermi momentum and the beam in the 'q' frame (x, y axes tmp_x, tmp_y; z along q).
struct QFrameFermi {
    double p_tmp_x{0}, p_tmp_y{0}, beam_tmpx{0}, beam_tmpy{0}, beam_tmpz{0};
};

// Fortran: jacobians.f:transform_to_cm (l.70-102): pfer and the beam in the q frame, phiqn
QFrameFermi fermiInQFrame(const Event& v, double pfer, double pferx, double pfery, double pferz, CmTransform& o) {
    using constants::pi;
    const double qx = -v.uq.y, qy = v.uq.x, qz = v.uq.z;
    const double px = -pfery, py = pferx, pz = pferz;
    double dummy = std::sqrt((sq(qx) + sq(qy)) * (sq(qx) + sq(qy) + sq(qz)));
    const double tmp_x_x = -qx * qz / dummy;
    const double tmp_x_y = -qy * qz / dummy;
    const double tmp_x_z = (sq(qx) + sq(qy)) / dummy;
    dummy = std::sqrt(sq(qx) + sq(qy));
    const double tmp_y_x = qy / dummy;
    const double tmp_y_y = -qx / dummy;
    const double tmp_y_z = 0.0;
    QFrameFermi f;
    f.p_tmp_x = pfer * (px * tmp_x_x + py * tmp_x_y + pz * tmp_x_z);
    f.p_tmp_y = pfer * (px * tmp_y_x + py * tmp_y_y + pz * tmp_y_z);
    if (f.p_tmp_x == 0.)
        o.phiqn = 0.;
    else
        o.phiqn = std::atan2(f.p_tmp_y, f.p_tmp_x);
    if (o.phiqn < 0.) o.phiqn = o.phiqn + 2. * pi;

    const double pbeam = v.Ein;
    f.beam_tmpx = pbeam * tmp_x_z;
    f.beam_tmpy = pbeam * tmp_y_z;
    f.beam_tmpz = pbeam * v.uq.z;
    return f;
}

// Fortran: jacobians.f:transform_to_cm (l.105-145): the boost to the photon + struck nucleon CM, and the beam, q, the
// hadron and the target nucleon in the CM; thetacm
void boostToCm(const Event& v, const LabAngles& a, const QFrameFermi& f, double pfer, double efer, CmTransform& o,
               std::ostream* log) {
    o.bstar = std::sqrt(sq(v.q + pfer * a.tfcos) + sq(pfer * a.tfsin)) / (efer + v.nu);
    if (std::fabs(o.bstar) > 1. && log) {
        char buf[128];
        std::snprintf(buf, sizeof buf, "q,nu,efer,beta=%15.5f%15.5f%15.5f%15.5f\n", v.q, v.nu, efer, o.bstar);
        *log << buf;
    }
    o.gstar = 1. / std::sqrt(1. - sq(o.bstar));
    o.bstarz = (v.q + pfer * a.tfcos) / (efer + v.nu);
    o.bstarx = f.p_tmp_x / (efer + v.nu);
    o.bstary = f.p_tmp_y / (efer + v.nu);

    LorenResult L = Loren(o.gstar, o.bstarx, o.bstary, o.bstarz, v.Ein, f.beam_tmpx, f.beam_tmpy, f.beam_tmpz);
    o.ebeamcm = L.ef1; o.pbeamcmx = L.pxf; o.pbeamcmy = L.pyf; o.pbeamcmz = L.pzf; o.pbeamcm = L.pf1;
    const double zero = 0.e0;
    L = Loren(o.gstar, o.bstarx, o.bstary, o.bstarz, v.nu, zero, zero, v.q);
    o.nustar = L.ef1; o.qstarx = L.pxf; o.qstary = L.pyf; o.qstarz = L.pzf; o.qstar = L.pf1;

    const double phadz = v.p.P * a.tcos;
    const double phadx = v.p.P * a.tsin * a.cospq;
    const double phady = v.p.P * a.tsin * a.sinpq;
    L = Loren(o.gstar, o.bstarx, o.bstary, o.bstarz, v.p.E, phadx, phady, phadz);
    o.ehadcm = L.ef1; o.phadcmx = L.pxf; o.phadcmy = L.pyf; o.phadcmz = L.pzf; o.phadcm = L.pf1;
    o.thetacm = std::acos((o.phadcmx * o.qstarx + o.phadcmy * o.qstary + o.phadcmz * o.qstarz) / o.phadcm / o.qstar);

    const double ptarz = pfer * a.tfcos, ptarx = f.p_tmp_x, ptary = f.p_tmp_y;
    L = Loren(o.gstar, o.bstarx, o.bstary, o.bstarz, efer, ptarx, ptary, ptarz);
    o.etarcm = L.ef1; o.ptarcmx = L.pxf; o.ptarcmy = L.pyf; o.ptarcmz = L.pzf; o.ptarcm = L.pf1;
}

// The CM frame axes (z along q*, y = q* x beam*, x = y x z) and the hadron's x, y components in it.
struct CmAxes {
    double x_x{0}, x_y{0}, x_z{0}, y_x{0}, y_y{0}, y_z{0};
    double phadcm_x{0}, phadcm_y{0};
};

// Fortran: jacobians.f:transform_to_cm (l.149-173): CM axes, phicm
CmAxes cmAxesAndPhi(CmTransform& o) {
    using constants::pi;
    CmAxes c;
    double dummy = std::sqrt(sq(o.qstary * o.pbeamcmz - o.qstarz * o.pbeamcmy) +
                             sq(o.qstarz * o.pbeamcmx - o.qstarx * o.pbeamcmz) +
                             sq(o.qstarx * o.pbeamcmy - o.qstary * o.pbeamcmx));
    c.y_x = (o.qstary * o.pbeamcmz - o.qstarz * o.pbeamcmy) / dummy;
    c.y_y = (o.qstarz * o.pbeamcmx - o.qstarx * o.pbeamcmz) / dummy;
    c.y_z = (o.qstarx * o.pbeamcmy - o.qstary * o.pbeamcmx) / dummy;
    dummy = std::sqrt(sq(c.y_y * o.qstarz - c.y_z * o.qstary) + sq(c.y_z * o.qstarx - c.y_x * o.qstarz) +
                      sq(c.y_x * o.qstary - c.y_y * o.qstarx));
    c.x_x = (c.y_y * o.qstarz - c.y_z * o.qstary) / dummy;
    c.x_y = (c.y_z * o.qstarx - c.y_x * o.qstarz) / dummy;
    c.x_z = (c.y_x * o.qstary - c.y_y * o.qstarx) / dummy;
    // (z axis q*/|q*| and the hadron's z component: computed and unused in the Fortran)
    c.phadcm_x = o.phadcmx * c.x_x + o.phadcmy * c.x_y + o.phadcmz * c.x_z;
    c.phadcm_y = o.phadcmx * c.y_x + o.phadcmy * c.y_y + o.phadcmz * c.y_z;
    o.phicm = std::atan2(c.phadcm_y, c.phadcm_x);
    if (o.phicm < 0.) o.phicm = 2. * pi + o.phicm;
    return c;
}

// Fortran: jacobians.f:transform_to_cm (l.205-280): the jacobian d(t, phi_cm)/d(cos theta_lab, phi_lab) and the old
// formula
void cmJacobian(const Event& v, const LabAngles& a, const CmAxes& c, double pfer, double pferz, double efer,
                CmTransform& o) {
    const double tcos = a.tcos, tsin = a.tsin, tfsin = a.tfsin, cospq = a.cospq, sinpq = a.sinpq;
    const double P = v.p.P, E = v.p.E, nu = v.nu, q = v.q;
    const double g = o.gstar, bx = o.bstarx, by = o.bstary, bz = o.bstarz, b2 = sq(o.bstar);
    const double psign = std::cos(o.phiqn) * cospq + std::sin(o.phiqn) * sinpq;
    const double square_root = q + pfer * a.tfcos - P * tcos;
    const double dp_dcos_num = P + (sq(P) * tcos - psign * pfer * P * tfsin * tcos / tsin) / square_root;
    const double dp_dcos_den = ((nu + efer - E) * P / E + P * sq(tsin) - psign * pfer * tfsin * tsin) / square_root - tcos;
    const double dp_dcos = dp_dcos_num / dp_dcos_den;
    const double dp_dphi_num =
        pfer * P * tsin * tfsin * (std::cos(o.phiqn) * sinpq - std::sin(o.phiqn) * cospq) / square_root;
    const double dp_dphi_den = tcos + (pfer * tsin * tfsin * psign - P * sq(tsin) - (nu + efer - E) * P / E) / square_root;
    const double dp_dphi = dp_dphi_num / dp_dphi_den;
    const double dt_dcos_lab = 2. * (q * P + (q * tcos - nu * P / E) * dp_dcos);
    const double dt_dphi_lab = 2. * (q * tcos - nu * P / E) * dp_dphi;

    const double dpxdphi = P * tsin * (-sinpq + (g - 1.) * bx / b2 * (by * cospq - bx * sinpq)) +
                           ((o.phadcmx + g * bx * E) / P - g * bx * P / E) * dp_dphi;
    const double dpydphi = P * tsin * (cospq + (g - 1.) * by / b2 * (by * cospq - bx * sinpq)) +
                           ((o.phadcmy + g * by * E) / P - g * by * P / E) * dp_dphi;
    const double dpzdphi = P * (g - 1.) / b2 * bz * tsin * (by * cospq - bx * sinpq) +
                           ((o.phadcmz + g * bz * E) / P - g * bz * P / E) * dp_dphi;
    const double dpxdcos = -P * tcos / tsin * (cospq + (g - 1.) * bx / b2 * (bx * cospq + by * sinpq - bz * tsin / tcos)) +
                           ((o.phadcmx + g * bx * E) / P - g * bx * P / E) * dp_dcos;
    const double dpydcos = -P * tcos / tsin * (sinpq + (g - 1.) * by / b2 * (bx * cospq + by * sinpq - bz * tsin / tcos)) +
                           ((o.phadcmy + g * by * E) / P - g * by * P / E) * dp_dcos;
    const double dpzdcos = P * (1. - (g - 1.) / b2 * bz * tcos / tsin * (bx * cospq + by * sinpq - tsin / tcos * bz)) +
                           ((o.phadcmz + g * bz * E) / P - g * bz * P / E) * dp_dcos;

    const double dpxnewdphi = dpxdphi * c.x_x + dpydphi * c.x_y + dpzdphi * c.x_z;
    const double dpynewdphi = dpxdphi * c.y_x + dpydphi * c.y_y + dpzdphi * c.y_z;
    const double dphicmdphi = (dpynewdphi * c.phadcm_x - c.phadcm_y * dpxnewdphi) / (sq(c.phadcm_x) + sq(c.phadcm_y));
    const double dpxnewdcos = dpxdcos * c.x_x + dpydcos * c.x_y + dpzdcos * c.x_z;
    const double dpynewdcos = dpxdcos * c.y_x + dpydcos * c.y_y + dpzdcos * c.y_z;
    const double dphicmdcos = (dpynewdcos * c.phadcm_x - c.phadcm_y * dpxnewdcos) / (sq(c.phadcm_x) + sq(c.phadcm_y));

    o.jacobian = std::fabs(dt_dcos_lab * dphicmdphi - dt_dphi_lab * dphicmdcos);
    o.jac_old = 2 * (efer - 2 * pferz * pfer * E / P * tcos) * (q + pferz * pfer) * P /
                    (efer + nu - (q + pferz * pfer) * E / P * tcos) -
                2 * P * pfer;
}
}  // namespace

// Fortran: jacobians.f:transform_to_cm (l.1-282)
CmTransform transformToCm(const Event& vertex, const MainEvent& main, double pfer, double pferx, double pfery,
                          double pferz, double efer, std::ostream* log) {
    CmTransform o;
    const LabAngles a = labAngles(vertex, main, pferx, pfery, pferz);
    const QFrameFermi f = fermiInQFrame(vertex, pfer, pferx, pfery, pferz, o);
    boostToCm(vertex, a, f, pfer, efer, o, log);
    const CmAxes c = cmAxesAndPhi(o);
    cmJacobian(vertex, a, c, pfer, pferz, efer, o);
    return o;
}

}  // namespace reactions
}  // namespace simc
