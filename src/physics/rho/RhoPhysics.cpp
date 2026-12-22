// src/physics/rho/RhoPhysics.cpp — rho_physics.f:peerho, generate_rho.f:generate_rho, rho_decay.f:rho_decay:
// the rho cross section, the Breit-Wigner generation of the rho mass and its decay to pi+ pi- (one pion detected).
// See include/simc/physics/rho/RhoPhysics.h for the numerics and the Fortran findings (D-057).
#include "simc/physics/rho/RhoPhysics.h"

#include <cmath>
#include <cstdio>
#include <string>

#include "simc/core/Errors.h"
#include "simc/core/FortranLiterals.h"
#include "simc/core/SimcConstants.h"
#include "simc/core/SpectrometerId.h"
#include "simc/setup/KinematicsUtils.h"

namespace simc {
namespace rho {

namespace {
__extension__ typedef __float128 quad;
inline double sq(double x) { return x * x; }
using constants::pi;

// x/1.d+06 and x/1.d3 with a REAL(16) literal: binary128 division (__divtf3), rounded to REAL*8 on assignment.
inline double divQuad(double x, double d) { return static_cast<double>(static_cast<quad>(x) / static_cast<quad>(d)); }

// Fortran e12.3 / e10.2 / e12.4 edit descriptors for the fort.222 diagnostics (D-057 R7): 0.ddddE+xx right-aligned.
std::string fe(double v, int w, int d) {
    char buf[64];
    if (v == 0.0 || !std::isfinite(v)) {
        std::snprintf(buf, sizeof buf, "%*.*E", w, d, v);
        return buf;
    }
    int e = static_cast<int>(std::floor(std::log10(std::fabs(v)))) + 1;
    double m = v / std::pow(10.0, e);
    // rounding may carry to 1.0
    char mb[32];
    std::snprintf(mb, sizeof mb, "%.*f", d, std::fabs(m));
    if (mb[0] == '1') {
        ++e;
        m = v / std::pow(10.0, e);
        std::snprintf(mb, sizeof mb, "%.*f", d, std::fabs(m));
    }
    std::snprintf(buf, sizeof buf, "%s%s%c%c%02d", v < 0 ? "-" : "", mb, 'E', e < 0 ? '-' : '+', std::abs(e));
    std::string s(buf);
    if (static_cast<int>(s.size()) < w) s = std::string(static_cast<std::size_t>(w) - s.size(), ' ') + s;
    return s;
}
}  // namespace

double rhoR(double Q2) { return 0.33 * std::pow(Q2 / constants::Mrho2, 0.61); }

// ============================================================================================ peerho
namespace {
// Lab-frame kinematics of one peerho call (rho_physics.f names; s in GeV^2, t in (GeV/c)^2).
struct RhoLabKin {
    double tcos{0}, tsin{0}, tfcos{0}, tfsin{0}, epsi{0}, s{0}, nu_eq{0}, t{0};
};

// The two axes (x, y) of a frame, as the components new_x_* / new_y_* of rho_physics.f.
struct FrameAxes {
    double x_x{0}, x_y{0}, x_z{0}, y_x{0}, y_y{0}, y_z{0};
};

// The Fermi momentum in the 'q' system and the q-system axes.
struct QFrame {
    FrameAxes axes;
    double p_new_x{0}, p_new_y{0}, phiqn{0};
};

// Boost of the photon + struck nucleon system to the CM.
struct CmBoost {
    double bstar{0}, gstar{0}, bstarx{0}, bstary{0}, bstarz{0};
};

// CM momenta of q and of the rho, the CM axes (z along q*, y = q* x beam*) and the rho angles.
struct CmFrame {
    double qstarx{0}, qstary{0}, qstarz{0}, qstar{0};
    double ppicmx{0}, ppicmy{0}, ppicmz{0}, ppicm{0};
    FrameAxes axes;
    double ppicm_newx{0}, ppicm_newy{0};
    double thetacm{0}, phicm{0};
};

// Fortran: rho_physics.f:peerho (l.88-93): energy of the struck nucleon
double struckNucleonEnergy(const PeerhoConfig& cfg, FermiMomentum& f) {
    double efer;
    if (cfg.efer_from_common) {
        // FORTRAN-BUG(D-057 F6): original Fortran rho_physics.f:88-92: `efer = sqrt(pfer**2+targ%Mtar_struck**2)`,
        // `if(doing_deutpi.or.doing_hepi) then efer = targ%M-sqrt(Mn2+pfer**2) ...` (efer is COMMON /pfermi/, so the
        // on-shell value is also written back); corrected because the comment (l.83-86) asks for "the same assumptions
        // that go into calculating the pion angle/momentum (in event.f)", but the test uses the PION flags, which are
        // never set in a rho run: D/3He rho events were generated with the off-shell efer of event.f:366-371. The
        // COMMON efer of the generation is used (and kept). Identical for H (pfer = 0).
        efer = f.efer;
    } else {
        const double pfer = f.pfer;
        efer = std::sqrt(sq(pfer) + sq(cfg.Mtar_struck));
        if (cfg.doing_deutpi || cfg.doing_hepi) {
            efer = cfg.targ_M - std::sqrt(constants::Mn2 + sq(pfer));
            if (cfg.doing_hepi) efer = efer - constants::Mp;
        }
        f.efer = efer;   // COMMON /pfermi/ efer is overwritten (Fortran)
    }
    return efer;
}

// Fortran: rho_physics.f:peerho (l.99-117): angles of the rho and of pfer to q, epsilon, s and t; writes main%w and
// main%t in GeV units
RhoLabKin labKinematics(const Event& vertex, const FermiMomentum& f, double efer, MainEvent& main) {
    using constants::Mrho2;
    const double pfer = f.pfer;
    RhoLabKin k;
    // l.99-105
    k.tcos = vertex.up.x * vertex.uq.x + vertex.up.y * vertex.uq.y + vertex.up.z * vertex.uq.z;
    if (k.tcos - 1. > 0. && k.tcos - 1. < 1.e-8) k.tcos = 1.0;
    k.tsin = std::sqrt(1. - sq(k.tcos));

    k.tfcos = f.pferx * vertex.uq.x + f.pfery * vertex.uq.y + f.pferz * vertex.uq.z;
    if (k.tfcos - 1. > 0. && k.tfcos - 1. < 1.e-8) k.tfcos = 1.0;
    k.tfsin = std::sqrt(1. - sq(k.tfcos));

    // l.107: `2*(...)`: integer 2
    k.epsi = 1. / (1. + 2. * (1. + sq(vertex.nu) / vertex.Q2) * sq(std::tan(vertex.e.theta / 2.)));

    // l.109-117
    k.s = sq(vertex.nu + efer) - sq(vertex.q + pfer * k.tfcos) - sq(pfer * k.tfsin);
    k.nu_eq = (k.s - (sq(efer) - sq(pfer))) / 2. / (efer - pfer * k.tfcos);   // equiv. photon energy (unused)

    k.s = k.s / 1.e6;   // (GeV)**2
    // FORTRAN-QUIRK(D-057 F7): main%w and main%t are overwritten in GeV units.
    main.reaction.w = std::sqrt(k.s);

    // FORTRAN-DIFF-CANDIDATE(D-057 F7): t (and tmin, l.233) use the nominal Mrho2, not the Breit-Wigner mass of the
    // event. Question: intended (model defined at the pole mass) or should Mh2 be used as in complete_ev's main%t?
    k.t = vertex.Q2 - Mrho2 + 2. * vertex.nu * vertex.p.E - 2. * vertex.p.P * vertex.q * k.tcos;
    k.t = k.t / 1.e6;   // (GeV/c)**2
    main.reaction.t = k.t;
    return k;
}

// Fortran: rho_physics.f:peerho (l.129-154): pfer in the 'q' system (replay coordinates x = right, y = down)
QFrame fermiInQFrame(const Event& vertex, const FermiMomentum& f) {
    const double pfer = f.pfer;
    const double qx = -vertex.uq.y;
    const double qy = vertex.uq.x;
    const double qz = vertex.uq.z;
    const double px = -f.pfery;
    const double py = f.pferx;
    const double pz = f.pferz;

    QFrame q;
    FrameAxes& a = q.axes;
    double dummy = std::sqrt((sq(qx) + sq(qy)) * (sq(qx) + sq(qy) + sq(qz)));
    a.x_x = -qx * qz / dummy;
    a.x_y = -qy * qz / dummy;
    a.x_z = (sq(qx) + sq(qy)) / dummy;

    dummy = std::sqrt(sq(qx) + sq(qy));
    a.y_x = qy / dummy;
    a.y_y = -qx / dummy;
    a.y_z = 0.0;

    q.p_new_x = pfer * (px * a.x_x + py * a.x_y + pz * a.x_z);
    q.p_new_y = pfer * (px * a.y_x + py * a.y_y + pz * a.y_z);

    if (q.p_new_x == 0.)
        q.phiqn = 0.;
    else
        q.phiqn = std::atan2(q.p_new_y, q.p_new_x);
    if (q.phiqn < 0.) q.phiqn = q.phiqn + 2. * pi;
    return q;
}

// Fortran: rho_physics.f:peerho (l.163-168): boost of the photon + struck nucleon system
CmBoost cmBoost(const Event& vertex, const RhoLabKin& k, const QFrame& qf, double efer, double pfer) {
    CmBoost b;
    b.bstar = std::sqrt(sq(vertex.q + pfer * k.tfcos) + sq(pfer * k.tfsin)) / (efer + vertex.nu);
    b.gstar = 1. / std::sqrt(1. - sq(b.bstar));

    b.bstarz = (vertex.q + pfer * k.tfcos) / (efer + vertex.nu);
    b.bstarx = qf.p_new_x / (efer + vertex.nu);
    b.bstary = qf.p_new_y / (efer + vertex.nu);
    return b;
}

// Fortran: rho_physics.f:peerho (l.198-218): CM axes y = qcm x pbeamcm, x = y x qcm (z = qcm)
FrameAxes cmAxes(const CmFrame& c, double pbeamcmx, double pbeamcmy, double pbeamcmz) {
    const double qstarx = c.qstarx, qstary = c.qstary, qstarz = c.qstarz;
    FrameAxes a;
    double dummy = std::sqrt(sq(qstary * pbeamcmz - qstarz * pbeamcmy) + sq(qstarz * pbeamcmx - qstarx * pbeamcmz) +
                             sq(qstarx * pbeamcmy - qstary * pbeamcmx));
    a.y_x = (qstary * pbeamcmz - qstarz * pbeamcmy) / dummy;
    a.y_y = (qstarz * pbeamcmx - qstarx * pbeamcmz) / dummy;
    a.y_z = (qstarx * pbeamcmy - qstary * pbeamcmx) / dummy;

    dummy = std::sqrt(sq(a.y_y * qstarz - a.y_z * qstary) + sq(a.y_z * qstarx - a.y_x * qstarz) +
                      sq(a.y_x * qstary - a.y_y * qstarx));
    a.x_x = (a.y_y * qstarz - a.y_z * qstary) / dummy;
    a.x_y = (a.y_z * qstarx - a.y_x * qstarz) / dummy;
    a.x_z = (a.y_x * qstary - a.y_y * qstarx) / dummy;
    return a;
}

// Fortran: rho_physics.f:peerho (l.158-228): q, rho and beam to the CM, the CM axes, theta_cm and phi_cm; writes
// main%pcm, main%thetacm, main%phicm
CmFrame cmFrame(const Event& vertex, const RhoLabKin& k, const QFrame& qf, const CmBoost& b, double cospq,
                double sinpq, MainEvent& main) {
    // l.158-161: beam in the 'q' system
    const double pbeam = std::sqrt(sq(vertex.Ein) - constants::Me2);
    const double beam_newx = pbeam * qf.axes.x_z;
    const double beam_newy = pbeam * qf.axes.y_z;
    const double beam_newz = pbeam * vertex.uq.z;

    CmFrame c;
    // l.172-174: virtual photon to the CM
    const double zero = 0.e0;
    const LorenResult Lq = Loren(b.gstar, b.bstarx, b.bstary, b.bstarz, vertex.nu, zero, zero, vertex.q);
    c.qstarx = Lq.pxf, c.qstary = Lq.pyf, c.qstarz = Lq.pzf, c.qstar = Lq.pf1;

    // l.178-184: rho to the CM
    const double ppiz = vertex.p.P * k.tcos;
    const double ppix = vertex.p.P * k.tsin * cospq;
    const double ppiy = vertex.p.P * k.tsin * sinpq;
    const LorenResult Lp = Loren(b.gstar, b.bstarx, b.bstary, b.bstarz, vertex.p.E, ppix, ppiy, ppiz);
    c.ppicmx = Lp.pxf, c.ppicmy = Lp.pyf, c.ppicmz = Lp.pzf, c.ppicm = Lp.pf1;
    c.thetacm = std::acos((c.ppicmx * c.qstarx + c.ppicmy * c.qstary + c.ppicmz * c.qstarz) / c.ppicm / c.qstar);
    main.reaction.pcm = c.ppicm;

    // l.188-189: beam to the CM
    const LorenResult Lb = Loren(b.gstar, b.bstarx, b.bstary, b.bstarz, vertex.Ein, beam_newx, beam_newy, beam_newz);
    c.axes = cmAxes(c, Lb.pxf, Lb.pyf, Lb.pzf);
    const FrameAxes& a = c.axes;
    // new_z = qstar / |qstar| only enters ppicm_newz, which is used in the commented-out dcoscm lines (l.370-371)
    c.ppicm_newx = c.ppicmx * a.x_x + c.ppicmy * a.x_y + c.ppicmz * a.x_z;
    c.ppicm_newy = c.ppicmx * a.y_x + c.ppicmy * a.y_y + c.ppicmz * a.y_z;

    // l.220-228 (sintcm, costcm, sinto2cm, costo2cm are unused)
    c.phicm = std::atan2(c.ppicm_newy, c.ppicm_newx);
    if (c.phicm < 0.) c.phicm = 2. * fortran_literals::pi_rho_physics + c.phicm;   // FORTRAN-QUIRK: 3.141592654
    main.reaction.thetacm = c.thetacm;
    main.reaction.phicm = c.phicm;
    return c;
}

// Fortran: rho_physics.f:peerho (l.233-285): tmin, t', sigma_T(W, Q2) x (1 + eps R), the coherence-length slope b and
// the CM cross section sig [ub/MeV^2/sr]; fort.222 diagnostics for R < 0 and sigt < 0
double cmCrossSection(const Event& vertex, const RhoLabKin& k, const CmFrame& c, double mg, PeerhoTrace& tr,
                      std::ostream* diag) {
    using constants::Mrho2;
    const double Q2_g = vertex.Q2 / 1000000.;
    // l.233-238: tmin (overall minus sign: t above is -t)
    tr.tmin = -(sq((-Q2_g - Mrho2 / 1.e6 - sq(mg) + sq(mg)) / (2. * std::sqrt(k.s))) - sq((c.qstar - c.ppicm) / 1000.));
    tr.tprime = std::fabs(k.t - tr.tmin);

    // l.242: W dependence from photoproduction data
    tr.sig0 = 41.263 / std::pow(vertex.nu / 1000.0, 0.4765);   // microbarns

    // l.250-254
    tr.R = 0.33 * std::pow(vertex.Q2 / Mrho2, 0.61);
    if (tr.R < 0.) {
        if (diag) *diag << "r" << fe(tr.R, 12, 3) << fe(vertex.Q2, 12, 3) << fe(Mrho2, 12, 3) << "\n";
        tr.R = 0.;
    }

    // l.259-264
    tr.sigt = tr.sig0 * (1.0 + k.epsi * tr.R) * std::pow(Mrho2 / (vertex.Q2 + Mrho2), 2.575);
    if (tr.sigt < 0.) {
        if (diag)
            *diag << "sigt" << fe(tr.sigt, 12, 3) << fe(tr.sig0, 12, 3) << fe(k.epsi, 12, 3) << fe(tr.R, 12, 3)
                  << fe(Mrho2, 12, 3) << fe(vertex.Q2, 12, 3) << "\n";
        tr.sigt = 0.;
    }

    // l.269-276: b parameter from the coherence length c*delta tau [fm]
    tr.cdeltatau = constants::hbarc / (std::sqrt(sq(vertex.nu) + vertex.Q2 + Mrho2) - vertex.nu);
    if (tr.cdeltatau < 2.0) {
        tr.brho = 4.4679 + 8.6106 * std::log10(tr.cdeltatau);
        if (tr.brho < 1.0) tr.brho = 1.0;
    } else {
        tr.brho = 7.0;
    }

    // l.278-285
    tr.sig219 = tr.sigt * tr.brho * std::exp(-tr.brho * tr.tprime) / 2.0 / pi;   // ub/GeV**2/rad
    double sig = divQuad(tr.sig219, 1.e6);   // sig219/1.d+06: REAL(16) literal
    sig = sig * 2. * c.qstar * c.ppicm;
    return sig;
}

// Fortran: rho_physics.f:peerho (l.289-297): virtual photon flux (0 with a fort.222 line if not positive)
double photonFlux(const Event& vertex, const RhoLabKin& k, double efer, double pfer, double Mts, std::ostream* diag) {
    const double Q2_g = vertex.Q2 / 1000000.;
    const double mg = Mts / 1000.;
    double gtpr = constants::alpha / 2. / (pi * pi) * vertex.e.E / vertex.Ein * (k.s - sq(mg)) / 2. /
                  ((efer - pfer * k.tfcos) / 1000.) / Q2_g / (1. - k.epsi);
    if (gtpr <= 0.) {
        if (diag)
            *diag << "gtpr" << fe(gtpr, 10, 2) << fe(efer, 10, 2) << fe(pfer, 10, 2) << fe(vertex.Ein, 10, 2)
                  << fe(k.s, 10, 2) << fe(Mts, 10, 2) << fe(k.tfcos, 10, 2) << fe(Q2_g, 10, 2) << "\n";
        gtpr = 0.;
    }
    return gtpr;
}

// Lab derivatives of the rho momentum and of t with respect to cos(theta) and phi.
struct LabDerivatives {
    double dp_dcos{0}, dp_dphi{0}, dt_dcos_lab{0}, dt_dphi_lab{0};
};

// Fortran: rho_physics.f:peerho (l.306-324): dp/dcos, dp/dphi, dt/dcos, dt/dphi in the lab
LabDerivatives labDerivatives(const Event& vertex, const RhoLabKin& k, double phiqn, double efer, double pfer,
                              double cospq, double sinpq) {
    const double tcos = k.tcos, tsin = k.tsin, tfcos = k.tfcos, tfsin = k.tfsin;
    const double psign = std::cos(phiqn) * cospq + std::sin(phiqn) * sinpq;
    const double P = vertex.p.P, E = vertex.p.E;
    LabDerivatives d;

    const double square_root = vertex.q + pfer * tfcos - P * tcos;
    const double dp_dcos_num = P + (sq(P) * tcos - psign * pfer * P * tfsin * tcos / tsin) / square_root;
    const double dp_dcos_den =
        ((vertex.nu + efer - E) * P / E + P * sq(tsin) - psign * pfer * tfsin * tsin) / square_root - tcos;
    d.dp_dcos = dp_dcos_num / dp_dcos_den;

    const double dp_dphi_num =
        pfer * P * tsin * tfsin * (std::cos(phiqn) * sinpq - std::sin(phiqn) * cospq) / square_root;
    const double dp_dphi_den = tcos + (pfer * tsin * tfsin * psign - P * sq(tsin) - (vertex.nu + efer - E) * P / E) /
                                          square_root;
    d.dp_dphi = dp_dphi_num / dp_dphi_den;

    d.dt_dcos_lab = 2. * (vertex.q * P + (vertex.q * tcos - vertex.nu * P / E) * d.dp_dcos);
    d.dt_dphi_lab = 2. * (vertex.q * tcos - vertex.nu * P / E) * d.dp_dphi;
    return d;
}

// Fortran: rho_physics.f:peerho (l.329-379): dphicm/dphi and dphicm/dcos(theta), and the Jacobian
// |dt/dcos dphicm/dphi - dt/dphi dphicm/dcos|
double rhoJacobian(const Event& vertex, const RhoLabKin& k, const CmBoost& b, const CmFrame& c,
                   const LabDerivatives& d, double cospq, double sinpq) {
    const double tcos = k.tcos, tsin = k.tsin;
    const double P = vertex.p.P, E = vertex.p.E;
    const double gstar = b.gstar, bstarx = b.bstarx, bstary = b.bstary, bstarz = b.bstarz;
    const double ppicmx = c.ppicmx, ppicmy = c.ppicmy, ppicmz = c.ppicmz;
    const double dp_dphi = d.dp_dphi, dp_dcos = d.dp_dcos;
    // l.329-353
    const double bs2 = sq(b.bstar);
    const double dpxdphi = P * tsin * (-sinpq + (gstar - 1.) * bstarx / bs2 * (bstary * cospq - bstarx * sinpq)) +
                           ((ppicmx + gstar * bstarx * E) / P - gstar * bstarx * P / E) * dp_dphi;
    const double dpydphi = P * tsin * (cospq + (gstar - 1.) * bstary / bs2 * (bstary * cospq - bstarx * sinpq)) +
                           ((ppicmy + gstar * bstary * E) / P - gstar * bstary * P / E) * dp_dphi;
    const double dpzdphi = P * (gstar - 1.) / bs2 * bstarz * tsin * (bstary * cospq - bstarx * sinpq) +
                           ((ppicmz + gstar * bstarz * E) / P - gstar * bstarz * P / E) * dp_dphi;

    const double dpxdcos =
        -P * tcos / tsin * (cospq + (gstar - 1.) * bstarx / bs2 * (bstarx * cospq + bstary * sinpq - bstarz * tsin / tcos)) +
        ((ppicmx + gstar * bstarx * E) / P - gstar * bstarx * P / E) * dp_dcos;
    const double dpydcos =
        -P * tcos / tsin * (sinpq + (gstar - 1.) * bstary / bs2 * (bstarx * cospq + bstary * sinpq - bstarz * tsin / tcos)) +
        ((ppicmy + gstar * bstary * E) / P - gstar * bstary * P / E) * dp_dcos;
    const double dpzdcos =
        P * (1. - (gstar - 1.) / bs2 * bstarz * tcos / tsin * (bstarx * cospq + bstary * sinpq - tsin / tcos * bstarz)) +
        ((ppicmz + gstar * bstarz * E) / P - gstar * bstarz * P / E) * dp_dcos;

    // l.355-367
    const FrameAxes& a = c.axes;
    const double ppicm_newx = c.ppicm_newx, ppicm_newy = c.ppicm_newy;
    const double dpxnewdphi = dpxdphi * a.x_x + dpydphi * a.x_y + dpzdphi * a.x_z;
    const double dpynewdphi = dpxdphi * a.y_x + dpydphi * a.y_y + dpzdphi * a.y_z;
    const double dphicmdphi = (dpynewdphi * ppicm_newx - ppicm_newy * dpxnewdphi) / (sq(ppicm_newx) + sq(ppicm_newy));

    const double dpxnewdcos = dpxdcos * a.x_x + dpydcos * a.x_y + dpzdcos * a.x_z;
    const double dpynewdcos = dpxdcos * a.y_x + dpydcos * a.y_y + dpzdcos * a.y_z;
    const double dphicmdcos = (dpynewdcos * ppicm_newx - ppicm_newy * dpxnewdcos) / (sq(ppicm_newx) + sq(ppicm_newy));
    // (dpznewdphi, dpznewdcos: only in the commented-out lines l.370-371)

    // l.373-379
    return std::fabs(d.dt_dcos_lab * dphicmdphi - d.dt_dphi_lab * dphicmdcos);
}

// Fortran: rho_physics.f:peerho (l.376-379): johnjac
double johnJacobian(const Event& vertex, const RhoLabKin& k, const FermiMomentum& f, double efer) {
    const double pfer = f.pfer, pferz = f.pferz;
    const double P = vertex.p.P, E = vertex.p.E;
    return 2. * (efer - 2. * pferz * pfer * E / P * k.tcos) * (vertex.q + pferz * pfer) * P /
               (efer + vertex.nu - (vertex.q + pferz * pfer) * E / P * k.tcos) -
           2. * P * pfer;
}
}  // namespace

// Fortran: rho_physics.f:peerho (l.1-402). The steps: struck-nucleon energy, lab kinematics, q frame, CM boost and
// CM frame, CM cross section, photon flux, Jacobians, sigma = flux x sig (the Jacobian is not applied).
double peerho(const Event& vertex, MainEvent& main, const PeerhoConfig& cfg, std::ostream* diag, PeerhoTrace* trace) {
    FermiMomentum& f = main.fermi;   // COMMON /pfermi/
    const double pfer = f.pfer;
    const double Mts = cfg.Mtar_struck;
    PeerhoTrace tr;

    // l.77-81
    const double cospq = std::cos(main.reaction.phi_pq);
    const double sinpq = std::sin(main.reaction.phi_pq);

    const double efer = struckNucleonEnergy(cfg, f);
    const RhoLabKin k = labKinematics(vertex, f, efer, main);
    const QFrame qf = fermiInQFrame(vertex, f);
    const CmBoost b = cmBoost(vertex, k, qf, efer, pfer);
    const CmFrame c = cmFrame(vertex, k, qf, b, cospq, sinpq, main);
    const double sig = cmCrossSection(vertex, k, c, Mts / 1000., tr, diag);
    const double gtpr = photonFlux(vertex, k, efer, pfer, Mts, diag);
    // l.299-300 (s5lab is not used)
    const double factor = Mts / (Mts + vertex.nu - vertex.q * vertex.p.E / vertex.p.P * k.tcos);
    const LabDerivatives d = labDerivatives(vertex, k, qf.phiqn, efer, pfer, cospq, sinpq);
    const double jacobian = rhoJacobian(vertex, k, b, c, d, cospq, sinpq);
    main.reaction.davejac = jacobian;
    main.reaction.johnjac = johnJacobian(vertex, k, f, efer);

    // l.383-395: davesig = gtpr*sig (the jacobian is NOT applied, l.381 is commented out)
    const double davesig = gtpr * sig;
    double sigma_eerho = divQuad(davesig, 1.e3);   // davesig/1.d3: REAL(16) literal; ub/GeV-sr --> ub/MeV-sr
    bool crazy = false;
    // FORTRAN-BUG(D-057 F20): original Fortran rho_physics.f:388-389 `if(sigma_eerho.gt.1.E10.or.sigma_eerho.lt.0.)`:
    // a NaN cross section (e.g. s < 0) passes the guard; corrected because the guard is meant to remove unphysical
    // values: NaN is set to 0 too (PeerhoConfig::nan_guard).
    if (sigma_eerho > 1.E10 || sigma_eerho < 0. || (cfg.nan_guard && std::isnan(sigma_eerho))) {
        if (diag) *diag << "crazy sigma_rho" << fe(gtpr, 12, 4) << fe(sig, 12, 4) << fe(sigma_eerho, 12, 4) << "\n";
        sigma_eerho = 0.;
        crazy = true;
    }
    main.output.sigcm = sig;   // sig_cm

    if (trace) {
        tr.efer = efer;
        tr.tcos = k.tcos;
        tr.tsin = k.tsin;
        tr.tfcos = k.tfcos;
        tr.tfsin = k.tfsin;
        tr.epsi = k.epsi;
        tr.s = k.s;
        tr.nu_eq = k.nu_eq;
        tr.t = k.t;
        tr.qstar = c.qstar;
        tr.ppicm = c.ppicm;
        tr.thetacm = c.thetacm;
        tr.phicm = c.phicm;
        tr.phiqn = qf.phiqn;
        tr.sig = sig;
        tr.gtpr = gtpr;
        tr.factor = factor;
        tr.jacobian = jacobian;
        tr.johnjac = main.reaction.johnjac;
        tr.davesig = davesig;
        tr.crazy = crazy;
        *trace = tr;
    }
    return sigma_eerho;
}

// ============================================================================================ generate_rho
// Fortran: generate_rho.f:generate_rho (l.1-128)
GenerateRhoResult generateRho(Event& vertex, const FermiMomentum& pf, RhoMassState& hadronMass, double& ntup_rhomass,
                              const GenerateRhoConfig& cfg, IRandom& rng) {
    GenerateRhoResult res;
    const double efer = pf.efer, pfer = pf.pfer;

    // l.49-56
    const double nu = vertex.nu;
    const double Q2 = vertex.Q2;
    const double q = vertex.q;
    const double qux = vertex.uq.x;
    const double quy = vertex.uq.y;
    const double quz = vertex.uq.z;

    // l.59-69: velocity of the photon-nucleon CM (minus sign: boost from the CM back to the lab)
    const double bx = -(q * qux + pf.pferx * pfer) / (nu + efer);
    const double by = -(q * quy + pf.pfery * pfer) / (nu + efer);
    const double bz = -(q * quz + pf.pferz * pfer) / (nu + efer);

    const double betacm = std::sqrt(sq(bx) + sq(by) + sq(bz));
    if (betacm > 1.0) {
        res.success = false;
        return res;
    }
    const double gammacm = 1. / std::sqrt(1.0 - sq(betacm));

    // l.72. FORTRAN-DIFF-CANDIDATE(D-057 F5): "W2 in cm - including possible Fermi motion effects", but the
    // -2 q.pfer - pfer**2 terms of (nu+efer)**2 - |q+pfer|**2 are missing (D/3He only; the boost above includes them).
    // Question: intended approximation? Kept.
    const double s = -Q2 + sq(efer) + 2. * nu * efer;

    // l.75-80: non-relativistic Breit-Wigner rho mass (Gamma = 150.2 MeV, cut at +-500 MeV)
    hadronMass.Mh = constants::Mrho;
    hadronMass.Mh = hadronMass.Mh + 0.5 * 150.2 * std::tan((2. * rng.uniform() - 1.) * std::atan(2. * 500. / 150.2));
    res.n_uniform = 1;
    hadronMass.Mh2 = hadronMass.Mh * hadronMass.Mh;
    ntup_rhomass = hadronMass.Mh;
    if (cfg.mh2_final_fixed) {
        // FORTRAN-BUG(D-057 F3): original Fortran generate_rho.f:80: `Mh2_final = Mh`; corrected because Mh2_final is
        // a mass squared (dbase.f:222, rho_decay.f:151). Not observable in a run (simc.f:174 / rho_decay reset it).
        hadronMass.Mh2_final = hadronMass.Mh2;
    } else {
        hadronMass.Mh2_final = hadronMass.Mh;
    }

    // l.82-90
    const double Erhocm = (s + hadronMass.Mh2 - sq(cfg.Mrec_struck)) / 2. / std::sqrt(s);
    if (Erhocm < hadronMass.Mh) {
        res.success = false;
        return res;
    }
    const double Prhocm = std::sqrt(sq(Erhocm) - hadronMass.Mh2);

    // l.94-101: flat in phi and cos(theta) in the CM
    const double rph = rng.uniform() * 2. * pi;
    const double rth1 = rng.uniform() * 2. - 1.;
    res.n_uniform = 3;
    const double rth = std::acos(rth1);

    const double pxr = Prhocm * std::sin(rth) * std::cos(rph);
    const double pyr = Prhocm * std::sin(rth) * std::sin(rph);
    const double pzr = Prhocm * std::cos(rth);
    const double er = Erhocm;

    // l.109: boost to the lab
    const LorenResult L = Loren(gammacm, bx, by, bz, er, pxr, pyr, pzr);
    const double ef = L.ef1, pxf = L.pxf, pyf = L.pyf, pzf = L.pzf, pfm = L.pf1;

    // l.112-124
    vertex.p.delta = 100. * (pfm / cfg.spec_p_P - 1.);
    vertex.p.P = pfm;
    vertex.p.E = ef;
    vertex.up.x = pxf / pfm;
    vertex.up.y = pyf / pfm;
    vertex.up.z = pzf / pfm;
    // "These aren't really used for anything": lab theta and phi
    vertex.p.xptar = std::acos(pzf / pfm);
    vertex.p.yptar = std::atan2(pyf, pxf);

    res.success = true;
    return res;
}

// ============================================================================================ rho_decay
namespace {
// Decay angles of the pion in the rho rest frame (lab z and x axes).
struct DecayAngles {
    double rph{0}, rth{0};
};

// Fortran: rho_decay.f:rho_decay (l.57-64): phi* flat; cos(theta*) by accept-reject from sin**2 + 2 eps R cos**2.
// FORTRAN-DIFF-CANDIDATE(D-057 F8): theta*, phi* are taken w.r.t. the LAB z and x axes in the rho rest frame (the
// pion is boosted with -beta*up below), not w.r.t. the helicity axis (rho direction in the photon-nucleon CM) in
// which sin**2 + 2 eps R cos**2 is the s-channel-helicity-conserving decay distribution. Question: intended
// approximation? Kept.
DecayAngles drawDecayAngles(double epsilon, double R_rho, IRandom& rng, RhoDecayResult& res) {
    DecayAngles a;
    a.rph = rng.uniform() * 2. * pi;
    res.n_uniform = 1;
    for (;;) {
        const double rth1 = rng.uniform() * 2. - 1.;
        a.rth = std::acos(rth1);
        const double norm = (1.0 + 2.0 * epsilon * R_rho) * rng.uniform();
        res.n_uniform += 2;
        ++res.n_trials;
        const double dist = sq(std::sin(a.rth)) + 2.0 * epsilon * R_rho * sq(std::cos(a.rth));
        if (!(dist < norm)) break;   // `if(dist.lt.norm) goto 100`
    }
    return a;
}

// Fortran: rho_decay.f:rho_decay (l.69-84): the pion in the rho rest frame (E* = rhomass/2, er >= Mpi checked by the
// caller), boosted to the lab with -beta*up
LorenResult boostDecayPion(const Event& orig, double beta, double gamma, double er, const DecayAngles& a) {
    const double pr = std::sqrt(sq(er) - constants::Mpi2);
    const double pxr = pr * std::sin(a.rth) * std::cos(a.rph);
    const double pyr = pr * std::sin(a.rth) * std::sin(a.rph);
    const double pzr = pr * std::cos(a.rth);

    const double bx = -beta * orig.up.x;
    const double by = -beta * orig.up.y;
    const double bz = -beta * orig.up.z;
    return Loren(gamma, bx, by, bz, er, pxr, pyr, pzr);
}

// Fortran: rho_decay.f:rho_decay (l.92-106): pz' of the pion in the spectrometer frame (rotation by theta_spec about
// x); `right` is set for the beam-right arms. STOP for an unknown arm.
double pionAlongSpectrometer(const LorenResult& L, const RhoDecayConfig& cfg, bool& right) {
    const int arm = cfg.hadron_arm;
    right = Is(arm, SpectrometerId::HMS) || Is(arm, SpectrometerId::HRSR);
    const bool left = Is(arm, SpectrometerId::SOS) || Is(arm, SpectrometerId::HRSL) || Is(arm, SpectrometerId::SHMS);
    const double th = cfg.spec_p_theta;
    if (right) return L.pzf * std::cos(th) - L.pyf * std::sin(th);
    if (left) return L.pzf * std::cos(th) + L.pyf * std::sin(th);
    throw FortranStop("rho_decay.f:97-98: Unknown spectrometer setup dude! (hadron_arm = " + std::to_string(arm) + ")");
}

// Out-of-plane and in-plane angles of the pion relative to the spectrometer.
struct PionSpecAngles {
    double th_oop{0}, th_inp{0};
};

// Fortran: rho_decay.f:rho_decay (l.110-128): xptar and yptar angles.
// FORTRAN-DIFF-CANDIDATE(D-057 F10): xptar = tan(th_oop) = px/sqrt(py**2+pz**2) is dx/dz' * cos(in-plane offset)
// (the exact spectrometer slope is px/pz'). Question: approximation accepted? Kept.
PionSpecAngles pionSpectrometerAngles(const LorenResult& L, const RhoDecayConfig& cfg, bool right) {
    const double pxf = L.pxf, pyf = L.pyf, pzf = L.pzf, pf = L.pf1;
    const double th = cfg.spec_p_theta;
    PionSpecAngles a;
    a.th_oop = std::asin(pxf / pf);
    double cos_th_inp = pzf / pf / std::cos(a.th_oop);
    if (cfg.acos_clamp) {
        // FORTRAN-BUG(D-057 F21): original Fortran rho_decay.f:111-112: `cos_th_inp = pzf/pf/cos(th_oop)`,
        // `th_inp = acos(cos_th_inp)`; corrected because rounding can push the argument above 1 for a pion in the
        // x-z plane: acos gives NaN, the NaN yptar passes every later test (mc_shms, pass_cuts) and the event
        // contributes with a NaN reconstruction (1 per 1e5 events). The argument is clamped to [-1, 1].
        if (cos_th_inp > 1.0) cos_th_inp = 1.0;
        if (cos_th_inp < -1.0) cos_th_inp = -1.0;
    }
    double th_inp = std::acos(cos_th_inp);
    if (right) {
        if (pyf < 0.0)
            th_inp = th - th_inp;
        else
            th_inp = th + th_inp;
    } else {
        if (pyf > 0.0)
            th_inp = th_inp - th;
        else if (cfg.yptar_sign_fixed)
            // FORTRAN-BUG(D-057 F9): original Fortran rho_decay.f:123-124: `th_inp = th_inp + spec%p%theta` for a
            // beam-left arm and a pion on the far side of the beam (pyf <= 0); corrected because the in-plane offset
            // from the spectrometer axis is then -(alpha + theta_spec) (the right-arm branch, l.115-119, gets the
            // sign right): yptar had the wrong sign. These pions are far outside the acceptance (|yptar| >= tan
            // theta_spec); only the .geni/.hist P-arm entries and orig%p%theta/phi of such tries change.
            th_inp = -(th_inp + th);
        else
            th_inp = th_inp + th;
    }
    a.th_inp = th_inp;
    return a;
}

// Fortran: rho_decay.f:rho_decay (l.138-157): the decay pion replaces the rho in `orig`; hadronMass gets the pion mass
void storeDecayPion(Event& orig, const LorenResult& L, const PionSpecAngles& a, double p_spec, RhoMassState& hadronMass,
                    const RhoDecayConfig& cfg, std::ostream* log) {
    const double pf = L.pf1;
    orig.up.x = L.pxf / pf;
    orig.up.y = L.pyf / pf;
    orig.up.z = L.pzf / pf;
    orig.p.xptar = std::tan(a.th_oop);
    orig.p.yptar = std::tan(a.th_inp);
    orig.p.delta = 100. * (pf / p_spec - 1.);
    orig.p.P = pf;

    hadronMass.Mh = constants::Mpi;
    hadronMass.Mh2 = constants::Mpi2;
    hadronMass.Mh2_final = hadronMass.Mh2;

    orig.p.E = std::sqrt(sq(orig.p.P) + hadronMass.Mh2);

    PhysicsAngles(cfg.spec_p_theta, cfg.spec_p_phi, orig.p.xptar, orig.p.yptar, orig.p.theta, orig.p.phi, log);
}
}  // namespace

// Fortran: rho_decay.f:rho_decay (l.1-160)
RhoDecayResult rhoDecay(Event& orig, double p_spec, double epsilon, bool success_in, RhoMassState& hadronMass,
                        OutputExtras& output, const RhoDecayConfig& cfg, IRandom& rng, std::ostream* log) {
    RhoDecayResult res;
    res.success = success_in;   // FORTRAN-QUIRK(D-057 F2): never set to .true. by rho_decay

    // l.48: R = sigma_L/sigma_T (the same parameterisation as rho_physics.f:250)
    const double R_rho = 0.33 * std::pow(orig.Q2 / constants::Mrho2, 0.61);

    // l.51-54 (dlen = ctaurho*beta*gamma is not used, D-057 F22)
    const double ph = orig.p.P;
    const double beta = ph / std::sqrt(sq(ph) + hadronMass.Mh2);
    const double gamma = 1. / std::sqrt(1. - beta * beta);

    const DecayAngles ang = drawDecayAngles(epsilon, R_rho, rng, res);
    output.rhotheta = ang.rth;   // l.66

    // l.69-72
    const double er = output.rhomass / 2.0;
    if (er < constants::Mpi) {
        res.success = false;
        return res;
    }
    const LorenResult L = boostDecayPion(orig, beta, gamma, er, ang);

    bool right = false;
    if (pionAlongSpectrometer(L, cfg, right) < 0.0) {
        res.success = false;
        return res;
    }
    const PionSpecAngles a = pionSpectrometerAngles(L, cfg, right);

    // l.132-136 ("This should never happen!!!"; unreachable after the pzprime test, D-057 F22)
    if ((a.th_inp > pi / 2.) || (a.th_oop > pi / 2.)) {
        if (log) *log << " Decay pion going backwards - fahgettaboutit!\n";
        res.success = false;
        return res;
    }

    storeDecayPion(orig, L, a, p_spec, hadronMass, cfg, log);
    return res;
}

}  // namespace rho
}  // namespace simc
