// src/physics/sidis/SidisCrossSection.cpp — semi_physics.f (peepiX, slacemcfit, Rhad_global): the SIDIS cross section
// (PDFs x fragmentation functions with a Gaussian pt2 dependence, the radiative-tail F1/F2 fits, R = sigma_L/sigma_T).
// See include/simc/physics/sidis/SidisCrossSection.h. REAL(8) arithmetic in the source order (D-024).
#include "simc/physics/sidis/SidisCrossSection.h"

#include <cmath>
#include <cstdio>
#include <string>

#include "simc/core/Errors.h"
#include "simc/core/SimcConstants.h"
#include "simc/core/SpectrometerId.h"
#include "simc/physics/sidis/F1F2In21.h"

namespace simc {
namespace sidis {

namespace {
inline double sq(double x) { return x * x; }
using constants::alpha;
using constants::hbarc;
using constants::pi;

// list-directed REAL(8) output, close to gfortran's (G0-like with 17 significant digits)
std::string fnum(double v) {
    char b[48];
    std::snprintf(b, sizeof b, "%25.17g", v);
    return b;
}

// semi_physics.f:107-112 PB fit of 9/20/2021 (DATA, REAL(8) literals)
constexpr double pf[13] = {0,       1.0424, -0.1714, 1.8960, -0.0307, 0.1636, -0.1272,
                           -4.2093, 5.0103, 2.7406,  -0.5778, 3.5292, 7.3910};
constexpr double pu[13] = {0,       0.7840, 0.2369, 1.4238, 0.1484, 0.1518, -1.2923,
                           -1.5710, 3.0305, 1.1995, 1.3553, 2.5868, 8.0666};
}  // namespace

// Fortran: semi_physics.f:slacemcfit (l.634-650)
double slacemcfit(double A, double x) {
    double r = 1.0;
    double Atmp = 1.0;
    if (A > 2.0) {
        Atmp = A;
        // x**2 ... x**8: gcc powi chain (x3 = x*x2, x4 = x2*x2, x5 = x2*x3, x6 = x3*x3, x7 = x3*x4, x8 = x4*x4)
        const double x2 = x * x, x3 = x * x2, x4 = x2 * x2, x5 = x2 * x3, x6 = x3 * x3, x7 = x3 * x4, x8 = x4 * x4;
        const double al = -0.070 + 2.189 * x - 24.667 * x2 + 145.291 * x3 - 497.237 * x4 + 1013.129 * x5 -
                          1208.393 * x6 + 775.767 * x7 - 205.872 * x8;
        const double lx = std::log(x);
        const double C = std::exp(0.017 + 0.018 * lx + 0.005 * (lx * lx));
        r = C * std::pow(Atmp, al);
    }
    return r;
}

// Fortran: semi_physics.f:Rhad_global (l.652-680)
double rhadGlobal(double A, double z) {
    const double Ahyd = 1.0;
    // FORTRAN-DIFF-CANDIDATE(D-051 F10): only A = 1 returns 1; deuterium gets the attenuation fit (0.955 at z = 0.5).
    if (A == Ahyd) return 1.0;
    const double Nzero = 0.98883 - 0.0038309 * A + 0.10841E-4 * (A * A);
    const double alphah = 0.31953E-01 - 0.18659E-02 * A + 0.51747E-05 * (A * A);
    const double Atmp = A < 83.8 ? A : 83.8;
    const double betah = 0.85475E-02 + 0.12763E-02 * Atmp - 0.24451E-05 * (Atmp * Atmp);
    return Nzero * std::pow(z, alphah) * std::pow(1 - z, betah);
}

namespace {
// Kinematics read by peepiX: from vertex0 (doing_cent) or vertex (l.157-210, 211-223); pt2 and zhad live in the SAVEd
// state (PeepiXState).
struct PeepiXKin {
    double nu{0}, qx{0}, qy{0}, qz{0}, Q2{0}, Eb{0}, Eprime{0};
};

// Fortran: semi_physics.f:peepiX (l.157-210): read the kinematics from an event record
PeepiXKin readKinematics(const Event& ev) {
    PeepiXKin k;
    k.nu = ev.nu;
    k.qx = ev.uq.x * ev.q;
    k.qy = ev.uq.y * ev.q;
    k.qz = ev.uq.z * ev.q;
    k.Q2 = ev.Q2;
    k.Eb = ev.Ein;
    k.Eprime = ev.e.E;
    return k;
}

// Fortran: semi_physics.f:peepiX (l.170-200): doing_cent bin centre of z (sigc_flag 0) or pt2 (sigc_flag 1)
void centralBinning(const Event& vertex, const PeepiXConfig& cfg, double& pt2, double& zhad) {
    if (cfg.sigc_flag == 0) {   // binning in z
        pt2 = cfg.sigc_kin_ind * 1.e6;
        zhad = 0.0;
        for (int i = 1; i <= cfg.sigc_nbin; ++i) {
            const double klo = cfg.sigc_kin_min + (i - 1) * (cfg.sigc_kin_max - cfg.sigc_kin_min) / cfg.sigc_nbin;
            const double khi = cfg.sigc_kin_min + i * (cfg.sigc_kin_max - cfg.sigc_kin_min) / cfg.sigc_nbin;
            if (vertex.zhad > klo && vertex.zhad <= khi) zhad = klo + (khi - klo) / 2.;
        }
    } else if (cfg.sigc_flag == 1) {   // binning in pt2
        zhad = cfg.sigc_kin_ind;
        pt2 = 0.0;
        for (int i = 1; i <= cfg.sigc_nbin; ++i) {
            double klo = cfg.sigc_kin_min + (i - 1) * (cfg.sigc_kin_max - cfg.sigc_kin_min) / cfg.sigc_nbin;
            klo = klo * 1.e6;
            double khi = cfg.sigc_kin_min + i * (cfg.sigc_kin_max - cfg.sigc_kin_min) / cfg.sigc_nbin;
            khi = khi * 1.e6;
            if (vertex.pt2 > klo && vertex.pt2 <= khi) pt2 = klo + (khi - klo) / 2.;
        }
    }
}

// Fortran: semi_physics.f:peepiX (l.201-209): the doing_cent banner of the first call
void logCentralKinematics(const PeepiXKin& k, double theta_pq, double pt2, double zhad, const PeepiXConfig& cfg,
                          std::ostream* log) {
    if (!log) return;
    *log << " Central Kinematics:\n";
    *log << " Ebeam (GeV):" << fnum(k.Eb / 1000) << "\n";
    *log << " nu (GeV)   :" << fnum(k.nu / 1000) << "\n";
    *log << " Q2 (GeV2)  :" << fnum(k.Q2 / 1e6) << "\n";
    *log << " theta_pq   :" << fnum(theta_pq) << "\n";
    if (cfg.sigc_flag == 0) {
        *log << " Pt2 (GeV2) :" << fnum(pt2 / 1e6) << "\n";
        *log << " Binning in z from" << fnum(cfg.sigc_kin_min) << "to" << fnum(cfg.sigc_kin_max) << "\n";
    } else if (cfg.sigc_flag == 1) {
        *log << " z       :" << fnum(zhad) << "\n";
        *log << " Binning in pt2 from" << fnum(cfg.sigc_kin_min) << "to" << fnum(cfg.sigc_kin_max) << "GeV2\n";
    }
}

// Fortran: semi_physics.f:peepiX (l.157-223): the kinematics of this call; sets the SAVEd st.pt2 / st.zhad
PeepiXKin selectKinematics(const Event& vertex, const Event& vertex0, const MainEvent& main, bool doing_cent,
                           const PeepiXConfig& cfg, PeepiXState& st, std::ostream* log) {
    if (!doing_cent) {
        const PeepiXKin k = readKinematics(vertex);
        st.pt2 = vertex.pt2;
        st.zhad = vertex.zhad;
        return k;
    }
    // l.157-210 (dead code in SIMC: event.f:1523 is commented out)
    const PeepiXKin k = readKinematics(vertex0);
    centralBinning(vertex, cfg, st.pt2, st.zhad);
    if (st.first_cent) {
        logCentralKinematics(k, main.reaction.theta_pq, st.pt2, st.zhad, cfg, log);
        st.first_cent = false;
    }
    return k;
}

// Fortran: semi_physics.f:peepiX (l.225-233): the hadron mass; STOP for an unknown hadron type
double hadronMass(const PeepiXConfig& cfg, std::ostream* log) {
    using constants::Mk;
    using constants::Mpi;
    using constants::Mpi0;
    if (cfg.doing_semipi) {
        double mhad = Mpi;
        if (cfg.doing_pizero && cfg.pizero_fixed)
            // FORTRAN-BUG(D-051 F4): original Fortran semi_physics.f:227: `mhad = Mpi` also for doing_pizero; corrected
            // because Mpi_gev (l.149) and dbase.f:194 (Mh) use Mpi0 for the pi0.
            mhad = Mpi0;
        return mhad;
    }
    if (cfg.doing_semika) return Mk;
    if (log) *log << " semi_physics error: unknown hadron type\n";
    throw FortranStop("semi_physics.f:231-232 STOP: semi_physics error: unknown hadron type");
}

// Fortran: semi_physics.f:peepiX (l.244-256): x_Bj (Fermi-smeared with do_fermi), clamped to 1. Returns false for the
// D-051 F2 early return (non-positive Fermi x_Bj); xbj and the trace hold the raw value then.
bool bjorkenX(const PeepiXKin& k, const FermiMomentum& f, double mtar, bool doing_cent, const PeepiXConfig& cfg,
              MainEvent& main, double& xbj, PeepiXTrace& tr, std::ostream* log) {
    if (cfg.do_fermi) {   // xbj = Q2/(2 P.q)
        xbj = k.Q2 / 2. / (f.efer * k.nu - std::abs(f.pfer) * (f.pferx * k.qx + f.pfery * k.qy + f.pferz * k.qz));
        if (!doing_cent) main.output.xfermi = xbj;
        if (cfg.nonpositive_xbj_zero && !(xbj > 0.)) {
            // FORTRAN-BUG(D-051 F2): original Fortran semi_physics.f:247-248 passes the negative x_Bj of an unphysical
            // P.q <= 0 (large pfer along q) to Ctq5Pdf, which STOPs the run (Ctq5Pdf.f:80-83: no D run with
            // do_fermi = 1 can finish); corrected: the event gets cross section 0 (early return, as l.280-284).
            tr.xbj_raw = xbj;
            tr.xbj = xbj;
            tr.threshold_return = true;
            return false;
        }
    } else {
        xbj = k.Q2 / 2. / mtar / k.nu;
    }
    tr.xbj_raw = xbj;
    if (xbj > 1.0) {
        if (log) *log << " XBj is too large!" << fnum(xbj) << "\n";
        xbj = 1.0;
    }
    return true;
}

// Hadron kinematics of this call (MeV).
struct HadronKin {
    double mhad{0}, mtar{0}, Ehad{0}, phad{0}, cthpq{0};
};

// Fortran: semi_physics.f:peepiX (l.225-243): hadron mass, energy, momentum and cos(theta_pq)
HadronKin hadronKinematics(const Event& vertex, const PeepiXKin& k, double pt2, double zhad, bool doing_cent,
                           const PeepiXConfig& cfg, PeepiXTrace& tr, std::ostream* log) {
    HadronKin h;
    h.mhad = hadronMass(cfg, log);
    h.mtar = cfg.Mtar_struck;
    h.Ehad = zhad * k.nu;
    h.phad = std::sqrt(sq(h.Ehad) - sq(h.mhad));
    if (doing_cent)
        h.cthpq = std::sqrt(1. - pt2 / sq(h.phad));
    else
        h.cthpq = std::cos(vertex.theta_pq);
    tr.mhad = h.mhad;
    tr.mtar = h.mtar;
    tr.zhad = zhad;
    tr.pt2 = pt2;
    tr.Ehad = h.Ehad;
    tr.phad = h.phad;
    tr.cthpq = h.cthpq;
    return h;
}

// Kinematics in GeV units and the missing mass of the threshold test.
struct GevKin {
    double Q2gev{0}, Qgev{0}, pt2gev{0}, wsq{0}, w{0}, mmpi2{0};
};

// Fortran: semi_physics.f:peepiX (l.258-279): convert to GeV, W and the threshold missing mass^2
GevKin gevKinematics(const PeepiXKin& k, const HadronKin& h, double pt2, double zhad, double xbj, double Mp_gev,
                     PeepiXTrace& tr) {
    GevKin g;
    g.Q2gev = k.Q2 / 1.e6;
    g.Qgev = std::sqrt(g.Q2gev);
    g.pt2gev = pt2 / 1.e6;
    g.wsq = sq(Mp_gev) + g.Q2gev * (1. / xbj - 1.);
    g.w = std::sqrt(g.wsq);
    // zero below the 2 pi / pi K threshold (PB)
    const double mtargev = h.mtar / 1000.;
    const double nugev = k.nu / 1000.;
    // FORTRAN-DIFF-CANDIDATE(D-051 F7): a mass^2 multiplied by (1 - pt2 [GeV^2]); the intended missing-mass formula
    // is unknown, kept.
    g.mmpi2 = sq(mtargev) + 2. * mtargev * nugev * (1 - zhad) * (1 - g.pt2gev);
    tr.xbj = xbj;
    tr.Q2gev = g.Q2gev;
    tr.Qgev = g.Qgev;
    tr.pt2gev = g.pt2gev;
    tr.wsq = g.wsq;
    tr.w = g.w;
    tr.mmpi2 = g.mmpi2;
    return g;
}

// Parton distributions of the proton (Ctq5Pdf) and of the target (Z protons + N neutrons, isospin symmetry).
struct TargetPdfs {
    double uA{0}, ubarA{0}, dA{0}, dbarA{0}, sA{0}, sbarA{0}, sum_sq{0};
};

// Fortran: semi_physics.f:peepiX (l.299-340): CTEQ5 PDFs at (x_Bj, Q) and the target sums
TargetPdfs partonDistributions(Cteq5Pdf& pdf, double xbj, double Qgev, double targZ, double targN, PeepiXTrace& tr,
                               std::ostream* log) {
    constexpr double qu = 2. / 3., qd = -1. / 3., qs = -1. / 3.;   // l.121-124
    if (!pdf.loaded()) throw std::logic_error("peepiX: CTEQ5 table not loaded (SetCtq5)");
    const double u = pdf.pdf(1, xbj, Qgev, log);
    const double ubar = pdf.pdf(-1, xbj, Qgev, log);
    const double d = pdf.pdf(2, xbj, Qgev, log);
    const double dbar = pdf.pdf(-2, xbj, Qgev, log);
    const double s = pdf.pdf(3, xbj, Qgev, log);
    const double sbar = pdf.pdf(-3, xbj, Qgev, log);

    TargetPdfs t;
    t.uA = targZ * u + targN * d;
    t.ubarA = targZ * ubar + targN * dbar;
    t.dA = targZ * d + targN * u;
    t.dbarA = targZ * dbar + targN * ubar;
    t.sA = targZ * s + targN * s;
    t.sbarA = targZ * sbar + targN * sbar;
    t.sum_sq = sq(qu) * (t.uA + t.ubarA) + sq(qd) * (t.dA + t.dbarA) + sq(qs) * (t.sA + t.sbarA);
    tr.u = u;
    tr.ubar = ubar;
    tr.d = d;
    tr.dbar = dbar;
    tr.s = s;
    tr.sbar = sbar;
    tr.sum_sq = t.sum_sq;
    tr.uA = t.uA;
    tr.ubarA = t.ubarA;
    tr.dA = t.dA;
    tr.dbarA = t.dbarA;
    tr.sA = t.sA;
    tr.sbarA = t.sbarA;
    tr.Qgev_after = Qgev;
    return t;
}

// Fragmentation functions z*D(z) of the light (anti)quarks for the detected hadron.
struct FragmentationFns {
    double u1{0}, ub{0}, d1{0}, db{0}, s1{0}, sb{0};
};

// Kinematic inputs of the fragmentation functions (GeV units).
struct FragKin {
    double xbj, zhad, Q2gev, pt2gev, w, Mpi_gev, Mp_gev;
};

// Fortran: semi_physics.f:peepiX (l.460-495): Peter Bosted's pion fragmentation fit
FragmentationFns pionFragmentation(const PeepiXConfig& cfg, const FragKin& k, PeepiXTrace& tr) {
    const double xbj = k.xbj, zhad = k.zhad, Q2gev = k.Q2gev, pt2gev = k.pt2gev, w = k.w;
    const double Mpi_gev = k.Mpi_gev, Mp_gev = k.Mp_gev;
    FragmentationFns ff;
    const double xp = 2. * xbj / (1. + std::sqrt(1. + 4. * sq(xbj) * sq(Mp_gev) / Q2gev));
    const double zp = (zhad / 2.) * (xp / xbj) *
                      (1. + std::sqrt(1 - 4 * sq(xbj) * sq(Mp_gev) * (sq(Mpi_gev) + pt2gev) / sq(zhad) / sq(Q2gev)));
    const double sv = std::log(Q2gev / 2.);
    const double zp2 = zp * zp, zp3 = zp * zp2;
    double yf = pf[1] * std::pow(zp, pf[2] + pf[4] * sv + pf[9] / w) * std::pow(1. - zp, pf[3] + pf[5] * sv + pf[10] / w);
    yf = yf * (1. + pf[6] * zp + pf[7] * zp2 + pf[8] * zp3) * (1. + pf[11] / w + pf[12] / (w * w));
    double yu = pu[1] * std::pow(zp, pu[2] + pu[4] * sv + pu[9] / w) * std::pow(1. - zp, pu[3] + pu[5] * sv + pu[10] / w);
    yu = yu * (1. + pu[6] * zp + pu[7] * zp2 + pu[8] * zp3) * (1. + pu[11] / w + pu[12] / (w * w));
    if (cfg.doing_hplus) {
        ff.u1 = yf;
        ff.d1 = yu;
    } else {
        ff.u1 = yu;
        ff.d1 = yf;
    }
    ff.ub = ff.d1;
    ff.db = ff.u1;
    ff.s1 = yu;
    ff.sb = ff.s1;
    if (cfg.doing_pizero) {   // just get average of pi+ and pi-
        ff.u1 = (yf + yu) / 2.;
        ff.d1 = (yf + yu) / 2.;
        ff.ub = (yf + yu) / 2.;
        if (cfg.pizero_fixed)
            // FORTRAN-BUG(D-051 F4): original Fortran semi_physics.f:494: `d1 = (yf + yu) / 2.` (d1 a second time);
            // corrected because the comment and the three other lines average every light (anti)quark FF, and db
            // keeps the pi+ (doing_hplus) or pi- value of l.487 otherwise.
            ff.db = (yf + yu) / 2.;
        else
            ff.d1 = (yf + yu) / 2.;
    }
    tr.xp = xp;
    tr.zp = zp;
    tr.sv = sv;
    tr.yf = yf;
    tr.yu = yu;
    return ff;
}

// Fortran: semi_physics.f:peepiX (l.460-506): Bosted pion fit or fDSS kaon grid
FragmentationFns fragmentationFunctions(const PeepiXConfig& cfg, const FdssGrid* fdss, const FragKin& k,
                                        PeepiXTrace& tr, std::ostream* log) {
    FragmentationFns ff;
    if (cfg.doing_semipi) {
        ff = pionFragmentation(cfg, k, tr);
    } else if (cfg.doing_semika) {
        if (!fdss || !fdss->loaded()) throw std::logic_error("peepiX: fDSS kaon grid not loaded");
        const int ICdss = cfg.doing_hplus ? 1 : -1;   // IHdss = 2 (kaons), IOdss = 1 (NLO)
        const FdssValues v = fdss->eval(ICdss, k.zhad, k.Q2gev, log);
        ff.u1 = v.U;
        ff.ub = v.UB;
        ff.d1 = v.D;
        ff.db = v.DB;
        ff.s1 = v.S;
        ff.sb = v.SB;
    }
    tr.u1 = ff.u1;
    tr.ub = ff.ub;
    tr.d1 = ff.d1;
    tr.db = ff.db;
    tr.s1 = ff.s1;
    tr.sb = ff.sb;
    return ff;
}

// Fortran: semi_physics.f:peepiX (l.508-530): sighad = Rhad * dsig/dz * Gaussian pt2 dependence
double hadronicCrossSection(const PeepiXConfig& cfg, const TargetPdfs& t, const FragmentationFns& ff, double zhad,
                            double pt2gev, PeepiXTrace& tr) {
    constexpr double qu = 2. / 3., qd = -1. / 3., qs = -1. / 3.;   // l.121-124
    double dsigdz;
    if (cfg.sum_sq_guard && !(t.sum_sq > 0.))
        // FORTRAN-BUG(D-051 F1): original Fortran semi_physics.f:508-513 divides by sum_sq without the guard of the old
        // code (l.378-400, commented out): all PDFs 0 (x_Bj clamped to 1, Q < Alambda) gives 0/0 = NaN in the weight;
        // corrected as the old guard: dsigdz = 0.
        dsigdz = 0.0;
    else
        dsigdz = (sq(qu) * t.uA * ff.u1 + sq(qu) * t.ubarA * ff.ub + sq(qd) * t.dA * ff.d1 + sq(qd) * t.dbarA * ff.db +
                  sq(qs) * t.sA * ff.s1 + sq(qs) * t.sbarA * ff.sb) /
                 t.sum_sq / zhad;

    // FORTRAN-QUIRK(D-051 F5): the input pt_b_param is not used (l.142 commented out); b is this z-dependent fit.
    const double b = 1. / (0.120 * sq(zhad) + 0.200);
    const double rhad = rhadGlobal(cfg.targA, zhad);
    const double sighad = rhad * dsigdz * b * std::exp(-b * pt2gev) / 2. / pi;
    tr.dsigdz = dsigdz;
    tr.b = b;
    tr.rhad = rhad;
    tr.sighad = sighad;
    return sighad;
}

// Fortran: semi_physics.f:peepiX (l.531-556): inclusive (e,e') cross section from the F1F2IN21 fit with the EMC ratio
double inclusiveCrossSection(const PeepiXConfig& cfg, const PeepiXKin& k, double mtar, double xbj, double Q2gev,
                             double Mp_gev, PeepiXTrace& tr) {
    const double targZ = cfg.targZ;
    const double targN = cfg.targA - cfg.targZ;
    const double wsq = sq(Mp_gev) + Q2gev * (1. / xbj - 1.);
    double F1, F2, F1p, F2p, F1n, F2n;
    // Updated to F1F2IN21 (Eric Christy's 2021 fit)
    f1f2in21(1.0, 1.0, Q2gev, wsq, F1, F2);
    F1p = F1;
    F2p = F2;
    f1f2in21(0.0, 1.0, Q2gev, wsq, F1, F2);
    F1n = F1;
    F2n = F2;
    const double emc = slacemcfit(cfg.targA, xbj);
    F1 = (targZ * F1p + targN * F1n) * emc;
    F2 = (targZ * F2p + targN * F2n) * emc;

    const double W1 = F1 / (mtar / 1000.);
    const double W2 = F2 / (k.nu / 1000.);
    const double sin2th2 = k.Q2 / 4. / k.Eb / k.Eprime;
    const double cos2th2 = 1. - sin2th2;
    const double W2coeff = cos2th2;
    const double sige = 4. * sq(alpha) * sq(k.Eprime / 1000) / sq(Q2gev) * (W2 * W2coeff + 2. * W1 * sin2th2);
    tr.F1p = F1p;
    tr.F2p = F2p;
    tr.F1n = F1n;
    tr.F2n = F2n;
    tr.emc = emc;
    tr.F1 = F1;
    tr.F2 = F2;
    tr.W1 = W1;
    tr.W2 = W2;
    tr.sin2th2 = sin2th2;
    tr.sige = sige;
    return sige;
}

// Fortran: semi_physics.f:peepiX (l.600-627): survival probability of the hadron to the last detector plane
// (doing_decay = 0); applied to the weight by complete_main for doing_semika only (event.f:1560)
void survivalProbability(const PeepiXConfig& cfg, MainEvent& main, PeepiXState& st, double& survivalprob,
                         PeepiXTrace& tr) {
    if (Is(cfg.hadron_arm, SpectrometerId::HMS)) {
        st.zaero = -331.491;   // aero at 40.199 cm, last project=371.69 cm
    } else if (Is(cfg.hadron_arm, SpectrometerId::SOS)) {
        st.zaero = -82.8;   // From Rick: aero at 263.2cm,last project=346(cal).
    } else if (Is(cfg.hadron_arm, SpectrometerId::HRSR)) {
        st.zaero = -183.;   // aero at 130cm,last project=313(S2)
    } else if (Is(cfg.hadron_arm, SpectrometerId::HRSL)) {
        st.zaero = -183.;
    } else if (cfg.survival_path_fixed) {
        // FORTRAN-BUG(D-051 F6, as D-043 F6): original Fortran semi_physics.f:611-620 has no branch for hadron_arm 5
        // (SHMS): zaero keeps the SAVEd value of an earlier call (0 in a SIMC run); corrected because the path must
        // not depend on earlier calls: 0 (full length to the last plane).
        st.zaero = 0.;
    }
    double pathlen;
    if (cfg.survival_path_fixed)
        // FORTRAN-BUG(D-051 F6, as D-043 F6): original Fortran semi_physics.f:621: zaero*(1+dx**2+dy**2);
        // corrected because the path length along the track is zaero*sqrt(1+dx**2+dy**2).
        pathlen = main.arms.FP.p.path + st.zaero * std::sqrt(1 + sq(main.arms.FP.p.dx) + sq(main.arms.FP.p.dy));
    else
        pathlen = main.arms.FP.p.path + st.zaero * (1 + sq(main.arms.FP.p.dx) + sq(main.arms.FP.p.dy));
    const double p_kaon = cfg.spec_p_P * (1. + main.arms.SP.p.delta / 100.);
    double betak;
    if (cfg.survival_p_hadron)
        // FORTRAN-BUG(D-051 F6, as D-043 F5): original Fortran semi_physics.f:623: betak =
        // spec%p%P/sqrt(spec%p%P**2+Mh2) (the central momentum; p_kaon is computed and unused, against the comment
        // of l.607-608); corrected because the decay probability depends on the momentum of this hadron.
        betak = p_kaon / std::sqrt(sq(p_kaon) + cfg.Mh2);
    else
        betak = cfg.spec_p_P / std::sqrt(sq(cfg.spec_p_P) + cfg.Mh2);
    const double gammak = 1. / std::sqrt(1. - sq(betak));
    survivalprob = 1. / std::exp(pathlen / (cfg.ctau * betak * gammak));
    main.output.decdist = survivalprob;   // decdist in ntuple
    tr.pathlen = pathlen;
    tr.betak = betak;
    tr.gammak = gammak;
    tr.survival = survivalprob;
}
}  // namespace

// Fortran: semi_physics.f:peepiX (l.1-631). The steps: kinematics, hadron mass, x_Bj, threshold, PDFs, fragmentation
// functions, sigma_had x sigma_e x Jacobian x flux factor, survival probability.
double peepiX(const Event& vertex, const Event& vertex0, MainEvent& main, double& survivalprob, bool doing_cent,
              const PeepiXConfig& cfg, Cteq5Pdf& pdf, const FdssGrid* fdss, PeepiXState& st, std::ostream* log,
              PeepiXTrace* trace) {
    using constants::Mp;
    using constants::Mpi;
    using constants::Mpi0;
    const FermiMomentum& f = main.fermi;   // COMMON /pfermi/
    PeepiXTrace tr;
    // l.141: if(first) FINI=0 — the fDSS grid is (re)initialised on the first call that reaches fDSS; the grid object
    // is loaded once by the model, which is the same (one grid file per run).
    const double targN = cfg.targA - cfg.targZ;
    double Mpi_gev = Mpi / 1000.0;
    if (cfg.doing_pizero) Mpi_gev = Mpi0 / 1000.0;
    const double Mp_gev = Mp / 1000.0;

    const PeepiXKin k = selectKinematics(vertex, vertex0, main, doing_cent, cfg, st, log);
    const double pt2 = st.pt2;   // SAVEd (only matters for doing_cent with sigc_flag not 0/1)
    const double zhad = st.zhad;
    // Epx, Epy, Epz (l.165-167, 219-221) are computed and never used
    const HadronKin h = hadronKinematics(vertex, k, pt2, zhad, doing_cent, cfg, tr, log);
    tr.Mpi_gev = Mpi_gev;
    // sx = (2.*Eb*mtar + mtar**2)/1.e6 (l.246) is never used
    double xbj;
    if (!bjorkenX(k, f, h.mtar, doing_cent, cfg, main, xbj, tr, log)) {
        if (trace) *trace = tr;
        return 0.0;
    }
    const GevKin g = gevKinematics(k, h, pt2, zhad, xbj, Mp_gev, tr);
    if (g.mmpi2 < sq(h.mtar / 1000. + h.mhad / 1000.)) {
        // FORTRAN-QUIRK: early return: davejac, ntup%sigcm and the survival probability (decdist) keep the
        // values of the previous event (the weight is 0).
        tr.threshold_return = true;
        if (trace) *trace = tr;
        return 0.0;
    }

    // l.288-296: the first call of sqesub only reads the deuteron smearing tables (f1f2tables/*cdbonn*) into SAVEd
    // arrays that F1F2IN21 uses for A = 2 only; peepiX calls F1F2IN21 with A = 1: no effect, not ported.
    if (st.firstqe) st.firstqe = false;
    // Get the PDFs (l.299-320): SetCtq5(iset = 1) is the model's table (loaded at init)
    if (st.first) st.first = false;
    const TargetPdfs pdfs = partonDistributions(pdf, xbj, g.Qgev, cfg.targZ, targN, tr, log);
    const FragmentationFns ff =
        fragmentationFunctions(cfg, fdss, FragKin{xbj, zhad, g.Q2gev, g.pt2gev, g.w, Mpi_gev, Mp_gev}, tr, log);
    const double sighad = hadronicCrossSection(cfg, pdfs, ff, zhad, g.pt2gev, tr);
    const double sige = inclusiveCrossSection(cfg, k, h.mtar, xbj, g.Q2gev, Mp_gev, tr);

    // dsig/(dOmega_e dE_e dz dpt**2 dPhi_had) in microbarn/GeV**3/sr
    const double sigsemi = sige * sighad * sq(hbarc / 1000.) * 10000.0;
    // to dsig/(dOmega_e dE_e dE_h dCos(theta) dPhi_had): 1/omega * 2*p_h**2*cos(theta)
    const double jacobian = 1. / (k.nu / 1000.) * 2. * sq(h.phad / 1000.) * h.cthpq;
    // 1.e6: microbarn/GeV^2 -> microbarn/MeV^2
    double sigma_eepiX = sigsemi * jacobian / 1.e6;
    // flux factor of the Fermi-smeared cross section (l.567-584)
    const double fac = cfg.do_fermi ? 1. / (1. - f.pferz * f.pfer / f.efer) * h.mtar / f.efer : 1.0;
    sigma_eepiX = sigma_eepiX * fac;
    if (doing_cent) {
        main.reaction.johnjac = jacobian * 1000.0;
    } else {
        main.reaction.davejac = jacobian * 1000.0;
        main.output.sigcm = sighad;
    }
    tr.sigsemi = sigsemi;
    tr.jacobian = jacobian;
    tr.fac = fac;
    tr.sigma = sigma_eepiX;

    if (!cfg.doing_decay) survivalProbability(cfg, main, st, survivalprob, tr);
    if (trace) *trace = tr;
    return sigma_eepiX;
}

}  // namespace sidis
}  // namespace simc
