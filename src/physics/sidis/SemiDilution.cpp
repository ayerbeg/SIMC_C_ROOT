// src/physics/sidis/SemiDilution.cpp — semi_dilution.f. DEAD CODE in SIMC: the only call, event.f:1524,
// is commented out. Ported for completeness (cheap) and covered by a unit test only; no plug-in calls it.
// REAL(8) arithmetic in the source order (D-024); sv**3 = sv*(sv*sv) (powi).
#include <cmath>
#include <ostream>
#include <stdexcept>

#include "simc/core/SimcConstants.h"
#include "simc/physics/sidis/SidisCrossSection.h"

namespace simc {
namespace sidis {

namespace {
inline double sq(double x) { return x * x; }
constexpr double qu = 2. / 3., qd = -1. / 3.;
constexpr double b = 3.76;          // GeV^-2
constexpr double lambda = 0.227;    // 0.227 GeV for NLO
constexpr double Q2zero = 2.0;      // GeV^2 for u,d,s,g

// Kinematics in GeV units and the parton distributions at (xbj, Q).
struct SemiKin {
    double s{0}, xbj{0}, y{0}, Q2gev{0}, Qgev{0}, pt2gev{0};
    double u{0}, ubar{0}, d{0}, dbar{0};
};

// Fortran: semi_dilution.f (kinematics and the CTEQ5 u, ubar, d, dbar)
SemiKin semiKinematics(const Event& vertex, Cteq5Pdf& pdf, std::ostream* log) {
    const double mp = constants::Mp;
    SemiKin k;
    k.s = (2. * vertex.Ein * mp + mp * mp) / 1.e6;   // convert to GeV2
    k.xbj = vertex.Q2 / 2. / mp / vertex.nu;
    if (k.xbj > 1.0) {
        if (log) *log << " XBj is too large! " << k.xbj << "\n";
        k.xbj = 1.0;
    }
    k.y = vertex.nu / vertex.Ein;
    k.Q2gev = vertex.Q2 / 1.e6;
    k.Qgev = std::sqrt(k.Q2gev);
    k.pt2gev = vertex.pt2 / 1.e6;

    k.u = pdf.pdf(1, k.xbj, k.Qgev, log);
    k.ubar = pdf.pdf(-1, k.xbj, k.Qgev, log);
    k.d = pdf.pdf(2, k.xbj, k.Qgev, log);
    k.dbar = pdf.pdf(-2, k.xbj, k.Qgev, log);
    return k;
}

// Favoured and unfavoured fragmentation functions at z.
struct Fragmentation {
    double D_fav{0}, D_unfav{0};
};

// Fortran: semi_dilution.f: Binnewies et al. (PRD 52 p.4947) parameters N, a1, a2 (kept in `st`, SAVEd), D+ + D- and
// the ratio D-/D+ from P. Geiger's thesis (HERMES)
Fragmentation fragmentation(double Q2gev, double z, bool doing_semipi, bool doing_semika, SemiDilutionState& st,
                            std::ostream* log) {
    // sv = ln( ln(Q2/Lambda^2)/ln(Q2_0/Lambda^2) )
    const double sv = std::log(std::log(Q2gev / (lambda * lambda)) / std::log(Q2zero / (lambda * lambda)));
    const double sv2 = sv * sv, sv3 = sv * sv2;
    if (doing_semipi) {
        st.N = 1.150 - 1.522 * sv + 1.378 * sv2 - 0.527 * sv3;
        st.a1 = -0.740 - 1.680 * sv + 1.546 * sv2 - 0.596 * sv3;
        st.a2 = 1.430 + 0.543 * sv - 0.023 * sv2;
    } else if (doing_semika) {
        if (st.kfirst) {
            if (log) *log << " Kaon FF in semi_dilution not iomplemented yet -using pion values\n";
            st.kfirst = false;
        }
        st.N = 1.150 - 1.522 * sv + 1.378 * sv2 - 0.527 * sv3;
        st.a1 = -0.740 - 1.680 * sv + 1.546 * sv2 - 0.596 * sv3;
        st.a2 = 1.430 + 0.543 * sv - 0.023 * sv2;
    }
    const double D_sum = st.N * std::pow(z, st.a1) * std::pow(1.0 - z, st.a2);
    const double R_D = std::pow(1.0 - z, 0.083583) / std::pow(1.0 + z, 1.9838);
    Fragmentation f;
    f.D_fav = D_sum / (1.0 + R_D);
    f.D_unfav = D_sum / (1.0 + 1.0 / R_D);
    return f;
}

// Charge-weighted parton sums and dsigma/dz of the target, the proton and the neutron.
struct PartonSums {
    double sum_sq{0}, sum_sq_prot{0}, sum_sq_neut{0};
    double dsigdz{0}, dsigdz_prot{0}, dsigdz_neut{0};
};

// Fortran: semi_dilution.f: sum_q e_q^2 (q + qbar) and dsigma/dz for h+ / h- (target, proton, neutron)
PartonSums partonSums(const SemiKin& k, const Fragmentation& F, bool doing_hplus, bool doing_deutsemi) {
    const double u = k.u, ubar = k.ubar, d = k.d, dbar = k.dbar, D_fav = F.D_fav, D_unfav = F.D_unfav;
    const double qu2 = sq(qu), qd2 = sq(qd);
    PartonSums p;
    p.sum_sq = qu2 * (u + ubar) + qd2 * (d + dbar);
    p.sum_sq_prot = p.sum_sq;
    p.sum_sq_neut = qu2 * (d + dbar) + qd2 * (u + ubar);
    if (doing_deutsemi) p.sum_sq = p.sum_sq + qu2 * (d + dbar) + qd2 * (u + ubar);

    if (p.sum_sq > 0.) {
        if (doing_hplus)
            p.dsigdz = (qu2 * u * D_fav + qu2 * ubar * D_unfav + qd2 * d * D_unfav + qd2 * dbar * D_fav) / p.sum_sq;
        else
            p.dsigdz = (qu2 * u * D_unfav + qu2 * ubar * D_fav + qd2 * d * D_fav + qd2 * dbar * D_unfav) / p.sum_sq;
        if (doing_deutsemi) {
            if (doing_hplus)
                p.dsigdz = p.dsigdz + (qu2 * d * D_fav + qu2 * dbar * D_unfav + qd2 * u * D_unfav + qd2 * ubar * D_fav) / p.sum_sq;
            else
                p.dsigdz = p.dsigdz + (qu2 * d * D_unfav + qu2 * dbar * D_fav + qd2 * u * D_fav + qd2 * ubar * D_unfav) / p.sum_sq;
        }
    } else {
        p.dsigdz = 0.0;
    }
    if (p.sum_sq_prot > 0.) {
        if (doing_hplus) {
            p.dsigdz_prot = (qu2 * u * D_fav + qu2 * ubar * D_unfav + qd2 * d * D_unfav + qd2 * dbar * D_fav) / p.sum_sq_prot;
            p.dsigdz_neut = (qu2 * d * D_fav + qu2 * dbar * D_unfav + qd2 * u * D_unfav + qd2 * ubar * D_fav) / p.sum_sq_neut;
        } else {
            p.dsigdz_prot = (qu2 * u * D_unfav + qu2 * ubar * D_fav + qd2 * d * D_fav + qd2 * dbar * D_unfav) / p.sum_sq_prot;
            p.dsigdz_neut = (qu2 * d * D_unfav + qu2 * dbar * D_fav + qd2 * u * D_fav + qd2 * ubar * D_unfav) / p.sum_sq_neut;
        }
    } else {
        p.dsigdz_prot = 0.0;
        p.dsigdz_neut = 0.0;
    }
    return p;
}

// Fortran: semi_dilution.f: sigsemi = sige * sighad * (hbarc)^2 * 10000 for one charge sum and dsigma/dz
double sigSemi(const SemiKin& k, double eE, double nu, double dsigdz, double sum_sq) {
    using constants::alpha;
    using constants::pi;
    const double mp = constants::Mp;
    const double y = k.y, s = k.s, xbj = k.xbj;
    const double hb2 = sq(constants::hbarc / 1000.);
    const double sighad = dsigdz * b * std::exp(-b * k.pt2gev) / 2. / pi;
    const double sige = sq(alpha) * (1. + sq(1. - y)) * (eE / 1000.) / (s * xbj * sq(y) * (mp / 1000.) * (nu / 1000.)) * sum_sq;
    return sige * sighad * hb2 * 10000.0;
}
}  // namespace

// Fortran: semi_dilution.f:semi_dilution (l.1-270)
double semiDilution(const Event& vertex, bool doing_semipi, bool doing_semika, bool doing_hplus, bool doing_deutsemi,
                    Cteq5Pdf& pdf, SemiDilutionState& st, std::ostream* log) {
    if (st.first) {
        if (!pdf.loaded()) throw std::logic_error("semi_dilution: CTEQ5 table not loaded (SetCtq5)");
        st.first = false;
    }
    const SemiKin k = semiKinematics(vertex, pdf, log);
    const Fragmentation F = fragmentation(k.Q2gev, vertex.zhad, doing_semipi, doing_semika, st, log);
    const PartonSums p = partonSums(k, F, doing_hplus, doing_deutsemi);

    const double eE = vertex.e.E;
    const double nu = vertex.nu;
    const double sigsemi = sigSemi(k, eE, nu, p.dsigdz, p.sum_sq);
    const double sigsemi_prot = sigSemi(k, eE, nu, p.dsigdz_prot, p.sum_sq_prot);
    const double sigsemi_neut = sigSemi(k, eE, nu, p.dsigdz_neut, p.sum_sq_neut);

    const double N15 = 8.0 * sigsemi_neut + 7.0 * sigsemi_prot;
    const double He4 = 2.0 * sigsemi_neut + 2.0 * sigsemi_prot;
    const double Al = 14.0 * sigsemi_neut + 13.0 * sigsemi_prot;
    const double Cu = 35. * sigsemi_neut + 29.0 * sigsemi_prot;
    const double Ni = 31.0 * sigsemi_neut + 28.0 * sigsemi_prot;

    double dilution;
    if (sigsemi_prot > 0.0 && sigsemi_neut > 0.0)
        dilution = sigsemi / (sigsemi + 0.3333 * N15 + 0.3165 * He4 + 0.0144 * Al + 0.0031 * Cu + 0.0013 * Ni);
    else
        dilution = 999;
    return dilution;
}

}  // namespace sidis
}  // namespace simc
