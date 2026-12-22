// src/radiation/Brem.cpp — see include/simc/radiation/kernel/Brem.h.
// The internal radiative correction of SIMC (brem.f): brem (electron-only, Mo-Tsai type, with the soft-photon
// exponentiation), bremos (including the radiation of the outgoing hadron), and their helpers inter/inter_prime,
// srad and spence. Called per event by radc_init_ev (RadcInit.cpp) to get the soft and hard correction factors.
// Fortran: simc_gfortran/brem.f. Operation order follows the Fortran source (left-to-right evaluation,
// parentheses kept); comments give the Fortran line numbers.
#include "simc/radiation/kernel/Brem.h"

#include <cmath>
#include <ostream>

#include "simc/core/FortranLiterals.h"
#include "simc/core/SimcConstants.h"
#include "simc/material/FortranFormat.h"

namespace simc {
namespace radiation {

namespace {

// brem.f local PARAMETERs (brem l.11-15, bremos l.359-364, inter/inter_prime/spence l.224-225, srad l.257-259)
// (pi and e2 = 1./137.0359895 are the constants.inc values; the GeV masses are brem.f literals, FortranLiterals.h)
using constants::pi;
using constants::twopi;
constexpr double am = fortran_literals::Mp_GeV_brem;    // brem: proton mass [GeV]
constexpr double mp = fortran_literals::Mp_GeV_brem;    // bremos
constexpr double ame = fortran_literals::Me_GeV_brem;   // electron mass [GeV]
constexpr double e2 = constants::alpha;                 // brem.f e2 = 1./137.0359895

// PARAMETER**integer is folded by gfortran with MPFR (correctly rounded). ame**2 and am**2 are single
// products (x*x is correctly rounded as well); ame**4 and am**4 need the correctly rounded 4th power, which the
// 64-bit-mantissa long double product gives here (checked bit for bit by the brem/bremos L1 tables).
constexpr double kAme2 = ame * ame;
constexpr double kAm2 = am * am;
const double kAme4 = static_cast<double>(static_cast<long double>(ame) * ame * ame * ame);
const double kAm4 = static_cast<double>(static_cast<long double>(am) * am * am * am);

inline double sq(double x) { return x * x; }

// Fortran list-directed write(6,*) of real*8 values (used only when produce_output).
void wr(std::ostream* log, const char* label, double v) {
    if (log) *log << label << fortran::listReal(v) << "\n";
}
void wr2(std::ostream* log, double a, double b) {
    if (log) *log << fortran::listReal(a) << fortran::listReal(b) << "\n";
}

}  // namespace

namespace {
// The soft-photon terms of brem / bremos: direct and interference terms (b*) and their derivatives (db*) in Egamma.
struct BremTerms {
    double bpi{0}, bpf{0}, bpp{0}, bei{0}, bef{0}, bee{0}, bepii{0}, bepif{0}, bepfi{0}, bepff{0};
    double dbpi{0}, dbpf{0}, dbpp{0}, dbei{0}, dbef{0}, dbee{0}, dbepii{0}, dbepif{0}, dbepfi{0}, dbepff{0};
};

// One interference term and its derivative.
struct Interference {
    double b{0}, db{0};
};

// Fortran: brem.f:brem (l.76-84 and the pattern of l.104-160): b = aprod*adot*inter(...),
// db = aprod*adot/(pi*alpha*(ar1-ar2)*de)*(log((ar1-1)/ar1)-log((ar2-1)/ar2)); prints ar1, ar2 when produce_output
Interference bremInterference(const BremFlags& f, double aprod, double adot, double alpha, double ar1, double ar2,
                              double e1, double e2_, double de, std::ostream* log) {
    Interference t;
    t.b = aprod * adot * inter(f.calculate_spence, alpha, ar1, ar2, e1, e2_, de);
    t.db = aprod * adot / (pi * alpha * (ar1 - ar2) * de) * (std::log((ar1 - 1) / ar1) - std::log((ar2 - 1) / ar2));
    if (f.produce_output) wr2(log, ar1, ar2);
    return t;
}

// Kinematics of the elastic scattering in brem (GeV, rad).
struct BremKin {
    double ak{0}, akp{0}, de{0}, eang{0}, eta{0}, q2{0}, ape{0}, ap{0}, pang{0};
};

// Fortran: brem.f:brem (l.32-56): to GeV; electron angle, eta, q2; final proton energy, momentum and angle
BremKin bremKinematics(const BremFlags& f, double ein, double eout, double egamma, std::ostream* log) {
    BremKin k;
    k.ak = ein / 1000.;
    k.akp = eout / 1000.;
    k.de = egamma / 1000.;

    // electron scattering angle (l.38-40)
    k.eang = 2. * std::asin(std::pow(am / (2. * k.ak) * (k.ak / k.akp - 1.), 0.5));
    k.eta = 1. + 2. * k.ak * sq(std::sin(k.eang / 2.)) / am;
    k.q2 = 4. * k.ak * k.akp * sq(std::sin(k.eang / 2.));

    // final proton energy/momentum/scattering angle (l.44-46)
    k.ape = am + k.ak - k.akp;
    k.ap = std::sqrt(sq(k.ape) - kAm2);
    k.pang = std::acos((k.ak - k.akp * std::cos(k.eang)) / k.ap);

    if (f.produce_output) {   // l.48-56
        wr(log, " q2   ", k.q2);
        wr(log, " k\t   ", k.ak);
        wr(log, " kp   ", k.akp);
        wr(log, " eang ", k.eang * 180. / pi);
        wr(log, " ap   ", k.ap);
        wr(log, " pang ", k.pang * 180. / pi);
        wr(log, " eta  ", k.eta);
    }
    return k;
}

// Fortran: brem.f:brem (l.64-84): direct initial and final electron, e-e interference
void bremElectronTerms(const BremFlags& f, const BremKin& k, BremTerms& t, std::ostream* log) {
    double aprod = 1.e0;
    t.bei = aprod * (-1. / (2. * pi)) * std::log(k.ak / k.de);
    t.dbei = aprod * (1. / (2. * pi * k.de));

    aprod = 1.e0;
    t.bef = aprod * (-1. / (2. * pi)) * std::log(k.akp / k.de);
    t.dbef = aprod * (1. / (2. * pi * k.de));

    aprod = -1.e0;
    const double adot = k.ak * k.akp * (1. - std::cos(k.eang));
    double alpha = 2. * kAme2 - 2. * adot;   // brem.f local alpha (not the fine-structure constant)
    const double ar1 = 0.5 + std::sqrt(sq(adot) - kAme4) / alpha;
    const double ar2 = 0.5 - std::sqrt(sq(adot) - kAme4) / alpha;
    const Interference ee = bremInterference(f, aprod, adot, alpha, ar1, ar2, k.ak, k.akp, k.de, log);
    t.bee = ee.b;
    t.dbee = ee.db;
}

// Fortran: brem.f:brem (l.88-162): proton direct terms, p-p interference and the four electron-proton interferences
void bremProtonTerms(const BremFlags& f, const BremKin& k, BremTerms& t, std::ostream* log) {
    const double de = k.de;
    // initial p direct
    double aprod = 1.e0;
    t.bpi = aprod * (-1. / (2. * pi)) * std::log(am / de);
    t.dbpi = aprod * (1. / (2. * pi * de));

    // final p direct
    aprod = 1.e0;
    t.bpf = aprod * (-1. / (2. * pi)) * std::log(k.ape / de);
    t.dbpf = aprod * (1 / (2. * pi * de));

    // p-p interference (l.104-112)
    double adot = am * k.ape;
    double alpha = 2. * kAm2 - 2. * adot;
    double ar1 = 0.5 + std::sqrt(sq(adot) - kAm4) / alpha;
    double ar2 = 0.5 - std::sqrt(sq(adot) - kAm4) / alpha;
    Interference r = bremInterference(f, -1.e0, adot, alpha, ar1, ar2, am, k.ape, de, log);
    t.bpp = r.b;
    t.dbpp = r.db;

    constexpr double kAmPlusAme = kAm2 + kAme2;          // am**2+ame**2 (folded)
    constexpr double kAmeAm2 = (ame * am) * (ame * am);  // (ame*am)**2 (folded)
    // e-p interference with the roots (am**2 - adot +- sqrt(adot**2 - (ame*am)**2))/alpha (l.116-160)
    auto ep = [&](double aprod_, double adot_, double e1, double e2_) {
        const double alpha_ = kAmPlusAme - 2. * adot_;
        const double r1 = (kAm2 - adot_ + std::sqrt(sq(adot_) - kAmeAm2)) / alpha_;
        const double r2 = (kAm2 - adot_ - std::sqrt(sq(adot_) - kAmeAm2)) / alpha_;
        return bremInterference(f, aprod_, adot_, alpha_, r1, r2, e1, e2_, de, log);
    };
    // ei-pi interference (l.116-124)
    r = ep(-1.e0, k.ak * am, k.ak, am);
    t.bepii = r.b;
    t.dbepii = r.db;
    // ef-pf interference (l.128-136)
    r = ep(-1.e0, k.akp * k.ape - k.akp * k.ap * std::cos(k.eang + k.pang), k.akp, k.ape);
    t.bepff = r.b;
    t.dbepff = r.db;
    // ei-pf interference (l.140-148)
    r = ep(1.e0, k.ak * k.ape - k.ak * k.ap * std::cos(k.pang), k.ak, k.ape);
    t.bepif = r.b;
    t.dbepif = r.db;
    // ef-pi interference (l.152-160)
    r = ep(1.e0, k.akp * am, k.akp, am);
    t.bepfi = r.b;
    t.dbepfi = r.db;
}

// The summed soft and hard corrections.
struct BremSums {
    double b{0}, bz{0}, bzz{0}, bsoft{0}, bhard{0}, db{0}, dbz{0}, dbzz{0}, dbsoft{0};
};

// Fortran: brem.f:brem (l.165-183) and bremos (l.522-542), the same code: "All together now!"
BremSums sumBremTerms(const BremTerms& t, bool radiate_proton, double q2) {
    BremSums s;
    s.b = 2. * e2 * (t.bei + t.bef + t.bee);
    if (radiate_proton) {
        s.bzz = 2. * e2 * (t.bpi + t.bpf + t.bpp);
        s.bz = 2. * e2 * (t.bepii + t.bepff + t.bepif + t.bepfi);
    } else {
        s.bzz = 0.0;
        s.bz = 0.0;
    }
    s.bsoft = s.b + s.bz + s.bzz;
    s.bhard = -1. * (e2 / pi) * (-28 / 9. + 13. / 6. * std::log(q2 / kAme2));
    s.db = 2. * e2 * (t.dbei + t.dbef + t.dbee);
    if (radiate_proton) {
        s.dbzz = 2. * e2 * (t.dbpi + t.dbpf + t.dbpp);
        s.dbz = 2. * e2 * (t.dbepii + t.dbepff + t.dbepif + t.dbepfi);
    } else {
        s.dbzz = 0.0;
        s.dbz = 0.0;
    }
    s.dbsoft = s.db + s.dbz + s.dbzz;
    return s;
}

// Fortran: brem.f:brem (l.205-211) and bremos (l.565-571): dbsoft to MeV^-1 and the returned correction factor
double bremResult(const BremFlags& f, double bsoft, double bhard, double& dbsoft) {
    dbsoft = dbsoft / 1000.;
    double r;
    if (f.exponentiate)
        r = -dbsoft / std::exp(bsoft);
    else
        r = 1. - dbsoft;
    if (f.include_hard) r = r * (1. - bhard);
    return r;
}

// Fortran: brem.f:brem (l.185-200): results printout, ultra-relativistic limit (srad) and the Schwinger result
void bremPrintResults(const BremKin& k, const BremSums& s, bool produce_output, std::ostream* log) {
    if (log) *log << "   ----- results ----- \n";
    wr(log, " b=     ", s.b);
    wr(log, " bz=    ", s.bz);
    wr(log, " bzz=   ", s.bzz);
    wr(log, " bhard= ", s.bhard);
    wr(log, " total= ", s.bsoft + s.bhard);
    wr(log, " exp=   ", 1. - std::exp(-1. * (s.bsoft)) * (1. - s.bhard));
    if (log) *log << " \n ultra-relativistic limit\n";
    srad(k.ak, k.akp, k.eang, k.q2, ame, am, k.ap, k.de, produce_output, log);
    if (log) *log << "  Schwinger Result\n";
    const double bsch = 2. * e2 / pi *
                        ((std::log(k.ak / k.de) - 13. / 12.) * (std::log(k.q2 / kAme2) - 1.) + 17. / 36. +
                         0.5 * (sq(pi) / 6. - spence(sq(std::cos(k.eang / 2.)))));
    wr(log, "  b=     ", bsch);
}
}  // namespace

// Fortran: brem.f:brem (l.6-214)
double brem(const BremFlags& f, double ein, double eout, double egamma, bool radiate_proton, double& bsoft,
            double& bhard, double& dbsoft, std::ostream* log) {
    const BremKin k = bremKinematics(f, ein, eout, egamma, log);
    BremTerms t;
    bremElectronTerms(f, k, t, log);
    if (radiate_proton) bremProtonTerms(f, k, t, log);

    const BremSums sum = sumBremTerms(t, radiate_proton, k.q2);
    bsoft = sum.bsoft;
    bhard = sum.bhard;
    dbsoft = sum.dbsoft;
    if (f.produce_output) bremPrintResults(k, sum, f.produce_output, log);
    return bremResult(f, bsoft, bhard, dbsoft);
}

// Fortran: brem.f:inter (l.218-247)
double inter(bool calculate_spence, double alpha, double ar1, double ar2, double e1, double e2_, double de) {
    const double de2 = e1 - e2_;
    const double amult = -1. / (alpha * (ar1 - ar2));
    double r = std::log(std::fabs((e2_ / de) + ar1 * (de2 / de))) * std::log(std::fabs((ar1 - 1.) / ar1)) -
               std::log(std::fabs((e2_ / de) + ar2 * (de2 / de))) * std::log(std::fabs((ar2 - 1.) / ar2));
    if (calculate_spence) {
        const double arg1 = (de2 / (e2_ + ar1 * de2)) * (ar1 - 1.);
        const double arg2 = (de2 / (e2_ + ar1 * de2)) * (ar1);
        const double arg3 = (de2 / (e2_ + ar2 * de2)) * (ar2 - 1.);
        const double arg4 = (de2 / (e2_ + ar2 * de2)) * (ar2);
        r = r - spence(arg1) + spence(arg2) + spence(arg3) - spence(arg4);
    }
    r = r * amult / (pi);
    return r;
}

// Fortran: brem.f:srad (l.251-283)
SradValues srad(double ak, double akp, double eang, double q2, double ame_, double am_, double ap, double de,
                bool produce_output, std::ostream* log) {
    constexpr double alpha = constants::alpha;   // srad l.259: 1./137.0359895
    SradValues v;
    const double ep = std::sqrt(sq(ap) + sq(am_));
    const double dhard = -13. / 12. * (std::log(q2 / sq(ame_)) - 1.) + 17. / 36.;
    const double eta = 1. + 2. * ak * (sq(std::sin(eang / 2.))) / am_;
    (void)dhard;   // computed and never used (as in the Fortran)
    v.dsoft = alpha / pi * std::log(ak * akp / sq(de)) * (std::log(q2 / sq(ame_)) - 1.);
    v.dsoftz = alpha / pi * std::log(eta) * (std::log(ak * akp / sq(de)) + std::log(am_ * ep / sq(de)));
    v.dsoftzz = alpha / pi * std::log(am_ * ep / sq(de)) * (std::log(q2 / sq(am_)) - 1.);
    if (v.dsoftzz <= 0) v.dsoftzz = 0.0;
    if (produce_output && log) {
        *log << "  \n";
        wr(log, " b=    ", v.dsoft);
        wr(log, " bz=   ", v.dsoftz);
        wr(log, " bzz=  ", v.dsoftzz);
    }
    return v;
}

// Fortran: brem.f:spence (l.287-320) — the approximation actually compiled (the series is commented out)
double spence(double ax) {
    const double bx = std::fabs(ax);
    if (bx <= 1) return 0.0;
    return -0.5 * sq(std::log(bx));
}

namespace {
// A four-vector of bremos (GeV).
struct FourVector {
    double e{0}, x{0}, y{0}, z{0};
};

// The four momenta of bremos, their masses, q2 and Egamma (GeV).
struct BremosKin {
    FourVector k_i, k_f, p_i, p_f;
    double de{0}, q2{0}, ami{0}, amf{0};
};

// Fortran: brem.f:bremos (l.389-429): to GeV, electron energies (x**0.5 = libm pow, Q9), p_i%e forced to mp, q2 and
// the initial and final hadron masses
BremosKin bremosKinematics(const BremFlags& f, double egamma, double k_ix, double k_iy, double k_iz, double k_fx,
                           double k_fy, double k_fz, double p_ix, double p_iy, double p_iz, double p_fx, double p_fy,
                           double p_fz, double p_fe, std::ostream* log) {
    BremosKin k;
    k.de = egamma / 1000.;
    k.k_i.x = k_ix / 1000.;
    k.k_i.y = k_iy / 1000.;
    k.k_i.z = k_iz / 1000.;
    k.k_f.x = k_fx / 1000.;
    k.k_f.y = k_fy / 1000.;
    k.k_f.z = k_fz / 1000.;
    k.p_i.x = p_ix / 1000.;
    k.p_i.y = p_iy / 1000.;
    k.p_i.z = p_iz / 1000.;
    k.p_f.e = p_fe / 1000.;
    k.p_f.x = p_fx / 1000.;
    k.p_f.y = p_fy / 1000.;
    k.p_f.z = p_fz / 1000.;

    // l.405-409
    k.k_i.e = std::pow(sq(k.k_i.x) + sq(k.k_i.y) + sq(k.k_i.z) + kAme2, 0.5);
    k.k_f.e = std::pow(sq(k.k_f.x) + sq(k.k_f.y) + sq(k.k_f.z) + kAme2, 0.5);
    k.p_i.e = mp;

    // l.424-429
    k.q2 = -1. * (sq(k.k_f.e - k.k_i.e) - sq(k.k_f.x - k.k_i.x) - sq(k.k_f.y - k.k_i.y) - sq(k.k_f.z - k.k_i.z));
    if (f.produce_output) wr(log, " q2= ", k.q2);
    k.ami = mp;
    k.amf = std::pow(sq(k.p_f.e) - sq(k.p_f.x) - sq(k.p_f.y) - sq(k.p_f.z), 0.5);
    return k;
}

// Minkowski product a.b (bremos order: e*e - x*x - y*y - z*z).
inline double dot4(const FourVector& a, const FourVector& b) { return a.e * b.e - a.x * b.x - a.y * b.y - a.z * b.z; }

// Fortran: brem.f:bremos (l.446-517 pattern): b = aprod*adot*inter(...), db = aprod*adot*inter_prime(...); prints
// ar1, ar2 when produce_output
Interference bremosInterference(const BremFlags& f, double aprod, double adot, double alpha, double ar1, double ar2,
                                double e1, double e2_, double de, std::ostream* log) {
    Interference t;
    t.b = aprod * adot * inter(f.calculate_spence, alpha, ar1, ar2, e1, e2_, de);
    t.db = aprod * adot * interPrime(alpha, ar1, ar2, de);
    if (f.produce_output) wr2(log, ar1, ar2);
    return t;
}

// Fortran: brem.f:bremos (l.436-453): direct initial and final electron, e-e interference
void bremosElectronTerms(const BremFlags& f, const BremosKin& k, BremTerms& t, std::ostream* log) {
    const double de = k.de;
    double aprod = 1.e0;
    t.bei = aprod * (-1. / twopi) * std::log(k.k_i.e / de);
    t.dbei = aprod * (-1. / twopi) * (-1. / de);

    aprod = 1.e0;
    t.bef = aprod * (-1. / twopi) * std::log(k.k_f.e / de);
    t.dbef = aprod * (-1. / twopi) * (-1. / de);

    const double adot = dot4(k.k_i, k.k_f);
    double alpha = 2. * kAme2 - 2. * adot;   // brem.f local alpha (not the fine-structure constant)
    const double ar1 = 0.5 + std::sqrt(4. * sq(adot) - 4. * kAme4) / (2. * alpha);
    const double ar2 = 0.5 - std::sqrt(4. * sq(adot) - 4. * kAme4) / (2. * alpha);
    const Interference ee = bremosInterference(f, -1.e0, adot, alpha, ar1, ar2, k.k_i.e, k.k_f.e, de, log);
    t.bee = ee.b;
    t.dbee = ee.db;
}

// Fortran: brem.f:bremos (l.457-519): proton direct terms, p-p interference and the four electron-proton interferences
void bremosProtonTerms(const BremFlags& f, const BremosKin& k, BremTerms& t, std::ostream* log) {
    const double de = k.de, ami = k.ami, amf = k.amf;
    // initial p direct
    double aprod = 1.e0;
    t.bpi = aprod * (-1. / twopi) * std::log(k.p_i.e / de);
    t.dbpi = aprod * (-1. / twopi) * (-1. / de);

    // final p direct
    aprod = 1.e0;
    t.bpf = aprod * (-1. / twopi) * std::log(k.p_f.e / de);
    t.dbpf = aprod * (-1. / twopi) * (-1. / de);

    // p-p interference (l.470-477)
    double adot = dot4(k.p_i, k.p_f);
    double alpha = sq(ami) + sq(amf) - 2. * adot;
    double ar1 = (2. * sq(amf) - 2. * adot + std::sqrt(4. * sq(adot) - 4. * sq(ami * amf))) / (2. * alpha);
    double ar2 = (2. * sq(amf) - 2. * adot - std::sqrt(4. * sq(adot) - 4. * sq(ami * amf))) / (2. * alpha);
    Interference r = bremosInterference(f, -1.e0, adot, alpha, ar1, ar2, k.p_i.e, k.p_f.e, de, log);
    t.bpp = r.b;
    t.dbpp = r.db;

    // electron-hadron interference, hadron of mass amh: alpha = amh**2 + ame**2 - 2 adot,
    // ar1/ar2 = (2 amh**2 - 2 adot +- sqrt(4 adot**2 - 4 (ame*amh)**2))/(2 alpha)
    auto ep = [&](double aprod_, const FourVector& el, const FourVector& had, double amh) {
        const double adot_ = dot4(el, had);
        const double alpha_ = sq(amh) + kAme2 - 2. * adot_;
        const double r1 = (2. * sq(amh) - 2. * adot_ + std::sqrt(4. * sq(adot_) - 4. * sq(ame * amh))) / (2. * alpha_);
        const double r2 = (2. * sq(amh) - 2. * adot_ - std::sqrt(4. * sq(adot_) - 4. * sq(ame * amh))) / (2. * alpha_);
        return bremosInterference(f, aprod_, adot_, alpha_, r1, r2, el.e, had.e, de, log);
    };
    // ei-pi interference (l.480-487)
    r = ep(-1.e0, k.k_i, k.p_i, ami);
    t.bepii = r.b;
    t.dbepii = r.db;
    // ef-pf interference (l.490-497)
    r = ep(-1.e0, k.k_f, k.p_f, amf);
    t.bepff = r.b;
    t.dbepff = r.db;
    // ei-pf interference (l.500-507)
    r = ep(1.e0, k.k_i, k.p_f, amf);
    t.bepif = r.b;
    t.dbepif = r.db;
    // ef-pi interference (l.510-517)
    r = ep(1.e0, k.k_f, k.p_i, ami);
    t.bepfi = r.b;
    t.dbepfi = r.db;
}

// Fortran: brem.f:bremos (l.544-560): results printout and the Schwinger result
void bremosPrintResults(const BremosKin& k, const BremSums& s, std::ostream* log) {
    if (log) *log << "   ----- results ----- \n";
    wr(log, " b+bhard= ", s.b + s.bhard);
    wr(log, " bz=      ", s.bz);
    wr(log, " bzz=     ", s.bzz);
    wr(log, " bhard=   ", s.bhard);
    wr(log, " total=   ", 1 - s.bsoft - s.bhard);
    wr(log, " exp=     ", std::exp(-1. * (s.bsoft)) * (1. - s.bhard));
    wr(log, " 1-bhard= ", 1 - s.bhard);
    wr(log, " exps=    ", std::exp(-1. * (s.bsoft)));
    wr(log, " expse=   ", std::exp(-1. * s.b));
    wr(log, " expsp=   ", std::exp(-1. * (s.bz + s.bzz)));
    if (log) *log << " \n  Schwinger Result\n";
    const double bsch =
        2. * e2 / pi * ((std::log(k.k_i.e / k.de) - 13. / 12.) * (std::log(k.q2 / kAme2) - 1.) + 17. / 36.);
    wr(log, "  b=     ", bsch);
}
}  // namespace

// Fortran: brem.f:bremos (l.344-574)
double bremos(const BremFlags& f, double egamma, double k_ix, double k_iy, double k_iz, double k_fx, double k_fy,
              double k_fz, double p_ix, double p_iy, double p_iz, double p_fx, double p_fy, double p_fz, double p_fe,
              bool radiate_proton, double& bsoft, double& bhard, double& dbsoft, std::ostream* log) {
    const BremosKin k =
        bremosKinematics(f, egamma, k_ix, k_iy, k_iz, k_fx, k_fy, k_fz, p_ix, p_iy, p_iz, p_fx, p_fy, p_fz, p_fe, log);
    BremTerms t;
    bremosElectronTerms(f, k, t, log);
    if (radiate_proton) bremosProtonTerms(f, k, t, log);

    const BremSums sum = sumBremTerms(t, radiate_proton, k.q2);
    bsoft = sum.bsoft;
    bhard = sum.bhard;
    dbsoft = sum.dbsoft;
    if (f.produce_output) bremosPrintResults(k, sum, log);
    return bremResult(f, bsoft, bhard, dbsoft);
}

// Fortran: brem.f:inter_prime (l.581-596)
double interPrime(double alpha, double ar1, double ar2, double de) {
    const double amult = -1. / (alpha * (ar1 - ar2));
    return (-1. / de) * amult / pi * (std::log(std::fabs((ar1 - 1.) / ar1)) - std::log(std::fabs((ar2 - 1.) / ar2)));
}

}  // namespace radiation
}  // namespace simc
