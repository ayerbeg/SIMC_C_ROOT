/**
 * @file
 * @ingroup output
 * @brief Analyzer-style (hcana / Podd) names of the SIMC arm columns hs* / ss*, and the output metadata (task OUT.1).
 *
 * The SIMC tree names its arm columns by the side of the tree, not by the spectrometer: "hs*" holds the particle of
 * the beam-right electron arm or, when the electron arm is beam-left, the hadron (results_write.f:43/93 of upstream SIMC
 * 59ccdf6, results_write.f:64/89 of 294f662: the choice is made on electron_arm only). A tree alone therefore does not
 * say whether ss* is SOS or SHMS. This module maps each side to its spectrometer and gives the names that the
 * analyzer of that spectrometer uses for the same quantity:
 *
 * | spectrometer (code)     | prefix | analyzer | reconstructed target            | focal plane                 |
 * |-------------------------|--------|----------|---------------------------------|-----------------------------|
 * | HMS (1)                 | H      | hcana    | H.gtr.{dp,th,ph,y,p}            | H.dc.{x_fp,xp_fp,y_fp,yp_fp}|
 * | SHMS (5)                | P      | hcana    | P.gtr.*                         | P.dc.*                      |
 * | SOS (2)                 | S      | hcana    | S.gtr.*                         | S.dc.*                      |
 * | HRS-R (3) / HRS-L (4)   | R / L  | Podd     | R.gold.{dp,th,ph,y,p}           | R.tr.{x,th,y,ph}            |
 * | calorimeter (7 / 8)     | none   | -        | (no analyzer apparatus: no names; metadata only)              |
 *
 * plus the generated ("true") values under \<prefix\>.mc.{dp,th,ph,y}, in the units of the reconstructed names of the
 * same spectrometer. hcana: units of SIMC (dp in %, ytar and focal-plane positions in cm, angles as slopes dx/dz,
 * dy/dz in rad; THcDC.cxx:678-679, THcHallCSpectrometer.cxx:532-567) -> identity, except gtr.p (GeV/c, from the
 * central momentum). Podd: dp is a fraction and lengths are in m (THaVDC.cxx:917-976) -> /100. Signs: SIMC and both
 * analyzers use the TRANSPORT frame (x down = dispersive, z along the central ray) and the same order of the COSY
 * reconstruction sums (mc_hms_recon.f:113-139 vs THcHallCSpectrometer.cxx:532-567), so no sign flip.
 *
 * ROOT-free (used by RootTreeSink for the aliases/branches and by the summary JSON). Documentation:
 * docs/manual/markdown/reference/OUTPUT_FORMAT.md ("Spectrometer names").
 */
#ifndef SIMC_OUTPUT_HCANANAMES_H
#define SIMC_OUTPUT_HCANANAMES_H

#include <string>
#include <vector>

#include "simc/core/Json.h"
#include "simc/core/RunSetup.h"

namespace simc {

/// @addtogroup output
/// @{

/// The analyzer whose naming convention a spectrometer follows.
enum class Analyzer { None /**< no analyzer apparatus (calorimeter, unknown code) */, Hcana /**< Hall C hcana */,
                      Podd /**< Hall A Podd (analyzer) */ };

/// One side of the tree (columns hs* or ss*) and the spectrometer / particle it holds in this run.
struct ArmNaming {
    std::string side;           ///< "hs" or "ss" (the column prefix of the SIMC tree)
    int arm_code{0};            ///< the electron_arm or hadron_arm code of that particle
    std::string spectrometer;   ///< "HMS", "SHMS", "SOS", "HRS-R", "HRS-L", calorimeter label, or "unknown"
    std::string key;            ///< "hms", "shms", "sos", "hrsr", "hrsl", "calo_hms", "calo_shms", or "unknown"
    std::string particle;       ///< "electron" or "hadron"
    bool beam_right{false};     ///< the spectrometer sits on the beam-right side (dbase.f:247-263)
    std::string prefix;         ///< analyzer apparatus name: "H", "P", "S", "R", "L"; "" = no names for this side
    Analyzer analyzer{Analyzer::None};   ///< convention followed by the names of this side
};

/// How a named quantity is computed from its SIMC column x (a Float_t leaf; evaluated in double).
enum class NameConversion {
    Same,       ///< x                    (hcana: same units as SIMC)
    Div100,     ///< x/100.               (Podd: % -> fraction, cm -> m)
    Momentum,   ///< P0*(1.+x/100.)       (gtr.p / gold.p from delta [%]; P0 = central momentum [GeV/c])
};

/// One analyzer-style name of a SIMC column.
struct HcanaName {
    std::string name;      ///< e.g. "H.gtr.dp"
    std::string column;    ///< SIMC column, e.g. "hsdelta"
    NameConversion conv{NameConversion::Same};   ///< conversion from the column
    double p0{0};          ///< central momentum [GeV/c] for NameConversion::Momentum
    std::string expr;      ///< the TTree alias expression ("hsdelta", "hsdelta/100.", "1.2345*(1.+hsdelta/100.)")
    std::string units;     ///< units of the named quantity
    std::string meaning;   ///< short description
    std::string source;    ///< analyzer source of the convention (file:line, local hcana/Podd tree)
    bool truth{false};     ///< a generated ("true") value: \<prefix\>.mc.*
};

/// The naming of a run: both sides and the list of names (empty for the sides without prefix).
struct OutputNaming {
    ArmNaming hs;                    ///< the columns hs*
    ArmNaming ss;                    ///< the columns ss*
    std::vector<HcanaName> names;    ///< hs side first, then ss; reconstructed, focal plane, then truth
    std::vector<std::string> notes;  ///< why a side has no names (calorimeter, unknown code, same prefix twice)
};

/// @brief The sides and names of a run (from electron_arm / hadron_arm and the central momenta).
/// @param s the run set-up (params.electron_arm, params.hadron_arm, params.spec.{e,p}.P [MeV/c]).
/// @return the naming (names empty when no side has an analyzer prefix).
OutputNaming BuildOutputNaming(const RunSetup& s);

/// @brief The value of a name for a column value, computed exactly as the alias expression is evaluated by
///        TTreeFormula (double arithmetic on the Float_t leaf, same operation order).
/// @param n the name.
/// @param column the SIMC column value.
/// @return the named value.
double EvaluateName(const HcanaName& n, float column);

/// @param t the mode.
/// @return "simc", "alias" or "branches".
const char* TreeNamesKey(TreeNames t);
/// @param v "simc", "alias" or "branches".
/// @param[out] out the mode.
/// @return false for any other string (out unchanged).
bool ParseTreeNames(const std::string& v, TreeNames& out);

/// @brief The output metadata of a run: SIMC++ version, Fortran reference, mode, tree layout and names mode, both sides
///        (arm code, spectrometer, particle, prefix, analyzer) and the name -> expression map of the run.
///
/// Written as the TObjString "simc_info" of \<run\>.root (JSON text) and as the key "output_info" of summary.json.
/// @param s the run set-up.
/// @return the JSON object.
Json OutputInfoJson(const RunSetup& s);

/// @}

}  // namespace simc

#endif  // SIMC_OUTPUT_HCANANAMES_H
