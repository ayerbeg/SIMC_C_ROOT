/**
 * @file
 * @ingroup output
 * @brief Column layout and filler of the Fortran diagnostic ntuple (tree "h10"); ROOT-free.
 *
 * Column layout and filling of the Fortran diagnostic ntuple (tree "h10" after
 * util/root_tree/make_root_tree). ROOT-free so it can be unit-tested and reused.
 *
 * Fortran (upstream SIMC 59ccdf6, after e4dd175): NtupleInit.f (tags, l.84-247), results_write.f:results_ntu_write
 * (l.1-326), make_root_tree.f + froot.c (one Float_t branch per tag, tree "h10").
 *
 * One layout (task U.2, D-082; the only one since STYLE.RET, D-097): columns 1-24 the two arms, 25-40 common to every
 * reaction, then the (e,e'p) block 41-53 (doing_hyd_elast / doing_deuterium / doing_heavy, which includes doing_phsp,
 * and doing_nuc_elast) or the meson block (pion, kaon, Delta, SIDIS, rho), optionally followed by the 12 pi0-photon
 * columns and the 8 polarized-target angles (UpstreamNtupleColumns, FillUpstreamNtuple). The SIMC (January 2026) layout
 * of 294f662 was retired; it is in the releases v2.0-fortran59ccdf6 and v2.1-fortran59ccdf6 (--tree-layout legacy).
 */
#ifndef SIMC_OUTPUT_NTUPLELAYOUT_H
#define SIMC_OUTPUT_NTUPLELAYOUT_H

#include <string>
#include <vector>

#include "simc/core/Event.h"
#include "simc/core/RunSetup.h"

namespace simc {

/// @addtogroup output
/// @{

/// Description of one ntuple column (a static table entry; strings are literals).
struct NtupleColumn {
    const char* name;     ///< tag = ROOT branch name
    const char* source;   ///< C++ expression (for the right-side/left-side assignment see arm_note)
    const char* units;  ///< physical units of the column.
    const char* fortran;  ///< results_write.f line(s)
};

/// True when the electron arm is on the beam-right side (HMS, HRSR, calo on HMS side):
/// results_write.f:43 (SpectrometerId::IsBeamRight). Then the "hs*" columns carry the electron.
/// For the beam-left arms (SOS, HRSL, SHMS, calo on SHMS side; results_write.f:92) the "hs*" columns carry the hadron.
/// "hs" = right-side spectrometer, "ss" = left-side spectrometer.
/// Side of the electron arm (see ElectronArmSide()).
enum class ArmSide { ElectronRight /**< electron on the beam-right side */, ElectronLeft /**< electron on the beam-left side */, Unknown /**< unknown arm code */ };
/// @brief The side of the electron arm, which decides whether the "hs*" columns hold the electron or the hadron.
/// @param electron_arm arm code of the electron arm.
/// @return ElectronRight, ElectronLeft, or Unknown for an unknown code.
ArmSide ElectronArmSide(int electron_arm);

/// True if the reaction flags select the (e,e'p) block of the layout (columns 41-53; results_write.f:287, and
/// doing_nuc_elast).
/// @param f the reaction flags.
/// @return true for the (e,e'p) block.
bool UsesEepLayout(const ReactionFlags& f);

// ------------------------------------------------------------------------- polarized-target field (P15.2b)
/// The 8 columns th_tarq, phitarq, beta, phis, phic, betai, phisi, phici at the end of the meson block when
/// using_tgt_field (results_write.f:269-285).
/// @return the static column table.
const std::vector<NtupleColumn>& TargetFieldNtupleColumns();

/// The layout of a run: the columns (UpstreamNtupleColumns). Throws std::runtime_error for a reaction without layout.
/// @param setup the run set-up.
/// @return the static column table of the run.
/// @throws std::runtime_error for a layout that is not implemented.
const std::vector<NtupleColumn>& NtupleColumnsFor(const RunSetup& setup);
/// @brief Fill the ntuple row of the run (FillUpstreamNtuple).
/// @param setup the run set-up.
/// @param main the main event record.
/// @param vertex the generated vertex.
/// @param orig the event after radiation.
/// @param recon the reconstructed event.
/// @param[in,out] ntu the ntuple row (size of NtupleColumnsFor()).
/// @return false for an unknown electron arm.
bool FillNtuple(const RunSetup& setup, const MainEvent& main, const Event& vertex, const Event& orig,
                const Event& recon, std::vector<double>& ntu);

// ------------------------------------------------------------------- upstream 59ccdf6 layout (task U.2, D-082)
/// The columns of the upstream SIMC 59ccdf6 layout (NtupleInit.f:84-247 after e4dd175): 1-24 arms, 25-40 common (q nu Q2 W xbj epsilon Em Pm qi nui Q2i Wi xbji
/// epsiloni Emi Pmi), then (e,e'p) 41-53 (corrsing ... theta_p) or the meson block (pion/delta 64, kaon 66 = sigcm +
/// saghai + factor [U-A2 corrected], SIDIS 64 with sighad, rho 67, pi0 +12, using_tgt_field +8 at the end).
/// doing_nuc_elast uses the (e,e'p) block (53). Throws std::runtime_error for a reaction without layout.
/// @param setup the run set-up.
/// @return the column table (cached; thread-safe).
const std::vector<NtupleColumn>& UpstreamNtupleColumns(const RunSetup& setup);
/// results_ntu_write of upstream SIMC 59ccdf6 (results_write.f:1-326). `ntu` must have UpstreamNtupleColumns(setup).size()
/// elements; columns 1-24 keep their previous content for an unknown electron arm (the Fortran array is static).
/// @param setup the run set-up.
/// @param main the main event record.
/// @param vertex the generated vertex.
/// @param orig the event after radiation.
/// @param recon the reconstructed event.
/// @param[in,out] ntu the ntuple row.
/// @return false for an unknown electron arm.
bool FillUpstreamNtuple(const RunSetup& setup, const MainEvent& main, const Event& vertex, const Event& orig,
                        const Event& recon, std::vector<double>& ntu);

/// @}

}  // namespace simc

#endif  // SIMC_OUTPUT_NTUPLELAYOUT_H
