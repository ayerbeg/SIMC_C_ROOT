// src/spectrometers/hms/HmsLayers.cpp — see include/simc/spectrometers/hms/kernel/HmsLayers.h (task MSC.1).
// The HMS scattering layers: thickness and radiation length are the Fortran PARAMETER expressions (HmsHutConstants.h,
// mc_hms_coll.f), so LayerSpec::compatRadw() is the same double as the Fortran radw. Drift lengths are the nominal
// geometry (the kernel passes the run-time drift, which is the same expression).
#include "simc/spectrometers/hms/kernel/HmsLayers.h"

#include "HmsHutConstants.h"
#include "simc/material/DetectorMaterials.h"
#include "simc/spectrometers/hms/HmsGeometry.h"
#include "simc/material/Materials.h"

namespace simc {
namespace hms {

namespace {

using namespace hut;
using material::LayerKind;
using material::LayerSpec;
using material::LayerStage;
namespace mat = material::mat;

constexpr LayerKind Thin = LayerKind::Thin;
constexpr LayerKind Thick = LayerKind::Thick;
constexpr double halfDcs = 0.5 * hdc_nr_plan * hdc_del_plane;
// mc_hms_coll.f:40, 53: step_size = 6.30/nstep (HmsGeometry.h), coll_radl (DetectorMaterials.h)
constexpr double coll_step = geometry::coll_step_size;
constexpr double coll_radl = material::x0::hms::collimator;

const LayerSpec kRows[kHmsNumLayers] = {
    {"hms.collimator", "collimator, per 1/20 step inside the material (pi/mu with using_HMScoll)",
     "mc_hms_coll.f:37-40,53,112-115", mat::TungstenAlloy, LayerKind::CollimatorStep, LayerStage::Collimator, coll_step,
     coll_radl, true, 20, 0},
    {"hms.exit_window", "spectrometer exit window (0.011 in preformed Al)", "mc_hms_hut.f:57-59,324-325",
     mat::Aluminium, Thin, LayerStage::BeforeDc, hfoil_exit_thick, hfoil_exit_radlen, false, 1, 1},
    {"hms.air_exit_dc1", "air, exit window -> DC1", "mc_hms_hut.f:61-62,331-335", mat::Air, Thick,
     LayerStage::BeforeDc, (hdc_1_zpos - halfDcs) - (hdc_1_zpos - 25.000), hair_radlen, true, 1, 1},
    // DC1 (mc_hms_hut.f:337-381)
    {"hms.dc1_entrance_foil", "DC1 entrance foil (1 mil Mylar)", "mc_hms_hut.f:65-67,338-339", mat::Mylar, Thin,
     LayerStage::Dc, hdc_entr_thick, hdc_entr_radlen, false, 1, 1},
    {"hms.dc1_cathode", "DC1 cathode plane (x6)", "mc_hms_hut.f:80-82,342-343", mat::BeCu, Thin, LayerStage::Dc,
     hdc_cath_thick, hdc_cath_radlen, false, 6, 6},
    {"hms.dc1_gas_a", "DC1 gas, first half-cell (x6)", "mc_hms_hut.f:70-72,344-346", mat::EthaneArgon50, Thin,
     LayerStage::Dc, 0.5 * hdc_thick, hdc_radlen, false, 6, 6},
    {"hms.dc1_wire", "DC1 wire plane (x6; mean thickness)", "mc_hms_hut.f:75-77,349-350", mat::Tungsten, Thin,
     LayerStage::Dc, hdc_wire_thick, hdc_wire_radlen, false, 6, 6},
    {"hms.dc1_gas_b", "DC1 gas, second half-cell (x6)", "mc_hms_hut.f:70-72,365-367", mat::EthaneArgon50, Thin,
     LayerStage::Dc, 0.5 * hdc_thick, hdc_radlen, false, 6, 6},
    {"hms.dc1_exit_foil", "DC1 exit foil (1 mil Mylar)", "mc_hms_hut.f:85-87,371-372", mat::Mylar, Thin,
     LayerStage::Dc, hdc_exit_thick, hdc_exit_radlen, false, 1, 1},
    {"hms.dc1_extra_cathode", "DC1 cathode after the aperture check", "mc_hms_hut.f:80-82,380-381", mat::BeCu, Thin,
     LayerStage::Dc, hdc_cath_thick, hdc_cath_radlen, false, 1, 1},
    {"hms.air_dc1_dc2", "air, DC1 -> DC2 (crosses the focal plane z = 0)", "mc_hms_hut.f:61-62,385-389", mat::Air,
     Thick, LayerStage::Dc, (hdc_2_zpos - halfDcs) - (hdc_1_zpos + halfDcs), hair_radlen, true, 1, 1},
    // DC2 (mc_hms_hut.f:391-436)
    {"hms.dc2_entrance_foil", "DC2 entrance foil (1 mil Mylar)", "mc_hms_hut.f:65-67,392-393", mat::Mylar, Thin,
     LayerStage::Dc, hdc_entr_thick, hdc_entr_radlen, false, 1, 1},
    {"hms.dc2_cathode", "DC2 cathode plane (x6)", "mc_hms_hut.f:80-82,396-397", mat::BeCu, Thin, LayerStage::Dc,
     hdc_cath_thick, hdc_cath_radlen, false, 6, 6},
    {"hms.dc2_gas_a", "DC2 gas, first half-cell (x6)", "mc_hms_hut.f:70-72,398-400", mat::EthaneArgon50, Thin,
     LayerStage::Dc, 0.5 * hdc_thick, hdc_radlen, false, 6, 6},
    {"hms.dc2_wire", "DC2 wire plane (x6; mean thickness)", "mc_hms_hut.f:75-77,403-404", mat::Tungsten, Thin,
     LayerStage::Dc, hdc_wire_thick, hdc_wire_radlen, false, 6, 6},
    {"hms.dc2_gas_b", "DC2 gas, second half-cell (x6; the last one after the last wire)", "mc_hms_hut.f:70-72,420-422",
     mat::EthaneArgon50, Thin, LayerStage::Dc, 0.5 * hdc_thick, hdc_radlen, false, 6, 5},
    {"hms.dc2_exit_foil", "DC2 exit foil (1 mil Mylar)", "mc_hms_hut.f:85-87,426-427", mat::Mylar, Thin,
     LayerStage::AfterLastWire, hdc_exit_thick, hdc_exit_radlen, false, 1, 0},
    {"hms.dc2_extra_cathode", "DC2 cathode after the aperture check", "mc_hms_hut.f:80-82,435-436", mat::BeCu, Thin,
     LayerStage::AfterLastWire, hdc_cath_thick, hdc_cath_radlen, false, 1, 0},
    // aerogel (mc_hms_hut.f:459-478)
    {"hms.air_dc2_aerogel", "air, DC2 -> aerogel", "mc_hms_hut.f:61-62,459-462", mat::Air, Thick, LayerStage::AfterDc,
     haer_zentrance - hdc_2_zpos - halfDcs, hair_radlen, true, 1, 0},
    {"hms.aerogel_entrance_foil", "aerogel entrance foil", "mc_hms_hut.f:90-93,464-465", mat::AluminiumInferred, Thin,
     LayerStage::AfterDc, haer_entr_thick, haer_entr_radlen, false, 1, 0},
    {"hms.aerogel_radiator", "aerogel radiator", "mc_hms_hut.f:95-98,467-470", mat::Aerogel, Thick,
     LayerStage::AfterDc, haer_thick, haer_radlen, true, 1, 0},
    {"hms.aerogel_air", "aerogel diffusion box (air)", "mc_hms_hut.f:100-103,472-475", mat::Air, Thick,
     LayerStage::AfterDc, haer_air_thick, haer_air_radlen, true, 1, 0},
    {"hms.aerogel_exit_foil", "aerogel exit foil", "mc_hms_hut.f:105-108,477-478", mat::AluminiumInferred, Thin,
     LayerStage::AfterDc, haer_exit_thick, haer_exit_radlen, false, 1, 0},
    // first hodoscope (mc_hms_hut.f:481-503)
    {"hms.air_aerogel_s1x", "air, aerogel -> S1X", "mc_hms_hut.f:61-62,482-485", mat::Air, Thick, LayerStage::AfterDc,
     hscin_1x_zpos - haer_zexit, hair_radlen, true, 1, 0},
    {"hms.s1x", "hodoscope S1X", "mc_hms_hut.f:110-112,491-492", mat::Scintillator, Thin, LayerStage::AfterDc,
     hscin_1x_thick, hscin_radlen, false, 1, 0},
    {"hms.air_s1x_s1y", "air, S1X -> S1Y", "mc_hms_hut.f:61-62,494-497", mat::Air, Thick, LayerStage::AfterDc,
     hscin_1y_zpos - hscin_1x_zpos, hair_radlen, true, 1, 0},
    {"hms.s1y", "hodoscope S1Y", "mc_hms_hut.f:110-112,502-503", mat::Scintillator, Thin, LayerStage::AfterDc,
     hscin_1y_thick, hscin_radlen, false, 1, 0},
    {"hms.air_s1y_cherenkov", "air, S1Y -> Cherenkov", "mc_hms_hut.f:61-62,507-510", mat::Air, Thick,
     LayerStage::AfterDc, hcer_zentrance - hscin_1y_zpos, hair_radlen, true, 1, 0},
    // Cherenkov (mc_hms_hut.f:512-529)
    {"hms.cherenkov_entrance_foil", "Cherenkov entrance foil (40 mil Al)", "mc_hms_hut.f:114-117,512-513",
     mat::Aluminium, Thin, LayerStage::AfterDc, hcer_entr_thick, hcer_entr_radlen, false, 1, 0},
    {"hms.cherenkov_gas_entrance_mirror", "Cherenkov gas, entrance -> mirror (0.5 atm Freon)",
     "mc_hms_hut.f:119-126,515-518", mat::Freon12, Thick, LayerStage::AfterDc, hcer_zmirror - hcer_zentrance,
     hcer_radlen, true, 1, 0},
    {"hms.cherenkov_mirror", "Cherenkov mirror (75 um glass + 2 cm Rotacell)", "mc_hms_hut.f:128-131,520-521",
     mat::MirrorComposite, Thin, LayerStage::AfterDc, hcer_mir_thick, hcer_mir_radlen, false, 1, 0},
    {"hms.cherenkov_exit_foil_at_mirror",
     "Cherenkov exit foil scattered at the mirror (Fortran; replaced by the mirror -> exit gas by default)",
     "mc_hms_hut.f:133-136,523-525", mat::AluminiumInferred, Thin, LayerStage::AfterDc, hcer_exit_thick,
     hcer_exit_radlen, false, 1, 0},
    {"hms.cherenkov_gas_mirror_exit",
     "Cherenkov gas, mirror -> exit (not scattered by the Fortran; default-mode correction MSC.1c)",
     "mc_hms_hut.f:119-126,523-526", mat::Freon12, Thick, LayerStage::AfterDc, hcer_zexit - hcer_zmirror, hcer_radlen,
     true, 0, 0},
    {"hms.cherenkov_exit_foil", "Cherenkov exit foil", "mc_hms_hut.f:133-136,528-529", mat::AluminiumInferred, Thin,
     LayerStage::AfterDc, hcer_exit_thick, hcer_exit_radlen, false, 1, 0},
    // second hodoscope and calorimeter (mc_hms_hut.f:531-566)
    {"hms.air_cherenkov_s2x", "air, Cherenkov -> S2X", "mc_hms_hut.f:61-62,533-536", mat::Air, Thick,
     LayerStage::AfterDc, hscin_2x_zpos - hcer_zexit, hair_radlen, true, 1, 0},
    {"hms.s2x", "hodoscope S2X", "mc_hms_hut.f:110-112,541-542", mat::Scintillator, Thin, LayerStage::AfterDc,
     hscin_2x_thick, hscin_radlen, false, 1, 0},
    {"hms.air_s2x_s2y", "air, S2X -> S2Y", "mc_hms_hut.f:61-62,544-547", mat::Air, Thick, LayerStage::AfterDc,
     hscin_2y_zpos - hscin_2x_zpos, hair_radlen, true, 1, 0},
    {"hms.s2y", "hodoscope S2Y", "mc_hms_hut.f:110-112,552-553", mat::Scintillator, Thin, LayerStage::AfterDc,
     hscin_2y_thick, hscin_radlen, false, 1, 0},
    {"hms.air_s2y_calorimeter", "air, S2Y -> back of the calorimeter (lead glass not modelled)",
     "mc_hms_hut.f:61-62,561-566", mat::Air, Thick, LayerStage::AfterDc, hcal_4ta_zpos - hscin_2y_zpos, hair_radlen,
     true, 1, 0},
};

const material::LayerTable kTable{"hms", kRows, kHmsNumLayers};

}  // namespace

const material::LayerTable& LayerTable() { return kTable; }

}  // namespace hms
}  // namespace simc
