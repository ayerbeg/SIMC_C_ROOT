// src/spectrometers/hrs/HrsLayers.cpp — see include/simc/spectrometers/hrs/kernel/HrsLayers.h (task MSC.1).
// Thickness and radiation length are the Fortran PARAMETER expressions (HrsHutConstants.h = mc_hrsr_hut.f), so
// LayerSpec::compatRadw() is the Fortran radw. Drift lengths are the nominal geometry; the drift from the exit window
// uses the nominal zinit = -15.522 cm (mc_hrsr.f:497-506 "Vacuum window is 15.522cm before FP"; the kernel passes the
// run-time zinit). Fortran line numbers are those of hrsr/mc_hrsr_hut.f (identical in hrsl/mc_hrsl_hut.f).
#include "simc/spectrometers/hrs/kernel/HrsLayers.h"

#include "HrsHutConstants.h"
#include "simc/material/Materials.h"

namespace simc {
namespace hrs {

namespace {

using namespace hut;
using material::LayerKind;
using material::LayerSpec;
using material::LayerStage;
namespace mat = material::mat;

constexpr LayerKind Thin = LayerKind::Thin;
constexpr LayerKind Thick = LayerKind::Thick;
constexpr LayerStage Before = LayerStage::BeforeDc;
constexpr LayerStage Dc = LayerStage::Dc;
constexpr LayerStage After = LayerStage::AfterDc;
constexpr double halfDcs = 0.5 * hdc_nr_plan * hdc_del_plane;
constexpr double zinit_nominal = -15.522;

const LayerSpec kRows[kHrsNumLayers] = {
    {"hrs.exit_window", "spectrometer exit window (0.1 mm Ti)", "mc_hrsr_hut.f:42-45,240-241", mat::Titanium, Thin,
     Before, hfoil_exit_thick, hfoil_exit_radlen, false, 1, 1},
    {"hrs.air_exit_dc1", "air, exit window -> VDC1", "mc_hrsr_hut.f:47-49,246-250", mat::Air, Thick, Before,
     (hdc_1_zpos - halfDcs) - zinit_nominal, hair_radlen, true, 1, 1},
    {"hrs.dc1_entrance_foil", "VDC1 entrance foil (Kapton; code 0.00018 in, comment '.18 mm')",
     "mc_hrsr_hut.f:53-56,253-254", mat::Kapton, Thin, Dc, hdc_entr_thick, hdc_entr_radlen, false, 1, 1},
    {"hrs.dc1_cathode", "VDC1 cathode (x6; Be/Cu as the HMS)", "mc_hrsr_hut.f:70-73,257-258", mat::BeCu, Thin, Dc,
     hdc_cath_thick, hdc_cath_radlen, false, 6, 6},
    {"hrs.dc1_gas_a", "VDC1 gas, first half (x6; 35/65 ethane/argon, thickness 'made up')",
     "mc_hrsr_hut.f:58-62,259-261", mat::EthaneArgon35, Thin, Dc, 0.5 * hdc_thick, hdc_radlen, false, 6, 6},
    {"hrs.dc1_wire", "VDC1 wire plane (x6; mean thickness)", "mc_hrsr_hut.f:65-68,264-265", mat::Tungsten, Thin, Dc,
     hdc_wire_thick, hdc_wire_radlen, false, 6, 6},
    {"hrs.dc1_gas_b", "VDC1 gas, second half (x6)", "mc_hrsr_hut.f:58-62,281-283", mat::EthaneArgon35, Thin, Dc,
     0.5 * hdc_thick, hdc_radlen, false, 6, 6},
    {"hrs.dc1_exit_foil", "VDC1 exit foil (Kapton)", "mc_hrsr_hut.f:75-78,287-288", mat::Kapton, Thin, Dc,
     hdc_exit_thick, hdc_exit_radlen, false, 1, 1},
    {"hrs.dc1_closing_cathode", "VDC1 closing cathode", "mc_hrsr_hut.f:70-73,305-306", mat::BeCu, Thin, Dc,
     hdc_cath_thick, hdc_cath_radlen, false, 1, 1},
    {"hrs.air_dc1_dc2", "air, VDC1 -> VDC2", "mc_hrsr_hut.f:47-49,310-313", mat::Air, Thick, Dc,
     hdc_2_zpos - hdc_1_zpos - hdc_nr_plan * hdc_del_plane, hair_radlen, true, 1, 1},
    {"hrs.dc2_entrance_foil", "VDC2 entrance foil (Kapton)", "mc_hrsr_hut.f:53-56,316-317", mat::Kapton, Thin, Dc,
     hdc_entr_thick, hdc_entr_radlen, false, 1, 1},
    {"hrs.dc2_cathode", "VDC2 cathode (x6)", "mc_hrsr_hut.f:70-73,320-321", mat::BeCu, Thin, Dc, hdc_cath_thick,
     hdc_cath_radlen, false, 6, 6},
    {"hrs.dc2_gas_a", "VDC2 gas, first half (x6)", "mc_hrsr_hut.f:58-62,322-324", mat::EthaneArgon35, Thin, Dc,
     0.5 * hdc_thick, hdc_radlen, false, 6, 6},
    {"hrs.dc2_wire", "VDC2 wire plane (x6)", "mc_hrsr_hut.f:65-68,327-328", mat::Tungsten, Thin, Dc, hdc_wire_thick,
     hdc_wire_radlen, false, 6, 6},
    {"hrs.dc2_gas_b", "VDC2 gas, second half (x6; the last one after the last wire)", "mc_hrsr_hut.f:58-62,344-346",
     mat::EthaneArgon35, Thin, Dc, 0.5 * hdc_thick, hdc_radlen, false, 6, 5},
    {"hrs.dc2_exit_foil", "VDC2 exit foil (Kapton)", "mc_hrsr_hut.f:75-78,350-351", mat::Kapton, Thin,
     LayerStage::AfterLastWire, hdc_exit_thick, hdc_exit_radlen, false, 1, 0},
    {"hrs.dc2_closing_cathode", "VDC2 closing cathode", "mc_hrsr_hut.f:70-73,368-369", mat::BeCu, Thin,
     LayerStage::AfterLastWire, hdc_cath_thick, hdc_cath_radlen, false, 1, 0},
    {"hrs.air_dc2_s1", "air, VDC2 -> S1", "mc_hrsr_hut.f:47-49,393-396", mat::Air, Thick, After,
     hscin_1x_zpos - hdc_2_zpos - halfDcs, hair_radlen, true, 1, 0},
    {"hrs.s1", "scintillator S1", "mc_hrsr_hut.f:80-82,405-406", mat::Scintillator, Thin, After, hscin_1x_thick,
     hscin_radlen, false, 1, 0},
    {"hrs.air_s1_cherenkov", "air, S1 -> Cherenkov", "mc_hrsr_hut.f:47-49,410-413", mat::Air, Thick, After,
     hcer_zentrance - hscin_1x_zpos, hair_radlen, true, 1, 0},
    {"hrs.cherenkov_entrance_foil", "Cherenkov entrance foil (comment: 40 mil Tedlar; X0 8.90 cm = Al)",
     "mc_hrsr_hut.f:84-87,415-416", mat::TedlarAsAluminium, Thin, After, hcer_entr_thick, hcer_entr_radlen, false, 1,
     0},
    {"hrs.cherenkov_gas_entrance_mirror", "Cherenkov gas, entrance -> mirror (CO2, 0.5 atm)",
     "mc_hrsr_hut.f:89-95,418-421", mat::CO2, Thick, After, hcer_zmirror - hcer_zentrance, hcer_radlen, true, 1, 0},
    {"hrs.cherenkov_mirror", "Cherenkov mirror (75 um + 2 cm Rotacell)", "mc_hrsr_hut.f:97-100,423-424",
     mat::MirrorComposite, Thin, After, hcer_mir_thick, hcer_mir_radlen, false, 1, 0},
    {"hrs.cherenkov_gas_mirror_exit", "Cherenkov gas, mirror -> exit (CO2, 0.5 atm)", "mc_hrsr_hut.f:89-95,426-429",
     mat::CO2, Thick, After, hcer_zexit - hcer_zmirror, hcer_radlen, true, 1, 0},
    {"hrs.cherenkov_exit_foil", "Cherenkov exit foil", "mc_hrsr_hut.f:102-105,431-432", mat::AluminiumInferred, Thin,
     After, hcer_exit_thick, hcer_exit_radlen, false, 1, 0},
    {"hrs.air_cherenkov_s2", "air, Cherenkov -> S2", "mc_hrsr_hut.f:47-49,436-439", mat::Air, Thick, After,
     hscin_2x_zpos - hcer_zexit, hair_radlen, true, 1, 0},
    {"hrs.s2", "scintillator S2", "mc_hrsr_hut.f:80-82,448-449", mat::Scintillator, Thin, After, hscin_2x_thick,
     hscin_radlen, false, 1, 0},
    {"hrs.air_s2_calorimeter", "air, S2 -> back of the calorimeter (lead glass not modelled)",
     "mc_hrsr_hut.f:47-49,453-456", mat::Air, Thick, After, hcal_4ta_zpos - hscin_2x_zpos, hair_radlen, true, 1, 0},
};

const material::LayerTable kTable{"hrs", kRows, kHrsNumLayers};

}  // namespace

const material::LayerTable& LayerTable() { return kTable; }

}  // namespace hrs
}  // namespace simc
