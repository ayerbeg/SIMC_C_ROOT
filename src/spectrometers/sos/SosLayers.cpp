// src/spectrometers/sos/SosLayers.cpp — see include/simc/spectrometers/sos/kernel/SosLayers.h (task MSC.1).
// Thickness and radiation length are the Fortran PARAMETER expressions (SosHutConstants.h = mc_sos_hut.f), so
// LayerSpec::compatRadw() is the Fortran radw (the exit window: thick/radlen, then /cos(sfoil_exit_ang) = /1 in the
// kernel). Drift lengths are the nominal geometry (the kernel passes the run-time drift).
#include "simc/spectrometers/sos/kernel/SosLayers.h"

#include "SosHutConstants.h"
#include "simc/material/Materials.h"

namespace simc {
namespace sos {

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
constexpr double halfDcs = 0.5 * sdc_nr_plan * sdc_del_plane;

const LayerSpec kRows[kSosNumLayers] = {
    {"sos.exit_window", "spectrometer exit window (15 mil Kevlar + 5 mil Mylar as 20 mil, X0 53.3 cm)",
     "mc_sos_hut.f:42-48,282-286", mat::KevlarMylarComposite, Thin, Before, sfoil_exit_thick, sfoil_exit_radlen, false,
     1, 1},
    {"sos.air_exit_dc1", "air, exit window -> DC1", "mc_sos_hut.f:50-52,297-299", mat::Air, Thick, Before,
     (sdc_1_zpos - halfDcs) - sfoil_exit_zpos, sair_radlen, true, 1, 1},
    {"sos.dc1_cathode", "DC1 cathode foil (x6; 1/2 mil Mylar)", "mc_sos_hut.f:64-67,305-306", mat::Mylar, Thin, Dc,
     sdc_cath_thick, sdc_cath_radlen, false, 6, 6},
    {"sos.dc1_gas_a", "DC1 gas, first half-cell (x6)", "mc_sos_hut.f:54-57,307-309", mat::EthaneArgonInferred, Thin,
     Dc, 0.5 * sdc_thick, sdc_radlen, false, 6, 6},
    {"sos.dc1_wire", "DC1 wire plane (x6; 60 um field + 30 um sense W)", "mc_sos_hut.f:59-62,312-313", mat::Tungsten,
     Thin, Dc, sdc_wire_thick, sdc_wire_radlen, false, 6, 6},
    {"sos.dc1_gas_b", "DC1 gas, second half-cell (x6)", "mc_sos_hut.f:54-57,328-330", mat::EthaneArgonInferred, Thin,
     Dc, 0.5 * sdc_thick, sdc_radlen, false, 6, 6},
    {"sos.dc1_closing_cathode", "DC1 closing cathode foil", "mc_sos_hut.f:64-67,341-342", mat::Mylar, Thin, Dc,
     sdc_cath_thick, sdc_cath_radlen, false, 1, 1},
    {"sos.air_dc1_dc2", "air, DC1 -> DC2", "mc_sos_hut.f:50-52,345-348", mat::Air, Thick, Dc,
     sdc_2_zpos - sdc_1_zpos - sdc_nr_plan * sdc_del_plane, sair_radlen, true, 1, 1},
    {"sos.dc2_cathode", "DC2 cathode foil (x6; 1/2 mil Mylar)", "mc_sos_hut.f:64-67,354-355", mat::Mylar, Thin, Dc,
     sdc_cath_thick, sdc_cath_radlen, false, 6, 6},
    {"sos.dc2_gas_a", "DC2 gas, first half-cell (x6)", "mc_sos_hut.f:54-57,356-358", mat::EthaneArgonInferred, Thin,
     Dc, 0.5 * sdc_thick, sdc_radlen, false, 6, 6},
    {"sos.dc2_wire", "DC2 wire plane (x6)", "mc_sos_hut.f:59-62,361-362", mat::Tungsten, Thin, Dc, sdc_wire_thick,
     sdc_wire_radlen, false, 6, 6},
    {"sos.dc2_gas_b", "DC2 gas, second half-cell (x6; the last one after the last wire)", "mc_sos_hut.f:54-57,378-380",
     mat::EthaneArgonInferred, Thin, Dc, 0.5 * sdc_thick, sdc_radlen, false, 6, 5},
    {"sos.dc2_closing_cathode", "DC2 closing cathode foil", "mc_sos_hut.f:64-67,391-392", mat::Mylar, Thin,
     LayerStage::AfterLastWire, sdc_cath_thick, sdc_cath_radlen, false, 1, 0},
    {"sos.air_dc2_s1y", "air, DC2 -> S1Y", "mc_sos_hut.f:50-52,416-419", mat::Air, Thick, After,
     sscin_1y_zpos - sdc_2_zpos - halfDcs, sair_radlen, true, 1, 0},
    {"sos.s1y", "hodoscope S1Y", "mc_sos_hut.f:69-71,425-426", mat::Scintillator, Thin, After, sscin_1y_thick,
     sscin_radlen, false, 1, 0},
    {"sos.air_s1y_s1x", "air, S1Y -> S1X", "mc_sos_hut.f:50-52,428-430", mat::Air, Thick, After,
     sscin_1x_zpos - sscin_1y_zpos, sair_radlen, true, 1, 0},
    {"sos.s1x", "hodoscope S1X", "mc_sos_hut.f:69-71,436-437", mat::Scintillator, Thin, After, sscin_1x_thick,
     sscin_radlen, false, 1, 0},
    {"sos.air_s1x_cherenkov", "air, S1X -> Cherenkov", "mc_sos_hut.f:50-52,441-443", mat::Air, Thick, After,
     scer_zentrance - sscin_1x_zpos, sair_radlen, true, 1, 0},
    {"sos.cherenkov_entrance_foil", "Cherenkov entrance foil (0.5 mm Al, '+' guess)", "mc_sos_hut.f:73-76,446-447",
     mat::Aluminium, Thin, After, scer_entr_thick, scer_entr_radlen, false, 1, 0},
    {"sos.cherenkov_gas_entrance_mirror", "Cherenkov gas, entrance -> mirror (Freon 12, 1 atm)",
     "mc_sos_hut.f:78-80,449-451", mat::Freon12, Thick, After, scer_zmirror - scer_zentrance, scer_radlen, true, 1, 0},
    {"sos.cherenkov_mirror", "Cherenkov mirror (75 um + 2 cm Rotacell)", "mc_sos_hut.f:82-85,454-455",
     mat::MirrorComposite, Thin, After, scer_mir_thick, scer_mir_radlen, false, 1, 0},
    {"sos.cherenkov_gas_mirror_exit", "Cherenkov gas, mirror -> exit (Freon 12)", "mc_sos_hut.f:78-80,457-459",
     mat::Freon12, Thick, After, scer_zexit - scer_zmirror, scer_radlen, true, 1, 0},
    {"sos.cherenkov_exit_foil", "Cherenkov exit foil (0.5 mm Al)", "mc_sos_hut.f:87-90,462-463", mat::Aluminium, Thin,
     After, scer_exit_thick, scer_exit_radlen, false, 1, 0},
    {"sos.air_cherenkov_s2y", "air, Cherenkov -> S2Y", "mc_sos_hut.f:50-52,467-469", mat::Air, Thick, After,
     sscin_2y_zpos - scer_zexit, sair_radlen, true, 1, 0},
    {"sos.s2y", "hodoscope S2Y", "mc_sos_hut.f:69-71,475-476", mat::Scintillator, Thin, After, sscin_2y_thick,
     sscin_radlen, false, 1, 0},
    {"sos.air_s2y_s2x", "air, S2Y -> S2X", "mc_sos_hut.f:50-52,478-480", mat::Air, Thick, After,
     sscin_2x_zpos - sscin_2y_zpos, sair_radlen, true, 1, 0},
    {"sos.s2x", "hodoscope S2X", "mc_sos_hut.f:69-71,486-487", mat::Scintillator, Thin, After, sscin_2x_thick,
     sscin_radlen, false, 1, 0},
    {"sos.air_s2x_calorimeter", "air, S2X -> back of the calorimeter (lead glass not modelled)",
     "mc_sos_hut.f:50-52,499-501", mat::Air, Thick, After, scal_4ta_zpos - sscin_2x_zpos, sair_radlen, true, 1, 0},
};

const material::LayerTable kTable{"sos", kRows, kSosNumLayers};

}  // namespace

const material::LayerTable& LayerTable() { return kTable; }

}  // namespace sos
}  // namespace simc
