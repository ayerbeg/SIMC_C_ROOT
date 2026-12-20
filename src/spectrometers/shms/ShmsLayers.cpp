// src/spectrometers/shms/ShmsLayers.cpp — see include/simc/spectrometers/shms/kernel/ShmsLayers.h (task MSC.1).
// Thickness and radiation length are the Fortran PARAMETER expressions (ShmsHutConstants.h = shms/hut.inc,
// mc_shms_coll.f), so LayerSpec::compatRadw() is the Fortran radw. Drift lengths are the nominal geometry
// (mc_shms_hut.f; the kernel passes the run-time drift, the same expression).
#include "simc/spectrometers/shms/kernel/ShmsLayers.h"

#include "ShmsHutConstants.h"
#include "simc/material/DetectorMaterials.h"
#include "simc/spectrometers/shms/ShmsGeometry.h"
#include "simc/material/Materials.h"

namespace simc {
namespace shms {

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
constexpr LayerStage Dead = LayerStage::Dead;
// mc_shms_hut.f:74-88: hdc_del_plane is a local variable (= the same sum)
constexpr double del = hdc_thick + hdc_wire_thick + hdc_cath_thick;
// mc_shms_coll.f:41, 54: step_size = 6.35/nstep (ShmsGeometry.h), coll_radl (DetectorMaterials.h)
constexpr double coll_step = geometry::coll_step_size;
constexpr double coll_radl = material::x0::shms::collimator;

const LayerSpec kRows[kShmsNumLayers] = {
    {"shms.collimator", "collimator, per 1/20 step inside the material (pi/mu with using_SHMScoll)",
     "mc_shms_coll.f:38-41,54,114-117", mat::TungstenAlloy, LayerKind::CollimatorStep, LayerStage::Collimator,
     coll_step, coll_radl, true, 20, 0},
    {"shms.exit_window", "spectrometer exit window (20 mil Al)", "hut.inc:17-19; mc_shms_hut.f:99-100", mat::Aluminium,
     Thin, Before, hfoil_exit_thick, hfoil_exit_radlen, false, 1, 1},
    // noble-gas Cherenkov (hcer_1)
    {"shms.ngc_entrance_foil", "NGC entrance foil (2 mil Tedlar)", "hut.inc:64-67; mc_shms_hut.f:101-102", mat::Tedlar,
     Thin, Before, hcer_entr_thick, hcer_entr_radlen, false, 1, 1},
    {"shms.ngc_gas_entrance_mirror", "NGC gas, entrance -> mirror (argon, 1 atm)", "hut.inc:68-70; mc_shms_hut.f:103-107",
     mat::Argon, Thick, Before, hcer_1_zmirror - hcer_1_zentrance - hcer_mirglass_thick / 2, hcer_1_radlen, true, 1,
     1},
    {"shms.ngc_mirror", "NGC mirror (3 mm SiO2, no backing)", "hut.inc:71-74; mc_shms_hut.f:111-112", mat::SiO2Glass,
     Thin, Before, hcer_mirglass_thick, hcer_mirglass_radlen, false, 1, 1},
    {"shms.ngc_gas_mirror_exit", "NGC gas, mirror -> exit (argon, 1 atm)", "hut.inc:68-70; mc_shms_hut.f:114-117",
     mat::Argon, Thick, Before, hcer_1_zexit - hcer_1_zmirror - hcer_mirglass_thick / 2, hcer_1_radlen, true, 1, 1},
    {"shms.ngc_exit_foil", "NGC exit foil (2 mil Tedlar)", "hut.inc:75-78; mc_shms_hut.f:119-120", mat::Tedlar, Thin,
     Before, hcer_exit_thick, hcer_exit_radlen, false, 1, 1},
    // vacuum pipe / helium bag (cer_flag = .false.; mc_shms.f:257-258 hard-wire cer_flag = .true.)
    {"shms.vacuum_exit_window", "exit window, vacuum-pipe option (dead)", "hut.inc:17-19; mc_shms_hut.f:128-129",
     mat::Aluminium, Thin, Dead, hfoil_exit_thick, hfoil_exit_radlen, false, 0, 0},
    {"shms.hebag_exit_window", "exit window, helium-bag option (dead)", "hut.inc:17-19; mc_shms_hut.f:134-135",
     mat::Aluminium, Thin, Dead, hfoil_exit_thick, hfoil_exit_radlen, false, 0, 0},
    {"shms.hebag_entrance_al", "helium-bag entrance Al (dead)", "hut.inc:31-33; mc_shms_hut.f:136-137", mat::Aluminium,
     Thin, Dead, helbag_al_thick, helbag_al_radlen, false, 0, 0},
    {"shms.hebag_entrance_mylar", "helium-bag entrance mylar (dead)", "hut.inc:28-30; mc_shms_hut.f:138-139",
     mat::Mylar, Thin, Dead, helbag_mylar_thick, helbag_mylar_radlen, false, 0, 0},
    {"shms.hebag_helium", "helium bag gas (dead)", "hut.inc:25-27; mc_shms_hut.f:140-144", mat::Helium, Thick, Dead,
     hcer_1_zexit - hcer_1_zentrance, helbag_hel_radlen, true, 0, 0},
    {"shms.hebag_exit_al", "helium-bag exit Al (dead)", "hut.inc:31-33; mc_shms_hut.f:146-147", mat::Aluminium, Thin,
     Dead, helbag_al_thick, helbag_al_radlen, false, 0, 0},
    {"shms.hebag_exit_mylar", "helium-bag exit mylar (dead)", "hut.inc:28-30; mc_shms_hut.f:148-149", mat::Mylar, Thin,
     Dead, helbag_mylar_thick, helbag_mylar_radlen, false, 0, 0},
    {"shms.air_ngc_dc1", "air, NGC exit -> DC1", "hut.inc:22-24; mc_shms_hut.f:160-165", mat::Air, Thick, Before,
     (hdc_1_zpos - 0.5 * hdc_nr_plan * del) - hcer_1_zexit, hair_radlen, true, 1, 1},
    // DC1
    {"shms.dc1_entrance_foil", "DC1 entrance foil (1 mil Mylar)", "hut.inc:35-38; mc_shms_hut.f:169-170", mat::Mylar,
     Thin, Dc, hdc_entr_thick, hdc_entr_radlen, false, 1, 1},
    {"shms.dc1_cathode", "DC1 cathode plane (x6; 1 mil Kapton)", "hut.inc:50-53; mc_shms_hut.f:173-174", mat::Kapton,
     Thin, Dc, hdc_cath_thick, hdc_cath_radlen, false, 6, 6},
    {"shms.dc1_gas_a", "DC1 gas, first half-cell (x6)", "hut.inc:40-43; mc_shms_hut.f:175-177", mat::EthaneArgon50,
     Thin, Dc, 0.5 * hdc_thick, hdc_radlen, false, 6, 6},
    {"shms.dc1_wire", "DC1 wire plane (x6; mean thickness)", "hut.inc:45-48; mc_shms_hut.f:180-181", mat::Tungsten,
     Thin, Dc, hdc_wire_thick, hdc_wire_radlen, false, 6, 6},
    {"shms.dc1_gas_b", "DC1 gas, second half-cell (x6)", "hut.inc:40-43; mc_shms_hut.f:200-202", mat::EthaneArgon50,
     Thin, Dc, 0.5 * hdc_thick, hdc_radlen, false, 6, 6},
    {"shms.dc1_exit_foil", "DC1 exit foil (1 mil Mylar)", "hut.inc:55-58; mc_shms_hut.f:206-207", mat::Mylar, Thin, Dc,
     hdc_exit_thick, hdc_exit_radlen, false, 1, 1},
    {"shms.dc1_extra_cathode", "DC1 cathode after the aperture check", "hut.inc:50-53; mc_shms_hut.f:221-222",
     mat::Kapton, Thin, Dc, hdc_cath_thick, hdc_cath_radlen, false, 1, 1},
    {"shms.air_dc1_dc2", "air, DC1 -> DC2 (crosses the focal plane z = 0)", "hut.inc:22-24; mc_shms_hut.f:228-234",
     mat::Air, Thick, Dc, hdc_2_zpos - hdc_1_zpos - hdc_nr_plan * del, hair_radlen, true, 1, 1},
    // DC2
    {"shms.dc2_entrance_foil", "DC2 entrance foil (1 mil Mylar)", "hut.inc:35-38; mc_shms_hut.f:237-238", mat::Mylar,
     Thin, Dc, hdc_entr_thick, hdc_entr_radlen, false, 1, 1},
    {"shms.dc2_cathode", "DC2 cathode plane (x6; 1 mil Kapton)", "hut.inc:50-53; mc_shms_hut.f:241-242", mat::Kapton,
     Thin, Dc, hdc_cath_thick, hdc_cath_radlen, false, 6, 6},
    {"shms.dc2_gas_a", "DC2 gas, first half-cell (x6)", "hut.inc:40-43; mc_shms_hut.f:243-245", mat::EthaneArgon50,
     Thin, Dc, 0.5 * hdc_thick, hdc_radlen, false, 6, 6},
    {"shms.dc2_wire", "DC2 wire plane (x6; mean thickness)", "hut.inc:45-48; mc_shms_hut.f:248-249", mat::Tungsten,
     Thin, Dc, hdc_wire_thick, hdc_wire_radlen, false, 6, 6},
    {"shms.dc2_gas_b", "DC2 gas, second half-cell (x6; the last one after the last wire)",
     "hut.inc:40-43; mc_shms_hut.f:266-268", mat::EthaneArgon50, Thin, Dc, 0.5 * hdc_thick, hdc_radlen, false, 6, 5},
    {"shms.dc2_exit_foil", "DC2 exit foil (1 mil Mylar)", "hut.inc:55-58; mc_shms_hut.f:272-273", mat::Mylar, Thin,
     LayerStage::AfterLastWire, hdc_exit_thick, hdc_exit_radlen, false, 1, 0},
    {"shms.dc2_extra_cathode", "DC2 cathode after the aperture check", "hut.inc:50-53; mc_shms_hut.f:286-287",
     mat::Kapton, Thin, LayerStage::AfterLastWire, hdc_cath_thick, hdc_cath_radlen, false, 1, 0},
    // S1
    {"shms.air_dc2_s1x", "air, DC2 -> S1X", "hut.inc:22-24; mc_shms_hut.f:291-295", mat::Air, Thick, After,
     hscin_1x_zpos - hdc_2_zpos - 0.5 * hdc_nr_plan * del, hair_radlen, true, 1, 0},
    {"shms.s1x", "hodoscope S1X", "hut.inc:60-62; mc_shms_hut.f:305-306", mat::Scintillator, Thin, After,
     hscin_1x_thick, hscin_radlen, false, 1, 0},
    {"shms.air_s1x_s1y", "air, S1X -> S1Y", "hut.inc:22-24; mc_shms_hut.f:307-310", mat::Air, Thick, After,
     hscin_1y_zpos - hscin_1x_zpos, hair_radlen, true, 1, 0},
    {"shms.s1y", "hodoscope S1Y", "hut.inc:60-62; mc_shms_hut.f:320-321", mat::Scintillator, Thin, After,
     hscin_1y_thick, hscin_radlen, false, 1, 0},
    {"shms.air_s1y_hgc", "air, S1Y -> heavy-gas Cherenkov", "hut.inc:22-24; mc_shms_hut.f:325-329", mat::Air, Thick,
     After, hcer_2_zentrance - hscin_1y_zpos, hair_radlen, true, 1, 0},
    // heavy-gas Cherenkov (hcer_2)
    {"shms.hgc_entrance_foil", "HGC entrance foil (40 mil Al)", "hut.inc:82-85; mc_shms_hut.f:331-332", mat::Aluminium,
     Thin, After, hcer_2_entr_thick, hcer_2_entr_radlen, false, 1, 0},
    {"shms.hgc_gas_entrance_mirror", "HGC gas, entrance -> mirror ('2 atm of Freon', X0 1202.5 cm)",
     "hut.inc:96-99; mc_shms_hut.f:334-337", mat::FreonHgc, Thick, After, hcer_2_zmirror - hcer_2_zentrance,
     hcer_2_radlen, true, 1, 0},
    {"shms.hgc_mirror", "HGC mirror (glass + Rotacell, as the HMS)", "hut.inc:105-107; mc_shms_hut.f:340-341",
     mat::MirrorComposite, Thin, After, hcer_mir_thick, hcer_mir_radlen, false, 1, 0},
    {"shms.hgc_gas_mirror_exit", "HGC gas, mirror -> exit", "hut.inc:96-99; mc_shms_hut.f:343-346", mat::FreonHgc,
     Thick, After, hcer_2_zexit - hcer_2_zmirror, hcer_2_radlen, true, 1, 0},
    {"shms.hgc_exit_foil", "HGC exit foil (40 mil Al)", "hut.inc:110-113; mc_shms_hut.f:348-349", mat::Aluminium, Thin,
     After, hcer_2_exit_thick, hcer_2_exit_radlen, false, 1, 0},
    // S2 and calorimeter
    {"shms.air_hgc_s2x", "air, HGC -> S2X (no aerogel detector modelled)", "hut.inc:22-24; mc_shms_hut.f:353-356",
     mat::Air, Thick, After, hscin_2x_zpos - hcer_2_zexit, hair_radlen, true, 1, 0},
    {"shms.s2x", "hodoscope S2X", "hut.inc:60-62; mc_shms_hut.f:366-367", mat::Scintillator, Thin, After,
     hscin_2x_thick, hscin_radlen, false, 1, 0},
    {"shms.air_s2x_s2y", "air, S2X -> S2Y", "hut.inc:22-24; mc_shms_hut.f:368-371", mat::Air, Thick, After,
     hscin_2y_zpos - hscin_2x_zpos, hair_radlen, true, 1, 0},
    {"shms.s2y", "hodoscope S2Y", "hut.inc:60-62; mc_shms_hut.f:381-382", mat::Scintillator, Thin, After,
     hscin_2y_thick, hscin_radlen, false, 1, 0},
    {"shms.air_s2y_calorimeter", "air, S2Y -> back of the calorimeter (lead glass not modelled)",
     "hut.inc:22-24; mc_shms_hut.f:389-393", mat::Air, Thick, After, hcal_4ta_zpos - hscin_2y_zpos, hair_radlen, true,
     1, 0},
};

const material::LayerTable kTable{"shms", kRows, kShmsNumLayers};

}  // namespace

const material::LayerTable& LayerTable() { return kTable; }

}  // namespace shms
}  // namespace simc
