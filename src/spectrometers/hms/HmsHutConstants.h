// src/spectrometers/hms/HmsHutConstants.h (private)
// Fortran: hms/mc_hms_hut.f (l.43-200) — PARAMETERs of the HMS detector hut, copied verbatim (moved out of McHmsHut.cpp in
// task MSC.1 so that the layer table HmsLayers.cpp uses the same expressions). real*8 under -fdefault-real-8; the
// parameter-only expressions are folded in double, like the constexpr ones here.
// Radiation lengths: the material::x0 entries of include/simc/material/DetectorMaterials.h (task STYLE.R2), one
// source for every arm; the Fortran value and file:line are given there.
#ifndef SIMC_SRC_SPECTROMETERS_HMS_HUTCONSTANTS_H
#define SIMC_SRC_SPECTROMETERS_HMS_HUTCONSTANTS_H

#include "simc/material/DetectorMaterials.h"

namespace simc {
namespace hms {
namespace hut {

// spectrometer exit window: 0.011 inch preformed aluminum (mc_hms_hut.f:57-59)
constexpr double hfoil_exit_radlen = material::x0::aluminium;
constexpr double hfoil_exit_thick = 0.011 * 2.54;
// spectrometer air gaps
constexpr double hair_radlen = material::x0::air;
// chamber entrance foil, 1 mil of Mylar
constexpr double hdc_entr_radlen = material::x0::mylar;
constexpr double hdc_entr_thick = 0.001 * 2.54;
// chamber gas, 50/50 ethane/argon
constexpr double hdc_radlen = material::x0::dc_gas;
constexpr double hdc_thick = 1.8;
// effective wire plane
constexpr double hdc_wire_radlen = material::x0::dc_wire;
constexpr double hdc_wire_thick = 0.0000049;
// effective cathode plane
constexpr double hdc_cath_radlen = material::x0::becu_cathode;
constexpr double hdc_cath_thick = 0.000177;
// chamber exit foil
constexpr double hdc_exit_radlen = material::x0::mylar;
constexpr double hdc_exit_thick = 0.001 * 2.54;
// Aerogel entrance foil / aerogel / air / exit foil
constexpr double haer_entr_radlen = material::x0::aluminium;
constexpr double haer_entr_thick = 0.15;
constexpr double haer_radlen = material::x0::aerogel;
constexpr double haer_thick = 9.0;
constexpr double haer_air_radlen = material::x0::air;
constexpr double haer_air_thick = 16.0;
constexpr double haer_exit_radlen = material::x0::aluminium;
constexpr double haer_exit_thick = 0.1;
// hodoscopes
constexpr double hscin_radlen = material::x0::scintillator;
// Cherenkov entrance foil, gas (0.5 atm Freon), mirror, exit foil
constexpr double hcer_entr_radlen = material::x0::aluminium;
constexpr double hcer_entr_thick = 0.040 * 2.54;
constexpr double hcer_radlen = material::x0::hms::cherenkov_gas;
constexpr double hcer_mir_radlen = material::x0::cherenkov_mirror;
constexpr double hcer_mir_thick = 2.0;
constexpr double hcer_exit_radlen = material::x0::aluminium;
constexpr double hcer_exit_thick = 0.040 * 2.54;
// shower counter (only used by the commented-out cut)
// Wire chamber resolutions (sigma): real*8 hdc_sigma(1:12) / 12*0.030 /
constexpr double hdc_sigma[12] = {0.030, 0.030, 0.030, 0.030, 0.030, 0.030,
                                  0.030, 0.030, 0.030, 0.030, 0.030, 0.030};
// Wire plane positions
constexpr int hdc_nr_cham = 2;
constexpr int hdc_nr_plan = 6;
constexpr double hdc_1_zpos = -52.1084;
constexpr double hdc_2_zpos = 29.2608;
constexpr double hdc_del_plane = hdc_thick + hdc_wire_thick + hdc_cath_thick;
constexpr double hdc_1_left = 26.0;
constexpr double hdc_1_right = -26.0;
constexpr double hdc_1y_offset = 1.443;
constexpr double hdc_1_top = -56.5;
constexpr double hdc_1_bot = 56.5;
constexpr double hdc_1x_offset = 1.670;
constexpr double hdc_2_left = 26.0;
constexpr double hdc_2_right = -26.0;
constexpr double hdc_2y_offset = 2.753;
constexpr double hdc_2_top = -56.5;
constexpr double hdc_2_bot = 56.5;
constexpr double hdc_2x_offset = 2.758;
// Aerogel positions
constexpr double haer_zentrance = 35.699;
constexpr double haer_zexit = 60.949;
// Scintillator positions and thicknesses
constexpr double hscin_1x_zpos = 77.830;
constexpr double hscin_1y_zpos = 97.520;
constexpr double hscin_2x_zpos = 298.820;
constexpr double hscin_2y_zpos = 318.510;
constexpr double hscin_1x_thick = 1.067;
constexpr double hscin_1y_thick = 1.067;
constexpr double hscin_2x_thick = 1.067;
constexpr double hscin_2y_thick = 1.067;
constexpr double hscin_1x_left = 37.75;
constexpr double hscin_1x_right = -37.75;
constexpr double hscin_1x_offset = -1.3;
constexpr double hscin_1y_top = -60.25;
constexpr double hscin_1y_bot = 60.25;
constexpr double hscin_1y_offset = -1.3;
// hscin_2* limits/offsets exist in the Fortran (2x_offset -0.60, 2y_offset -2.40) but are never used:
// FORTRAN-DIFF-CANDIDATE(D-015 F7): mc_hms_hut.f:537-551 test the second hodoscope with the hscin_1* values.
// Question: copy-paste, or the same active area on purpose? (offsets differ: -0.60/-2.40 vs hodoscope 1)
// Cherenkov position
constexpr double hcer_zentrance = 110.000;
constexpr double hcer_zmirror = 230.000;
constexpr double hcer_zexit = 265.000;
// Calorimeter position
constexpr double hcal_4ta_zpos = 371.69;

constexpr int scintrig = 3;          // set trigger to 3/4
constexpr double nsig_max = 99.0e0;  // max #/sigma for gaussian ran #s

}  // namespace hut
}  // namespace hms
}  // namespace simc

#endif
