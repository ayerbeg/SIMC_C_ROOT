// src/spectrometers/hrs/HrsHutConstants.h (private)
// Fortran: hrsr/mc_hrsr_hut.f = hrsl/mc_hrsl_hut.f (l.40-170) — PARAMETERs of the HRS detector hut, copied verbatim (moved
// out of McHrsHut.cpp in task MSC.1 so that the layer table HrsLayers.cpp uses the same expressions). real*8 under
// -fdefault-real-8; the parameter-only expressions are folded in double, like the constexpr ones here.
// Radiation lengths: the material::x0 entries of include/simc/material/DetectorMaterials.h (task STYLE.R2), one
// source for every arm; the Fortran value and file:line are given there.
#ifndef SIMC_SRC_SPECTROMETERS_HRS_HUTCONSTANTS_H
#define SIMC_SRC_SPECTROMETERS_HRS_HUTCONSTANTS_H

#include "simc/material/DetectorMaterials.h"

namespace simc {
namespace hrs {
namespace hut {

// spectrometer exit window, 0.1 mm of titanium (X0=3.56cm)
constexpr double hfoil_exit_radlen = material::x0::hrs::titanium;
constexpr double hfoil_exit_thick = 0.01;
// spectrometer air gaps
constexpr double hair_radlen = material::x0::air;
// chamber entrance foil, .18 mm of Kapton
constexpr double hdc_entr_radlen = material::x0::hrs::kapton;
constexpr double hdc_entr_thick = 0.00018 * 2.54;
// chamber gas, 35/65 ethane/argon
constexpr double hdc_radlen = material::x0::dc_gas;
constexpr double hdc_thick = 1.5;
// effective wire plane
constexpr double hdc_wire_radlen = material::x0::dc_wire;
constexpr double hdc_wire_thick = 0.0000049;
// effective cathode plane, Be/Cu
constexpr double hdc_cath_radlen = material::x0::becu_cathode;
constexpr double hdc_cath_thick = 0.000177;
// chamber exit foil
constexpr double hdc_exit_radlen = material::x0::hrs::kapton;
constexpr double hdc_exit_thick = 0.00018 * 2.54;
// hodoscopes
constexpr double hscin_radlen = material::x0::scintillator;
// Cherenkov entrance foil, 0.5 atm CO2, mirror, exit foil
constexpr double hcer_entr_radlen = material::x0::aluminium;
constexpr double hcer_entr_thick = 0.040 * 2.54;
constexpr double hcer_radlen = material::x0::hrs::cherenkov_gas;
constexpr double hcer_mir_radlen = material::x0::cherenkov_mirror;
constexpr double hcer_mir_thick = 2.0;
constexpr double hcer_exit_radlen = material::x0::aluminium;
constexpr double hcer_exit_thick = 0.040 * 2.54;

constexpr double hdc_sigma[12] = {0.0225, 0.0225, 0.0225, 0.0225, 0.0225, 0.0225,
                                  0.0225, 0.0225, 0.0225, 0.0225, 0.0225, 0.0225};
constexpr int hdc_nr_cham = 2;
constexpr int hdc_nr_plan = 6;
// Drift chamber 1 is the focal plane, so shift all zpos values by 25cm
constexpr double hdc_1_zpos = -25.0 + 25.0;
constexpr double hdc_2_zpos = 25.0 + 25.0;
constexpr double hdc_del_plane = hdc_thick + hdc_wire_thick + hdc_cath_thick;
constexpr double hdc_1_left = 14.4;
constexpr double hdc_1_right = -14.4;
constexpr double hdc_1y_offset = 0.000;
constexpr double hdc_1_top = -105.6;
constexpr double hdc_1_bot = 105.6;
constexpr double hdc_1x_offset = 0.000;
constexpr double hdc_2_left = 14.4;
constexpr double hdc_2_right = -14.4;
constexpr double hdc_2y_offset = 0.000;
constexpr double hdc_2_top = -105.6;
constexpr double hdc_2_bot = 105.6;
constexpr double hdc_2x_offset = 0.000;
// Scintillators
constexpr double hscin_1x_zpos = 95.0 + 25.0;
constexpr double hscin_2x_zpos = 288.3 + 25.0;
constexpr double hscin_1x_thick = 0.5 * 1.067;
constexpr double hscin_2x_thick = 0.5 * 1.067;
constexpr double hscin_1x_left = 18.0;
constexpr double hscin_1x_right = -18.0;
constexpr double hscin_2x_left = 30.0;
constexpr double hscin_2x_right = -30.0;
// Cherenkov
constexpr double hcer_zentrance = 137.0 + 25.0;
constexpr double hcer_zmirror = 197.0 + 25.0;
constexpr double hcer_zexit = 237.0 + 25.0;
// Calorimeter back plane (the aperture/fiducial cuts are commented out, l.463-470, 480-487)
constexpr double hcal_4ta_zpos = 407.3 + 25.0;

constexpr double nsig_max = 99.0;   // parameter(nsig_max=99.0d0): REAL(16) literal, real*8 PARAMETER -> 99 exactly

}  // namespace hut
}  // namespace hrs
}  // namespace simc

#endif
