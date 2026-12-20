// src/spectrometers/sos/SosHutConstants.h (private)
// Fortran: sos/mc_sos_hut.f (l.26-200) — PARAMETERs of the SOS detector hut, copied verbatim (moved out of McSosHut.cpp in
// task MSC.1 so that the layer table SosLayers.cpp uses the same expressions). real*8 under -fdefault-real-8; the
// parameter-only expressions are folded in double, like the constexpr ones here.
// Radiation lengths: the material::x0 entries of include/simc/material/DetectorMaterials.h (task STYLE.R2), one
// source for every arm; the Fortran value and file:line are given there.
#ifndef SIMC_SRC_SPECTROMETERS_SOS_HUTCONSTANTS_H
#define SIMC_SRC_SPECTROMETERS_SOS_HUTCONSTANTS_H

#include "simc/core/FortranLiterals.h"
#include "simc/material/DetectorMaterials.h"

namespace simc {
namespace sos {
namespace hut {

// Math constants (mc_sos_hut.f:26-30; this routine has its own, shorter pi)
constexpr double pi = fortran_literals::pi_mc_sos_hut;   // 3.141592654
constexpr double d_r = pi / 180.;

// spectrometer exit window, 15 mil Kevlar, 5 mil Mylar (use 20 mil,X0=53.3) (l.43-48)
constexpr double sfoil_exit_radlen = material::x0::sos::exit_window_kevlar_mylar;
constexpr double sfoil_exit_thick = 0.020 * 2.54;
constexpr double sfoil_exit_zpos = -3.22;
constexpr double sfoil_exit_ang = 0. * d_r;   // 0 deg. AFTER installation
// spectrometer air gaps
constexpr double sair_radlen = material::x0::air;
// chamber gas
constexpr double sdc_radlen = material::x0::dc_gas;
constexpr double sdc_thick = 0.61775;
// effective wire plane: 60 micron field wires + 30 micron sense wires, Tungsten
constexpr double sdc_wire_radlen = material::x0::dc_wire;
constexpr double sdc_wire_thick = 0.0000354;
// chamber cathode foils, 1/2 mil of Mylar
constexpr double sdc_cath_radlen = material::x0::mylar;
constexpr double sdc_cath_thick = 0.0005 * 2.54;
// hodoscopes
constexpr double sscin_radlen = material::x0::scintillator;
// Cherenkov entrance foil, 0.5 mm Al
constexpr double scer_entr_radlen = material::x0::aluminium;
constexpr double scer_entr_thick = 0.050;
// Cherenkov, 1 atm Freon 12
constexpr double scer_radlen = material::x0::sos::cherenkov_gas;
// Cherenkov mirror, 75 mu plus 2 cm Rotacell
constexpr double scer_mir_radlen = material::x0::cherenkov_mirror;
constexpr double scer_mir_thick = 2.0;
// Cherenkov exit foil, 0.5 mm Al
constexpr double scer_exit_radlen = material::x0::aluminium;
constexpr double scer_exit_thick = 0.050;
// (aerogel and shower-counter radiation lengths, l.92-109, are declared but not used)

// Wire chamber resolutions (sigma): real*8 sdc_sigma(1:12) / 12*0.030 /
constexpr double sdc_sigma[12] = {0.030, 0.030, 0.030, 0.030, 0.030, 0.030,
                                  0.030, 0.030, 0.030, 0.030, 0.030, 0.030};

// Wire plane positions (l.116-143)
constexpr int sdc_nr_cham = 2;
constexpr int sdc_nr_plan = 6;
constexpr double sdc_1_zpos = 6.25;
constexpr double sdc_2_zpos = 55.77;
constexpr double sdc_del_plane = sdc_thick + sdc_wire_thick + sdc_cath_thick;
constexpr double sdc_1_left = 24.0;
constexpr double sdc_1_right = -24.0;
constexpr double sdc_1y_offset = -1.822;
constexpr double sdc_1_top = -32.0;
constexpr double sdc_1_bot = 32.0;
constexpr double sdc_1x_offset = 8.649;
constexpr double sdc_2_left = 24.0;
constexpr double sdc_2_right = -24.0;
constexpr double sdc_2y_offset = -1.976;
constexpr double sdc_2_top = -32.0;
constexpr double sdc_2_bot = 32.0;
constexpr double sdc_2x_offset = -1.532;

// Scintillator positions and thicknesses (l.146-173)
constexpr double sscin_1y_zpos = 73.61;
constexpr double sscin_1x_zpos = 97.11;
constexpr double sscin_2y_zpos = 249.51;
constexpr double sscin_2x_zpos = 290.81;
constexpr double sscin_1x_thick = 1.040;   // 1.040 for overlap
constexpr double sscin_1y_thick = 1.098;
constexpr double sscin_2x_thick = 1.040;
constexpr double sscin_2y_thick = 1.098;
constexpr double sscin_1_left = 18.25;
constexpr double sscin_1_right = -18.25;
constexpr double sscin_1x_offset = 2.8;
constexpr double sscin_1_top = -31.75;
constexpr double sscin_1_bot = 31.75;
constexpr double sscin_1y_offset = 2.25;
constexpr double sscin_2_left = 18.25;
constexpr double sscin_2_right = -18.25;
constexpr double sscin_2x_offset = 4.9;
constexpr double sscin_2_top = -56.25;
constexpr double sscin_2_bot = 56.25;
constexpr double sscin_2y_offset = 2.9;

// Cherenkov position
constexpr double scer_zentrance = 130.000;
constexpr double scer_zmirror = 155.000;
constexpr double scer_zexit = 160.000;

// Calorimeter position (only the back plane is used: the drift to the back of the calorimeter; the aperture
// limits scal_left/right/top/bottom, l.188-191, belong to the commented-out cuts)
constexpr double scal_4ta_zpos = 346.01;

constexpr int scintrig = 3;           // set trigger to 3/4
constexpr double nsig_max = 99.0e0;   // max #/sigma for gaussian ran #s

}  // namespace hut
}  // namespace sos
}  // namespace simc

#endif
