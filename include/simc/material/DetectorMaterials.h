/**
 * @file
 * @ingroup material
 * @brief Radiation lengths (cm) of the spectrometer collimators and detector huts; the collimator alloy (STYLE.R2).
 *
 * One home for every radiation length that the spectrometer kernels use: the hut PARAMETERs of mc_hms_hut.f,
 * shms/hut.inc, mc_sos_hut.f, mc_hrs[lr]_hut.f and the coll_radl of mc_hms_coll.f / mc_shms_coll.f. The hut constants
 * headers (src/spectrometers/<arm>/<Arm>HutConstants.h) and, through them, the MSC.1 layer tables
 * (src/spectrometers/<arm>/<Arm>Layers.cpp) refer to these names; nothing re-types a radiation length.
 *
 * Values are the Fortran literals, unchanged (real*8 under -fdefault-real-8; `30420.` and `30420.0` are the same
 * double). A material whose radiation length is the same number in several Fortran files has one shared entry (with
 * every Fortran file:line that uses it). Where an arm's Fortran uses a different number for a similar material (SHMS
 * aluminium 8.89 vs 8.90, helium-bag Mylar 28.53 vs 28.7, ...) the arm value has its own name in the arm namespace and
 * is kept as is: these are Fortran inputs, not to be harmonised in either mode.
 *
 * These are the numbers the kernels use for X/X0. include/simc/material/Materials.h (MaterialId) is descriptive only
 * (Z, A, density, PDG X0 in g/cm^2); the target-side radiation lengths are the target.inc values in
 * MaterialConstants.h.
 */
#ifndef SIMC_MATERIAL_DETECTORMATERIALS_H
#define SIMC_MATERIAL_DETECTORMATERIALS_H

namespace simc {
namespace material {
/// Radiation lengths X0 [cm] of the collimator and detector-hut materials (Fortran PARAMETERs).
namespace x0 {

/// @addtogroup material
/// @{

// ---- shared: the same Fortran literal in more than one arm ----
/// Air gaps: mc_hms_hut.f:63 (hair_radlen) and :102 (haer_air_radlen = 30420.0), shms/hut.inc:24, mc_sos_hut.f:52,
/// mc_hrsl_hut.f:49, mc_hrsr_hut.f:49.
constexpr double air = 30420.;
/// Mylar foils: mc_hms_hut.f:67, :87 (DC entrance/exit, 1 mil), shms/hut.inc:37, :57 (DC entrance/exit),
/// mc_sos_hut.f:66 (DC cathode foils, 1/2 mil).
constexpr double mylar = 28.7;
/// Aluminium foils: mc_hms_hut.f:58 (exit window), :92, :107 (aerogel foils), :116, :135 (Cherenkov foils),
/// shms/hut.inc:84, :112 (heavy-gas Cherenkov foils), mc_sos_hut.f:75, :89 (Cherenkov foils), mc_hrs[lr]_hut.f:86, :104
/// (Cherenkov foils). SHMS exit window and helium bag use 8.89 (shms::aluminium).
constexpr double aluminium = 8.90;
/// Drift-chamber gas (ethane/argon): mc_hms_hut.f:72, shms/hut.inc:42, mc_sos_hut.f:56, mc_hrs[lr]_hut.f:60.
constexpr double dc_gas = 16700.0;
/// Effective wire plane ("Assuming all Tungsten"): mc_hms_hut.f:77, shms/hut.inc:47, mc_sos_hut.f:61,
/// mc_hrs[lr]_hut.f:67.
constexpr double dc_wire = 0.35;
/// Effective cathode plane, "'Ave' of Be/Cu": mc_hms_hut.f:82, mc_hrs[lr]_hut.f:72.
constexpr double becu_cathode = 7.2;
/// Hodoscope scintillator: mc_hms_hut.f:112, shms/hut.inc:62, mc_sos_hut.f:71, mc_hrs[lr]_hut.f:82.
constexpr double scintillator = 42.4;
/// Cherenkov mirror (75 um glass + 2 cm Rotacell, effective): mc_hms_hut.f:130, shms/hut.inc:106 (`400.`),
/// mc_sos_hut.f:84, mc_hrs[lr]_hut.f:99.
constexpr double cherenkov_mirror = 400.0;
/// Aerogel radiator: mc_hms_hut.f:97 (mc_sos_hut.f:99 has the same value but SOS never uses it).
constexpr double aerogel = 150.0;

// ---- per arm: values used by one arm only, or a different number for a similar material ----
/// HMS-only values.
namespace hms {
/// Cherenkov gas, 0.5 atm Freon: mc_hms_hut.f:124.
constexpr double cherenkov_gas = 9620.0;
/// Collimator coll_radl (HMS-100 tungsten alloy, 6.30 cm): mc_hms_coll.f:40.
constexpr double collimator = 0.41753;
}  // namespace hms

/// SHMS-only values (shms/hut.inc).
namespace shms {
/// Aluminium of the exit window (hut.inc:19) and of the helium bag (hut.inc:32): 8.89, not the 8.90 of the other
/// aluminium foils (x0::aluminium, also used by the SHMS heavy-gas Cherenkov foils, hut.inc:84, :112).
constexpr double aluminium = 8.89;
/// Helium of the helium bag: hut.inc:27.
constexpr double helium = 754560.;
/// Mylar of the helium bag: hut.inc:29 (28.53, not x0::mylar = 28.7 of the DC foils).
constexpr double helbag_mylar = 28.53;
/// Effective cathode plane, "1 mil Kapton with 1200A of copper (ignore copper)": hut.inc:52.
constexpr double kapton_cathode = 28.6;
/// Noble-gas Cherenkov entrance and exit foils (Tedlar): hut.inc:66, :77.
constexpr double tedlar = 19.63;
/// Noble-gas Cherenkov gas ("for now 100% argon"): hut.inc:70.
constexpr double cherenkov_1_gas = 11700.0;
/// Noble-gas Cherenkov mirror (SiO2, no backing): hut.inc:73.
constexpr double cherenkov_1_mirror_glass = 12.29;
/// Heavy-gas Cherenkov gas: hut.inc:99.
constexpr double cherenkov_2_gas = 1202.5;
/// Collimator coll_radl ("HMS radl scaled by 6.35/6.30"): mc_shms_coll.f:41.
constexpr double collimator = 0.42084;
}  // namespace shms

/// SOS-only values (mc_sos_hut.f).
namespace sos {
/// Exit window, "15 mil Kevlar, 5 mil Mylar (use 20 mil, X0=53.3)": mc_sos_hut.f:45.
constexpr double exit_window_kevlar_mylar = 53.3;
/// Cherenkov gas, 1 atm Freon 12: mc_sos_hut.f:80.
constexpr double cherenkov_gas = 4810.0;
}  // namespace sos

/// HRS-only values (mc_hrsl_hut.f = mc_hrsr_hut.f).
namespace hrs {
/// Exit window, 0.1 mm titanium: mc_hrs[lr]_hut.f:44.
constexpr double titanium = 3.56;
/// VDC entrance and exit foils, Kapton: mc_hrs[lr]_hut.f:55, :77.
constexpr double kapton = 34.4;
/// Cherenkov gas, 0.5 atm CO2: mc_hrs[lr]_hut.f:91.
constexpr double cherenkov_gas = 36620.0;
}  // namespace hrs

/// @}

}  // namespace x0

/// The HMS and SHMS collimator alloy (mc_hms_coll.f:37-39, mc_shms_coll.f:38-40: the same three PARAMETERs), used by
/// the energy loss in the collimator stepping. Its radiation length differs per arm: x0::hms::collimator,
/// x0::shms::collimator.
namespace collimator {
constexpr double coll_dens = 17.0;     ///< density [g/cm^3].
constexpr double zcoll = 69.45;        ///< effective Z.
constexpr double acoll = 171.56797;    ///< effective A.
}  // namespace collimator

}  // namespace material
}  // namespace simc

#endif  // SIMC_MATERIAL_DETECTORMATERIALS_H
