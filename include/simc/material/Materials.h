/**
 * @file
 * @ingroup material
 * @brief Material identities of the SIMC scattering layers (task MSC.1; MSC.0 catalogue §3).
 *
 * Z, A: per-atom means for compounds (the target.inc convention). density, X0 [g/cm^2]: target.inc where it defines
 * the material, otherwise PDG (Atomic and Nuclear Properties) for standard materials, otherwise computed from the
 * elemental X0 by mass fraction (marked "computed"). 0 = not defined. These numbers are DESCRIPTIVE: the X/X0 that
 * the kernels use comes from the Fortran radiation lengths in the layer tables (LayerSpec::radlen_cm), never from
 * here, so the identities do not change any compat number. `inferred` = the Fortran does not state the material.
 */
#ifndef SIMC_MATERIAL_MATERIALS_H
#define SIMC_MATERIAL_MATERIALS_H

#include "simc/material/DetectorMaterials.h"
#include "simc/material/Layer.h"
#include "simc/material/MaterialConstants.h"

namespace simc {
namespace material {
namespace mat {

/// @addtogroup material
/// @{

// --- stated in the Fortran (comment, variable name or target.inc)
/// Material identity "Aluminium" (see the basis string).
inline constexpr MaterialId Aluminium{"aluminium", Z_Al, A_Al, rho_Al, X0_Al, false, "target.inc:5-10 / hut comment"};
/// Material identity "Titanium" (see the basis string).
inline constexpr MaterialId Titanium{"titanium", 22., 47.867, 4.54, 16.16, false, "hut comment (Ti, X0=3.56 cm); PDG"};
/// Material identity "Mylar" (see the basis string).
inline constexpr MaterialId Mylar{"mylar", Z_mylar, A_mylar, rho_mylar, X0_mylar, false, "target.inc:11-16 / hut comment"};
/// Material identity "Kevlar" (see the basis string).
inline constexpr MaterialId Kevlar{"kevlar", Z_kevlar, A_kevlar, rho_kevlar, X0_kevlar, false, "target.inc:17-22"};
/// Material identity "AirTarget" (see the basis string).
inline constexpr MaterialId AirTarget{"air", Z_air, A_air, rho_air, X0_air, false, "target.inc:23-28 (80% N2, 20% O2)"};
/// Material identity "Air" (see the basis string).
inline constexpr MaterialId Air{"air", Z_air, A_air, 0.001205, 36.62, false, "hut comment 'air gaps' (X0 30420 cm); PDG dry air"};
/// Material identity "Kapton" (see the basis string).
inline constexpr MaterialId Kapton{"kapton", 196. / 39., 382.33 / 39., 1.42, 40.58, false,
                                   "hut comment (Kapton/polyimide C22H10N2O5); PDG"};
/// Material identity "Tedlar" (see the basis string).
inline constexpr MaterialId Tedlar{"tedlar", 24. / 6., 46.04 / 6., 0., 0., false,
                                   "hut.inc:62-75 comment (Tedlar, D. Day spreadsheet); only X0 = 19.63 cm given"};
/// Material identity "Tungsten" (see the basis string).
inline constexpr MaterialId Tungsten{"tungsten", 74., 183.84, 19.3, 6.76, false,
                                     "comment 'Assuming all Tungsten' (mean thickness pi r^2/pitch); PDG"};
/// Material identity "EthaneArgon50" (see the basis string).
inline constexpr MaterialId EthaneArgon50{"ethane/argon 50/50", 36. / 9., 70.02 / 9., 1.456e-3, 25.9, false,
                                          "comment '50/50 ethane/argon'; density at 20 C, X0 computed"};
/// Material identity "EthaneArgon35" (see the basis string).
inline constexpr MaterialId EthaneArgon35{"ethane/argon 35/65", 0., 0., 0., 0., false,
                                          "comment '35/65 ethane/argon' (X0 16700 cm as the 50/50 mixture)"};
/// Material identity "Argon" (see the basis string).
inline constexpr MaterialId Argon{"argon", 18., 39.948, 1.662e-3, 19.55, false, "hut.inc:68-70 '100% argon'; PDG (20 C)"};
/// Material identity "Helium" (see the basis string).
inline constexpr MaterialId Helium{"helium", 2., 4.0026, 1.25e-4, 94.32, false,
                                   "hut.inc:25-27 (helium bag; X0 754560 cm = 94.32/1.25e-4); PDG"};
/// Material identity "CO2" (see the basis string).
inline constexpr MaterialId CO2{"CO2", 22. / 3., 44.01 / 3., 1.977e-3, 36.2, false,
                                "comment (0.5 atm CO2, X0 36620 cm = 2 x 18310); PDG (0 C)"};
/// Material identity "Freon12" (see the basis string).
inline constexpr MaterialId Freon12{"freon-12 (CCl2F2)", 58. / 5., 120.91 / 5., 4.92e-3, 23.65, false,
                                    "comment (Freon; SOS 'Freon 12, 1 atm' X0 4810 cm); X0 computed, density = X0/4810"};
/// Material identity "SiO2Glass" (see the basis string).
inline constexpr MaterialId SiO2Glass{"SiO2 glass", 10., 60.08 / 3., 2.20, 27.05, false, "hut.inc:71 (SiO2, no backing); PDG"};
/// Material identity "MirrorComposite" (see the basis string).
inline constexpr MaterialId MirrorComposite{"glass + Rotacell (composite)", 0., 0., 0., 0., false,
                                            "comment '75 mu plus 2 cm of Rotacell +' (effective X0 400 cm only)"};
/// Material identity "KevlarMylarComposite" (see the basis string).
inline constexpr MaterialId KevlarMylarComposite{"kevlar + mylar (composite)", 0., 0., 0., 0., false,
                                                 "comment '15 mil Kevlar, 5 mil Mylar (use 20 mil, X0=53.3)'"};

// --- not stated: inferred (MSC.0 catalogue §3)
/// Material identity "AluminiumInferred" (see the basis string).
inline constexpr MaterialId AluminiumInferred{"aluminium", Z_Al, A_Al, rho_Al, X0_Al, true,
                                              "not stated; X0 = 8.90 cm is aluminium (inferred)"};
/// Material identity "BeCu" (see the basis string).
inline constexpr MaterialId BeCu{"Be/Cu 'average'", 0., 0., 0., 0., true,
                                 "comment ''Ave' of Be/Cu' (undefined mixture; only X0 = 7.2 cm given)"};
/// Material identity "Aerogel" (see the basis string).
inline constexpr MaterialId Aerogel{"SiO2 aerogel", 10., 60.08 / 3., 0.18, 27.05, true,
                                    "comment 'Aerogel'; density inferred from X0 150 cm (27.05/150)"};
/// Material identity "Scintillator" (see the basis string).
inline constexpr MaterialId Scintillator{"plastic scintillator (PVT)", 64. / 19., 118.18 / 19., 1.032, 43.90, true,
                                         "comment 'hodoscopes'; X0 42.4 cm is polyvinyltoluene (inferred); PDG"};
/// Material identity "EthaneArgonInferred" (see the basis string).
inline constexpr MaterialId EthaneArgonInferred{"ethane/argon (chamber gas)", 36. / 9., 70.02 / 9., 1.456e-3, 25.9, true,
                                                "not stated ('chamber gas'); X0 16700 cm as the HMS 50/50 ethane/argon"};
/// Material identity "TedlarAsAluminium" (see the basis string).
inline constexpr MaterialId TedlarAsAluminium{"tedlar (comment) / aluminium (X0)", Z_Al, A_Al, rho_Al, X0_Al, true,
                                              "comment '40 mil of Tedlar' but X0 = 8.90 cm is aluminium (inconsistent)"};
/// Material identity "FreonHgc" (see the basis string).
inline constexpr MaterialId FreonHgc{"freon (HGC gas)", 58. / 5., 120.91 / 5., 0., 23.65, true,
                                     "comment '2 atm of Freon' but X0 1202.5 cm = 4810/4 (4 atm by the HMS convention)"};
/// Material identity "TungstenAlloy" (see the basis string).
inline constexpr MaterialId TungstenAlloy{"tungsten heavy alloy", collimator::zcoll, 171.568, collimator::coll_dens,
                                          collimator::coll_dens * x0::hms::collimator, true,
                                          "collimator coll_dens/zcoll/acoll (mc_hms_coll.f:37-40); ~90W/6Ni/4Cu (inferred)"};

/// @}

}  // namespace mat
}  // namespace material
}  // namespace simc

#endif  // SIMC_MATERIAL_MATERIALS_H
