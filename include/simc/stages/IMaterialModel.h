/**
 * @file
 * @ingroup stages
 * @brief simc::IMaterialModel: energy loss and multiple scattering in a slab of material.
 * @note Origin: Fortran SIMC enerloss_new.f, shared/musc.f, shared/musc_ext.f.
 */
#ifndef SIMC_STAGES_IMATERIALMODEL_H
#define SIMC_STAGES_IMATERIALMODEL_H

#include <iosfwd>

#include "simc/stages/IStage.h"

namespace simc {

namespace material {
struct LayerSpec;
}

/** @addtogroup stages
 *  @{ */

/// @brief The two transverse angles of a track crossing a thin slab (Fortran musc arguments dth, dph). The spectrometer
///        huts pass dth = dy/dz and dph = dx/dz of COMMON /track/.
struct MuscAngles {
    double dth{0};   ///< first transverse angle (slope) [rad]
    double dph{0};   ///< second transverse angle (slope) [rad]
};

/// @brief A ray crossing a thick slab (Fortran musc_ext arguments dph, dth, y, x, in that order). The spectrometer huts
///        pass dph = dy/dz, dth = dx/dz, y = y, x = x of COMMON /track/.
struct MuscExtRay {
    double dph{0};   ///< slope paired with y [rad]
    double dth{0};   ///< slope paired with x [rad]
    double y{0};     ///< position [cm]
    double x{0};     ///< position [cm]
};

/**
 * @brief Ionisation energy loss (most probable loss with Landau straggling) and multiple scattering (Gaussian,
 *        Highland formula) of a particle crossing a slab of material.
 *
 * Implementation: simc::material::SimcMaterial ("simc_material"), the formulas of the original program. An implementation may keep
 * state between calls (the original keeps the Landau variable of the previous call); not
 * thread-safe.
 *
 * Task MSC.1: ALL multiple scattering of SIMC++ goes through this interface — the spectrometer huts and collimators
 * (McHms/McShms/McSos/McHrs own an injected model, chosen by JSON "materials": {"model": ...}) and the target
 * (HallCCryoTarget::multipleScattering -> targetMusc). The spectrometer calls use muscLayer()/muscExtLayer(), which
 * also pass the material identity of the layer (material::LayerSpec, material/Layer.h); the SIMC model ignores it.
 * fortran_compat requires the SIMC model ("simc_material"): same formulas, same random-number calls in the same order.
 */
class IMaterialModel : public IStage {
public:
    /**
     * @brief Energy lost by a particle crossing a slab.
     * @param len_cm Path length in the material [cm].
     * @param density Density of the material [g/cm^3].
     * @param zeff Effective atomic number.
     * @param aeff Effective mass number.
     * @param epart Total energy of the particle [MeV].
     * @param mpart Mass of the particle [MeV].
     * @param typeflag 1: sampled (one Gaussian draw as the Landau variable), 2: minimum, 3: maximum, 4: most probable
     *        energy loss. Any other value reuses the Landau variable of the previous call (FORTRAN-QUIRK D-012 F3).
     * @param rng Random source (used only for typeflag 1).
     * @return The energy loss [MeV] (>= 0).
     * @note Origin: Fortran SIMC enerloss_new(len, dens, zeff, aeff, epart, mpart, typeflag, Eloss).
     */
    virtual double energyLoss(double len_cm, double density, double zeff, double aeff, double epart,
                              double mpart, int typeflag, IRandom& rng) = 0;
    /**
     * @brief Multiple scattering in a thin slab: adds random scattering angles to the track direction.
     * @param m2 Mass squared of the particle [MeV^2].
     * @param p Momentum of the particle [MeV/c].
     * @param rad_len Thickness of the slab [radiation lengths].
     * @param s The two transverse angles before the slab [rad].
     * @param rng Random source (two Gaussian draws; none if @p rad_len is 0).
     * @return The angles after the slab (each with a Gaussian scattering angle added; @p s unchanged if @p rad_len is
     * 0).
     * @note Origin: Fortran SIMC shared/musc.f:musc(m2, p, rad_len, dth, dph) (dth, dph in/out).
     */
    virtual MuscAngles musc(double m2, double p, double rad_len, MuscAngles s, IRandom& rng) = 0;
    /**
     * @brief Multiple scattering in a thick slab: adds the angles and the correlated transverse displacements.
     * @param m2 Mass squared of the particle [MeV^2].
     * @param p Momentum of the particle [MeV/c].
     * @param rad_len Thickness of the slab [radiation lengths].
     * @param x_len Length of the slab [cm].
     * @param s The ray before the slab: slopes dph, dth [rad] and positions y, x [cm].
     * @param rng Random source (four Gaussian draws; none if @p rad_len is 0).
     * @return The ray after the slab.
     * @note Origin: Fortran SIMC shared/musc_ext.f:musc_ext(m2, p, rad_len, x_len, dph, dth, y, x) (the last four
     *       in/out).
     */
    virtual MuscExtRay muscExt(double m2, double p, double rad_len, double x_len, MuscExtRay s, IRandom& rng) = 0;
    /**
     * @brief musc() for an identified layer (task MSC.1). The default forwards to musc(); a material-dependent model
     *        may use the layer's material identity.
     * @param layer the layer descriptor (material, Fortran origin).
     * @param m2 Mass squared [MeV^2]. @param p Momentum [MeV/c]. @param rad_len Thickness [X0] (the layer's current
     *        thickness/radlen). @param s The angles before the slab. @param rng Random source.
     * @return The angles after the slab.
     */
    virtual MuscAngles muscLayer(const material::LayerSpec& layer, double m2, double p, double rad_len, MuscAngles s,
                                 IRandom& rng) {
        (void)layer;
        return musc(m2, p, rad_len, s, rng);
    }
    /**
     * @brief muscExt() for an identified layer (task MSC.1). The default forwards to muscExt().
     * @param layer the layer descriptor. Other parameters as muscExt().
     * @param m2 Mass squared [MeV^2]. @param p Momentum [MeV/c]. @param rad_len Thickness [X0]. @param x_len Length
     *        [cm]. @param s The ray before the slab. @param rng Random source.
     * @return The ray after the slab.
     */
    virtual MuscExtRay muscExtLayer(const material::LayerSpec& layer, double m2, double p, double rad_len,
                                    double x_len, MuscExtRay s, IRandom& rng) {
        (void)layer;
        return muscExt(m2, p, rad_len, x_len, s, rng);
    }
    /**
     * @brief Multiple scattering of a particle leaving the target: the two projected angles for the summed target
     *        thickness (target material, cell wall, windows) in radiation lengths.
     * @param p Momentum [MeV/c].
     * @param beta Velocity (the caller's convention: 1 for electrons, p/E for the hadron).
     * @param teff Summed thickness [radiation lengths].
     * @param[out] dangles The two angles [rad] (added by the caller to yptar and xptar).
     * @param rng Random source.
     * @note Origin: Fortran SIMC target.f:target_musc(p, beta, teff, dangles) (3.5-sigma truncation).
     */
    virtual void targetMusc(double p, double beta, double teff, double dangles[2], IRandom& rng) = 0;
    /**
     * @brief Largest target scattering angle (generation limits).
     * @param p Momentum [MeV/c]. @param beta Velocity. @param teff Thickness [radiation lengths].
     * @param[out] dangle The largest angle [rad]. @param[out] nsig The truncation in sigma.
     * @note Origin: Fortran SIMC target.f:extreme_target_musc (entry).
     */
    virtual void extremeTargetMusc(double p, double beta, double teff, double& dangle, double& nsig) const = 0;
    /// @return true if the last energyLoss() call clamped the loss to the kinetic energy (the particle ranged out);
    ///         default false. Used by the corrected collimator stepping (D-037 F4).
    virtual bool lastEnergyLossClamped() const { return false; }
    /// Where the model writes its warnings (nullptr = silent). Default: ignored.
    /// @param os the stream (not owned), or nullptr.
    virtual void setLog(std::ostream* os) { (void)os; }
};

/** @} */

}  // namespace simc

#endif  // SIMC_STAGES_IMATERIALMODEL_H
