/**
 * @file
 * @ingroup material
 * @brief Scattering-layer descriptors (task MSC.1): the material identity of every layer that multiple scattering acts
 *        on, and the per-spectrometer run-time stack that the kernels read their X/X0 from.
 *
 * The Fortran huts pass only `radw = thick/radlen` (or `drift/radlen`) to musc/musc_ext; the material is known only
 * from comments, variable names or the value of the radiation length (project_control/reports/msc/MSC0_catalogue.md
 * §3). Every such layer is described here by a LayerSpec (one row of a per-arm table:
 * include/simc/spectrometers/ARM/kernel/ArmLayers.h (ARM = hms, shms, sos, hrs), the target windows in material/TargetLayers.h) carrying
 *   * the Fortran file:line of the PARAMETERs and of the call,
 *   * the material identity (MaterialId: name, Z, A, density, X0 in g/cm^2) — flagged `inferred` where the Fortran
 *     does not state it,
 *   * the Fortran thickness and radiation length [cm] whose quotient is the compat X/X0 (stored as the Fortran
 *     expressions, e.g. `0.011 * 2.54`, so the quotient is the same double as before),
 *   * the kind (thin musc / thick musc_ext / collimator step / target window), the stage and the calls per event.
 * LayerStack is the run-time copy a kernel owns: the X/X0 of a layer is thickness/radlen, with an optional expert
 * override of the thickness or the radiation length (JSON "detectors", docs/manual/markdown/user/04_inputs.md).
 * Without an override the value is bit-for-bit the Fortran one (MSC.1 compat requirement).
 */
#ifndef SIMC_MATERIAL_LAYER_H
#define SIMC_MATERIAL_LAYER_H

#include <cstddef>
#include <string>
#include <vector>

#include "simc/core/DetectorOptions.h"

namespace simc {
namespace material {

/// @addtogroup material
/// @{

/// Material identity of a layer. Z and A are per-atom means for compounds (the target.inc convention, e.g. Mylar
/// Z = 100/22 = 4.545); 0 = not defined (composite or undefined mixture, see `basis`).
struct MaterialId {
    const char* name;   ///< short material name ("aluminium", "air", "ethane/argon 50/50", ...).
    double Z;           ///< effective atomic number (per-atom mean), 0 if not defined.
    double A;           ///< effective mass number (per-atom mean), 0 if not defined.
    double density;     ///< nominal density [g/cm^3], 0 if not defined.
    double X0_gcm2;     ///< radiation length [g/cm^2] (target.inc or PDG; computed for mixtures), 0 if not defined.
    bool inferred;      ///< true = the Fortran does not state this material; deduced (MSC.0 catalogue).
    const char* basis;  ///< where the identification comes from (comment, value of X0, catalogue inference).
};

/// How the layer is scattered.
enum class LayerKind {
    Thin,            ///< musc (angles only): foils, wire/cathode planes, scintillators, DC gas half-cells
    Thick,           ///< musc_ext (angles + correlated displacement): gas/air drifts, aerogel radiator
    CollimatorStep,  ///< musc per 1/20 step inside the collimator material (pi/mu only)
    TargetWindow     ///< summed into the target teff, scattered once by target_musc (no own call)
};

/// Where the layer sits relative to the tracking (for the per-arm totals of the MSC.0 catalogue).
enum class LayerStage {
    Target,      ///< target-side window (teff), before the spectrometer
    Collimator,  ///< before the magnets
    BeforeDc,    ///< hut, before the first drift-chamber plane
    Dc,          ///< inside a drift-chamber package (up to the last wire plane)
    AfterLastWire,  ///< inside the second chamber package, after its last wire plane (no tracking effect)
    AfterDc,     ///< hut, after the drift chambers (acceptance/trigger only)
    Dead         ///< never executed in SIMC (e.g. SHMS helium-bag branch with the hard-wired cer_flag)
};

/// One scattering layer (one row of a per-arm table).
struct LayerSpec {
    const char* id;          ///< stable key, "ARM.LAYER" (JSON "detectors.layers" overrides).
    const char* name;        ///< description.
    const char* fortran;     ///< Fortran file:line of the PARAMETERs and of the call(s).
    MaterialId material;     ///< the material identity.
    LayerKind kind;          ///< thin / thick / collimator step / target window.
    LayerStage stage;        ///< position relative to the tracking.
    double thickness_cm;     ///< Fortran thickness [cm]; for a drift: its nominal (geometry) length.
    double radlen_cm;        ///< the Fortran radiation length [cm] used in radw (the compat value).
    bool length_from_geometry;  ///< thick drift: the kernel passes the run-time drift (x_len) and radw = drift/radlen.
    int calls;               ///< executions per event for a particle crossing the whole hut (catalogue "n/ev").
    int calls_tracking;      ///< of these, the executions before the last drift-chamber wire hit (they change the
                             ///< fitted focal-plane track); target windows count fully, the collimator 0 (pi/mu only).
    /// @return the compat X/X0 of one call, thickness/radlen (the Fortran radw for the nominal length).
    double compatRadw() const { return thickness_cm / radlen_cm; }
};

/// A view of a per-arm table.
struct LayerTable {
    const char* arm;           ///< "hms", "shms", "sos", "hrs" (HRS-L = HRS-R), "target_ARM".
    const LayerSpec* layers;   ///< the rows.
    std::size_t size;          ///< number of rows.
    /// @param i row index.
    /// @return row i.
    const LayerSpec& operator[](std::size_t i) const { return layers[i]; }
    /// @param id layer key.
    /// @return the row index, or -1 if absent.
    int find(const std::string& id) const;
};

/// Run-time state of one layer: its spec plus the (possibly overridden) thickness and radiation length.
struct LayerState {
    const LayerSpec* spec{nullptr};  ///< the table row (identity, Fortran origin).
    double thickness_cm{0};          ///< thickness used for X/X0 [cm].
    double radlen_cm{0};             ///< radiation length used for X/X0 [cm].
    bool thickness_overridden{false};  ///< expert override of the thickness (drift layers: replaces the drift in radw).
    bool radlen_overridden{false};     ///< gas/pressure choice or expert override of X0.
};

/// The per-kernel run-time copy of a layer table. Without overrides every radw() is the Fortran double.
class LayerStack {
public:
    /// An empty stack (no table).
    LayerStack() = default;
    /// @param t the table (rows copied by reference; the table must outlive the stack).
    explicit LayerStack(const LayerTable& t);
    /// Fortran thin layer: radw = thick/radlen.
    /// @param i layer index (the arm's enum).
    /// @return X/X0.
    double radw(int i) const { return s_[static_cast<std::size_t>(i)].thickness_cm / s_[static_cast<std::size_t>(i)].radlen_cm; }
    /// Fortran drift layer: radw = drift/radlen, or thickness/radlen when the thickness is overridden (the projection
    /// length x_len stays the geometric drift).
    /// @param i layer index.
    /// @param drift the run-time drift length [cm].
    /// @return X/X0.
    double radw(int i, double drift) const {
        const LayerState& L = s_[static_cast<std::size_t>(i)];
        return (L.thickness_overridden ? L.thickness_cm : drift) / L.radlen_cm;
    }
    /// @param i layer index.
    /// @return the layer state.
    const LayerState& operator[](int i) const { return s_[static_cast<std::size_t>(i)]; }
    /// @param i layer index.
    /// @return the layer spec.
    const LayerSpec& spec(int i) const { return *s_[static_cast<std::size_t>(i)].spec; }
    /// Override the thickness [cm] of layer i (expert key).
    /// @param i layer index. @param t thickness [cm] (>= 0).
    void setThickness(int i, double t);
    /// Override the radiation length [cm] of layer i (gas/pressure choice, expert key).
    /// @param i layer index. @param x0 radiation length [cm] (> 0).
    void setRadlen(int i, double x0);
    /// @return true if any layer is overridden.
    bool anyOverride() const;
    /// @return the number of layers.
    std::size_t size() const { return s_.size(); }
    /// @return the table the stack was built from.
    const LayerTable& table() const { return t_; }

private:
    LayerTable t_{"", nullptr, 0};
    std::vector<LayerState> s_;
};

/// Apply the overrides of `v` whose id belongs to the stack's table (other ids are ignored: they belong to another
/// arm). Task MSC.1c: "detectors" keys (gas choices, expert per-layer thickness/X0).
/// @param s the stack. @param v the resolved overrides (RunSetup::detectors.layers).
/// @return the number of overrides applied.
int ApplyOverrides(LayerStack& s, const std::vector<LayerOverride>& v);

/// @return a printable name of a kind ("thin", "thick", "collimator_step", "target_window").
/// @param k the kind.
const char* LayerKindName(LayerKind k);
/// @return a printable name of a stage.
/// @param s the stage.
const char* LayerStageName(LayerStage s);

/// @}

}  // namespace material
}  // namespace simc

#endif  // SIMC_MATERIAL_LAYER_H
