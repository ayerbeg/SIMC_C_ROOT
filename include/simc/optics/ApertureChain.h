/**
 * @file
 * @ingroup optics
 * @brief The aperture-chain stepper (task STYLE.R6): a spectrometer is a table of steps "move the track, look at it in
 *        an aperture plane, test one aperture, stop with a code".
 *
 * Every mc_\<arm\>.f routine (hms/mc_hms.f, shms/mc_shms.f, sos/mc_sos.f, hrsr/mc_hrsr.f, hrsl/mc_hrsl.f) between the
 * target and the detector hut repeats the same block about twenty times:
 *
 *     zdrift = ...                          ! or: call transp(spectr, class, ..., zd, pathlen)
 *     call project(xs,ys,zdrift,...)
 *     xt = xs; yt = ys                      ! optional: call rotate_haxis/rotate_vaxis(angle,xt,yt), xt or yt offset
 *     if (<xt,yt outside the aperture>) then
 *        xSTOP_<aperture> = xSTOP_<aperture> + 1
 *        goto 500
 *     endif
 *
 * Here that block is one row of a table (Step) and one loop (run()). A row holds
 *   * the move (Transport): none (another test in the same plane), a drift (project), a drift to the end of a COSY
 *     drift class (project(driftdist(class) - z)), a COSY map (transp(class, zd)) or a straight line without project
 *     (the SOS window);
 *   * the plane in which the aperture is tested (PlaneFrame): the track coordinates, a rotate_haxis / rotate_vaxis
 *     plane with an optional offset, or the coordinates of the previous row;
 *   * the aperture test (Aperture): a named predicate with the exact Fortran expression and its numbers;
 *   * the stop code (the arm's StopCode slot), an arm-specific tag (SHMS stop_id, HRS stop_where) and a trace slot.
 * The per-arm tables are in include/simc/spectrometers/\<arm\>/kernel/\<Arm\>ApertureSteps.h; the geometry numbers they use
 * come from the \<Arm\>Geometry.h headers. The aperture-free forward chains (ForwardChains.h) run the HMS and SHMS tables
 * with the tests switched off.
 *
 * Numerics: the stepper calls the same project / transp / rotate_haxis / rotate_vaxis in the same order as the code it
 * replaces, so the random draws of the decay (inside project/transp) are unchanged, and every predicate evaluates the
 * expression of the Fortran test (same comparison operators, same order of the x/y tests, same parenthesisation).
 * Distances that the Fortran forms from several PARAMETERs (z_exit - z_entr, sums of drift pieces) are formed by the
 * same expression in the table, i.e. the same double. The build uses -ffp-contract=off, so moving a literal from the
 * test into the table does not change the rounding.
 *
 * Installed with the optics headers (it needs only CosyEngine.h); the per-arm tables are kernel headers.
 */
#ifndef SIMC_OPTICS_APERTURECHAIN_H
#define SIMC_OPTICS_APERTURECHAIN_H

#include <cmath>
#include <cstddef>
#include <iterator>
#include <ostream>

#include "simc/optics/CosyEngine.h"

namespace simc {
namespace optics {
/// The aperture-chain stepper and its building blocks (task STYLE.R6).
namespace aperture {

/// @addtogroup optics
/// @{

/// How a step moves the track before its test.
enum class Move : unsigned char {
    None,           ///< no move: another test in the plane of the previous row
    Drift,          ///< project(z) (shared/project.f; decay checked, path length added)
    DriftToClass,   ///< project(driftdist(cls) - z): to the end of COSY drift class cls (warns if cls is not a drift)
    Transp,         ///< transp(spectr, cls, zd = z) (shared/transp.f)
    Straight,       ///< xs += z*dxdzs, ys += z*dydzs without project: no path length, no decay (mc_sos.f:339-340)
};

/// The coordinates (xt, yt) a step tests.
enum class Frame : unsigned char {
    Track,     ///< xt = xs, yt = ys
    RotH,      ///< xt, yt = rotate_haxis(ang) of (xs, ys)
    RotHOff,   ///< rotate_haxis(ang), then xt = xt + off
    RotVOff,   ///< rotate_vaxis(ang), then yt = yt + off
    Keep,      ///< the (xt, yt) of the previous row (a second test in a rotated plane)
};

/// The move of one step.
struct Transport {
    Move move{Move::None};   ///< the kind of move
    int cls{0};              ///< COSY class (DriftToClass, Transp)
    double z{0};             ///< drift length (Drift, Straight), subtracted length (DriftToClass) or zd (Transp) [cm]
};
/// @return no move (another test in the same plane).
constexpr Transport samePlane() { return {Move::None, 0, 0.}; }
/// @param z drift length [cm].
/// @return project(z).
constexpr Transport drift(double z) { return {Move::Drift, 0, z}; }
/// @param cls COSY drift class.
/// @param zsub length already drifted inside the class [cm] (0 for none).
/// @return project(driftdist(cls) - zsub).
constexpr Transport driftToClass(int cls, double zsub) { return {Move::DriftToClass, cls, zsub}; }
/// @param cls COSY class.
/// @param zd the zd argument of transp [cm].
/// @return transp(spectr, cls, zd).
constexpr Transport transp(int cls, double zd) { return {Move::Transp, cls, zd}; }
/// @param z length [cm].
/// @return a straight line of length z without project.
constexpr Transport straight(double z) { return {Move::Straight, 0, z}; }

/// The aperture plane of one step.
struct PlaneFrame {
    Frame frame{Frame::Track};   ///< how (xt, yt) is formed
    double ang{0};               ///< rotation angle [deg] (RotH, RotHOff, RotVOff)
    double off{0};               ///< offset added after the rotation [cm] (RotHOff: to xt, RotVOff: to yt)
};
/// @return xt, yt = xs, ys.
constexpr PlaneFrame onTrack() { return {Frame::Track, 0., 0.}; }
/// @return the (xt, yt) of the previous row.
constexpr PlaneFrame keepPlane() { return {Frame::Keep, 0., 0.}; }
/// @param ang angle [deg].
/// @return rotate_haxis(ang).
constexpr PlaneFrame rotH(double ang) { return {Frame::RotH, ang, 0.}; }
/// @param ang angle [deg].
/// @param off x offset [cm].
/// @return rotate_haxis(ang), xt = xt + off.
constexpr PlaneFrame rotH(double ang, double off) { return {Frame::RotHOff, ang, off}; }
/// @param ang angle [deg].
/// @param off y offset [cm].
/// @return rotate_vaxis(ang), yt = yt + off.
constexpr PlaneFrame rotV(double ang, double off) { return {Frame::RotVOff, ang, off}; }

/// An aperture: a named predicate ("is (x, y) outside?") and up to four numbers it reads.
struct Aperture {
    /// The predicate: true if the point (x, y) is outside the aperture (the ray stops).
    using Outside = bool (*)(const Aperture& ap, double x, double y);
    Outside outside{nullptr};   ///< nullptr: no test (a pure move)
    double a{0} /**< @copydoc d */, b{0} /**< @copydoc d */, c{0} /**< @copydoc d */, d{0};   ///< the numbers of the predicate
};

// ---- generic aperture shapes (the arm-specific ones are next to the arm's table) ----

/// Horizontal half gap: |y - b| > a (slit/collimator "hor" tests, e.g. mc_hms.f:225).
/// @param ap a = half gap, b = y offset.
/// @param x tested x [cm] (unused).
/// @param y tested y [cm].
/// @return true if outside.
inline bool outsideHalfGapY(const Aperture& ap, double x, double y) {
    (void)x;
    return std::fabs(y - ap.b) > ap.a;
}
/// Vertical half gap: |x - b| > a (slit/collimator "vert" tests, e.g. mc_hms.f:229).
/// @param ap a = half gap, b = x offset.
/// @param x tested x [cm].
/// @param y tested y [cm] (unused).
/// @return true if outside.
inline bool outsideHalfGapX(const Aperture& ap, double x, double y) {
    (void)y;
    return std::fabs(x - ap.b) > ap.a;
}
/// Octagon corners: |x - c| > (-a / b * |y - d| + 3 * a / 2) (collimator "oct" tests, e.g. mc_hms.f:233).
/// @param ap a = vertical half gap v, b = horizontal half gap h, c = x offset, d = y offset.
/// @param x tested x [cm].
/// @param y tested y [cm].
/// @return true if outside.
inline bool outsideOctagon(const Aperture& ap, double x, double y) {
    return std::fabs(x - ap.c) > (-ap.a / ap.b * std::fabs(y - ap.d) + 3 * ap.a / 2);
}
/// Circle of radius r: (x*x + y*y) > r*r (quadrupole and D1 bores, e.g. mc_hms.f:261).
/// @param ap a = r.
/// @param x tested x [cm].
/// @param y tested y [cm].
/// @return true if outside.
inline bool outsideCircle(const Aperture& ap, double x, double y) { return (x * x + y * y) > ap.a * ap.a; }
/// Circle given by its squared radius: (x*x + y*y) > r2 (mc_sos.f:206, r2_quad).
/// @param ap a = r2.
/// @param x tested x [cm].
/// @param y tested y [cm].
/// @return true if outside.
inline bool outsideCircleR2(const Aperture& ap, double x, double y) { return (x * x + y * y) > ap.a; }
/// Circle tested on the radius: sqrt(x*x + y*y) > r (HRS beam pipes, mc_hrsr.f:165).
/// @param ap a = r.
/// @param x tested x [cm].
/// @param y tested y [cm].
/// @return true if outside.
inline bool outsideRadius(const Aperture& ap, double x, double y) { return std::sqrt(x * x + y * y) > ap.a; }
/// Off-centre circle given by its squared radius: dx = x - b, dy = y - c, (dx*dx + dy*dy) > a (HMS pipes, mc_hms.f:373).
/// @param ap a = r2, b = x centre, c = y centre.
/// @param x tested x [cm].
/// @param y tested y [cm].
/// @return true if outside.
inline bool outsideOffsetCircleR2(const Aperture& ap, double x, double y) {
    const double dx = x - ap.b, dy = y - ap.c;
    return (dx * dx + dy * dy) > ap.a;
}
/// Rectangle: |x| > a || |y| > b (e.g. mc_hrsr.f:357, mc_sos.f:344).
/// @param ap a = x half size, b = y half size.
/// @param x tested x [cm].
/// @param y tested y [cm].
/// @return true if outside.
inline bool outsideRectangle(const Aperture& ap, double x, double y) {
    return std::fabs(x) > ap.a || std::fabs(y) > ap.b;
}

/// @return no aperture test (a pure move).
constexpr Aperture noTest() { return {nullptr, 0., 0., 0., 0.}; }
/// @param h half gap [cm].
/// @param yoff y offset [cm].
/// @return outsideHalfGapY.
constexpr Aperture halfGapY(double h, double yoff) { return {&outsideHalfGapY, h, yoff, 0., 0.}; }
/// @param v half gap [cm].
/// @param xoff x offset [cm].
/// @return outsideHalfGapX.
constexpr Aperture halfGapX(double v, double xoff) { return {&outsideHalfGapX, v, xoff, 0., 0.}; }
/// @param v vertical half gap [cm].
/// @param h horizontal half gap [cm].
/// @param xoff x offset [cm].
/// @param yoff y offset [cm].
/// @return outsideOctagon.
constexpr Aperture octagon(double v, double h, double xoff, double yoff) { return {&outsideOctagon, v, h, xoff, yoff}; }
/// @param r radius [cm].
/// @return outsideCircle.
constexpr Aperture circle(double r) { return {&outsideCircle, r, 0., 0., 0.}; }
/// @param r2 squared radius [cm^2].
/// @return outsideCircleR2.
constexpr Aperture circleR2(double r2) { return {&outsideCircleR2, r2, 0., 0., 0.}; }
/// @param r radius [cm].
/// @return outsideRadius.
constexpr Aperture radius(double r) { return {&outsideRadius, r, 0., 0., 0.}; }
/// @param r2 squared radius [cm^2].
/// @param xc x centre [cm].
/// @param yc y centre [cm].
/// @return outsideOffsetCircleR2.
constexpr Aperture offsetCircleR2(double r2, double xc, double yc) { return {&outsideOffsetCircleR2, r2, xc, yc, 0.}; }
/// @param hx x half size [cm].
/// @param hy y half size [cm].
/// @return outsideRectangle.
constexpr Aperture rectangle(double hx, double hy) { return {&outsideRectangle, hx, hy, 0., 0.}; }

/// One row of an aperture table.
/// @tparam Code the arm's `enum class StopCode`.
template <class Code>
struct Step {
    const char* plane;    ///< plane name (forward chains, documentation); nullptr = another test in the previous plane
    Transport move;       ///< the move before the test
    PlaneFrame frame;     ///< the plane of the test
    Aperture ap;          ///< the test (ap.outside == nullptr: none)
    Code stop;            ///< the stop counter of the test
    int tag{0};           ///< arm-specific stop tag: SHMS stop_id (0 = unchanged), HRS stop_where
    int trace{-1};        ///< arm-specific trace slot (SHMS ShmsTrace index), -1 = none
};

/// The state the stepper works on (the arguments of the Fortran calls).
struct ChainState {
    CosyEngine& eng;            ///< the COSY engine (maps loaded); its corrections() drive rotate_*axis
    int spectr;                 ///< spectrometer number
    Track& t;                   ///< COMMON /track/
    double& pathlen;            ///< accumulated path length [cm]
    DecayState* decay;          ///< decay state (project/transp), or nullptr
    std::ostream* log{nullptr};   ///< " Transformation #k is NOT a drift" warnings (DriftToClass); nullptr = none
    double xt{0} /**< @copydoc yt */, yt{0};   ///< the tested coordinates of the last row [cm]
};

/// Applies the move of one row.
/// @param m the move.
/// @param s the state.
inline void applyMove(const Transport& m, ChainState& s) {
    switch (m.move) {
        case Move::None: break;
        case Move::Drift: project(s.t, m.z, s.pathlen, s.decay); break;
        case Move::DriftToClass:
            if (s.log && !s.eng.adrift(s.spectr, m.cls))
                *s.log << " Transformation #" << m.cls << " is NOT a drift\n";
            project(s.t, s.eng.driftdist(s.spectr, m.cls) - m.z, s.pathlen, s.decay);
            break;
        case Move::Transp: s.eng.transp(s.spectr, m.cls, s.t, m.z, s.pathlen, s.decay); break;
        case Move::Straight:
            s.t.xs = s.t.xs + m.z * s.t.dxdzs;
            s.t.ys = s.t.ys + m.z * s.t.dydzs;
            break;
    }
}

/// Forms (xt, yt) for one row.
/// @param f the plane.
/// @param s the state.
inline void applyFrame(const PlaneFrame& f, ChainState& s) {
    switch (f.frame) {
        case Frame::Keep: return;
        case Frame::Track:
            s.xt = s.t.xs;
            s.yt = s.t.ys;
            return;
        case Frame::RotH:
            s.xt = s.t.xs;
            s.yt = s.t.ys;
            rotateHaxis(s.t, f.ang, s.xt, s.yt, s.eng.corrections());
            return;
        case Frame::RotHOff:
            s.xt = s.t.xs;
            s.yt = s.t.ys;
            rotateHaxis(s.t, f.ang, s.xt, s.yt, s.eng.corrections());
            s.xt = s.xt + f.off;
            return;
        case Frame::RotVOff:
            s.xt = s.t.xs;
            s.yt = s.t.ys;
            rotateVaxis(s.t, f.ang, s.xt, s.yt, s.eng.corrections());
            s.yt = s.yt + f.off;
            return;
    }
}

/// Runs the rows in order: move, form (xt, yt), call `onRow(row, state)`, test. Stops at the first row whose aperture
/// test fails (if `test`) or whose `onRow` returns false.
/// @tparam Rows a C array or std::array of Step<Code>.
/// @tparam OnRow callable `bool(const Step<Code>&, const ChainState&)` (trace recording, forward-chain callbacks).
/// @param rows the table.
/// @param s the state.
/// @param test false: skip every aperture test (forward chains).
/// @param onRow called after the plane of each row is formed, before its test.
/// @return the row where the ray stopped, or nullptr if it went through every row.
template <class Rows, class OnRow>
auto run(const Rows& rows, ChainState& s, bool test, OnRow&& onRow) -> decltype(std::data(rows)) {
    const auto* const first = std::data(rows);
    const std::size_t n = std::size(rows);
    for (std::size_t i = 0; i < n; ++i) {
        const auto& r = first[i];
        applyMove(r.move, s);
        applyFrame(r.frame, s);
        if (!onRow(r, static_cast<const ChainState&>(s))) return &r;
        if (test && r.ap.outside && r.ap.outside(r.ap, s.xt, s.yt)) return &r;
    }
    return nullptr;
}

/// run() with the tests on and no per-row callback (the usual kernel call).
/// @param rows the table.
/// @param s the state.
/// @return the row where the ray stopped, or nullptr.
template <class Rows>
auto run(const Rows& rows, ChainState& s) -> decltype(std::data(rows)) {
    return run(rows, s, true, [](const auto&, const ChainState&) { return true; });
}

/// @}

}  // namespace aperture
}  // namespace optics
}  // namespace simc

#endif  // SIMC_OPTICS_APERTURECHAIN_H
