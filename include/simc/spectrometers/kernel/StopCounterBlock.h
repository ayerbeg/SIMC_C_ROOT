/**
 * @file
 * @ingroup spectrometers
 * @brief simc::spectrometers::StopCounterBlock: the stop-counter block shared by the five arm kernels (McHms, McShms,
 *        McSos, McHrs, McCalo).
 *
 * KERNEL header (not installed; included only by the spectrometer kernels, their plug-ins and the L1 tests).
 *
 * Every Fortran arm routine counts its rays in one COMMON block of integer counters (hSTOP_* in COMMON /spectrometer1/
 * of struct_hms.inc, sSTOP_* in /spectrometer_shms/, /spectrometer2/, /spectrometer3|4/, /spectrometer_calo/). Each
 * kernel declares an `enum class StopCode` whose values are the 1-based positions ("slots") of those counters in the
 * COMMON block, in declaration order, plus `StopCode::Success = 0` for a ray that passed. The stop code of a ray is the
 * slot of the counter incremented at the `goto 500` that ended it. The slot numbers are the column order of the L1
 * reference tables and of the `.geni` stop-counter lines, so they must not be renumbered.
 *
 * StopCounterBlock<Code, N> holds the N counters (slot 1..N; slot 0 unused). The only ways to change a counter are
 * count() (trials, hut, successes), stop() (count and return the code, the `return stop(...)` of the kernels) and set()
 * (a COMMON slot that holds a value, not a count: the SHMS stop_id). Reading is by code or by slot number (loops over
 * the block for the reports and the L1 tables).
 */
#ifndef SIMC_SPECTROMETERS_KERNEL_STOPCOUNTERBLOCK_H
#define SIMC_SPECTROMETERS_KERNEL_STOPCOUNTERBLOCK_H

#include <array>
#include <cstddef>
#include <map>
#include <string>
#include <type_traits>

namespace simc {
namespace spectrometers {

/// @addtogroup spectrometers
/// @{

/// The slot (1-based position in the Fortran COMMON block; 0 = success) of a kernel stop code.
/// @tparam Code a kernel `enum class StopCode`.
/// @param c the code.
/// @return its slot number.
template <class Code>
constexpr int slot(Code c) {
    static_assert(std::is_enum<Code>::value, "slot(): Code must be an enum class StopCode");
    return static_cast<int>(c);
}

/// @brief The stop counters of one arm kernel: Fortran COMMON /spectrometer*/ (integer*4 in the Fortran; long here).
/// @tparam Code the kernel's `enum class StopCode` (values = slots 0..N).
/// @tparam N the number of slots of the COMMON block.
template <class Code, int N>
class StopCounterBlock {
public:
    static constexpr int kSlots = N;   ///< number of slots (1..N)

    /// @param c a stop code (not Success).
    /// @return the counter of `c`.
    long operator[](Code c) const { return c_.at(static_cast<std::size_t>(slot(c))); }
    /// @param s a slot number (1..N).
    /// @return the counter in slot `s`.
    long operator[](int s) const { return c_.at(static_cast<std::size_t>(s)); }

    /// Increment the counter of `c` (Fortran `hSTOP_trials = hSTOP_trials + 1`).
    /// @param c the counter.
    void count(Code c) {
        long& v = c_.at(static_cast<std::size_t>(slot(c)));
        v = v + 1;
    }
    /// Count a stop and return its code (Fortran `xSTOP_... = xSTOP_... + 1; goto 500`).
    /// @param c the stop.
    /// @return c.
    Code stop(Code c) {
        count(c);
        return c;
    }
    /// Store a value in a slot that is a COMMON variable rather than a counter (SHMS stop_id).
    /// @param c the slot.
    /// @param v the value.
    void set(Code c, long v) { c_.at(static_cast<std::size_t>(slot(c))) = v; }
    /// Reset every slot to 0.
    void reset() { c_ = {}; }

private:
    std::array<long, N + 1> c_{};   ///< c_[slot], slot 1..N (c_[0] unused)
};

/// Copy a counter block into a map keyed by the counter names (ISpectrometer::stopCounters()).
/// @param m the map (cleared first).
/// @param c the counters.
/// @param name the slot name function of the kernel (counterName(int)); a nullptr name skips the slot.
template <class Code, int N, class NameFn>
void FillCounterMap(std::map<std::string, long>& m, const StopCounterBlock<Code, N>& c, NameFn name) {
    m.clear();
    for (int s = 1; s <= N; ++s) {
        const char* n = name(s);
        if (n) m[n] = c[s];
    }
}

/// @}

}  // namespace spectrometers
}  // namespace simc

#endif  // SIMC_SPECTROMETERS_KERNEL_STOPCOUNTERBLOCK_H
