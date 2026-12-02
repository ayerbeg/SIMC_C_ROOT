// tests/unit/test_layer_tables.cpp — task MSC.1d: the scattering-layer tables (material/Layer.h, the per-arm
// <Arm>Layers.cpp, material/TargetLayers.cpp) against the MSC.0 catalogue
// (project_control/reports/msc/MSC0_catalogue.md §2.1-2.2, MSC0_call_sites.csv, MSC0_target_layers.csv):
//   * every row: X/X0 per call = the catalogue "X0 frac/call" (5 significant digits, |rel| <= 6e-5);
//   * per arm: the sum of X/X0 up to the last drift-chamber wire (target windows + calls_tracking) and up to the last
//     detector (target windows + calls, without the collimator and the dead rows) = the catalogue totals (|rel| <= 5e-3:
//     the catalogue quotes 3 digits): HMS 1.41e-2 / 2.60e-1, SHMS 6.68e-2 / 3.09e-1, SOS 8.14e-3 / 1.40e-1,
//     HRS 1.12e-2 / 7.61e-2;
//   * ids unique and prefixed by the arm; LayerStack::radw() is bit-for-bit the table quotient without overrides, the
//     overrides act as documented (thickness replaces the drift in radw; X0 override; validation).
// Prints the rows whose material is flagged "inferred". `test_layer_tables markdown` prints the layer tables as the
// Markdown of the user manual (06_spectrometers.md §6.7) instead.
#include <cmath>
#include <cstdio>
#include <map>
#include <set>
#include <stdexcept>
#include <string>

#include "TestUtil.h"
#include "simc/material/Layer.h"
#include "simc/material/TargetLayers.h"
#include "simc/spectrometers/hms/kernel/HmsLayers.h"
#include "simc/spectrometers/hrs/kernel/HrsLayers.h"
#include "simc/spectrometers/shms/kernel/ShmsLayers.h"
#include "simc/spectrometers/sos/kernel/SosLayers.h"

using simctest::check;
using namespace simc;
using material::LayerKind;
using material::LayerStage;
using material::LayerTable;

namespace {

// MSC0 catalogue "X0 frac/call" (5 significant digits), by layer id.
const std::map<std::string, double> kCatalogue = {
    // HMS
    {"hms.collimator", 7.5444e-01}, {"hms.exit_window", 3.1393e-03}, {"hms.air_exit_dc1", 6.4430e-04},
    {"hms.dc1_entrance_foil", 8.8502e-05}, {"hms.dc1_cathode", 2.4583e-05}, {"hms.dc1_gas_a", 5.3892e-05},
    {"hms.dc1_wire", 1.4000e-05}, {"hms.dc1_gas_b", 5.3892e-05}, {"hms.dc1_exit_foil", 8.8502e-05},
    {"hms.dc1_extra_cathode", 2.4583e-05}, {"hms.air_dc1_dc2", 2.3198e-03}, {"hms.dc2_entrance_foil", 8.8502e-05},
    {"hms.dc2_cathode", 2.4583e-05}, {"hms.dc2_gas_a", 5.3892e-05}, {"hms.dc2_wire", 1.4000e-05},
    {"hms.dc2_gas_b", 5.3892e-05}, {"hms.dc2_exit_foil", 8.8502e-05}, {"hms.dc2_extra_cathode", 2.4583e-05},
    {"hms.air_dc2_aerogel", 3.4111e-05}, {"hms.aerogel_entrance_foil", 1.6854e-02}, {"hms.aerogel_radiator", 6.0000e-02},
    {"hms.aerogel_air", 5.2597e-04}, {"hms.aerogel_exit_foil", 1.1236e-02}, {"hms.air_aerogel_s1x", 5.5493e-04},
    {"hms.s1x", 2.5165e-02}, {"hms.air_s1x_s1y", 6.4727e-04}, {"hms.s1y", 2.5165e-02},
    {"hms.air_s1y_cherenkov", 4.1026e-04}, {"hms.cherenkov_entrance_foil", 1.1416e-02},
    {"hms.cherenkov_gas_entrance_mirror", 1.2474e-02}, {"hms.cherenkov_mirror", 5.0000e-03},
    {"hms.cherenkov_exit_foil_at_mirror", 1.1416e-02}, {"hms.cherenkov_gas_mirror_exit", 35. / 9620.},
    {"hms.cherenkov_exit_foil", 1.1416e-02}, {"hms.air_cherenkov_s2x", 1.1118e-03}, {"hms.s2x", 2.5165e-02},
    {"hms.air_s2x_s2y", 6.4727e-04}, {"hms.s2y", 2.5165e-02}, {"hms.air_s2y_calorimeter", 1.7482e-03},
    // SHMS
    {"shms.collimator", 7.5444e-01}, {"shms.exit_window", 5.7143e-03}, {"shms.ngc_entrance_foil", 2.5879e-04},
    {"shms.ngc_gas_entrance_mirror", 1.7662e-02}, {"shms.ngc_mirror", 2.4410e-02},
    {"shms.ngc_gas_mirror_exit", 1.9701e-03}, {"shms.ngc_exit_foil", 2.5879e-04},
    {"shms.vacuum_exit_window", 5.7143e-03}, {"shms.hebag_exit_window", 5.7143e-03},
    {"shms.hebag_entrance_al", 3.3746e-05}, {"shms.hebag_entrance_mylar", 8.9029e-04}, {"shms.hebag_helium", 3.0481e-04},
    {"shms.hebag_exit_al", 3.3746e-05}, {"shms.hebag_exit_mylar", 8.9029e-04}, {"shms.air_ngc_dc1", 6.6022e-04},
    {"shms.dc1_entrance_foil", 8.8502e-05}, {"shms.dc1_cathode", 8.8811e-05}, {"shms.dc1_gas_a", 9.5060e-06},
    {"shms.dc1_wire", 1.0114e-04}, {"shms.dc1_gas_b", 9.5060e-06}, {"shms.dc1_exit_foil", 8.8502e-05},
    {"shms.dc1_extra_cathode", 8.8811e-05}, {"shms.air_dc1_dc2", 2.5663e-03}, {"shms.dc2_entrance_foil", 8.8502e-05},
    {"shms.dc2_cathode", 8.8811e-05}, {"shms.dc2_gas_a", 9.5060e-06}, {"shms.dc2_wire", 1.0114e-04},
    {"shms.dc2_gas_b", 9.5060e-06}, {"shms.dc2_exit_foil", 8.8502e-05}, {"shms.dc2_extra_cathode", 8.8811e-05},
    {"shms.air_dc2_s1x", 3.8816e-04}, {"shms.s1x", 2.5165e-02}, {"shms.air_s1x_s1y", 3.1558e-04},
    {"shms.s1y", 2.5165e-02}, {"shms.air_s1y_hgc", 3.5832e-04}, {"shms.hgc_entrance_foil", 1.1416e-02},
    {"shms.hgc_gas_entrance_mirror", 8.8815e-02}, {"shms.hgc_mirror", 5.0000e-03},
    {"shms.hgc_gas_mirror_exit", 1.9293e-02}, {"shms.hgc_exit_foil", 1.1416e-02}, {"shms.air_hgc_s2x", 2.2617e-03},
    {"shms.s2x", 2.5165e-02}, {"shms.air_s2x_s2y", 3.6160e-04}, {"shms.s2y", 2.5165e-02},
    {"shms.air_s2y_calorimeter", 1.9264e-03},
    // SOS
    {"sos.exit_window", 9.5310e-04}, {"sos.air_exit_dc1", 2.5026e-04}, {"sos.dc1_cathode", 4.4251e-05},
    {"sos.dc1_gas_a", 1.8496e-05}, {"sos.dc1_wire", 1.0114e-04}, {"sos.dc1_gas_b", 1.8496e-05},
    {"sos.dc1_closing_cathode", 4.4251e-05}, {"sos.air_dc1_dc2", 1.5058e-03}, {"sos.dc2_cathode", 4.4251e-05},
    {"sos.dc2_gas_a", 1.8496e-05}, {"sos.dc2_wire", 1.0114e-04}, {"sos.dc2_gas_b", 1.8496e-05},
    {"sos.dc2_closing_cathode", 4.4251e-05}, {"sos.air_dc2_s1y", 5.2541e-04}, {"sos.s1y", 2.5896e-02},
    {"sos.air_s1y_s1x", 7.7252e-04}, {"sos.s1x", 2.4528e-02}, {"sos.air_s1x_cherenkov", 1.0812e-03},
    {"sos.cherenkov_entrance_foil", 5.6180e-03}, {"sos.cherenkov_gas_entrance_mirror", 5.1975e-03},
    {"sos.cherenkov_mirror", 5.0000e-03}, {"sos.cherenkov_gas_mirror_exit", 1.0395e-03},
    {"sos.cherenkov_exit_foil", 5.6180e-03}, {"sos.air_cherenkov_s2y", 2.9425e-03}, {"sos.s2y", 2.5896e-02},
    {"sos.air_s2y_s2x", 1.3577e-03}, {"sos.s2x", 2.4528e-02}, {"sos.air_s2x_calorimeter", 1.8146e-03},
    // HRS (R = L)
    {"hrs.exit_window", 2.8090e-03}, {"hrs.air_exit_dc1", 3.6231e-04}, {"hrs.dc1_entrance_foil", 1.3291e-05},
    {"hrs.dc1_cathode", 2.4583e-05}, {"hrs.dc1_gas_a", 4.4910e-05}, {"hrs.dc1_wire", 1.4000e-05},
    {"hrs.dc1_gas_b", 4.4910e-05}, {"hrs.dc1_exit_foil", 1.3291e-05}, {"hrs.dc1_closing_cathode", 2.4583e-05},
    {"hrs.air_dc1_dc2", 1.3478e-03}, {"hrs.dc2_entrance_foil", 1.3291e-05}, {"hrs.dc2_cathode", 2.4583e-05},
    {"hrs.dc2_gas_a", 4.4910e-05}, {"hrs.dc2_wire", 1.4000e-05}, {"hrs.dc2_gas_b", 4.4910e-05},
    {"hrs.dc2_exit_foil", 1.3291e-05}, {"hrs.dc2_closing_cathode", 2.4583e-05}, {"hrs.air_dc2_s1", 2.1532e-03},
    {"hrs.s1", 1.2583e-02}, {"hrs.air_s1_cherenkov", 1.3807e-03}, {"hrs.cherenkov_entrance_foil", 1.1416e-02},
    {"hrs.cherenkov_gas_entrance_mirror", 1.6384e-03}, {"hrs.cherenkov_mirror", 5.0000e-03},
    {"hrs.cherenkov_gas_mirror_exit", 1.0923e-03}, {"hrs.cherenkov_exit_foil", 1.1416e-02},
    {"hrs.air_cherenkov_s2", 1.6864e-03}, {"hrs.s2", 1.2583e-02}, {"hrs.air_s2_calorimeter", 3.9119e-03},
    // target windows (MSC0_target_layers.csv)
    {"target_hms.chamber_window", 4.5701e-03}, {"target_hms.air", 4.9509e-04}, {"target_hms.kevlar", 5.1076e-04},
    {"target_hms.mylar", 4.4188e-04}, {"target_sos.chamber_window", 2.2850e-03}, {"target_sos.air", 4.9509e-04},
    {"target_sos.kevlar", 1.7025e-04}, {"target_sos.mylar", 2.6513e-04}, {"target_hrs.chamber_window", 3.7132e-03},
    {"target_hrs.air", 4.9509e-04}, {"target_hrs.mylar", 8.8375e-04}, {"target_shms.chamber_window", 8.5689e-03},
    {"target_shms.air", 1.8903e-03}, {"target_cell.entrance_can1", 7.9977e-04},
    {"target_cell.entrance_can2", 1.4282e-03}, {"target_cell.entrance_can3", 1.4619e-03},
    {"target_cell.wall_can1", 0.0127 / 8.8926}, {"target_cell.wall_can2", 0.0127 / 8.8926},
    {"target_cell.wall_can3", 0.018034 / 8.8926},
};

std::set<std::string> gIds;
int gInferred = 0;

void checkRows(const LayerTable& t, const std::string& prefix) {
    for (std::size_t i = 0; i < t.size; ++i) {
        const auto& L = t[i];
        const std::string id = L.id;
        check(gIds.insert(id).second, "unique id " + id);
        check(id.rfind(prefix + ".", 0) == 0, "id prefix " + id);
        check(L.radlen_cm > 0 && L.thickness_cm >= 0, "positive thickness/radlen " + id);
        check(L.calls_tracking <= L.calls, "calls_tracking <= calls " + id);
        const auto it = kCatalogue.find(id);
        if (it == kCatalogue.end()) {
            check(false, "row in the catalogue " + id);
            continue;
        }
        const double rel = std::fabs(L.compatRadw() / it->second - 1.);
        check(rel <= 6e-5, "X/X0 " + id + " = " + std::to_string(L.compatRadw()) + " vs " + std::to_string(it->second));
        if (L.material.inferred) {
            ++gInferred;
            std::printf("  inferred: %-38s %-34s (%s)\n", L.id, L.material.name, L.material.basis);
        }
    }
}

// totals: {to the last wire hit, to the last detector}
std::pair<double, double> totals(const LayerTable& hut, const LayerTable& target) {
    double track = 0, all = 0;
    for (std::size_t i = 0; i < target.size; ++i) {
        track += target[i].calls * target[i].compatRadw();
        all += target[i].calls * target[i].compatRadw();
    }
    for (std::size_t i = 0; i < hut.size; ++i) {
        const auto& L = hut[i];
        if (L.kind == LayerKind::CollimatorStep || L.stage == LayerStage::Dead) continue;
        track += L.calls_tracking * L.compatRadw();
        all += L.calls * L.compatRadw();
    }
    return {track, all};
}

void checkTotals(const char* arm, const LayerTable& hut, double fp, double last) {
    const auto t = totals(hut, material::TargetWindowTable(arm));
    std::printf("  %-5s X/X0 to the last wire hit %.4e (catalogue %.3e), to the last detector %.4e (catalogue %.3e)\n",
                arm, t.first, fp, t.second, last);
    check(std::fabs(t.first / fp - 1.) <= 5e-3, std::string(arm) + " total to the focal plane");
    check(std::fabs(t.second / last - 1.) <= 5e-3, std::string(arm) + " total to the last detector");
}

void checkStack() {
    material::LayerStack s(hms::LayerTable());
    bool same = true;
    for (int i = 0; i < hms::kHmsNumLayers; ++i) {
        const auto& L = hms::LayerTable()[static_cast<std::size_t>(i)];
        same = same && (s.radw(i) == L.thickness_cm / L.radlen_cm);
        same = same && (s.radw(i, 12.5) == 12.5 / L.radlen_cm);
    }
    check(same, "LayerStack::radw = the table quotient (bitwise) without overrides");
    check(!s.anyOverride(), "no override by default");
    s.setThickness(hms::kLAerRadiator, 0.);
    check(s.radw(hms::kLAerRadiator, 9.0) == 0., "thickness override 0: radw 0 (the drift stays the projection length)");
    s.setRadlen(hms::kLCerGasEntrMirror, 4810.);
    check(s.radw(hms::kLCerGasEntrMirror, 120.) == 120. / 4810., "X0 override");
    check(s.anyOverride(), "anyOverride");
    bool threw = false;
    try {
        s.setRadlen(hms::kLCerMirror, 0.);
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    check(threw, "X0 <= 0 refused");
    threw = false;
    try {
        s.setThickness(hms::kLCerMirror, -1.);
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    check(threw, "thickness < 0 refused");
    check(hms::LayerTable().find("hms.cherenkov_mirror") == hms::kLCerMirror, "find by id");
    check(hms::LayerTable().find("hms.nothing") == -1, "find: unknown id");
}

}  // namespace

void markdown(const LayerTable& t) {
    std::printf("| id | layer | material | X/X0 per call | calls | kind |\n|---|---|---|---|---|---|\n");
    for (std::size_t i = 0; i < t.size; ++i) {
        const auto& L = t[i];
        std::printf("| `%s` | %s | %s%s | %.4e | %d | %s |\n", L.id, L.name, L.material.name,
                    L.material.inferred ? " (inferred)" : "", L.compatRadw(), L.calls, material::LayerKindName(L.kind));
    }
    std::printf("\n");
}

int main(int argc, char** argv) {
    if (argc > 1 && std::string(argv[1]) == "markdown") {
        for (const LayerTable* t : {&hms::LayerTable(), &shms::LayerTable(), &sos::LayerTable(), &hrs::LayerTable()}) {
            std::printf("%s\n\n", t->arm);
            markdown(*t);
        }
        return 0;
    }
    std::printf("rows flagged \"inferred\":\n");
    checkRows(hms::LayerTable(), "hms");
    checkRows(shms::LayerTable(), "shms");
    checkRows(sos::LayerTable(), "sos");
    checkRows(hrs::LayerTable(), "hrs");
    for (const char* a : {"hms", "sos", "hrs", "shms"}) checkRows(material::TargetWindowTable(a), std::string("target_") + a);
    checkRows(material::TargetCellTable(), "target_cell");
    check(material::TargetWindowTable("calo").size == 0, "no window table for an unknown arm");
    std::printf("%d inferred rows\n", gInferred);
    check(gIds.size() == kCatalogue.size(), "every catalogue row has a table row");

    checkTotals("hms", hms::LayerTable(), 1.41e-2, 2.60e-1);
    checkTotals("shms", shms::LayerTable(), 6.68e-2, 3.09e-1);
    checkTotals("sos", sos::LayerTable(), 8.14e-3, 1.40e-1);
    checkTotals("hrs", hrs::LayerTable(), 1.12e-2, 7.61e-2);
    checkStack();
    return simctest::finish("test_layer_tables");
}
