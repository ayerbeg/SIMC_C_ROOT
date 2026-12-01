// src/material/TargetLayers.cpp — see include/simc/material/TargetLayers.h (task MSC.1).
// Thicknesses: the expressions of HallCCryoTarget::trip (target.f:35-302); radiation lengths: target.inc X0_cm_*.
#include "simc/material/TargetLayers.h"

#include "simc/material/MaterialConstants.h"
#include "simc/material/Materials.h"

namespace simc {
namespace material {

namespace {

constexpr LayerKind W = LayerKind::TargetWindow;
constexpr LayerStage T = LayerStage::Target;

const LayerSpec kHms[] = {
    {"target_hms.chamber_window", "scattering-chamber exit window (16 mil Al)", "target.f:74,190", mat::Aluminium, W, T,
     0.016 * inch_cm, X0_cm_Al, false, 1, 1},
    {"target_hms.air", "air, chamber -> spectrometer (15 cm)", "target.f:75,191", mat::AirTarget, W, T, 15., X0_cm_air,
     false, 1, 1},
    {"target_hms.kevlar", "spectrometer entrance kevlar (15 mil)", "target.f:76,192", mat::Kevlar, W, T,
     0.015 * inch_cm, X0_cm_kevlar, false, 1, 1},
    {"target_hms.mylar", "spectrometer entrance mylar (5 mil)", "target.f:77,193", mat::Mylar, W, T, 0.005 * inch_cm,
     X0_cm_mylar, false, 1, 1},
};
const LayerSpec kSos[] = {
    {"target_sos.chamber_window", "scattering-chamber exit window (8 mil Al)", "target.f:80,196", mat::Aluminium, W, T,
     0.008 * inch_cm, X0_cm_Al, false, 1, 1},
    {"target_sos.air", "air, chamber -> spectrometer (15 cm)", "target.f:81,197", mat::AirTarget, W, T, 15., X0_cm_air,
     false, 1, 1},
    {"target_sos.kevlar", "spectrometer entrance kevlar (5 mil)", "target.f:82,198", mat::Kevlar, W, T,
     0.005 * inch_cm, X0_cm_kevlar, false, 1, 1},
    {"target_sos.mylar", "spectrometer entrance mylar (3 mil)", "target.f:83,199", mat::Mylar, W, T, 0.003 * inch_cm,
     X0_cm_mylar, false, 1, 1},
};
const LayerSpec kHrs[] = {
    {"target_hrs.chamber_window", "scattering-chamber exit window (13 mil Al)", "target.f:86,92,202,212",
     mat::Aluminium, W, T, 0.013 * inch_cm, X0_cm_Al, false, 1, 1},
    {"target_hrs.air", "air, chamber -> spectrometer (15 cm)", "target.f:87,93,203,213", mat::AirTarget, W, T, 15.,
     X0_cm_air, false, 1, 1},
    {"target_hrs.mylar", "spectrometer entrance window (10 mil Kapton modelled as mylar)", "target.f:89,95,205,215",
     mat::Mylar, W, T, 0.010 * inch_cm, X0_cm_mylar, false, 1, 1},
};
const LayerSpec kShms[] = {
    {"target_shms.chamber_window", "scattering-chamber exit window + spectrometer entrance (20 + 10 mil Al)",
     "target.f:98,218", mat::Aluminium, W, T, (0.02 + 0.01) * inch_cm, X0_cm_Al, false, 1, 1},
    {"target_shms.air", "air, chamber -> spectrometer (57.27 cm)", "target.f:99,219", mat::AirTarget, W, T, 57.27,
     X0_cm_air, false, 1, 1},
};
const LayerSpec kCell[] = {
    {"target_cell.entrance_can1", "beam entrance endcap, beer can (2.8 mil Al)", "target.f:38", mat::Aluminium, W,
     T, 0.0028 * inch_cm, X0_cm_Al, false, 0, 0},
    {"target_cell.entrance_can2", "beam entrance endcap, pudding can (5 mil Al)", "target.f:40", mat::Aluminium, W,
     T, 0.0050 * inch_cm, X0_cm_Al, false, 0, 0},
    {"target_cell.entrance_can3", "beam entrance endcap, 2017 cells (avg. of 3 loops)", "target.f:42",
     mat::Aluminium, W, T, 0.013, X0_cm_Al, false, 0, 0},
    {"target_cell.wall_can1", "cell side wall, beer can (5 mil Al / trig. factor)", "target.f:110,230", mat::Aluminium,
     W, T, 0.005 * inch_cm, X0_cm_Al, false, 0, 0},
    {"target_cell.wall_can2", "cell wall, pudding can (5 mil Al / trig. factor)", "target.f:139,259", mat::Aluminium, W,
     T, 0.0050 * inch_cm, X0_cm_Al, false, 0, 0},
    {"target_cell.wall_can3", "cell wall or end cap, 2017 cells (7.1 mil Al / trig. factor)", "target.f:142-165,262-284",
     mat::Aluminium, W, T, 0.0071 * inch_cm, X0_cm_Al, false, 0, 0},
};

template <std::size_t N>
LayerTable make(const char* arm, const LayerSpec (&rows)[N]) {
    return LayerTable{arm, rows, N};
}

}  // namespace

const LayerTable& TargetWindowTable(const std::string& arm) {
    static const LayerTable hms = make("target_hms", kHms), sos = make("target_sos", kSos),
                            hrs = make("target_hrs", kHrs), shms = make("target_shms", kShms),
                            none{"target_none", nullptr, 0};
    if (arm == "hms") return hms;
    if (arm == "sos") return sos;
    if (arm == "hrs") return hrs;
    if (arm == "shms") return shms;
    return none;
}

const LayerTable& TargetCellTable() {
    static const LayerTable t = make("target_cell", kCell);
    return t;
}

}  // namespace material
}  // namespace simc
