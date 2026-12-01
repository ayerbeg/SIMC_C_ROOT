// src/material/Layer.cpp — see include/simc/material/Layer.h (task MSC.1).
#include "simc/material/Layer.h"

#include <stdexcept>
#include <string>

namespace simc {
namespace material {

int LayerTable::find(const std::string& id) const {
    for (std::size_t i = 0; i < size; ++i)
        if (id == layers[i].id) return static_cast<int>(i);
    return -1;
}

LayerStack::LayerStack(const LayerTable& t) : t_(t) {
    s_.reserve(t.size);
    for (std::size_t i = 0; i < t.size; ++i) {
        LayerState L;
        L.spec = &t.layers[i];
        L.thickness_cm = t.layers[i].thickness_cm;
        L.radlen_cm = t.layers[i].radlen_cm;
        s_.push_back(L);
    }
}

void LayerStack::setThickness(int i, double t) {
    if (i < 0 || static_cast<std::size_t>(i) >= s_.size()) throw std::out_of_range("LayerStack::setThickness");
    if (!(t >= 0.)) throw std::invalid_argument(std::string(s_[i].spec->id) + ": thickness must be >= 0 cm");
    s_[i].thickness_cm = t;
    s_[i].thickness_overridden = true;
}

void LayerStack::setRadlen(int i, double x0) {
    if (i < 0 || static_cast<std::size_t>(i) >= s_.size()) throw std::out_of_range("LayerStack::setRadlen");
    if (!(x0 > 0.)) throw std::invalid_argument(std::string(s_[i].spec->id) + ": radiation length must be > 0 cm");
    s_[i].radlen_cm = x0;
    s_[i].radlen_overridden = true;
}

bool LayerStack::anyOverride() const {
    for (const auto& L : s_)
        if (L.thickness_overridden || L.radlen_overridden) return true;
    return false;
}

int ApplyOverrides(LayerStack& s, const std::vector<LayerOverride>& v) {
    int n = 0;
    for (const auto& o : v) {
        const int i = s.table().find(o.id);
        if (i < 0) continue;
        if (o.set_thickness) s.setThickness(i, o.thickness_cm);
        if (o.set_radlen) s.setRadlen(i, o.radlen_cm);
        ++n;
    }
    return n;
}

const char* LayerKindName(LayerKind k) {
    switch (k) {
        case LayerKind::Thin: return "thin";
        case LayerKind::Thick: return "thick";
        case LayerKind::CollimatorStep: return "collimator_step";
        case LayerKind::TargetWindow: return "target_window";
    }
    return "?";
}

const char* LayerStageName(LayerStage s) {
    switch (s) {
        case LayerStage::Target: return "target";
        case LayerStage::Collimator: return "collimator";
        case LayerStage::BeforeDc: return "before_dc";
        case LayerStage::Dc: return "dc";
        case LayerStage::AfterLastWire: return "after_last_wire";
        case LayerStage::AfterDc: return "after_dc";
        case LayerStage::Dead: return "dead";
    }
    return "?";
}

}  // namespace material
}  // namespace simc
