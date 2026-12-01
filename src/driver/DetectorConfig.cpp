// src/driver/DetectorConfig.cpp — see include/simc/driver/DetectorConfig.h (task MSC.1).
// The JSON section "materials" -> DetectorOptions. Without it nothing changes (the default is the SIMC model).
#include "simc/driver/DetectorConfig.h"

namespace simc {
namespace driver {

namespace {

bool checkKeys(const Json& o, const std::string& what, std::initializer_list<const char*> allowed, std::string& err) {
    if (!o.is_object()) {
        err = what + ": expected an object";
        return false;
    }
    for (auto it = o.begin(); it != o.end(); ++it) {
        if (!it.key().empty() && it.key()[0] == '_') continue;   // comments
        bool ok = false;
        for (const char* a : allowed) ok = ok || it.key() == a;
        if (!ok) {
            std::string list;
            for (const char* a : allowed) list += std::string(list.empty() ? "" : ", ") + a;
            err = what + ": unknown key '" + it.key() + "' (allowed: " + list + ")";
            return false;
        }
    }
    return true;
}

}  // namespace

bool ParseDetectorOptions(const Json& root, DetectorOptions& out, std::string& err) {
    if (!root.is_object()) return true;
    // "materials": {"model": "simc"}
    if (root.contains("materials")) {
        const Json& m = root.at("materials");
        if (!checkKeys(m, "materials", {"model"}, err)) return false;
        if (m.contains("model")) {
            if (!m.at("model").is_string() || m.at("model").get<std::string>().empty()) {
                err = "materials.model: expected a model name (\"simc\")";
                return false;
            }
            out.material_model = m.at("model").get<std::string>();
            if (out.material_model != "simc") out.notes.push_back("materials.model = " + out.material_model);
        }
    }
    return true;
}

}  // namespace driver
}  // namespace simc
