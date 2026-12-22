// src/driver/DetectorConfig.cpp — see include/simc/driver/DetectorConfig.h (task MSC.1).
// The JSON sections "materials", "detectors" and "corrections" -> DetectorOptions. Gas choices become radiation-length
// overrides of the gas layers, X0(P) = X0(1 atm)/P with the 1-atm values the Fortran comments imply:
//   freon12 4810 cm  (sos/mc_sos_hut.f:78-80 "Freon 12, 1 atm"; hms/mc_hms_hut.f:119-126: 0.5 atm 9620, 2 atm 2405)
//   co2    18310 cm  (hms/mc_hms_hut.f:121-122, hrsr/mc_hrsr_hut.f:89-91, shms/hut.inc:87-90: 0.5 atm 36620)
//   argon  11700 cm  (shms/hut.inc:68-70 "for now 100% argon", 1 atm)
// Without any of these keys nothing changes (the defaults are the Fortran values). freon12 and argon are the
// material::x0 entries (DetectorMaterials.h); co2 is half the HMS/HRS 0.5-atm value.
#include "simc/driver/DetectorConfig.h"

#include <cmath>
#include <sstream>
#include <vector>

#include "simc/material/DetectorMaterials.h"
#include "simc/material/Layer.h"
#include "simc/spectrometers/hms/kernel/HmsLayers.h"
#include "simc/spectrometers/hrs/kernel/HrsLayers.h"
#include "simc/spectrometers/shms/kernel/ShmsLayers.h"
#include "simc/spectrometers/sos/kernel/SosLayers.h"

namespace simc {
namespace driver {

namespace {

const GasInfo kGases[] = {
    {"freon12", material::x0::sos::cherenkov_gas, "sos/mc_sos_hut.f:78-80 (Freon 12, 1 atm); hms/mc_hms_hut.f:119-126 (0.5 atm 9620, 2 atm 2405)"},
    {"co2", 18310.0, "hms/mc_hms_hut.f:121-122, hrsr/mc_hrsr_hut.f:89-91 (0.5 atm 36620)"},
    {"argon", material::x0::shms::cherenkov_1_gas, "shms/hut.inc:68-70 (100% argon, 1 atm)"},
};

const material::LayerTable* TableOfId(const std::string& id) {
    const std::string arm = id.substr(0, id.find('.'));
    if (arm == "hms") return &hms::LayerTable();
    if (arm == "shms") return &shms::LayerTable();
    if (arm == "sos") return &sos::LayerTable();
    if (arm == "hrs") return &hrs::LayerTable();
    return nullptr;
}

bool number(const Json& j, const std::string& what, double& v, std::string& err) {
    if (!j.is_number()) {
        err = what + ": expected a number";
        return false;
    }
    v = j.get<double>();
    if (!std::isfinite(v)) {
        err = what + ": not a finite number";
        return false;
    }
    return true;
}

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

// {"gas": name, "pressure_atm": P} or {"radlen_cm": X0} -> radiation-length override of every layer in `ids`.
bool gasChoice(const Json& o, const std::string& what, std::initializer_list<const char*> ids, DetectorOptions& out,
               std::string& err, std::initializer_list<const char*> extraKeys = {}) {
    std::initializer_list<const char*> base = {"gas", "pressure_atm", "radlen_cm"};
    std::vector<const char*> allowed(base.begin(), base.end());
    allowed.insert(allowed.end(), extraKeys.begin(), extraKeys.end());
    if (!o.is_object()) {
        err = what + ": expected an object";
        return false;
    }
    for (auto it = o.begin(); it != o.end(); ++it) {
        if (!it.key().empty() && it.key()[0] == '_') continue;
        bool ok = false;
        for (const char* a : allowed) ok = ok || it.key() == a;
        if (!ok) {
            err = what + ": unknown key '" + it.key() + "' (allowed: gas, pressure_atm, radlen_cm" +
                  (extraKeys.size() ? ", mode" : "") + ")";
            return false;
        }
    }
    const bool hasGas = o.contains("gas"), hasP = o.contains("pressure_atm"), hasX0 = o.contains("radlen_cm");
    if (!hasGas && !hasP && !hasX0) return true;   // e.g. only "mode"
    double x0 = 0;
    std::ostringstream src;
    if (hasX0) {
        if (hasGas || hasP) {
            err = what + ": give either \"radlen_cm\" or \"gas\" + \"pressure_atm\", not both";
            return false;
        }
        if (!number(o.at("radlen_cm"), what + ".radlen_cm", x0, err)) return false;
        if (!(x0 > 0)) {
            err = what + ".radlen_cm: must be > 0";
            return false;
        }
        src << what << ".radlen_cm = " << x0;
    } else {
        if (!hasGas || !hasP) {
            err = what + ": \"gas\" and \"pressure_atm\" must be given together";
            return false;
        }
        if (!o.at("gas").is_string()) {
            err = what + ".gas: expected a string";
            return false;
        }
        const std::string gas = o.at("gas").get<std::string>();
        const GasInfo* g = nullptr;
        for (const auto& k : kGases)
            if (gas == k.key) g = &k;
        if (!g) {
            err = what + ".gas: unknown gas '" + gas + "' (known: freon12, co2, argon)";
            return false;
        }
        double P = 0;
        if (!number(o.at("pressure_atm"), what + ".pressure_atm", P, err)) return false;
        if (!(P > 0)) {
            err = what + ".pressure_atm: must be > 0";
            return false;
        }
        x0 = g->X0_1atm_cm / P;
        src << what << " = " << gas << " at " << P << " atm (X0 = " << g->X0_1atm_cm << "/" << P << " = " << x0
            << " cm)";
    }
    for (const char* id : ids) {
        LayerOverride L;
        L.id = id;
        L.set_radlen = true;
        L.radlen_cm = x0;
        L.source = src.str();
        out.layers.push_back(L);
    }
    out.notes.push_back(src.str());
    return true;
}

bool boolean(const Json& j, const std::string& what, bool& v, std::string& err) {
    if (!j.is_boolean()) {
        err = what + ": expected true or false";
        return false;
    }
    v = j.get<bool>();
    return true;
}

}  // namespace

const GasInfo* Gases(int& n) {
    n = static_cast<int>(sizeof(kGases) / sizeof(kGases[0]));
    return kGases;
}

namespace {
// "materials": {"model": "simc"}
bool parseMaterials(const Json& m, DetectorOptions& out, std::string& err) {
    if (!checkKeys(m, "materials", {"model"}, err)) return false;
    if (m.contains("model")) {
        if (!m.at("model").is_string() || m.at("model").get<std::string>().empty()) {
            err = "materials.model: expected a model name (\"simc\")";
            return false;
        }
        out.material_model = m.at("model").get<std::string>();
        if (out.material_model != "simc") out.notes.push_back("materials.model = " + out.material_model);
    }
    return true;
}

// "detectors.shms": {"ngc": {gas..., "mode"}, "hgc": {gas...}}
bool parseShmsDetectors(const Json& s, DetectorOptions& out, std::string& err) {
    if (!checkKeys(s, "detectors.shms", {"ngc", "hgc"}, err)) return false;
    if (s.contains("ngc")) {
        const Json& n = s.at("ngc");
        if (!gasChoice(n, "detectors.shms.ngc", {"shms.ngc_gas_entrance_mirror", "shms.ngc_gas_mirror_exit"}, out, err,
                       {"mode"}))
            return false;
        if (n.contains("mode")) {
            const std::string mode = n.at("mode").is_string() ? n.at("mode").get<std::string>() : "";
            if (mode == "ngc") out.shms_ngc_mode = ShmsNgcMode::Ngc;
            else if (mode == "helium_bag") out.shms_ngc_mode = ShmsNgcMode::HeliumBag;
            else if (mode == "vacuum") out.shms_ngc_mode = ShmsNgcMode::Vacuum;
            else {
                err = "detectors.shms.ngc.mode: expected \"ngc\", \"helium_bag\" or \"vacuum\"";
                return false;
            }
            if (mode != "ngc") out.notes.push_back("detectors.shms.ngc.mode = " + mode);
        }
    }
    if (s.contains("hgc") &&
        !gasChoice(s.at("hgc"), "detectors.shms.hgc", {"shms.hgc_gas_entrance_mirror", "shms.hgc_gas_mirror_exit"}, out,
                   err))
        return false;
    return true;
}

// "detectors.layers.<id>": {"thickness_cm": t, "radlen_cm": X0}
bool parseLayerOverride(const std::string& id, const Json& v, DetectorOptions& out, std::string& err) {
    const material::LayerTable* t = TableOfId(id);
    if (!t || t->find(id) < 0) {
        err = "detectors.layers: unknown layer id '" + id +
              "' (the ids are listed in docs/manual/markdown/user/06_spectrometers.md)";
        return false;
    }
    const std::string what = "detectors.layers." + id;
    if (!checkKeys(v, what, {"thickness_cm", "radlen_cm"}, err)) return false;
    LayerOverride L;
    L.id = id;
    std::ostringstream src;
    src << what << ":";
    if (v.contains("thickness_cm")) {
        if (!number(v.at("thickness_cm"), what + ".thickness_cm", L.thickness_cm, err)) return false;
        if (!(L.thickness_cm >= 0)) {
            err = what + ".thickness_cm: must be >= 0";
            return false;
        }
        L.set_thickness = true;
        src << " thickness " << L.thickness_cm << " cm";
    }
    if (v.contains("radlen_cm")) {
        if (!number(v.at("radlen_cm"), what + ".radlen_cm", L.radlen_cm, err)) return false;
        if (!(L.radlen_cm > 0)) {
            err = what + ".radlen_cm: must be > 0";
            return false;
        }
        L.set_radlen = true;
        src << " X0 " << L.radlen_cm << " cm";
    }
    if (!L.set_thickness && !L.set_radlen) return true;
    L.source = src.str();
    out.notes.push_back(L.source);
    out.layers.push_back(L);
    return true;
}

// "detectors": {"hms": {...}, "shms": {...}, "layers": {...}}
bool parseDetectors(const Json& d, DetectorOptions& out, std::string& err) {
    if (!checkKeys(d, "detectors", {"hms", "shms", "layers"}, err)) return false;
    if (d.contains("hms")) {
        const Json& h = d.at("hms");
        if (!checkKeys(h, "detectors.hms", {"cherenkov"}, err)) return false;
        if (h.contains("cherenkov") &&
            !gasChoice(h.at("cherenkov"), "detectors.hms.cherenkov",
                       {"hms.cherenkov_gas_entrance_mirror", "hms.cherenkov_gas_mirror_exit"}, out, err))
            return false;
    }
    if (d.contains("shms") && !parseShmsDetectors(d.at("shms"), out, err)) return false;
    if (d.contains("layers")) {
        const Json& ls = d.at("layers");
        if (!ls.is_object()) {
            err = "detectors.layers: expected an object {\"<layer id>\": {...}}";
            return false;
        }
        for (auto it = ls.begin(); it != ls.end(); ++it) {
            const std::string& id = it.key();
            if (!id.empty() && id[0] == '_') continue;
            if (!parseLayerOverride(id, it.value(), out, err)) return false;
        }
    }
    return true;
}

// "corrections": {"<key>": bool, ...}, one key per field of CompatPolicy (STYLE.R3; MSC.1c, RT2.C1 had the first
// three: ytar_truth_sign_from_arm, hms_cherenkov_gas, pass_cuts_hadron_delta)
bool parseCorrections(const Json& c, DetectorOptions& out, std::string& err) {
    if (!c.is_object()) {
        err = "corrections: expected an object";
        return false;
    }
    for (auto it = c.begin(); it != c.end(); ++it) {
        if (!it.key().empty() && it.key()[0] == '_') continue;   // comments
        if (!CompatPolicy::Find(it.key())) {
            std::string list;
            for (const CompatPolicy::Field& f : CompatPolicy::Fields()) list += std::string(list.empty() ? "" : ", ") + f.key;
            err = "corrections: unknown key '" + it.key() + "' (allowed: " + list + ")";
            return false;
        }
        bool v = true;
        if (!boolean(it.value(), "corrections." + it.key(), v, err)) return false;
        out.correction_keys.set(it.key(), v);
    }
    // The run-log lines of this section come from CorrectionsLogLines, called by SimcRun::logRunHeader when the mode
    // is known (DOCREV.3: the compat mode ignores the section and says so in one line). A second "corrections"
    // section (--settings after the input's own) adds to the same keys.
    out.corrections_given = true;
    return true;
}
}  // namespace

std::vector<std::string> CorrectionsLogLines(const DetectorOptions& d, bool fortran_compat) {
    std::vector<std::string> lines;
    if (!d.corrections_given) return lines;
    if (fortran_compat) {
        lines.push_back("the section \"corrections\" is ignored in compat mode (every correction is off)");
        return lines;
    }
    for (const std::string& k : d.correction_keys.offKeys()) lines.push_back("corrections." + k + " = false");
    return lines;
}

bool ParseDetectorOptions(const Json& root, DetectorOptions& out, std::string& err) {
    if (!root.is_object()) return true;
    if (root.contains("materials") && !parseMaterials(root.at("materials"), out, err)) return false;
    if (root.contains("detectors") && !parseDetectors(root.at("detectors"), out, err)) return false;
    if (root.contains("corrections") && !parseCorrections(root.at("corrections"), out, err)) return false;
    return true;
}

}  // namespace driver
}  // namespace simc
