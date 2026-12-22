// src/physics/kaon/KaonModel.cpp — IPhysicsModel "kaon". See include/simc/physics/kaon/KaonModel.h.
// The kaon-electroproduction cross section of SIMC as a physics-model plug-in: physics_kaon.f:peeK
// (KaonCrossSections.cpp: the factorized model and the Saghai tables, read from the data tree), including the kaon
// survival probability. The corrected mode switches on the D-043 fixes (RunSetup::corrections.kaon_*);
// --fortran-compat keeps the Fortran.
#include "simc/physics/kaon/KaonModel.h"

#include "simc/core/DataPath.h"

#include <iostream>
#include <stdexcept>

#include "simc/core/Registry.h"
#include "simc/core/RunSetup.h"
#include "simc/core/SimcParameters.h"


namespace simc {
namespace kaon {

void KaonModel::configure(const Json& config, const RunSetup&) {
    data_dir_ = simc::DataDir("kaon");
    if (config.is_object()) {
        if (config.contains("data_dir")) data_dir_ = config.at("data_dir").get<std::string>();
        if (config.contains("verbose")) verbose_ = config.at("verbose").get<bool>();
    }
}

void KaonModel::init(const StageContext& ctx) {
    const RunSetup& s = ctx.setup;
    cfg_.Mtar_struck = s.targ.Mtar_struck;
    cfg_.Mrec_struck = s.targ.Mrec_struck;
    cfg_.doing_decay = s.reaction.doing_decay;
    cfg_.hadron_arm = s.arms.p.code;
    cfg_.ctau = s.reaction.ctau;
    cfg_.spec_p_P = s.arms.p.P;
    cfg_.Mh2 = s.reaction.Mh2;
    const CompatPolicy& corr = s.corrections;
    cfg_.survival_p_kaon = corr.kaon_survival_p;             // D-043 F5
    cfg_.survival_path_fixed = corr.kaon_survival_zaero;     // D-043 F6
    cfg_.saghai.fint_value = corr.kaon_fint_value;           // D-043 F1
    cfg_.saghai.proton_grid_fixed = corr.kaon_proton_s_grid; // D-043 F3
    if (!(cfg_.Mtar_struck > 0))
        throw std::invalid_argument("kaon: targ%Mtar_struck is not set (the \"kaon\" cross section needs a kaon set-up, "
                                    "doing_kaon)");
    std::string err;
    std::vector<std::string> msgs;
    if (!tab_.load(data_dir_, corr.kaon_sigma0_records, &msgs, &err))   // D-043 F2 (saghai_sigma0.dat records)
        throw std::invalid_argument("kaon: cannot read the kaon model tables (dbase.f:624-679): " + err +
                                    " (JSON key \"data_dir\" of the physics model)");
    if (verbose_)
        for (const auto& m : msgs) std::cout << " kaon: " << m << "\n";
}

// sigcc: the side-effect-free evaluation (IPhysicsModel contract): the Fortran routine writes event fields and SAVEd
// state, so it runs on copies here. sigccMain is the complete_main call that keeps those writes.
double KaonModel::sigcc(const Event& vertex, const MainEvent& main) {
    MainEvent m = main;
    PeekState st = st_;
    double sp = survivalprob_;
    return peeK(vertex, m, sp, cfg_, tab_, st, verbose_ ? &std::cout : nullptr);
}

double KaonModel::sigccMain(const Event& vertex, MainEvent& main) {
    return peeK(vertex, main, survivalprob_, cfg_, tab_, st_, verbose_ ? &std::cout : nullptr);
}

}  // namespace kaon
}  // namespace simc

SIMC_REGISTER(simc::IPhysicsModel, "kaon", simc::kaon::KaonModel)
