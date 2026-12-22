// src/output/RootTreeSink.cpp — see include/simc/output/RootTreeSink.h.
// The "root_tree" output sink: one Float_t branch per ntuple column of the reaction's layout (NtupleLayout.cpp), one
// entry per successful event, in the TTree "h10" of <run>.root — the tree the Fortran writes through its
// make_root_tree converter, so the two files can be compared column by column. Also the parallel-loop variant:
// every worker writes a temporary file that is appended to the run's tree in worker order.
// Fortran: results_write.f:results_ntu_write (l.1-271); util/root_tree/make_root_tree.f + froot.c
// (TTree "h10", nt->Branch(tag, &float, tag) => one Float_t leaf per tag).
// Task OUT.1: the analyzer-style names of the hs*/ss* columns (output/HcanaNames.h) are added as TTree aliases (default)
// or as Double_t branches after the SIMC columns (RunSetup::tree_names); the SIMC columns, their order and their values
// are the same in every mode. The metadata (version, Fortran reference, mode, spectrometer of each side) is the
// TObjString "simc_info" (JSON text) next to the tree.
#include "simc/output/RootTreeSink.h"

#include <filesystem>
#include <stdexcept>
#include <string>
#include <system_error>

#include <TFile.h>
#include <TObjString.h>
#include <TROOT.h>
#include <TTree.h>

#include "simc/core/Registry.h"

namespace simc {

RootTreeSink::RootTreeSink() = default;
RootTreeSink::~RootTreeSink() {
    if (tfile_) tfile_->Close();
    if (worker_ && !file_.empty()) {
        std::error_code ec;
        std::filesystem::remove(file_, ec);   // (a worker that was never merged: error exit)
    }
}

void RootTreeSink::configure(const Json& config, const RunSetup&) {
    if (config.is_object()) {
        file_ = config.value("file", file_);
        tree_name_ = config.value("tree", tree_name_);
    }
}

void RootTreeSink::init(const StageContext&) {}

void RootTreeSink::beginRun(const RunSetup& setup) {
    setup_ = setup;
    const auto& cols = NtupleColumnsFor(setup);   // throws if no layout matches (rho + doing_pizero, refused at set-up)
    cols_ = &cols;                                // static table (STYLE.R12: each column carries its fill)
    if (file_.empty()) file_ = setup.run.output_dir + "/" + setup.run.name + ".root";
    tfile_.reset(TFile::Open(file_.c_str(), "RECREATE"));
    if (!tfile_ || tfile_->IsZombie()) throw std::runtime_error("RootTreeSink: cannot create " + file_);
    tree_ = new TTree(tree_name_.c_str(), tree_name_.c_str());   // froot.c: new TTree("h10","h10")
    ntu_.assign(cols.size(), 0.0);
    out_.assign(cols.size(), 0.0f);
    for (size_t i = 0; i < cols.size(); ++i) tree_->Branch(cols[i].name, &out_[i], cols[i].name);
    setupNames(cols);
    entries_ = 0;
}

// Task OUT.1: the hcana/Podd names of this run (HcanaNames.h). Alias mode: TTree aliases (stored with the tree, no
// branch); branches mode: one Double_t branch per name, after the SIMC columns, filled from the Float_t column value
// exactly as the alias expression evaluates it (EvaluateName). The worker sinks of the parallel loop do the same.
void RootTreeSink::setupNames(const std::vector<NtupleColumn>& cols) {
    names_.clear();
    name_col_.clear();
    name_val_.clear();
    if (setup_.tree_names == TreeNames::Simc) return;
    names_ = BuildOutputNaming(setup_).names;
    for (const auto& n : names_) {
        std::size_t c = cols.size();
        for (std::size_t i = 0; i < cols.size(); ++i)
            if (n.column == cols[i].name) { c = i; break; }
        if (c == cols.size()) throw std::logic_error("RootTreeSink: name " + n.name + ": no column " + n.column);
        name_col_.push_back(c);
    }
    if (setup_.tree_names == TreeNames::Alias) {
        for (const auto& n : names_) tree_->SetAlias(n.name.c_str(), n.expr.c_str());
    } else {   // Branches
        name_val_.assign(names_.size(), 0.0);
        for (std::size_t k = 0; k < names_.size(); ++k)
            tree_->Branch(names_[k].name.c_str(), &name_val_[k], (names_[k].name + "/D").c_str());
    }
}

void RootTreeSink::fillNames() {
    for (std::size_t k = 0; k < name_val_.size(); ++k) name_val_[k] = EvaluateName(names_[k], out_[name_col_[k]]);
}

void RootTreeSink::fill(const MainEvent& main, const Event& vertex, const Event& orig, const Event& recon,
                        bool success) {
    if (!success || !tree_) return;   // results_write.f:34
    FillNtupleColumns(*cols_, NtupleEventView{setup_, main, vertex, orig, recon}, ntu_);   // results_write.f:1-326
    // the ntuple is computed in double and stored as real*4, as the Fortran hbook ntuple / make_root_tree do
    for (size_t i = 0; i < ntu_.size(); ++i) out_[i] = static_cast<float>(ntu_[i]);
    fillNames();   // OUT.1 (branches mode only)
    tree_->Fill();
    ++entries_;
}

void RootTreeSink::endRun(const RunSummary&) { closeFile(); }

void RootTreeSink::closeFile() {
    if (!tfile_) return;
    tfile_->cd();
    tree_->Write();
    if (!worker_) {   // OUT.1: the run metadata (a worker's temporary file is merged and removed)
        TObjString info(OutputInfoJson(setup_).dump(2).c_str());
        info.Write("simc_info");
    }
    tfile_->Close();
    tfile_.reset();
    tree_ = nullptr;
}

// Parallel event loop (IParallelSink, driver/SimcRunParallel.cpp): a worker sink writes <file>.w<k>.tmp; the merge
// below appends its entries to the run's tree (in worker order, so the output does not depend on thread timing).
std::unique_ptr<IOutputSink> RootTreeSink::makeWorkerSink(int worker, int) const {
    ROOT::EnableThreadSafety();   // every worker fills its own TTree in its own TFile, in its own thread
    auto w = std::make_unique<RootTreeSink>();
    w->file_ = file_ + ".w" + std::to_string(worker) + ".tmp";
    w->tree_name_ = tree_name_;
    w->worker_ = true;
    return w;
}

void RootTreeSink::mergeWorkerSink(IOutputSink& sink) {
    auto& w = dynamic_cast<RootTreeSink&>(sink);
    if (!tree_) throw std::logic_error("RootTreeSink::mergeWorkerSink: the run's tree is not open");
    w.closeFile();
    {
        std::unique_ptr<TFile> f(TFile::Open(w.file_.c_str(), "READ"));
        if (!f || f->IsZombie()) throw std::runtime_error("RootTreeSink: cannot read the worker file " + w.file_);
        TTree* t = f->Get<TTree>(w.tree_name_.c_str());
        if (!t) throw std::runtime_error("RootTreeSink: no tree '" + w.tree_name_ + "' in " + w.file_);
        // the worker's columns are this tree's columns (same layout): read them straight into out_ and Fill
        const auto& cols = NtupleColumnsFor(setup_);
        for (size_t i = 0; i < cols.size(); ++i) t->SetBranchAddress(cols[i].name, &out_[i]);
        const Long64_t n = t->GetEntries();
        for (Long64_t e = 0; e < n; ++e) {
            t->GetEntry(e);
            fillNames();   // OUT.1: recomputed from the columns (same values as the worker's branches)
            tree_->Fill();
            ++entries_;
        }
        t->ResetBranchAddresses();
        f->Close();
    }
    std::error_code ec;
    std::filesystem::remove(w.file_, ec);
    w.file_.clear();
}

}  // namespace simc

SIMC_REGISTER(simc::IOutputSink, "root_tree", simc::RootTreeSink)
