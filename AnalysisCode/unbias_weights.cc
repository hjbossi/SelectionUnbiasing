// unbias_weights.cc
// =====================================================================
// Event-by-event reweighting to remove selection bias from heavy-ion
// jet samples, following the information-theoretic framework of
// Andres, Bossi, Holguin (arXiv:2501.17219).
//
// Builds:
//   c++ -std=c++17 -O2 unbias_weights.cc \
//       $(root-config --cflags --libs) \
//       $($FJI/bin/fastjet-config --cxxflags --libs) \
//       -o unbias_weights
//
// =====================================================================
// The basis vectors used to construct the moments are fully configurable
// and may mix two families in arbitrary combination:
//
//   (1) Energy-correlator (EEC) basis functions
//         g = Σ_{i<k, ΔR<E} ΔR^{-A} [ln ΔR]^B z^m ,  z = pt_i pt_k / norm²
//       and
//
//   (2) Subjet-pT moment basis functions
//         g = Σ_{subjets at radius R} (pT_subjet / norm)^n
//       i.e. Mellin moments of the subjet-pT spectrum, for one or more
//       subjet radii R and one or more powers n.
//
// The definitions, the two families, and the builder live in the
// self-contained header  basis_functions.h.  Adding a term is a one-line
// edit (or a command-line flag); adding a whole new *family* is a new
// BasisFunction subclass — the reader and optimiser below never change.
//
// Shared normalization ("bin center"):
//   Both families normalize by a common momentum scale. There is no
//   hard-coded numeric value for it anywhere in this analysis chain --
//   not even as a fallback. It is written exactly once by startBasis.C
//   (where the pT bin itself is defined) into a small TEnv resource file
//   (default "unbiasing_config.env", key "Unbiasing.BinCenter"), and read
//   back here via basis_functions.h's read_bin_center(). If that file or
//   key is missing, read_bin_center() aborts with an error instead of
//   guessing a number. --eec-norm / --subjet-norm still let you override
//   either family individually on the command line; when omitted, both
//   default to the shared bin-center value read from --config.
//
// Per-bin subjet radii + EEC term grid (also in the shared config file):
//   The same unbiasing_config.env additionally carries "Unbiasing.SubjetTermsFile"
//   (a path to a small per-bin CSV file, header "R,n": one subjet radius and
//   pT power per row) and "Unbiasing.EECTermsFile" (a path to a small per-bin
//   CSV file holding the full EEC (A,B,m,E) term grid for this bin). Both are
//   read back strictly via basis_functions.h's read_subjet_terms_csv() /
//   read_eec_terms_from_config(). An older config without SubjetTermsFile
//   falls back to its "Unbiasing.SubjetRadii" comma list, each radius paired
//   with --subjet-powers. --subjet-terms <csv> replaces the config's subjet
//   terms; --subjet-radii / --subjet-R / --subjet-powers rebuild them as
//   radii x powers. There is no CLI override for the EEC term grid -- edit
//   that bin's CSV file instead.
//
// pT-dependent EEC angular cutoffs:
//   The two EEC angular cutoffs are given as REFERENCE values and scaled
//   per pT bin by  kAngularCutRefPt / BinCenter  (= 100 / BinCenter), where
//   BinCenter is this bin's "Unbiasing.BinCenter" from --config (NOT the
//   --eec-norm override):
//     * upper cut  E      (the E column of the EEC terms CSV):
//                          E_used      = E      * 100 / BinCenter
//     * lower screen dR_min (--dR-min, default 0.001):
//                          dR_min_used = dR_min * 100 / BinCenter
//   e.g. BinCenter = 120: E = 0.1 -> 0.0833, E = 0.4 -> 0.333,
//   dR_min = 0.001 -> 0.000833. The subjet radii are NOT scaled.
//   The scaled values are what enter the fit (and the basis labels); the
//   scale factor and the scaled dR_min are recorded in the "meta" tree.
//
// Subjet input: ppjets_root.cc clusters C/A subjets at ntuple-production
// time over a radius scan R = 0.01..0.20 and stores them in branches
// "subjet_pt_R0pXX".  The subjet-moment functions consume those stored
// subjets directly.  Two reclustering engines are available (via
// subjet_basis.h) for older constituent-only ntuples, selectable through
// --subjet-source: the original dependency-free homemade Cambridge/Aachen
// loop ("recluster"), and a standalone-FastJet Cambridge/Aachen
// implementation ("fastjet"), kept side by side as a crosscheck of
// implementation (same algorithm, same radius, same massless E-scheme
// inputs).
//
// Jet-level eta/phi/mass passthrough:
//   If the input tree carries scalar "eta"/"phi"/"mass" branches for each
//   jet (array-style trees, e.g. tgenBefore: float arrays sized nJets,
//   matching "pt"; flat trees, e.g. startBasis.C's tX/tY/tRef/tBiased/...:
//   plain scalar floats -- both conventions are already used elsewhere in
//   this chain), they are forwarded as-is into this tool's own "tweights"
//   output tree (new "eta"/"phi"/"mass" branches, source jets only).
//   Nothing here recomputes them from constituents. These three branches
//   are ALL-OR-NOTHING: if any one of "eta"/"phi"/"mass" is missing from
//   the input tree, none are written to the output (no partial or
//   zero-filled branches). plot_unbias_weights.cc's jet-mass crosscheck
//   relies on the stored "mass"; its broadening/generalised-angularity
//   crosscheck relies on the stored "eta"/"phi" as the jet axis for
//   Delta R_i,jet. If these branches are absent, those two crosschecks
//   are simply skipped downstream -- there is no fallback that
//   re-derives them from constituents here or in the plotter.
//
// Numerical safeguards:
//   * dR_min screen on the EEC basis (ΔR^{−A} diverges as ΔR→0).
//   * Auto learning rate = max_step / max(|g_scaled|).
//   * Exponent clamping |λ·g| ≤ max_exp (default 10).
//
// Workflow:
//   (A) ppjets_root.cc  -> tgenBefore ntuple (constituents + subjet_pt_R0pXX)
//   (B) startBasis.C    -> one file with the biased/reference trees, now
//                          carrying the forwarded subjet_pt_R0pXX branches,
//                          and also writes the shared TEnv config file
//                          (bin center + pT window + subjet radii + EEC
//                          terms file path) used below.
//   (C) unbias_weights.cc reads that single file, e.g.
//         ./unbias_weights --input startBasis_output.root --tree tBiased --target-tree tRef ...
//       (--target-input defaults to --input, so one file suffices).
//
// Key flags (see full list in main):
//   --config      <file>              shared TEnv config file (default "unbiasing_config.env")
//   --basis-eec   {off,on}            enable the EEC family
//   --eec-norm    <val>               z normalisation (default: bin center from --config)
//   --subjet-norm <val>               subjet-pT normalisation (default: bin center from --config)
//   --subjet-terms  <csv>             subjet (R,n) terms, header "R,n" (default: --config's Unbiasing.SubjetTermsFile)
//   --subjet-radii  "0.1,0.05"        subjet radii for the moment family, each with --subjet-powers
//   --subjet-powers "1,2,...,12"      powers n for the moment family (default 1..12)
//   --subjet-R    <R>                 single-radius shortcut (default 0.1)
//   --subjet-source {auto,precomputed,recluster,fastjet}   how to obtain subjets (default: fastjet)
//   --dR-min      <val>               EEC small-angle screen, REFERENCE value
//                                     (default 1e-3; scaled by 100/BinCenter)
//
// Fit length / convergence:
//   --max-iter    <N|auto>            fixed number of Adam iterations (default 20), or
//                                     "auto": run until converged:
//   --converge-accuracy <a>           auto: stop once every moment matches its target to a
//                                     (relative, max over moments = mx_rel) (default 5e-3)
//   --converge-rtol   <r>             auto: a window counts as stalled if the best loss
//                                     improved by less than r (relative) (default 1e-3)
//   --converge-window <W>             auto: window length in iterations (default 100)
//   --converge-decays <n>             auto: on a stall, return to the best point and halve
//                                     the learning rate; stop at the n+1-th stall (default 3)
//   --max-iter-cap    <N>             auto: hard upper limit on iterations (default 5000)
// The meta tree records n_iter and converged (1/0).
//
// The default basis has no per-run override flags for the EEC term grid --
// it always comes from this bin's --config Unbiasing.EECTermsFile CSV. The
// default subjet-moment basis (absent any --subjet-* flag) is this bin's
// --config Unbiasing.SubjetTermsFile CSV (or, for an older config, its
// Unbiasing.SubjetRadii, each paired with --subjet-powers, default n = 1..12).
// =====================================================================

#include <TFile.h>
#include <TTree.h>

#include "basis_functions.h"   // configurable multi-family basis framework + read_bin_center() / read_subjet_radii() / read_eec_terms_from_config()
#include "subjet_basis.h"      // recluster_ca_subjet_pts / recluster_fastjet_subjet_pts (reclustering engines)

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#define MAXJ 100  // matches the fixed jet-array size written by ppjets_root.cc

// Reference jet pT (GeV) for the pT-dependent EEC angular cutoffs: the E
// column of the EEC terms CSV and --dR-min are the cutoffs at this pT, and
// each bin uses  cut * kAngularCutRefPt / BinCenter  (see top-of-file note).
static const double kAngularCutRefPt = 100.0;

static void die(const std::string &msg) {
    std::cerr << "error: " << msg << std::endl;
    std::exit(1);
}

static std::string get_arg(int argc, char *argv[],
                           const std::string &flag,
                           const std::string &def = "") {
    for (int i = 1; i < argc; ++i)
        if (std::string(argv[i]) == flag && i + 1 < argc)
            return argv[i + 1];
    return def;
}

// True if `flag` appears anywhere on the command line.  Used to decide whether
// the user is overriding the header BasisConfig for the subjet-moment family.
static bool has_arg(int argc, char *argv[], const std::string &flag) {
    for (int i = 1; i < argc; ++i)
        if (std::string(argv[i]) == flag) return true;
    return false;
}

// Parse a comma-separated list of numbers, e.g. "3,4,5" or "0.1, 0.05".
static std::vector<double> parse_doubles(const std::string &s) {
    std::vector<double> out;
    std::stringstream ss(s);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
        const size_t a = tok.find_first_not_of(" \t");
        if (a == std::string::npos) continue;
        const size_t b = tok.find_last_not_of(" \t");
        out.push_back(std::stod(tok.substr(a, b - a + 1)));
    }
    return out;
}

// Join a list of numbers into a comma-separated string -- the inverse of
// parse_doubles().  Used so --subjet-radii's own default (when the flag
// isn't passed) resolves to this bin's --config Unbiasing.SubjetRadii
// rather than a hard-coded literal.
static std::string join_doubles(const std::vector<double> &v, char sep) {
    std::ostringstream oss;
    for (size_t i = 0; i < v.size(); ++i) {
        if (i) oss << sep;
        oss << v[i];
    }
    return oss.str();
}

// =====================================================================
// Per-tree input plan
// =====================================================================
// For each stored subjet radius the basis needs, decide (per tree) whether
// to read the precomputed branch or to recluster from constituents, honouring
// --subjet-source.  Also records whether constituents must be loaded at all
// (either because an EEC term needs them, or because a radius is reclustered).
struct RadiusPlan {
    std::map<int, bool> precomputed;      // rtag -> true=precomputed / false=recluster
    bool                need_constituents = false;
};

static RadiusPlan plan_tree_inputs(TTree *t,
                                   const BasisInputs &req,
                                   const std::string &source_mode,
                                   const std::string &label) {
    RadiusPlan plan;
    plan.need_constituents = req.constituents;

    // Human-readable description of the reclustering engine used when a
    // radius is not read from the precomputed branch (source_mode ==
    // "recluster" or "fastjet", or "auto" falling back for a missing branch).
    const std::string engine_label = (source_mode == "fastjet")
        ? "recluster (fastjet) from const_pt/eta/phi"
        : "recluster (homemade C/A) from const_pt/eta/phi";

    for (const int rtag : req.subjet_rtags) {
        const double R  = radius_from_tag(rtag);
        const std::string bn = subjet_branch_name("pt", R);
        const bool have = (t->GetBranch(bn.c_str()) != nullptr);

        bool precomp;
        if (source_mode == "precomputed") {
            if (!have)
                die(label + ": --subjet-source precomputed but branch '" + bn +
                    "' was not found");
            precomp = true;
        } else if (source_mode == "recluster" || source_mode == "fastjet") {
            precomp = false;
        } else {  // auto
            precomp = have;
        }
        plan.precomputed[rtag] = precomp;
        if (!precomp) plan.need_constituents = true;

        std::cout << "  [" << label << "] subjet R=" << std::setprecision(2)
                  << std::fixed << R << std::setprecision(6)
                  << " -> " << (precomp ? ("precomputed '" + bn + "'")
                                        : engine_label)
                  << std::endl;
    }
    if (req.constituents)
        std::cout << "  [" << label << "] EEC terms read const_pt/eta/phi" << std::endl;

    if (plan.need_constituents &&
        !(t->GetBranch("const_pt") && t->GetBranch("const_eta") &&
          t->GetBranch("const_phi")))
        die(label + ": constituents required (EEC and/or reclustering) but "
            "const_pt/const_eta/const_phi branches are missing");

    return plan;
}

// =====================================================================
// Generic per-jet reader (shared by the target and source passes)
// =====================================================================
// Iterates every selected jet of `t`, assembles a JetData (constituents +
// stored/reclustered subjets for the required radii), and invokes
//   cb(const JetData& jd, double pt, double weight, int source,
//      double jet_eta, double jet_phi, double jet_mass, bool has_jet_kin)
// exactly once per selected jet.  jet_eta/jet_phi/jet_mass are forwarded
// from the input tree's own "eta"/"phi"/"mass" branches when ALL THREE are
// present (has_jet_kin == true); otherwise they are passed as 0.0 and
// has_jet_kin is false, so callers never mistake an absent value for a
// real one. Handles both "array" trees (nJets + arrays, e.g. tgenBefore
// from ppjets_root.cc) and "flat" one-jet-per-entry trees (e.g. the toy
// tX/tY/tRef/tBiased trees from startBasis.C).  This single helper
// replaces the four near-identical read blocks an earlier version carried.
template <class JetFn>
static void read_tree_jets(TTree *t,
                           const std::string &n_branch,
                           const std::string &pt_branch,
                           const std::string &wt_branch,
                           double pt_min, double pt_max,
                           const BasisInputs &req,
                           const RadiusPlan &plan,
                           double dR_min,
                           const std::string &recluster_engine,
                           const BasisOptions &bopt,
                           JetFn &&cb) {
    const bool array_style = (t->GetBranch(n_branch.c_str()) != nullptr);
    const bool has_source  = (t->GetBranch("source") != nullptr);
    const bool need_const  = plan.need_constituents;
    const bool use_fastjet_engine = (recluster_engine == "fastjet");

    // Jet-level kinematics beyond pT -- see top-of-file "Jet-level
    // eta/phi/mass passthrough" note. All-or-nothing: has_jet_kin is only
    // true if every one of the three branches exists.
    const bool has_eta  = (t->GetBranch("eta")  != nullptr);
    const bool has_phi  = (t->GetBranch("phi")  != nullptr);
    const bool has_mass = (t->GetBranch("mass") != nullptr);
    const bool has_jet_kin = has_eta && has_phi && has_mass;

    // Scratch storage for reclustered subjet lists (kept alive across the cb
    // call; JetData holds pointers into it).
    std::map<int, std::vector<double>> recl;

    // ---- assemble one jet's JetData and dispatch --------------------
    // `get_precomp(rtag)` returns the precomputed subjet-pT list for this jet
    // (or nullptr if unavailable); constituent lists are passed explicitly.
    auto emit = [&](double jetpt, double weight, int source,
                    double jeta, double jphi, double jmass,
                    const std::vector<double> *cpt,
                    const std::vector<double> *ceta,
                    const std::vector<double> *cphi,
                    const std::function<const std::vector<double> *(int)> &get_precomp) {
        JetData jd;
        jd.pt = jetpt;
        if (need_const) { jd.const_pt = cpt; jd.const_eta = ceta; jd.const_phi = cphi; }

        bool ok = true;
        for (const auto &kv : plan.precomputed) {
            const int  rtag    = kv.first;
            const bool precomp = kv.second;
            if (precomp) {
                const std::vector<double> *sp = get_precomp(rtag);
                if (!sp) { ok = false; break; }          // aligned entry missing
                jd.subjet_pt[rtag] = sp;
            } else {
                if (!cpt || !ceta || !cphi) { ok = false; break; }
                // R_sub * 100/pT_jet with SubjetRadiusScale = jetpt (FastJet only,
                // checked in main); the term stays keyed by the CSV radius.
                const double Rsub = radius_from_tag(rtag) *
                    ((bopt.subjet_radius_jetpt && jetpt > 0.0) ? kAngularCutRefPt / jetpt : 1.0);
                recl[rtag] = use_fastjet_engine
                    ? recluster_fastjet_subjet_pts(*cpt, *ceta, *cphi, Rsub, bopt.subjet_antikt)
                    : recluster_ca_subjet_pts(*cpt, *ceta, *cphi, Rsub);
                jd.subjet_pt[rtag] = &recl[rtag];
            }
        }
        if (!ok) return;

        if (req.constituents) build_constituent_pairs(jd, dR_min);
        cb(static_cast<const JetData &>(jd), jetpt, weight, source,
           jeta, jphi, jmass, has_jet_kin);
    };

    const Long64_t ne = t->GetEntries();

    if (array_style) {
        int   nJ = 0;
        float pt[MAXJ] = {0};
        float jeta_a[MAXJ] = {0};
        float jphi_a[MAXJ] = {0};
        float jmass_a[MAXJ] = {0};
        float wt = 1.0f;
        int   src = -1;
        std::vector<std::vector<double>> *cp = nullptr, *ce = nullptr, *cf = nullptr;
        std::map<int, std::vector<std::vector<double>> *> sjb;  // precomputed subjet branches

        t->SetBranchAddress(n_branch.c_str(), &nJ);
        t->SetBranchAddress(pt_branch.c_str(), pt);
        t->SetBranchAddress(wt_branch.c_str(), &wt);
        if (has_source) t->SetBranchAddress("source", &src);
        if (has_eta)  t->SetBranchAddress("eta",  jeta_a);
        if (has_phi)  t->SetBranchAddress("phi",  jphi_a);
        if (has_mass) t->SetBranchAddress("mass", jmass_a);
        if (need_const) {
            t->SetBranchAddress("const_pt",  &cp);
            t->SetBranchAddress("const_eta", &ce);
            t->SetBranchAddress("const_phi", &cf);
        }
        for (const auto &kv : plan.precomputed)
            if (kv.second) {
                sjb[kv.first] = nullptr;
                t->SetBranchAddress(subjet_branch_name("pt", radius_from_tag(kv.first)).c_str(),
                                    &sjb[kv.first]);
            }

        for (Long64_t ev = 0; ev < ne; ++ev) {
            t->GetEntry(ev);
            const int nJc = std::min(nJ, MAXJ);
            for (int j = 0; j < nJc; ++j) {
                const double x = pt[j];
                if (x < pt_min || x > pt_max) continue;

                const std::vector<double> *cpt = nullptr, *ceta = nullptr, *cphi = nullptr;
                if (need_const) {
                    if (!cp || !ce || !cf) die("missing constituent branches");
                    if (j >= (int)cp->size() || j >= (int)ce->size() || j >= (int)cf->size())
                        continue;
                    cpt = &cp->at(j); ceta = &ce->at(j); cphi = &cf->at(j);
                }
                emit(x, (double)wt, src,
                     has_eta  ? (double)jeta_a[j]  : 0.0,
                     has_phi  ? (double)jphi_a[j]  : 0.0,
                     has_mass ? (double)jmass_a[j] : 0.0,
                     cpt, ceta, cphi,
                     [&](int rtag) -> const std::vector<double> * {
                         auto it = sjb.find(rtag);
                         if (it == sjb.end() || !it->second ||
                             j >= (int)it->second->size())
                             return nullptr;
                         return &it->second->at(j);
                     });
            }
        }
    } else {
        float pv = 0.0f;
        float jeta_s = 0.0f, jphi_s = 0.0f, jmass_s = 0.0f;
        float wt = 1.0f;
        int   src = -1;
        std::vector<double> *cp = nullptr, *ce = nullptr, *cf = nullptr;
        std::map<int, std::vector<double> *> sjb;

        t->SetBranchAddress(pt_branch.c_str(), &pv);
        t->SetBranchAddress(wt_branch.c_str(), &wt);
        if (has_source) t->SetBranchAddress("source", &src);
        if (has_eta)  t->SetBranchAddress("eta",  &jeta_s);
        if (has_phi)  t->SetBranchAddress("phi",  &jphi_s);
        if (has_mass) t->SetBranchAddress("mass", &jmass_s);
        if (need_const) {
            t->SetBranchAddress("const_pt",  &cp);
            t->SetBranchAddress("const_eta", &ce);
            t->SetBranchAddress("const_phi", &cf);
        }
        for (const auto &kv : plan.precomputed)
            if (kv.second) {
                sjb[kv.first] = nullptr;
                t->SetBranchAddress(subjet_branch_name("pt", radius_from_tag(kv.first)).c_str(),
                                    &sjb[kv.first]);
            }

        for (Long64_t ev = 0; ev < ne; ++ev) {
            t->GetEntry(ev);
            const double x = pv;
            if (x < pt_min || x > pt_max) continue;
            emit(x, (double)wt, src,
                 has_eta  ? (double)jeta_s  : 0.0,
                 has_phi  ? (double)jphi_s  : 0.0,
                 has_mass ? (double)jmass_s : 0.0,
                 cp, ce, cf,
                 [&](int rtag) -> const std::vector<double> * {
                     auto it = sjb.find(rtag);
                     return (it == sjb.end()) ? nullptr : it->second;
                 });
        }
    }
}

// =====================================================================
// Print dot-product distribution diagnostics
// =====================================================================
static void print_dot_diagnostics(
        const std::vector<double> &lambda,
        const std::vector<std::vector<double>> &gvals,
        int nphys, size_t N)
{
    std::vector<double> dots(N);
    for (size_t i = 0; i < N; ++i) {
        double dot = 0.0;
        for (int j = 0; j < nphys; ++j)
            dot += lambda[j] * gvals[i][j];
        dots[i] = dot;
    }
    std::sort(dots.begin(), dots.end());
    auto pct = [&](double p) -> double {
        size_t idx = std::min((size_t)(p * N), N - 1);
        return dots[idx];
    };
    std::cout << "  dot lam*g distribution:"
              << "  min=" << dots.front()
              << "  p1=" << pct(0.01)
              << "  p10=" << pct(0.10)
              << "  p50=" << pct(0.50)
              << "  p90=" << pct(0.90)
              << "  p99=" << pct(0.99)
              << "  max=" << dots.back()
              << std::endl;
}

// =====================================================================
// Print per-component gradient diagnostics
// =====================================================================
static void print_gradient_diagnostics(
        const std::vector<double> &grad,
        const std::vector<double> &sj,
        const std::vector<double> &basis_scale,
        int nphys)
{
    // Physical gradient, and the residual driver s_j behind each component.
    std::cout << "  gradient (physical dL/dlam_real):" << std::endl;
    double gnorm2 = 0.0;
    for (int k = 0; k < nphys; ++k) {
        const double gp = grad[k] * basis_scale[k];
        gnorm2 += gp * gp;
        std::cout << "    grad[" << k << "] = " << std::scientific << gp
                  << "   (s[" << k << "]=" << sj[k] << ")"
                  << std::fixed << std::endl;
    }
    std::cout << "  |grad| = " << std::scientific << std::sqrt(gnorm2)
              << std::fixed << std::endl;
}

// =====================================================================
// Print the covariance matrix conditioning
// =====================================================================
static void print_covariance_diagnostics(
        const std::vector<std::vector<double>> &GG,
        const std::vector<double> &d,
        double S, int nphys)
{
    std::cout << "  Covariance diag (Cov[j,j]) and off-diag correlations:"
              << std::endl;
    // Cov uses the full d (weighted avg over all jets) and GG from the
    // unclamped jets.
    std::vector<std::vector<double>> Cov(nphys, std::vector<double>(nphys, 0.0));
    for (int j = 0; j < nphys; ++j)
        for (int k = j; k < nphys; ++k) {
            Cov[j][k] = GG[j][k] / S - d[j] * d[k];
            Cov[k][j] = Cov[j][k];
        }

    // Print diagonal (variance).
    for (int j = 0; j < nphys; ++j)
        std::cout << "    Cov[" << j << "," << j << "] = "
                  << std::scientific << Cov[j][j] << std::fixed << std::endl;

    // Print correlation matrix.
    std::cout << "  Correlation matrix:" << std::endl;
    for (int j = 0; j < nphys; ++j) {
        std::cout << "    [" << j << "]:";
        for (int k = 0; k < nphys; ++k) {
            double denom = std::sqrt(std::fabs(Cov[j][j] * Cov[k][k]));
            double corr = (denom > 1e-30) ? Cov[j][k] / denom : 0.0;
            std::cout << " " << std::setw(7) << std::setprecision(3)
                      << std::fixed << corr;
        }
        std::cout << std::setprecision(6) << std::endl;
    }
}

// =====================================================================
// MAIN
// =====================================================================

int main(int argc, char *argv[]) {

    // ---- Command-line arguments ----
    const std::string input        = get_arg(argc, argv, "--input");
    const std::string tree_name    = get_arg(argc, argv, "--tree",          "tgenBefore");
    const std::string tgt_tree_n   = get_arg(argc, argv, "--target-tree",   tree_name);
    const std::string n_branch     = get_arg(argc, argv, "--n-branch",      "nJets");
    const std::string pt_branch    = get_arg(argc, argv, "--pt-branch",     "pt");
    const std::string wt_branch    = get_arg(argc, argv, "--weight-branch", "weight");
    // Source and target may live in one file (the startBasis.C output): if
    // --target-input is omitted it defaults to --input, so a single file with
    // --tree tBiased --target-tree tRef is enough.
    const std::string target_input = get_arg(argc, argv, "--target-input", input);
    const std::string out_name     = get_arg(argc, argv, "--out",           "unbias_weights.root");
    const std::string run_mode     = get_arg(argc, argv, "--mode",          "run");
    const std::string scale_mode   = get_arg(argc, argv, "--scale-basis",   "target");
    const std::string lr_spec      = get_arg(argc, argv, "--adam-lr",       "auto");
    const std::string subjet_source = get_arg(argc, argv, "--subjet-source", "fastjet");

    // ---- Shared per-bin config (written by startBasis.C) ----
    // This single TEnv file is the one place that defines the momentum scale
    // ("bin center"), the subjet radii, and the EEC term grid used to build
    // the basis below. --eec-norm and --subjet-norm can still override the
    // norms individually; --subjet-radii/--subjet-R/--subjet-powers can
    // still override the subjet radii/powers. There is no CLI override for
    // the EEC term grid, and no hard-coded fallback for any of these: if the
    // config file (or any of the keys it must have) is missing, the
    // corresponding read_*() call below aborts rather than guessing.
    const std::string config_file = get_arg(argc, argv, "--config", "unbiasing_config.env");
    const double bin_center = read_bin_center(config_file);
    std::cout << "Bin-center config: '" << config_file << "'  BinCenter=" << bin_center
              << std::endl;
    if (!(bin_center > 0.0))
        die("Unbiasing.BinCenter in '" + config_file + "' must be positive "
            "(it sets both the momentum norm and the angular-cutoff scaling)");

    // ---- Basis options (Unbiasing.EECPairs, EECLogArg, SubjetAlgorithm,
    // SubjetRadiusScale; see read_basis_options() in basis_functions.h) ----
    const BasisOptions bopt = read_basis_options(config_file);
    std::cout << "Basis options: EEC pairs " << (bopt.eec_pairs_twice ? "k!=l (twice)" : "i<k (once)")
              << ", EEC log " << (bopt.eec_log_jetpt ? "ln(dR pT_jet/100)" : "ln dR")
              << ", subjets " << (bopt.subjet_antikt ? "anti-kT" : "C/A")
              << ", subjet R " << (bopt.subjet_radius_jetpt ? "x 100/pT_jet" : "not scaled") << std::endl;

    // ---- pT-dependent EEC angular-cutoff scale ----
    // Both EEC angular cutoffs (the CSV's upper cut E and the --dR-min
    // lower screen) are reference values at kAngularCutRefPt; this bin uses
    // cut * kAngularCutRefPt / BinCenter. Always this bin's config-file
    // BinCenter -- an --eec-norm override does NOT change this scale.
    // Subjet radii are NOT scaled.
    const double angular_cut_scale = kAngularCutRefPt / bin_center;
    std::cout << "EEC angular-cutoff scale = " << kAngularCutRefPt << " / "
              << bin_center << " = " << angular_cut_scale << std::endl;

    // Subjet terms (R, n): from --subjet-terms <csv> if given, else from this
    // bin's config-file CSV (Unbiasing.SubjetTermsFile). An older config with
    // only Unbiasing.SubjetRadii gives the radii, each paired with
    // --subjet-powers (below). Subjet radii are not scaled.
    const std::string subjet_terms_file = has_arg(argc, argv, "--subjet-terms")
        ? get_arg(argc, argv, "--subjet-terms")
        : subjet_terms_file_from_config(config_file);
    std::vector<SubjetMomentSpec> config_subjet_moments;
    std::vector<double> config_subjet_radii;
    if (!subjet_terms_file.empty()) {
        config_subjet_moments = read_subjet_terms_csv(subjet_terms_file);
        for (const SubjetMomentSpec &sm : config_subjet_moments) config_subjet_radii.push_back(sm.R);
        std::cout << "Subjet terms from '" << subjet_terms_file << "':" << std::endl;
        for (const SubjetMomentSpec &sm : config_subjet_moments) {
            std::cout << "  R=" << sm.R << "  n =";
            for (double n : sm.powers) std::cout << " " << n;
            std::cout << std::endl;
        }
    } else {
        config_subjet_radii = read_subjet_radii(config_file);
        std::cout << "Config has no Unbiasing.SubjetTermsFile; subjet radii from Unbiasing.SubjetRadii:";
        for (double R : config_subjet_radii) std::cout << " " << R;
        std::cout << "  (each with --subjet-powers)" << std::endl;
    }

    // EEC term grid: read the reference E values from the CSV, then scale
    // each term's upper cut E for this bin.
    std::vector<EECTermSpec> config_eec_terms = read_eec_terms_from_config(config_file);
    std::cout << "Config EEC terms: " << config_eec_terms.size() << " term(s) read" << std::endl;
    std::cout << "  E (reference, from CSV) -> E (used, x " << angular_cut_scale << "):" << std::endl;
    for (EECTermSpec &t : config_eec_terms) {
        const double E_ref = t.E;
        t.E = E_ref * angular_cut_scale;
        std::cout << "    A=" << t.A << " B=" << t.B << " m=" << t.m
                  << "  E: " << E_ref << " -> " << t.E << std::endl;
    }

    // ---- Basis configuration flags (VERSION 6) ----
    const std::string basis_eec_s  = get_arg(argc, argv, "--basis-eec",     "on");
    // --subjet-radii's own default (used only if the flag itself is not
    // passed) is this bin's config-file radii, not a hard-coded literal --
    // so a run that only passes e.g. --subjet-powers still keeps this bin's
    // configured radii rather than silently reverting to some other bin's.
    const std::string subjet_radii_s  = get_arg(argc, argv, "--subjet-radii",
                                                 join_doubles(config_subjet_radii, ','));
    const std::string subjet_powers_s = get_arg(argc, argv, "--subjet-powers", "1,2,3,4,5,6,7,8,9,10,11,12");

    const double pt_min  = std::stod(get_arg(argc, argv, "--pt-min", "0.0"));
    const double pt_max  = std::stod(get_arg(argc, argv, "--pt-max", "1e9"));
    // --dR-min is the REFERENCE small-angle screen (at kAngularCutRefPt);
    // the value actually applied to the constituent pairs is scaled for
    // this bin exactly like E above.
    const double dR_min_ref = std::stod(get_arg(argc, argv, "--dR-min", "0.001"));
    const double dR_min     = dR_min_ref * angular_cut_scale;
    std::cout << "EEC dR_min: " << dR_min_ref << " (reference) -> " << dR_min
              << " (used)" << std::endl;
    const double subjet_R = std::stod(get_arg(argc, argv, "--subjet-R", "0.1"));
    // --eec-norm / --subjet-norm default to the shared bin-center value read
    // above; pass either flag explicitly to override just that one family.
    // get_arg's own default value is never actually used here -- has_arg()
    // already guarantees the flag is present before get_arg() is called for
    // it -- so there is no literal number hiding in this default either.
    const double eec_norm    = has_arg(argc, argv, "--eec-norm")
                                    ? std::stod(get_arg(argc, argv, "--eec-norm"))
                                    : bin_center;
    const double subjet_norm = has_arg(argc, argv, "--subjet-norm")
                                    ? std::stod(get_arg(argc, argv, "--subjet-norm"))
                                    : bin_center;

    // --max-iter N: fixed number of iterations.  --max-iter auto: adaptive -- stop once every
    // moment matches its target to --converge-accuracy (relative), or once the best loss
    // improves by less than --converge-rtol over --converge-window iterations after
    // --converge-decays learning-rate halvings (see the Adam loop), or at --max-iter-cap.
    const std::string max_iter_spec = get_arg(argc, argv, "--max-iter",       "20"); // likely need to make this higher
    const bool   adaptive        = (max_iter_spec == "auto");
    const int    max_iter        = adaptive ? std::stoi(get_arg(argc, argv, "--max-iter-cap", "5000"))
                                            : std::stoi(max_iter_spec);
    const double conv_acc        = std::stod(get_arg(argc, argv, "--converge-accuracy", "5e-3"));
    const double conv_rtol       = std::stod(get_arg(argc, argv, "--converge-rtol",   "1e-3"));
    const int    conv_window     = std::stoi(get_arg(argc, argv, "--converge-window", "100"));
    const int    conv_decays     = std::stoi(get_arg(argc, argv, "--converge-decays", "3"));
    const double loss_tol        = std::stod(get_arg(argc, argv, "--loss-tol",       "1e-10"));
    const double tol             = std::stod(get_arg(argc, argv, "--tol",            "1e-6"));
    const double adam_beta1      = std::stod(get_arg(argc, argv, "--adam-beta1",     "0.9"));
    const double adam_beta2      = std::stod(get_arg(argc, argv, "--adam-beta2",     "0.999"));
    const double adam_eps        = std::stod(get_arg(argc, argv, "--adam-eps",       "1e-8"));
    const int    print_interval  = std::stoi(get_arg(argc, argv, "--print-interval", "1000"));
    const int    debug_steps     = std::stoi(get_arg(argc, argv, "--debug-steps",    "50"));
    const double max_exp         = std::stod(get_arg(argc, argv, "--max-exp",        "10.0"));
    const double max_step_target = std::stod(get_arg(argc, argv, "--max-step-target","0.01"));
    const int    patience        = std::stoi(get_arg(argc, argv, "--patience",       "5000"));
    const double lr_decay        = std::stod(get_arg(argc, argv, "--lr-decay",       "0.5"));
    const double lr_min_val      = std::stod(get_arg(argc, argv, "--lr-min",         "1e-12"));

    if (input.empty())        die("--input is required");
    if (run_mode != "run" && run_mode != "debug") die("--mode must be 'run' or 'debug'");
    if (subjet_source != "auto" && subjet_source != "precomputed" &&
        subjet_source != "recluster" && subjet_source != "fastjet")
        die("--subjet-source must be 'auto', 'precomputed', 'recluster', or 'fastjet'");

    // =================================================================
    // Build the (configurable) basis.
    // -----------------------------------------------------------------
    // Start from this bin's config-file values (subjet radii, EEC term
    // grid), then apply the command-line overrides below (subjet radii only
    // -- there is no CLI override for the EEC term grid). To hard-code a
    // bespoke basis for local testing, edit BasisConfig's compiled defaults
    // in basis_functions.h instead -- but note that, unlike before, those
    // compiled defaults are never actually reached in a normal run, since
    // both cfg.eec_terms and cfg.subjet_moments are unconditionally
    // overwritten below from this bin's config file.
    // =================================================================
    BasisConfig cfg;
    cfg.use_eec     = (basis_eec_s == "on" || basis_eec_s == "1" || basis_eec_s == "true");
    cfg.eec_norm    = eec_norm;
    cfg.subjet_norm = subjet_norm;
    cfg.eec_dR_min  = dR_min;   // already scaled for this bin
    cfg.eec_pair_factor = bopt.eec_pairs_twice ? 2.0 : 1.0;
    cfg.eec_log_jetpt   = bopt.eec_log_jetpt;
    if ((bopt.subjet_antikt || bopt.subjet_radius_jetpt) && subjet_source != "fastjet")
        die("Unbiasing.SubjetAlgorithm = antikt / SubjetRadiusScale = jetpt need --subjet-source fastjet");

    // EEC term grid: always this bin's config-file CSV (Unbiasing.EECTermsFile),
    // with each E already scaled by angular_cut_scale above.
    // No CLI override -- edit that bin's CSV file instead.
    cfg.eec_terms = config_eec_terms;

    // Subjet-moment family: this bin's subjet terms CSV (see above), or, for an
    // older config, its radii each paired with the same power list
    // (--subjet-powers, or its own default if not given).
    const std::vector<double> default_powers = subjet_powers_s.empty()
        ? std::vector<double>{ 3, 4, 5, 6, 7, 8, 9, 10 }
        : parse_doubles(subjet_powers_s);
    const bool subjet_cli = has_arg(argc, argv, "--subjet-radii") ||
                            has_arg(argc, argv, "--subjet-powers") ||
                            has_arg(argc, argv, "--subjet-R");
    if (subjet_cli && has_arg(argc, argv, "--subjet-terms"))
        die("--subjet-terms cannot be combined with --subjet-radii / --subjet-powers / --subjet-R");
    cfg.subjet_moments.clear();
    if (!config_subjet_moments.empty()) {
        cfg.subjet_moments = config_subjet_moments;
    } else {
        for (const double R : config_subjet_radii)
            cfg.subjet_moments.push_back({ R, default_powers });
    }

    // >>> CLI override of the subjet-moment family (radii × powers) <<<
    // Only rebuild the subjet-moment list from the command line when the user
    // actually passes one of the subjet flags.  If none are given, the
    // config-file terms above are authoritative.
    if (subjet_cli) {
        std::vector<double> radii = subjet_radii_s.empty()
            ? std::vector<double>{ subjet_R }
            : parse_doubles(subjet_radii_s);
        cfg.subjet_moments.clear();
        for (const double R : radii) {
            if (R <= 0.0) die("--subjet-radii entries must be positive");
            cfg.subjet_moments.push_back({ R, default_powers });
        }
    }
    // >>> end CLI override <<<

    Basis basis = build_basis(cfg);
    const int nphys = (int)basis.size();
    if (nphys == 0) die("empty basis: enable EEC and/or subjet moments");

    const BasisInputs req = basis_inputs(basis);

    // Primary subjet radius (smallest requested) — used for the metadata
    // and for the optional per-jet subjet_pt output branch.
    const bool   have_subjets = !req.subjet_rtags.empty();
    const double primary_R    = have_subjets ? radius_from_tag(*req.subjet_rtags.begin()) : 0.0;

    std::cout << "=== Basis functions (" << nphys << ") ===" << std::endl;
    for (int j = 0; j < nphys; ++j)
        std::cout << "  [" << j << "] " << basis[j]->label() << std::endl;
    std::cout << "  [N] normalisation (analytic)" << std::endl;
    std::cout << "  signature = " << basis_signature(cfg) << std::endl;
    std::cout << "  EEC family: " << (cfg.use_eec ? "on" : "off")
              << " (norm=" << cfg.eec_norm << ", dR_min=" << cfg.eec_dR_min
              << ", angular_cut_scale=" << angular_cut_scale << ")" << std::endl;
    std::cout << "  subjet-moment norm = " << cfg.subjet_norm
              << "  (bin_center=" << bin_center << ")" << std::endl;
    std::cout << "  --subjet-source = " << subjet_source << std::endl << std::endl;

    // ---- Read TARGET sample ----
    std::vector<double> c(nphys, 0.0);
    double tgt_sumW = 0.0;
    size_t tgt_njets = 0;
    // Per-jet target basis values (physical), buffered so the output can carry
    // them for the plotting macro (basis-vector closure plots).
    std::vector<std::vector<double>> tgt_g;
    std::vector<double> tgt_w, tgt_pt;
    {
        TFile tf(target_input.c_str(), "READ");
        if (tf.IsZombie()) die("failed to open target file: " + target_input);
        TTree *tt = dynamic_cast<TTree*>(tf.Get(tgt_tree_n.c_str()));
        if (!tt) die("failed to find target tree: " + tgt_tree_n);

        const RadiusPlan tplan = plan_tree_inputs(tt, req, subjet_source, "target");
        read_tree_jets(tt, n_branch, pt_branch, wt_branch, pt_min, pt_max,
                       req, tplan, dR_min, subjet_source, bopt,
                       [&](const JetData &jd, double x, double w, int /*src*/,
                           double /*jeta*/, double /*jphi*/, double /*jmass*/,
                           bool /*has_jet_kin*/) {
                           const std::vector<double> gv = evaluate_basis(basis, jd);
                           tgt_sumW += w; ++tgt_njets;
                           for (int b = 0; b < nphys; ++b) c[b] += w * gv[b];
                           tgt_g.push_back(gv); tgt_w.push_back(w); tgt_pt.push_back(x);
                       });
        tf.Close();
    }
    if (tgt_sumW <= 0.0) die("target has non-positive weight sum");
    for (int j = 0; j < nphys; ++j) c[j] /= tgt_sumW;

    std::cout << "Target: " << tgt_njets << " jets, sum_w = " << tgt_sumW << std::endl;
    std::cout << "Target moments c[j] (weighted avg, before scaling):" << std::endl;
    for (int j = 0; j < nphys; ++j)
        std::cout << "  c[" << j << "] = " << c[j] << std::endl;
    std::cout << std::endl;

    // ---- Read SOURCE sample ----
    TFile in_file(input.c_str(), "READ");
    if (in_file.IsZombie()) die("failed to open: " + input);
    TTree *tree = dynamic_cast<TTree*>(in_file.Get(tree_name.c_str()));
    if (!tree) die("failed to find tree: " + tree_name);

    // Jet-level eta/phi/mass passthrough for this source tree -- see
    // top-of-file note. All-or-nothing.
    const bool has_jet_kin_src = (tree->GetBranch("eta")  != nullptr &&
                                  tree->GetBranch("phi")  != nullptr &&
                                  tree->GetBranch("mass") != nullptr);
    std::cout << "Source jet eta/phi/mass passthrough: "
              << (has_jet_kin_src ? "available -> forwarding to 'tweights' output"
                                  : "NOT available (eta/phi/mass branch missing) -- "
                                    "plot_unbias_weights.cc's jet-mass and broadening "
                                    "crosschecks will be skipped")
              << std::endl;

    double wX_an = 0, wYp_an = 0; bool has_an = false;
    if (TTree *tW = dynamic_cast<TTree*>(in_file.Get("tWeights"))) {
        tW->SetBranchAddress("wX", &wX_an);
        tW->SetBranchAddress("wYprime", &wYp_an);
        if (tW->GetEntries()>0) { tW->GetEntry(0); has_an=true; }
    }

    std::vector<double> pts, base_w;
    std::vector<std::vector<double>> gvals;
    std::vector<int> sources;
    std::vector<std::vector<double>> ocp, oce, ocf;  // constituents (for output, if read)
    std::vector<std::vector<double>> osj;            // primary-radius subjet pT's (for output)
    std::vector<double> jet_eta, jet_phi, jet_mass;  // jet-level kinematics (for output, if read)

    pts.reserve((size_t)tree->GetEntries()*2); base_w.reserve((size_t)tree->GetEntries()*2);

    const RadiusPlan splan = plan_tree_inputs(tree, req, subjet_source, "source");
    read_tree_jets(tree, n_branch, pt_branch, wt_branch, pt_min, pt_max,
                   req, splan, dR_min, subjet_source, bopt,
                   [&](const JetData &jd, double x, double w, int src,
                       double jeta, double jphi, double jmass, bool /*has_jet_kin*/) {
                       pts.push_back(x); base_w.push_back(w); sources.push_back(src);
                       gvals.push_back(evaluate_basis(basis, jd));
                       if (jd.const_pt && jd.const_eta && jd.const_phi) {
                           ocp.push_back(*jd.const_pt);
                           oce.push_back(*jd.const_eta);
                           ocf.push_back(*jd.const_phi);
                       }
                       if (have_subjets) {
                           const std::vector<double> *sp = jd.subjets_at(primary_R);
                           if (sp) osj.push_back(*sp);
                       }
                       if (has_jet_kin_src) {
                           jet_eta.push_back(jeta);
                           jet_phi.push_back(jphi);
                           jet_mass.push_back(jmass);
                       }
                   });

    const size_t N = pts.size();
    if (N == 0) die("no jets passed selection");
    const double Nd = (double)N;
    std::cout << "Source: " << N << " jets loaded." << std::endl;

    // ---- Basis scaling ----
    std::vector<double> bscale(nphys, 1.0);
    if (scale_mode == "target") {
        for (int j=0; j<nphys; ++j) {
            double s = std::fabs(c[j]);
            bscale[j] = (s>1e-30)?s:1.0;
            c[j] /= bscale[j];
        }
        for (size_t i=0; i<N; ++i)
            for (int j=0; j<nphys; ++j)
                gvals[i][j] /= bscale[j];
        std::cout << "Basis scaling:" << std::endl;
        for (int j=0; j<nphys; ++j)
            std::cout << "  s[" << j << "]=" << std::setw(12) << bscale[j]
                      << "  c_sc[" << j << "]=" << c[j] << std::endl;
        std::cout << std::endl;
    }

    // ---- Basis statistics & auto lr ----
    double max_abs_g = 0.0;
    {
        std::cout << "Basis stats (scaled):" << std::endl;
        for (int j=0; j<nphys; ++j) {
            double mn=1e30, mx=-1e30, su=0, su2=0;
            int nzero = 0;
            for (size_t i=0; i<N; ++i) {
                double v = gvals[i][j];
                mn=std::min(mn,v); mx=std::max(mx,v);
                su+=v; su2+=v*v;
                if (v == 0.0) ++nzero;
            }
            double mean = su/Nd;
            double var = su2/Nd - mean*mean;
            double amx = std::max(std::fabs(mn), std::fabs(mx));
            max_abs_g = std::max(max_abs_g, amx);
            std::cout << "  g[" << j << "]:"
                      << "  min=" << std::setw(10) << mn
                      << "  max=" << std::setw(10) << mx
                      << "  mean=" << std::setw(10) << mean
                      << "  std=" << std::setw(10) << std::sqrt(std::max(0.,var))
                      << "  nzero=" << nzero
                      << std::endl;
        }
        std::cout << "  max|g| = " << max_abs_g << std::endl << std::endl;
    }

    double adam_lr;
    if (lr_spec == "auto") {
        adam_lr = max_step_target / std::max(1.0, max_abs_g);
        std::cout << "Auto lr = " << max_step_target << " / " << max_abs_g
                  << " = " << std::scientific << adam_lr << std::fixed << std::endl;
    } else {
        adam_lr = std::stod(lr_spec);
        std::cout << "Manual lr = " << std::scientific << adam_lr << std::fixed << std::endl;
        // Safety warning.
        double worst = adam_lr * max_abs_g;
        if (worst > 1.0)
            std::cout << "  WARNING: lr * max|g| = " << worst
                      << " >> 1.  First step will change max exponent by "
                      << worst << ".  Consider --adam-lr auto." << std::endl;
    }
    std::cout << "max_exp=" << max_exp
              << "  patience=" << patience
              << "  lr_decay=" << lr_decay << std::endl << std::endl;

    // ================================================================
    // ADAM OPTIMISATION
    // ================================================================
    const bool dbg = (run_mode == "debug");
    const int  MI  = dbg ? debug_steps : max_iter;
    const int  PI  = dbg ? 1 : print_interval;

    std::vector<double> lam(nphys, 0.0);
    std::vector<double> m_a(nphys, 0.0), v_a(nphys, 0.0);
    double lam_norm = 0.0;

    double best_loss = 1e30;
    std::vector<double> best_lam(nphys, 0.0);
    double best_lnorm = 0.0;
    int best_it = 0;
    double cur_lr = adam_lr;

    // adaptive stopping state
    double window_ref_loss = 1e30;   // best loss at the start of the current window
    int    n_decays = 0;
    int    n_iter_done = 0;
    int    converged_flag = 0;

    std::cout << "Starting Adam (" << nphys << " params + analytic norm)" << std::endl;
    std::cout << "  lr=" << std::scientific << cur_lr << std::fixed
              << "  max_iter=" << MI;
    if (adaptive && !dbg)
        std::cout << " (adaptive cap)  converge-accuracy=" << std::scientific << conv_acc
                  << "  converge-rtol=" << conv_rtol << std::fixed
                  << "  window=" << conv_window << "  lr halvings=" << conv_decays;
    std::cout << std::endl << std::endl;

    for (int it = 1; it <= MI; ++it) {
        n_iter_done = it;

        // ---- Reweighted statistics ----
        double S = 0, sumW2 = 0;
        int ncl = 0;
        std::vector<double> Sj(nphys, 0.0), Sj_unc(nphys, 0.0);
        std::vector<std::vector<double>> GG(nphys, std::vector<double>(nphys, 0.0));

        for (size_t i = 0; i < N; ++i) {
            double dot = 0;
            for (int j=0; j<nphys; ++j) dot += lam[j] * gvals[i][j];
            bool cl = (dot > max_exp || dot < -max_exp);
            double dc = std::max(-max_exp, std::min(max_exp, dot));
            if (cl) ++ncl;
            double Wi = base_w[i] * std::exp(-dc);
            S += Wi; sumW2 += Wi*Wi;
            for (int j=0; j<nphys; ++j) Sj[j] += Wi * gvals[i][j];
            if (!cl) {
                for (int j=0; j<nphys; ++j) {
                    double Wg = Wi * gvals[i][j];
                    Sj_unc[j] += Wg;
                    for (int k=j; k<nphys; ++k) GG[j][k] += Wg * gvals[i][k];
                }
            }
        }
        if (S <= 0) die("S=0");

        // ---- Moments, normalisation ----
        std::vector<double> d(nphys);
        for (int j=0; j<nphys; ++j) d[j] = Sj[j] / S;
        lam_norm = std::log(S / Nd);
        double Neff = (sumW2>0) ? S*S/sumW2 : 0;

        // ---- Loss ----
        std::vector<double> r(nphys);
        double loss = 0, mx_rel = 0;
        for (int j=0; j<nphys; ++j) {
            double dn = c[j]+d[j];
            r[j] = (std::fabs(dn)>1e-30) ? (c[j]-d[j])/dn : 0;
            loss += r[j]*r[j];
            double rl = std::fabs(c[j]-d[j])/(std::fabs(c[j])+1e-30);
            if (rl > mx_rel) mx_rel = rl;
        }

        if (loss < best_loss) {
            best_loss = loss; best_lam = lam; best_lnorm = lam_norm; best_it = it;
        }

        // ---- Adaptive stopping (--max-iter auto) ----
        // Target accuracy: every moment within conv_acc (relative) of its target.
        if (adaptive && !dbg && mx_rel < conv_acc) {
            converged_flag = 1;
            std::cout << "\n*** Converged (adaptive) at iter " << it
                      << ": all moments within " << std::scientific << mx_rel
                      << " < " << conv_acc << " of the target  loss=" << loss << std::fixed << std::endl;
            break;
        }
        // Every conv_window iterations: if the best loss improved by less than conv_rtol
        // (relative) over the window, go back to the best point and halve the learning
        // rate; after conv_decays halvings without progress, stop.
        if (adaptive && !dbg && it % conv_window == 0) {
            const double rel = (window_ref_loss < 1e29)
                             ? (window_ref_loss - best_loss) / window_ref_loss : 1.0;
            window_ref_loss = best_loss;
            if (rel < conv_rtol) {
                if (n_decays >= conv_decays) {
                    converged_flag = 1;
                    std::cout << "\n*** Converged (adaptive) at iter " << it
                              << ": best loss improved by " << std::scientific << rel
                              << " < " << conv_rtol << " over " << conv_window
                              << " iterations  best=" << best_loss << std::fixed << std::endl;
                    break;
                }
                ++n_decays;
                cur_lr *= lr_decay;
                lam = best_lam;
                std::fill(m_a.begin(), m_a.end(), 0.0);
                std::fill(v_a.begin(), v_a.end(), 0.0);
                std::cout << "  [stall] iter " << it << ": rel. improvement "
                          << std::scientific << rel << " -> back to best, lr=" << cur_lr
                          << std::fixed << " (" << n_decays << "/" << conv_decays << ")" << std::endl;
                continue;   // restart from the best point with the smaller step
            }
        }

        // ---- Plateau lr decay ----
        if (!dbg && (it - best_it) >= patience && cur_lr > lr_min_val) {
            cur_lr = std::max(lr_min_val, cur_lr * lr_decay);
            best_it = it;
            std::cout << "  [lr decay] iter " << it << " -> lr="
                      << std::scientific << cur_lr << std::fixed << std::endl;
        }

        // ---- Print ----
        bool last = (it == MI);
        bool prn  = (PI>0 && it%PI==0) || it==1 || last;
        if (prn) {
            std::cout << "iter " << std::setw(6) << it
                      << "  loss=" << std::scientific << std::setprecision(6) << loss
                      << "  mx_rel=" << mx_rel
                      << "  Neff=" << std::fixed << std::setprecision(0) << Neff
                      << "/" << N
                      << "  lnorm=" << std::setprecision(6) << lam_norm
                      << "  cl=" << ncl
                      << "  lr=" << std::scientific << cur_lr << std::fixed
                      << "  best=" << std::scientific << best_loss << std::fixed
                      << std::endl;
            for (int j=0; j<nphys; ++j) {
                std::cout << "    [" << j << "]"
                          << "  d=" << std::scientific << std::setw(13) << d[j]*bscale[j]
                          << "  c=" << std::setw(13) << c[j]*bscale[j]
                          << "  r=" << std::setw(11) << r[j]
                          << "  lam=" << std::setw(11) << lam[j]/bscale[j]
                          << std::fixed << std::endl;
            }
        }

        // ---- Residual drivers s_j (shared by diagnostics and gradient) ----
        std::vector<double> sj(nphys, 0.0);
        for (int j=0; j<nphys; ++j) {
            double dn = c[j]+d[j];
            if (std::fabs(dn)>1e-30) sj[j] = c[j]*r[j]/(dn*dn);
        }

        // ---- Debug extras ----
        if (dbg && prn) {
            print_dot_diagnostics(lam, gvals, nphys, N);
            // Print covariance diagnostics every 10 iters in debug.
            if (it == 1 || it % 10 == 0 || last)
                print_covariance_diagnostics(GG, d, S, nphys);
        }

        // ---- Convergence ----
        if (!dbg && (loss < loss_tol || mx_rel < tol)) {
            converged_flag = 1;
            std::cout << "\n*** Converged at iter " << it
                      << "  loss=" << std::scientific << loss
                      << "  mx_rel=" << mx_rel << std::fixed << std::endl;
            break;
        }

        // ---- Gradient ----
        std::vector<double> grad(nphys, 0.0);
        for (int k=0; k<nphys; ++k) {
            double acc = 0;
            for (int j=0; j<nphys; ++j) {
                double gg = (j<=k) ? GG[j][k] : GG[k][j];
                acc += sj[j] * (gg - d[j] * Sj_unc[k]);
            }
            grad[k] = (4.0 / S) * acc;
        }

        if (dbg && prn)
            print_gradient_diagnostics(grad, sj, bscale, nphys);

        // ---- Adam update ----
        double bc1 = 1.0 - std::pow(adam_beta1, (double)it);
        double bc2 = 1.0 - std::pow(adam_beta2, (double)it);
        for (int k=0; k<nphys; ++k) {
            m_a[k] = adam_beta1*m_a[k] + (1-adam_beta1)*grad[k];
            v_a[k] = adam_beta2*v_a[k] + (1-adam_beta2)*grad[k]*grad[k];
            double mh = m_a[k]/bc1, vh = v_a[k]/bc2;
            lam[k] -= cur_lr * mh / (std::sqrt(vh) + adam_eps);
        }
    }

    lam = best_lam; lam_norm = best_lnorm;
    std::cout << "\nBest at iter " << best_it
              << " (loss=" << std::scientific << best_loss << std::fixed << ")"
              << "  after " << n_iter_done << " iterations"
              << (converged_flag ? "  [converged]" : "  [NOT converged: stopped at max-iter]")
              << std::endl;

    // ---- Un-scale ----
    if (scale_mode == "target") {
        std::cout << "\nUn-scaling:" << std::endl;
        for (int j=0; j<nphys; ++j) {
            lam[j] /= bscale[j];
            std::cout << "  lam[" << j << "]=" << std::setw(14) << lam[j]
                      << "  (s=" << bscale[j] << ")" << std::endl;
        }
        for (size_t i=0; i<N; ++i)
            for (int j=0; j<nphys; ++j) gvals[i][j] *= bscale[j];
    }
    std::cout << "  lam_norm=" << lam_norm << std::endl;

    // ---- Write output ----
    TFile of(out_name.c_str(), "RECREATE");
    TTree tw("tweights", "per-jet unbiasing weights");
    float  op=0; double wu=1,wb=1,wt2=1,wa=1; int os=-1;
    std::vector<double> xcp,xce,xcf,xsj,xg;
    bool sco = (ocp.size()==N);
    bool ssj = (osj.size()==N);
    bool have_jet_kin = has_jet_kin_src && (jet_eta.size()==N) && (jet_phi.size()==N) && (jet_mass.size()==N);
    float oeta=0.0f, ophi=0.0f, omass=0.0f;
    tw.Branch("pt",&op,"pt/F");
    tw.Branch("w_unbias",&wu,"w_unbias/D");
    tw.Branch("w_base",&wb,"w_base/D");
    tw.Branch("w_total",&wt2,"w_total/D");
    tw.Branch("source",&os,"source/I");
    // Per-jet basis values (physical), so the plotter can draw the basis-vector
    // distributions without re-deriving the basis.
    tw.Branch("g_basis",&xg);
    if (has_an) tw.Branch("w_analytic",&wa,"w_analytic/D");
    if (sco) { tw.Branch("const_pt",&xcp); tw.Branch("const_eta",&xce); tw.Branch("const_phi",&xcf); }
    if (ssj) tw.Branch("subjet_pt",&xsj);
    // Jet-level eta/phi/mass passthrough (see top-of-file note) -- used by
    // plot_unbias_weights.cc's jet-mass and broadening/angularity
    // crosschecks. All-or-nothing: either all three are written, or none.
    if (have_jet_kin) {
        tw.Branch("eta",  &oeta,  "eta/F");
        tw.Branch("phi",  &ophi,  "phi/F");
        tw.Branch("mass", &omass, "mass/F");
    }

    for (size_t i=0; i<N; ++i) {
        double dot=0;
        for (int j=0; j<nphys; ++j) dot += lam[j]*gvals[i][j];
        double dc = std::max(-max_exp, std::min(max_exp, dot));
        wu = std::exp(-dc - lam_norm);
        wb = base_w[i]; wt2 = wb*wu; op = (float)pts[i];
        os = (i<sources.size()) ? sources[i] : -1;
        if (has_an) wa = (os==0) ? wX_an : wYp_an;
        if (sco) { xcp=ocp[i]; xce=oce[i]; xcf=ocf[i]; }
        if (ssj) xsj=osj[i];
        if (have_jet_kin) { oeta=(float)jet_eta[i]; ophi=(float)jet_phi[i]; omass=(float)jet_mass[i]; }
        xg = gvals[i];   // physical basis values for this source jet
        tw.Fill();
    }

    TTree tm("meta","fit metadata");
    auto la = lam; la.push_back(lam_norm);
    std::string bl = basis_signature(cfg) + "+norm_analytic";
    std::string subjet_src_label = subjet_source;
    std::string config_file_label = config_file;
    // Per-function labels, so the plotter can title the basis-vector plots.
    std::vector<std::string> basis_labels;
    for (int j = 0; j < nphys; ++j) basis_labels.push_back(basis[j]->label());
    tm.Branch("lambda",&la); tm.Branch("lambda_norm",&lam_norm,"lambda_norm/D");
    tm.Branch("basis",&bl);
    tm.Branch("basis_labels",&basis_labels);
    tm.Branch("subjet_source",&subjet_src_label);
    tm.Branch("pt_min",const_cast<double*>(&pt_min),"pt_min/D");
    tm.Branch("pt_max",const_cast<double*>(&pt_max),"pt_max/D");
    tm.Branch("best_loss",const_cast<double*>(&best_loss),"best_loss/D");
    tm.Branch("n_iter",&n_iter_done,"n_iter/I");
    tm.Branch("converged",&converged_flag,"converged/I");
    double sr_out = primary_R;
    tm.Branch("subjet_R",&sr_out,"subjet_R/D");
    // Provenance: the shared bin-center value (and the config file it came
    // from) actually used for this fit, so downstream plotting/analysis can
    // confirm it matches what startBasis.C wrote.
    double bin_center_out = bin_center;
    tm.Branch("bin_center",&bin_center_out,"bin_center/D");
    tm.Branch("config_file",&config_file_label);
    // Provenance for the pT-dependent EEC angular cutoffs: the scale factor
    // (kAngularCutRefPt / BinCenter) and the reference/used dR_min. The
    // scaled E values themselves appear in basis_labels ("[dR<E]").
    double angular_cut_ref_pt_out = kAngularCutRefPt;
    double angular_cut_scale_out  = angular_cut_scale;
    double dR_min_ref_out         = dR_min_ref;
    double dR_min_out             = dR_min;
    tm.Branch("angular_cut_ref_pt",&angular_cut_ref_pt_out,"angular_cut_ref_pt/D");
    tm.Branch("angular_cut_scale",&angular_cut_scale_out,"angular_cut_scale/D");
    tm.Branch("dR_min_ref",&dR_min_ref_out,"dR_min_ref/D");
    tm.Branch("dR_min",&dR_min_out,"dR_min/D");
    tm.Fill();

    // Companion tree: per-jet TARGET basis values + weight, so the plotter can
    // overlay the target basis-vector distributions (no basis recomputation).
    TTree tbt("tbasis_target","per-jet target basis values (physical)");
    float  bt_pt = 0.0f; double bt_w = 1.0; std::vector<double> bt_g;
    tbt.Branch("pt", &bt_pt, "pt/F");
    tbt.Branch("weight", &bt_w, "weight/D");
    tbt.Branch("g_basis", &bt_g);
    for (size_t i = 0; i < tgt_g.size(); ++i) {
        bt_pt = (float)tgt_pt[i]; bt_w = tgt_w[i]; bt_g = tgt_g[i];
        tbt.Fill();
    }

    tw.Write(); tm.Write(); tbt.Write(); of.Close(); in_file.Close();

    // ---- Verification ----
    std::cout << "\nFinal lambdas:" << std::endl;
    for (int j=0; j<nphys; ++j)
        std::cout << "  [" << j << "] " << std::setw(14) << lam[j]
                  << "  (" << basis[j]->label() << ")" << std::endl;
    std::cout << "  lam_norm = " << lam_norm << std::endl;

    double cS=0,cS2=0; std::vector<double> cd(nphys,0);
    for (size_t i=0; i<N; ++i) {
        double dot=0;
        for (int j=0; j<nphys; ++j) dot += lam[j]*gvals[i][j];
        double dc = std::max(-max_exp, std::min(max_exp, dot));
        double w = base_w[i]*std::exp(-dc-lam_norm);
        cS+=w; cS2+=w*w;
        for (int j=0; j<nphys; ++j) cd[j]+=w*gvals[i][j];
    }
    for (int j=0; j<nphys; ++j) cd[j]/=cS;

    std::cout << "\nVerification:" << std::endl;
    std::cout << "  avg(w)=" << cS/Nd << " (target 1.0)" << std::endl;
    std::cout << "  Neff=" << std::setprecision(0) << cS*cS/cS2
              << "/" << N << std::setprecision(6) << std::endl;
    std::cout << "  Moments:" << std::endl;
    for (int j=0; j<nphys; ++j) {
        double cj = c[j]*bscale[j];
        std::cout << "    [" << j << "] d=" << std::setw(12) << cd[j]
                  << " c=" << std::setw(12) << cj
                  << " ratio=" << cd[j]/cj << std::endl;
    }
    std::cout << "\nWrote " << out_name << std::endl;
    return 0;
}