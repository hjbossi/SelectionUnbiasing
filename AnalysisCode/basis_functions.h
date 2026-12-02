// basis_functions.h
// =====================================================================
// Configurable basis-function framework for the selection-unbiasing fit.
//
// Subjets are clustered during ROOT-file production (PYTHIA/ppjets_root.cc)
// and stored per radius in the branches
//
//     subjet_pt_R0pXX , subjet_eta_R0pXX , subjet_phi_R0pXX
//
// with 0pXX == 0.XX (R = 0.01 ... 0.20 in steps of 0.01), so the fit
// consumes the stored subjets directly.  (subjet_basis.h provides an
// on-the-fly reclustering fallback for older constituent-only ntuples.)
//
// The framework supports an arbitrary basis built from any combination of
//
//   (1) Energy-correlator (EEC) basis functions
//         g = Sum_{i<k, dR<E}  dR^{-A} [ln dR]^B  z^m ,   z = pt_i pt_k / norm^2
//       and
//
//   (2) Subjet-pT moment basis functions
//         g = Sum_{subjets at radius R}  (pT_subjet / norm)^n
//       i.e. Mellin moments of the subjet pT spectrum at a chosen subjet
//       radius R.  The user picks one or more radii and one or more powers.
//
// SHARED NORMALIZATION ("bin center")
// ------------------------------------
// Both families divide by a common momentum scale ("norm" / bin center,
// historically hard-coded as 120.0 in three separate, independently
// editable places, and later as a single fallback constant that could
// still silently paper over a missing config file). There is now NO
// hard-coded numeric bin center anywhere in this codebase, not even as a
// fallback: the value is written exactly once by startBasis.C (where the
// pT bin itself is defined) into a small TEnv resource file (default name
// "unbiasing_config.env", key "Unbiasing.BinCenter"), and every downstream
// tool (unbias_weights.cc, plot_unbias_weights.cc, and this header) reads
// it back via `read_bin_center()`. If that config file or key is missing,
// `read_bin_center()` does not guess a number -- it prints an error and
// exits, so a stale/never-run config can never silently produce a wrong
// (or merely different) analysis. Changing the bin center means changing
// the one line in startBasis.C (or its `binCenter` argument) that writes
// it to the config file; nothing else needs to change.
//
// PER-BIN SUBJET RADII + EEC TERM GRID
// -------------------------------------
// The same shared config file also carries two more per-bin values, so the
// subjet (R, n) terms and the full EEC (A,B,m,E) term grid can vary
// per pT bin instead of being fixed once for the whole sample:
//
//   * "Unbiasing.SubjetTermsFile" -- a path to a small per-bin CSV file
//     (header "R,n", one subjet radius and pT power per row), read back via
//     read_subjet_terms_csv(); write_subjet_terms_csv() bootstraps it from
//     default_subjet_moments(). Older configs carry "Unbiasing.SubjetRadii"
//     instead (a comma list of radii, read via read_subjet_radii(), paired
//     with the --subjet-powers of unbias_weights.cc).
//   * "Unbiasing.EECTermsFile" -- a path to a small per-bin CSV file
//     (header "A,B,m,E", one term per row) holding this bin's full EEC
//     term grid, read back via read_eec_terms_from_config() /
//     read_eec_terms_csv(). write_eec_terms_csv() is the writer
//     counterpart, used by startBasis.C to bootstrap a new bin's file from
//     the compiled default_eec_terms() grid below.
//
// Both are strict, exactly like read_bin_center(): missing the key (or, for
// the EEC terms, the CSV file it points to) aborts with a clear error
// rather than silently falling back to some compiled default. build_basis()
// itself no longer uses default_eec_terms() as a runtime fallback -- it is
// only ever the *bootstrap* grid a new bin's CSV starts from.
//
// DESIGN
// ------
//   * `BasisFunction`  -- abstract base: one scalar moment per jet, plus a
//                         declaration of which inputs it needs (constituents
//                         and/or which subjet radii) so the reader only loads
//                         the branches that are actually used.
//   * `EECBasisFunction`, `SubjetMomentBasisFunction` -- the two families.
//   * `JetData`        -- a per-jet input bundle (constituents + a lazily
//                         built pair table + the stored subjet lists keyed by
//                         radius).  Basis functions read from it; they never
//                         touch ROOT.
//   * `BasisConfig` / `build_basis()` -- one clearly-marked place to declare
//                         the desired basis.  Adding a term is a one-line edit;
//                         adding a whole new *family* is a new BasisFunction
//                         subclass and one line in `build_basis`.
//
// The pairwise EEC geometry (dR, ln dR, pt_i*pt_k) is computed once per jet in
// `build_constituent_pairs()` and shared by every EEC term, so no expensive
// transcendental is recomputed and there is no duplicated pair-loop logic.
// =====================================================================
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

// ---------------------------------------------------------------------
// phi wrapping (ROOT's TVector2).
// ---------------------------------------------------------------------
#include <TVector2.h>
namespace basis_detail {
inline double phi_mpi_pi(double dphi) { return TVector2::Phi_mpi_pi(dphi); }
}  // namespace basis_detail

// =====================================================================
// Shared analysis configuration (TEnv resource file) -- the ONLY source
// of the bin center. There is no hard-coded numeric fallback anywhere in
// this codebase: if the config file or key is missing, this aborts with a
// clear error rather than silently using some made-up number.
// =====================================================================
// startBasis.C is where the pT bin (and therefore the natural momentum
// scale / "bin center" used to normalize the basis functions) is defined.
// It writes that number to a small TEnv resource file (default name
// "unbiasing_config.env") with key "Unbiasing.BinCenter". Every other tool
// in the chain reads it back with this helper instead of hard-coding the
// value, so there is exactly one place that ever sets it.
#include <TEnv.h>

// Read the shared bin center from `config_file`. There is intentionally no
// default/fallback parameter: if the file does not exist, or exists but
// lacks the "Unbiasing.BinCenter" key, this prints an error and exits
// rather than returning a guessed value. Run startBasis.C first (it writes
// this file), or pass --config pointing at a valid one.
inline double read_bin_center(const std::string& config_file) {
    TEnv env(config_file.c_str());
    TEnvRec* rec = env.Lookup("Unbiasing.BinCenter");
    if (!rec) {
        std::fprintf(stderr,
            "ERROR: bin center not found -- config file '%s' does not exist "
            "or has no 'Unbiasing.BinCenter' key.\n"
            "Run startBasis.C first (it writes this file from the pT window "
            "you give it), or pass --config pointing at a valid "
            "unbiasing_config.env. There is no hard-coded fallback value.\n",
            config_file.c_str());
        std::exit(1);
    }
    return env.GetValue("Unbiasing.BinCenter", 0.0);  // key existence already checked above
}

// Split a comma-separated line into trimmed fields. Shared by
// read_subjet_radii() (parsing "Unbiasing.SubjetRadii") and the EEC terms
// CSV reader below (parsing one "A,B,m,E" row).
inline std::vector<std::string> split_csv_line(const std::string& line) {
    std::vector<std::string> out;
    std::stringstream ss(line);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
        const size_t a = tok.find_first_not_of(" \t\r\n");
        if (a == std::string::npos) { out.push_back(""); continue; }
        const size_t b = tok.find_last_not_of(" \t\r\n");
        out.push_back(tok.substr(a, b - a + 1));
    }
    return out;
}

// Read this bin's subjet radii from the shared TEnv config file
// ("Unbiasing.SubjetRadii", a comma list e.g. "0.10,0.20"). Strict, like
// read_bin_center(): aborts if the file or key is missing rather than
// falling back to a compiled default.
inline std::vector<double> read_subjet_radii(const std::string& config_file) {
    TEnv env(config_file.c_str());
    TEnvRec* rec = env.Lookup("Unbiasing.SubjetRadii");
    if (!rec) {
        std::fprintf(stderr,
            "ERROR: subjet radii not found -- config file '%s' does not "
            "exist or has no 'Unbiasing.SubjetRadii' key.\n"
            "Run startBasis.C for this bin first (it writes this key), or "
            "pass --config pointing at a valid unbiasing_config.env. There "
            "is no hard-coded fallback value.\n", config_file.c_str());
        std::exit(1);
    }
    const std::string s = env.GetValue("Unbiasing.SubjetRadii", "");
    std::vector<double> radii;
    for (const std::string& tok : split_csv_line(s)) {
        if (tok.empty()) continue;
        radii.push_back(std::stod(tok));
    }
    if (radii.empty()) {
        std::fprintf(stderr,
            "ERROR: 'Unbiasing.SubjetRadii' in '%s' is empty or unparseable "
            "('%s').\n", config_file.c_str(), s.c_str());
        std::exit(1);
    }
    return radii;
}

// =====================================================================
// Per-jet input bundle
// =====================================================================
// A precomputed constituent pair, shared by all EEC-type basis functions.
struct ConstituentPair {
    double dR;       // angular distance
    double lndR;     // ln(dR)   (precomputed once)
    double pt_prod;  // pt_i * pt_k   (z = pt_prod / norm^2, norm set per term)
};

// Everything a basis function might read for a single jet.  The reader fills
// only the fields the configured basis actually needs (see BasisInputs).
struct JetData {
    double pt = 0.0;  // jet pT

    // Raw constituent kinematics (optional; owned by the caller).
    const std::vector<double>* const_pt  = nullptr;
    const std::vector<double>* const_eta = nullptr;
    const std::vector<double>* const_phi = nullptr;

    // Pairwise geometry, built once per jet if any EEC term is present.
    std::vector<ConstituentPair> pairs;

    // Stored (pre-clustered) subjet pT lists, keyed by radius tag
    // rtag = round(R * 100)  ->  e.g. R=0.10 -> 10 -> branch "..._R0p10".
    std::map<int, const std::vector<double>*> subjet_pt;

    // ---- helpers -----------------------------------------------------
    static int radius_tag(double R) { return static_cast<int>(std::lround(R * 100.0)); }

    const std::vector<double>* subjets_at(double R) const {
        auto it = subjet_pt.find(radius_tag(R));
        return (it == subjet_pt.end()) ? nullptr : it->second;
    }
};

// Branch-name helper matching the encoding used in ppjets_root.cc:
//   subjet_<field>_R0pXX   with XX = round(R*100), zero padded to 2 digits.
inline std::string subjet_branch_name(const std::string& field, double R) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "subjet_%s_R0p%02d", field.c_str(),
                  JetData::radius_tag(R));
    return std::string(buf);
}

// Convert a radius tag (round(R*100)) back to a radius, e.g. 10 -> 0.10.
inline double radius_from_tag(int rtag) { return rtag / 100.0; }

// Build the shared pair table for a jet (dR-screened at dR_min).  Single
// source of truth for constituent-pair geometry.
inline void build_constituent_pairs(JetData& jet, double dR_min) {
    jet.pairs.clear();
    if (!jet.const_pt || !jet.const_eta || !jet.const_phi) return;
    const std::vector<double>& pt  = *jet.const_pt;
    const std::vector<double>& eta = *jet.const_eta;
    const std::vector<double>& phi = *jet.const_phi;
    const size_t nc = pt.size();
    if (eta.size() < nc || phi.size() < nc) return;
    jet.pairs.reserve(nc * (nc - 1) / 2);
    for (size_t i = 0; i < nc; ++i) {
        if (pt[i] <= 0.0) continue;
        for (size_t k = i + 1; k < nc; ++k) {
            if (pt[k] <= 0.0) continue;
            const double dphi = basis_detail::phi_mpi_pi(phi[i] - phi[k]);
            const double deta = eta[i] - eta[k];
            const double dR   = std::sqrt(deta * deta + dphi * dphi);
            if (dR <= dR_min) continue;  // screen small-angle divergence
            jet.pairs.push_back({dR, std::log(dR), pt[i] * pt[k]});
        }
    }
}

// =====================================================================
// Abstract basis function
// =====================================================================
// One scalar moment g(jet) per basis function.  Subclasses also declare
// which inputs they consume so the reader can wire up only those branches.
class BasisFunction {
public:
    virtual ~BasisFunction() = default;

    // The moment value for one jet.
    virtual double evaluate(const JetData& jet) const = 0;

    // Human-readable description (printed in the fit log / stored as metadata).
    virtual std::string label() const = 0;

    // ---- input requirements -----------------------------------------
    // Does this function read the constituent pair table?
    virtual bool needs_constituents() const { return false; }
    // Which stored subjet radii (as rtags) does this function read?
    virtual void collect_radii(std::set<int>& rtags) const { (void)rtags; }
};

using Basis = std::vector<std::unique_ptr<BasisFunction>>;

// =====================================================================
// (1) Energy-correlator basis function
//     g = Sum_{pairs, dR<E}  dR^{-A} [ln dR]^B  (pt_i pt_k / norm^2)^m
// =====================================================================
//     Options (BasisOptions, from the config file):
//       pair_factor = 2: sum over k != l (each pair twice, as in the notes);
//       log_jetpt:       [ln(dR * pT_jet / 100 GeV)]^B instead of [ln dR]^B.
class EECBasisFunction : public BasisFunction {
public:
    EECBasisFunction(double A, double B, int m, double E,
                     double norm, std::string label,
                     double pair_factor = 1.0, bool log_jetpt = false)
        : A_(A), B_(B), m_(m), E_(E), norm2_(norm * norm),
          pair_factor_(pair_factor), log_jetpt_(log_jetpt),
          label_(std::move(label)) {}

    bool needs_constituents() const override { return true; }

    double evaluate(const JetData& jet) const override {
        double g = 0.0;
        // ln(dR * pT/100) = ln dR + ln(pT/100)
        const double log_shift = (log_jetpt_ && jet.pt > 0.0) ? std::log(jet.pt / 100.0) : 0.0;
        for (const ConstituentPair& p : jet.pairs) {
            if (p.dR >= E_) continue;              // angular upper cut
            double val = std::pow(p.dR, -A_);
            if (B_ > 0.0) val *= std::pow(p.lndR + log_shift, B_);
            const double z = p.pt_prod / norm2_;
            val *= std::pow(z, static_cast<double>(m_));
            g += val;
        }
        return pair_factor_ * g;
    }

    std::string label() const override { return label_; }

private:
    double      A_;      // dR^{-A}
    double      B_;      // [ln dR]^B
    int         m_;      // z^m
    double      E_;      // angular upper cut: keep dR < E
    double      norm2_;  // z = pt_i pt_k / norm2_
    double      pair_factor_;  // 1: pairs i<k; 2: k != l
    bool        log_jetpt_;    // log argument dR * pT_jet / 100
    std::string label_;
};

// =====================================================================
// (2) Subjet-pT moment basis function
//     g = Sum_{subjets at radius R}  (pT_subjet / norm)^n
//     (Mellin moment of the stored subjet-pT spectrum at radius R.)
// =====================================================================
class SubjetMomentBasisFunction : public BasisFunction {
public:
    SubjetMomentBasisFunction(double R, double n, double norm, std::string label)
        : n_(n), norm_(norm), rtag_(JetData::radius_tag(R)), label_(std::move(label)) {}

    void collect_radii(std::set<int>& rtags) const override { rtags.insert(rtag_); }

    double evaluate(const JetData& jet) const override {
        auto it = jet.subjet_pt.find(rtag_);
        if (it == jet.subjet_pt.end() || it->second == nullptr) return 0.0;
        double g = 0.0;
        for (const double pt : *it->second)
            if (pt > 0.0) g += std::pow(pt / norm_, n_);
        return g;
    }

    std::string label() const override { return label_; }

private:
    double      n_;      // pT power (double -> allows fractional Mellin moments)
    double      norm_;   // momentum-scale normalization ("bin center")
    int         rtag_;   // round(R*100), selects the stored subjet branch
    std::string label_;
};

// =====================================================================
// Basis configuration + builder
// =====================================================================
// One EEC term: g = Sum_{pairs} dR^{-A} [ln dR]^B z^m, keeping dR < E.
struct EECTermSpec {
    double      A;
    double      B;
    int         m;
    double      E;
    std::string label;   // optional; auto-generated if empty
};

// A group of subjet-pT moments to include at a single radius.
struct SubjetMomentSpec {
    double              R;        // subjet radius (must be a stored radius)
    std::vector<double> powers;   // e.g. {3,4,5,6,7,8,9,10}
};

// -------- label helpers ----------------------------------------------
inline std::string make_eec_label(const EECTermSpec& t) {
    char buf[128];
    std::snprintf(buf, sizeof(buf),
                  "eec: dR^{-%.3g} ln^{%.3g} z^{%d} [dR<%.3g]", t.A, t.B, t.m, t.E);
    return std::string(buf);
}

inline std::string make_subjet_moment_label(double R, double n, double norm) {
    char buf[144];
    std::snprintf(buf, sizeof(buf),
                  "sjmom: sum (pT/%.4g)^{%.3g} (stored subjets R=%.2f)", norm, n, R);
    return std::string(buf);
}

// -------- the standard EEC term set (A x B x m grid) ------------------
// This is now only ever used as a BOOTSTRAP grid: startBasis.C writes it
// (via write_eec_terms_csv() below) into a new bin's EEC-terms CSV file
// when that bin doesn't specify its own. build_basis() itself no longer
// falls back to this at run time -- every bin's actual term grid comes from
// its own CSV file, read via read_eec_terms_from_config().
inline std::vector<EECTermSpec> default_eec_terms() {
    return {
        { -1.0, 4.0, 1, 0.1, "" },
        { -1.0, 3.0, 1, 0.1, "" },
        { -1.0, 2.0, 1, 0.1, "" },
        { -1.0, 1.0, 1, 0.1, "" },
        { -1.0, 0.0, 1, 0.1, "" },
        { -0.5, 4.0, 2, 0.4, "" },
        { -0.5, 3.0, 2, 0.4, "" },
        { -0.5, 2.0, 2, 0.4, "" },
        { -0.5, 1.0, 2, 0.4, "" },
        { -0.5, 0.0, 2, 0.4, "" },
        { -1.0, 4.0, 2, 0.4, "" },
        { -1.0, 3.0, 2, 0.4, "" },
        { -1.0, 2.0, 2, 0.4, "" },
        { -1.0, 1.0, 2, 0.4, "" },
        { -1.0, 0.0, 2, 0.4, "" },
        { -1.5, 4.0, 2, 0.4, "" },
        { -1.5, 3.0, 2, 0.4, "" },
        { -1.5, 2.0, 2, 0.4, "" },
        { -1.5, 1.0, 2, 0.4, "" },
        { -1.5, 0.0, 2, 0.4, "" },
    };
}

// Write a bin's EEC term grid to a small CSV file: a header row
// ("A,B,m,E") followed by one row per term. Used by startBasis.C to
// bootstrap a new bin's file from default_eec_terms() (or to persist any
// other grid it was given), and generally to (re)generate a bin's file
// from a vector of EECTermSpec.
inline void write_eec_terms_csv(const std::string& path,
                                const std::vector<EECTermSpec>& terms) {
    std::ofstream out(path);
    if (!out) {
        std::fprintf(stderr,
            "ERROR: could not open '%s' for writing EEC terms.\n", path.c_str());
        std::exit(1);
    }
    out << "A,B,m,E\n";
    for (const EECTermSpec& t : terms)
        out << t.A << "," << t.B << "," << t.m << "," << t.E << "\n";
}

// Read the data rows of a small basis CSV file (EEC terms or subjet terms).
// Tolerates an optional header row (skipped if its first field isn't
// numeric), blank lines, and '#'-prefixed comment lines. Strict on malformed
// data: every row must have exactly `nfields` fields (named `columns` in the
// error), and the file must have at least one row; otherwise it aborts with
// the offending line number and content rather than skipping or guessing.
inline std::vector<std::vector<std::string>> read_basis_csv_rows(
        const std::string& path, size_t nfields, const char* columns, const char* what) {
    std::ifstream in(path);
    if (!in) {
        std::fprintf(stderr, "ERROR: could not open %s file '%s'.\n", what, path.c_str());
        std::exit(1);
    }
    std::vector<std::vector<std::string>> rows;
    std::string line;
    int lineno = 0;
    bool first_data_line = true;
    while (std::getline(in, line)) {
        ++lineno;
        const size_t a = line.find_first_not_of(" \t\r\n");
        if (a == std::string::npos) continue;   // blank line
        if (line[a] == '#') continue;            // comment line

        std::vector<std::string> fields = split_csv_line(line);

        if (first_data_line) {
            first_data_line = false;
            // Tolerate an optional header row: if the first field isn't
            // parseable as a number, treat this line as a header and skip it.
            if (!fields.empty()) {
                char* endp = nullptr;
                std::strtod(fields[0].c_str(), &endp);
                const bool looks_numeric = (endp != fields[0].c_str());
                if (!looks_numeric) continue;
            }
        }

        if (fields.size() != nfields) {
            std::fprintf(stderr,
                "ERROR: %s:%d: expected %zu fields (%s), got %zu: '%s'\n",
                path.c_str(), lineno, nfields, columns, fields.size(), line.c_str());
            std::exit(1);
        }
        rows.push_back(std::move(fields));
    }
    if (rows.empty()) {
        std::fprintf(stderr, "ERROR: %s file '%s' has no data rows.\n", what, path.c_str());
        std::exit(1);
    }
    return rows;
}

// Read a bin's EEC term grid from a CSV file written by write_eec_terms_csv
// (or hand-edited in the same format: one "A,B,m,E" row per term), with the
// tolerances and strictness of read_basis_csv_rows().
inline std::vector<EECTermSpec> read_eec_terms_csv(const std::string& path) {
    std::vector<EECTermSpec> terms;
    for (const std::vector<std::string>& f : read_basis_csv_rows(path, 4, "A,B,m,E", "EEC terms")) {
        EECTermSpec t;
        t.A = std::stod(f[0]);
        t.B = std::stod(f[1]);
        t.m = std::stoi(f[2]);
        t.E = std::stod(f[3]);
        t.label = "";
        terms.push_back(t);
    }
    return terms;
}

// Read this bin's EEC term grid: resolve "Unbiasing.EECTermsFile" from the
// shared TEnv config file (strict, like read_bin_center()/read_subjet_radii()
// -- aborts if the key is missing), then parse that CSV file
// (read_eec_terms_csv(), also strict).
inline std::vector<EECTermSpec> read_eec_terms_from_config(const std::string& config_file) {
    TEnv env(config_file.c_str());
    TEnvRec* rec = env.Lookup("Unbiasing.EECTermsFile");
    if (!rec) {
        std::fprintf(stderr,
            "ERROR: EEC terms file path not found -- config file '%s' does "
            "not exist or has no 'Unbiasing.EECTermsFile' key.\n"
            "Run startBasis.C for this bin first (it writes this key and "
            "generates a default terms CSV next to the config file), or "
            "pass --config pointing at a valid unbiasing_config.env. There "
            "is no hard-coded fallback value.\n", config_file.c_str());
        std::exit(1);
    }
    const std::string path = env.GetValue("Unbiasing.EECTermsFile", "");
    return read_eec_terms_csv(path);
}

// -------- subjet-pT moment terms (R, n) -------------------------------
// One subjet term per CSV row: g = Sum_{subjets at radius R} (pT/norm)^n.
// The compiled default (used only to bootstrap a new bin's CSV file, like
// default_eec_terms()): R = 0.10 and 0.20, n = 1..12.
inline std::vector<SubjetMomentSpec> default_subjet_moments() {
    const std::vector<double> powers = { 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 };
    return { { 0.10, powers }, { 0.20, powers } };
}

// Write a bin's subjet terms to a CSV file: header "R,n", one (R, n) row per
// term, radius by radius.
inline void write_subjet_terms_csv(const std::string& path,
                                   const std::vector<SubjetMomentSpec>& moments) {
    std::ofstream out(path);
    if (!out) {
        std::fprintf(stderr,
            "ERROR: could not open '%s' for writing subjet terms.\n", path.c_str());
        std::exit(1);
    }
    out << "R,n\n";
    for (const SubjetMomentSpec& sm : moments)
        for (const double n : sm.powers) out << sm.R << "," << n << "\n";
}

// Read a bin's subjet terms from a CSV file (header "R,n", one row per term:
// subjet radius R, pT power n), with the tolerances and strictness of
// read_basis_csv_rows(). Rows are grouped by radius, in the order each radius
// first appears, keeping the order of the powers. R must be positive and a
// multiple of 0.01, since subjets are looked up by round(R * 100) (see
// JetData::radius_tag); anything else aborts.
inline std::vector<SubjetMomentSpec> read_subjet_terms_csv(const std::string& path) {
    std::vector<SubjetMomentSpec> moments;
    for (const std::vector<std::string>& f : read_basis_csv_rows(path, 2, "R,n", "subjet terms")) {
        const double R = std::stod(f[0]);
        const double n = std::stod(f[1]);
        if (!(R > 0.0) || std::fabs(R * 100.0 - std::lround(R * 100.0)) > 1e-6) {
            std::fprintf(stderr,
                "ERROR: %s: subjet radius R = %g must be positive and a multiple "
                "of 0.01.\n", path.c_str(), R);
            std::exit(1);
        }
        auto it = std::find_if(moments.begin(), moments.end(), [&](const SubjetMomentSpec& sm) {
            return JetData::radius_tag(sm.R) == JetData::radius_tag(R);
        });
        if (it == moments.end()) moments.push_back({ R, { n } });
        else it->powers.push_back(n);
    }
    return moments;
}

// Path of this bin's subjet terms CSV ("Unbiasing.SubjetTermsFile" in the
// shared TEnv config file), or "" if the key is absent (an older config that
// only has "Unbiasing.SubjetRadii", see unbias_weights.cc).
inline std::string subjet_terms_file_from_config(const std::string& config_file) {
    TEnv env(config_file.c_str());
    if (!env.Lookup("Unbiasing.SubjetTermsFile")) return "";
    return env.GetValue("Unbiasing.SubjetTermsFile", "");
}

// -------- basis options (code vs notes, see BASIS.md) ------------------
// Optional keys in the shared config file, written by startBasis.C
// (basisOptions). A missing key keeps the original behaviour, so older
// configs give the same basis as before.
//   Unbiasing.EECPairs          = once (pairs i<k) | twice (k != l, notes)
//   Unbiasing.EECLogArg         = dR (ln dR) | dR_jetpt (ln(dR pT_jet/100), notes)
//   Unbiasing.SubjetAlgorithm   = ca | antikt (notes)
//   Unbiasing.SubjetRadiusScale = none | jetpt (R_sub * 100/pT_jet, notes)
struct BasisOptions {
    bool eec_pairs_twice      = false;
    bool eec_log_jetpt        = false;
    bool subjet_antikt        = false;
    bool subjet_radius_jetpt  = false;
};

inline bool read_option_choice(TEnv& env, const char* key, const char* off, const char* on,
                               const std::string& config_file) {
    const std::string v = env.GetValue(key, off);
    if (v.empty() || v == off) return false;   // empty: cleared by startBasis.C
    if (v == on) return true;
    std::fprintf(stderr, "ERROR: %s: %s = '%s', expected '%s' or '%s'.\n",
                 config_file.c_str(), key, v.c_str(), off, on);
    std::exit(1);
}

inline BasisOptions read_basis_options(const std::string& config_file) {
    TEnv env(config_file.c_str());
    BasisOptions o;
    o.eec_pairs_twice     = read_option_choice(env, "Unbiasing.EECPairs", "once", "twice", config_file);
    o.eec_log_jetpt       = read_option_choice(env, "Unbiasing.EECLogArg", "dR", "dR_jetpt", config_file);
    o.subjet_antikt       = read_option_choice(env, "Unbiasing.SubjetAlgorithm", "ca", "antikt", config_file);
    o.subjet_radius_jetpt = read_option_choice(env, "Unbiasing.SubjetRadiusScale", "none", "jetpt", config_file);
    return o;
}

// =====================================================================
//  >>> EDIT HERE to change the basis <<<
// ---------------------------------------------------------------------
// The default is the current analysis basis: C/A R=0.1 subjet pT power
// sums, n = 3..10, sourced from the stored subjets.  Turn on `use_eec` to
// add the energy-correlator functions, add more {R, powers} groups for
// extra subjet radii, etc.  unbias_weights.cc can also override these
// fields from the command line.
//
// `eec_norm` and `subjet_norm` are the momentum-scale normalizations for
// the two families. They default to 0.0 -- an intentionally invalid
// sentinel -- because there is no hard-coded bin-center value anywhere in
// this codebase. Every caller (unbias_weights.cc, plot_unbias_weights.cc)
// MUST set them from `read_bin_center(config_file)` (the single TEnv file
// written by startBasis.C) before calling build_basis(); build_basis()
// checks this and aborts with a clear error if a norm was left unset, so a
// caller can never silently fall back to some made-up number.
//
// `eec_terms` and `subjet_moments` below are likewise only compiled-in
// starting points -- unbias_weights.cc unconditionally overwrites both
// from this bin's shared config file (read_eec_terms_from_config() /
// read_subjet_terms_csv()) before calling build_basis(), so in practice these
// two fields' compiled values are never actually used by unbias_weights.cc;
// build_basis() aborts if use_eec is on but eec_terms ends up empty, the
// same way it already does for the two norms.
// =====================================================================
struct BasisConfig {
    // ---- Options (see BasisOptions) ----
    double eec_pair_factor = 1.0;    // 2: sum over k != l
    bool   eec_log_jetpt   = false;  // ln(dR * pT_jet / 100)

    // ---- Energy-correlator family ----
    bool                     use_eec    = true;                    // off -> subjet-only default
    double                   eec_norm   = 0.0;                     // MUST be set from unbiasing_config.env; z = pt_i pt_k / eec_norm^2
    double                   eec_dR_min = 0.001;                   // small-angle screen (shared)
    std::vector<EECTermSpec> eec_terms  = default_eec_terms();

    // ---- Subjet-pT moment family ----
    double                        subjet_norm = 0.0;  // MUST be set from unbiasing_config.env; g = sum (pT/subjet_norm)^n
    // Any number of radii, each with its own list of powers.
    std::vector<SubjetMomentSpec> subjet_moments = default_subjet_moments();
};

// Assemble the basis from a configuration.  Order: EEC terms first (if
// enabled), then subjet moments grouped by radius. Aborts if a family that
// is actually in use has never had its norm set from the shared config
// file (see BasisConfig comment above) -- this is what makes "no hard-coded
// bin center anywhere" an enforced invariant rather than just a convention.
// Likewise aborts if use_eec is on but eec_terms is empty -- a bin whose
// config-file CSV somehow resolved to zero terms is a configuration
// mistake, not something to silently proceed with an empty EEC family.
inline Basis build_basis(const BasisConfig& cfg) {
    if (cfg.use_eec && !(cfg.eec_norm > 0.0)) {
        std::fprintf(stderr,
            "ERROR: BasisConfig::eec_norm is %.6g -- it was never set from "
            "unbiasing_config.env. Call read_bin_center(config_file) and "
            "assign the result to cfg.eec_norm before build_basis(). There "
            "is no hard-coded fallback.\n", cfg.eec_norm);
        std::exit(1);
    }
    if (cfg.use_eec && cfg.eec_terms.empty()) {
        std::fprintf(stderr,
            "ERROR: BasisConfig::eec_terms is empty while use_eec is on -- "
            "it was never set from this bin's EEC terms CSV. Call "
            "read_eec_terms_from_config(config_file) and assign the result "
            "to cfg.eec_terms before build_basis(). There is no compiled "
            "fallback.\n");
        std::exit(1);
    }
    if (!cfg.subjet_moments.empty() && !(cfg.subjet_norm > 0.0)) {
        std::fprintf(stderr,
            "ERROR: BasisConfig::subjet_norm is %.6g -- it was never set "
            "from unbiasing_config.env. Call read_bin_center(config_file) "
            "and assign the result to cfg.subjet_norm before build_basis(). "
            "There is no hard-coded fallback.\n", cfg.subjet_norm);
        std::exit(1);
    }

    Basis basis;

    if (cfg.use_eec) {
        for (const EECTermSpec& t : cfg.eec_terms) {
            basis.push_back(std::make_unique<EECBasisFunction>(
                t.A, t.B, t.m, t.E, cfg.eec_norm,
                t.label.empty() ? make_eec_label(t) : t.label,
                cfg.eec_pair_factor, cfg.eec_log_jetpt));
        }
    }

    for (const SubjetMomentSpec& sm : cfg.subjet_moments) {
        for (const double n : sm.powers) {
            basis.push_back(std::make_unique<SubjetMomentBasisFunction>(
                sm.R, n, cfg.subjet_norm, make_subjet_moment_label(sm.R, n, cfg.subjet_norm)));
        }
    }

    return basis;
}

// =====================================================================
// Input-requirement query + evaluation
// =====================================================================
// Which inputs must the reader load for a given basis?
struct BasisInputs {
    bool          constituents = false;  // any EEC term present?
    std::set<int> subjet_rtags;          // stored subjet radii needed (rtags)
};

inline BasisInputs basis_inputs(const Basis& basis) {
    BasisInputs req;
    for (const std::unique_ptr<BasisFunction>& b : basis) {
        if (b->needs_constituents()) req.constituents = true;
        b->collect_radii(req.subjet_rtags);
    }
    return req;
}

// Evaluate every basis function for one jet -> length-nphys moment vector.
inline std::vector<double> evaluate_basis(const Basis& basis, const JetData& jet) {
    std::vector<double> g(basis.size(), 0.0);
    for (size_t j = 0; j < basis.size(); ++j) g[j] = basis[j]->evaluate(jet);
    return g;
}

// A compact machine-readable description of the basis (stored in metadata).
inline std::string basis_signature(const BasisConfig& cfg) {
    std::string s;
    if (cfg.use_eec) {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "eec[%zu,norm=%.3g]+",
                      cfg.eec_terms.size(), cfg.eec_norm);
        s += buf;
    }
    for (const SubjetMomentSpec& sm : cfg.subjet_moments) {
        char buf[96];
        std::string pw;
        for (size_t i = 0; i < sm.powers.size(); ++i) {
            char pb[24];
            std::snprintf(pb, sizeof(pb), "%s%.3g",
                          i ? "," : "", sm.powers[i]);
            pw += pb;
        }
        std::snprintf(buf, sizeof(buf), "sjmom_R%.2f[%s,norm=%.3g]+", sm.R, pw.c_str(), cfg.subjet_norm);
        s += buf;
    }
    if (!s.empty() && s.back() == '+') s.pop_back();
    return s;
}