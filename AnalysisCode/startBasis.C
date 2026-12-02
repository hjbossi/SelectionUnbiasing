// startBasis.C: file to plot the initial basis and see the effect of a pT shift on these distirbutions
// Hannah Bossi, <hannah.bossi@cern.ch>
// December 19th, 2025

// Include guard: driveBins.C now pulls this file in via
// #include "startBasis.C" (needed so startBasis(...) resolves at Cling's
// compile time -- see driveBins.C's own comment). Without a guard, if this
// file ends up included more than once in the same translation unit --
// e.g. ROOT's own macro-autoloading also pulling it in by its
// file-name/function-name match -- every top-level function here
// (GetFiles, FillChain, startBasis, ...) gets defined twice, which is the
// "redefinition of 'GetFiles'" / "redefinition of 'FillChain'" error.
#ifndef STARTBASIS_C_INCLUDED
#define STARTBASIS_C_INCLUDED

#include <TFile.h>
#include <TObjString.h>
#include <TChain.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TTreeReaderArray.h>

#include <TH1D.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TString.h>
#include <TEnv.h>

#include <TSystem.h>
#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <TList.h>

#include "basis_functions.h"   // default_eec_terms() / write_eec_terms_csv(): bootstrap grid for a new bin's EEC terms CSV

#include <vector>
#include <string>
#include <iostream>
#include <random>
#include <algorithm>
#include <cmath>
#include <memory>

using namespace std;

// ----------------------------------------------------
// get the files from a specified input directory
void GetFiles(char const *input, vector<string> &files) {
  TSystemDirectory dir(input, input);
  TList *list = dir.GetListOfFiles();

  if (list) {
    TSystemFile *file;
    string fname;
    TIter next(list);
    while ((file = (TSystemFile *)next())) {
      fname = file->GetName();

      if (file->IsDirectory() && (fname.find(".") == string::npos)) {
        string newDir = string(input) + fname + "/";
        GetFiles(newDir.c_str(), files);
      } else if ((fname.find(".root") != string::npos)) {
        files.push_back(string(input) + fname);
        cout << files.back() << endl;
      }
    }
  }
}

// ----------------------------------------------------
// Fill a TChain from the specified files
void FillChain(TChain &chain, vector<string> &files) {
  for (auto &file : files) {
    chain.Add(file.c_str());
  }
}

// ----------------------------------------------------
// Log-normal X keep probability (biasType = 1, see BIAS.md):
//   D(pT) = exp[-(ln pT - mu)^2 / (2 sigma^2)] / (sqrt(2 pi) sigma pT),
// divided by its maximum (at the mode pT* = exp(mu - sigma^2)) so that it is
// a probability in [0,1], then multiplied by an overall amplitude `norm`:
//   w(pT) = norm * D(pT) / D(pT*),   0 < norm <= 1.
// norm = 1: w = 1 at the mode, the strongest bias this shape can give.
// norm < 1: same shape, scaled down, so fewer X jets are dropped (weaker
//   bias). The biased/unbiased ratio is (w + 2 - k)/2 with k = <w>_X, so its
//   deviation from 1 scales with norm.
// Capped at 1 so it is always a valid probability.
// pt in GeV; mu, sigma are the mean and width of ln(pT/GeV).
inline double lognormalBiasWeight(double pt, double mu, double sigma, double norm = 1.0) {
  if (pt <= 0.0 || sigma <= 0.0 || norm <= 0.0) return 0.0;
  const double lx = std::log(pt) - mu;
  const double w = norm * std::exp(-lx * lx / (2.0 * sigma * sigma) - std::log(pt) + mu - 0.5 * sigma * sigma);
  return (w > 1.0) ? 1.0 : w;
}

// ----------------------------------------------------
// Particle-removal energy loss (biasType = 3, see BIAS.md and eloss_bias.ipynb).
// ln erfc(x): std::erfc where it does not underflow, else the Numerical Recipes
// form erfc(x) = t exp(-x^2 + poly(t)), t = 1/(1 + x/2) (relative error < 1.2e-7).
inline double elossLogErfc(double x) {
  if (std::isinf(x)) return (x > 0) ? -INFINITY : std::log(2.0);
  if (x < 25.0) return std::log(std::erfc(x));
  static const double c[10] = {-1.26551223, 1.00002368, 0.37409196, 0.09678418, -0.18628806,
                               0.27886807, -1.13520398, 1.48851587, -0.82215223, 0.17087277};
  const double t = 1.0 / (1.0 + 0.5 * x);
  double poly = 0.0;
  for (int i = 9; i >= 0; --i) poly = poly * t + c[i];
  return std::log(t) - x * x + poly;
}

// ln Q(E, eps): Q = 1/2 erfc( ln[eps E / ((E - eps) epsBar)] / (sqrt2 sigma) ),
// the probability that the removed energy is above eps (logit-normal).
inline double elossLogQ(double E, double eps, double epsBar, double sigma) {
  if (eps <= 0.0) return 0.0;
  if (eps >= E) return -INFINITY;
  const double x = std::log(eps * E / ((E - eps) * epsBar)) / (std::sqrt(2.0) * sigma);
  return std::log(0.5) + elossLogErfc(x);
}

// Jet pT, eta, phi, mass from massless constituents idx of (cpt, ceta, cphi).
struct ElossKin { double pt, eta, phi, mass; };
inline ElossKin elossKinematics(const std::vector<double>& cpt, const std::vector<double>& ceta,
                                const std::vector<double>& cphi, const std::vector<int>& idx,
                                size_t first = 0) {
  double px = 0, py = 0, pz = 0, en = 0;
  for (size_t k = first; k < idx.size(); ++k) {
    const int i = idx[k];
    px += cpt[i] * std::cos(cphi[i]);
    py += cpt[i] * std::sin(cphi[i]);
    pz += cpt[i] * std::sinh(ceta[i]);
    en += cpt[i] * std::cosh(ceta[i]);
  }
  const double pt = std::hypot(px, py);
  return {pt, std::asinh(pz / pt), std::atan2(py, px), std::sqrt(std::max(en * en - pt * pt - pz * pz, 0.0))};
}

// ----------------------------------------------------
// Plotting backend, chosen with the environment variable UNBIAS_PLOTTER
// (used by driveBins.C / driveBinsLognormal.C, see SETUP.md):
//   root (default)  ROOT draws the plots, into plotsDir/root
//   matplotlib      plot_mpl.py draws them, into plotsDir/mpl (no ROOT plots)
//   both            both of the above
// The Python interpreter is $UNBIAS_PYTHON, default python3.
inline TString unbiasPlotter() {
  const char* p = gSystem->Getenv("UNBIAS_PLOTTER");
  TString s = (p && p[0]) ? p : "root";
  if (s != "root" && s != "matplotlib" && s != "both") {
    std::cerr << "UNBIAS_PLOTTER=" << s << " not understood (root, matplotlib or both); using root" << std::endl;
    s = "root";
  }
  return s;
}

// plotDir argument for startBasis(): plotsDir/root, or empty (= no ROOT plot) in matplotlib mode.
inline TString unbiasRootPlotDir(const TString& plotsDir) {
  return (unbiasPlotter() == "matplotlib") ? TString("") : plotsDir + "/root";
}

// Draw the startBasis plot of outFile with plot_mpl.py, if UNBIAS_PLOTTER asks for it.
inline void unbiasMplStartBasisPlot(const TString& outFile, const TString& plotsDir) {
  const TString mode = unbiasPlotter();
  if (mode == "root") return;
  const TString dir = plotsDir + "/mpl";
  const char* py = gSystem->Getenv("UNBIAS_PYTHON");
  const TString cmd = Form("%s plot_mpl.py startbasis %s --plot-dir %s",
                           (py && py[0]) ? py : "python3", outFile.Data(), dir.Data());
  if (gSystem->Exec(cmd) != 0)
    std::cerr << "warning: matplotlib plot failed: " << cmd << std::endl;
}

// ----------------------------------------------------

// Basis CSV files (EEC and subjet terms) live in Input/, next to Output/. A bare
// file name (no '/') is taken from there; a path is used as given. Paths are
// relative to AnalysisCode/, where the drivers and unbias_weights run.
const char* kBasisInputDir = "../Input";
std::string basisInputPath(const char* name) {
  const std::string s = name ? name : "";
  if (s.empty() || s.find('/') != std::string::npos) return s;
  return std::string(kBasisInputDir) + "/" + s;
}

// Writes the shared analysis config (bin, basis CSV files, basis options) to
// configFile; called by startBasis() and, to reuse existing trees with a new
// basis, by driveBinsEloss.C (UNBIAS_TREES_FROM). Returns false on error.
bool writeUnbiasingConfig(const char* configFile, double pTLow, double pTHigh, double binCenter,
                          const char* subjetTermsFile, const char* eecTermsFile,
                          const char* basisOptions) {
  const double binCenterUsed = (binCenter > 0.0) ? binCenter : 0.5 * (pTLow + pTHigh);

  // -----------------------------
  // Per-bin subjet terms + EEC term grid
  // -----------------------------
  // subjetTermsFile / eecTermsFile are this bin's subjet (R, n) and
  // EEC (A, B, m, E) CSV files (see basisInputPath); if one is left empty, its compiled default
  // (default_subjet_moments() / default_eec_terms()) is written to a file
  // next to configFile, so a new bin starts from a sane basis that can then
  // be hand-edited. Both are read back strictly by unbias_weights.cc --
  // there is no hard-coded fallback downstream.
  std::string base = configFile;
  {
    const std::string suffix = ".env";
    if (base.size() > suffix.size() &&
        base.compare(base.size() - suffix.size(), suffix.size(), suffix) == 0)
      base = base.substr(0, base.size() - suffix.size());
  }
  std::string subjetTermsFilePath = basisInputPath(subjetTermsFile);
  if (subjetTermsFilePath.empty()) {
    subjetTermsFilePath = base + "_subjet_terms.csv";
    write_subjet_terms_csv(subjetTermsFilePath, default_subjet_moments());
    std::cout << "No subjetTermsFile given; wrote default subjet terms to '"
              << subjetTermsFilePath << "'" << std::endl;
  }
  std::string eecTermsFilePath = basisInputPath(eecTermsFile);
  if (eecTermsFilePath.empty()) {
    eecTermsFilePath = base + "_eec_terms.csv";
    write_eec_terms_csv(eecTermsFilePath, default_eec_terms());
    std::cout << "No eecTermsFile given; wrote default EEC term grid to '"
              << eecTermsFilePath << "'" << std::endl;
  }

  for (const std::string& f : {subjetTermsFilePath, eecTermsFilePath})
    if (gSystem->AccessPathName(f.c_str())) {
      std::cerr << "writeUnbiasingConfig: basis file '" << f << "' not found" << std::endl;
      return false;
    }

  {
    TEnv config(configFile);
    config.SetValue("Unbiasing.BinCenter", binCenterUsed);
    config.SetValue("Unbiasing.PtLow", pTLow);
    config.SetValue("Unbiasing.PtHigh", pTHigh);
    config.SetValue("Unbiasing.SubjetTermsFile", subjetTermsFilePath.c_str());
    config.SetValue("Unbiasing.EECTermsFile", eecTermsFilePath.c_str());
    for (const char* key : {"EECPairs", "EECLogArg", "SubjetAlgorithm", "SubjetRadiusScale"})
      config.SetValue(Form("Unbiasing.%s", key), "");   // cleared, then set below if given
    {
      TString opts(basisOptions ? basisOptions : "");
      TObjArray* items = opts.Tokenize(";");
      for (int i = 0; i < items->GetEntries(); ++i) {
        TString kv = ((TObjString*)items->At(i))->GetString().Strip(TString::kBoth);
        const int eq = kv.Index("=");
        if (eq <= 0) { std::cerr << "startBasis: basisOptions item '" << kv << "' is not Key=Value" << std::endl; continue; }
        TString key = kv(0, eq), value = kv(eq + 1, kv.Length());
        key = key.Strip(TString::kBoth);
        value = value.Strip(TString::kBoth);
        config.SetValue("Unbiasing." + key, value.Data());
      }
      delete items;
    }
    config.SaveLevel(kEnvLocal);
    std::cout << "Wrote shared analysis config to '" << configFile << "'"
              << "  (BinCenter=" << binCenterUsed
              << ", PtLow=" << pTLow << ", PtHigh=" << pTHigh
              << ", SubjetTermsFile=" << subjetTermsFilePath
              << ", EECTermsFile=" << eecTermsFilePath << ")" << std::endl;
  }

  return true;
}

// main function
void startBasis(const char* inputDir = "/path/to/MCOutput/",  // no sensible default: always pass your own
                const char* outFile  = "startBasis_output.root",
                double pTLow = 100,
                double pTHigh = 140,
                double p = 8.0,
                double d = 0.1,
                unsigned rngSeed = 12345,
                // Shared analysis configuration, written out below so the
                // rest of the chain (unbias_weights.cc, plot_unbias_weights.cc)
                // never has to hard-code these numbers. binCenter <= 0 means
                // "derive it from the pT window" (the midpoint); pass a
                // positive value to set it explicitly instead.
                double binCenter = -1.0,
                const char* configFile = "unbiasing_config.env",
                // Per-bin basis configuration -- lets the subjet (R, n) terms
                // and the full EEC (A,B,m,E) term grid vary per pT bin
                // instead of being fixed once in basis_functions.h. Both
                // paths are written into configFile and read back strictly
                // (no hard-coded fallback) by unbias_weights.cc via
                // read_subjet_terms_csv() / read_eec_terms_from_config().
                // Path to a small per-bin CSV file (header "R,n", one subjet
                // radius and pT power per row) holding this bin's subjet
                // terms, e.g. subjet_basis.csv (in ../Input, see basisInputPath). Leave empty to auto-generate
                // one next to configFile from default_subjet_moments().
                const char* subjetTermsFile = "",
                // Path to a small per-bin CSV file (header "A,B,m,E", one
                // term per row) holding this bin's full EEC term grid. Leave
                // empty to auto-generate one next to configFile from the
                // compiled default_eec_terms() grid, which you can then
                // hand-edit for this bin.
                const char* eecTermsFile = "",
                // Directory for the plots this macro saves (created if
                // missing). Output ROOT/config files go wherever outFile /
                // configFile point.
                const char* plotDir = ".",
                // X-jet bias shape (see BIAS.md):
                //   biasType = 0: power law in pT with parameters p, d (default);
                //   biasType = 1: log-normal in pT with lnMu, lnSigma, lnNorm
                //                 (p and d are then ignored).
                int biasType = 0,
                double lnMu = 4.733,     // mean of ln(pT/GeV)
                double lnSigma = 0.12,   // width of ln(pT/GeV)
                // Amplitude of the log-normal keep probability (its maximum
                // value), in (0,1]. 1 = strongest bias for this shape;
                // smaller values give a weaker bias with the same shape.
                double lnNorm = 1.0,
                // How the reference and biased samples are built from the
                // jets in the window (see BIAS.md). w = keep probability above.
                //   fillMode = 0: partly biased (default). Every jet is both an
                //                 X and a Y jet. Reference = X u Y; biased =
                //                 kept X u Y', Y' drawn from Y up to the
                //                 reference size.
                //   fillMode = 1: fully biased. Reference = all jets; biased =
                //                 the kept jets (no jet repeated, smaller sample).
                //   biasType = 3: 0 = particles removed (default); 1 = no
                //                 removal: the same jets (selected on the pT
                //                 after the loss) kept whole, with their
                //                 original pT, as for biasType = 2.
                //   Ignored for biasType = 2.
                int fillMode = 0,
                // biasType = 2 only (quenching, see BIAS.md): every jet loses
                // eps = omegaC * exp(lnMu + lnSigma * g), g ~ N(0,1), i.e.
                // eps/omegaC follows the log-normal of Arleo, JHEP 11 (2002) 044,
                // Eq. (3.7), with lnMu, lnSigma its mu, sigma. omegaC in GeV.
                double omegaC = 62.5,
                // biasType = 3 only (particle removal, see BIAS.md): every jet
                // loses random particles, each removed with probability
                // g = Q(E, eps + s)/Q(E, eps), until one is kept; Q is the
                // logit-normal survival function with scale epsBar (GeV) and
                // width lnSigma. Reference = original pT in the window; biased
                // = pT of the remaining particles in the window.
                double epsBar = 10.0,
                // Basis options written to configFile as Unbiasing.<Key> = <Value>,
                // "Key=Value;Key=Value" (see read_basis_options() in
                // basis_functions.h). Empty: none written (original basis).
                const char* basisOptions = "") {

  if (biasType < 0 || biasType > 3) {
    std::cerr << "startBasis: biasType = " << biasType << " is not 0, 1, 2 or 3 (see BIAS.md)" << std::endl;
    return;
  }
  if (biasType == 3 && !(epsBar > 0.0 && lnSigma > 0.0)) {
    std::cerr << "startBasis: particle removal needs epsBar > 0 and lnSigma > 0" << std::endl;
    return;
  }
  if (biasType != 2 && fillMode != 0 && fillMode != 1) {
    std::cerr << "startBasis: fillMode = " << fillMode << " is not 0 or 1 (see BIAS.md)" << std::endl;
    return;
  }
  if (biasType == 2 && !(omegaC > 0.0 && lnSigma > 0.0)) {
    std::cerr << "startBasis: quenching needs omegaC > 0 and lnSigma > 0" << std::endl;
    return;
  }

  // config
  const char* treeName = "tgenBefore";

  // -----------------------------
  // Shared analysis configuration
  // -----------------------------
  // This is the single place the pT bin (and hence the natural momentum
  // scale used to normalize the basis functions downstream) is defined.
  // Write it once, here, into a small TEnv resource file that every other
  // tool in the chain reads back (see read_bin_center() in
  // basis_functions.h) instead of hard-coding the number (previously
  // 120.0, duplicated in three separate places).
  if (!writeUnbiasingConfig(configFile, pTLow, pTHigh, binCenter, subjetTermsFile, eecTermsFile, basisOptions))
    return;

  std::vector<string> files;
  GetFiles(inputDir, files);

  TChain chain(treeName);
  FillChain(chain, files);

  cout << "Total entries in chain: "
       << chain.GetEntries() << endl;
  if (chain.GetEntries() == 0) {
    std::cerr << "startBasis: no entries found in tree '" << treeName
              << "' under input directory '" << inputDir
              << "' -- check the path (it must contain the .root files)." << std::endl;
    return;
  }

  // -----------------------------
  // TTreeReader setup
  // -----------------------------
  TTreeReader reader(&chain);

  TTreeReaderValue<Int_t>    nJets(reader, "nJets");
  TTreeReaderArray<Float_t> pt(reader, "pt");
  TTreeReaderArray<Float_t> eta(reader, "eta");
  TTreeReaderArray<Float_t> phi(reader, "phi");
  TTreeReaderArray<Float_t> mass(reader, "mass");
  TTreeReaderValue<Float_t> weight(reader, "weight");
  TTreeReaderValue<std::vector<std::vector<double>>> const_pt(reader, "const_pt");
  TTreeReaderValue<std::vector<std::vector<double>>> const_eta(reader, "const_eta");
  TTreeReaderValue<std::vector<std::vector<double>>> const_phi(reader, "const_phi");

  // -----------------------------
  // Subjet radius scan: forward the precomputed C/A subjets from ppjets_root.cc
  // -----------------------------
  // ppjets_root.cc stores subjets over R = 0.01..0.20 in branches
  // "subjet_pt_R0pXX" (vector<vector<double>>, indexed [jet][subjet]).  For each
  // such branch present in the input we set up a reader and, below, a matching
  // per-jet "subjet_pt_R0pXX" output branch (vector<double>) on the flat trees
  // — mirroring how const_pt/eta/phi are propagated.  Radii absent from the
  // input (e.g. older ntuples) are skipped, so base behaviour is unchanged when
  // the branches don't exist.
  const int nRadiiScan = 20;
  chain.LoadTree(0);  // make the branch list available for the presence check
  std::vector<std::string> subjet_names;
  std::vector<std::unique_ptr<TTreeReaderValue<std::vector<std::vector<double>>>>> subjet_in;
  for (int iR = 0; iR < nRadiiScan; ++iR) {
    std::string bname = Form("subjet_pt_R0p%02d", iR + 1);
    if (!chain.GetBranch(bname.c_str())) continue;   // radius not in this input
    subjet_names.push_back(bname);
    subjet_in.emplace_back(
      std::make_unique<TTreeReaderValue<std::vector<std::vector<double>>>>(
        reader, subjet_names.back().c_str()));
  }
  const size_t nSubR = subjet_names.size();
  std::cout << "Forwarding " << nSubR << " subjet_pt_R0pXX branch(es)" << std::endl;


  // Histograms
  // pT window +- 10 GeV in 0.6 GeV bins (90-150 GeV, 100 bins for the 100-140 window)
  // Quenching (biasType 2): the biased jets have a true pT above the window,
  // so the range goes up to pTHigh + 200 GeV.
  const double ptMin = pTLow - 10.0;
  const double ptMax = pTHigh + ((biasType == 2 || (biasType == 3 && fillMode == 1)) ? 200.0 : 10.0);
  const int nBins = (int)std::lround((ptMax - ptMin) / 0.6);
  TH1D* hPtX  = new TH1D("hPtX", "; #it{p}_{T} (GeV); d#it{N}/d#it{p}_{T}", nBins, ptMin, ptMax);
  TH1D* hPtY = new TH1D("hPtY","; #it{p}_{T} (GeV); d#it{N}/d#it{p}_{T}", nBins, ptMin, ptMax);

  // Quenching (biasType 2): the whole spectrum before and after the energy
  // loss (all jets with |eta| < 2.4), 5 GeV bins.
  TH1D* hPtVacuum   = new TH1D("hPtVacuum",   "; #it{p}_{T} (GeV); d#it{N}/d#it{p}_{T}", 140, 0.0, 700.0);
  TH1D* hPtQuenched = new TH1D("hPtQuenched", "; #it{p}_{T} (GeV); d#it{N}/d#it{p}_{T}", 140, 0.0, 700.0);

  hPtX->SetLineColor(kBlack);
  hPtY->SetLineColor(kRed);
  hPtX->SetLineWidth(2);
  hPtY->SetLineWidth(2);

  // -----------------------------
  // Output trees (per-jet)
  // -----------------------------
  TFile fout(outFile, "RECREATE");
  TTree *tX = new TTree("tX", "biased X jets (raw)");
  TTree *tY = new TTree("tY", "biased Y jets (raw, windowed)");
  TTree *tYp = new TTree("tYprime", "Y' sample (oversampled)");
  TTree *tRef = new TTree("tRef", "reference sample (X + Y)");
  TTree *tBiased = new TTree("tBiased", "biased sample (X + Y')");
  TTree *tPP = new TTree("tPP", "unbiased sample (X + Y)"); // backward compat

  float out_pt = 0.0f;
  float out_pt_raw = 0.0f;
  float out_pt_shifted = 0.0f;
  float out_eta = 0.0f;
  float out_phi = 0.0f;
  float out_mass = 0.0f;
  float out_weight = 1.0f;
  int out_source = 0; // 0 = X, 1 = Y, 2 = Y'
  std::vector<double> out_const_pt;
  std::vector<double> out_const_eta;
  std::vector<double> out_const_phi;
  // one per-jet subjet-pT vector per forwarded radius (indices align with
  // subjet_names).  Fixed size => &out_subjet_pt[r] stays valid for the whole
  // run, so the branch addresses below never dangle.
  std::vector<std::vector<double>> out_subjet_pt(nSubR);
  float out_eloss = 0.0f;   // biasType 3: scalar pT removed
  int out_nremoved = 0;     // biasType 3: number of particles removed

  auto setup_tree = [&](TTree *t) {
    if (biasType == 3) {
      t->Branch("eloss", &out_eloss, "eloss/F");
      t->Branch("nremoved", &out_nremoved, "nremoved/I");
    }
    t->Branch("pt", &out_pt, "pt/F");
    t->Branch("pt_raw", &out_pt_raw, "pt_raw/F");
    t->Branch("pt_shifted", &out_pt_shifted, "pt_shifted/F");
    t->Branch("eta", &out_eta, "eta/F");
    t->Branch("phi", &out_phi, "phi/F");
    t->Branch("mass", &out_mass, "mass/F");
    t->Branch("weight", &out_weight, "weight/F");
    t->Branch("source", &out_source, "source/I");
    t->Branch("const_pt", &out_const_pt);
    t->Branch("const_eta", &out_const_eta);
    t->Branch("const_phi", &out_const_phi);
    for (size_t r = 0; r < nSubR; ++r)
      t->Branch(subjet_names[r].c_str(), &out_subjet_pt[r]);
  };
  setup_tree(tX);
  setup_tree(tY);
  setup_tree(tYp);
  setup_tree(tRef);
  setup_tree(tBiased);
  setup_tree(tPP);

  struct JetRec {
    float pt;
    float pt_raw;
    float pt_shifted;
    float eta;
    float phi;
    float mass;
    float weight;
    std::vector<double> const_pt;
    std::vector<double> const_eta;
    std::vector<double> const_phi;
    std::vector<std::vector<double>> subjet_pt;  // per forwarded radius
  };
  // the jet currently held in the out_* branch variables
  auto current_rec = [&]() {
    JetRec rec;
    rec.pt = out_pt;
    rec.pt_raw = out_pt_raw;
    rec.pt_shifted = out_pt_shifted;
    rec.eta = out_eta;
    rec.phi = out_phi;
    rec.mass = out_mass;
    rec.weight = out_weight;
    rec.const_pt = out_const_pt;
    rec.const_eta = out_const_eta;
    rec.const_phi = out_const_phi;
    rec.subjet_pt = out_subjet_pt;   // copy all forwarded radii
    return rec;
  };
  std::vector<JetRec> y_cache;       // Y jets, the fill-up pool for Y' (fillMode 0 and 1)
  std::mt19937 rng(rngSeed);
  std::uniform_real_distribution<double> uni01(0.0, 1.0);
  std::normal_distribution<double> gaus01(0.0, 1.0);

  // biasType 3 diagnostics, for every jet with pT > pTLow (see eloss_bias.ipynb):
  // tEloss per jet, and the pT of all / removed constituents.
  // V = Q(eps) - u [Q(eps) - Q(eps + s_stop)] must be uniform; u comes from its
  // own generator, so the removal itself does not depend on pTLow.
  TTree* tEloss = nullptr;
  TH1D* hConstAll = nullptr;
  TH1D* hConstRemoved = nullptr;
  float d_E = 0, d_eps = 0, d_sstop = 0, d_ptold = 0, d_ptnew = 0, d_w = 0, d_V = 0;
  int d_nrem = 0, d_nconst = 0;
  std::mt19937 rngDiag(rngSeed + 1);
  if (biasType == 3) {
    tEloss = new TTree("tEloss", "particle removal, every jet with pT > pTLow");
    tEloss->Branch("E", &d_E, "E/F");                 // scalar sum of the constituent pT
    tEloss->Branch("eps", &d_eps, "eps/F");           // pT removed
    tEloss->Branch("nremoved", &d_nrem, "nremoved/I");
    tEloss->Branch("nconst", &d_nconst, "nconst/I");
    tEloss->Branch("s_stop", &d_sstop, "s_stop/F");   // pT of the kept particle that stopped the loop
    tEloss->Branch("pt_old", &d_ptold, "pt_old/F");
    tEloss->Branch("pt_new", &d_ptnew, "pt_new/F");
    tEloss->Branch("weight", &d_w, "weight/F");
    tEloss->Branch("V", &d_V, "V/F");
    std::vector<double> e(51);
    for (int i = 0; i <= 50; ++i) e[i] = std::pow(10.0, -2.0 + 5.0 * i / 50.0);   // 0.01 - 1000 GeV
    hConstAll = new TH1D("hConstAll", "; constituent #it{p}_{T} (GeV); constituents", 50, e.data());
    hConstRemoved = new TH1D("hConstRemoved", "; constituent #it{p}_{T} (GeV); removed constituents", 50, e.data());
    std::cout << "Particle removal: epsBar=" << epsBar << " GeV, sigma=" << lnSigma << std::endl;
  }
  if (biasType == 2) {
    const double meanEps = omegaC * std::exp(lnMu + 0.5 * lnSigma * lnSigma);
    std::cout << "Quenching: eps/omegaC log-normal, mu=" << lnMu << " sigma=" << lnSigma
              << ", omegaC=" << omegaC << " GeV, <eps>=" << meanEps << " GeV" << std::endl;
  }

  // -----------------------------
  // Event loop
  // -----------------------------
  Long64_t iev = 0;
  while (reader.Next()) {

    if (iev % 100000 == 0)
      cout << "On event " << iev << endl;

    ++iev;

    for (int j = 0; j < *nJets; ++j) {

      double ptRaw = pt[j];
      if (ptRaw <= 0) continue;
      // realistic eta cut
      if(eta[j] < -2.4 || eta[j] > 2.4) continue;

      // gather this jet's forwarded subjets (all present radii) once per jet.
      // Element-wise assignment keeps the outer vector (and thus the branch
      // addresses set up above) from reallocating.
      for (size_t r = 0; r < nSubR; ++r) {
        const std::vector<std::vector<double>>* sj = subjet_in[r]->Get();
        out_subjet_pt[r] = (sj && j < (int)sj->size())
                           ? (*sj)[j] : std::vector<double>();
      }

      // ---- Quenching (biasType 2) ----
      // Every jet loses eps (log-normal in eps/omegaC). Reference = jets with
      // the true pT in the window; biased = jets with the quenched pT
      // pT - eps in the window, stored with their true pT and substructure
      // (pt_shifted = quenched pT). The two samples overlap and differ in size.
      if (biasType == 2) {
        const double ptQ = ptRaw - omegaC * std::exp(lnMu + lnSigma * gaus01(rng));
        hPtVacuum->Fill(ptRaw, *weight);
        if (ptQ > 0.0) hPtQuenched->Fill(ptQ, *weight);
        const bool inRef    = (pTLow < ptRaw) && (ptRaw < pTHigh);
        const bool inBiased = (pTLow < ptQ) && (ptQ < pTHigh);
        if (!inRef && !inBiased) continue;
        out_pt = ptRaw;
        out_pt_raw = ptRaw;
        out_pt_shifted = ptQ;
        out_eta = eta[j];
        out_phi = phi[j];
        out_mass = mass[j];
        out_weight = *weight;
        out_const_pt = (*const_pt)[j];
        out_const_eta = (*const_eta)[j];
        out_const_phi = (*const_phi)[j];
        out_source = 0;
        if (inRef) {
          hPtX->Fill(ptRaw, *weight);
          tX->Fill();
          tRef->Fill();
          tPP->Fill();
        }
        if (inBiased) tBiased->Fill();
        continue;
      }

      // ---- Particle removal (biasType 3) ----
      // Walk through the constituents in a random order (= picking a random
      // remaining particle each time); particle s is removed with probability
      // g = Q(E, eps + s)/Q(E, eps), eps = pT removed so far, E = sum of the
      // constituent pT; the first particle kept ends the loop (g = 0 for the
      // last one, so at least one stays). The jet is then rebuilt from the
      // remaining (massless) constituents.
      if (biasType == 3) {
        const std::vector<double>& cp = (*const_pt)[j];
        const std::vector<double>& ce = (*const_eta)[j];
        const std::vector<double>& cf = (*const_phi)[j];
        const size_t n = cp.size();
        if (n == 0) continue;
        std::vector<int> order(n);
        for (size_t k = 0; k < n; ++k) order[k] = (int)k;
        std::shuffle(order.begin(), order.end(), rng);
        double E = 0.0;
        for (double s : cp) E += s;
        double eps = 0.0;
        size_t nrem = 0;
        for (; nrem < n; ++nrem) {
          const double after = (nrem == n - 1) ? E : eps + cp[order[nrem]];
          const double lg = elossLogQ(E, after, epsBar, lnSigma) - elossLogQ(E, eps, epsBar, lnSigma);
          if (!(std::log(uni01(rng)) < lg)) break;   // kept: stop
          eps = after;
        }
        const ElossKin k0 = elossKinematics(cp, ce, cf, order);         // all particles
        const ElossKin k1 = elossKinematics(cp, ce, cf, order, nrem);   // remaining ones
        hPtVacuum->Fill(ptRaw, *weight);
        hPtQuenched->Fill(k1.pt, *weight);

        if (ptRaw > pTLow) {
          d_E = E; d_eps = eps; d_nrem = (int)nrem; d_nconst = (int)n;
          d_sstop = cp[order[nrem]]; d_ptold = ptRaw; d_ptnew = k1.pt; d_w = *weight;
          const double q0 = std::exp(elossLogQ(E, eps, epsBar, lnSigma));
          const double q1 = std::exp(elossLogQ(E, eps + d_sstop, epsBar, lnSigma));
          d_V = q0 - uni01(rngDiag) * (q0 - q1);
          tEloss->Fill();
          for (size_t k = 0; k < n; ++k) {
            hConstAll->Fill(cp[order[k]]);
            if (k < nrem) hConstRemoved->Fill(cp[order[k]]);
          }
        }

        out_weight = *weight;
        out_source = 0;
        // reference: original jet, all particles (mass from massless constituents, as for the biased jets)
        if ((pTLow < ptRaw) && (ptRaw < pTHigh)) {
          out_pt = ptRaw; out_pt_raw = ptRaw; out_pt_shifted = ptRaw;
          out_eta = eta[j]; out_phi = phi[j]; out_mass = k0.mass;
          out_eloss = 0.0f; out_nremoved = 0;
          out_const_pt = cp; out_const_eta = ce; out_const_phi = cf;
          hPtX->Fill(ptRaw, *weight);
          tX->Fill();
          tRef->Fill();
          tPP->Fill();
        }
        // fillMode 1 (no removal, for comparison): the same jets as below, selected on
        // the pT after the loss, but kept whole, with their original pT and particles
        if (fillMode == 1 && (pTLow < k1.pt) && (k1.pt < pTHigh)) {
          out_pt = ptRaw; out_pt_raw = ptRaw; out_pt_shifted = k1.pt;
          out_eta = eta[j]; out_phi = phi[j]; out_mass = k0.mass;
          out_eloss = eps; out_nremoved = (int)nrem;
          out_const_pt = cp; out_const_eta = ce; out_const_phi = cf;
          tBiased->Fill();
        }
        // biased: the remaining particles, pT after the loss in the window
        if (fillMode == 0 && (pTLow < k1.pt) && (k1.pt < pTHigh)) {
          out_pt = k1.pt; out_pt_raw = ptRaw; out_pt_shifted = k1.pt;
          out_eta = k1.eta; out_phi = k1.phi; out_mass = k1.mass;
          out_eloss = eps; out_nremoved = (int)nrem;
          out_const_pt.clear(); out_const_eta.clear(); out_const_phi.clear();
          for (size_t k = nrem; k < n; ++k) {
            out_const_pt.push_back(cp[order[k]]);
            out_const_eta.push_back(ce[order[k]]);
            out_const_phi.push_back(cf[order[k]]);
          }
          // the forwarded subjets are those of the full jet: not valid any more
          for (size_t r = 0; r < nSubR; ++r) out_subjet_pt[r].clear();
          tBiased->Fill();
        }
        continue;
      }

      // Each jet in the pT window is an X jet (source 0: downsampled into
      // the biased sample by the bias weight) and, in fillMode 0, also a Y
      // jet (source 1: unbiased, the pool for Y').
      if ((pTLow < ptRaw) && (ptRaw < pTHigh)) {
        out_pt = ptRaw;
        out_pt_raw = ptRaw;
        out_pt_shifted = ptRaw;
        out_eta = eta[j];
        out_phi = phi[j];
        out_mass = mass[j];
        out_weight = *weight;
        out_const_pt = (*const_pt)[j];
        out_const_eta = (*const_eta)[j];
        out_const_phi = (*const_phi)[j];

        // ---- X jet ----
        hPtX->Fill(ptRaw, *weight);
        out_source = 0;
        tX->Fill();
        tRef->Fill();
        tPP->Fill();

        // Downsample X with probability = biasWeight
        // (log-normal if biasType == 1, else the original power law).
        const double ptL_p   = std::pow(pTLow, p);
        const double ptH_p   = std::pow(pTHigh, p);
        const double ptRaw_p = std::pow(ptRaw, p);
        const double biasWeight = (biasType == 1)
            ? lognormalBiasWeight(ptRaw, lnMu, lnSigma, lnNorm)
            : (ptL_p - ptH_p * d + (-1.0 + d) * ptRaw_p) / (ptL_p - ptH_p);
        if (uni01(rng) < biasWeight) tBiased->Fill();

        // ---- Y jet (fillMode 0 only) ----
        if (fillMode == 0) {
          hPtY->Fill(ptRaw, *weight);
          out_source = 1;
          tY->Fill();
          tRef->Fill();
          tPP->Fill();
          y_cache.push_back(current_rec());
        }
      }
    }
  }

  // fillMode 0: fill the biased sample up to the reference size with Y', drawn
  // with replacement from Y. fillMode 1: no fill-up (y_cache is empty).
  const std::vector<JetRec> &pool = y_cache;
  if (!pool.empty()) {
    const size_t desired_total = static_cast<size_t>(tRef->GetEntries());
    const size_t already_in = static_cast<size_t>(tBiased->GetEntries());
    const size_t yprime_count = (desired_total > already_in) ? desired_total - already_in : 0;
    std::uniform_int_distribution<size_t> uni(0, pool.size() - 1);
    for (size_t i = 0; i < yprime_count; ++i) {
      const JetRec &rec = pool[uni(rng)];
      out_pt = rec.pt;
      out_pt_raw = rec.pt_raw;
      out_pt_shifted = rec.pt_shifted;
      out_eta = rec.eta;
      out_phi = rec.phi;
      out_mass = rec.mass;
      out_weight = rec.weight;
      out_source = 2;
      out_const_pt = rec.const_pt;
      out_const_eta = rec.const_eta;
      out_const_phi = rec.const_phi;
      // element-wise restore keeps out_subjet_pt (and the branch addresses) put
      for (size_t r = 0; r < nSubR && r < rec.subjet_pt.size(); ++r)
        out_subjet_pt[r] = rec.subjet_pt[r];
      tYp->Fill();
      tBiased->Fill();
    }
  }

  // first clone pT X
  TH1D* hpTpp = (TH1D*)hPtX->Clone("hpTpp");
  // then add pT Y
  hpTpp->Add(hPtY);
  hpTpp->SetLineColor(kGreen+3);

  // build histograms from biased and reference trees to visualize the bias
  TH1D* hRef = (TH1D*)hPtX->Clone("hRef");
  hRef->Reset("ICES");
  hRef->SetTitle("; #it{p}_{T} (GeV); d#it{N}/d#it{p}_{T}");
  TH1D* hBiased = (TH1D*)hRef->Clone("hBiased");

  float tmp_pt = 0.0f;
  float tmp_w = 1.0f;

  tRef->SetBranchAddress("pt_raw", &tmp_pt);
  tRef->SetBranchAddress("weight", &tmp_w);
  for (Long64_t i = 0; i < tRef->GetEntries(); ++i) {
    tRef->GetEntry(i);
    hRef->Fill(tmp_pt, tmp_w);
  }

  tBiased->SetBranchAddress("pt_raw", &tmp_pt);
  tBiased->SetBranchAddress("weight", &tmp_w);
  for (Long64_t i = 0; i < tBiased->GetEntries(); ++i) {
    tBiased->GetEntry(i);
    hBiased->Fill(tmp_pt, tmp_w);
  }
  // fillMode 1: the biased sample is smaller than the reference; draw it with the
  // reference's integral (fillMode 0: equal sizes, so the factor is 1).
  if (hBiased->Integral() > 0) hBiased->Scale(hRef->Integral() / hBiased->Integral());
  hRef->SetLineColor(kGreen+2);
  hBiased->SetLineColor(kMagenta+2);
  hRef->SetLineWidth(3);
  hBiased->SetLineWidth(3);

  // -----------------------------
  // Plot
  // -----------------------------
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);

  TCanvas* c = new TCanvas("c", "Jet pT shift", 600, 600);
  c->SetLogy();
  c->SetTopMargin(0.05);
  c->SetLeftMargin(0.13);
  c->SetRightMargin(0.05);
  c->SetTickx(1);
  c->SetTicky(1);

  hRef->Draw("hist");
  hBiased->Draw("hist same");
  hpTpp->Draw("hist same");

  TLegend* leg = new TLegend(0.50, 0.78, 0.88, 0.88);
  leg->AddEntry(hRef, "Unbiased (X #cup Y)", "l");
  leg->AddEntry(hBiased, (biasType == 3) ? ((fillMode == 1) ? "p_{T} after loss in window, no removal" : "p_{T} after particle removal in window")
                         : (biasType == 2) ? "Quenched p_{T} in window"
                         : (fillMode == 1) ? "Fully biased" : "Partly biased (X down + Y')", "l");
  leg->SetBorderSize(0);
  leg->Draw();

  // Name the plot after outFile (startBasis_<bin>[_lognormal][_<tag>].root ->
  // jetPtShift_TChainReader_<bin>[_lognormal][_<tag>].pdf), so different bins,
  // bias shapes and input samples do not overwrite each other's plot.
  TString plotSuffix = gSystem->BaseName(outFile);
  plotSuffix.ReplaceAll(".root", "");
  plotSuffix.ReplaceAll("startBasis", "");
  if (biasType == 1 && !plotSuffix.Contains("lognormal")) plotSuffix += "_lognormal";
  if (biasType == 2 && !plotSuffix.Contains("quench")) plotSuffix += "_quench";
  if (biasType == 3 && !plotSuffix.Contains("eloss")) plotSuffix += "_eloss";
  // Empty plotDir: no ROOT plot (UNBIAS_PLOTTER=matplotlib, see unbiasRootPlotDir()).
  if (plotDir && plotDir[0]) {
    gSystem->mkdir(plotDir, kTRUE);
    c->SaveAs(Form("%s/jetPtShift_TChainReader%s.pdf", plotDir, plotSuffix.Data()));
  }

  // Save histograms and trees for downstream unbiasing.
  hPtX->Write();
  hPtY->Write();
  hpTpp->Write();
  if (biasType >= 2) {   // 3: before / after the particle removal
    hPtVacuum->Write();
    hPtQuenched->Write();
  }
  if (biasType == 3) {
    tEloss->Write();
    hConstAll->Write();
    hConstRemoved->Write();
  }
  c->Write();
  tX->Write();
  tY->Write();
  tYp->Write();
  tRef->Write();
  tBiased->Write();
  tPP->Write();

  // Analytic class weights of the notes' Eq. (5.1), w(X) = y'/(y'+y), w(Y') = y/(y'+y)
  // (fillMode 0 only; exact only for disjoint X and Y without a pT-dependent bias).
  if (!y_cache.empty()) {
    const double y = static_cast<double>(y_cache.size());
    const double yprime = static_cast<double>(tYp->GetEntries());
    TTree tW("tWeights", "analytic class weights");
    double wX_out  = yprime / (yprime + y);
    double wYp_out = y / (yprime + y);
    tW.Branch("wX", &wX_out, "wX/D");
    tW.Branch("wYprime", &wYp_out, "wYprime/D");
    tW.Fill();
    tW.Write();
  }
  // Sanity check: biased vs reference counts
  std::cout << "tRef entries: " << tRef->GetEntries()
            << "  tBiased entries: " << tBiased->GetEntries()
            << "  diff=" << (tBiased->GetEntries() - tRef->GetEntries())
            << std::endl;
  fout.Close();
}

#endif // STARTBASIS_C_INCLUDED