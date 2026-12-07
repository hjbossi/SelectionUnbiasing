// driveBinsEloss.C -- particle-removal energy loss (startBasis biasType = 3, see BIAS.md
// and eloss_bias.ipynb): every jet loses random particles, each removed with probability
// g = Q(E, eps + s)/Q(E, eps) until one is kept (Q: logit-normal with scale epsBar, width
// sigma), and is rebuilt from the remaining particles. Reference = original pT in the bin;
// biased = pT after the removal in the bin. All outputs carry "_eloss_<set>" in their names.
//
// Usage (run from the AnalysisCode/ directory):
//   root -l -b -q 'driveBinsEloss.C("/path/to/MCOutput/")'
// or with UNBIAS_INPUT_DIR set. The input needs a pTHat range above the bins (jets lose
// pT into them), e.g. MCOutput_4M_hipt (UNBIAS_PTHAT_MIN=60 UNBIAS_PTHAT_MAX=600).
//
// Named parameter sets (UNBIAS_ELOSS_PARAMS, default eb10_s1): epsBar [GeV], sigma.
// Basis variants (UNBIAS_BASIS, default orig): EEC and subjet CSV files (in ../Input) and the basis
// options written to the config (see read_basis_options() in basis_functions.h and the
// fixes in eloss_bias_closure.ipynb). Give each variant its own UNBIAS_TAG.
// UNBIAS_TREES_FROM=<sample tag>: reuse the trees of an earlier run (same parameter set)
// instead of rebuilding them, e.g. UNBIAS_TREES_FROM=4M_hipt; the trees do not depend on the
// basis. Only the configs are written, and the trees are linked under the new tag. They are
// read from UNBIAS_TREES_DIR (default ../Output/files).
// UNBIAS_FILL=1: no removal, for comparison (the same jets kept whole, with their original
// pT, see startBasis fillMode); give it its own UNBIAS_TAG, e.g. 4M_hipt_noremoval.
#include "startBasis.C"

void driveBinsEloss(const char* inputDirArg = "") {
  const char* envDir = gSystem->Getenv("UNBIAS_INPUT_DIR");
  const char* inputDir = (inputDirArg && inputDirArg[0]) ? inputDirArg
                         : (envDir && envDir[0])         ? envDir
                         : "";
  if (!inputDir[0]) {
    std::cerr << "driveBinsEloss: no input directory. Pass it as an argument or set UNBIAS_INPUT_DIR." << std::endl;
    return;
  }
  const double p = 8.0, d = 0.1;       // power-law parameters, ignored
  const unsigned rngSeed = 12345;      // same seed for every bin: the same particles are removed
  const double binCenter = -1.0;       // midpoint of the pT window
  struct BasisVariant { const char* name; const char* subjetTermsFile; const char* eecTermsFile; const char* options; };
  const BasisVariant variants[] = {
    {"orig", "subjet_basis.csv", "eec_basis.csv", ""},
    // fix1: A > 0, pairs k != l, ln(dR pT/100), anti-kT subjets at R_sub = 0.05, 0.1 scaled by 100/pT
    {"fix1", "subjet_basis_fix1.csv", "eec_basis_fix1.csv", "EECPairs=twice;EECLogArg=dR_jetpt;SubjetAlgorithm=antikt;SubjetRadiusScale=jetpt"},
    // the fix 1 changes one at a time on top of orig
    // fix2: fix1 with the basis of the notes (Table 3: 5 EEC terms; Eq. 4.26: nu = 3, 5, 7, 9 at R_sub = 0.05, 3, 5 at 0.1)
    {"fix2", "subjet_basis_fix2.csv", "eec_basis_fix2.csv", "EECPairs=twice;EECLogArg=dR_jetpt;SubjetAlgorithm=antikt;SubjetRadiusScale=jetpt"},
    // fix2_refeec: fix2 without the Table 3 EEC terms (the 15 reference terms with A > 0, eec_basis_fix1.csv)
    {"fix2_refeec", "subjet_basis_fix2.csv", "eec_basis_fix1.csv", "EECPairs=twice;EECLogArg=dR_jetpt;SubjetAlgorithm=antikt;SubjetRadiusScale=jetpt"},
    {"one_signA", "subjet_basis.csv", "eec_basis_fix1.csv", ""},
    {"one_pairs", "subjet_basis.csv", "eec_basis.csv", "EECPairs=twice"},
    {"one_log", "subjet_basis.csv", "eec_basis.csv", "EECLogArg=dR_jetpt"},
    {"one_antikt", "subjet_basis.csv", "eec_basis.csv", "SubjetAlgorithm=antikt"},
    {"one_radii", "subjet_basis_fix1.csv", "eec_basis.csv", "SubjetRadiusScale=jetpt"},
    {"one_eecnotes", "subjet_basis.csv", "eec_basis_fix2.csv", ""},
    {"one_sjnotes", "subjet_basis_fix2.csv", "eec_basis.csv", ""},
  };
  const char* envBasis = gSystem->Getenv("UNBIAS_BASIS");
  const TString basisName = (envBasis && envBasis[0]) ? envBasis : "orig";
  const BasisVariant* bv = nullptr;
  for (const BasisVariant& v : variants)
    if (basisName == v.name) bv = &v;
  if (!bv) {
    std::cerr << "driveBinsEloss: UNBIAS_BASIS=" << basisName << " is not a known variant (orig, fix1, fix2, fix2_refeec, one_signA, one_pairs, one_log, one_antikt, one_radii, one_eecnotes, one_sjnotes)" << std::endl;
    return;
  }
  const char* subjetTermsFile = bv->subjetTermsFile;   // subjet (R, n) terms, see BASIS.md
  const char* eecTermsFile = bv->eecTermsFile;         // EEC (A, B, m, E) terms, see BASIS.md
  const int biasType = 3;              // particle removal
  const char* envFill = gSystem->Getenv("UNBIAS_FILL");
  const int fillMode = (envFill && envFill[0]) ? std::atoi(envFill) : 0;   // 1 = no removal

  struct EParams { const char* name; double epsBar, sigma; };
  const EParams sets[] = {
    {"eb10_s1",   10.0, 1.0},
    {"eb20_s0p5", 20.0, 0.5},
    {"eb15_s0p7", 15.0, 0.7},   // reference runs, see eloss_bias_closure.ipynb
  };
  const char* envSet = gSystem->Getenv("UNBIAS_ELOSS_PARAMS");
  const TString setName = (envSet && envSet[0]) ? envSet : "eb10_s1";
  const EParams* es = nullptr;
  for (const EParams& s : sets)
    if (setName == s.name) es = &s;
  if (!es) {
    std::cerr << "driveBinsEloss: UNBIAS_ELOSS_PARAMS=" << setName << " is not a known set (eb10_s1, eb20_s0p5, eb15_s0p7)" << std::endl;
    return;
  }

  const TString filesDir = "../Output/files";
  const TString plotsDir = "../Output/plots";
  gSystem->mkdir(filesDir, kTRUE);
  gSystem->mkdir(plotsDir, kTRUE);

  const char* envTag = gSystem->Getenv("UNBIAS_TAG");
  if (!(envTag && envTag[0])) {
    std::cerr << "driveBinsEloss: UNBIAS_TAG is not set. Name the input sample, e.g. export UNBIAS_TAG=4M_hipt" << std::endl;
    return;
  }
  const TString tag = TString("_eloss_") + setName + "_" + envTag;

  const char* envTreesFrom = gSystem->Getenv("UNBIAS_TREES_FROM");
  const char* envTreesDir = gSystem->Getenv("UNBIAS_TREES_DIR");
  const TString treesFrom = (envTreesFrom && envTreesFrom[0]) ? envTreesFrom : "";
  const TString treesDir = (envTreesDir && envTreesDir[0]) ? envTreesDir : filesDir.Data();

  const double bins[][2] = {{100, 140}, {140, 180}};
  for (const auto& b : bins) {
    const TString bin = Form("%g_%g", b[0], b[1]);
    const TString out = filesDir + "/startBasis_" + bin + tag + ".root";
    if (treesFrom.Length()) {   // reuse the trees: config + link only
      const TString src = treesDir + "/startBasis_" + bin + "_eloss_" + setName + "_" + treesFrom + ".root";
      if (gSystem->AccessPathName(src)) {
        std::cerr << "driveBinsEloss: UNBIAS_TREES_FROM: no trees at " << src << std::endl;
        return;
      }
      if (!writeUnbiasingConfig(filesDir + "/unbiasing_config_" + bin + tag + ".env", b[0], b[1], binCenter,
                                subjetTermsFile, eecTermsFile, bv->options))
        return;
      gSystem->Unlink(out);
      TString target = src;
      if (!gSystem->IsAbsoluteFileName(target)) target = TString(gSystem->WorkingDirectory()) + "/" + target;
      if (gSystem->Symlink(target, out) != 0) {
        std::cerr << "driveBinsEloss: could not link " << src << " to " << out << std::endl;
        return;
      }
      std::cout << "Reusing trees " << src << " as " << out << std::endl;
      continue;
    }
    startBasis(inputDir, out, b[0], b[1], p, d, rngSeed, binCenter,
               filesDir + "/unbiasing_config_" + bin + tag + ".env",
               subjetTermsFile, eecTermsFile, unbiasRootPlotDir(plotsDir),
               biasType, 0.0, es->sigma, 1.0, fillMode, 62.5, es->epsBar, bv->options);
    unbiasMplStartBasisPlot(out, plotsDir);
  }
}
