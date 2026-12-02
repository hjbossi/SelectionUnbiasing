# TODO

## 1. Particle-removal bias

The phase-space-preserving bias (`biasType = 3`).

- Make $\bar\epsilon$ depend on the jet $p_{\mathrm{T}}$, e.g. $\bar\epsilon = \delta\,p_{\mathrm{T}}$
- Run with $\bar\epsilon = 15$ GeV, $\sigma = 0.7$
- Later: make the procedure more differential, using more phase-space and subjet information

## 2. Closure

Improve the unbiasing until it closes.

- Check the implementation of the basis functions in the code
  - they match the notes (differences listed in `AnalysisCode/BASIS.md`)
  - double counting of particle pairs in the EEC: the code sums over $i < k$ (each pair once), the notes over $k \neq l$ (each pair twice)
  - the subjet basis includes the right cuts
- Input file for the subjet basis (2 parameters), like `eec_terms_example.csv`
- Find an overcomplete but good-enough basis, to unbias more

## 3. Optimal basis

Find the smallest basis that still unbiases what we need.

- Start from an overcomplete basis, then use theory to trim it down
  - Terms that should unbias the same thing:
    - EEC with $m = 2$ and the 4th moment of the subjets
    - EEC with $m = 1$ and the 2nd moment of the subjets

    ($m$ is the power of the EEC energy weight $z = p_{\mathrm{T},i}\,p_{\mathrm{T},k}/\mathrm{norm}^2$.)
  - EEC terms with small $A$ won't work: they affect wide angles, while we care about small angles
- Make sure we don't unbias relevant heavy-ion information
- Reduce the basis to a minimal set
  - tune the Adam optimizer and the $\lambda$ values
  - look at ratios of permutations: by the light-ray OPE, they are sensitive to different coefficients of the projected energy correlators

## 4. Optimizer

Improve the convergence of the Adam optimizer overall.
