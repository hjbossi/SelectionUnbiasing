# Basis functions in the unbiasing fit

## Fit

`unbias_weights.cc` gives every biased jet $i$ the weight

$$w_i = w_i^{\mathrm{gen}}\,\exp\!\Big(-\sum_k \lambda_k\, g_k(\mathrm{jet}_i) - \lambda_N\Big),$$

with the $\lambda_k$ fitted (Adam) so that the reweighted means $\langle g_k\rangle$ match those of the reference (`tRef`), and $\lambda_N$ the analytic normalisation.

- Targets: $c_k = \sum_{\mathrm{ref}} w\,g_k / \sum_{\mathrm{ref}} w$ ([unbias_weights.cc:819](unbias_weights.cc#L819)).
- Each $g_k$ is divided by $|c_k|$ during the fit (`--scale-basis target`, [unbias_weights.cc:891](unbias_weights.cc#L891)).
- Loss: $\sum_k \big[(c_k - d_k)/(c_k + d_k)\big]^2$, $d_k$ the reweighted mean; $\sum_k \lambda_k g_k$ is clamped to $\pm 10$ ([unbias_weights.cc:1001](unbias_weights.cc#L1001)).
- The per-jet $g_k$ and labels are stored in the output (`tweights.g_basis`, `tbasis_target.g_basis`, `meta.basis_labels`).

$\color{red}{\text{Notes, Eqs. (3.2), (3.4), (3.5), (4.5):}}$

$$\color{red}{d_j[p_{AA}] = \sum_n \int \mathrm{d}\Phi_n\, g_j(\Phi_n)\, p_{AA}(\Phi_n), \qquad w(\Phi_n) = \exp\Big(-\sum_j \lambda_j\, g_j(\Phi_n)\Big)}$$

$$\color{red}{\tilde C = \min_{\lambda_j} \sum_j \left(\frac{c_j - d_j[p_{AA}]}{c_j + d_j[p_{AA}]}\right)^2, \qquad c_j = \sum_n \int \mathrm{d}\Phi_n\, g_j(\Phi_n)\, q_{pp}(\Phi_n)}$$

$\color{red}{\text{The constraints include the normalisation, }g_0 = 1,\ c_0 = 1.}$

## Inputs

- Jets: anti-$k_{\mathrm{T}}$, $R = 0.4$, E-scheme, $p_{\mathrm{T}} > 20$ GeV ([PYTHIA/ppjets_root.cc:161](../PYTHIA/ppjets_root.cc#L161)), $|\eta| < 2.4$ ([startBasis.C:539](startBasis.C#L539)).
- Constituents: all final-state visible particles, no $p_{\mathrm{T}}$ or $\eta$ cut ([PYTHIA/ppjets_root.cc:168](../PYTHIA/ppjets_root.cc#L168)), massless ($p_{\mathrm{T}}, \eta, \phi$ only).
- `biasType = 3`: the biased jets have only their remaining constituents.
- Normalisation: `norm` = `Unbiasing.BinCenter`, the bin midpoint ([startBasis.C:277](startBasis.C#L277)): 120 GeV (100–140), 160 GeV (140–180). Overrides: `--eec-norm`, `--subjet-norm`.

$\color{red}{\text{Notes, Sec. 7: 2 GeV track }p_T\text{ cut. Eqs. (2.2), (4.13): the }p_T\text{ in the basis functions is that of each jet.}}$

$\color{blue}{\text{Code vs notes:}}$

- $\color{blue}{\text{Track cut: code none; notes 2 GeV track }p_T\text{.}}$
- $\color{blue}{\text{Normalisation: code the bin centre for every jet (120 or 160 GeV); notes each jet's own }p_T\text{.}}$

## Energy correlators (EEC)

$$g = \sum_{i<k,\ \Delta R_{ik} < E} \Delta R_{ik}^{-A}\,\big[\ln \Delta R_{ik}\big]^{B}\, z_{ik}^{\,m},\qquad z_{ik} = \frac{p_{\mathrm{T},i}\,p_{\mathrm{T},k}}{\mathrm{norm}^2}$$

`EECBasisFunction` ([basis_functions.h:293](basis_functions.h#L293)), pairs from `build_constituent_pairs` ([basis_functions.h:243](basis_functions.h#L243)).

- Distinct pairs $i < k$, both $p_{\mathrm{T}} > 0$; $\Delta R$ in $(\eta, \phi)$.
- $\Delta R > 0.001 \times 100/\mathrm{norm}$ (`--dR-min`).
- $\Delta R < E \times 100/\mathrm{norm}$, $E$ from the CSV ([unbias_weights.cc:606](unbias_weights.cc#L606)).
- $[\ln \Delta R]^B$ only for $B > 0$; $\ln \Delta R < 0$, so the term has sign $(-1)^B$.
- $A < 0$ gives $\Delta R^{|A|}$; $m$ is an integer ($2m$ powers of constituent $p_{\mathrm{T}}$).

[eec_basis.csv](../Input/eec_basis.csv) (`A,B,m,E`), 15 terms:

| $A$ | $B$ | $m$ | $E$ | $E$ used, 100–140 | $E$ used, 140–180 |
|---|---|---|---|---|---|
| −1 | 0–4 | 1 | 0.1 | 0.083 | 0.0625 |
| −1 | 0–4 | 2 | 0.4 | 0.333 | 0.25 |
| −1.5 | 0–4 | 2 | 0.4 | 0.333 | 0.25 |

`eec_terms_example.csv` and `default_eec_terms()` ([basis_functions.h:395](basis_functions.h#L395)) have 5 more terms, with $A = -0.5$.

$\color{red}{\text{Notes, Eqs. (4.4), (4.6): coincident terms }k = l\text{ excluded.}}$

$$\color{red}{g_j(\Phi_n) = \sum_{k \neq l} f_j\big(\Delta R_{kl}(\Phi_n)\big) \left(\frac{p_T^k(\Phi_n)\, p_T^l(\Phi_n)}{p_T^2}\right)^{m_j}, \qquad f_j(r) = r^{-A_j}\, (\ln r)^{B_j}\, \Theta(r < E_j), \qquad A_j < 2,\ m_j \geq 1}$$

$\color{red}{\text{Notes, Eq. (4.13): the cut and the log argument scale with the jet }p_T\text{; }r^{-A_j}\text{ is not rescaled.}}$

$$\color{red}{E_j \to E_j\, \frac{100\ \mathrm{GeV}}{p_T}, \qquad \ln r \to \ln\Big(r\, \frac{p_T}{100\ \mathrm{GeV}}\Big)}$$

$\color{red}{\text{Notes, Table 3: initial set of angular basis functions (}E_j\text{ at }p_T = 100\ \mathrm{GeV}\text{, scaled with Eq. (4.13)).}}$

| $\color{red}{A_j}$ | $\color{red}{B_j}$ | $\color{red}{m_j}$ | $\color{red}{E_j\,p_T/(100\ \mathrm{GeV})}$ |
|---|---|---|---|
| $\color{red}{3/2}$ | $\color{red}{4}$ | $\color{red}{1}$ | $\color{red}{0.1}$ |
| $\color{red}{1}$ | $\color{red}{0}$ | $\color{red}{2}$ | $\color{red}{0.2}$ |
| $\color{red}{3/2}$ | $\color{red}{0}$ | $\color{red}{2}$ | $\color{red}{0.2}$ |
| $\color{red}{1}$ | $\color{red}{4}$ | $\color{red}{2}$ | $\color{red}{0.2}$ |
| $\color{red}{3/2}$ | $\color{red}{4}$ | $\color{red}{2}$ | $\color{red}{0.2}$ |

$\color{red}{\text{Notes, Table 1: EEC moments (}m_j = 1\text{) in the minimal model at }p_T = 100\ \mathrm{GeV}\text{. First row }E_j = 0.4\text{, others }E_j = 0.1.}$

| $\color{red}{\varepsilon\ [\mathrm{GeV}]}$ | $\color{red}{\delta N_q}$ | $\color{red}{M^{\tau=4}}$ | $\color{red}{A_j}$ | $\color{red}{B_j}$ | $\color{red}{m_j}$ | $\color{red}{E_j}$ | $\color{red}{d_j[q_{pp}]}$ | $\color{red}{d_j[q_{AA}]}$ | $\color{red}{d_j[q_{AA}]/d_j[q_{pp}]}$ |
|---|---|---|---|---|---|---|---|---|---|
| $\color{red}{0}$ | $\color{red}{0}$ | $\color{red}{0.5}$ | $\color{red}{1}$ | $\color{red}{0}$ | $\color{red}{1}$ | $\color{red}{0.4}$ | $\color{red}{7.166}$ | $\color{red}{7.366}$ | $\color{red}{1.0279}$ |
| $\color{red}{0}$ | $\color{red}{0}$ | $\color{red}{0.5}$ | $\color{red}{1}$ | $\color{red}{0}$ | $\color{red}{1}$ | $\color{red}{0.1}$ | $\color{red}{6.267}$ | $\color{red}{6.317}$ | $\color{red}{1.0080}$ |
| $\color{red}{0}$ | $\color{red}{0}$ | $\color{red}{0.5}$ | $\color{red}{3/2}$ | $\color{red}{0}$ | $\color{red}{1}$ | $\color{red}{0.1}$ | $\color{red}{54.17}$ | $\color{red}{54.49}$ | $\color{red}{1.0058}$ |
| $\color{red}{0}$ | $\color{red}{0}$ | $\color{red}{0.5}$ | $\color{red}{1}$ | $\color{red}{4}$ | $\color{red}{1}$ | $\color{red}{0.1}$ | $\color{red}{2370}$ | $\color{red}{2381}$ | $\color{red}{1.0046}$ |
| $\color{red}{0}$ | $\color{red}{0}$ | $\color{red}{0.5}$ | $\color{red}{3/2}$ | $\color{red}{4}$ | $\color{red}{1}$ | $\color{red}{0.1}$ | $\color{red}{39926}$ | $\color{red}{40308}$ | $\color{red}{1.0095}$ |
| $\color{red}{10}$ | $\color{red}{0}$ | $\color{red}{0.5}$ | $\color{red}{1}$ | $\color{red}{0}$ | $\color{red}{1}$ | $\color{red}{0.1}$ | $\color{red}{6.267}$ | $\color{red}{6.982}$ | $\color{red}{1.1141}$ |
| $\color{red}{10}$ | $\color{red}{0}$ | $\color{red}{0.5}$ | $\color{red}{3/2}$ | $\color{red}{0}$ | $\color{red}{1}$ | $\color{red}{0.1}$ | $\color{red}{54.17}$ | $\color{red}{62.53}$ | $\color{red}{1.1543}$ |
| $\color{red}{10}$ | $\color{red}{0}$ | $\color{red}{0.5}$ | $\color{red}{1}$ | $\color{red}{4}$ | $\color{red}{1}$ | $\color{red}{0.1}$ | $\color{red}{2370}$ | $\color{red}{2804}$ | $\color{red}{1.1833}$ |
| $\color{red}{10}$ | $\color{red}{0}$ | $\color{red}{0.5}$ | $\color{red}{3/2}$ | $\color{red}{4}$ | $\color{red}{1}$ | $\color{red}{0.1}$ | $\color{red}{39926}$ | $\color{red}{49081}$ | $\color{red}{1.2293}$ |
| $\color{red}{0}$ | $\color{red}{0.25}$ | $\color{red}{0.5}$ | $\color{red}{1}$ | $\color{red}{0}$ | $\color{red}{1}$ | $\color{red}{0.1}$ | $\color{red}{6.267}$ | $\color{red}{6.669}$ | $\color{red}{1.0642}$ |
| $\color{red}{0}$ | $\color{red}{0.25}$ | $\color{red}{0.5}$ | $\color{red}{3/2}$ | $\color{red}{0}$ | $\color{red}{1}$ | $\color{red}{0.1}$ | $\color{red}{54.17}$ | $\color{red}{59.96}$ | $\color{red}{1.1069}$ |
| $\color{red}{0}$ | $\color{red}{0.25}$ | $\color{red}{0.5}$ | $\color{red}{1}$ | $\color{red}{4}$ | $\color{red}{1}$ | $\color{red}{0.1}$ | $\color{red}{2370}$ | $\color{red}{2693}$ | $\color{red}{1.1366}$ |
| $\color{red}{0}$ | $\color{red}{0.25}$ | $\color{red}{0.5}$ | $\color{red}{3/2}$ | $\color{red}{4}$ | $\color{red}{1}$ | $\color{red}{0.1}$ | $\color{red}{39926}$ | $\color{red}{47006}$ | $\color{red}{1.1773}$ |
| $\color{red}{10}$ | $\color{red}{0.25}$ | $\color{red}{0.5}$ | $\color{red}{1}$ | $\color{red}{0}$ | $\color{red}{1}$ | $\color{red}{0.1}$ | $\color{red}{6.267}$ | $\color{red}{7.368}$ | $\color{red}{1.1757}$ |
| $\color{red}{10}$ | $\color{red}{0.25}$ | $\color{red}{0.5}$ | $\color{red}{3/2}$ | $\color{red}{0}$ | $\color{red}{1}$ | $\color{red}{0.1}$ | $\color{red}{54.17}$ | $\color{red}{68.84}$ | $\color{red}{1.2707}$ |
| $\color{red}{10}$ | $\color{red}{0.25}$ | $\color{red}{0.5}$ | $\color{red}{1}$ | $\color{red}{4}$ | $\color{red}{1}$ | $\color{red}{0.1}$ | $\color{red}{2370}$ | $\color{red}{3172}$ | $\color{red}{1.3384}$ |
| $\color{red}{10}$ | $\color{red}{0.25}$ | $\color{red}{0.5}$ | $\color{red}{3/2}$ | $\color{red}{4}$ | $\color{red}{1}$ | $\color{red}{0.1}$ | $\color{red}{39926}$ | $\color{red}{57249}$ | $\color{red}{1.4339}$ |

$\color{red}{\text{Notes, Table 2: as Table 1, for }m_j = 2\text{ with }M^{\tau=4} = 0.2\text{. First row }E_j = 0.4\text{, others }E_j = 0.2.}$

| $\color{red}{\varepsilon\ [\mathrm{GeV}]}$ | $\color{red}{\delta N_q}$ | $\color{red}{M^{\tau=4}}$ | $\color{red}{A_j}$ | $\color{red}{B_j}$ | $\color{red}{m_j}$ | $\color{red}{E_j}$ | $\color{red}{d_j[q_{pp}]}$ | $\color{red}{d_j[q_{AA}]}$ | $\color{red}{d_j[q_{AA}]/d_j[q_{pp}]}$ |
|---|---|---|---|---|---|---|---|---|---|
| $\color{red}{0}$ | $\color{red}{0}$ | $\color{red}{0.2}$ | $\color{red}{1}$ | $\color{red}{0}$ | $\color{red}{2}$ | $\color{red}{0.4}$ | $\color{red}{8.469}$ | $\color{red}{8.549}$ | $\color{red}{1.0094}$ |
| $\color{red}{0}$ | $\color{red}{0}$ | $\color{red}{0.2}$ | $\color{red}{1}$ | $\color{red}{0}$ | $\color{red}{2}$ | $\color{red}{0.2}$ | $\color{red}{7.992}$ | $\color{red}{8.032}$ | $\color{red}{1.0050}$ |
| $\color{red}{0}$ | $\color{red}{0}$ | $\color{red}{0.2}$ | $\color{red}{3/2}$ | $\color{red}{0}$ | $\color{red}{2}$ | $\color{red}{0.2}$ | $\color{red}{59.82}$ | $\color{red}{60.00}$ | $\color{red}{1.0030}$ |
| $\color{red}{0}$ | $\color{red}{0}$ | $\color{red}{0.2}$ | $\color{red}{1}$ | $\color{red}{4}$ | $\color{red}{2}$ | $\color{red}{0.2}$ | $\color{red}{2392}$ | $\color{red}{2396}$ | $\color{red}{1.0020}$ |
| $\color{red}{0}$ | $\color{red}{0}$ | $\color{red}{0.2}$ | $\color{red}{3/2}$ | $\color{red}{4}$ | $\color{red}{2}$ | $\color{red}{0.2}$ | $\color{red}{35982}$ | $\color{red}{36135}$ | $\color{red}{1.0043}$ |
| $\color{red}{10}$ | $\color{red}{0}$ | $\color{red}{0.2}$ | $\color{red}{1}$ | $\color{red}{0}$ | $\color{red}{2}$ | $\color{red}{0.2}$ | $\color{red}{7.992}$ | $\color{red}{8.753}$ | $\color{red}{1.0952}$ |
| $\color{red}{10}$ | $\color{red}{0}$ | $\color{red}{0.2}$ | $\color{red}{3/2}$ | $\color{red}{0}$ | $\color{red}{2}$ | $\color{red}{0.2}$ | $\color{red}{59.82}$ | $\color{red}{68.18}$ | $\color{red}{1.1397}$ |
| $\color{red}{10}$ | $\color{red}{0}$ | $\color{red}{0.2}$ | $\color{red}{1}$ | $\color{red}{4}$ | $\color{red}{2}$ | $\color{red}{0.2}$ | $\color{red}{2392}$ | $\color{red}{2812}$ | $\color{red}{1.1757}$ |
| $\color{red}{10}$ | $\color{red}{0}$ | $\color{red}{0.2}$ | $\color{red}{3/2}$ | $\color{red}{4}$ | $\color{red}{2}$ | $\color{red}{0.2}$ | $\color{red}{35982}$ | $\color{red}{43907}$ | $\color{red}{1.2203}$ |
| $\color{red}{0}$ | $\color{red}{0.25}$ | $\color{red}{0.2}$ | $\color{red}{1}$ | $\color{red}{0}$ | $\color{red}{2}$ | $\color{red}{0.2}$ | $\color{red}{7.992}$ | $\color{red}{8.769}$ | $\color{red}{1.0971}$ |
| $\color{red}{0}$ | $\color{red}{0.25}$ | $\color{red}{0.2}$ | $\color{red}{3/2}$ | $\color{red}{0}$ | $\color{red}{2}$ | $\color{red}{0.2}$ | $\color{red}{59.82}$ | $\color{red}{69.42}$ | $\color{red}{1.1604}$ |
| $\color{red}{0}$ | $\color{red}{0.25}$ | $\color{red}{0.2}$ | $\color{red}{1}$ | $\color{red}{4}$ | $\color{red}{2}$ | $\color{red}{0.2}$ | $\color{red}{2392}$ | $\color{red}{2891}$ | $\color{red}{1.2087}$ |
| $\color{red}{0}$ | $\color{red}{0.25}$ | $\color{red}{0.2}$ | $\color{red}{3/2}$ | $\color{red}{4}$ | $\color{red}{2}$ | $\color{red}{0.2}$ | $\color{red}{35982}$ | $\color{red}{45423}$ | $\color{red}{1.2624}$ |
| $\color{red}{10}$ | $\color{red}{0.25}$ | $\color{red}{0.2}$ | $\color{red}{1}$ | $\color{red}{0}$ | $\color{red}{2}$ | $\color{red}{0.2}$ | $\color{red}{7.992}$ | $\color{red}{9.569}$ | $\color{red}{1.1973}$ |
| $\color{red}{10}$ | $\color{red}{0.25}$ | $\color{red}{0.2}$ | $\color{red}{3/2}$ | $\color{red}{0}$ | $\color{red}{2}$ | $\color{red}{0.2}$ | $\color{red}{59.82}$ | $\color{red}{79.04}$ | $\color{red}{1.3212}$ |
| $\color{red}{10}$ | $\color{red}{0.25}$ | $\color{red}{0.2}$ | $\color{red}{1}$ | $\color{red}{4}$ | $\color{red}{2}$ | $\color{red}{0.2}$ | $\color{red}{2392}$ | $\color{red}{3394}$ | $\color{red}{1.4189}$ |
| $\color{red}{10}$ | $\color{red}{0.25}$ | $\color{red}{0.2}$ | $\color{red}{3/2}$ | $\color{red}{4}$ | $\color{red}{2}$ | $\color{red}{0.2}$ | $\color{red}{35982}$ | $\color{red}{55216}$ | $\color{red}{1.5346}$ |

$\color{blue}{\text{Code vs notes:}}$

- $\color{blue}{\text{Sign of }A\text{: code }A = -1, -1.5\text{, i.e. }\Delta R^{+1}, \Delta R^{+1.5}\text{ (wide angles); notes }A_j = 1, 3/2\text{, i.e. }r^{-A_j}\text{ (small angles).}}$
- $\color{blue}{\text{Pair counting: code }\sum_{i<k}\text{ (each pair once); notes }\sum_{k \neq l}\text{ (each pair twice).}}$
- $\color{blue}{\text{Scaling of }E_j\text{: code }E \times 100\ \mathrm{GeV}/\mathrm{norm}\text{ with the bin centre; notes }E_j \times 100\ \mathrm{GeV}/p_T\text{ with the jet }p_T.}$
- $\color{blue}{\text{Log argument: code }\ln \Delta R\text{; notes }\ln(r\, p_T/100\ \mathrm{GeV}).}$
- $\color{blue}{\text{Energy weight: code }z = p_{T,i}\,p_{T,k}/\mathrm{norm}^2\text{; notes }p_T^k\, p_T^l/p_T^2\text{ with the jet }p_T.}$
- $\color{blue}{\text{Terms: code 15, with }E = 0.4\text{ for }m = 2\text{ and }B = 0\text{--}4\text{ for both }m\text{; notes 5 (Table 3), with }E_j = 0.2\text{ for }m_j = 2.}$

## Subjet $p_{\mathrm{T}}$ moments

$$g = \sum_{\mathrm{subjets\ at}\ R} \left(\frac{p_{\mathrm{T,subjet}}}{\mathrm{norm}}\right)^{n}$$

`SubjetMomentBasisFunction` ([basis_functions.h:331](basis_functions.h#L331)).

- Subjets: inclusive C/A subjets of radius $R$, reclustered from all constituents with FastJet (`--subjet-source fastjet`, [subjet_basis.h:138](subjet_basis.h#L138)), E-scheme.
- No cuts on the subjets (no minimum $p_{\mathrm{T}}$, no distance to the jet axis).
- $R$ is not scaled with $\mathrm{norm}$, and must be a multiple of 0.01.

[subjet_basis.csv](../Input/subjet_basis.csv) (`R,n`), 24 terms: $R = 0.10, 0.20$, each with $n = 1, \dots, 12$.

$\color{red}{\text{Notes, Eq. (4.22): subjets from anti-}k_T\text{ with E-scheme recombination at fixed }R_{\mathrm{sub}} < R.}$

$$\color{red}{\mathcal{Z}_\nu(\Phi_n; R_{\mathrm{sub}}) = \sum_{s \in S(\Phi_n; R_{\mathrm{sub}})} \left(\frac{p_T^s(\Phi_n)}{p_T}\right)^{\nu}}$$

$\color{red}{\text{Notes, Eq. (4.26): the subjet radius scales with the jet }p_T.}$

$$\color{red}{g_6, g_7, g_8, g_9 = \mathcal{Z}_3, \mathcal{Z}_5, \mathcal{Z}_7, \mathcal{Z}_9 \ \text{at}\ R_{\mathrm{sub}} = 0.05\, \frac{100\ \mathrm{GeV}}{p_T}, \qquad g_{10}, g_{11} = \mathcal{Z}_3, \mathcal{Z}_5 \ \text{at}\ R_{\mathrm{sub}} = 0.1\, \frac{100\ \mathrm{GeV}}{p_T}}$$

$\color{red}{\text{Notes, Sec. 4.3: }\nu \leq 1\text{ excluded (}\nu = 1\text{ is degenerate with the normalisation); }\nu = 4\text{ omitted (same spin as }m_j = 2).}$

$\color{red}{\text{Notes, Table 4: subjet moments in the minimal model at }p_T = 100\ \mathrm{GeV}\text{; entries after }d_j[q_{pp}]\text{ are ratios }d_j[q_{AA}]/d_j[q_{pp}].}$

| $\color{red}{\nu_j}$ | $\color{red}{R_{sub}}$ | $\color{red}{d_j[q_{pp}]}$ | $\color{red}{M_\nu^{\tau=4}=0.125}$ | $\color{red}{0.25}$ | $\color{red}{0.5}$ | $\color{red}{(\varepsilon,\delta N_q)=(10,0)}$ | $\color{red}{(0,0.25)}$ | $\color{red}{(10,0.25)}$ |
|---|---|---|---|---|---|---|---|---|
| $\color{red}{3}$ | $\color{red}{0.05}$ | $\color{red}{0.5241}$ | $\color{red}{1.0006}$ | $\color{red}{1.0012}$ | $\color{red}{1.0024}$ | $\color{red}{1.0065}$ | $\color{red}{1.1188}$ | $\color{red}{1.1247}$ |
| $\color{red}{4}$ | $\color{red}{0.05}$ | $\color{red}{0.4569}$ | $\color{red}{1.0007}$ | $\color{red}{1.0014}$ | $\color{red}{1.0027}$ | $\color{red}{1.0076}$ | $\color{red}{1.1466}$ | $\color{red}{1.1536}$ |
| $\color{red}{5}$ | $\color{red}{0.05}$ | $\color{red}{0.4118}$ | $\color{red}{1.0008}$ | $\color{red}{1.0015}$ | $\color{red}{1.0030}$ | $\color{red}{1.0084}$ | $\color{red}{1.1674}$ | $\color{red}{1.1754}$ |
| $\color{red}{6}$ | $\color{red}{0.05}$ | $\color{red}{0.3788}$ | $\color{red}{1.0008}$ | $\color{red}{1.0016}$ | $\color{red}{1.0033}$ | $\color{red}{1.0090}$ | $\color{red}{1.1839}$ | $\color{red}{1.1926}$ |
| $\color{red}{7}$ | $\color{red}{0.05}$ | $\color{red}{0.3531}$ | $\color{red}{1.0009}$ | $\color{red}{1.0018}$ | $\color{red}{1.0035}$ | $\color{red}{1.0095}$ | $\color{red}{1.1975}$ | $\color{red}{1.2069}$ |
| $\color{red}{8}$ | $\color{red}{0.05}$ | $\color{red}{0.3323}$ | $\color{red}{1.0009}$ | $\color{red}{1.0019}$ | $\color{red}{1.0038}$ | $\color{red}{1.0100}$ | $\color{red}{1.2090}$ | $\color{red}{1.2189}$ |
| $\color{red}{9}$ | $\color{red}{0.05}$ | $\color{red}{0.3152}$ | $\color{red}{1.0010}$ | $\color{red}{1.0020}$ | $\color{red}{1.0040}$ | $\color{red}{1.0104}$ | $\color{red}{1.2189}$ | $\color{red}{1.2294}$ |
| $\color{red}{10}$ | $\color{red}{0.05}$ | $\color{red}{0.3006}$ | $\color{red}{1.0010}$ | $\color{red}{1.0021}$ | $\color{red}{1.0042}$ | $\color{red}{1.0107}$ | $\color{red}{1.2276}$ | $\color{red}{1.2385}$ |
| $\color{red}{3}$ | $\color{red}{0.1}$ | $\color{red}{0.6143}$ | $\color{red}{1.0020}$ | $\color{red}{1.0041}$ | $\color{red}{1.0081}$ | $\color{red}{1.0102}$ | $\color{red}{1.0973}$ | $\color{red}{1.1031}$ |
| $\color{red}{4}$ | $\color{red}{0.1}$ | $\color{red}{0.5526}$ | $\color{red}{1.0023}$ | $\color{red}{1.0045}$ | $\color{red}{1.0091}$ | $\color{red}{1.0119}$ | $\color{red}{1.1197}$ | $\color{red}{1.1269}$ |
| $\color{red}{5}$ | $\color{red}{0.1}$ | $\color{red}{0.5099}$ | $\color{red}{1.0025}$ | $\color{red}{1.0049}$ | $\color{red}{1.0098}$ | $\color{red}{1.0132}$ | $\color{red}{1.1368}$ | $\color{red}{1.1450}$ |
| $\color{red}{6}$ | $\color{red}{0.1}$ | $\color{red}{0.4777}$ | $\color{red}{1.0026}$ | $\color{red}{1.0052}$ | $\color{red}{1.0105}$ | $\color{red}{1.0142}$ | $\color{red}{1.1507}$ | $\color{red}{1.1597}$ |
| $\color{red}{7}$ | $\color{red}{0.1}$ | $\color{red}{0.4522}$ | $\color{red}{1.0028}$ | $\color{red}{1.0055}$ | $\color{red}{1.0111}$ | $\color{red}{1.0151}$ | $\color{red}{1.1622}$ | $\color{red}{1.1719}$ |
| $\color{red}{8}$ | $\color{red}{0.1}$ | $\color{red}{0.4313}$ | $\color{red}{1.0029}$ | $\color{red}{1.0058}$ | $\color{red}{1.0116}$ | $\color{red}{1.0159}$ | $\color{red}{1.1722}$ | $\color{red}{1.1825}$ |
| $\color{red}{9}$ | $\color{red}{0.1}$ | $\color{red}{0.4137}$ | $\color{red}{1.0030}$ | $\color{red}{1.0060}$ | $\color{red}{1.0121}$ | $\color{red}{1.0166}$ | $\color{red}{1.1808}$ | $\color{red}{1.1917}$ |
| $\color{red}{10}$ | $\color{red}{0.1}$ | $\color{red}{0.3985}$ | $\color{red}{1.0031}$ | $\color{red}{1.0063}$ | $\color{red}{1.0126}$ | $\color{red}{1.0172}$ | $\color{red}{1.1885}$ | $\color{red}{1.1999}$ |

$\color{blue}{\text{Code vs notes:}}$

- $\color{blue}{\text{Algorithm: code C/A; notes anti-}k_T.}$
- $\color{blue}{\text{Radii: code }R = 0.10, 0.20\text{, not scaled; notes }R_{\mathrm{sub}} = 0.05, 0.1\text{ at 100 GeV, scaled by }100\ \mathrm{GeV}/p_T.}$
- $\color{blue}{\text{Powers: code }n = 1, \dots, 12\text{ at both radii; notes }\nu = 3, 5, 7, 9\text{ at 0.05 and }\nu = 3, 5\text{ at 0.1 (no }\nu \leq 1\text{, no }\nu = 4\text{).}}$
- $\color{blue}{\text{Normalisation: code }p_{T,\mathrm{subjet}}/\mathrm{norm}\text{ with the bin centre; notes }p_T^s/p_T\text{ with the jet }p_T.}$

## Where it is set and used

| file | role |
|---|---|
| [subjet_basis.csv](../Input/subjet_basis.csv), [eec_basis.csv](../Input/eec_basis.csv) | the terms, shared by all bins; all basis CSV files live in `Input/` (next to `Output/`) |
| `driveBins*.C` | pass both file names to `startBasis()` (`subjetTermsFile`, `eecTermsFile`); `basisInputPath()` in `startBasis.C` resolves a bare name to `../Input/<name>` |
| [startBasis.C:315](startBasis.C#L315) | writes `Unbiasing.BinCenter`, `Unbiasing.SubjetTermsFile`, `Unbiasing.EECTermsFile` to `unbiasing_config_<bin>_<tag>.env` |
| [unbias_weights.cc:614](unbias_weights.cc#L614) | reads the config and both CSV files, scales $E$ and $\Delta R_{\min}$ |
| [basis_functions.h:634](basis_functions.h#L634) | `build_basis`: EEC terms, then subjet moments by radius |
| [unbias_weights.cc:351](unbias_weights.cc#L351) | per jet: reclusters the subjets, builds the EEC pairs, evaluates the basis |
| `plot_unbias_weights.cc`, `plot_mpl.py` | plot the stored $g_k$ |

`unbias_weights` overrides: `--subjet-terms <csv>`; `--subjet-radii` / `--subjet-R` with `--subjet-powers` (radii × powers); `--basis-eec off`. A config with `Unbiasing.SubjetRadii` instead of `Unbiasing.SubjetTermsFile` (older `startBasis.C`) pairs those radii with `--subjet-powers` (default $1, \dots, 12$).

Basis options in the config (written by `startBasis.C` from `basisOptions`, read by `read_basis_options()` in [basis_functions.h](basis_functions.h)); a missing key keeps the original behaviour:

| key | values (original first) |
|---|---|
| `Unbiasing.EECPairs` | `once` ($i<k$), `twice` ($k \neq l$) |
| `Unbiasing.EECLogArg` | `dR` ($\ln \Delta R$), `dR_jetpt` ($\ln(\Delta R\, p_{\mathrm{T}}/100\ \mathrm{GeV})$, jet $p_{\mathrm{T}}$) |
| `Unbiasing.SubjetAlgorithm` | `ca`, `antikt` |
| `Unbiasing.SubjetRadiusScale` | `none`, `jetpt` ($R \times 100\ \mathrm{GeV}/p_{\mathrm{T}}$, jet $p_{\mathrm{T}}$) |

`driveBinsEloss.C` picks the CSV files and options by `UNBIAS_BASIS`: `orig` ([eec_basis.csv](../Input/eec_basis.csv), [subjet_basis.csv](../Input/subjet_basis.csv), no options), `fix1` ([eec_basis_fix1.csv](../Input/eec_basis_fix1.csv): $A = 1, 1, 1.5$, 15 terms; [subjet_basis_fix1.csv](../Input/subjet_basis_fix1.csv): $R = 0.05, 0.10$; all four options on), `fix2` ([eec_basis_fix2.csv](../Input/eec_basis_fix2.csv): the 5 terms of Table 3 of the notes; [subjet_basis_fix2.csv](../Input/subjet_basis_fix2.csv): $\nu = 3, 5, 7, 9$ at $R_{\mathrm{sub}} = 0.05$, $\nu = 3, 5$ at 0.10, Eq. 4.26; same options as `fix1`), `fix2_refeec` (`fix2` without the Table 3 EEC terms: the fix1 EEC file, the fix2 subjet file, same options). `one_signA`, `one_pairs`, `one_log`, `one_antikt`, `one_radii`: `orig` with a single fix1 change (the fix1 EEC file; `EECPairs=twice`; `EECLogArg=dR_jetpt`; `SubjetAlgorithm=antikt`; the fix1 subjet file with `SubjetRadiusScale=jetpt`). `UNBIAS_TREES_FROM=<sample tag>` (with `UNBIAS_TREES_DIR`) reuses the trees of an earlier run and only writes the configs.
