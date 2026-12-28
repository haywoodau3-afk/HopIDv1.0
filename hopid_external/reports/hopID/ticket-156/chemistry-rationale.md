# T156 · Chemistry rationale and publication fit

## What existing chemistry establishes

Protein electron transfer is a chemical process whose rate interpretation depends on identified donors/acceptors or redox centers, driving force, reorganization, coupling pathways, and experimentally connected kinetics. Moser et al. report a distance-dependent biological ET framework. Warren et al. review hopping maps and examples in azurin, DNA photolyase, MauG, and ribonucleotide reductase. Those works use chemically meaningful pathways and rate observations. HopID's local E8 demonstration instead selects Cα positions by a file-only geometric rule and assigns a hypothetical two-state model with assumed parameters. The apparent similarity in the words “hopping” and “electron transfer” does not make the models chemically equivalent.

## Incremental contribution

The equation in T155 establishes a useful measurement-design warning: relative-to-relaxation observations preserve the initial-state sign but remove a common rate scale. Keeping the physical timestamps can restore a scale because the schedule encodes it. This is a transparent consequence of exponential relaxation. It may help explain what information a reader receives, but it is not itself a new protein-chemistry result. The E8 sidecar application is a digital transport demonstration, and the T162 multi-message/multi-host extension still uses prior-exposed structures and virtual anchors.

The concrete potential use is choosing between a compact digital companion and a full response trace when transporting or interpreting a model output. The user-visible decision is about data exchange and analysis budget, not an experimental choice of redox pathway or protein engineering condition. The current evidence cannot set a real chemical scale or demonstrate a changed laboratory decision.

## Comparison of observation tasks

| Work | Observation operator | Parameters at inference | Precision / uncertainty | Target |
|---|---|---|---|---|
| Moser et al. (1992) | Physical biological/chemical electron-transfer measurements interpreted with donor–acceptor distance and energetic terms | Chemical transfer context and physical rate relation; not a bit label | Experimental rate evidence, with no common precision scale comparable to this synthetic grid | Dependence of biological ET rates and direction on chemical conditions |
| Warren et al. (2012) | Hopping maps of calculated two-step rates across driving force, interpreted with redox pathways and experimental systems | System-specific redox steps and semiclassical ET parameters | Review of heterogeneous studies; no shared digital observation precision | Electron/hole flow through protein pathways |
| Tezcan et al. (2001) | Transient-absorption traces sampled in physical time for structurally characterized cytochrome-c crystals | Identified Zn/Fe redox states and donor–acceptor geometry; kinetic phases fitted from traces | Experimental fitted rate uncertainty reported for selected phases | Interprotein ET and charge recombination |
| Prinz et al. (2014) | Observed molecular coordinates mapped to transition matrices at multiple lag times and analyzed spectrally | Relaxation rates are estimated; observation quality/noise affects estimator bias | Explicit treatment of systematic and statistical error; no single precision setting | Rate and state-density estimation from observed dynamics |
| T159–161 | Analytic two-state occupancy at fixed physical time or normalized time, with optional timestamps and synthetic noise/rounding | Rates are known model inputs during generation; readers classify the initial label and optionally choose from an assumed rate grid | Declared float64/6/4/2 digit values and illustrative noise SD; Wilson limits are conditional draw summaries | Compare initial-bit decoding and model-grid rate identifiability, not experimental rate estimation |

The closest methods precedent is therefore a richer rate-estimation problem than the present synthetic reader. HopID's scale collision follows from the model's direct exponential solution and does not establish a new kinetic estimator. The full field-by-field source comparison is in `prior-work.csv`; exact queries and access versions are in `search-log.md`.

## Journal assessment

The current official ChemComm page calls for Communications of outstanding significance and interest to experts while appealing to the general chemistry readership. It allows 3.5 pages through conclusions within a five-page total, requires the Communication template, and says SI should not carry key results that do not fit in the main text. RSC policy also cautions against undue fragmentation and redundant publication. It allows a full paper following a published Communication when the earlier paper is disclosed to the editor; any two-paper route must clearly separate hypotheses, data and conclusions. The main result here would need to be explained in a small number of panels without outsourcing the decisive controls to SI. Based on the present scientific scope, ChemComm fit is **weak and conditional**. An evidence-bounded software/data or digital chemistry venue is a better fallback if the author wants a publication record for the computational workflow.

## Decision and falsifiers

Do not claim new physical ET kinetics, protein watermarking, or a novel rate-identifiability theorem. Reconsider a ChemComm submission only if the completed T159–162 results reveal a genuinely consequential chemistry-facing inference or transport capability, the case is stronger than routine software demonstration, and the author accepts the exposure/overlap disclosure. A result showing only exact recovery of invented messages under assumed virtual sites, with the predicted clock identity, would support a bounded methods paper but would not by itself answer the journal's significance threshold. Contrary or more complicated kinetic behavior in real redox systems further limits extrapolation.
