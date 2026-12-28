# T174 — ET benchmark eligibility gate

## Audit

The T170 register has 18 rows, but none form an independent held-out benchmark under the T167 protocol:

- Six primary azurin observations belong to one P. aeruginosa development lineage. AZ01/AZ02 share one construct at two temperatures and 1JZE is not in the local coordinate snapshot; the early photophase interpretation also has an unresolved energy-transfer/Zn-contamination caveat. AZ03–AZ06 have coordinates and rates but share the same protein family, have nearly identical metal-center separations (about 16.6–17.0 Å), and differ in redox-label chemistry and acceptor states. They are not independent test groups for a pooled model.
- Two tuna cytochrome c observations are intermolecular reactions in one Zn:Fe cocrystal system. The exact mixed-crystal coordinates are absent and 3CYT is only the refinement reference. CY01 includes a derived subtraction; it is not an independent direct site-pair rate.
- Four Re126WW records are sequential solution-photocycle time constants from one engineered azurin construct. Reciprocal time constants are apparent rates, and the recovery step has no unique donor/acceptor pair. They cannot be pooled with single-step crystal ET rates.
- Six additional azurin-site rates are cited from a secondary review without matched primary records and locally mapped structures; they remain on manual hold.

The source and site mapping rules therefore give **zero independent held-out groups**. Although four azurin entries have local reference structures and rate values, those observations do not qualify as an independent test set, and their distinct labels do not share a demonstrated common Marcus parameterization. The data do not support fitting or comparing distance-only, Marcus, and hopping models under the frozen endpoints.

## Metrics and disposition

Held-out log-rate MAE/RMSE, Spearman correlation, rate-ratio error, pathway order, and model exclusions are all **not estimable** for the requested benchmark. They are not zero. No model was fit, and no holdout was opened. The eligible mapped cases remain descriptive structure/kinetics records only.

T174 is blocked until an independent dataset supplies matched donor/acceptor assignments, comparable rate definitions and conditions, and enough independent systems for a frozen group holdout. T176–T179 inherit this missing chemical benchmark for claims about perturbation effects and added ET value.
