# Source-reviewed inputs

Start from actual article/SI/supporting materials. `parse_materials.py` produces
unreviewed native coordinate candidates; it does not assign elementary edges or
certify identity. Preserve literal titles, source file hashes, physical pages/
locators, units, native atom order and extraction uncertainty.

For calculations, create endpoint, candidate and gate manifests following
[production enrollment](production-enrollment.md). Endpoints bind a specific
source occurrence, full explicit-H model, q/M with assignment origins, source
geometry and reviewed source BE. Candidates bind the actual elementary edge and
its complete R/P component inventories, real TS or explicit geometry absence,
specific step label and exact source evidence. Gates bind identity/state/OSS,
atom mapping and source-BE approval to those exact inputs.

Do not bootstrap a principal-path archive, infer edges from coordinate ordering,
or treat a previous paper's finding as this paper's source judgment. Coincident
XYZ with distinct titles/pages remain distinct occurrences. Cross-paper
coordinate reuse, when explicitly intended, retains the donor paper's source
identity plus target-paper evidence for its participant role.

Review charge/state against local evidence, full model and atom-pool conservation;
see [charge and spin](charge-and-spin-screening.md). Retain missing values and
user-authorized defaults as such. Source-confirmed OSS or unresolved identity is
not silently repaired. Source-supported author bonding corrections preserve raw
and corrected matrices with exact evidence; see [author bonding](author-bonding-model.md).
Reviewed metal contact overrides bind the atom pair, reference geometry and
hash-verified source drawing; they do not change global distance cutoffs.

Construct only resolved models under [constructed R/P](constructed-reactant-endpoints.md)
or [R/TS-derived P](constructed-product-endpoints.md), with explicit generated
origins, actual qualification and graph checks. The bundled free-fragment
constructor cannot masquerade as a generic constructed-metal adapter. Construction
never creates missing published rows or authorizes TS generation.

After qualification, write the [current release bundle](source-ts-storage.md),
including every candidate outcome and all real TS, then export directly. Keep
scientific evidence in that bundle/referenced artifacts without recreating old
review-directory layouts or projection LMDBs.
