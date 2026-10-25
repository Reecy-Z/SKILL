# Constructing a missing product from reviewed R/TS evidence

## Authorization and eligibility

The user authorizes constructing a missing product/intermediate P, including a
transition-metal complex or a complete disconnected product pool, when the paper,
the actual starting structure R and its associated TS together clearly establish
P's bonding model. Run actual GFN2-xTB and admit a pair when optimized P retains
that model and the ordinary pair gates pass. Do not stop at a missing published P
coordinate table when this route is feasible. No per-product permission request
is needed within an already authorized full workflow.

First verify the actual current raw materials lack this P geometry. Prefer an
available, reviewed native P or explicit IRC endpoint. This authorization does not
replace published endpoints or repair a known-conflicting P by silently dropping
it. This reference describes the actual-R/TS route. Missing R, or R/P defined by
explicit source diagrams without TS Cartesian data, follows the separately
supported [constructed-reactant route](constructed-reactant-endpoints.md).
A missing native R is not itself a terminal hold under that extension.

Bind the inference to a source-supported **single elementary step**, exact R/TS
occurrences, PDF hashes/pages and complete native atom mapping. Specify the full
expected P before optimizing: covalent connectivity and bond orders, H parentage,
metal donors/coordination and hapticity, relevant diagonal-electron/formal metal
model, component membership, required stereochemistry, q/M and their assignment
origins. Retain unreported source M separately from a working assignment.

Preserve every atom, including the metal, ligands, explicit H, counterions and
coproducts in the complete pool. Resolve component charges and spin coupling;
exactly one transition-metal atom must remain in each complete endpoint. Do not
invent a participant or electron/proton reservoir to balance a proposed graph.
Knowing only the organic product does not resolve an unknown metal fragment.
Different coordinate seeds of one established graph are allowed. Unresolved
alternative metal-coordination graphs remain hypotheses; lowest xTB energy or
nearest distance alone does not establish the source product identity.

## Construction and qualification precede pair-production relaxation

1. Save a hash-bound inference receipt and expected graph/electronic model. Map
   the actual R and TS atom identities before deriving changes; equal element
   order, a nearby geometry or a paper-specific atom number is not a general map.
2. Generate initial P coordinates from those R/TS geometries, applying only the
   inferred elementary bond changes and preserving the unaffected scaffold and
   required stereo. Record edits, alignment/displacements, seeds and atom order.
   A reported imaginary frequency value is not a normal-mode vector. Only claim
   mode following when the actual vector/calculation is available. An edited
   TS-derived P seed is a generated endpoint, not the original TS optimized and
   relabeled as a minimum.
3. Run actual gas-phase GFN2-xTB with explicit q and `uhf=M-1`. This is the
   **construction/qualification** calculation. Leave the forming/breaking bonds
   and relevant metal/coordination motion free to test the proposed graph; do not
   freeze their R/TS positions using the later production union. Remove temporary
   construction restraints that would force the tested bonding before the
   acceptance relaxation. Embedding, force fields, a favorable energy, or a graph
   held in place by those restraints do not replace a converged xTB result.
4. Reconstruct the optimized full TMC-BE independently and compare it to the
   predeclared model. Check exact counted bond orders, H parentage, original
   donors/hapticity, stereochemistry, diagonal electrons, OS/CBC, weighted electron
   totals, state, native atom order and complete atom inventory. Do not copy the
   expected B onto optimized coordinates. Apply only separately evidenced existing
   resonance/weak-contact rules. A changed graph, SCC/optimization failure, new
   proton transfer or unresolved electronic identity remains outside the LMDB;
   do not redefine the expected graph afterward just to accept a failed candidate.
5. Once P passes, retain that qualified geometry and its reviewed BE as the
   explicitly **constructed** P reference. Stage it with the actual source R BE,
   full-pool mapping and pair-specific metal + complete direct shell + reaction
   atom union. Derive the reaction atoms from these two reviewed references before
   the first **pair-production** constrained relaxation. This preserves the usual
   freeze policy without requiring a nonexistent source-native P matrix or
   freezing a TS into P. Reuse the qualification calculation only if its physical
   inputs and constraints exactly match the staged request; otherwise calculate
   the new context and check full electronic identity again.

Construction qualification does not waive R optimization, source/TS inventory,
mapping, charge/spin/OSS, competing-path selection, full electronic identity,
independent native/readback validation or retention of extracted source TS in the final LMDB. For actual disconnected
components, keep per-component state, graph and optimization proofs, then use the
normal block-diagonal assembly and rigid-packing rules. Do not infer new bonds
from a storage packing or split a source-bound encounter complex just to obtain a
preferred graph.

## Admission evidence and provenance

The source-supported elementary assignment, explicit P inference and successful
xTB bonding check are sufficient connection evidence for this authorized route
when the remaining gates pass. **Do not add mandatory IRC, new DFT or frequency
calculations as a blanket prerequisite.** They can resolve a specific uncertainty
or strengthen evidence, but their absence alone does not exclude an otherwise
clear, validated constructed P. Optimization by itself does not prove an IRC
connection or an unconstrained minimum. Label that evidence honestly; a GFN2
relaxation of a DFT-derived seed is not a DFT IRC calculation.

Retain a stable construction ID and an auditable receipt containing:

- `constructed_P=true`, `geometry_origin` and `provenance` set to
  `user_authorized_R_TS_constructed_product`, and
  `source_published_coordinates=false`;
- `review_status=constructed_product_bonding_verified` only after actual xTB
  qualification and the independent expected-model comparison pass; this is the
  review status required of the versioned constructed-product adapter;
- exact source R/TS occurrence IDs, geometry hashes and atom maps, plus the
  original paper evidence establishing the elementary step and inferred P model;
- the expected full bonding/electronic specification and hash, construction
  implementation/settings/seed, initial P XYZ/hash and qualified P XYZ/hash;
- actual xTB executable/settings/state, convergence records, pre/post BE and
  comparison proof, component/packing details where applicable, and all failures;
- `connection_evidence_level=source_R_TS_product_bonding_inference`, with
  `irc_verified=false` unless an independently checked IRC actually exists.

Generated P has no invented PDF coordinate page, native P occurrence or published
coordinate hash. Preserve real PDF/R/TS hashes in **inference evidence**, separate
from generated-coordinate provenance. An implementation's `source_coordinates`
compatibility field may contain the declared constructed reference only when its
origin is explicit throughout staging, native records, export and independent
validation. It must never acquire `source_visual_verified` for nonexistent P rows.

Keep successful constructed-P pairs eligible for the same final LMDB,
with these provenance fields and their actual source TS retained under
[source TS storage](source-ts-storage.md). Constructing P does not authorize
generating, optimizing or completing a missing TS. Report native-P and constructed-P accepted
counts separately. Reconcile each attempted construction and non-admission with
the actual LMDB keys. Preserve ambiguous inference, failed construction/optimization
and changed-bonding reasons separately; an unattempted calculation is not a failure.

## Versioned handoff and existing helper boundary

The installed `fragment_construction.py` generates zero-metal free participants.
Stock v1/v2/v3 structure gates recognize that existing construction origin and
otherwise expect native coordinate-source evidence. They do not implement this
constructed-metal-P contract. A separately versioned, executed R/P adapter is
documented in [constructed reactants](constructed-reactant-endpoints.md); it is
paper-scoped rather than a bundled generic implementation. Do not reuse a fake
PDF coordinate record or the SMILES-fragment origin to make those gates accept P.

For an executing paper run, preserve its compiler bundle first and implement the
scoped construction provenance, expected-model gate and export/readback handling
in a separately versioned helper/adapter. Keep its admission checks and schemas
explicit, with positive construction/optimization/readback controls and negative
changed-graph/source-binding cases. A legacy adapter rejection is an encoding
task, not a scientific missing-P exclusion. A documentation update does not claim
that these numerical/helper changes have already been implemented. Existing
released LMDBs and bound helper bytes stay immutable; rebuild only into a new
version when a paper is actually requested for reprocessing.
