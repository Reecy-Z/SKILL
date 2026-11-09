# Labels — authority for reaction annotation and label admission

Use the bundled `reaction-step-taxonomy.json`; it supplies vocabulary, not source
chemistry. Annotate every exact candidate ID, including failed/held/superseded
candidates. Revisit affected annotations after a source/model/mapping correction.

Choose the most specific source-supported directed R→P event. OA versus RE
requires direction and metal/ligand interpretation; insertion versus elimination
requires actual groups; C–H activation alone does not prove CMD/OA/metathesis.
Distinguish H+, H−, H-radical and coupled electron/proton motion. Association,
dissociation and exchange require complete participants; a multistep substitution
is not one elementary exchange. A bond-difference count or formal OS alone is
insufficient. Preserve author terminology and explain taxonomy normalization.

Granularity is independent: elementary means one source-supported immediate event;
multistep_net uses step_type=net_transformation, net_type and the known sequence;
unresolved means the immediate connection is not established. Missing TS
coordinates or qualified constructed endpoints alone do not make it unresolved.
`concerted_composite` is one evidenced concerted event with its coupled changes,
not hidden intervening intermediates. `other_source_defined_elementary` needs a
useful explicit subtype. New enums require an explicit taxonomy revision.

## Uncertainty and admission

A structurally/source-connected elementary pair is not excluded solely because a
broad/fine mechanism name remains uncertain. Use an appropriate *_unspecified
step with label_status=broad_only, or step_type/label_status=unresolved, recording
exact limitations without fabricating a class. Keep independently established
elementary granularity. Uncertain mapping, identity or elementary adjacency still
blocks structural admission under [sources](sources.md). Net transformations stay
outside elementary admission regardless of a confident net-chemistry name.

`strict_elementary_eligible` denotes the fine-label subset only: fine_clear,
elementary, high/moderate confidence and record_compatible. It is not a structural
admission switch. Broad/unresolved labels remain outside that subset. A future
explicit fine-only selection may export a separate view. Never discard difficult
candidates to manufacture 100% fine-label coverage. Report all label-status counts.

## Input and checks

The bundle has `reaction_labels:{schema_version:1,
 taxonomy_id:houk_v2_reaction_labels_v1,evidence:{ID:item},labels:[row...]}`.
Each row contains pair_id, paper_id, step_type, subtype (nullable), net_type
(nullable), step_sequence, label_status, granularity, confidence,
direct_connection_evidence, source_relation, reason, evidence_ids,
record_compatible, record_compatibility_reason, limitations and
strict_elementary_eligible. Use taxonomy enums, not newly invented status names.

Evidence kind is original_pdf, original_source or record_metadata, with absolute
path, SHA256, locator and observation. PDF items also need physical_page. Clear
and broad mechanism claims require original-source evidence; record metadata can
only support an explicit unresolved correspondence. Preserve author-explicit
versus inferred assignments and reported IRC versus independently executed IRC.

Labels use identical keys to the candidate census; final LMDB embeds only admitted
rows while input retains every candidate row. Merge/remap IDs and evidence keys
explicitly. `validate_reaction_labels.py` is a standalone diagnostic; normal final
release runs its checks in the single readback, not an extra mandatory pass.
