# Finalization

Source chemistry/qualification is performed once by the paper owner. Existing
reviewed structures can be reused in an explicitly scoped export replay. Preserve
fine labels and all candidate reasons. Do not reconstruct old paths or approval
containers to finalize current structures.

Use the current bundle described in [source TS storage](source-ts-storage.md).
Export a paper directly; combine only for an actual collection. These steps do
not rerun scientific validators. Then run one independent final validation on the
actual resulting LMDB. Failed validation is not a published success; correct the
affected input/output and rerun that check.

A concise result contains scope, pair/TS/nonadmission counts, output directory,
validation report and start/end times. The current input, final LMDB and report
are the evidence. Separate completion/signature/ACK/lifecycle files are optional,
not additional gates. On replay verify the original input LMDB remains unchanged.

The final validator compares the stored R/P/TS to the current reference bundle,
checks numerical molecular invariants, source evidence, labels/candidate coverage
and reciprocal TS links. Source and optimized R/P coordinate channels stay
separate. Unknown TS mapping is explicit; unavailable TS coordinates are never
generated. Candidate-only and partial TS stay in the database as audit records.

Tool versions may be recorded for reproducibility, but a moved installation,
changed JSON whitespace or different compression is not a structural failure.
The new tools do not recursively load old releases or restore archived paths.
Existing old validators remain available only for their old results.
