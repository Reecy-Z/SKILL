# Lightweight execution control

For a paper, use one owner, one task and one result. For a batch add one status
table and resource limits. No additional ACK or lease protocol is required.

Review the source candidate census early to expose missing models before expensive
calculations. Reuse unchanged qualified structures and exact-input calculations;
a source/model change invalidates only its dependent work.

Export and collection perform structural/integrity checks, not another complete
source review. Run one independent final molecular/TS/link validation. Do not
recursively rerun paper validators through every collection level.

Investigate an observed stall or error before retrying. Record the actionable
reason and continue independent work when possible; do not manufacture an
approval queue or restart a working calculation on a fixed polling schedule.

On user stop, cancel owned processes and queued work, retain the current state,
and do not resume without instruction. A skill change never resumes the batch.
