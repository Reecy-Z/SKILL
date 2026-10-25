# One paper, one owner

Use one paper subagent and a coordinator. Reuse the user's model/effort choices;
do not add chemical-review or validation agents for the same paper. The paper
agent performs source review, needed calculations and validation; the coordinator
checks the handoff and collects results.

A task needs paper/source location, scope and a new output directory. A final
result needs counts, unresolved reasons, output and validation path. Do not require
separate ACK, lease, review-signature or lifecycle files. Start/end timestamps are
enough unless detailed timing was requested.

For batches keep one status table (queued/running/done/blocked) and limit local
jobs to available CPU/RAM. Publish ready papers without waiting for slow ones.
If progress stops, obtain the actual blocker before retrying; rerun only affected
work. Avoid repeated reminders or speculative restarts.

Keep one owner per paper. When reassigning, stop the previous owner's calculations
before continuing. On user stop, cancel only owned work and preserve inputs,
unfinished calculations and validated outputs. Resume only on user instruction.
Close owned files/pools/processes when done. Do not claim or require proof of
unobservable host model-memory reclamation.

A completed handoff preserves source evidence, current structures and candidate
outcomes. Final validation is a separate program in a fresh process, not a second
chemical opinion. Do not repeat the paper's full analysis in the coordinator.
