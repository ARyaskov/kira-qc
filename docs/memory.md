# Resource budget

Use `--memory-limit MIB` (default 2048) to reject work whose estimated memory
would exceed the budget. The check runs before creating worker queues and
before adding a record to the packed buffer or sequence index. It allows
for queued chunks, worker-local positional and k-mer histograms, adapter
events, per-lane tile widths, length maps and sequence arenas during reduction.
Each chunk holds at most 65,536 records, even when reads are empty. Automatic
quality detection retains at most eight full chunks.

The estimate assumes distinct sequence keys up to the tracking window and
charges all candidates for exact and sampled strategies. Repetitive libraries
can therefore be rejected conservatively. This is not an operating-system
RSS limit. Parser buffers, report rendering, allocator overhead, compression,
and custom reference data can change actual usage. Reduce workers, use a
bounded window or increase the budget when appropriate. Long mode avoids
per-position arrays but changes which scientific metrics are calculated.
