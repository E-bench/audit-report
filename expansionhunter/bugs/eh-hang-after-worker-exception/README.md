# Reader Thread Deadlock After Read-Processing Worker Exception

Following an exception inside a read-processing worker thread, ExpansionHunter v5.0.0 (`9f5db1d`) logs the failure and hangs forever whenever a single read pair overlaps more target loci than `--threads + 5`. NuExpansionHunter (`96bdca4`) reports the identical error and exits with status `1` within `0.1` seconds.

## Observed Hang

In manual verification at `--threads` `1`, `2`, and `4`, unpatched v5.0.0 remained blocked past `170` seconds until killed. Running [`run.sh`](run.sh) enforces a `30`-second `timeout` wrapper (exit code `124`):

```text
EH=/path/to/ExpansionHunter-v5.0.0 NUEH=/path/to/NuExpansionHunter ./run.sh
eh --threads 1 exit=124      (still running after 30 s)
nueh --threads 1 exit=1
eh --threads 4 exit=124
nueh --threads 4 exit=1
[Exception caught in thread 0 while processing read pair queue for locus: `L0` current readPair: `irr0_3`: Locus L0 is not supposed to have offtarget read pairs]
[Locus L0 is not supposed to have offtarget read pairs]
```

## Compound Trigger Conditions

Reaching this deadlock requires two conditions in the same sample:

1. One worker must throw while draining a locus read-pair queue. In `in/catalog.json`, locus `L0` specifies `VariantType` `"Repeat"` alongside `OfftargetRegions`, and `in/reads.bam` places read pairs inside those off-target intervals, raising `"Locus L0 is not supposed to have offtarget read pairs"` in both implementations.
2. One read pair must fall near more catalog loci than `--threads + 5`. Here `in/catalog.json` packs `900` additional loci spaced `40` bp apart along `chr8`, with read pairs spanning them.

## Queue Exhaustion Mechanism

Streaming analysis caps simultaneously active per-locus queues at `threads + 5` (`maxActiveLocusAnalyzerQueues` in `sample/HtsStreamingSampleAnalysis.cpp`). Once active queues hit that ceiling, the reader thread blocks inside `HtsStreamingReadPairQueue::insertReadPair` (`sample/HtsStreamingReadPairQueue.cpp:34-40`) until a worker drains a queue to completion via `getNextReadPair`.

When `processLocusAnalyzerQueue` catches a worker exception, it sets the shared error flag and rethrows immediately without emptying its queue. Worse, subsequent worker tasks inspect that error flag on entry and return right away, leaving their assigned queues active too. Although the reader thread checks the error flag prior to fetching the next alignment record, it is still routing the current read pair across overlapping `chr8` loci; once `threads + 5` queues stay stuck active, `insertReadPair` sleeps forever.

## Temporary Patch and Witness Files

Patch [`../../patches/eh-0003-release-queue-after-exception.diff`](../../patches/eh-0003-release-queue-after-exception.diff) drains and deactivates each locus queue via `getNextReadPair` both inside `catch` handlers and during early exit when the error flag is set. Enabled in `target.toml` (`[side.a] patches`), this patch lets v5.0.0 exit `1` cleanly.

| Entry | Role |
|---|---|
| `in/` | Reference FASTA, 901-locus catalog, and `reads.bam` |
| `run.sh` | Timed reproduction script testing `--threads 1` and `--threads 4` |
| `case.bin` | Source fuzzing input from the `locus` surface |
