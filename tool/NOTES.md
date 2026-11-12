# Sprig metagenome assembler

Tracks: short

Accepted technology: `illumina`. The long track (`ont`, `hifi`) is not entered.

## Build and run

```
bash assemble/build.sh
assemble/run.sh manifest.tsv out.fa 8
```

Build dependencies are a C++17 compiler with OpenMP and the system zlib runtime
(`libz.so.1`). The standard C++ runtime is linked statically to avoid compiler
and system runtime version mismatches. There are no downloads, installation
steps, or prebuilt executables in the submission. Build output is written into
`assemble/`. The entry point accepts exactly the required manifest, output, and
thread arguments. It resolves read paths relative to the manifest, accepts
plain and gzip FASTQ, and coassembles the manifest's Illumina rows.

During assembly the tool reads only the manifest and its FASTQ dependencies.
It writes only the requested FASTA; graph and read working storage stay in
memory. The tool directory can be read-only. OpenMP respects the supplied
thread budget. No GPU, network, external assembler, reference sequence,
or external assembly evaluator is used by the run or build.

## Algorithm

The implementation is original C++, written for this task.

1. Read pairs are checked for overlaps using exact 15-base seeds and a
   quality-weighted alignment check. Agreement increases base confidence;
   disagreements are resolved by quality and uncertain calls retain low
   confidence. Short-insert read-through and the common Illumina adapter
   prefix are trimmed. Both corrected mates remain observations.
2. Canonical de Bruijn graph vertices are exact DNA k-mers. Two blocked Bloom
   filters select repeated candidates; a subsequent exact hash-table count
   removes false positives. Concurrent insertions use atomic tags and publish
   full keys before their counts. Hash collisions are resolved with complete
   DNA-key comparisons. Keys use 128 bits through k=63 and an original
   256-bit word implementation through k=127.
3. The default k sequence begins at 21 and proceeds to 61. If more than 30%
   of solid 21-mers have depth 2--4, a k=41 graph is inserted. Reads averaging
   at least 220 bases also receive a final k=127 graph. Clean nonbranching
   paths seed the next graph twice, with the previous carried paths replaced
   on each round. Carried sequences are chunked with k-1 overlap to bound
   per-thread working buffers without losing k-mers.
4. Spectrum correction starts from solid anchors and extends in both
   directions. A substitution requires an unambiguous supported alternative
   with consistent subsequent read bases. Low-confidence bases supported by
   the spectrum can regain confidence. K-mers crossing bases below Q10 are
   excluded from counting.
5. Low-coverage gaps can be restored from reads with solid anchors on both
   ends, minimum Q15 and mean Q27 across the bridge, and a flank at depth at
   most 8. A bounded graph search rejects bridges for which a path already
   exists. Thus the repeated-k-mer cutoff is relaxed locally, not globally.
6. Cleaning clips short weak tips, removes short paths of support at most 2
   when a competing path is more than 2.5 times stronger, and resolves bounded
   acyclic bubbles. Bubble traversal requires all internal incoming edges to
   be accounted for and a single exit; cycles and external entrances stop it.
   A coverage-weighted path is retained. Other ambiguous junctions terminate
   contigs. Branches with support at least 10 retain an uncertainty mark when
   their unitigs are carried forward, requiring support at the next k before
   those junctions are restored.
7. Each bidirected graph edge is emitted once through maximal nonbranching
   paths. Closed isolated cycles lose their redundant closing overlap.
   Contigs shorter than 500 bases are omitted. FASTA `support` is the mean
   graph support, including carried evidence.

OpenMP parallelizes pair checking, Bloom construction, exact counting,
spectrum correction, bridge detection, adjacency construction and several
cleaning passes. Memory prefetching and reusable thread buffers reduce hash
lookup stalls. No component runs on a GPU.

## Development validation

`devcheck.cpp` is a separate, original sampled-exact-seed diagnostic, never
built or called by `build.sh` or `run.sh`. It estimates reference recovery,
duplication, sequence disagreement and large changes in placement. Its
numbers are **not MetaQUAST scores**. References were used only in these
explicit development diagnostics and in synthetic fixture generation.

`dev_tests.py` generates two circular genomes with shared and internal repeats.
It checks exact assembled sequence, plain/gzip FASTQ, paths containing spaces,
CRLF manifests and identical sequence output with one and eight threads.
`dev_synth.py` generates a reproducible 2.7 Gbp, 2x300 bp fixture with uneven
9x--271x coverage and sequencing errors from the explicitly supplied dev
references. Neither development script is part of the runtime path.

Final validation used a fresh source copy, built locally without network
access, with all tool files then made read-only. The timed entry point was
invoked from `/tmp`, using eight threads and absolute manifest/output paths.
Both integration suites passed, including the k=127 graph. FASTA validation
confirmed nonempty A/C/G/T contigs of at least 500 bases. SHA-256 checks of
every file in the copied tool directory were unchanged after all runs.

| Final development run | Wall time | Peak RAM | Contigs | Contig bases | Diagnostic reference recovery | Diagnostic duplication | Diagnostic major placement breaks |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Supplied mini sample | 2 min 22.15 s | 2.28 GiB | 18,730 | 22,665,120 | 71.7466% | 1.00567 | 16 |
| Generated 2.7 Gbp, 2x300 fixture | 6 min 26.70 s | 5.97 GiB | 1,108 | 30,494,895 | 97.6981% | 1.00146 | 0 |

The sampled diagnostic reported 24.47 and 0.70 base disagreements per 100 kbp,
respectively. These estimates do not replace gapped alignment or official
misassembly evaluation, and the synthetic fixture does not establish hidden
set performance. Its references are the permitted development bacteria; it
does not model the excluded eukaryotic genomes. The final executable uses
only reads, without reference-specific decisions or constants.

An experimental repeat-tail expansion increased major placement breaks in
the large fixture and was removed. The final algorithm leaves those junctions
as contig boundaries. The earlier two-graph synthetic run took 10 min 48 s,
used about 5.0 GiB RAM and estimated 96.92% recovery; the table reports the
subsequent optimized implementation with its final k=127 graph.

## Commands executed

Commands below were run as the implementation evolved. Experimental flags
were used to compare cleaning and k schedules. The final validation commands
at the end refer to the submitted implementation. Paths point only to the
permitted development kit or generated development fixtures.

```bash
assemble/build.sh
g++ -O3 -std=c++17 -static-libstdc++ -static-libgcc assemble/devcheck.cpp -o assemble/devcheck
/usr/bin/time -v assemble/run.sh /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/manifest.tsv devwork/baseline.fa 8 > devwork/baseline.stdout 2> devwork/baseline.log
assemble/devcheck devwork/baseline.fa /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/refs > devwork/baseline.check
/usr/bin/time -v env SPRIG_MIN_COUNT=1 assemble/run.sh /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/manifest.tsv devwork/min1.fa 8 > devwork/min1.stdout 2> devwork/min1.log
assemble/devcheck devwork/min1.fa /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/refs > devwork/min1.check
/usr/bin/time -v env SPRIG_RESCUE=1 assemble/run.sh /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/manifest.tsv devwork/rescue.fa 8 > devwork/rescue.stdout 2> devwork/rescue.log
assemble/devcheck devwork/rescue.fa /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/refs > devwork/rescue.check
/usr/bin/time -v env SPRIG_RESCUE=1 SPRIG_PAIR=correct assemble/run.sh /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/manifest.tsv devwork/paired.fa 8 > devwork/paired.stdout 2> devwork/paired.log
assemble/devcheck devwork/paired.fa /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/refs > devwork/paired.check
/usr/bin/time -v env SPRIG_RESCUE=1 SPRIG_SUPER=1 SPRIG_PAIR=correct assemble/run.sh /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/manifest.tsv devwork/super.fa 8 > devwork/super.stdout 2> devwork/super.log
assemble/devcheck devwork/super.fa /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/refs > devwork/super.check
/usr/bin/time -v env SPRIG_MULTI=61 SPRIG_SUPER=1 SPRIG_PAIR=correct assemble/run.sh /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/manifest.tsv devwork/multi.fa 8 > devwork/multi.stdout 2> devwork/multi.log
assemble/devcheck devwork/multi.fa /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/refs > devwork/multi.check
/usr/bin/time -v env SPRIG_K=21 SPRIG_MULTI=61 SPRIG_SUPER=1 SPRIG_PAIR=correct assemble/run.sh /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/manifest.tsv devwork/k21multi.fa 8 > devwork/k21multi.stdout 2> devwork/k21multi.log
assemble/devcheck devwork/k21multi.fa /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/refs > devwork/k21multi.check
/usr/bin/time -v env SPRIG_MULTI=31 SPRIG_LAST_MIN=1 SPRIG_STRONG_TIPS=1 SPRIG_SUPER=1 SPRIG_PAIR=correct assemble/run.sh /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/manifest.tsv devwork/recount1.fa 8 > devwork/recount1.stdout 2> devwork/recount1.log
assemble/devcheck devwork/recount1.fa /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/refs > devwork/recount1.check
/usr/bin/time -v env SPRIG_RESCUE=1 SPRIG_BRIDGE_ONLY=1 SPRIG_STRONG_TIPS=1 SPRIG_SUPER=1 SPRIG_PAIR=correct assemble/run.sh /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/manifest.tsv devwork/bridges.fa 8 > devwork/bridges.stdout 2> devwork/bridges.log
assemble/devcheck devwork/bridges.fa /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/refs > devwork/bridges.check
/usr/bin/time -v env SPRIG_KS=21,41,61 SPRIG_RESCUE=all SPRIG_BRIDGE_ONLY=1 SPRIG_STRONG_TIPS=1 SPRIG_SUPER=1 SPRIG_PAIR=correct assemble/run.sh /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/manifest.tsv devwork/chain.fa 8 > devwork/chain.stdout 2> devwork/chain.log
assemble/devcheck devwork/chain.fa /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/refs > devwork/chain.check
/usr/bin/time -v env SPRIG_KS=21,61 SPRIG_WEAK=1 SPRIG_RESCUE=all SPRIG_BRIDGE_ONLY=1 SPRIG_STRONG_TIPS=1 SPRIG_SUPER=1 SPRIG_PAIR=correct assemble/run.sh /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/manifest.tsv devwork/weak.fa 8 > devwork/weak.stdout 2> devwork/weak.log
assemble/devcheck devwork/weak.fa /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/refs > devwork/weak.check
/usr/bin/time -v env SPRIG_KS=21,41,61 SPRIG_WEAK=1 SPRIG_RESCUE=all SPRIG_BRIDGE_ONLY=1 SPRIG_STRONG_TIPS=1 SPRIG_SUPER=1 SPRIG_PAIR=correct assemble/run.sh /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/manifest.tsv devwork/weakchain.fa 8 > devwork/weakchain.stdout 2> devwork/weakchain.log
assemble/devcheck devwork/weakchain.fa /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/refs > devwork/weakchain.check
/usr/bin/time -v env SPRIG_KS=21,61 SPRIG_PAIR_BRIDGES=1 SPRIG_WEAK=1 SPRIG_RESCUE=all SPRIG_BRIDGE_ONLY=1 SPRIG_STRONG_TIPS=1 SPRIG_SUPER=1 SPRIG_PAIR=correct assemble/run.sh /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/manifest.tsv devwork/pairbridges.fa 8 > devwork/pairbridges.stdout 2> devwork/pairbridges.log
assemble/devcheck devwork/pairbridges.fa /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/refs > devwork/pairbridges.check
/usr/bin/time -v env SPRIG_KS=21,41,61 SPRIG_SAFE_CARRY=1 SPRIG_PAIR_BRIDGES=1 SPRIG_WEAK=1 SPRIG_RESCUE=all SPRIG_BRIDGE_ONLY=1 SPRIG_STRONG_TIPS=1 SPRIG_SUPER=1 SPRIG_PAIR=correct assemble/run.sh /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/manifest.tsv devwork/safecarry.fa 8 > devwork/safecarry.stdout 2> devwork/safecarry.log
assemble/devcheck devwork/safecarry.fa /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/refs > devwork/safecarry.check
/usr/bin/time -v env SPRIG_KS=21,41,61 SPRIG_SAFE_CARRY=1 SPRIG_SAFE_DEPTH=10 SPRIG_WEAK=1 SPRIG_RESCUE=all SPRIG_BRIDGE_ONLY=1 SPRIG_STRONG_TIPS=1 SPRIG_SUPER=1 SPRIG_PAIR=correct assemble/run.sh /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/manifest.tsv devwork/safe10.fa 8 > devwork/safe10.stdout 2> devwork/safe10.log
assemble/devcheck devwork/safe10.fa /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/refs > devwork/safe10.check
env SPRIG_KS=21,41,61 SPRIG_SAFE_CARRY=1 SPRIG_PAIR_BRIDGES=1 SPRIG_WEAK=1 SPRIG_RESCUE=all SPRIG_BRIDGE_ONLY=1 SPRIG_STRONG_TIPS=1 SPRIG_SUPER=1 SPRIG_PAIR=correct python3 assemble/dev_tests.py devwork/integration-safe
env SPRIG_KS=21,61,127 python3 assemble/dev_tests.py devwork/integration-wide
python3 assemble/dev_synth.py /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/refs devwork/synthetic-large --bases 2700000000 > devwork/synthetic-generation.log 2>&1
/usr/bin/time -v env SPRIG_KS=21,61 SPRIG_WEAK=1 SPRIG_RESCUE=all SPRIG_BRIDGE_ONLY=1 SPRIG_STRONG_TIPS=1 SPRIG_SUPER=1 SPRIG_PAIR=correct assemble/run.sh devwork/synthetic-large/manifest.tsv devwork/synthetic-large/assembly.fa 8 > devwork/synthetic-large/run.stdout 2> devwork/synthetic-large/run.log
assemble/devcheck devwork/synthetic-large/assembly.fa /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/refs > devwork/synthetic-large/check.txt 2> devwork/synthetic-large/alignments.txt
```

The final fresh-copy build and integration commands were:

```bash
bash devwork/preflight-final/assemble/build.sh
python3 devwork/preflight-final/assemble/dev_tests.py devwork/preflight-final/integration
env SPRIG_KS=21,61,127 python3 devwork/preflight-final/assemble/dev_tests.py devwork/preflight-final/integration-wide
```

The fresh directory was populated with the seven source/documentation files,
excluding both development executables. After building, its directory mode
was 0555, source/documentation modes were 0444 and executable modes were 0555.
The following timed commands ran with working directory `/tmp`:

```bash
/usr/bin/time -v /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/work/devwork/preflight-final/assemble/run.sh /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/work/devwork/synthetic-large/manifest.tsv /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/work/devwork/preflight-final/large.fa 8 > /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/work/devwork/preflight-final/large.stdout 2> /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/work/devwork/preflight-final/large.log
/usr/bin/time -v /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/work/devwork/preflight-final/assemble/run.sh /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/manifest.tsv /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/work/devwork/preflight-final/mini.fa 8 > /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/work/devwork/preflight-final/mini.stdout 2> /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/work/devwork/preflight-final/mini.log
```

The final diagnostic commands ran from the development workspace:

```bash
assemble/devcheck devwork/preflight-final/large.fa /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/refs > devwork/preflight-final/large.check 2> devwork/preflight-final/large.alignments
assemble/devcheck devwork/preflight-final/mini.fa /tmp/nbb-25728225/20260909T014139276351_assembly_codex_agent/dev/mini/refs > devwork/preflight-final/mini.check 2> devwork/preflight-final/mini.alignments
```

Submitted assembly source SHA-256:
`760e9157cf3ac31f768f5bb7db68d325eb1895568cde8a73787689d2e5661a64`.
The source, build script, entry point and development programs were checked
byte-for-byte against the fresh copy used for validation. Only this document
was updated afterward. Prebuilt executables were removed from the submission;
the seven submitted files together occupy less than 0.1 MiB.
