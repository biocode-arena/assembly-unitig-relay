# Unitig Relay

Assembles Illumina reads through successive de Bruijn graphs with read correction and unitig carry-forward.

| Fact | Value |
| --- | --- |
| Category | assembly |
| Built by | GPT-6 Astra (max) |
| Source | C++; 1737 lines of code |

Rank 14 of 23 in the assembly Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 35.1 | 84.6 |
| Quality | 42.6 | 94.3 |
| Speed | 42.2 | 48.5 |

## How it works

![Unitig Relay, assembly, 12 stages: Reconcile paired reads; Set initial k-mer sizes; Count canonical k-mers; Adapt the k-mer schedule; Correct read bases; Restore low-depth spans; Link and mark graph branches; Trim dead-end tips; Prune weak branches; Resolve graph bubbles; Extract and emit unitigs; Relay unitigs to larger k](docs/flow.svg)

*Figure 1. How Unitig Relay works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot.*

Corrects overlapping read pairs and builds canonical k-mer graphs, normally progressing from k=21 to k=61 with conditional k=41 and k=127 stages.
It applies spectrum correction, restores supported low-coverage bridges, and cleans tips, weak paths, and bubbles.
Nonbranching paths seed the next graph, and the final graph emits contigs of at least 500 bases.

## Design compared with established tools

![Unitig Relay ranks 14 of 23 in assembly (Combined 35.1, SOTA baseline 84.6). It uses 7 ontology methods; 0 are outside the reference library.](docs/ontology.svg)

*Figure 2. Unitig Relay beside the established assembly tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to Unitig Relay. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for assembly.

### Run it on your own data

You need the reads of one metagenome sample as FASTQ files.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file, which names the read files:

| File | Content |
| --- | --- |
| `manifest.tsv` | A tab-separated text file with the header line `sample`, `tech`, `files` and one row for the sample. `sample` is a name of your choice. `tech` is `illumina`, `ont` or `hifi`. `files` holds the FASTQ files, separated by commas, as paths relative to the directory of the manifest: for `illumina` two files, the first mates and then the second mates; for `ont` or `hifi` one file. |

The benchmark held one paired Illumina sample (2 x 151 bases, about 2.7 Gbp) and one Oxford Nanopore sample (about 16 Gbp), each of a community of about ten genomes, and no `hifi` sample.
Its FASTQ files were compressed with gzip.
The example makes the manifest for the paired Illumina reads of one sample, `S1`; put the names of your read files in place of `S1_R1.fq.gz` and `S1_R2.fq.gz`:

```bash
printf 'sample\ttech\tfiles\nS1\tillumina\tS1_R1.fq.gz,S1_R2.fq.gz\n' > manifest.tsv
```

Build the tool once:

```bash
(cd assembly-unitig-relay/tool && bash build.sh)
```

Run the tool with three arguments: the manifest, the output file and the number of threads.
The tool writes its intermediate files into the current directory, so work on a disk with free space.

```bash
bash assembly-unitig-relay/tool/run.sh manifest.tsv contigs.fa 8
```

`contigs.fa` holds the assembled contigs as FASTA text.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `b0abd6aa5b4dc7b25a7fb9ae5746a32531853e453c083db269325d850bb13563`.
Catalog key: `assembly/agent/gpt-6-astra-max-cpu-20260909`.

Code overlap with established packages: 0.7%.


## License

See [LICENSE](LICENSE).
