# VNTR Genotyping

Tools for estimating VNTR (variable-number tandem repeat) lengths from short-read sequencing.

**Start with [`vntrlen`](src/vntrlen/)**: combined VNTR length (both alleles) from short-read
whole-genome sequencing, with a 90% interval and a confidence tier for every call, at 60,504
VNTRs on GRCh38. Its README covers installation and use; how its accuracy has been tested
is in [`src/vntrlen/VALIDATION.md`](src/vntrlen/VALIDATION.md).

## Repository

| Folder | What it is |
|---|---|
| [`src/vntrlen/`](src/vntrlen/) | the `vntrlen` package: genotyping, model building, validation tests |
| [`src/VNTR_AbsoluteGenotyping/`](src/VNTR_AbsoluteGenotyping/) | research pipeline that trained the models (ground truth, read signals, models, evaluation); start at its `HANDOFF.md` |
| [`src/VNTR_Benchmark/`](src/VNTR_Benchmark/) | comparison with danbing-tk and GangSTR on the same held-out people |
| [`src/VNTR_GenotypingTool/`](src/VNTR_GenotypingTool/) | legacy density-ratio tool, superseded by `vntrlen` |
| [`src/1000Genomes_Analysis/`](src/1000Genomes_Analysis/) | early validation of the legacy tool |
