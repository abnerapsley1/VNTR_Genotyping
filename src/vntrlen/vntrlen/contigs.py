"""Chromosome-name styles: 'chr1' (UCSC, the models' reference) and '1' (Ensembl/NCBI/GATK b38).

Inputs may use either style; inside vntrlen every chromosome is spelled the UCSC way
and is translated back to whatever a given BAM/CRAM or FASTA calls it.
"""
from __future__ import annotations

PRIMARY = {*map(str, range(1, 23)), "X", "Y"}
MITO = {"M", "MT", "chrM", "chrMT"}


def canonical(name: str) -> str:
    """UCSC spelling of a primary chromosome ('1' -> 'chr1', 'MT' -> 'chrM'); other names unchanged."""
    if name in MITO:
        return "chrM"
    if name in PRIMARY:
        return f"chr{name}"
    return name


class ContigNames:
    """Look up a chromosome by any spelling among the names one file uses."""

    def __init__(self, names):
        self.names = set(names)
        self._by_canon = {canonical(n): n for n in self.names}

    def get(self, chrom: str) -> str | None:
        if chrom in self.names:
            return chrom
        return self._by_canon.get(canonical(chrom))


class NamedFasta:
    """pysam.FastaFile that accepts either chromosome spelling in fetch()."""

    def __init__(self, path):
        import pysam
        self._fa = pysam.FastaFile(str(path))
        self._names = ContigNames(self._fa.references)

    def fetch(self, chrom, *a, **kw):
        c = self._names.get(chrom)
        if c is None:
            raise KeyError(chrom)
        return self._fa.fetch(c, *a, **kw)

    def __getattr__(self, name):
        return getattr(self._fa, name)
