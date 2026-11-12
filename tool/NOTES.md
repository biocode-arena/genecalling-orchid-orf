# Orchid ORF 0.1.0

## Algorithm

Orchid ORF is an original, dependency-free prokaryotic gene caller. For each
contig it scans both strands and all three frames and makes one candidate for
each stop-terminated ORF of at least 90 nt. ATG, GTG and TTG are canonical
starts. A 5-prime contig-edge ORF without one of those starts is retained on a
whole-codon boundary; a 3-prime open ORF is omitted because it has no scorable
stop.

The genetic code is inferred from the sequence. Orchid ORF compares the amount
of weakly non-overlapping long-ORF support under (TAA,TAG,TGA), (TAA,TAG), and
(TAA,TGA) stop sets, requiring an absolute and relative improvement before it
calls TGA or TAG reassignment. Thus code 4 and code 25 need no distinction for
gene boundaries. On inputs dominated by hundreds of <=2 kb contigs, it fixes
the standard stop set: contig truncation otherwise gives every relaxed code a
spurious advantage, while those mixed inputs have no reliable genome-specific
code signal.

Training is performed anew on every input. Long candidates (>=420 nt) are
visited by length and weakly overlapping examples become the seed coding set.
A 64-codon model is estimated with pseudocounts and scored against triplets at
all genomic phases. On >=1 Mb, multi-contig inputs with appreciable GC
dispersion, six GC ranges train independently; a range with fewer than 5,000
seed codons falls back to the global input model. This is the mixed-genome and
short-contig mode. A small-sample codon prior, fitted only from the supplied
39.9 kb mini-development phage, is blended into inputs below 250 kb and decays
with input size.

Candidate scores combine input-trained codon log odds, ORF length, and a long
ORF bonus. Lower-scoring same-strand and antisense candidates with extensive
overlap are greedily suppressed. Compact contigs use a looser same-strand
overlap limit. A final conservative phage pass operates only when initial calls
show >=75% strand dominance: it adds moderately supported candidates that fill
at least 60 previously uncovered bases and 35% of their ORF. This recovers
dense short-gene cassettes without enabling the pass on bidirectional phages.
Short (<=1.8 kb) contigs use a higher composition threshold to suppress shadow
ORFs.

Start choice does not affect stop scoring, but is modeled separately. Among
ATG/GTG/TTG alternatives Orchid ORF combines initiator preferences, a prior for
the first plausible start after the upstream stop, and the best AGGAGG-like
match 4--14 bases upstream. These numeric start coefficients and the small
phage prior were fitted only on the supplied mini development items. No genome
sequence or annotation is embedded.

The implementation is C++17 and CPU-only. Nothing runs on a GPU. It uses no
external program, library, sequence, protein family, annotation, or database.
The `threads` argument is accepted; the current implementation is
single-threaded and therefore remains within the requested CPU limit.

## Development commands

Commands were run from the supplied writable `work/` directory. The repeated
item loop was the main official-scorer check:

```sh
chmod +x genecaller/run.sh genecaller/build.sh
genecaller/build.sh
mkdir -p devout_v6/{i01,i02,i03,i04,i05}
for i in i01 i02 i03 i04 i05; do
  genecaller/run.sh ../dev/mini/$i/genome.fna devout_v6/$i/out.gff3 8
done
python3 - <<'PY'
import importlib.util, pathlib
sp = importlib.util.spec_from_file_location("s", "../score.py")
s = importlib.util.module_from_spec(sp); sp.loader.exec_module(s)
print(s.score_run("../dev/mini", "devout_v6", "../dev/mini", None))
PY
```

Fragment behavior was checked by `python3 make_synthetic.py` (a temporary file
outside `genecaller/` which cut only the supplied development genomes, remapped
their supplied truth, and randomly reversed contigs), followed by:

```sh
mkdir -p synth_frag_out/item synth_short_out/item
genecaller/run.sh synth_frag/item/genome.fna synth_frag_out/item/out.gff3 8
genecaller/run.sh synth_short/item/genome.fna synth_short_out/item/out.gff3 8
```

No web source or competing implementation was used.
