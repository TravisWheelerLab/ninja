# How NINJA builds a tree

This is a summary of the method described in Wheeler (2009), "Large-scale
neighbor-joining with NINJA", written from the point of view of this
implementation. Section headings name the modules that implement each part.

## Neighbor joining

Given `n` taxa and a distance matrix `D`, neighbor joining repeatedly joins
the pair `(i, j)` that minimises

    Q(i, j) = (n - 2) D[i][j] - R[i] - R[j]

where `R[i]` is the sum of row `i`. The joined pair becomes a new taxon `u`
with

    D[u][x] = (D[i][x] + D[j][x] - D[i][j]) / 2

and branch lengths `(D[i][j] + (R[i] - R[j]) / (n - 2)) / 2` for `i` and the
mirror image for `j`. Row sums are updated incrementally rather than
recomputed. A naive implementation scans all `n^2` pairs at each of the `n`
iterations.

## Pruning the search (`nj`)

NINJA keeps the exact NJ result but avoids looking at most pairs.

**Clusters.** Taxa are split into `cluster_count` (30 in memory, 5 on disk unless `--clust_size` says otherwise) clusters by
their row sum, using evenly spaced thresholds between the smallest and
largest sum. For a pair drawn from clusters `a` and `b`,

    Q(i, j) >= (n - 2) D[i][j] - maxR[a] - maxR[b]

where `maxR` is the largest row sum in a cluster (the two largest when
`a == b`). Because the right-hand side depends on the pair only through
`D[i][j]`, each cluster pair keeps a min-heap of its distances, and the heap
can be scanned in order and abandoned as soon as the bound exceeds the best
`Q` found so far.

**Candidates.** Pairs pulled from a heap are not put back. They join a
candidate list that is rescanned in full each iteration, which is cheap
because it is small. Every `candidate_iters` (default 50) iterations, any
candidate whose bound could not beat the current best is returned to its
heap. Candidates that mention a taxon that has since been joined are dropped
lazily when encountered, and the list is compacted when a fifth of it is
dead.

**Rebuilds.** Row sums shrink as taxa are merged, so the cluster thresholds
and heaps go stale. After a fraction `rebuild_step_ratio` (default 0.5) of
the remaining taxa have been joined, the engine rebuilds clusters and heaps
from the current state. Between rebuilds, the new node is placed in a cluster by comparing
its row sum to each cluster's most recent maximum, and its distances are
pushed onto the appropriate heaps. Inputs under 500 taxa never rebuild.

**Ties.** When several pairs share the minimum `Q`, the pair chosen depends
on the order in which candidates and heaps are scanned and on the heap's
behaviour for equal keys. Which of the tied pairs is joined does not affect
correctness (all are valid NJ choices) but does change the output. This
implementation's heap (`heap::MinHeap`) uses the same sift rules as the
original, so the same tree comes out.

## The in-memory engine (`nj::inmem`)

Distances are stored as 32-bit fixed-point integers in units of `1e-8`,
rounded to a multiple of 100 so that a matrix computed from an alignment and
one read back from the six-decimal Phylip output are identical. Row sums and
`Q` values are 64-bit integers, so the search involves no floating point at
all and its result is bit-for-bit reproducible. Memory is `2n^2` bytes for
the matrix plus queue entries.

Each cluster pair's entries are consumed in increasing distance order, and
an entry whose node has been joined is discarded when it reaches the front.
Most entries never move after they are inserted, so the queue
(`heap::PairQueue`) keeps bulk inserts as sorted runs read through cursors:
the rebuild's run, and one run per join holding the new node's distances.
The new node is common to a join's run, so the run stores it once and packs
each entry into eight bytes, distance and other node, and sorting the run is
a plain integer sort. A small heap of run fronts merges the runs, so
discarding a stale entry costs a cursor increment and one sift in a heap of
runs rather than a sift-down in a heap of entries; only single inserts go
into a binary heap. The rebuild itself
counts entries per cluster pair in parallel, allocates each run exactly,
writes entries into disjoint slices in parallel, and sorts the runs in
parallel. That makes a rebuild cheap enough that rebuilding every quarter
of the remaining taxa, rather than every half as in the paper, is faster
overall on the inputs measured. The update loop after a join prefetches
the matrix cells a few rows ahead, since its accesses to the triangular
matrix are strided.

`--reference_order` disables the sorted runs and uses the paper's rebuild
schedule, so that every tie between equal distances is resolved exactly as
the Java implementation resolved it. The two modes give the same splits
and branch lengths; they can differ in which of two identical joins comes
first, which shows up as a different rotation in the Newick text.

## The external-memory engine (`nj::extmem`)

For inputs whose matrix does not fit in memory, three things change.

**Matrix layout** (`nj::extmem::matrix`). The matrix has `n` rows and
`2n - 2` columns of `f32`: the input distances, then one column per internal
node holding its distances to everything alive when it was created. Only a
window of the most recent columns is resident; when it fills, it is appended
to the on-disk rows and the window advances. A node's column is also written
out as a full row at that point, so the distance between two old nodes can
always be read from the row of the newer one. Rows are indexed by matrix row
(an internal node reuses the row of its left child), columns by node index.

**Cluster-pair heaps** (`heap::ArrayHeap`) become external-memory priority
queues after Brengel, Crauser, Ferragina and Meyer (1999). Inserts go to an
in-memory heap; when it reaches twice its run size, the trailing half of its
array (leaves of the heap, so none of the smallest keys) is sorted and
written to disk as a run. At a rebuild, pairs are instead staged per heap,
sorted a run at a time, and written as runs directly, bypassing the
in-memory heap; `--reference_order` keeps the one-at-a-time inserts and the
reference's heap-sort of spills, which fixes the tie order. Runs live in six
levels of slots; when a level is full, every run below the first level with
a free slot is merged into one run at that level, and half-empty runs at a
level are merged with each other first. The head block of every run sits in
a second in-memory heap tagged with its level and slot, so the global
minimum is the smaller of two heap tops. A level has four runs' worth of
blocks as slots, so each level holds that many times more than the one
below and few entries climb past level 1; every slot in use costs one
resident block, which the per-entry memory constant pays for. During merges, entries that mention a joined taxon are discarded, which
is how expired pairs leave the structure.

**Candidate heaps** (`nj::extmem::CandidateHeap`). When the candidate list
grows past a threshold (50,000 entries and 40 per remaining taxon, or two
million), it is frozen into a disk-backed heap keyed by `Q` as it stood at
that moment, `Q'`. At a later iteration with `k` taxa left,

    Q = (k - 2)/(k' - 2) * Q' + delta[i] + delta[j],
    delta[x] = (k - 2)/(k' - 2) * R'[x] - R[x]

so scanning the frozen heap in `Q'` order and stopping when
`(k - 2)/(k' - 2) Q' + (two smallest deltas)` exceeds the best `Q` is exact.
A frozen heap that has shrunk to 60% of its original size is dissolved back
into the candidate list; at most 100 exist at once.

This engine stores distances as single-precision floats but keeps row
sums and the criterion `Q` in double precision. The reference kept
everything in single precision, and the drift over tens of thousands of
joins changed which pairs it joined: 14 splits of a 20,000-taxon tree and
322 of a 100,000-taxon one differed from the exact integer engine's,
against none at 20,000 with double precision. For that reason this
engine's output is not byte-identical to the Java tool's even with
`--reference_order`, which here only affects the order in which equal
keys leave the disk heaps. Branch lengths can still differ from the
in-memory engine's in the fourth decimal place because the distances
themselves are rounded differently.

## Distances (`distance`)

DNA sequences are packed two bits per site with a one-bit validity mask, so
that XOR of two sequences gives `01` exactly for transitions and a set high
bit for transversions, and the three counts a pair needs are population
counts over 64-bit words. Any symbol other than `A C G T` (after `U` is
mapped to `T`) is a gap for this purpose. The corrections are Jukes-Cantor,
Kimura two-parameter (the default), or none; a pair whose correction is
undefined (saturated) gets the cap of 3 (1 with no correction).

Protein distances follow FastTree: the mean over comparable sites of a
dissimilarity derived from a substitution matrix (BLOSUM45 by default;
`--matrix` selects BLOSUM45 or a file in NCBI format), then the
scoredist-like correction `-1.3 ln(1 - d)` for `d < 0.91` and the cap of 3
otherwise. Sites where either residue is not one of the twenty standard
amino acids are skipped.

Each residue is one byte, an index into a 21-by-21 table whose last row and
column are zero, and a pair's dissimilarities are summed in eight
single-precision lanes, lane `k` taking the sites congruent to `k` modulo
8, then the lanes in order and the last sites one by one. Where the machine
has AVX2 the lanes are gathered eight sites at a time (`vpgatherdps`), which
halves the time of a site-order loop at 20,000 sequences (46 s against 88 s
on one core for the matrix); elsewhere, which includes Apple Silicon, a
portable loop adds in the same order at about the old speed, so the result
does not depend on the machine. The order differs from
the reference's site-order sum, so a matrix can differ from the reference's
in the sixth decimal and a branch length by about 1e-5. A sixteen-lane
AVX-512 gather was measured and was slower.

`--approx_protein` sums over sixteen residue classes instead: glutamine,
glutamate and lysine share a class, as do isoleucine, methionine and
valine, so that a class fits four bits; a class pair's score is the mean of
its residue pairs' dissimilarities weighted by background composition,
quantized to a byte; and a pair of classes becomes an index below 128 whose
high bits select one of eight 16-byte tables and whose low bits select a
byte in it with one shuffle (`pshufb` on x86, `tbl` on NEON), with a
separate table for equal classes and the bytes summed into 64-bit lanes.
The kernel comes from an earlier C++ port of NINJA. On a machine with AVX2
it is no faster than the gather; on one without, which includes Apple
Silicon, it is the fast path: on an M2 Pro the matrix above takes 50 s on
one core against 77 s for the portable loop, and 7.6 s against 11.3 s on
eight, with results byte-identical to x86's. The merged classes change about one in a
hundred splits: on 20,000 simulated proteins the exact tree missed 4,245
of the true tree's 19,998 splits and the class tree 4,443, where switching
from BLOSUM45 to BLOSUM62 moved 458.

The dissimilarity of residues `a` and `b` is `2^(-s(a,b)·bits) / sqrt(r_a r_b)`,
where `s` is the log-odds score, `bits` its unit (1/2 for BLOSUM62, 1/3 for
BLOSUM45, read from the file's header comment or estimated from the scores)
and `r_a` the average of `2^(-s(a,x)·bits)` over a fixed background
composition, so that a random pair has a dissimilarity near 1. Applied to
BLOSUM45 this reproduces FastTree's published table to 1e-14; the built-in
BLOSUM45 uses that table as published, so its output is unchanged from
earlier releases.

The onegap distance (`--corr_type m`), from the C++ `cluster` branch and
Mothur, is `(mismatches + gap openings) / (compared columns + gap
openings)`. Columns where both sequences are gapped are dropped first; in
what remains, each maximal run of columns gapped in only one of the two
sequences is one opening. The run count is computed on one-bit validity
masks: a carry-propagating addition copies the state of the column before
each both-gapped run across it, after which openings are the rising edges
of the "only A gapped" and "only B gapped" masks (`distance::gaps`).

Distance computation is row-parallel across all cores.

## Clustering (`cluster`)

`--out_type c` groups sequences by single linkage at a cutoff: merge the
two closest clusters, with the distance between clusters being the
smallest distance between their members, until the closest pair is farther
apart than the cutoff. That partition is the set of connected components of
the graph whose edges are pairs at distance at most the cutoff, so it is
computed with a union-find over pairs as their distances are produced, a
chunk of rows at a time in parallel, and no matrix is kept.

## Memory budget

`--memory` bounds the external-memory engine rather than scaling it. The
per-taxon structures that cannot shrink come off the top: the tree arena and
its names, the redirect table, the active list, the row sums and the cluster
assignments, about 176 bytes per taxon. What is left is divided seven
twentieths to the resident matrix window, three twentieths to the candidate
list and candidate heaps, and the rest among the `c(c+1)/2` cluster-pair
heaps, each of which sizes its runs from its own allowance. The scratch that
fills the matrix, one tenth, is live only before any heap exists, so the
heaps' share includes it: the budget bounds the peak, and the two uses never
overlap. If that leaves a heap less than its minimum, the cluster count `c`
is reduced until it does not, down to five. The external engine's own
default is five clusters where the in-memory engine's is 30: each level
merge in a cluster-pair heap rewrites every entry once, so memory in fewer,
larger heaps buys more than the tighter bounds of more clusters (at 20,000
taxa and 1 GB, 5 clusters run in 45 s against 62 s for 22; at 40,000 taxa,
212 s against 253 s for 20), and below five the looser bounds cost more in
the pull phase than the merges saved. `--reference_order` uses 30 unless
told otherwise, since the join order depends on it. The narrowest matrix window is 64 columns.

## Identical sequences

Sequences with identical residues are grouped before any distance is
computed. Neighbor joining runs on one representative per group; in the
finished tree each group replaces its representative's leaf with a chain
`(first, (second, (third, ...)))` of zero-length branches, the chain as a
whole carrying the representative's branch length. Under
`--no_collapse_identical`, identical sequences are joined by the ordinary
search through zero distances, which gives the same splits with the
zero-length branches arranged by tie order. Branch lengths differ slightly between the two,
since the NJ length formula depends on the number of taxa and on row sums,
and the collapsed run is the NJ tree of the unique sequences.
