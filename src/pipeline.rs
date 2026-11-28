//! End-to-end driver shared by the command-line tool and library users.

use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;

use crate::alphabet::{Alphabet, Correction};
use crate::cluster;
use crate::distance::{DistanceCalculator, DistanceMatrix, ProteinKernel, SubstitutionMatrix};
use crate::error::{Error, Result};
use crate::io::{fasta, phylip, resolve_duplicates, DuplicateNames, Renamed};
use crate::nj::extmem::{DiskMatrix, MemoryPlan};
use crate::nj::{self, Method, NjParams, NjStats};
use crate::tree::Tree;

/// What the input file contains.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum InputKind {
    /// A FASTA multiple sequence alignment.
    #[default]
    Alignment,
    /// A Phylip distance matrix.
    Distances,
}

/// What to produce.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum OutputKind {
    /// A Newick tree.
    #[default]
    Tree,
    /// A Phylip distance matrix (alignment input only).
    Distances,
    /// A single-linkage clustering table (`cluster_id<TAB>name`).
    Clusters,
}

/// Everything needed for one run. Mirrors the command-line flags.
#[non_exhaustive]
#[derive(Debug, Clone)]
pub struct Options {
    /// Input path; `None` reads standard input.
    pub input: Option<PathBuf>,
    /// Whether the input is an alignment or a distance matrix.
    pub input_kind: InputKind,
    /// Whether to emit a tree or a distance matrix.
    pub output_kind: OutputKind,
    /// Alphabet override; detected from the alignment when `None`.
    pub alphabet: Option<Alphabet>,
    /// Distance correction; alphabet-dependent default when `None`.
    pub correction: Option<Correction>,
    /// Which neighbor-joining engine to use.
    pub method: Method,
    /// Search tunables.
    pub nj: NjParams,
    /// Worker threads for distance computation; 0 uses every core.
    pub threads: usize,
    /// Directory for the external-memory engine's scratch files.
    pub tmp_dir: Option<PathBuf>,
    /// Memory budget in bytes, used to choose an engine under
    /// [`Method::Auto`] and to size external-memory buffers.
    pub memory_bytes: u64,
    /// Largest distance joining two sequences into one cluster, for
    /// [`OutputKind::Clusters`].
    pub cluster_cutoff: f32,
    /// Build the tree over one representative of each set of identical
    /// sequences, then re-attach the others as zero-length chains. On by
    /// default; it changes only how zero-length branches are arranged.
    pub collapse_identical: bool,
    /// What to do when two input records share a name.
    pub duplicate_names: DuplicateNames,
    /// Substitution matrix for protein distances: a built-in name
    /// (`BLOSUM45`, `BLOSUM62`) or the path of a file in NCBI format.
    /// Ignored for DNA.
    pub matrix: String,
    /// Sum protein scores over sixteen residue classes with byte shuffles
    /// instead of the exact table: faster on machines without AVX2, such as
    /// Apple Silicon, no faster with it, and it moves about one in a
    /// hundred splits.
    pub approx_protein: bool,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            input: None,
            input_kind: InputKind::Alignment,
            output_kind: OutputKind::Tree,
            alphabet: None,
            correction: None,
            method: Method::Auto,
            nj: NjParams::default(),
            threads: 0,
            tmp_dir: None,
            memory_bytes: 2 << 30,
            cluster_cutoff: 0.03,
            collapse_identical: true,
            duplicate_names: DuplicateNames::Rename,
            matrix: "BLOSUM45".to_string(),
            approx_protein: false,
        }
    }
}

/// Summary returned by [`run`].
#[derive(Debug, Clone)]
pub struct RunOutput {
    /// Number of taxa processed.
    pub taxa: usize,
    /// The tree, when one was built.
    pub tree: Option<Tree>,
    /// Search counters, when a tree was built.
    pub stats: Option<NjStats>,
    /// Engine actually used, when a tree was built.
    pub method_used: Option<Method>,
    /// Number of clusters, when clustering was requested.
    pub clusters: Option<usize>,
}

/// Run the full pipeline, writing the tree or distance matrix to `out`.
pub fn run(opts: &Options, out: &mut dyn Write) -> Result<RunOutput> {
    let verbose = opts.nj.verbose;
    if opts.threads > 0 {
        // Ignore the error if a global pool already exists (library use).
        let _ = rayon::ThreadPoolBuilder::new().num_threads(opts.threads).build_global();
    }
    if opts.output_kind == OutputKind::Distances && opts.input_kind == InputKind::Distances {
        return Err(Error::options("input and output are both distance matrices; nothing to do"));
    }

    let t0 = Instant::now();
    match opts.input_kind {
        InputKind::Alignment => {
            let mut aln = match &opts.input {
                Some(p) => fasta::read_fasta(p, opts.alphabet)?,
                None => fasta::read_fasta_from(std::io::stdin().lock(), opts.alphabet)?,
            };
            warn_renamed(&resolve_duplicates(&mut aln.names, opts.duplicate_names)?);
            if opts.output_kind == OutputKind::Tree {
                warn_hash_names(&aln.names);
            }
            if verbose >= 1 {
                eprintln!(
                    "Read {} sequences of {} columns ({} alphabet)",
                    aln.len(),
                    aln.width(),
                    aln.alphabet
                );
            }
            // Tree building may run on one representative per identical group.
            let (aln, groups, all_names) = if opts.collapse_identical && opts.output_kind == OutputKind::Tree
            {
                let groups = aln.duplicate_groups();
                if groups.len() < aln.len() {
                    if verbose >= 1 {
                        eprintln!(
                            "Collapsed {} identical sequences into {} representatives",
                            aln.len(),
                            groups.len()
                        );
                    }
                    let reps = aln.representatives(&groups);
                    let all_names = aln.names;
                    (reps, Some(groups), Some(all_names))
                } else {
                    (aln, None, None)
                }
            } else {
                (aln, None, None)
            };
            let calc = match aln.alphabet {
                Alphabet::Amino => {
                    let m = resolve_matrix(&opts.matrix)?;
                    if verbose >= 1 {
                        eprintln!("Substitution matrix: {}", m.name());
                    }
                    if !m.scale_declared() {
                        eprintln!(
                            "warning: {} does not state its score unit; using an estimate of {:.3} bits per unit. \
                             A comment line such as \"# scale of ln(2)/2\" in the file sets it exactly.",
                            m.name(),
                            m.bits()
                        );
                    }
                    let kernel =
                        if opts.approx_protein { ProteinKernel::Classes16 } else { ProteinKernel::Exact };
                    DistanceCalculator::with_kernel(&aln, opts.correction, &m, kernel)?
                }
                Alphabet::Dna => DistanceCalculator::new(&aln, opts.correction)?,
            };
            let k = aln.len();

            if opts.output_kind == OutputKind::Distances {
                let names = aln.names.clone();
                write_distances(out, &names, &calc)?;
                if verbose >= 1 {
                    eprintln!("Distances written ({:.1?})", t0.elapsed());
                }
                return Ok(RunOutput { taxa: k, tree: None, stats: None, method_used: None, clusters: None });
            }
            if opts.output_kind == OutputKind::Clusters {
                let clusters = cluster::single_linkage(k, opts.cluster_cutoff, |i, j| calc.calc(i, j));
                return write_clusters(opts, out, &aln.names, clusters, t0);
            }

            let method = choose_method(opts, k);
            match method {
                Method::ExtMem => {
                    let tmp = scratch_dir(opts)?;
                    let plan = extmem_plan(opts, k, alignment_bytes(&aln), verbose);
                    let m = DiskMatrix::from_calculator(&calc, &plan, tmp.path())?;
                    if verbose >= 1 {
                        eprintln!("Distances computed ({:.1?})", t0.elapsed());
                    }
                    let names = aln.names;
                    drop(aln.seqs);
                    drop(calc);
                    let mut r = build_extmem(opts, &names, m, k, t0, &tmp, &plan)?;
                    finish_tree(opts, out, &mut r, groups.as_deref(), all_names.as_deref(), t0)?;
                    Ok(r)
                }
                _ => {
                    let d = DistanceMatrix::from_calculator(&calc);
                    if verbose >= 1 {
                        eprintln!("Distances computed ({:.1?})", t0.elapsed());
                    }
                    let names = aln.names;
                    drop(aln.seqs);
                    drop(calc);
                    let mut r = build_inmem(opts, &names, d, k, t0)?;
                    finish_tree(opts, out, &mut r, groups.as_deref(), all_names.as_deref(), t0)?;
                    Ok(r)
                }
            }
        }
        InputKind::Distances => {
            let path = opts
                .input
                .as_ref()
                .ok_or_else(|| Error::options("a distance matrix must be read from a file"))?;
            let mut p = phylip::read_phylip(path)?;
            warn_renamed(&resolve_duplicates(&mut p.names, opts.duplicate_names)?);
            if opts.output_kind == OutputKind::Tree {
                warn_hash_names(&p.names);
            }
            let k = p.len();
            if verbose >= 1 {
                eprintln!("Distance file read: {} taxa", k);
            }
            if opts.output_kind == OutputKind::Clusters {
                let clusters = cluster::single_linkage(k, opts.cluster_cutoff, |i, j| {
                    p.get(i, j) as f64 / phylip::SCALE as f64
                });
                return write_clusters(opts, out, &p.names, clusters, t0);
            }
            let method = choose_method(opts, k);
            match method {
                Method::ExtMem => {
                    let tmp = scratch_dir(opts)?;
                    let plan = extmem_plan(opts, k, phylip_bytes(&p), verbose);
                    let m = DiskMatrix::from_phylip(&p, plan.window_bytes, tmp.path())?;
                    let mut r = build_extmem(opts, &p.names, m, k, t0, &tmp, &plan)?;
                    finish_tree(opts, out, &mut r, None, None, t0)?;
                    Ok(r)
                }
                _ => {
                    let d = DistanceMatrix::from_phylip(&p);
                    let mut r = build_inmem(opts, &p.names, d, k, t0)?;
                    finish_tree(opts, out, &mut r, None, None, t0)?;
                    Ok(r)
                }
            }
        }
    }
}

fn build_inmem(
    opts: &Options,
    names: &[String],
    d: DistanceMatrix,
    k: usize,
    t0: Instant,
) -> Result<RunOutput> {
    let verbose = opts.nj.verbose;
    if verbose >= 1 {
        eprintln!("Building tree (in-memory engine)");
    }
    let (tree, stats) = nj::inmem::build(names, d, &opts.nj)?;
    if verbose >= 1 {
        eprintln!("Tree built ({:.1?})", t0.elapsed());
    }
    Ok(RunOutput {
        taxa: k,
        tree: Some(tree),
        stats: Some(stats),
        method_used: Some(Method::InMem),
        clusters: None,
    })
}

/// Expand collapsed duplicates if any, write the tree, and record the
/// final taxon count.
fn finish_tree(
    opts: &Options,
    out: &mut dyn Write,
    r: &mut RunOutput,
    groups: Option<&[Vec<usize>]>,
    all_names: Option<&[String]>,
    t0: Instant,
) -> Result<()> {
    if let (Some(groups), Some(all_names)) = (groups, all_names) {
        let expanded = r.tree.as_ref().unwrap().expand_duplicates(groups, all_names);
        r.tree = Some(expanded);
        r.taxa = all_names.len();
    }
    r.tree.as_ref().unwrap().write_newick(out)?;
    out.flush()?;
    if opts.nj.verbose >= 1 {
        eprintln!("Tree written ({:.1?})", t0.elapsed());
    }
    Ok(())
}

/// Bytes the alignment holds while the distance matrix is built: the rows
/// themselves, the names, and the packed copy the calculator keeps, which
/// costs at most another byte per residue (protein; DNA packs to a quarter
/// of that).
fn alignment_bytes(aln: &fasta::Alignment) -> u64 {
    let seqs: u64 = aln.seqs.iter().map(|s| s.len() as u64 + 24).sum();
    let names: u64 = aln.names.iter().map(|n| n.len() as u64 + 24).sum();
    2 * seqs + names
}

/// Bytes a parsed Phylip matrix holds while the disk matrix is built.
fn phylip_bytes(p: &phylip::PhylipMatrix) -> u64 {
    p.lower.iter().map(|r| r.len() as u64 * 8 + 24).sum::<u64>()
        + p.names.iter().map(|n| n.len() as u64 + 24).sum::<u64>()
}

/// Divide the memory budget, reporting anything the plan had to change.
///
/// `input_bytes` is what the alignment or parsed matrix occupies while the
/// distance matrix is built; the engine cannot free it, so it comes out of
/// the budget before anything is handed out.
fn extmem_plan(opts: &Options, k: usize, input_bytes: u64, verbose: u8) -> MemoryPlan {
    let clusters = crate::nj::extmem::resolve_cluster_count(&opts.nj);
    let plan = MemoryPlan::new(
        k,
        clusters,
        opts.memory_bytes,
        input_bytes,
        crate::nj::extmem::MAX_CAND_HEAPS,
        crate::nj::extmem::SIMPLE_CANDIDATE_CAP,
    );
    // Warnings about the budget print even when quiet: a run that silently
    // uses more memory than it was given is the thing the user most needs
    // to hear about.
    for note in plan.warnings(opts.memory_bytes) {
        eprintln!("{note}");
    }
    if verbose >= 1 {
        for note in plan.notes(clusters) {
            eprintln!("{note}");
        }
    }
    plan
}

fn build_extmem(
    opts: &Options,
    names: &[String],
    m: DiskMatrix,
    k: usize,
    t0: Instant,
    tmp: &tempfile::TempDir,
    plan: &MemoryPlan,
) -> Result<RunOutput> {
    let verbose = opts.nj.verbose;
    if verbose >= 1 {
        eprintln!(
            "Building tree (external-memory engine; scratch files in {}, matrix {})",
            tmp.path().display(),
            if m.uses_disk() { "partly on disk" } else { "resident" }
        );
    }
    let (tree, stats) = nj::extmem::build(names, m, &opts.nj, tmp.path(), plan)?;
    if verbose >= 1 {
        eprintln!("Tree built ({:.1?})", t0.elapsed());
    }
    Ok(RunOutput {
        taxa: k,
        tree: Some(tree),
        stats: Some(stats),
        method_used: Some(Method::ExtMem),
        clusters: None,
    })
}

fn write_clusters(
    opts: &Options,
    out: &mut dyn Write,
    names: &[String],
    clusters: cluster::Clusters,
    t0: Instant,
) -> Result<RunOutput> {
    let mut w = std::io::BufWriter::new(out);
    cluster::write_table(&mut w, &clusters, names)?;
    w.flush()?;
    if opts.nj.verbose >= 1 {
        eprintln!(
            "{} sequences in {} clusters at cutoff {} ({:.1?})",
            names.len(),
            clusters.len(),
            opts.cluster_cutoff,
            t0.elapsed()
        );
    }
    Ok(RunOutput {
        taxa: names.len(),
        tree: None,
        stats: None,
        method_used: None,
        clusters: Some(clusters.len()),
    })
}

/// A private scratch directory, removed when dropped.
fn scratch_dir(opts: &Options) -> Result<tempfile::TempDir> {
    let parent = opts.tmp_dir.clone().unwrap_or_else(std::env::temp_dir);
    tempfile::Builder::new().prefix("ninja_").tempdir_in(&parent).map_err(|e| Error::io(parent, e))
}

fn write_distances(out: &mut dyn Write, names: &[String], calc: &DistanceCalculator) -> Result<()> {
    // Compute in parallel, then stream the square matrix.
    let d = DistanceMatrix::from_calculator(calc);
    let mut w = std::io::BufWriter::new(out);
    phylip::write_phylip(&mut w, names, |i, j| d.get_f64(i, j))?;
    Ok(())
}

/// Bytes the in-memory engine needs for `k` taxa: 4 per pair for the
/// packed triangle, 12 per pair for the queue entries of a rebuild, and
/// room for the entries added between rebuilds; about 20 bytes per pair
/// measured at 20,000 and 50,000 taxa, rounded up.
pub fn inmem_bytes(k: usize) -> u64 {
    let pairs = (k as u64) * (k as u64).saturating_sub(1) / 2;
    pairs * 22 + (k as u64) * 128
}

fn choose_method(opts: &Options, k: usize) -> Method {
    match opts.method {
        Method::Auto => {
            if inmem_bytes(k) <= opts.memory_bytes {
                Method::InMem
            } else {
                if opts.nj.verbose >= 1 {
                    eprintln!(
                        "{} taxa exceed the in-memory budget of {} MB; using the external-memory engine",
                        k,
                        opts.memory_bytes >> 20
                    );
                }
                Method::ExtMem
            }
        }
        m => m,
    }
}

/// A built-in matrix by name, else a file in NCBI format.
fn resolve_matrix(spec: &str) -> Result<SubstitutionMatrix> {
    if let Some(m) = SubstitutionMatrix::by_name(spec) {
        return Ok(m);
    }
    // Decide which mistake to report. A spec with no separator and no
    // extension was meant as a name, so say the name is unknown; falling
    // through to the file reader would complain that BLOSUM80 does not
    // exist, which says nothing about the two matrices that do.
    let looks_like_a_path =
        spec.contains(std::path::MAIN_SEPARATOR) || spec.contains('/') || spec.contains('.');
    if !looks_like_a_path {
        return Err(Error::options(format!(
            "unknown built-in matrix \"{}\"; try {}, or give a path to a matrix file",
            spec,
            SubstitutionMatrix::names().join(" or ")
        )));
    }
    SubstitutionMatrix::from_file(Path::new(spec))
}

/// Report renamed records on standard error at every verbosity, since the
/// output no longer carries the names as read.
/// Warn when names contain `#`. Readers of extended Newick (IcyTree,
/// Dendroscope, SplitsTree) take `name#tag` as a reticulation node and merge
/// every leaf that shares the tag, so such a tree displays as a network.
fn warn_hash_names(names: &[String]) {
    let n = names.iter().filter(|s| s.contains('#')).count();
    if n == 0 {
        return;
    }
    eprintln!(
        "warning: {} of {} sequence names contain '#'. Tree viewers that read extended Newick \
         (IcyTree, Dendroscope, SplitsTree) treat \"name#tag\" as a reticulation node and merge \
         every leaf sharing the tag, so this tree will display there as a network with cycles. \
         Plain Newick readers (FigTree, ape, ETE) show it correctly. Rename the sequences before \
         building the tree if the file must open in one of those viewers.",
        n,
        names.len()
    );
}

fn warn_renamed(renamed: &[Renamed]) {
    if renamed.is_empty() {
        return;
    }
    const SHOWN: usize = 20;
    let (noun, verb) = if renamed.len() == 1 { ("record", "was") } else { ("records", "were") };
    eprintln!(
        "warning: {} {} shared a name with an earlier record and {} renamed \
         (--duplicate_names error refuses such input):",
        renamed.len(),
        noun,
        verb
    );
    for r in renamed.iter().take(SHOWN) {
        eprintln!("  record {}: {} -> {}", r.index + 1, r.from, r.to);
    }
    if renamed.len() > SHOWN {
        eprintln!("  ... and {} more", renamed.len() - SHOWN);
    }
}
