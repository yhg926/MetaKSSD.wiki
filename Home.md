# Philosophy behind MetaKSSD

## a. Thinking of a Sequence as a k-mer Set

Given a sequence of length \( l \), all its k-mers—substrings of length \( k \) (where \( k < l \))—form a set. Basic mathematical set operations, such as union (\( \cup \)), intersection (\( \cap \)), subtraction (\( - \)), and cardinality (\( | \cdot | \)), can then be applied. From these operations, a series of metrics, including the Jaccard index, Containment index, Mash distance, AAF distance, and Containment ANI, between sequences \( A \) and \( B \), can be derived:

- **Jaccard Index**: <code>J(A, B) = |A ∩ B| / |A ∪ B|</code> (1)
- **Containment Index**: <code>C(A, B) = |A ∩ B| / min(|A|, |B|)</code> (2)
- **Mash Distance**: <code>D<sub>mash</sub>(A, B) = -ln((2 * J(A, B)) / (1 + J(A, B))) / k</code> (3)
- **AAF Distance**: <code>D<sub>aaf</sub>(A, B) = -ln(C(A, B)) / k</code> (4)
- **Containment ANI**: <code>ANI<sub>containment</sub>(A, B) = C(A, B)<sup>1/k</sup></code> (5)

This thought forms the foundation of alignment-free sequence comparison methods[^5], but it is often overlooked by many bioinformatics researchers, as alignment is typically the first approach considered in sequence comparison.

## b. Sketch Preserves the Metrics of k-mer Set

A sketch is a downsampled k-mer set that preserves the original set’s metrics. If <code>S(A)</code> and <code>S(B)</code> are sketches from k-mer sets <code>A</code> and <code>B</code>, respectively, then the sketches should satisfy:

<code>J(S(A), S(B)) ≈ J(A, B)</code> (6)

<code>C(S(A), S(B)) ≈ C(A, B)</code> (7)

Downsampling strategies should be carefully designed to meet these criteria, as naïve random downsampling of a k-mer set fails to preserve these metrics[^6]. Successful examples of such strategies include MinHash[^2], FracMinHash[^7], and K-mer Space Sampling and Decomposition (KSSD)[^6].

Using sketches, which are significantly reduced in size, to estimate metrics such as the Jaccard or Containment index is much more computationally efficient compared to using full k-mer sets, which are themselves already faster than alignment-based methods.

## c. Order Interchangeability of KSSD Sketching and Set Operations

k-mer space <code>S</code> is the set of all possible strings of length <code>k</code> defined over an alphabet set <code>Σ</code>. Specifically, for DNA sequences, where <code>Σ = {A, C, G, T}</code> and <code>|Σ| = 4</code>, the cardinality of <code>S</code> is <code>|S| = 4<sup>k</sup></code>. A k-mer subspace <code>s</code> is downsampled from the k-mer space <code>S</code>. The downsampling rate can be controlled, and by default, MetaKSSD uses a subspace <code>s</code> with cardinality <code>|s|</code> that is only <code>1/4096</code> of <code>|S|</code>.

For a sequence <code>A</code>, sketching of <code>A</code> in the KSSD framework is defined as intersecting <code>A</code> with the subspace <code>s</code>:

<code>s(A) ≡ s ∩ A</code> (8)

Applying the basic rules of set operations, along with definition (8), yields the following equivalences:

<code>s(A) ∩ s(B) = s(A ∩ B)</code> (9)

<code>s(A) ∪ s(B) = s(A ∪ B)</code> (10)

<code>s(A) - s(B) = s(A - B)</code> (11)

In other words, performing sketching first and then applying sketch operations is equivalent to performing operations on the full k-mer sets first and then sketching. If the time required for sketching is negligible, the former approach is expected to be <code>|S|/|s|</code> times more computationally efficient than the latter.

Based on properties (8)–(11), we can prove that the sketches produced by KSSD satisfy (6) and (7)[^6]. It is important to note that if k-mer sets <code>A</code> and <code>B</code> are independently downsampled at random, the resulting subsets do not satisfy (6) and (7) and therefore do not qualify as sketches. However, if <code>A</code> and <code>B</code> are subsetted by intersecting them with the same subspace <code>s</code>, which is itself randomly downsampled from <code>S</code>, the resulting k-mer subsets do satisfy (6) and (7) and thus qualify as sketches[^6].

## d. Estimating Species Abundance Using Species-Specific k-mer Counts

Metagenomic profiling essentially involves estimating taxon abundances, where higher taxa can be estimated by summing the species abundances within each taxon. But how are species abundances calculated? Predominant methods like MetaPhlAn[^8] and mOTUs[^9] align metagenomic reads to a database of species-specific genes (MarkerDB) and estimate the read coverage of these markers. Keeping the thought from point (a) in mind, we naturally connect alignment to k-mer set comparison, species-specific genes to species-specific k-mers, and the read coverage of markers to the frequencies of species-specific k-mers (referred to as k-mer counts in the manuscript) in the metagenomic data. Thus, the task becomes:

1. Construct a database of species-specific k-mers (i.e., MarkerDB).
2. Count the frequencies of k-mers in the metagenomic data, find the overlap with MarkerDB, and output k-mer count summary statistics to estimate the abundance for each of the species (i.e., profiling).

We naturally aim to construct the MarkerDB using k-mer set operations. By definition, species-specific k-mers are those that uniquely belong to a single species. Therefore, we take the union of all k-mer sets belonging to a species. Since each k-mer set represents a genome, the union conceptually relates to the idea of a pangenome. Once we have the pangenome k-mer set for all species, we subtract from each species’ pangenome k-mer set all other pangenome k-mer sets. This results in a set of species-specific k-mers for each species. Finally, the species-specific k-mer sets for all species are consolidated into the MarkerDB. At this point, the process is somewhat similar to the Kraken/Bracken approach, in that it employs k-mer set comparisons.

However, MetaKSSD goes further. Bearing thoughts (b) and (c) in mind, we know that we can first sketch all genomes (each viewed as a k-mer set) and obtain species-specific sketches using sketch operations. Similarly, we can sketch the metagenomic sample and track the k-mer counts in the sketches, a feature not available in the original KSSD. Finally, we overlap the sample sketch with the MarkerDB and output summary statistics of k-mer counts for all the species-specific sketches to estimate species abundances. Ignoring the time required for sketching, this process is expected to boost time, memory, and storage efficiency by a factor of <code>|S|/|s|</code>, which is 4,096 by default in MetaKSSD.

Keep in mind that the sketch is essentially a subset of k-mers derived by intersecting the original k-mer set with the subspace <code>s</code>, which is predefined by random downsampling from the k-mer space <code>S</code>. Therefore, the k-mer counts of the species-specific sketch are random sample points of the k-mer counts of the original species-specific k-mer set. Consequently, the k-mer count summary statistics from the species-specific sketch are expected to be representative, and the species abundance estimates should be statistically indistinguishable from those obtained using the original species-specific k-mer set.

---

## References

[^1]: Broder, A. Z. On the resemblance and containment of documents. in Proceedings of the International Conference on Compression and Complexity of Sequences (1997). doi:10.1109/sequen.1997.666900.

[^2]: Ondov, B. D. et al. Mash: Fast genome and metagenome distance estimation using MinHash. Genome Biol 17, (2016).

[^3]: Fan, H., Ives, A. R., Surget-Groba, Y. & Cannon, C. H. An assembly and alignment-free method of phylogeny reconstruction from next-generation sequencing data. BMC Genomics 16, (2015).

[^4]: Shaw, J., William Yu, Y., Shaw, J. & Yu, Y. Metagenome profiling and containment estimation through abundance-corrected k-mer sketching with sylph. bioRxiv (2023).

[^5]: Wikipedia contributors. Alignment-free sequence analysis. Wikipedia, The Free Encyclopedia.

[^6]: Yi, H., Lin, Y., Lin, C. & Jin, W. KSSD: Sequence dimensionality reduction by k-mer substring space sampling enables real-time large-scale datasets analysis. Genome Biol 22, (2021).

[^7]: Hera, M. R., Pierce-Ward, N. T. & Koslicki, D. Deriving confidence intervals for mutation rates across a wide range of evolutionary distances using FracMinHash. Genome Res 33, (2023).

[^8]: Blanco-Míguez, A. et al. Extending and improving metagenomic taxonomic profiling with uncharacterized species using MetaPhlAn 4. Nat Biotechnol 41, (2023).

[^9]: Ruscheweyh, H. J. et al. Cultivation-independent genomes greatly expand taxonomic-profiling capabilities of mOTUs across various environments. Microbiome 10, (2022).

