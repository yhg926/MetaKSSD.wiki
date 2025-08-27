
MetaKSSD is similar to a very recent metagenomic profiling method, Sylph, in that both employ genome sketching techniques to boost profiling speed. However, the underlying mechanisms for abundance estimation in the two tools differ significantly. Unlike MetaKSSD, as well as MetaPhlAn and mOTUs, Sylph does not use species-specific markers for abundance estimation. Instead, it aims to assign abundances to GTDB species representative genomes with greater than 95% average nucleotide identity (ANI)—a commonly accepted species boundary. While this approach is theoretically sound, there is a key weakness in the technique.

Since the source genomes in metagenomic data are unassembled, Sylph estimates ANI using the containment index—the percentage of shared k-mers between the metagenomic reads and the GTDB species representative genomes (hereafter referred to as *containment ANI*). Sylph also curates containment ANI using a Poisson model to account for underestimation when read coverage is low (*Coverage-curated Containment ANI*)[^1]. However, both estimates can be biased, especially when the source genome has substantial deletions relative to its representative genome. In such cases, containment ANI may fall below 95% even if the true ANI remains above 95%, causing Sylph to miss detection.

We demonstrate this using a toy metagenomic dataset simulated from source genome `GCA_913055955.1` (true abundance 100%). While both MetaKSSD and Sylph used reference databases from GTDB r214, Sylph failed to detect the species, whereas MetaKSSD identified it and estimated the correct abundance (100%) (Table 1). Sylph’s failure was due to both containment ANI and coverage-curated containment ANI being below 95%—reported by `sylph query` (note: only `sylph profile` performs profiling).

Due to high sequencing depth (48.06), coverage curation did not improve the ANI (both remained 94.39%).

One might argue the source genome was incomplete (CheckM completeness 91.61%), affecting ANI. To test this, we computed:

```
Completeness-curated Containment Index = Containment Index / CheckM completeness
```

Then recalculated:

```
Completeness-curated Containment ANI = (Completeness-curated Containment Index) ^ (1/k)
```

with `k = 31` (Sylph default k-mer length), resulting in a completeness-curated ANI of 94.66%—still below 95%. Thus, Sylph would still fail to detect it.

The real ANI from Skani[^2] between the source genome and its representative (`GCA_002685535.1`) is 96.68%. Notably, their genome sizes differ greatly (2.9Mbp vs. 7.3Mbp), and alignment fraction is just 30.17%, indicating major structural variation without species-level divergence.

This example highlights when and why MetaKSSD performs better than Sylph.

---

### Table 1. Case Study Illustrating Why MetaKSSD Outperforms Sylph

| Category                         | Metric                                  | Value               |
|----------------------------------|------------------------------------------|---------------------|
| **Source Genome Summary**        | Originating species                      | Arctic96AD-7 sp002685535 |
|                                  | Source genome accession                  | GCA_913055955.1     |
|                                  | Source genome size (bp)                  | 2,913,041           |
|                                  | CheckM completeness (%)                  | 91.61               |
|                                  | CheckM contamination (%)                 | 0.28                |
|                                  | Species representative genome            | GCA_002685535.1     |
|                                  | Representative genome size (bp)          | 7,287,357           |
| **Skani Summary**                | Align_fraction_Ref (%)                   | 30.17               |
|                                  | Skani ANI (%)                            | 96.68               |
| **Reads Simulation**             | Sequencing depth                         | 48.06               |
| **Sylph Summary**                | Containment Index                        | 0.1672              |
|                                  | Containment ANI (%)                      | 94.39               |
|                                  | Coverage-curated Containment ANI (%)     | 94.39               |
| **Completeness-Curated Values**  | Completeness-curated Containment Index   | 0.1825              |
|                                  | Completeness-curated ANI (%)             | 94.66               |
| **Result Summary**               | Ground truth abundance (%)               | 100.00              |
|                                  | MetaKSSD abundance (%)                   | 100.00              |
|                                  | Sylph abundance (%)                      | 0                   |

**Interpretation**: Sylph fails to detect the species when the curated ANI drops below 95%, despite high true abundance. MetaKSSD is robust under such conditions.

---

### Commands Used

**Skani (ANI & alignment):**
```bash
skani dist GCA_913055955.1.fna GCA_002685535.1.fna
```

**Reads simulation (wgsim):**
```bash
wgsim GCA_913055955.1.fna.gz simulation_data.fastq simulation_data.fastq
```

Sequencing depth was calculated as:

```
depth = 1e6 * 70 * 2 / 2913041 = 48.06
```

**Sylph containment estimation:**
```bash
sylph query v0.3-c200-gtdb-r214.syldb simulation_data.fastq
```

**MetaKSSD profiling:**
```bash
sh run_profiling.sh markerdb.L3K11 simulation_data.fastq
```

**Sylph profiling:**
```bash
sylph profile v0.3-c200-gtdb-r214.syldb simulation_data.fastq
```

---


When two closely related species co-exists in a sample, the Sylph tend to be biased on certain configurations, e.g. when a metagenomic component genome has ANI with its representative genome lower while with higher relative abundance, comparing with its sister species counterpart, the sylph estimation tend to underesitmate this species,and overestimate its sister species counterpart (Table.2). MetaKSSD results,though may inlucde a bit of noise, the overall estimation is much better.        

### Table 2. MetaKSSD Versus Sylph when two closely related species co-exists

  | Species | Klebsiella michiganensis | Klebsiella grimontii | Simulation pars
-- | -- | -- | -- | --
  | Species representative ID | GCA_002925905.1 | GCF_900200035.1 |  
  | ANI of two Species representatives | 93.93 | 93.93 | frag size=500
  | Genome ID | GCF_019378655.1 | GCF_020116755.1 | Read Length (RL) = 150
  | ANI to species representative | 99.27 | 97.09 |  
  | Genome size(GZ) | 6344682 | 6000464 |  
  | Num of contigs(C) | 1 | 84 |  
  | Genome size corrected (frag size=500 ) | 6344183 | 5958548 | GZ-C(fs-1)
Test 1 | Num of reads pair (N) | 1.00E+06 | 1.00E+06 | N= correctedGZ*COV/(2*RL) ?
  | Relative abundances | 0.5 | 0.5 |  
  | Sylph | 0.58 | 0.41 |  
  | MetaKSSD | 0.5 | 0.49 | wgsim -h -1 150 genomes/GCF_019378655.1_ASM1937865v1_genomic.fna GCF_019378655.1.fq 2&>1
Test 2 | Num of reads pair (N) | 4.00E+05 | 1.60E+06 | wgsim -h -1 150 genomes/GCF_020116755.1_ASM2011675v1_genomic.fna GCF_020116755.1.fq  2&>2
  | Relative abundances | 0.2 | 0.8 | cat GCF_019378655.1.fq GCF_020116755.1.fq > tmp.fq
  | Sylph | 0.33 | 0.67 | sylph profile gtdb-r226-c200-dbv1.syldb tmp.fq
  | MetaKSSD | 0.21 | 0.75 | run_profiling.sh ../GTDBr226_genomes_L3K11_sketch_markerdb tmp.fq
Test3 | Num of reads pair (N) | 8.00E+05 | 1.20E+06 |  
  | Relative abundances | 0.4 | 0.6 |  
  | Sylph | 0.51 | 0.49 |  
  | MetaKSSD | 0.41 | 0.59 |  
Test4 | Num of reads pair (N) | 1.20E+06 | 8.00E+05 |  
  | Relative abundances | 0.6 | 0.4 |  
  | Sylph | 0.65 | 0.35 |  
  | MetaKSSD | 0.63 | 0.37 |  
Test5 | Num of reads pair (N) | 1.60E+06 | 4.00E+05 |  
  | Relative abundances | 0.8 | 0.2 |  
  | Sylph | 0.82 | 0.18 |  
  | MetaKSSD | 0.78 | 0.2 |  



### References

[^1]: Shaw, J. & Yu, Y. W. *Rapid species-level metagenome profiling and containment estimation with Sylph*. Nat Biotechnol (2024). https://doi.org/10.1038/s41587-024-02412-y  
[^2]: Shaw, J. & Yu, Y. W. *Fast and robust metagenomic sequence comparison through sparse chaining with Skani*. Nat Methods 20 (2023).  
[^3]: Li, H. *wgsim - Read simulator for next generation sequencing*. Bioinformatics 28 (2012).
