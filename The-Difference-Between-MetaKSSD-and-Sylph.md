## The Difference Between MetaKSSD and Sylph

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

### References

[^1]: Shaw, J. & Yu, Y. W. *Rapid species-level metagenome profiling and containment estimation with Sylph*. Nat Biotechnol (2024). https://doi.org/10.1038/s41587-024-02412-y  
[^2]: Shaw, J. & Yu, Y. W. *Fast and robust metagenomic sequence comparison through sparse chaining with Skani*. Nat Methods 20 (2023).  
[^3]: Li, H. *wgsim - Read simulator for next generation sequencing*. Bioinformatics 28 (2012).
