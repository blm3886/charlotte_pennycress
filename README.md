# Pennycress single-cell — reference comparison

CellRanger QC summaries for 12 pennycress (*Thlaspi arvense*, Ta1014) single-cell
samples, each quantified against **two annotations of the same genome assembly**.

## What is here

| | |
|---|---|
| `Ta_s<N>_v02/outs/` | CellRanger outputs against the **a04 / HPIv02** annotation |
| `Ta_s<N>_v3/outs/` | CellRanger outputs against the **Helixer / HPIv3** annotation |
| `scripts/samples/samples_summary.ipynb` | reads every `metrics_summary.csv` and builds the comparison |

Only `web_summary.html` and `metrics_summary.csv` are tracked. Count matrices, BAMs,
FASTQs, genome references and embeddings are excluded — see `.gitignore`.

## The comparison

Both references are built on the **identical assembly** — 46 contigs, 441,186,177 bp,
same contig names. Annotation is the only variable:

| | genes | mRNA | exons | UTRs annotated | mean gene length |
|---|---|---|---|---|---|
| a04 (HPIv02) | 39,548 | 38,736 | 170,676 | none | 1,547 bp |
| Helixer (HPIv3) | 30,940 | 30,940 | 167,422 | 70,314 | 2,263 bp |

## Results (mean of 12 samples)

| metric | a04 | Helixer | winner |
|---|---|---|---|
| Reads Mapped to Genome | 90.47% | 90.47% | identical (as expected) |
| Confidently to Genome | 27.12% | 22.92% | a04, in 12/12 samples |
| Confidently to Transcriptome | 12.92% | 14.46% | Helixer, in 10/12 |
| Exonic | 14.59% | 13.72% | a04, in 9/12 |
| Intronic | 2.88% | 1.12% | a04, in 12/12 |
| Intergenic | 9.62% | 8.08% | a04 |

**"Reads Mapped to Genome" is identical to the decimal across both references** in every
sample. Alignment happens before the annotation is consulted, so this is the expected
result and confirms both references were built correctly — any difference in the other
rows is genuinely attributable to annotation.

Two findings:

1. **a04 recovers more signal; Helixer concentrates it better.** a04 places more reads
   within gene bodies overall (exonic + intronic: 17.5% vs 14.8%) and 2.6× more intronic
   signal, while Helixer converts a larger share of its unique alignments into
   transcriptome counts — consistent with Helixer annotating UTRs where a04 annotates
   none, since 10x 3' chemistry concentrates reads in the 3' UTR.

2. **Both are far below typical.** 13–14% confident transcriptome mapping against an
   expected 60–85%, with ~70% of aligned reads multi-mapping at the genomic level. Since
   this is identical across annotations, it cannot be addressed by GTF filtering and
   points upstream — to repeat content in the assembly, or to the libraries themselves.

## Reference construction

GFF3 → GTF via `gffread -T`, then `gene_id` corrected before `cellranger mkref`.
`gffread` writes no `gene_id` on `exon`/`CDS` records, and sets `gene_id` to the
*transcript* identifier on `transcript` records — accepted silently by CellRanger, and it
yields gene IDs carrying an isoform suffix that will not match external gene-keyed
resources.

```bash
awk 'BEGIN{FS=OFS="\t"}
  /^#/{print; next} NF<9{next}
  { tid="";
    if (match($9, /transcript_id "[^"]+"/)) tid=substr($9, RSTART+15, RLENGTH-16);
    if (tid=="") next;
    gene=tid; sub(/_p[0-9]+$/,"",gene); sub(/\.t[0-9]+$/,"",gene);
    $9="gene_id \"" gene "\"; transcript_id \"" tid "\";"; print }' in.gtf > fixed.gtf
```

Counting used CellRanger 10.1.0 with `--create-bam=false`; FASTQs were verified against
the sequencing facility's MD5 checksums (96/96 passed) before quantification.
