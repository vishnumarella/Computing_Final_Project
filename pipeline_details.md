# nf-core/rnaseq Pipeline Details

Complete this file using the actual run logs and pipeline reports before publishing.

## Execution environment

- Computing resource: SDSC Expanse
- Workflow manager: Nextflow
- Pipeline: nf-core/rnaseq
- nf-core/rnaseq release/version: **[FILL IN FROM THE RUN LOG]**
- Nextflow version: **[FILL IN]**
- Execution profile: **[FILL IN, IF KNOWN]**
- Run date: **[FILL IN]**

## Reference

- Organism: *Mus musculus*
- Reference genome observed in the project outputs: GRCm38/mm10
- Genome FASTA and annotation release: **[VERIFY EXACT RELEASE]**

## Tools observed in the project outputs

The output inventory includes files associated with:

- STAR alignment
- Salmon quantification
- featureCounts
- Samtools statistics
- MultiQC/QC-related outputs

Confirm the exact tools and versions from the nf-core pipeline report and software-version outputs. Do not assume that every generated quantification file was used for the downstream analysis.

## Count matrix used downstream

- File used to create `gene_counts.tsv`: **[FILL IN EXACT SOURCE FILE]**
- Quantification method: **[Salmon gene counts / featureCounts / other — confirm]**
- Gene-symbol annotation source/release: **[FILL IN]**
- Any filtering or formatting performed before PyDESeq2: **[FILL IN]**

## Samples

See `metadata/samplesheet.csv`.

## Reproducibility notes

Add the relevant nf-core parameters, pipeline command (or a concise equivalent), and links to the MultiQC report or Figshare dataset if those are being made available. Do not include credentials or private access tokens.
