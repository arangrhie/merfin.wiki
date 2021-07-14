# Best practices for Merfin

Merfin is a k-mer based tool for variant call filtering, polishing, and assembly evaluation. Provided here are the best-practices with examples from our [paper]().

## 1. Preparing k-mer dbs
Count k-mers from the sequencing reads using Meryl.
A more detailed description is available at [Merqury](https://github.com/marbl/merqury/wiki/1.-Prepare-meryl-dbs).

Merfin works best with Illumina reads. If only HiFi reads are available, that could be used as an alternate option however less recommended due to its known [homopolymer or microsatellite repeat sequencing biases](https://doi.org/10.1101/2021.07.02.450803).

After constructing the k-mer db, we recommend excluding k-mers with frequency 1 in high coverage (>30x) sequencing reads for computational acceleration and removal of erroneous k-mers.

```
# Construct k-mer db
meryl count k=$k reads.fastq.gz output reads.meryl

# Collect histogram for GenomeScope
meryl histogram reads.meryl > reads.hist

# Exclude frequency = 1 k-mers
meryl greater-than 1 reads.meryl output reads.gt1.meryl
```

## 2. Genotyping
A small example from HG002 that was described in our [paper] can be found [here](https://s3-us-west-2.amazonaws.com/human-pangenomics/index.html?prefix=publications/MERFIN_2021/genotyping/) along with a smaller test example.

The variant call sets were submitted to PrecisionFDA challenge II, in which the raw (default) calls were obtained through GATK variant calling pipeline. Variant callings were performed on Illumina reads (ill.vcf) and combined Illumina, HiFi, and ONT reads (multi.vcf). Post-filtered with Merfin are also provided.

For test-running Merfin, download:
* chr20.fasta.gz
* HG002.k21.gt1.meryl.tar.gz
* test.vcf.gz

Once downloaded, decompress the meryl db. For example, using pigz:
```
pigz -d HG002.k21.gt1.meryl.tar.gz
tar -xf HG002.k21.gt1.meryl.tar
```

Finally, run Merfin:

```
# Calls from Illumina
merfin -filter -sequence chr20.fasta.gz  \
           -readmers HG002.k21.gt1.meryl \
           -vcf ill.vcf.gz               \
           -output test.merfin
```

This generates chr20.fasta.gz.meryl as seqmers and loads both readmers and seqmers.
Alternatively, the seqmers could be generated beforehand and re-used:

```
meryl count k=21 chr20.fasta.gz output chr20.meryl
merfin -filter -sequence chr20.fasta.gz   \
           -seqmers chr20.meryl           \
           -readmers HG002.k21.gt1.meryl  \
           -vcf ill.vcf.gz                \
           -output test.merfin
```

It takes ~1 hour to process the dataset with 24 cpus and ~30 GB of memory.
Note parallelization takes place per sequence entry (i.e. chromosome, scaffolds or contigs).

## 2. _De novo_ assembly evaluation
(will come shortly)

## 3. Polishing
(will come shortly)
