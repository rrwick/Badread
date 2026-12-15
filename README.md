<p align="center"><picture><source srcset="images/logo-dark.png" media="(prefers-color-scheme: dark)"><img src="images/logo.png" alt="Badread" width="75%"></picture></p>

Badread is a long-read simulator tool that makes – you guessed it – bad reads! It can imitate many kinds of problems one might encounter in real long-read sets: chimeras, low-quality regions, systematic basecalling errors and more.

Badread does not try to be best at imitating real reads (though it's not too bad, see [this comparison between Badread and other long-read simulators](comparison)). Rather, it was intended to give users _control_ over the quality of its simulated reads. I made Badread for the purpose of testing tools which take long reads as input. With it, one can increase the rate of different types of read problems, to see what effect it has.

Badread is published in the [Journal of Open Source Software](http://joss.theoj.org). If you use it in your research, please cite this manuscript:<br>
> Wick RR. Badread: simulation of error-prone long reads. _Journal of Open Source Software_. 2019;4(36):1316. doi:[10.21105/joss.01316](https://doi.org/10.21105/joss.01316).

[![License GPL v3](https://img.shields.io/badge/license-GPL%20v3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0.en.html) [![status](http://joss.theoj.org/papers/a9ae38312391668801949ddc59e10cb1/status.svg)](http://joss.theoj.org/papers/a9ae38312391668801949ddc59e10cb1) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.2622997.svg)](https://doi.org/10.5281/zenodo.2622997)


## Table of contents

- [Table of contents](#table-of-contents)
- [2026 update](#2026-update)
- [Installation](#installation)
- [Quick usage](#quick-usage)
- [Method](#method)
- [Detailed usage](#detailed-usage)
  - [Command line](#command-line)
  - [Reference FASTA](#reference-fasta)
  - [Fragment lengths](#fragment-lengths)
  - [Read identities](#read-identities)
  - [Error model](#error-model)
  - [QScore model](#qscore-model)
  - [Adapters](#adapters)
  - [Junk and random reads](#junk-and-random-reads)
  - [Chimeras](#chimeras)
  - [Small plasmid bias](#small-plasmid-bias)
  - [Glitches](#glitches)
  - [Read headers](#read-headers)
- [Contributing](#contributing)
- [License](#license)


## 2026 update

Badread was originally written in Python, but in December 2026, I reimplemented it (using AI) in Rust. Given the same inputs and random seed, Badread v0.5.0 (the first Rust version) should produce identical reads to v0.4.2 (the last Python version), but about 10× faster. The current version is even faster, more refined and functionally equivalent for most users, though its new RNG means that seeded output differs from earlier versions. For more details about the Python-to-Rust reimplementation of Badread, see [this blog post](https://rrwick.github.io/2026/12/15/badread-rust.html).




## Installation

### From pre-built binaries

Badread compiles to a single executable binary (`badread`), which makes installation easy!

You can find pre-built binaries for common OSs/CPUs on the [releases page](https://github.com/rrwick/Badread/releases). If you use one of these OSs/CPUs, download the appropriate binary for your system and put the `badread` file in a directory that's in your `PATH` variable, e.g. `/usr/local/bin/` or `~/.local/bin/`.

Alternatively, you don't need to install Badread at all. Instead, just run it from wherever the `badread` executable happens to be, like this: `/some/path/to/badread --help`.


### From conda

Badread is on [Bioconda](https://anaconda.org/bioconda/badread) for Linux and macOS (x86-64 and ARM64). You can create a conda environment and install it like this:
```bash
conda create -n badread -c conda-forge -c bioconda badread
conda activate badread
```


### From source

If you are using incompatible hardware or a different OS, then you'll have to build Badread from source. [Install Rust](https://www.rust-lang.org/tools/install) if you don't already have it. Then clone and build Badread like this:
```bash
git clone https://github.com/rrwick/Badread.git
cd Badread
cargo build --release
```

You'll find the freshly built executable in `target/release/badread`, which you can then move to an appropriate location that's in your `PATH` variable.




## Quick usage

If you need a reference genome to try out Badread, you can download [this file](https://bit.ly/2Ejwr6V) which is an assembly of the [_Klebsiella pneumoniae_ SGH10](https://www.ncbi.nlm.nih.gov/biosample/?term=SAMN06112188) genome – a nasty hypervirulent strain ([read more about it here](https://www.nature.com/articles/s41467-018-05114-7)).

Badread's default settings correspond to Oxford Nanopore R10.4.1 reads of mediocre quality:
```bash
badread simulate --reference ref.fasta --quantity 50x \
    | gzip > reads.fastq.gz
```

To simulate older Oxford Nanopore reads (R9.4.1, worse basecalling):
```bash
badread simulate --reference ref.fasta --quantity 50x \
    --error_model nanopore2020 --qscore_model nanopore2020 --identity 90,98,5 \
    | gzip > reads.fastq.gz
```

To simulate PacBio HiFi reads:
```bash
badread simulate --reference ref.fasta --quantity 50x \
    --error_model pacbio2021 --qscore_model pacbio2021 --identity 30,3 \
    | gzip > reads.fastq.gz
```

Very bad reads:
```bash
badread simulate --reference ref.fasta --quantity 50x --glitches 1000,100,100 \
    --junk_reads 5 --random_reads 5 --chimeras 10 --identity 80,90,6 --length 4000,2000 \
    | gzip > reads.fastq.gz
```

Pretty good reads:
```bash
badread simulate --reference ref.fasta --quantity 50x --glitches 10000,10,10 \
    --junk_reads 0.1 --random_reads 0.1 --chimeras 0.1 --identity 20,3 \
    | gzip > reads.fastq.gz
```

Very good reads:
```bash
badread simulate --reference ref.fasta --quantity 50x --error_model random \
    --qscore_model ideal --glitches 0,0,0 --junk_reads 0 --random_reads 0 --chimeras 0 \
    --identity 30,3 --length 40000,20000 --no_adapters \
    | gzip > reads.fastq.gz
```




## Method

Badread simulates reads by mimicking the process of real sequencing: breaking the DNA into fragments, adding adapters and then reading the fragments into nucleotide sequences.

Here is an overview of how Badread makes each of its reads:

1. Use the [fragment length distribution](#fragment-lengths) to choose a length for the read.

2. Choose a type of fragment:
    * Most will be fragments of sequence from the [reference FASTA](#reference-fasta). These are equally likely to come from either strand, and can loop around circular references or over hairpin ends. If there are multiple reference sequences with different depths, then the likelihood of the fragment coming from each sequence is proportional to that sequence's depth.
    * Depending on the settings, some fragments may also be [junk or random sequence](#junk-and-random-reads).

3. Add adapter sequences to the start and end of the fragment, based on the [adapter settings](#adapters).

4. As determined by the [chimera rate](#chimeras), there is a chance that Badread will make another fragment and concatenate it onto the current fragment (possibly with adapter sequences in between, possibly not).

5. Add glitches to the fragment, based on the [glitch settings](#glitches).

6. Choose a percent identity for the read using the [read identity distribution](#read-identities).

7. 'Sequence' the fragment by adding errors until it has the target percent identity.
    * Errors are chosen using the [error model](#error-model) and are added at random positions in the read.
    * This step performs periodic alignments between the original fragment and the error-added sequence, so Badread can track the read's actual identity. This allows it to be precise (if Badread is aiming for a 91.5% identity read, it will be very close to 91.5% identity).

8. Generate quality scores for each base using the [qscore model](#qscore-model).

9. Output the read and quality in FASTQ format.




## Detailed usage

### Command line

```
Usage: badread simulate [OPTIONS] --reference <REFERENCE> --quantity <QUANTITY>

Options:
  -h, --help     Print help
  -V, --version  Print version

Required arguments:
  -r, --reference <REFERENCE>  Reference FASTA file (can be gzipped)
  -q, --quantity <QUANTITY>    Number of bases (e.g. 500K, 250M, 1.5G) or relative depth (e.g. 25x)

Simulation parameters:
  -l, --length <LENGTH>              Fragment length distribution (mean and stdev) [default:
                                     15000,13000]
  -i, --identity <IDENTITY>          Identity distribution (mean,max,stdev for beta or mean,stdev
                                     for normal qscore) [default: 95,99,2.5]
      --error_model <ERROR_MODEL>    nanopore2018, nanopore2020, nanopore2023, pacbio2016,
                                     pacbio2021, random or a model filename [default: nanopore2023]
      --qscore_model <QSCORE_MODEL>  nanopore2018, nanopore2020, nanopore2023, pacbio2016,
                                     pacbio2021, random, ideal or a model filename [default:
                                     nanopore2023]
  -s, --seed <SEED>                  Unsigned 64-bit seed for deterministic output (default:
                                     randomly chosen)
  -t, --threads <THREADS>            Number of read simulation threads (seeded output is independent
                                     of thread count) [default: 1]

Adapters:
      --start_adapter <START_ADAPTER>
          Adapter parameters for read starts (rate and amount, both as percentages) [default: 90,60]
      --end_adapter <END_ADAPTER>
          Adapter parameters for read ends (rate and amount, both as percentages) [default: 50,20]
      --start_adapter_seq <START_ADAPTER_SEQ>
          Adapter sequence for read starts, or a length for a random sequence [default:
          AATGTACTTCGTTCAGTTACGTATTGCT]
      --end_adapter_seq <END_ADAPTER_SEQ>
          Adapter sequence for read ends, or a length for a random sequence [default:
          GCAATACGTAACTGAACGAAGT]
      --no_adapters
          Disable adapters at read ends and chimera junctions

Problems:
      --junk_reads <JUNK_READS>      Percentage of reads that will be low-complexity junk [default:
                                     1]
      --random_reads <RANDOM_READS>  Percentage of reads that will be random sequence [default: 1]
      --chimeras <CHIMERAS>          Percentage at which separate fragments join together [default:
                                     1]
      --glitches <GLITCHES>          Read glitch parameters (rate, size and skip) [default:
                                     10000,25,25]
      --small_plasmid_bias           Allow the loss of small circular plasmids when fragment lengths
                                     are too high

```



### Reference FASTA

The reference genome must be given as a FASTA file (either gzipped or not) using the `--reference` argument.

Each sequence's depth can be specified in the FASTA header, e.g. using `depth=1.1` or `depth=15`. Badread will use this to determine the relative abundance of each sequence. This can be useful for both bacterial genomes (where plasmids may be higher depth than the chromosome) and eukaryote genomes (where chloroplast/mitochondrial genomes may be higher depth than the rest of the genome).

Circular sequences are indicated by including `circular=true` in the FASTA header. This allows reads to loop past the end and back to the start of the sequence.

Hairpin ends are also supported (thanks, [David](https://github.com/dalofa)). Add `hairpin_left=true` and/or `hairpin_right=true` to a FASTA header to mark the left and/or right end of the sequence as a hairpin. Reads that reach that end will loop onto the opposite strand, up to the mirrored starting position.

For a couple of examples, check out [the reference FASTA page on the wiki](https://github.com/rrwick/Badread/wiki/Example-reference-FASTAs).



### Fragment lengths

Badread generates fragment lengths from a [gamma distribution](https://en.wikipedia.org/wiki/Gamma_distribution). While a gamma distribution is usually parameterised with shape and scale (_k_ and _θ_) or shape and rate (_α_ and _β_), I don't find these particularly intuitive. So Badread instead defines fragment lengths using mean and standard deviation.

There are two ways to think about fragment lengths: the distribution of the fragment lengths and the distribution of _bases_ in the fragments. The latter distribution is higher because larger fragments contribute more bases. The read N50 is the median of the base distribution – half the bases will be in reads shorter than this and half in longer reads.

Badread's default is `--length 15000,13000` (mean=15000, stdev=13000) which corresponds to a decent Nanopore run (N50=22.6 kbp). To see the equations and interactively explore how different parameters affect the distributions, check out [this Desmos plot](https://www.desmos.com/calculator/z2a3yqssie).

Note that these parameters control the length of the _fragments_, not the final _reads_. These differ because: adapters are added to fragments, glitches can lengthen/shorten fragments, adding read errors can change the length (especially if the error model is biased towards insertions or deletions) and chimeras are made by concatenating multiple fragments together.



### Read identities

Badread can generate read identities in two alternative ways.

The first way uses a [beta distribution](https://en.wikipedia.org/wiki/Beta_distribution) to sample read identities. Like with fragment lengths, Badread defines the distribution with mean and standard deviation instead of using the more formal (and less intuitive) shape parameters (_α_ and _β_). In addition, Badread scales the distribution down using a maximum value, for a total of three parameters. To use this method, give three comma-delimited values (identity mean, max, stdev), e.g. `--identity 95,99,2.5`.

The second way uses a [normal distribution](https://en.wikipedia.org/wiki/Normal_distribution) to sample read [qscores](https://en.wikipedia.org/wiki/Phred_quality_score). To use this method, give two comma-delimited values (qscore mean and stdev), e.g. `--identity 20,4`. This approach is better suited to high accuracy reads like ONT duplex or PacBio HiFi.

Badread's default is `--identity 95,99,2.5` which corresponds to an okay (but not great) R10.4.1 Nanopore sequencing run. To see the equations and interactively explore how different parameters affect the distribution, check out these Desmos plots:
* [three-parameter identity beta distribution](https://www.desmos.com/calculator/u9fivqmisa)
* [two-parameter qscore normal distribution (qscore on x-axis)](https://www.desmos.com/calculator/kpganphxj0)
* [two-parameter qscore normal distribution (identity on x-axis)](https://www.desmos.com/calculator/kg9s0dvbup)

For detail on how Badread defines identity, check out [this page on the wiki](https://github.com/rrwick/Badread/wiki/Definition-of-identity).



### Error model

The possible values for the `--error_model` argument are:
* `nanopore2023`: a model trained on ONT R10.4.1 reads from 2023 (the default)
* `nanopore2020`: a model trained on ONT R9.4.1 reads from 2020
* `nanopore2018`: a model trained on ONT R9.4/R9.4.1 reads from 2018
* `pacbio2016`: a model trained on PacBio RS II reads from 2016
* `pacbio2021`: a model trained on PacBio Sequel IIe HiFi reads from 2021
* `random`: a random error model with 1/3 chance each of insertion, deletion and substitution
* a file path for a trained model

For more information on how error models work, see [this page on the wiki](https://github.com/rrwick/Badread/wiki/Error-models). For instructions on building your own error model, see [this page](https://github.com/rrwick/Badread/wiki/Generating-error-and-qscore-models).



### QScore model

The possible values for the `--qscore_model` argument are:
* `nanopore2023`: a model trained on ONT R10.4.1 reads from 2023 (the default)
* `nanopore2020`: a model trained on ONT R9.4.1 reads from 2020
* `nanopore2018`: a model trained on ONT R9.4/R9.4.1 reads from 2018
* `pacbio2016`: a model trained on PacBio RS II reads from 2016
* `pacbio2021`: a model trained on PacBio Sequel IIe HiFi reads from 2021
* `random`: a model where qscores are meaningless and give no indication of read/base quality
* `ideal`: a model where scores are unrealistically informative about read/base quality
* a file path for a trained model

For more information on how qscore models work, see [this page on the wiki](https://github.com/rrwick/Badread/wiki/QScore-models). For instructions on building your own qscore model, see [this page](https://github.com/rrwick/Badread/wiki/Generating-error-and-qscore-models).



### Adapters

Adapter sequences are controlled with the `--start_adapter_seq` and `--end_adapter_seq` options. The default adapters are those for the Nanopore ligation adapters. To see what those sequences are and some alternatives, check out the [adapter sequences page on the wiki](https://github.com/rrwick/Badread/wiki/Adapter-sequences). If you supply numbers for the adapter sequences (e.g. `--start_adapter_seq 20`), then Badread will make a random sequence of that length to be the adapter.

How much adapter is added to the start/end of a read is controlled by two parameters: rate and amount. These are set using the `--start_adapter` and `--end_adapter` options, with each taking two comma-delimited numbers (rate first and amount second). Rate is the percent chance that the adapter will appear at all. E.g. a start-adapter rate of 90 means that 10% of reads will have no adapter at their start and 90% of reads will have some adapter at their start. Think of it like a Bernoulli distribution.

Amount controls how much of the adapter, on average, appears on the read. E.g. a start-adapter amount of 60 means that when an adapter is on the start of the read, it has an expected length of 60% its full length. Start-adapters are truncated at the start and end-adapters are truncated at the end. The amount of adapter for each read is controlled by a beta distribution, and you can interactively explore different values using [this Desmos plot](https://www.desmos.com/calculator/qzza86553k).

To turn off adapters entirely, use `--no_adapters`.



### Junk and random reads

Badread can add two types of completely wrong reads to the output: junk and random. Junk reads are low-complexity sequence and simulate something wrong with the sequencer. A junk fragment might look like `AATAATAATAATAATAATAAT` (and so on). Random reads are made of random sequence (25% chance of each base at each position). By default, Badread includes 1% of each type, so 2% of the total reads will be junk or random.



### Chimeras

Chimeric reads can occur in real datasets for two possible reasons: 1) fragments of DNA were actually ligated together before sequencing (probably more common in library preps that use ligase), and 2) two or more reads were sequenced in quick succession such that the sequencing software didn't recognise them as separate (an _in silico_ chimera). Chimeras can occur on both PacBio and Nanopore sequencing platforms.

As an example, imagine you used `--chimeras 2` to set chimeras to 2%. After making a sequence fragment, Badread then has a 2% chance of making another fragment and concatenating on to the first. It then has a 2% chance of concatenating on yet another fragment, and so on. This means that about 2% of the reads will be chimeras of two or more fragments, (2%)<sup>2</sup> will be chimeras of three or more, (2%)<sup>3</sup> will be chimeras of four or more, and so on. If you are using start/end adapters, they will sometimes (but not always) be added between the fragments.



### Small plasmid bias

Small circular plasmids can be underrepresented in long read sequencing – a topic addressed in [Completing bacterial genome assemblies with multiplex MinION sequencing](http://mgen.microbiologyresearch.org/content/journal/mgen/10.1099/mgen.0.000132). In short, it is necessary to avoid excessive DNA shearing in order to achieve long read lengths. But (at least for ligation-based preps) an unsheared circular plasmid can't be sequenced because it has no blunt ends for adapter ligation. So plasmids on the low end of the read-length distribution will be sequenced at lower-than-expected depth.

Badread simulates this effect if you use the `--small_plasmid_bias` option. When turned on, Badread tosses out fragments that land in a circular reference which is smaller than the fragment size. The degree of bias is therefore strongly dependent on the fragment length distribution (specifically how much of the distribution is less than the plasmid's size). Note that this only affects _circular_ sequences – linear sequences are unaffected.



### Glitches

Glitches are points in the read where the sequence is briefly messed up. They are controlled by three parameters:
* rate: how often glitches occur
* size: how much random sequence is added to the read
* skip: how much read sequence is lost

These are specified with the `--glitches` option by giving all three parameters in a comma-delimited list (no spaces). E.g. `--glitches 5000,100,100`. Each of these parameters is a mean for a [geometric random variable](https://en.wikipedia.org/wiki/Geometric_distribution). E.g. a glitch rate of 1000 doesn't mean glitches evenly occur at 1000 bp intervals, it means glitches are _on average_ 1000 bp apart. Turn glitches off entirely with `--glitches 0,0,0`.

Take a look at the [glitches page on the wiki](https://github.com/rrwick/Badread/wiki/Glitches) to see some dotplots which illustrate the concept.



### Read headers

Each read's header follows this format:
* [UUID](https://en.wikipedia.org/wiki/Universally_unique_identifier)-format read name
* Components
  * Can be a piece of the genome (reference name, strand and coordinates), junk sequence or random sequence.
  * A typical read is just one component.
  * Chimeras, circular reads and hairpin reads can have multiple components, in which case "chimera", "circular" or "hairpin" will be stated in between the components.
  * Coordinates are 0-based and end-exclusive (same system as Python indices and [PAF](https://github.com/lh3/miniasm/blob/master/PAF.md) positions) and given in terms of the positive strand.
  * Components appear in read order, e.g. the first component listed in the header comes first in the read sequence.
* Length: how long the read actually is (in bp).
* Error-free length: how long the read was (in bp) before errors were added. Note that this can include adapters and the effects of glitches, so it may not equal the sum of component lengths.
* Identity: percent identity of the read, relative to the error-free fragment (which can include adapters and glitches).

Example read headers:
```
@ec05baab-b52a-8c10-97a1-8095a4bc604e chromosome,-strand,4521730-4532104 length=10355 error-free_length=10356 read_identity=99.884%
@3e62a7b8-d8c0-ed7b-d2f0-ea636619f043 plasmid_1,+strand,327189-330109 circular plasmid_1,+strand,0-27330 length=30171 error-free_length=30179 read_identity=99.930%
@6f885b25-c19f-c306-dc81-b5725b3a04ea chromosome,-strand,0-2212 circular chromosome,-strand,5367791-5369557 chimera chromosome,+strand,3932400-3934861 length=6471 error-free_length=6474 read_identity=99.877%
@f27b5c5a-7166-f44f-c70a-ba0e2636f2bf junk_seq chimera random_seq chimera plasmid_1,+strand,168022-187615 length=26635 error-free_length=26655 read_identity=99.809%
```

Note: read headers were changed in Badread v0.6.0. Older versions of Badread reported negative-strand reads using the reverse-complement system (see [this issue](https://github.com/rrwick/Badread/issues/40)) and were inconsistent with multi-component read headers.



## Contributing

If you are interested in contributing to Badread, please take a look at the [contribution guidelines](CONTRIBUTING.md).



## License

[GNU General Public License, version 3](https://www.gnu.org/licenses/gpl-3.0.html)
