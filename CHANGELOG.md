# sanger-tol/genomeassembly: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.3.0dev - unnamed - [TBD]

### Added

- [#214](https://github.com/sanger-tol/genomeassembly/pull/214) The `--hic_aligner` param has been replaced with a new entry in the assembly specification file, `hic_aligner:`. This properly allows the cosideration of the Hi-C aligner as a parameter of the genome assembly and allows comparison of scaffolding results using different aligners.
- [#215](https://github.com/sanger-tol/genomeassembly/pull/215) MerquryFK's HAPmaker module now accepts pre-computed FastK databases that share the same basename.

### Fixed

- [#216](https://github.com/sanger-tol/genomeassembly/pull/216) FastK, Hapmaker and Yak all now correctly receive the nominated resources in the pipeline configuration.
- [#216](https://github.com/sanger-tol/genomeassembly/pull/216) Fixed an issue where Yak would run on duplicate inputs if it was required for multiple assemblies in the same run.

## v1.2.1 - Gembreaker (patch 1) - [2026-12-15]

### Added

- [#211](https://github.com/sanger-tol/genomeassembly/pull/211) The MITOHIFI_FINDMITOREFERENCE process now retries on exit code 1, with a dynamic backoff. Additionally, the process is limited so that only one instance can run at any time. This should make it more robust to API request rejections, which otherwise cause the pipeline to fail.

## v1.2.0 - Gembreaker - [2026-12-14]

### Added

- [#200](https://github.com/sanger-tol/genomeassembly/pull/200) Adds a new decontamination stage to the pipeline. This stage removes low-coverage contigs from an assembly using a fast syncmer-based profiling approach from [syncon](https://github.com/c-zhou/syncon). To run it, specify `decontaminate: true` in the assembly specification, and then specify a value for `syncon_cutoff` (the minumum average syncmer coverage of a contig to retain).
  - Note that this decontamination step is not a substitute for full taxonomy-based decontamination post-assembly. Its intention is to aid in the reduction of contig numbers, which can hinder scaffolding, in cases where there is a clear lower-coverage contaminant in the dataset that is easily separable by coverage.
  - This method can be quite aggressive if improperly tuned - it is recommended to check MerquryFK kmer spectra and BUSCO scores post-decontamination to ensure that only the expected sequence has been removed.
- [#202](https://github.com/sanger-tol/genomeassembly/pull/202) PretextMap contact maps now use the new `vcsqrt` normalisation method.
- [#203](https://github.com/sanger-tol/genomeassembly/pull/205) `busco_lineage` is now specified in the aassembly specification YAML rather than as a pipeline paramter. This reverts to the previous behaviour from [#165](https://github.com/sanger-tol/genomeassembly/pull/165).

### Fixed

- [#197](https://github.com/sanger-tol/genomeassembly/pull/181) Improved publishing speed by not forcing joins of fast-running and slow-running processes.
- [#201](https://github.com/sanger-tol/genomeassembly/pull/201) PretextSnapshot is now skipped if it fails, rather than causing an early pipeline exit.

### Dependencies

| Module          | Tool            | Old version | New version |
| --------------- | --------------- | ----------- | ----------- |
| pretextmap      | PretextMap      | 0.2.4       | 1.1.0       |
| pretextmap      | samtools        | 1.23        | 1.25        |
| pretextsnapshot | PretextSnapshot | 0.0.7       | 0.2.0       |
| syncon/build    | syncon          | -           | 1.0         |
| syncon/decon    | syncon          | -           | 1.0         |
| syncon/fetch    | syncon          | -           | 1.0         |

## v1.1.0 - Slithersong - [2026-11-12]

### Added

- [#181](https://github.com/sanger-tol/genomeassembly/pull/181) Hi-C is now mapped to assemblies bearing their input stage specification rather than their scaffolding specification. This makes changes to scaffolding parameters not require re-mapping the same Hi-C to the same assembly.
- [#182](https://github.com/sanger-tol/genomeassembly/pull/182) Nuclear assemblies can now be "resumed" - pre-computed assemblies can be provided to the `assemblies` field of the assembly specification, which will skip the Hifiasm assembly stage and use the provided assemblies downstream.
- [#182](https://github.com/sanger-tol/genomeassembly/pull/182) The `assembler` field of the assembly specification has been split into two fields - `assembly_type`, which controls whether a nuclear or organellar assembly is being performed, and `organelle_assembler`, which controls which organellar assembler to use for organellar assemblies.
- [#186](https://github.com/sanger-tol/genomeassembly/pull/186) Added scaffolding with RagTag. This adds a new assembly specification parameter, `scaffolding_mode`, with values `yahs` or `ragtag_yahs`.
  - In `ragtag_yahs` mode, a reference genome for scaffolding can be provided in the spec (via `ragtag_reference`), or if not, the first haplotype is scaffolded with YaHS and used as a reference for all other haplotypes.
  - Also adds a `ragtag_arguments` key to control RagTag scaffolding.
- [#190](https://github.com/sanger-tol/genomeassembly/pull/190) Added limited support for polyploid assembly. For now, this support allows Hifiasm to be run correctly with `--n-hap` to produce > 2 haplotype assemblies during Hi-C phased assembly, or for the user to supply > 2 haplotypes as pre-computed assemblies. The internals of the pipeline now expect an arbitrary number of haplotypes.
  - When running purging with a polyploid assembly, all the alternate haplotypes (i.e. all haps except hap 1) will be concatenated together with the purged haplotigs. This may be revisited in the future.

### Fixed

- [#181](https://github.com/sanger-tol/genomeassembly/pull/181) `--build_juicer_map` is now disabled by default.
- [#182](https://github.com/sanger-tol/genomeassembly/pull/182) The `--genomescope_args` parameter has been correctly renamed to `--genomescope2_args`, reflecting the actual tool name.
- [#182](https://github.com/sanger-tol/genomeassembly/pull/182) The polishing workflow now correctly outputs the polished assemblies downstream to the scaffolding stage.
- [#184](https://github.com/sanger-tol/genomeassembly/pull/184) Pretext maps are no longer sorted by length, and instead are not sorted.
- [#186](https://github.com/sanger-tol/genomeassembly/pull/186) Default `oatk_kmer_size` increased from 1000 to 1001.
- [#186](https://github.com/sanger-tol/genomeassembly/pull/186) Organellar index files now correctly contain the stage name.
- [#190](https://github.com/sanger-tol/genomeassembly/pull/190) RagTag scaffolding reference is now correctly applied.
- [#190](https://github.com/sanger-tol/genomeassembly/pull/190) Fix a bug where assemblies for Hi-C mapping could be mapped twice, leading to a pipeline failure.
- [#190](https://github.com/sanger-tol/genomeassembly/pull/190) Correctly determine whether to download MitoHiFi references by checking for provided mito reference files rather than plastid reference files.
- [#190](https://github.com/sanger-tol/genomeassembly/pull/190) Fix bug where the data platform was not included in the hash, leading to silent hash collisions when assembling data from different platforms (e.g. PacBio vs ONT) with the same sample name.

### Dependencies

| Module                | Tool     | Old version | New version |
| --------------------- | -------- | ----------- | ----------- |
| bcftools              | bcftools | 1.23.1      | 1.25        |
| bedtools/bamtobedsort | samtools | 1.23        | 1.23.1      |
| hifiasm               | samtools | 1.23        | 1.23.1      |
| hifiasm               | find     | -           | 4.10.0      |
| gatk/mergevcfs        | gatk4    | 4.6.2.0     | 4.7.0.0     |
| gunzip                | gzip     | -           | 1.13        |
| samtools/*            | samtools | 1.24        | 1.25        |

## v1.0.1 - Crimson Goregutter (patch 1) - [2026-09-11]

This is a minor fix that slightly modifies the format of the `index.json` files produced by the pipeline, and makes a small set of changes to the pipeline outputs.

### Added

- [#176](https://github.com/sanger-tol/genomeassembly/issues/176) `index.json` files now contain three extra fields describing the pipeline (by @prototaxites):
  - `pipeline_name`: fixed to "sanger-tol/genomeassembly"
  - `pipeline_version`: the version of the pipeline used to generate the assembly
  - `pipeline_stage`: the name of the assembly stage, or "pipeline" for the whole-assembly index file.
- [#176](https://github.com/sanger-tol/genomeassembly/issues/176) the `raw/` output directory has been renamed `hifiasm/`.
- [#176](https://github.com/sanger-tol/genomeassembly/issues/176) add a parameter `--save_hic_bam_files` to control whether the mapped Hi-C bam files are written to the output directory (disabled by default).

## v1.0.0 - Crimson Goregutter - [2026-08-17]

This is the first stable release of sanger-tol/genomeassembly. This pipeline is now equivalent with the workflows currently used in the Tree of Life Assembly process, and should produce an entirely equivalent assembly given the same input data. Note that at time of release this pipeline is not yet used in production in Tree of Life.

The input schema has been re-designed to allow for a flexible but repeatable specification of a genome assembly from raw data, and the pipeline is tooled to reduce redundant computation where differently specified assemblies share steps, allowing for comparison of multiple genome assemblies where desired.

Future releases will add explicit support for polyploid genome assembly, including both assembly with >2 haplotypes, and polyploid aware phased scaffolding, as well as homology-based scaffolding of haplotypes against the primary haplotype with RagTag. These features will be added as the processes are developed within the Tree of Life programme.

The full changelog is as follows:

### Added

- [#109](https://github.com/sanger-tol/genomeassembly/pull/109) Split the pipeline inputs into two separate samplesheets (by @prototaxites).
  - `--genomic_data` describes the specific datasets available to produce an assembly, including the sample name, sequencing platform, path to the sequencing data, and optional paths to FastK databases built from the reads.
  - `--assembly_specs` describes the assemblies to build as a function of the provided datasets, including parameters for assembly at different stages, and the choice of genome assembler (currently hifiasm for nuclear genome assembly, or oatk and mitohifi for organellar genome assembly) .
  - For nuclear assemblies, each assembly is split into stages (overlap graph construction, raw assembly, purging, polishing, and scaffolding). The inputs for each stage (including raw data, previous assembly, and params) are hashed and deduplicated, so that when assemblies share the same stage the computation is only executed once. Thus, two identical assembly specifications in the input sheet would only result in one set of genome assemblies being processed, but published twice, and two assemblies that differ only in scaffolding parameters would result in a single computation running until branching into two at the scaffolding stage.
  - For organellar assemblies, available assemblers are oatk (mitochondrial and plastid genomes) and mitohifi (mitochondrial genomes) and use the same staging logic, although they presently only have a single stage. These are also de-duplicated prior to running.
  - [#124](https://github.com/sanger-tol/genomeassembly/pull/124) Update the documentation to reflect the new input types.
- [#119](https://github.com/sanger-tol/genomeassembly/pull/119) Add index fixes to the outputs for each assembly, an overall index describing the data, params and tool versions used, and one for each stage within an assembly, describing the same elements but only those used thus far (by @prototaxites)
- [#132](https://github.com/sanger-tol/genomeassembly/pull/132) Add comprehensive local testing with nf-test with new test datasets. Three new test datasets are available (by @prototaxites)
  - icAdaBipu1, the two-spotted ladybird, for testing pri/alt assembly and phased assembly
  - aBomVar4/1/2, the yellow-bellied toad, for testing trio assembly
  - dhQueRobu3, the pedunculate oak, for testing ONT assembly as well as Pacbio+UL ONT assembly, and plastid assembly
- [#139](https://github.com/sanger-tol/genomeassembly/pull/139) Add a pipeline logo and metro map! (by @prototaxites)
- [#140](https://github.com/sanger-tol/genomeassembly/pull/140) Use the new secrets functionality of the `nf-core/setupnextflow` GitHub action in CI (by @prototaxites)
- [#141](https://github.com/sanger-tol/genomeassembly/pull/141) Allow specification of user-provided reference files for MitoHiFi (by @prototaxites)
  - adds the following specification YAML entries: `mitohifi_mito_reference_fa`, `mitohifi_mito_reference_gb`, `mitohifi_plastid_reference_fa`, `mitohifi_plastid_reference_gb`
- [#141](https://github.com/sanger-tol/genomeassembly/pull/141) Fix issue with `mitohifi_arguments` not being correctly applied (by @prototaxites)
- [#160](https://github.com/sanger-tol/genomeassembly/pull/160) Add `--save_genomescope2_outputs` parameter flag to save the model outputs from GenomeScope2. It is disabled by default (by @prototaxites)
- [#164](https://github.com/sanger-tol/genomeassembly/pull/164) Add the parameters `--build_pretext_map`, `--build_cooler_map`, `--build_juicer_map` to control which contact maps are built (by @prototaxites)

### Fixed

- [#110](https://github.com/sanger-tol/genomeassembly/issues/110) Fixed issue with minimap2 mapping settings not being correctly applied at the index building stage (reported by @muffato, fixed by @prototaxites)
- [#115](https://github.com/sanger-tol/genomeassembly/pull/115) Pipeline now conforms to Nextflow strict syntax (by @prototaxites)
- [#130](https://github.com/sanger-tol/genomeassembly/pull/130) Fixed issue with BUSCO where bbtools sometimes ran out of memory, causing BUSCO failure (by @prototaxites)
- [#132](https://github.com/sanger-tol/genomeassembly/pull/132) Fix issues with trio assembly causing pipeline failures due to lack of testing (by @prototaxites)
- [#132](https://github.com/sanger-tol/genomeassembly/pull/132) Fix issue where MITOHIFI_FINDMITOREFERENCE didn't pull down chloroplast references (by @prototaxites)
- [#132](https://github.com/sanger-tol/genomeassembly/pull/132) `--busco_lineage_directory` correctly converted to a path (by @prototaxites)
- [#147](https://github.com/sanger-tol/genomeassembly/pull/147) Correctly apply `params.minimap2_ont_map_mode` parameter (reported by @amytims, fixed by @prototaxites)
- [#162](https://github.com/sanger-tol/genomeassembly/pull/162) Update nf-core template to 4.1.0 (by @prototaxites).
  - Note that this update removes the existing Teams and Slack notification functionality. If you were using this functionality, please configure the [nf-slack](https://github.com/seqeralabs/nf-slack) or [nf-teams](https://github.com/nvnieuwk/nf-teams) Nextflow plugins.
- [#159](https://github.com/sanger-tol/genomeassembly/pull/159) - Add `--opt-out-run-stats` to BUSCO call when running with a local BUSCO mirror to ensure complete offline capacity (bug reported by @cjfields, fix by @prototaxites)
- [#159](https://github.com/sanger-tol/genomeassembly/pull/159) - Fix issue in hashing process where the data type name was hashed instead of the dataset name, resulting in clashing hashes (reported by @amakunin and @TannerMyers, fix by @prototaxites)
- [#163](https://github.com/sanger-tol/genomeassembly/pull/163) - FastK databases no longer built for Hi-C datasets (by @prototaxites)

### Dependencies

| Module                  | Tool            | Old version | New version |
| ----------------------- | --------------- | ----------- | ----------- |
| bcftools/consensus      | bcftools        | 1.21        | 1.23.1      |
| bcftools/index          | bcftools        | 1.21        | 1.23.1      |
| bcftools/norm           | bcftools        | 1.21        | 1.23.1      |
| bcftools/sort           | bcftools        | 1.21        | 1.23.1      |
| bcftools/view           | bcftools        | 1.21        | 1.23.1      |
| bedtools/bamtobedsort   | samtools        | 1.22.1      | 1.23        |
| busco/busco             | busco           | 6.0.0       | 6.1.0       |
| fastk/fastk             | fastk           | 1.1.0       | 1.2         |
| fastk/histex            | fastk           | 1.1.0       | 1.2         |
| freebayes               | freebayes       | 1.3.6       | 1.3.10      |
| gawk                    | gawk            | 5.3.0       | 5.3.1       |
| gatk4/mergevcfs         | gatk4           | 4.6.1.0     | 4.6.2.0     |
| genomescope2            | genomescope2    | 2.0         | 2.1.0       |
| gfastats                | gfastats        | 1.3.10      | 1.3.11      |
| htslib/bgziptabix       | bgzip           | -           | 1.24        |
| merquryfk/hapmaker      | merquryfk       | 1.1.1       | 1.2         |
| merquryfk/merquryfk     | merquryfk       | 1.1.1       | 1.2         |
| pretextmap              | samtools        | 1.17        | 1.23        |
| pretextmap              | pretextmap      | 0.1.9       | 0.2.3       |
| pretextsnapshot         | pretextsnapshot | 0.0.4       | 0.0.5       |
| fastxalign/pyfastxindex | pyfastx         | 2.2.0       | 2.3.0       |
| fastxalign/fastxalign   | pyfastx         | 2.2.0       | 2.3.0       |
| fastxalign/fastxalign   | samtools        | 1.22.1      | 1.23        |
| samtools/faidx          | samtools        | 1.22.1      | 1.24        |
| samtools/flagstat       | samtools        | 1.22.1      | 1.24        |
| samtools/idxstats       | samtools        | 1.22.1      | 1.24        |
| samtools/index          | samtools        | 1.22.1      | 1.24        |
| samtools/merge          | samtools        | 1.22.1      | 1.24        |
| samtools/mergedup       | samtools        | 1.22.1      | 1.23.1      |
| samtools/splitheader    | samtools        | 1.22.1      | 1.24        |
| samtools/stats          | samtools        | 1.22.1      | 1.24        |
| seqkit/grep             | seqkit          | 2.9.0       | 2.13.0      |
| tabix/bgzip             | bgzip           | 1.21.0      | -           |
| yahs/makepairsfile      | samtools        | 1.22.1      | 1.23        |

### Deprecated

A lot of parameters have been deprecated, and replaced with fields in the assembly specification samplesheet.

| Parameter                            | Replacement                                   |
| ------------------------------------ | --------------------------------------------- |
| `--input`                            | `--genomic_data`, `--assembly_specs`          |
| `--enable_hic_phasing`               | `phased_assembly` in assembly spec            |
| `--enable_trio_binning`              | `trio_assembly` in assembly spec              |
| `--hifiasm_error_correction_options` | `hifiasm_bin_arguments` in assembly spec      |
| `--hifiasm_assembly_options`         | `hifiasm_arguments` in assembly spec          |
| `--purging_assemblytypes`            | `purge: true` in assembly spec                |
| `--purging_purge_middle`             | `purge_middle: true` in assembly spec         |
| `--purging_cutoffs`                  | `purging_cutoffs` in assembly spec            |
| `--enable_organelle_assembly`        | `assembler: <oatk,mitohifi>` in assembly spec |
| `--mitohifi_reads_args`              | `mitohifi_arguments` in assembly spec         |
| `--mitohifi_contigs_args`            | `mitohifi_arguments` in assembly spec         |
| `--oatk_kmer_size`                   | `oatk_kmer_size` in assembly spec             |
| `--oatk_coverage`                    | `oatk_coverage_cutoff` in assembly spec       |
| `--enable_polishing`                 | `polish: true` in assembly spec               |
| `--polishing_assemblytypes`          | `polish: true` in assembly spec               |
| `--enable_scaffolding`               | `scaffold: true` in assembly spec             |
| `--yahs_break_contigs`               | `yahs_arguments` in assembly spec             |
| `--yahs_resolutions`                 | `yahs_arguments` in assembly spec             |
| `--yahs_min_contig_length`           | `yahs_arguments` in assembly spec             |

## v0.50.0 - Threadtail - [2025-12-16]

This is an interrim development release, tagging all the major changes to the pipeline since the last release, and is likely the final release before the release of version 1.0.

In this release, the main codebase of the pipeline has been heavily overhauled to be more stable, and to meet newer Nextflow standards, while trying to maintain general compatibility with the interface of the previous version, where possible. However, note that the input YAML format has been changed heavily, so old YAML input files will need to be re-written.

The full 1.0 release will encompass further changes, particularly another overhaul of the input schema such that the data input schema is separated from the assembly input schema, allowing multiple assemblies to be parameterised simultaneously using specific data resources.

The full changelog is as follows:

### `Added`

General:

- Genericise file output prefixies to `asm` or `asm.{hap}` (by @prototaxites)
- Update nf-core template to 3.5.1 (by @prototaxites).

Overhaul pipeline input YAML structure (by @prototaxites):

- Validate the input YAML file with nf-schema
- Re-structure the input YAML a bit to be clearer
  - Move all species-level metadata to a "metadata" subsection
  - Move all input sequence data to a "sequencing_data" subsection
    - Each sequence data readset has an optional FastK input section (directory, basename, kmer size)
    - The long reads have an optional "coverage" input allowing pre-specification of the 1n coverage
  - Move the database stuff (busco + oatk) to a "databases" subsection

Overhaul kmer subworkfow (by @prototaxites):

- Pass any read set (currently long reads, maternal + paternal reads) without a pre-supplied FastK db through FastK
- For long reads, estimate coverage with Genomescope2 only if coverage is not supplied
- For maternal and paternal reads, build Yak DBs and make the hapmer dbs using merquryfk/hapmaker

Overhaul raw assembly subworkflow (by @prototaxites):

- Hifiasm is first run in --bin-only mode to generate .bin files of error corrected reads
- These .bin files are then used to populate all assemblies
- Add a --hifiasm_options parameter to tune hifiasm command line arguments
- Pipeline then uses channel logic to decide
  - run base assembly (always) - if the assembly is run without --primary, then hap1/hap2 are selected - otherwise pri/alt are used
  - if hic_phasing is enabled AND hic data is available - run hic_phased assembly
  - if trio_binning is enabled AND trio data is available - run trio_binned assembly
- Replace GFA_TO_FASTA with GAWK

Overhaul purging subworkflow (by @prototaxites):

- Use sanger-tol/fasta_purge_retained_haplotype subworkflow
  - Add parameter purging_reads_chunk_size which defines how many reads to map in a single chunked job
  - Add parameter purging_assemblytypes which takes a comma-separated list of types of assembly ("primary", "hic_phased", "trio_binned") to define which assembly types to purge. (default "primary")
  - Add parameter purging_purge_middle which if set removes the -e arg from the purgedups/getseqs command, allowing purging in the middle of contigs
  - Add parameter purging_cutoffs which if set overrides the automatic setting of the purge_dups calcuts cutoff parameters. Must be a comma-separated string with three entries - e.g. "5,20,100".
  - Remove GET_CALCUTS_PARAMS and calculate these args directly from the coverage meta value

Overhaul polishing subworkflow (by @prototaxites):

- Subworkflow can take multiple assemblies for polishing
- Tidy up code to use modern Nextflow practices; avoid name collisions using meta objects for prefix setting
- Replace BED_CHUNKS module with GAWK
- Remove LONGRANGER_COVERAGE and just pull this value out the summary file with some Groovy
- Move the hap1/hap2 splitting inside the subworkflow and accomplish this with Seqkit grep + known regular expressions
- Update all nf-core modules used by the subworkflow

Overhaul Hi-C mapping subworkflow (by @prototaxites):

- Use new sanger-tol shared Hi-C mapping subworkflow
- This can map with both bwa-mem2 or minimap + implements CRAM chunking
- only runs if --enable_scaffolding set
- use nf-core bam_stats_samtools subworkflow for mapping statistics

Overhaul scaffolding subworkflow (by @prototaxites):

- use new sanger-tol scaffolding subworkflow
  - Update YaHS to newest version
  - new module YAHS_MAKEPAIRSFILE which creates a pairs file of reads mapping to scaffolds - replaces PREPARE_PRETEXTMAP_INPUT
  - Update PretextMap + PretextSnapshot to latest versions
  - Update Cooler modules, overhauling their inputs
  - Use new JUICERTOOLS_PRE nf-core module, so we don't have to ship the jar any more
    - Supports multi-threading
    - This module has `errorStragegy = "ignore"` set to skip failures.

Overhaul genome statistics subworkflow (by @prototaxites):

- Use new sanger-tol shared genome statistics subworkflow
- Update to BUSCO 6.0

Overhaul organelle assembly subworkflow (by @prototaxites)

- Added parameters to control behaviour of oatk and mitohifi
  - sets `errorStragegy = "ignore"` for mitohifi/findmitoreference and mitohifi/mitohifi itself
  - `--oatk_kmer_size` and `--oatk_coverage`
  - `--mitohifi_min_ref_len`, `--mitohifi_reads_args` and `--mitohifi_contigs_args`

### `Fixed`

### `Dependencies`

| Module                     | Tool         | Old version                              | New version    |
| -------------------------- | ------------ | ---------------------------------------- | -------------- |
| bcftools/concat            | bcftools     | 1.16                                     | 1.21           |
| bcftools/consensus         | bcftools     | 1.16                                     | 1.21           |
| bcftools/index             | bcftools     | 1.16                                     | 1.21           |
| bcftools/norm              | bcftools     | 1.16                                     | 1.21           |
| bcftools/sort              | bcftools     | 1.16                                     | 1.21           |
| bcftools/view              | bcftools     | 1.16                                     | 1.21           |
| busco/busco                | busco        | 5.4.3                                    | 6.0.0          |
| bwamem2/index              | bwa-mem2     | 2.2.1                                    | 2.3            |
| cooler/cload               | cooler       | 0.8.11                                   | 0.10.4         |
| cooler/zoomify             | cooler       | 0.8.11                                   | 0.10.4         |
| fastk/fastk                | fastk        | f18a4e6d2207539f7b84461daebc54530a9559b0 | 1.1.0          |
| fastk/histex               | fastk        | f18a4e6d2207539f7b84461daebc54530a9559b0 | 1.1.0          |
| gatk4/mergevcfs            | gatk4        | 4.4.0.0                                  | 4.6.1.0        |
| gatk4/mergevcfs            | gcnvkernel   | <unspecified>                            | 0.9            |
| gawk                       | gawk         | -                                        | 5.3.0          |
| genescopefk                | genescopefk  | 380815c420f50171f9234a0fd1ff426b39829b91 | -              |
| genomescope2               | genomescope2 | -                                        | 2.0            |
| gfastats                   | gfastats     | 1.3.5                                    | 1.3.10         |
| juicertools/pre            | juicertools  | 1.9.9                                    | 2.20.00        |
| merquryfk/hapmaker         | merquryfk    | -                                        | 1.1.1          |
| merquryfk/merquryfk        | merquryfk    | 8ae344092df5dcaf83cfb7f90f662597a9b1fc61 | 1.1.1          |
| minimap2/align             | minimap2     | 2.24                                     | 2.30           |
| minimap2/align             | samtools     | 1.14                                     | 1.21           |
| minimap2/index             | minimap2     | 2.24                                     | 2.30           |
| mitohifi/findmitoreference | mitohifi     | 3.2.0                                    | 3.2.3          |
| mitohifi/mitohifi          | mitohifi     | 3.2.0                                    | 3.2.3          |
| pretextmap                 | pretextmap   | 0.1.8                                    | 0.1.9          |
| pretextmap                 | samtools     | 1.14                                     | 1.17           |
| purgedups/histplot         | purgedups    | -                                        | 1.2.6          |
| samtools/faidx             | samtools     | 1.17                                     | 1.22.1         |
| samtools/flagstat          | samtools     | 1.17                                     | 1.22.1         |
| samtools/idxstats          | samtools     | 1.17                                     | 1.22.1         |
| samtools/index             | samtools     | 1.17                                     | 1.22.1         |
| samtools/merge             | samtools     | 1.17                                     | 1.22.1         |
| samtools/splitheader       | samtools     | 1.17                                     | 1.22.1         |
| samtools/stats             | samtools     | 1.17                                     | 1.22.1         |
| seqkit/grep                | seqkit       | -                                        | 2.9.0          |
| tabix/bgzip                | tabix        | -                                        | 1.21           |
| yahs                       | yahs         | 1.2a.2                                   | 1.2.2          |
| yak/count                  | yak          | -                                        | 0.1            |
| asmstats                   | asmstats     | -                                        | 1.0            |
| bedtools/bamtobedsort      | bedtools     | -                                        | 2.31.1         |
| cramalign/bwamem2alignhic  | bwa-mem2     | -                                        | 2.2.1          |
| cramalign/bwamem2alignhic  | samtools     | -                                        | 1.22.1         |
| cramalign/minimap2alignhic | minimap2     | -                                        | 2.30           |
| cramalign/minimap2alignhic | samtools     | -                                        | 1.22.1         |
| fastxalign/minimap2align   | pyfastx      | -                                        | 2.2.0          |
| fastxalign/minimap2align   | minimap2     | -                                        | 2.30           |
| fastxalign/pyfastxindex    | pyfastx      | -                                        | 2.2.0          |
| hifiasm                    | hifiasm      | 0.18.5                                   | 0.25.0         |
| longranger/align           | longranger   | 2.2.2                                    | <user defined> |
| longranger/mkref           | longranger   | 2.2.2                                    | <user defined> |
| samtools/mergedup          | samtools     | -                                        | 1.22.1         |
| yahs/makepairsfile         | yahs         | -                                        | 1.2.2          |

### `Deprecated`

`--hifiasm_hic_on` replaced with `--enable_hic_phasing`
`--organelles_on` replaced with `--enable_organelle_assembly`
`--polishing_on` replaced with `--polishing_assemblytypes`
`--bed_chunks_polishing` replaced with `--polishing_n_chunks_bed`

## [[0.10.0](https://github.com/sanger-tol/genomeassembly/releases/tag/0.10.0)] - Hideous Zippleback - [2024-04-16]

### Enhancements & fixes

- OATK module is added into the ORGANELLES subworkflow
- ORGANELLES subworkflow is now called once in the main workflow and runs MITOHIFI in read and assembly mode along with OATK
- ORGANELLES module is now tested in github CI
- NCBI API secret introduced to run MITOHIFI_FINDMITOREFERENCE module
- hifiasm haplotigs are not purged anymore
- Longranger container version is updated

### Software dependencies

Note, since the pipeline is using Nextflow DSL2, each process will be run with its own [Biocontainer](https://biocontainers.pro/#/registry). This means that on occasion it is entirely possible for the pipeline to be using different versions of the same tool. However, the overall software dependency changes compared to the last release have been listed below for reference.

| Dependency | Old version | New version |
| ---------- | ----------- | ----------- |
| mitohifi   | 3.0.0       | 3.1.1       |
| oatk       |             | 1.0         |

**NB:** Dependency has been **added** if just the new version information is present.

## [[0.9.0](https://github.com/sanger-tol/genomeassembly/releases/tag/0.9.0)] - Night Fury - [2023-12-15]

Initial release of sanger-tol/genomeassembly, created with the [nf-core](https://nf-co.re/) template.

### Enhancements & fixes

- Created with nf-core/tools template v2.8.0.
- Implements the basic genome assembly pipeline used in ToL
- Subworkflow to generate Genomescope model
- Subworkflow to generate a raw genome assembly
- Subworkflow to purge haplotigs from primary
- Subworkflow for polishing with 10X data
- Subworkflow for HiC mapping
- Subworkflow for scaffolding
- Subworkflow to run organelles assembly
- Subworkflow to estimate statistics using gfastats, BUSCO, MerquryFK.

### Parameters

| Old parameter | New parameter          |
| ------------- | ---------------------- |
|               | --input                |
|               | --bed_chunks_polishing |
|               | --cool_bin             |
|               | --polishing_on         |
|               | --hifiasm_hic_on       |
|               | --organelles_on        |

> **NB:** Parameter has been **added** if just the new parameter information is present.

### Software dependencies

Note, since the pipeline is using Nextflow DSL2, each process will be run with its own [Biocontainer](https://biocontainers.pro/#/registry). This means that on occasion it is entirely possible for the pipeline to be using different versions of the same tool. However, the overall software dependency changes compared to the last release have been listed below for reference.

| Dependency      | Old version | New version                              |
| --------------- | ----------- | ---------------------------------------- |
| bcftools        |             | 1.17, 1.16                               |
| bed_chunks.sh   |             | 1.0                                      |
| bedtools        |             | 2.31.0                                   |
| busco           |             | 5.4.3                                    |
| bwamem2         |             | 2.2.1                                    |
| coverage.sh     |             | 1.0                                      |
| cooler          |             | 0.8.11                                   |
| cut             |             | 8.30                                     |
| fastk           |             | f18a4e6d2207539f7b84461daebc54530a9559b0 |
| freebayes       |             | 1.3.6                                    |
| gatk4           |             | 4.4.0.0                                  |
| genescope       |             | 380815c420f50171f9234a0fd1ff426b39829b91 |
| gfastats        |             | 1.3.5                                    |
| GNU Awk         |             | 5.1.0                                    |
| hifiasm         |             | 0.19.3-r572                              |
| juicer          |             | 1.1                                      |
| juicer tools    |             | 1.9.9                                    |
| longranger      |             | 2.2.2                                    |
| merquryfk       |             | 8ae344092df5dcaf83cfb7f90f662597a9b1fc61 |
| minimap2        |             | 2.24-r1122                               |
| mitohifi        |             | 3.0.0                                    |
| pigz            |             | 2.3.4                                    |
| pretextmap      |             | 0.1.9                                    |
| pretextsnapshot |             | 0.0.4                                    |
| purge_dups      |             | 1.2.5                                    |
| python          |             | 3.11.0, 3.8.1                            |
| R               |             | 4.2.0                                    |
| samtools        |             | 1.17, 1.16.1                             |
| seqtk           |             | 1.3-r106                                 |
| yahs            |             | 1.2a.1                                   |
| yaml            |             | 6.0                                      |

**NB:** Dependency has been **added** if just the new version information is present.
