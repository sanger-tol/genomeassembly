include { BWAMEM2_INDEX              } from '../../../modules/nf-core/bwamem2/index'
include { CRAMALIGN_BWAMEM2ALIGNHIC  } from '../../../modules/sanger-tol/cramalign/bwamem2alignhic'
include { CRAMALIGN_MINIMAP2ALIGNHIC } from '../../../modules/sanger-tol/cramalign/minimap2alignhic'
include { MINIMAP2_INDEX             } from '../../../modules/nf-core/minimap2/index'

include { BAM_SAMTOOLS_MERGE_MARKDUP } from '../bam_samtools_merge_markdup'
include { CRAM_MAPPINGPREP           } from '../cram_mappingprep'

workflow CRAM_MAP_ILLUMINA_HIC {
    take:
    ch_assemblies_cram_aligner // Channel [meta, assembly, [cram], aligner]
    val_cram_chunk_size // integer: Number of CRAM slices per chunk for mapping

    main:
    //
    // Logic: rolling check of assembly meta objects to detect duplicates
    //
    def val_asm_meta_list = Collections.synchronizedSet(new HashSet())

    ch_assemblies_cram_aligner.subscribe { meta, _asm, _cram, aligner ->
        if (!(aligner in ["bwamem2", "minimap2"])) {
            error("Error: Invalid aligner specified in `ch_assemblies_cram_aligner` in CRAM_MAP_ILLUMINA_HIC: ${aligner}. Must be one of: bwamem2, minimap2")
        }
        if (!val_asm_meta_list.add(meta)) {
            error("Error: Duplicate meta object found in `ch_assemblies` in CRAM_MAP_ILLUMINA_HIC: ${meta}")
        }
    }

    //
    // Logic: split inputs by intended aligner
    //
    ch_inputs = ch_assemblies_cram_aligner.multiMap { meta, assembly, cram, aligner ->
        def meta_new = meta + [_aligner: aligner]
        assembly: [meta_new, assembly]
        cram: [meta_new, cram instanceof List ? cram : [cram]]
    }

    //
    // Subworkflow: Prepare CRAM chunks and readgroups for mapping
    //
    CRAM_MAPPINGPREP(
        ch_inputs.cram,
        val_cram_chunk_size,
    )

    //
    // Logic: Begin alignment - fork depending on specified aligner
    //
    ch_mapped_bams = channel.empty()

    //
    // Module: Create bwa-mem2 index for assembly
    //
    BWAMEM2_INDEX(
        ch_inputs.assembly.filter { meta, _asm -> meta._aligner == "bwamem2" },
        [],
    )

    //
    // Module: Map a chunk of CRAM slices to an assembly using bwa-mem2
    //
    ch_mapping_inputs = CRAM_MAPPINGPREP.out.prepared_cram
        .filter { meta, _rg, _cram, _crai, _chunkn, _slice -> meta._aligner == "bwamem2" }
        .combine(ch_inputs.assembly, by: 0)
        .combine(BWAMEM2_INDEX.out.index, by: 0)
        .multiMap { meta, rg, cram, crai, chunkn, slices, assembly, index ->
            cram: [meta, cram, crai, rg]
            reference: [meta, index, assembly]
            slices: [chunkn, slices]
        }

    CRAMALIGN_BWAMEM2ALIGNHIC(
        ch_mapping_inputs.cram,
        ch_mapping_inputs.reference,
        ch_mapping_inputs.slices,
    )

    ch_mapped_bams = ch_mapped_bams.mix(CRAMALIGN_BWAMEM2ALIGNHIC.out.bam)

    //
    // MODULE: generate minimap2 mmi file
    //
    MINIMAP2_INDEX(ch_inputs.assembly.filter { meta, _asm -> meta._aligner == "minimap2" })

    ch_mapping_inputs = CRAM_MAPPINGPREP.out.prepared_cram
        .filter { meta, _rg, _cram, _crai, _chunkn, _slice -> meta._aligner == "minimap2" }
        .combine(ch_inputs.assembly, by: 0)
        .combine(MINIMAP2_INDEX.out.index, by: 0)
        .multiMap { meta, rg, cram, crai, chunkn, slices, assembly, index ->
            cram: [meta, cram, crai, rg]
            reference: [meta, index, assembly]
            slices: [chunkn, slices]
        }

    CRAMALIGN_MINIMAP2ALIGNHIC(
        ch_mapping_inputs.cram,
        ch_mapping_inputs.reference,
        ch_mapping_inputs.slices,
    )

    ch_mapped_bams = ch_mapped_bams.mix(CRAMALIGN_MINIMAP2ALIGNHIC.out.bam)

    //
    // Logic: Prepare input for merging bams.
    //        We use the ch_n_cram_chunks to set a groupKey so that
    //        we emit groups downstream ASAP once all bams have been made
    //
    ch_merge_input = ch_mapped_bams
        .combine(CRAM_MAPPINGPREP.out.n_cram_chunks, by: 0)
        .map { meta, bam, n_chunks ->
            def out_meta = meta - meta.subMap("_aligner")
            def key = groupKey(out_meta, n_chunks)
            [key, bam]
        }
        .groupTuple(by: 0)
        .map { key, bam -> [key.target, bam.sort { b -> b.getName() }] }

    //
    // Subworkflow: merge BAM files and mark duplicates
    //
    BAM_SAMTOOLS_MERGE_MARKDUP(
        ch_merge_input,
        ch_inputs.assembly.map { meta, asm -> [meta - meta.subMap("_aligner"), asm] },
        true,
    )

    emit:
    bam               = BAM_SAMTOOLS_MERGE_MARKDUP.out.bam
    bam_index         = BAM_SAMTOOLS_MERGE_MARKDUP.out.bam_index
    bam_markdup_stats = BAM_SAMTOOLS_MERGE_MARKDUP.out.metrics
}
