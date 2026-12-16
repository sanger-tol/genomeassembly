include { CRAMALIGN_GENCRAMCHUNKS } from '../../../modules/sanger-tol/cramalign/gencramchunks'
include { SAMTOOLS_INDEX          } from '../../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_SPLITHEADER    } from '../../../modules/nf-core/samtools/splitheader/main'

workflow CRAM_MAPPINGPREP {
    take:
    ch_cram // channel: [ val(meta), [ cram ] ]
    val_cram_chunk_size // integer: Number of CRAM slices per chunk for mapping

    main:
    //
    // Logic: attach the CRAM file name to the meta object to track provenance correctly
    //
    ch_cram_individual = ch_cram
        .transpose()
        .map { meta, cram -> [meta + [_cramfile: cram.getName()], cram] }

    //
    // Logic: check if CRAM files are accompanied by an index
    // Get indexes, and index those that aren't
    //
    ch_cram_check_index = ch_cram_individual.branch { meta, cram ->
        def index = file(cram.toUriString() + ".crai")
        have_index: index.exists()
        return [meta, cram, index]
        no_index: true
        return [meta, cram]
    }

    //
    // Module: Index CRAM files without indexes
    //
    SAMTOOLS_INDEX(ch_cram_check_index.no_index)

    ch_hic_cram_indexed = ch_cram_check_index.have_index.mix(
        ch_cram_check_index.no_index.join(SAMTOOLS_INDEX.out.index)
    )

    //
    // Module: Process the cram index files to determine how many
    //         chunks to split into for mapping
    //
    CRAMALIGN_GENCRAMCHUNKS(
        ch_hic_cram_indexed,
        val_cram_chunk_size,
    )

    //
    // Logic: count the number of chunks for each input meta object
    //
    ch_n_cram_chunks = CRAMALIGN_GENCRAMCHUNKS.out.cram_slices
        .map { meta, _cram, _crai, chunkn, _slices ->
            def out_meta = meta - meta.subMap("_cramfile")
            [out_meta, chunkn.size()]
        }
        .groupTuple()
        .map { meta, counts -> [meta, counts.sum()] }

    //
    // Module: Extract read groups from CRAM headers
    //
    SAMTOOLS_SPLITHEADER(ch_cram_individual)

    ch_readgroups = SAMTOOLS_SPLITHEADER.out.readgroup.map { meta, rg_file -> [meta, rg_file.readLines()*.replace('\t', '\\t')] }

    //
    // Logic: Join readgroups with the CRAM chunks and count the total number of
    // chunks, storing it in the meta field _nchunks.
    //
    ch_cram_readgroups = CRAMALIGN_GENCRAMCHUNKS.out.cram_slices
        .transpose()
        .combine(ch_readgroups, by: 0)
        .map { meta, cram, crai, chunkn, slices, rg ->
            def out_meta = meta - meta.subMap("_cramfile")
            [out_meta, rg, cram, crai, chunkn, slices]
        }

    emit:
    prepared_cram = ch_cram_readgroups
    n_cram_chunks = ch_n_cram_chunks
}
