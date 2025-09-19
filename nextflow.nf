#!/usr/bin/env nextflow
nextflow.enable.dsl=2

params.dir    = "/lustre/home/2516396090/workplace/wild_animal/sample"
params.outdir = "result"
params.db     = "/lustre/home/2516396090/software/db"

Channel
            .fromFilePairs("${params.dir}/*_{1,2}.clean.fq.gz")
            .ifEmpty { error "Cannot find any read files in ${params.dir}/raw!" }
            .set{raw}


process KNEADDATA {
    tag "$id"
    conda = true
    conda  'kneaddata'

    input:
    tuple val(id), path(reads)

    output:
    tuple val(id), path("qc/${id}_1.clean_kneaddata_paired_*.fastq")

    script:
    """
    mkdir -p qc
    kneaddata \
        -i ${reads[0]} -i ${reads[1]} \
        -o qc/ -v -t 3 --remove-intermediate-output \
        --trimmomatic ${params.db}/trimmomatic/ \
        --trimmomatic-options 'SLIDINGWINDOW:4:20 MINLEN:50' \
        --bowtie2-options '--very-sensitive --dovetail' \
        -db ${params.db}/kneaddata/human_genome/Homo_sapiens
    """
}

process MEGAHIT {
    tag "$id"
    conda 'megahit'

    input:
    tuple val(id), path(reads)

    output:
    tuple val(id), path("megahit/${id}/final.contigs.fa")

    script:
    """
    mkdir -p megahit
    megahit -t 9 \
        -1 "${reads[0]}" \
        -2 "${reads[1]}" \
        -o megahit/${id}  --force
        
    mkdir -p ${params.outdir}/megahit/${id}
    cp megahit/${id}/final.contigs.fa ${params.outdir}/megahit/${id}/final.contigs.fa
    quast.py ${params.outdir}/megahit/${id}/final.contigs.fa -o ${params.outdir}/megahit/${id}
    """
}

process MAPPING {
    tag "$id"
    conda "bowtie2, samtools"

    input:
    tuple val(id), path(reads), path(contigs) 

    output:
    tuple val(id), path("bam/${id}.sorted.bam")

    script:
    """
    mkdir -p sam bam
    bowtie2-build -f $contigs ${id} --threads 16
    bowtie2 -x ${id} -1 ${reads[0]} -2 ${reads[1]} -S sam/${id}.sam
    samtools view -@ 16 -b -S sam/${id}.sam -o bam/${id}.bam
    samtools sort -@ 16 -l 9 -O BAM bam/${id}.bam -o bam/${id}.sorted.bam
    """
}

process BINNING {
    tag "$id"
    conda "metabat2"

    input:
    tuple val(id), path(sorted), path(contigs) 

    output:
    tuple val(id), path("${id}.*.fa")

    script:
    """
    jgi_summarize_bam_contig_depths --outputDepth ${id}_output_depth.txt $sorted
    
    metabat2 -m 1500 -t 16 -i $contigs -a ${id}_output_depth.txt -o ${id} -v
    """
}

process CheckM {
    tag "$id"
    conda "checkm-genome"

    input:
    path(bins)

    output:
    tuple path("bins_qa.txt"), path("checkm_fa")

    script:
    """
    mkdir -p checkm_fa
    cp $bins checkm_fa/
    mkdir -p CheckM_output_1
    checkm lineage_wf -x fa checkm_fa -f bins_qa.txt CheckM_output_1 
    """
}

process Filter_fa {
    conda "python"

    input:
    tuple path(bins_qa), path("checkm_fa")

    output:
    tuple path("filter_fa"), path("select_bins_qa.txt")

    script:
    """
    awk 'NR>3 && \$13>90 && \$14<5 {print \$1}' ${bins_qa} > select_bins_qa.txt

    # 2. 建立输出目录
    mkdir -p filter_fa

    # 3. 根据列表逐个复制 fasta 文件
    while read bin_id; do
        cp checkm_fa/\${bin_id}.fa filter_fa/ || true
    done < select_bins_qa.txt

    """
}


// ========================
// Workflow
// ========================
workflow {
    MEGAHIT_input = KNEADDATA(raw) 
    MAPPING_input = MEGAHIT(MEGAHIT_input )
    raw.join(MAPPING_input)
          .set { mapping_channel }
    BINNING_INPUT = MAPPING(mapping_channel )
    BINNING_INPUT.join(MAPPING_input)
           .set{ BINNING_INPUT2 }
    binning_results = BINNING(BINNING_INPUT2)
    binning_results
        .map{ id, fa -> fa }
        .collect()
        .set { all_bins }

    bins_qa = CheckM(all_bins)
    Filter_fa(bins_qa)
}