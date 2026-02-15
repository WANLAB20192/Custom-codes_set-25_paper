#bowtie

input_dir="/public/home/lxr/MH1870_GW76/rawdata/1_trimgalore"
output_dir="/public/home/lxr/MH1870_GW76/2bowtie/out_put"

bowtie2 --version > bowtie2.version 2>&1

align_fastq() {
    local fastq_file1="$1"
    local fastq_file2="$2"
    local sam_file="${output_dir}/$(basename "${fastq_file1}" .fq.gz).sam"
    local log_file="${output_dir}/$(basename "${fastq_file1}" .fq.gz).log"

    bowtie2 --threads 16 -q -x celegans -1 "$fastq_file1" -2 "$fastq_file2" -S "$sam_file" > "$log_file" 2>&1
}

export -f align_fastq
export input_dir
export output_dir


for fastq_file1 in ${input_dir}/*R1.fq.gz; do
    fastq_file2="${fastq_file1/R1.fq.gz/R2.fq.gz}"
    
    if [ -f "$fastq_file2" ]; then
        align_fastq "$fastq_file1" "$fastq_file2"
    else
        echo "Warning: Paired file for $fastq_file1 not found."
    fi
done

#order
input_dir="/public/home/lxr/MH1870_GW76/2bowtie/out_put"
output_dir="./bamfiles"

mkdir -p "${output_dir}"

samtools --version > samtools.version 2>&1
sambamba --version > sambamba.version 2>&1

process_sam_to_bam() {
    local sam_file="$1"
    local base_name="${output_dir}/$(basename "${sam_file}" .sam)"
    local unsorted_bam="${base_name}.unsorted.bam"
    local sorted_bam="${base_name}.sorted.bam"
    local marked_bam="${base_name}.marked.bam"
    local final_bam="${base_name}.bam"

    samtools view -h -S -b -o "${unsorted_bam}" "${sam_file}"

    sambamba sort -t 8 -o "${sorted_bam}" "${unsorted_bam}"
    rm "${unsorted_bam}"
    
    sambamba markdup -t 8 "${sorted_bam}" "${marked_bam}"
    rm "${sorted_bam}"

    sambamba view -h -t 8 -f bam -F "[XS] == null and not unmapped and not duplicate" "${marked_bam}" > "${final_bam}"
    rm "${marked_bam}"
}

for sam_file in "${input_dir}"/*.sam; do
    process_sam_to_bam "${sam_file}"
done

#bamcompare
samtools merge --threads 8 710_N2_chip_merged.bam /public/home/lxr/MH1870_GW76/3order/bamfiles/7-N2-1-ChIP_R1.bam  /public/home/lxr/MH1870_GW76/3order/bamfiles/10-N2-2-ChIP_R1.bam 

samtools merge --threads 8  811_2731_chip_merged.bam /public/home/lxr/MH1870_GW76/3order/bamfiles/8-2731-1-ChIP_R1.bam  /public/home/lxr/MH1870_GW76/3order/bamfiles/11-2731-2-ChIP_R1.bam

samtools merge --threads 8 912__chip_merged.bam /public/home/lxr/MH1870_GW76/3order/bamfiles/9-2732-1-Chip_R1.bam  /public/home/lxr/MH1870_GW76/3order/bamfiles/12-2732-2-ChIP_R1.bam

samtools index -@ 4 /public/home/lxr/MH1870_GW76/5bamcompare/merge/710_N2_chip_merged.bam
samtools index -@ 4 /public/home/lxr/MH1870_GW76/3order/bamfiles/1-N2-1-Input_R1.bam
bamCompare -b1 /public/home/lxr/MH1870_GW76/5bamcompare/merge/710_N2_chip_merged.bam -b2 /public/home/lxr/MH1870_GW76/3order/bamfiles/1-N2-1-Input_R1.bam --scaleFactorsMethod None --normalizeUsing RPKM --operation ratio  -o 710_N2_bamcompare.bw



samtools index -@ 4 /public/home/lxr/MH1870_GW76/3order/bamfiles/2-2731-1-Input_R1.bam
samtools index -@ 4 /public/home/lxr/MH1870_GW76/5bamcompare/merge/811_2731_chip_merged.bam
bamCompare -b1 /public/home/lxr/MH1870_GW76/5bamcompare/merge/811_2731_chip_merged.bam -b2 /public/home/lxr/MH1870_GW76/3order/bamfiles/2-2731-1-Input_R1.bam --scaleFactorsMethod None --normalizeUsing RPKM --operation ratio  -o 811_2731_bamcompare.bw

samtools index -@ 4 /public/home/lxr/MH1870_GW76/5bamcompare/merge/912_2732_chip_merged.bam
samtools index -@ 4 /public/home/lxr/MH1870_GW76/3order/bamfiles/3-2732-1-Input_R1.bam
bamCompare -b1 /public/home/lxr/MH1870_GW76/5bamcompare/merge/912_2732_chip_merged.bam -b2 /public/home/lxr/MH1870_GW76/3order/bamfiles/3-2732-1-Input_R1.bam --scaleFactorsMethod None --normalizeUsing RPKM --operation ratio  -o 912_2732_bamcompare.bw

#deeptools
computeMatrix scale-regions   -S /public/home/lxr/MH1870_GW76/5bamcompare/*.bw  -R /public/home/lxr/set25_LXR/7track/filtered_CEMUDR1.bed  --beforeRegionStartLength 500   --afterRegionStartLength 500   -o CEMUDR1.matrix.gz   --skipZeros
plotProfile -m /public/home/lxr/MH1870_GW76/9deeptools/CEMUDR1.matrix.gz  -o CEMUDR_profile.pdf   --colors "black" "purple" "blue" "red"  --perGroup  

computeMatrix scale-regions   -S /public/home/lxr/MH1870_GW76/5bamcompare/*.bw  -R /public/home/lxr/set25_LXR/7track/filtered_MIRAGE1.bed  --beforeRegionStartLength 500   --afterRegionStartLength 500   -o MIRAGE1.matrix.gz   --skipZeros
plotProfile -m /public/home/lxr/MH1870_GW76/9deeptools/MIRAGE1.matrix.gz  -o MIRAGE1_profile.pdf   --colors "black" "purple" "blue" "red"  --perGroup  

#pygenometracks
pyGenomeTracks --tracks GW76_MH1870.ini --region chrI:1-15072423 --trackLabelFraction 0.5 --width 6 --height 5.5 --dpi 300  -o chrI.pdf
pyGenomeTracks --tracks GW76_MH1870.ini --region chrII:1-15279421 --trackLabelFraction 0.5 --width 6 --height 5.5 --dpi 300  -o chrII.pdf
pyGenomeTracks --tracks GW76_MH1870.ini --region chrIII:1-13783700 --trackLabelFraction 0.5 --width 6 --height 5.5 --dpi 300  -o chrIII.pdf
pyGenomeTracks --tracks GW76_MH1870.ini --region chrIV:1-17493793 --trackLabelFraction 0.5 --width 6 --height 5.5 --dpi 300  -o chrIV.pdf
pyGenomeTracks --tracks GW76_MH1870.ini --region chrV:1-20924149 --trackLabelFraction 0.5 --width 6 --height 5.5 --dpi 300  -o chrV.pdf
pyGenomeTracks --tracks GW76_MH1870.ini --region chrX:1-17718866 --trackLabelFraction 0.5 --width 6 --height 5.5 --dpi 300  -o chrX.pdf
pyGenomeTracks --tracks set_25_15.ini --region chrX:1-17718866 --trackLabelFraction 0.5 --width 7 --height 5 --dpi 300  -o chrX.pdf

#diffbind

#deeptools
computeMatrix scale-regions   -S /public/home/lxr/MH1870_GW76/5bamcompare/*.bw  -R  /public/home/lxr/BM_szy_20/5_featurecount/C.elegans.gtf  --beforeRegionStartLength 5000   --afterRegionStartLength 5000   -o all.matrix.gz   --skipZeros
plotProfile -m /public/home/lxr/MH1870_GW76/9deeptools/all.matrix.gz  -o all.pdf   --colors "black" "purple" "blue" "red"  --perGroup  



