#trim

input_folder="/public/home/lxr/set_25_re_0514/0_bind"
output_folder="/public/home/lxr/set_25_re_0514/1_tirm"


for file1 in $input_folder/*_R1.fastq.gz; do
    
    file2="${file1/_R1.fastq.gz/_R2.fastq.gz}"
    
    
    if [ -f "$file2" ]; then
        
        trim_galore --paired --quality 20 --length 36 -o $output_folder $file1 $file2 -j 8
    else
        echo "Warning: Pair for $file1 not found."
    fi
done

#bowtie
input_dir="/public/home/lxr/set_25_re_0514/1_tirm"
output_dir="/public/home/lxr/set_25_re_0514/2_bowtie"

mkdir -p "$output_dir"

bowtie2 --version > "${output_dir}/bowtie2.version" 2>&1

align_fastq() {
    local fastq_file1="$1"
    local fastq_file2="$2"
    local base_name=$(basename "$fastq_file1" | sed 's/_R1_val_1\.fq\.gz//')
    local sam_file="${output_dir}/${base_name}.sam"
    local log_file="${output_dir}/${base_name}.log"

    bowtie2 --threads 16 -q -x celegans -1 "$fastq_file1" -2 "$fastq_file2" -S "$sam_file" > "$log_file" 2>&1
}

export -f align_fastq
export input_dir
export output_dir

for fastq_file1 in ${input_dir}/*_R1_val_1.fq.gz; do
    fastq_file2="${fastq_file1/_R1_val_1.fq.gz/_R2_val_2.fq.gz}"
    
    if [ -f "$fastq_file2" ]; then
        align_fastq "$fastq_file1" "$fastq_file2"
        echo "Processing: $(basename "$fastq_file1") and $(basename "$fastq_file2")"
    else
        echo "Error: Paired file for $fastq_file1 not found."
    fi
done

#order

input_dir="/public/home/lxr/set_25_re_0514/2_bowtie"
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

#merge_bam
samtools merge c35d_chip_merged.bam /public/home/lxr/set_25_re_0514/3_order/bamfiles/c35d-1.bam /public/home/lxr/set_25_re_0514/3_order/bamfiles/c35d-2.bam
samtools merge  f54d_chip_merged.bam /public/home/lxr/set_25_re_0514/3_order/bamfiles/f54d-1.bam /public/home/lxr/set_25_re_0514/3_order/bamfiles/f54d-2.bam
samtools merge N2_chip_merged.bam  /public/home/lxr/set_25_re_0514/3_order/bamfiles/N2-1.bam  /public/home/lxr/set_25_re_0514/3_order/bamfiles/N2-2.bam
samtools merge set25_merged.bam /public/home/lxr/set_25_re_0514/3_order/bamfiles/set25-1.bam /public/home/lxr/set_25_re_0514/3_order/bamfiles/set25-2.bam

#bamcompare
samtools index -M -@ 4 /public/home/lxr/set_25_re_0514/4_merge_bam/*.bam
samtools index -M -@ 4 /public/home/lxr/set_25_re_0514/3_order/bamfiles/*.bam

bamCompare -b1 /public/home/lxr/set_25_re_0514/4_merge_bam/N2_chip_merged.bam -b2 /public/home/lxr/set_25_re_0514/3_order/bamfiles/N2-input.bam --scaleFactorsMethod None --normalizeUsing RPKM --operation ratio  -o N2_bamcompare.bw
bamCompare -b1 /public/home/lxr/set_25_re_0514/4_merge_bam/set25_merged.bam -b2 /public/home/lxr/set_25_re_0514/3_order/bamfiles/set25-input.bam --scaleFactorsMethod None --normalizeUsing RPKM --operation ratio  -o set25_bamcompare.bw
bamCompare -b1 /public/home/lxr/set_25_re_0514/4_merge_bam/c35d_chip_merged.bam -b2  /public/home/lxr/set_25_re_0514/3_order/bamfiles/c35d-input.bam --scaleFactorsMethod None --normalizeUsing RPKM --operation ratio  -o c35d_bamcompare.bw
bamCompare -b1 /public/home/lxr/set_25_re_0514/4_merge_bam/f54d_chip_merged.bam -b2  /public/home/lxr/set_25_re_0514/3_order/bamfiles/f54d-Input.bam --scaleFactorsMethod None --normalizeUsing RPKM --operation ratio  -o f54d_bamcompare.bw

#pygenometracks
pyGenomeTracks --tracks 10_re.ini --region chrI:1-15072423 --trackLabelFraction 0.5 --width 6 --height 5.5 --dpi 300  -o chrI.pdf
pyGenomeTracks --tracks 10_re.ini --region chrII:1-15279421 --trackLabelFraction 0.5 --width 6 --height 5.5 --dpi 300  -o chrII.pdf
pyGenomeTracks --tracks 10_re.ini --region chrIII:1-13783700 --trackLabelFraction 0.5 --width 6 --height 5.5 --dpi 300  -o chrIII.pdf
pyGenomeTracks --tracks 10_re.ini --region chrIV:1-17493793 --trackLabelFraction 0.5 --width 6 --height 5.5 --dpi 300  -o chrIV.pdf
pyGenomeTracks --tracks 12_re.ini --region chrV:1-20924149 --trackLabelFraction 0.5 --width 6 --height 5.5 --dpi 300  -o chrV.pdf
pyGenomeTracks --tracks 10_re.ini --region chrX:1-17718866 --trackLabelFraction 0.5 --width 6 --height 5.5 --dpi 300  -o chrX.pdf

#deeptools
##MIRAGE1
computeMatrix scale-regions   -S /public/home/lxr/set_25_re_0514/5_bamcompare/*.bw  -R /public/home/lxr/set25_LXR/7track/filtered_MIRAGE1.bed  --beforeRegionStartLength 5000   --afterRegionStartLength 5000   -o MIRAGE1.matrix.gz   --skipZeros
##CDMUDR1
computeMatrix scale-regions \
    -S /public/home/lxr/set_25_re_0514/5_bamcompare/*.bw  \
    -R /public/home/lxr/set25_LXR/7track/filtered_CEMUDR1.bed  \
    --beforeRegionStartLength 5000 \
    --afterRegionStartLength 5000   \
    -o CEMUDR1.matrix.gz --skipZeros

plotProfile -m /public/home/lxr/set_25_re_0514/7_deeptools/MIRAGE1.matrix.gz  -o MIRAGE_profile.pdf   --colors "#EF6FF8" "#FF0000" "black" "#0000FF"  --perGroup   

plotProfile -m /public/home/lxr/set_25_re_0514/7_deeptools/CEMUDR1.matrix.gz  -o CEMUDR1_profile.pdf   --colors "#EF6FF8" "#FF0000" "black" "#0000FF"  --perGroup  

#repeat_heatmap

computeMatrix scale-regions   -S  /public/home/lxr/set_25_re_0514/9_repeats_deeptools_heatmap/*.bw  -R /public/home/lxr/set25_LXR/12_1209/deeptools/qp/fixed_repeats_rmsk.bed --beforeRegionStartLength 2000  --afterRegionStartLength 2000  -o log_repeat_matrix.gz   --missingDataAsZero    --binSize 50 --numberOfProcessors 16  

plotHeatmap -m /public/home/lxr/set_25_re_0514/9_repeats_deeptools_heatmap/log_repeat_matrix.gz -o ratio_chipseq_heatmap.pdf  --heatmapHeight 10    --dpi 300  --zMin 0 --yMin 0

plotProfile -m /public/home/lxr/set_25_re_0514/9_repeats_deeptools_heatmap/log_repeat_matrix.gz --perGroup --kmeans 2   -o heatmap.pdf

bedtools intersect -a /public/home/lxr/set_25_re_0514/9_repeats_deeptools_heatmap/n2_peak.bed -b /public/home/lxr/set25_LXR/12_1209/deeptools/qp/fixed_repeats_rmsk.bed   -wa -wb > N2_peak_repeat.txt

computeMatrix scale-regions   -S  /public/home/lxr/set_25_re_0514/9_repeats_deeptools_heatmap/*.bw  -R /public/home/lxr/set_25_re_0514/9_repeats_deeptools_heatmap/n2_peak.bed --beforeRegionStartLength 2000  --afterRegionStartLength 2000  -o log_repeat_matrix_n2peak.gz   --missingDataAsZero  --skipZeros   --binSize 5 --numberOfProcessors 16  
plotHeatmap -m /public/home/lxr/set_25_re_0514/n2_peak_heatmap/log_repeat_matrix_n2peak.gz -o ratio_chipseq_heatmap_ne_peak.pdf  --heatmapHeight 10    --dpi 300  --colorList "#FFFFCC,blue"

#diffbind
#filter
input_file="/public/home/lxr/set_25_re_0514/10_diffbind/1_diffbind/set25_result_FC_0.585.txt"   
output_file="set25_filtered.txt"
fold_col=$(awk -F'\t' 'NR==1 {for(i=1;i<=NF;i++) if($i=="Fold") print i}' "$input_file")
awk -F'\t' -v col="$fold_col" '
  NR==1 {print}          
  NR>1 && $col < 0 {print} 
' "$input_file" > "$output_file"
#annotation
#all
awk 'NR>1 {print $2"\t"$3"\t"$4}' /public/home/lxr/set_25_re_0514/10_diffbind/2_filter_FCxiaoyu0/set25_filtered.txt > set25_result_FC_1.5.bed
awk 'NR>1 {print $2"\t"$3"\t"$4}' /public/home/lxr/set_25_re_0514/10_diffbind/2_filter_FCxiaoyu0/secp1_filtered.txt > secp1_result_FC_1.5.bed
awk 'NR>1 {print $2"\t"$3"\t"$4}' /public/home/lxr/set_25_re_0514/10_diffbind/2_filter_FCxiaoyu0/secp2_filtered.txt > secp2_result_FC_1.5.bed

bedtools intersect -a set25_result_FC_1.5.bed -b /public/home/lxr/bowtie_ddx-19/featurecount/C.elegans.gtf  -wa -wb > gtf_FC_1.5_set25.txt
bedtools intersect -a secp1_result_FC_1.5.bed -b /public/home/lxr/bowtie_ddx-19/featurecount/C.elegans.gtf  -wa -wb > gtf_FC_1.5_secp-1.txt
bedtools intersect -a secp2_result_FC_1.5.bed -b /public/home/lxr/bowtie_ddx-19/featurecount/C.elegans.gtf  -wa -wb > gtf_FC_1.5_secp-2.txt
#repeat
bedtools intersect -a /public/home/lxr/set_25_re_0514/10_diffbind/3_annotation/all/secp1_result_FC_1.5.bed -b /public/home/lxr/set25_LXR/12_1209/deeptools/qp/fixed_repeats_rmsk.bed  -wa -wb > 1.5_set_25_repeat_results.txt
bedtools intersect -a /public/home/lxr/set_25_re_0514/10_diffbind/3_annotation/all/secp2_result_FC_1.5.bed -b /public/home/lxr/set25_LXR/12_1209/deeptools/qp/fixed_repeats_rmsk.bed  -wa -wb > 1.5_secp1_repeat_results.txt
bedtools intersect -a /public/home/lxr/set_25_re_0514/10_diffbind/3_annotation/all/set25_result_FC_1.5.bed -b /public/home/lxr/set25_LXR/12_1209/deeptools/qp/fixed_repeats_rmsk.bed  -wa -wb > 1.5_secp2_repeat_results.txt

cut -f2- /public/home/lxr/set_25_re_0514/10_diffbind/bushaixuan/secp1_result_FC_all.txt \
> secp1_result_FC_all_no_col1.txt

bedtools intersect -a secp1_result_FC_all_no_col1.txt -b /public/home/lxr/set25_LXR/12_1209/deeptools/qp/fixed_repeats_rmsk.bed  -wa -wb > secp1_result_FC_all_no_col1_repeat_results.txt

cut -f2- /public/home/lxr/set_25_re_0514/10_diffbind/bushaixuan/set25_result_FC_all.txt \
> set25_result_FC_all_no_col1.txt

bedtools intersect -a set25_result_FC_all_no_col1.txt -b /public/home/lxr/set25_LXR/12_1209/deeptools/qp/fixed_repeats_rmsk.bed  -wa -wb > set25_result_FC_all_no_col1_repeat_results.txt

cut -f2- /public/home/lxr/set_25_re_0514/10_diffbind/bushaixuan/secp2_result_FC_all.txt \
> secp2_result_FC_all_no_col1.txt

bedtools intersect -a secp2_result_FC_all_no_col1.txt -b /public/home/lxr/set25_LXR/12_1209/deeptools/qp/fixed_repeats_rmsk.bed  -wa -wb > secp2_result_FC_all_no_col1_repeat_results.txt

#pattern
pyGenomeTracks --tracks pattern.ini --region chrI:1-15072423 --trackLabelFraction 0.5 --width 6 --height 5.5 --dpi 300  -o repeat_chrI.pdf
pyGenomeTracks --tracks pattern.ini --region chrII:1-15279421 --trackLabelFraction 0.5 --width 6 --height 5.5 --dpi 300  -o repeat_chrII.pdf
pyGenomeTracks --tracks pattern.ini --region chrIII:1-13783700 --trackLabelFraction 0.5 --width 6 --height 5.5 --dpi 300  -o repeat_chrIII.pdf
pyGenomeTracks --tracks pattern.ini --region chrIV:1-17493793 --trackLabelFraction 0.5 --width 6 --height 5.5 --dpi 300  -o repeat_chrIV.pdf
pyGenomeTracks --tracks pattern.ini --region chrV:1-20924149 --trackLabelFraction 0.5 --width 6 --height 5.5 --dpi 300  -o repeat_chrV.pdf
pyGenomeTracks --tracks pattern.ini --region chrX:1-17718866 --trackLabelFraction 0.5 --width 6 --height 5.5 --dpi 300  -o repeat_chrX.pdf









