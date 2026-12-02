# sample aliases
read1="{read1}"
read2="{read2}"
sample="{sample}"
alignment_dir="{alignment_dir}"

# databases list
ref="{ref}"
dbsnp="{dbsnp}"
gold_indel="{gold_indel}"
hapmap_snp="{hapmap_snp}"
oneKG_indel="{oneKG_indel}"
oneKG_snp="{oneKG_snp}"
onmi_snp="{onmi_snp}"

# HALOPLEX: two BED keys, used for two different things.
#   target_region    -> variant calling (-L)
#   amplicons_region -> coverage QC
# Design 22408-1387190209 ships only 22408-1387190209_Regions.bed (2007 regions,
# 464 kb), so both keys point at that file. See settings.json and README.md.
target_region="{target_region}"
amplicons_region="{amplicons_region}"
interval_padding="{interval_padding}"

# HALOPLEX: read-group platform unit. The WES template hardcoded SureSelectV4,
# which is a different capture chemistry — wrong metadata in every BAM header.
platform_unit="{platform_unit}"
threads="{threads}"

# annovar
annovar_dir="{annovar_dir}"
annovar_humandb="{annovar_humandb}"
annovar_protocol="{annovar_protocol}"
annovar_operation="{annovar_operation}"

# tools
fastqc="{fastqc}"
bwa="{bwa}"
samtools="{samtools}"
bcftools="{bcftools}"
java="{java}"
picard="{picard}"
gatk="{gatk}"
vcf_concat="{vcf_concat}"
vcf_sort="{vcf_sort}"
vcf_merge="{vcf_merge}"
bgzip="{bgzip}"
tabix="{tabix}"
