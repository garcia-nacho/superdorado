#!/bin/bash
set -e
homedir=$(pwd)

conda activate superdorado

cd fastq

echo "target,read_id" > header.txt
for dirs in $(ls -d */)
do

seqkit fx2tab -n ${dirs}/*.fastq.gz | awk '{print $1}' > ${dirs%/}_reads.txt
awk -v radid2=${dirs%/}.pod5 '{ print radid2 "," $0}' ${dirs%/}_reads.txt >> temp.txt

done

cat header.txt temp.txt > ${homedir}/readsids.csv
rm header.txt
rm temp.txt
rm *_reads.txt

cd ${homedir}
mkdir pod5_sorted


counter=1
for pod5_file in pod5/*.pod5  
do
    pod5 subset ${pod5_file} --missing-ok --csv readsids.csv
    #rm ${pod5_file}
    
    for localpod in *.pod5
    do
    	if [ ! -d "pod5_sorted/${localpod%.pod5}" ]; then
    		mkdir pod5_sorted/${localpod%.pod5}
    	fi    	
    	mv ${localpod} pod5_sorted/${localpod%.pod5}/${localpod%.pod5}_${counter}.pod5
    	
    done
    ((counter++))
    
done

for folders in $(ls -d pod5_sorted/*/)
do
	name=${test#pod5_sorted/}
	pod5 merge ${folders}/*.pod5 -o ${name%/}_merged.pod5 

done

rm -rf pod5_sorted
cp *.pod5 pod5
rm readsids.csv


mkdir bams
mkdir beds

for pod5_file in pod5/*_merged.pod5  
do
	sample=${pod_file%_merged.pod5}
	sample=${sample#pod5/}

	mnt/data/SuperDorado/dorado-0.9.1-linux-x64/bin/dorado basecaller --emit-moves --reference fastas/${sample}_polished.fasta hac,4mC_5mC,6mA ${pod5_file} > ${sample}_methyl.bam
	samtools sort ${sample}_methyl.bam -o ${sample}_methylsorted.bam
	samtools index ${sample}_methylsorted.bam	
	modkit pileup ${sample}_methylsorted.bam ${sample}_mth.bed --log ${sample}_pileup.log
	modkit extract calls --bgzf --no-headers --reference fastas/${sample}_polished.fasta  ${sample}_methylsorted.bam ${sample}_mth_per_read.bgzf

done


conda deactivate
