#!/bin/sh
#PBS -q core40
#PBS -l mem=90gb,walltime=40:00:00
#PBS -l nodes=1:ppn=5
#PBS -e /xtdisk/apod/lina/dynamicname_cov2019/$2022_09.err
#PBS -o /xtdisk/apod/lina/dynamicname_cov2019/$2022_09.out
#HSCHED -s hschedd
#export PATH=/opt/hschedd/bin/docker_jobsub/python3/bin:$PATH

#提取数据
python static_div/meta_mut_as_time24.py $1 $2 $3 $4
awk 'BEGIN{FS=OFS="\t"}{ print "*", $2, $8, $13, "*", "*" }' $2/data/meta > $2/data/meta1
mv $2/data/meta $2/data/meta0
mv $2/data/meta1 $2/data/meta
#构建网络
##export PATH=/opt/hschedd/bin/docker_jobsub/python3/bin/python
#/xtdisk/zhaowm_bigd/lilun/code/McAN/McAN-master/build/McAN siteMask \
# --mutation $2/data/mut \
# --meta $2/data/meta \
# --out $2/out1/siteMask \
# --minfreq 0.01
#/xtdisk/zhaowm_bigd/lilun/code/McAN/McAN-master/build/McAN \
# --mutation $2/data/mut \
# --meta $2/data/meta \
# --sitemask $2/out1/siteMask \
# --outDir $2/out1 \
# --oJSON \
# --oGraphML \
# --nthread 3
../McAN-master-v1.4.2-beta/build/McAN siteMask \
--mutation $2/data/mut \
--meta $2/data/meta \
--out $2/out1/siteMask \
--minfreq 0.05
# 0.01效果比0.005好
# --minfreq 0.005
# --minfreq 0.01

awk '{if($1>=265&&$1<=29674)print $1}' $2/out1/siteMask > $2/out1/siteMask_new
#mv $2/data/siteMask_new $2/data/siteMask
rm $2/out1/siteMask
mv $2/out1/siteMask_new $2/out1/siteMask

../McAN-master-v1.4.2-beta/build/McAN \
--mutation $2/data/mut \
--meta $2/data/meta \
--sitemask $2/out1/siteMask \
--out $2/out1/a \
--oJSON \
--nthread 50

# 检查 $2/out1/haplotype_loci.json 文件是否存在
if [ -f "$2/out1/haplotype_loci.json" ]; then
    # 如果文件存在，则删除该文件
    rm "$2/out1/haplotype_loci.json"
fi

mv $2/out1/a.haplonet.json $2/out1/haplotype_loci.json


#粗粒化划分团簇
file_path1=$2/out1/
python static_div/Initialize_cluster_RB_v4.py $file_path1 >"log/run_Initialize_cluster_${3}_${4}.log" 2>&1

#精细化划分社团结构
python static_div/Static_division_newname_v13.py $3 $4 Static_division >"log/run_Static_division_${3}_${4}.log" 2>&1