#!/bin/bash
# ===============================================================================
# QIIME 2 微生物组分析流程（简明版）
# ===============================================================================
# 数据：Moving Pictures教程（人体不同部位的微生物变化）
# 版本：QIIME 2 2024.2 + Greengenes 13.8
# 作者：Dr. Lin @ 湖南农业大学
# ===============================================================================

# ═══════════════════════════════════════════════════════════════════════════════
# 第一步：准备工作
# ═══════════════════════════════════════════════════════════════════════════════

# 设置工作目录（后面用 $wd 代替这个路径）
wd=/mnt/e/qiime2/tutorials
cd $wd

# 激活QIIME 2环境
conda activate qiime2

# ═══════════════════════════════════════════════════════════════════════════════
# 第二步：下载测序数据
# ═══════════════════════════════════════════════════════════════════════════════
# 教程数据包含：2个人、4个身体部位（肠道/左手/右手/舌头）、多个时间点

mkdir -p emp-single-end-sequences

# barcode文件：用来识别每条序列属于哪个样本
wget -O "emp-single-end-sequences/barcodes.fastq.gz" \
  "https://data.qiime2.org/2021.2/tutorials/moving-pictures/emp-single-end-sequences/barcodes.fastq.gz"

# 序列文件：实际的16S测序数据
wget -O "emp-single-end-sequences/sequences.fastq.gz" \
  "https://data.qiime2.org/2021.2/tutorials/moving-pictures/emp-single-end-sequences/sequences.fastq.gz"

# ═══════════════════════════════════════════════════════════════════════════════
# 第三步：导入数据
# ═══════════════════════════════════════════════════════════════════════════════
# 把原始数据转成QIIME 2专用格式（.qza）

time qiime tools import \
  --type EMPSingleEndSequences \
  --input-path emp-single-end-sequences \
  --output-path emp-single-end-sequences.qza

# ═══════════════════════════════════════════════════════════════════════════════
# 第四步：样本拆分
# ═══════════════════════════════════════════════════════════════════════════════
# 把混在一起的序列按barcode分开，每个样本单独一份
# ⚠️ 如果测序公司已经拆好了，跳过这步

time qiime demux emp-single \
  --i-seqs emp-single-end-sequences.qza \
  --m-barcodes-file sample_metadata.tsv \
  --m-barcodes-column barcode-sequence \
  --o-per-sample-sequences demux.qza \
  --o-error-correction-details demux-details.qza

# 生成质量报告 ★★★ 必看！
# 👉 打开demux.qzv，看质量曲线，决定下一步的截断参数
time qiime demux summarize \
  --i-data demux.qza \
  --o-visualization demux.qzv

# ═══════════════════════════════════════════════════════════════════════════════
# 第五步：去噪（DADA2）
# ═══════════════════════════════════════════════════════════════════════════════
# 干三件事：过滤低质量序列 → 纠正测序错误 → 去除嵌合体
# 最终得到：ASV表（类似OTU表，但精度更高）

# ⚠️ 重要参数，需要根据demux.qzv的质量图调整：
#    --p-trim-left 0    从开头切掉几个碱基（质量差就多切点，比如13）
#    --p-trunc-len 120  保留到第几个碱基（质量开始变差的位置）

time qiime dada2 denoise-single \
  --i-demultiplexed-seqs demux.qza \
  --p-trim-left 0 \
  --p-trunc-len 120 \
  --o-representative-sequences rep-seqs-dada2.qza \
  --o-table table-dada2.qza \
  --o-denoising-stats stats-dada2.qza

# 看看每步保留了多少序列（损失>50%说明参数可能不对）
qiime metadata tabulate \
  --m-input-file stats-dada2.qza \
  --o-visualization stats-dada2.qzv

# 简化文件名
mv rep-seqs-dada2.qza rep-seqs.qza
mv table-dada2.qza table.qza

# ═══════════════════════════════════════════════════════════════════════════════
# 第六步：看看数据长什么样
# ═══════════════════════════════════════════════════════════════════════════════

# 特征表摘要 ★★★ 必看！
# 👉 找到"Frequency per sample"，记住最小值，后面要用
qiime feature-table summarize \
  --i-table table.qza \
  --o-visualization table.qzv \
  --m-sample-metadata-file sample_metadata.tsv

# 序列摘要（可以复制序列去BLAST比对）
qiime feature-table tabulate-seqs \
  --i-data rep-seqs.qza \
  --o-visualization rep-seqs.qzv

# ═══════════════════════════════════════════════════════════════════════════════
# 第七步：建进化树
# ═══════════════════════════════════════════════════════════════════════════════
# UniFrac距离计算需要用到进化树

time qiime phylogeny align-to-tree-mafft-fasttree \
  --i-sequences rep-seqs.qza \
  --o-alignment aligned-rep-seqs.qza \
  --o-masked-alignment masked-aligned-rep-seqs.qza \
  --o-tree unrooted-tree.qza \
  --o-rooted-tree rooted-tree.qza

# ═══════════════════════════════════════════════════════════════════════════════
# 第八步：多样性分析（核心）
# ═══════════════════════════════════════════════════════════════════════════════
# Alpha多样性 = 单个样本内有多少种细菌
# Beta多样性 = 不同样本之间的细菌组成差多少

# ⚠️ --p-sampling-depth 1103 这个值要改！
#    👉 看table.qzv里最小的样本有多少条序列，填那个数（或稍小一点）
#    太大：会丢掉测序深度低的样本
#    太小：信息损失多

time qiime diversity core-metrics-phylogenetic \
  --i-phylogeny rooted-tree.qza \
  --i-table table.qza \
  --p-sampling-depth 1103 \
  --m-metadata-file sample_metadata.tsv \
  --output-dir core-metrics-results

# ═══════════════════════════════════════════════════════════════════════════════
# 第九步：Alpha多样性统计
# ═══════════════════════════════════════════════════════════════════════════════
# 比较不同组之间的多样性有没有显著差异（p<0.05就是有）

# Faith's PD（系统发育多样性）
qiime diversity alpha-group-significance \
  --i-alpha-diversity core-metrics-results/faith_pd_vector.qza \
  --m-metadata-file sample_metadata.tsv \
  --o-visualization core-metrics-results/faith-pd-group-significance.qzv

# 均匀度（物种分布均不均匀）
qiime diversity alpha-group-significance \
  --i-alpha-diversity core-metrics-results/evenness_vector.qza \
  --m-metadata-file sample_metadata.tsv \
  --o-visualization core-metrics-results/evenness-group-significance.qzv

# ═══════════════════════════════════════════════════════════════════════════════
# 第十步：Beta多样性统计（PERMANOVA）
# ═══════════════════════════════════════════════════════════════════════════════
# 检验：不同组的微生物群落组成是不是真的不一样

# 按身体部位分组比较
time qiime diversity beta-group-significance \
  --i-distance-matrix core-metrics-results/unweighted_unifrac_distance_matrix.qza \
  --m-metadata-file sample_metadata.tsv \
  --m-metadata-column body-site \
  --o-visualization core-metrics-results/unweighted-unifrac-body-site-significance.qzv \
  --p-pairwise

# 按个体分组比较
time qiime diversity beta-group-significance \
  --i-distance-matrix core-metrics-results/unweighted_unifrac_distance_matrix.qza \
  --m-metadata-file sample_metadata.tsv \
  --m-metadata-column subject \
  --o-visualization core-metrics-results/unweighted-unifrac-subject-group-significance.qzv \
  --p-pairwise

# ═══════════════════════════════════════════════════════════════════════════════
# 第十一步：PCoA图（看样本怎么聚类）
# ═══════════════════════════════════════════════════════════════════════════════
# 3D散点图，相似的样本会聚在一起

# UniFrac距离的PCoA（考虑进化关系）
qiime emperor plot \
  --i-pcoa core-metrics-results/unweighted_unifrac_pcoa_results.qza \
  --m-metadata-file sample_metadata.tsv \
  --p-custom-axes days-since-experiment-start \
  --o-visualization core-metrics-results/unweighted-unifrac-emperor-days-since-experiment-start.qzv
  
# Bray-Curtis距离的PCoA（只看丰度）
qiime emperor plot \
  --i-pcoa core-metrics-results/bray_curtis_pcoa_results.qza \
  --m-metadata-file sample_metadata.tsv \
  --p-custom-axes days-since-experiment-start \
  --o-visualization core-metrics-results/bray-curtis-emperor-days-since-experiment-start.qzv

# ═══════════════════════════════════════════════════════════════════════════════
# 第十二步：稀疏曲线
# ═══════════════════════════════════════════════════════════════════════════════
# 判断测序深度够不够：曲线变平 = 够了，还在涨 = 不够

# ⚠️ --p-max-depth 4000 改成你数据的最大测序深度（看table.qzv）
time qiime diversity alpha-rarefaction \
  --i-table table.qza \
  --i-phylogeny rooted-tree.qza \
  --p-max-depth 4000 \
  --m-metadata-file sample_metadata.tsv \
  --o-visualization alpha-rarefaction.qzv

# ═══════════════════════════════════════════════════════════════════════════════
# 第十三步：物种注释
# ═══════════════════════════════════════════════════════════════════════════════
# 给每个ASV贴标签，搞清楚是什么细菌

# 下载分类器（Greengenes数据库，约30MB）
# ⚠️ 分类器版本必须和QIIME 2版本匹配，否则会报错
wget -O "gg-13-8-99-nb-classifier.qza" \
  "https://data.qiime2.org/2024.2/common/gg-13-8-99-nb-classifier.qza"

# 跑物种注释（比较吃内存，8GB应该够）
# 💡 内存大可以把 --p-n-jobs 1 改成 4，会快一些
time qiime feature-classifier classify-sklearn \
  --i-classifier gg-13-8-99-nb-classifier.qza \
  --i-reads rep-seqs.qza \
  --o-classification taxonomy.qza \
  --p-n-jobs 1

# 物种注释表（每个ASV对应什么物种）
qiime metadata tabulate \
  --m-input-file taxonomy.qza \
  --o-visualization taxonomy.qzv

# 物种柱状图 ★★★ 最直观的结果！
# 👉 可以切换分类层级（门/纲/目/科/属），可以按分组排序
qiime taxa barplot \
  --i-table table.qza \
  --i-taxonomy taxonomy.qza \
  --m-metadata-file sample_metadata.tsv \
  --o-visualization taxa-bar-plots.qzv

# ═══════════════════════════════════════════════════════════════════════════════
# 完成！主要结果文件
# ═══════════════════════════════════════════════════════════════════════════════
#
# 📊 必看的结果：
#    taxa-bar-plots.qzv    物种组成柱状图
#    *-emperor-*.qzv       PCoA散点图
#    *-significance.qzv    统计检验结果
#
# 📋 数据摘要：
#    table.qzv             样本信息汇总
#    taxonomy.qzv          物种注释详情
#
# 📈 质控报告：
#    demux.qzv             测序质量
#    stats-dada2.qzv       去噪统计
#    alpha-rarefaction.qzv 稀疏曲线
#
# 🔍 怎么看结果：
#    方法1：qiime tools view xxx.qzv
#    方法2：拖到 https://view.qiime2.org
#    方法3：双击文件（Windows会用浏览器打开）
#
# ═══════════════════════════════════════════════════════════════════════════════
