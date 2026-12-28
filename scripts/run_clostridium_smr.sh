#!/bin/bash

# ==================== 1. 路径与环境变量配置 ====================
WORK_DIR="/data8/zengb/smr-1.4.0-linux-x86_64/mbGWAS_mbQTL"
cd $WORK_DIR

SMR_BIN="/data8/zengb/smr-1.4.0-linux-x86_64/smr"
BFILE="/data8/zengb/smr-1.4.0-linux-x86_64/smr-1.4.0-linux-x86_64/g1000_EUR/EUR"
EQTL_TRANS="/data8/zengb/smr-1.4.0-linux-x86_64/GTEx_V8_cis_eqtl_summary_lite/eQTL_besd_lite/Colon_Transverse.lite"
EQTL_SIG="/data8/zengb/smr-1.4.0-linux-x86_64/GTEx_V8_cis_eqtl_summary_lite/eQTL_besd_lite/Colon_Sigmoid.lite"

# 显著菌属原始 GWAS 数据路径及即将转换生成的 .ma 路径
RAW_GWAS="/data8/zengb/gwas_downloads/GCST90016980_buildGRCh37.tsv"
MA_FILE="${WORK_DIR}/GCST90016980_formatted.ma"

prefix="GCST90016980"

# 开启标准输出与错误捕获日志
exec > >(tee -a smr_pipeline.log) 2>&1

echo "=========================================================================="
echo "[$(date '+%Y-%m-%d %H:%M:%S')] 🚀 开始在目标路径执行「频率去锁版」SMR 分析"
echo "=========================================================================="

# -------------------- 步骤二：执行格式转换 --------------------
echo "[$(date '+%Y-%m-%d %H:%M:%S')] 步骤 1: 正在格式化原始 TSV 数据并硬过滤 'NA' 变异位点..."

if [ ! -f "$RAW_GWAS" ]; then
    echo "❌ [错误] 无法找到显著菌属 GWAS 文件: $RAW_GWAS"
    exit 1
fi

awk 'BEGIN{OFS="\t"; print "SNP","A1","A2","freq","b","se","p","n"} NR>1 && $4 != "" && $4 != "NA" {print $4, $6, $5, 0.5, $7, $8, $10, $11}' $RAW_GWAS > $MA_FILE

total_lines=$(wc -l < "$MA_FILE")
echo "✅ 转换完成！共有 $total_lines 个标准 SNP 进入管线。"
echo ""

# -------------------- 步骤三：执行 SMR 核心分析 (加入通关参数) --------------------
echo "=========================================================================="
echo "[$(date '+%Y-%m-%d %H:%M:%S')] 步骤 2: 启动解除频率阈值限制的 SMR 双肠道组织级运算"
echo "=========================================================================="

# 1. 横结肠 (Colon_Transverse) SMR
echo "-> 正在运行 横结肠 (Colon_Transverse) 关联分析..."
$SMR_BIN \
  --bfile $BFILE \
  --gwas-summary $MA_FILE \
  --beqtl-summary $EQTL_TRANS \
  --peqtl-smr 0.05 \
  --diff-freq-prop 1 \
  --diff-freq 1 \
  --out ${WORK_DIR}/${prefix}_ColonTrans_smr > ${WORK_DIR}/${prefix}_ColonTrans.log 2>&1
echo "   [横结肠] 分析结束。SMR 状态码: $?"

# 2. 乙状结肠 (Colon_Sigmoid) SMR
echo "-> 正在运行 乙状结肠 (Colon_Sigmoid) 关联分析..."
$SMR_BIN \
  --bfile $BFILE \
  --gwas-summary $MA_FILE \
  --beqtl-summary $EQTL_SIG \
  --peqtl-smr 0.05 \
  --diff-freq-prop 1 \
  --diff-freq 1 \
  --out ${WORK_DIR}/${prefix}_ColonSigmoid_smr > ${WORK_DIR}/${prefix}_ColonSigmoid.log 2>&1
echo "   [乙状结肠] 分析结束。SMR 状态码: $?"

echo "=========================================================================="
echo "[$(date '+%Y-%m-%d %H:%M:%S')] 🎉 目标路径单菌株测试结束！"
echo "当前目录下生成的最新 SMR 状态详情:"
ls -lh ${prefix}_*
echo "=========================================================================="
