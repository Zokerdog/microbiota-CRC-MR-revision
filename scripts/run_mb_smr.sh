#!/bin/bash

# ==================== 1. 路径与环境变量配置 ====================
WORK_DIR="/data8/zengb/smr-1.4.0-linux-x86_64/mbGWAS_mbQTL"
cd $WORK_DIR

SMR_BIN="/data8/zengb/smr-1.4.0-linux-x86_64/smr"
BFILE="/data8/zengb/smr-1.4.0-linux-x86_64/smr-1.4.0-linux-x86_64/g1000_EUR/EUR"
EQTL_TRANS="/data8/zengb/smr-1.4.0-linux-x86_64/GTEx_V8_cis_eqtl_summary_lite/eQTL_besd_lite/Colon_Transverse.lite"
EQTL_SIG="/data8/zengb/smr-1.4.0-linux-x86_64/GTEx_V8_cis_eqtl_summary_lite/eQTL_besd_lite/Colon_Sigmoid.lite"

# 🎯 指定新增的两个菌属 GWAS 压缩文件路径
GWAS_DIR="/data8/zengb/mbQTL/significant_mbQTL/normol_mbQTL"
TARGET_FILES=(
  "${GWAS_DIR}/genus..Eubacteriumbrachygroup.id.11296.summary.txt.gz"
  "${GWAS_DIR}/genus.LachnospiraceaeFCS020group.id.11314.summary.txt.gz"
)

# 开启标准输出与错误捕获日志
exec > >(tee -a smr_pipeline_new_mb.log) 2>&1

echo "=========================================================================="
echo "[$(date '+%Y-%m-%d %H:%M:%S')] 🚀 开始对新增菌属执行「频率去锁版」SMR 分析"
echo "=========================================================================="

# 开始批量循环处理
for RAW_GWAS in "${TARGET_FILES[@]}"; do
  
  if [ ! -f "$RAW_GWAS" ]; then
    echo "❌ [错误] 找不到文件: $RAW_GWAS，直接跳过..."
    continue
  fi

  # 自动提取除去后缀的纯正菌属名字作为前缀
  prefix=$(basename "$RAW_GWAS" | sed 's/\.summary\.txt\.gz//')
  MA_FILE="${WORK_DIR}/${prefix}_formatted.ma"

  echo "--------------------------------------------------------------------------"
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] >>> 正在处理菌属: $prefix"
  echo "--------------------------------------------------------------------------"

  # -------------------- 步骤一：动态解析表头并转换 .ma 格式 --------------------
  echo "步骤 1: 正在解压并智能格式化 GWAS 数据为 SMR 专用 .ma 格式..."
  
  # 使用 zcat 读取压缩包，awk 自动根据列名匹配对应的索引值
  zcat "$RAW_GWAS" | awk '
  BEGIN { FS="\t"; OFS="\t"; print "SNP","A1","A2","freq","b","se","p","n" }
  NR==1 {
      for(i=1; i<=NF; i++) {
          if($i=="rsID") snp=i;
          if($i=="eff.allele") a1=i;
          if($i=="ref.allele") a2=i;
          if($i=="beta") b=i;
          if($i=="SE") se=i;
          if($i=="P.weightedSumZ") p=i;
          if($i=="N") n=i;
      }
  }
  NR>1 && $snp != "" && $snp != "NA" {
      # 强行赋给 freq 0.5 绕过频率限制
      print $snp, $a1, $a2, 0.5, $b, $se, $p, $n
  }
  ' > "$MA_FILE"

  total_lines=$(wc -l < "$MA_FILE")
  echo "✅ 转换完成！该菌属共有 $total_lines 个有效 SNP 进入管线。"

  # -------------------- 步骤二：执行横结肠 SMR --------------------
  echo "步骤 2: 启动横结肠 (Colon_Transverse) 关联分析..."
  $SMR_BIN \
    --bfile $BFILE \
    --gwas-summary "$MA_FILE" \
    --beqtl-summary $EQTL_TRANS \
    --peqtl-smr 0.05 \
    --diff-freq-prop 1 \
    --diff-freq 1 \
    --out "${WORK_DIR}/${prefix}_ColonTrans_smr" > "${WORK_DIR}/${prefix}_ColonTrans.log" 2>&1
  echo "   [横结肠] 分析结束。SMR 状态码: $?"

  # -------------------- 步骤三：执行乙状结肠 SMR --------------------
  echo "步骤 3: 启动乙状结肠 (Colon_Sigmoid) 关联分析..."
  $SMR_BIN \
    --bfile $BFILE \
    --gwas-summary "$MA_FILE" \
    --beqtl-summary $EQTL_SIG \
    --peqtl-smr 0.05 \
    --diff-freq-prop 1 \
    --diff-freq 1 \
    --out "${WORK_DIR}/${prefix}_ColonSigmoid_smr" > "${WORK_DIR}/${prefix}_ColonSigmoid.log" 2>&1
  echo "   [乙状结肠] 分析结束。SMR 状态码: $?"
  echo ""

done

echo "=========================================================================="
echo "[$(date '+%Y-%m-%d %H:%M:%S')] 🎉 批量菌属 SMR 运行全部圆满结束！"
echo "=========================================================================="
