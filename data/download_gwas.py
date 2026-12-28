import os
import requests
from concurrent.futures import ThreadPoolExecutor

# 配置参数
start_id = 90032172
end_id = 90032644
base_url = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90032001-GCST90033000"
download_dir = "/home/renlab_manager/downloads/gwas_datasets"
max_workers = 5  # 并发下载线程数
retries = 3  # 下载失败重试次数

# 创建下载目录
os.makedirs(download_dir, exist_ok=True)


def download_file(gcst_id):
    # 构建文件URL和保存路径
    dir_name = f"GCST{gcst_id}"
    file_name = f"GCST{gcst_id}_buildGRCh38.tsv.gz"
    file_url = f"{base_url}/{dir_name}/{file_name}"
    save_path = os.path.join(download_dir, file_name)

    # 检查文件是否已存在
    if os.path.exists(save_path):
        print(f"文件已存在，跳过: {file_name}")
        return

    # 尝试下载（带重试机制）
    for attempt in range(retries):
        try:
            response = requests.get(file_url, stream=True, timeout=30)
            response.raise_for_status()  # 检查HTTP错误

            # 下载文件
            with open(save_path, 'wb') as f:
                for chunk in response.iter_content(chunk_size=8192):
                    f.write(chunk)

            print(f"成功下载: {file_name}")
            return

        except Exception as e:
            print(f"下载失败 (尝试 {attempt + 1}/{retries}): {file_name} - {str(e)}")

    print(f"!! 最终下载失败: {file_name}")


# 创建ID列表
gcst_ids = range(start_id, end_id + 1)
total_files = len(gcst_ids)

print(f"开始下载 {total_files} 个文件...")

# 使用线程池并发下载
with ThreadPoolExecutor(max_workers=max_workers) as executor:
    executor.map(download_file, gcst_ids)

print("下载任务完成！")
print(f"文件保存在: {os.path.abspath(download_dir)}")