"""
PubMed文献数据爬取工具 - 优化版（使用 History 功能，改进进度条）

配置说明:
- email: 邮箱地址（可选，但NCBI建议提供以便出现问题时联系用户）
- api_key: NCBI API密钥（可选但重要）
  * 使用api_key时：每秒最多可以做10个查询
  * 不使用api_key时：每秒最多3个查询
  * 获取API密钥：https://www.ncbi.nlm.nih.gov/account/settings/
"""

import sys
import pandas as pd
from Bio import Entrez, Medline
import time
from urllib.error import HTTPError
import re
import ssl
import urllib3
import argparse
import os
import json
from datetime import datetime
from tqdm import tqdm


class PubMedFetcher:
    def __init__(self, config):
        """
        初始化 PubMed 检索工具
        
        参数:
        - config: 配置字典
        """
        # 从配置中获取参数
        self.email = config.get('email', None)
        self.api_key = config.get('api_key', None)
        self.retry_wait_time = config.get('retry_wait_time', 5)
        self.max_retries = config.get('max_retries', 5)
        self.overwrite_backup = config.get('overwrite_backup', True)
        self.batch_size = config.get('batch_size', 50)
        self.task_wait_time = config.get('task_wait_time', 5)
        
        # 根据是否有api_key设置API等待时间
        cfg_wait = config.get('api_wait_time', None)
        if cfg_wait is None:
            self.api_wait_time = 0.2 if self.api_key else 0.5
        else:
            self.api_wait_time = float(cfg_wait)
                
        # 设置基本参数
        if self.email:
            Entrez.email = self.email
        if self.api_key:
            Entrez.api_key = self.api_key
        
        # 禁用警告和证书验证
        urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)
        ssl._create_default_https_context = ssl._create_unverified_context
        
        # 提取日期的正则表达式模式
        self.date_pattern = re.compile(r'\b\d{4}\s+(?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)\s+\d{1,2}\b')

        # 统计信息
        self.stats = {
            "total_articles": 0,
            "fetched_articles": 0,
            "retries": 0,
            "start_time": datetime.now(),
        }
        
        # 创建输出目录和日志目录
        if config.get('output_dir'):
            os.makedirs(config['output_dir'], exist_ok=True)
        if config.get('log_dir', 'logs'):
            os.makedirs(config.get('log_dir', 'logs'), exist_ok=True)
        
        self.log_dir = config.get('log_dir', 'logs')
        self.output_dir = config.get('output_dir', '.')
    
    def log_message(self, message, level="INFO"):
        """记录日志消息"""
        timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        log_message = f"[{timestamp}] [{level}] {message}"
        
        # 只在重要信息或错误时打印到控制台
        if level in ["ERROR", "WARNING"] or "开始检索" in message or "完成" in message or "找到符合条件" in message:
            print(log_message)
        
        # 保存到日志文件
        log_file = os.path.join(self.log_dir, f"pubmed_fetch_{datetime.now().strftime('%Y%m%d')}.log")
        with open(log_file, "a", encoding='utf-8') as f:
            f.write(log_message + "\n")
    
    def fetch_with_retry(self, fetch_function, *args, **kwargs):
        """
        带自动重试的 API 请求函数
        
        参数:
        - fetch_function: 要执行的函数（Entrez.esearch, Entrez.efetch 等）
        - args, kwargs: 传递给函数的参数
        
        返回值:
        - 函数执行结果
        """
        for attempt in range(self.max_retries):
            try:
                result = fetch_function(*args, **kwargs)
                return result
            except HTTPError as e:
                if e.code in [429, 500, 502, 503, 504]:
                    wait_time = self.retry_wait_time * (attempt + 1)
                    self.log_message(f"HTTP 错误 {e.code}，等待 {wait_time} 秒后重试...", "WARNING")
                    self.stats["retries"] += 1
                    time.sleep(wait_time)
                    continue
                else:
                    self.log_message(f"HTTP 错误: {e}", "ERROR")
                    raise
            except Exception as e:
                self.log_message(f"错误: {e}", "ERROR")
                if attempt < self.max_retries - 1:
                    self.stats["retries"] += 1
                    time.sleep(self.retry_wait_time)
                    continue
                raise
        
        raise Exception(f"达到最大重试次数（{self.max_retries}）后仍失败")
    
    def extract_publication_date(self, record):
        """
        从记录中提取出版日期
        
        参数:
        - record: 文章记录
        
        返回值:
        - 格式化的出版日期
        """
        if 'DP' in record:
            match = self.date_pattern.search(record['DP'])
            if match:
                return match.group()
        
        if 'SO' in record:
            match = self.date_pattern.search(record['SO'])
            if match:
                return match.group()
        
        return 'NA'
    
    def fetch_pubmed_data(self, term, fname):
        """
        从 PubMed 获取文献信息并保存到 CSV 文件（使用 History 功能）
        
        参数:
        - term: 检索词
        - fname: 保存文件名
        """
        full_fname = os.path.join(self.output_dir, fname)
        
        self.log_message(f"开始检索: {term}")
        self.log_message(f"输出文件: {full_fname}")
        
        # 检查是否有现有数据(断点续传)
        existing_pmids, data = self.check_existing_data(full_fname)
        initial_data_count = len(data)
        
        # ============ 使用 History 功能进行搜索 ============
        print("📊 正在根据检索词进行搜索...")
        handle_esearch = self.fetch_with_retry(
            Entrez.esearch, 
            db="pubmed", 
            term=term, 
            usehistory="y",  # 启用 history 功能
            retmax=0,  # 只获取计数，不返回ID列表
            idtype="acc"
        )
        search_results = Entrez.read(handle_esearch)
        handle_esearch.close()
        
        # 获取搜索结果信息
        count = int(search_results.get("Count", 0) or 0)
        webenv = search_results.get("WebEnv")
        query_key = search_results.get("QueryKey")
        
        self.stats["total_articles"] = count
        self.log_message(f"找到符合条件的文章总数: {count}")
        self.log_message(f"WebEnv: {webenv[:20]}... (已保存)")
        self.log_message(f"QueryKey: {query_key}")
        
        if count == 0:
            print("❌ 没有找到符合条件的文章")
            return
        
        # ============ 处理断点续传 ============
        # 需要先获取所有PMID来判断哪些已处理
        print("🔍 正在获取文章ID列表用于断点续传...")
        pmid_list = []
        
        # 分批获取PMID列表（用于断点续传判断）
        pmid_batch_size = 9999  # 每次获取 9999 个ID
        for start in range(0, count, pmid_batch_size):
            retmax = min(pmid_batch_size, count - start)
            handle = self.fetch_with_retry(
                Entrez.esearch,
                db="pubmed",
                term=term,
                retstart=start,
                retmax=retmax,
                usehistory="n"  # 这里不需要history，只是获取ID
            )
            results = Entrez.read(handle)
            handle.close()
            pmid_list.extend(results["IdList"])
            time.sleep(self.api_wait_time)
        
        # 过滤已处理的PMID
        pmid_list = [pmid for pmid in pmid_list if pmid not in existing_pmids]
        self.log_message(f"总共需要处理的文章数: {len(pmid_list)}")
        self.log_message(f"已有处理过的文章数: {len(existing_pmids)}")
        
        if len(pmid_list) == 0:
            print("✅ 所有文章都已处理完成")
            return
        
        # ============ 使用 History 批量获取文章详情 ============
        print(f"📚 开始批量获取文章详情...")
        total_to_process = len(pmid_list)
        
        # 创建双层进度条：批次进度 + 文章处理进度
        batch_count = (count + self.batch_size - 1) // self.batch_size
        batch_progress = tqdm(
            total=batch_count,
            desc=f"📦 批次进度",
            unit="batch",
            position=0,
            ncols=100,
            bar_format='{l_bar}{bar}| {n_fmt}/{total_fmt} batches'
        )
        
        article_progress = tqdm(
            total=total_to_process, 
            desc=f"📚 文章处理", 
            unit="篇", 
            position=1,
            ncols=100,
            bar_format='{l_bar}{bar}| {n_fmt}/{total_fmt} [{elapsed}<{remaining}, {rate_fmt}]'
        )
        
        # 分批处理（使用 history 的 retstart 和 retmax）
        processed_count = 0
        skipped_count = 0
        
        for batch_idx, start in enumerate(range(0, count, self.batch_size), 1):
            # 更新批次描述，显示跳过的文章数
            batch_progress.set_description(
                f"📦 批次 {batch_idx}/{batch_count} (已跳过: {skipped_count})"
            )
            
            # ============ 使用 WebEnv 和 QueryKey 而不是 ID 列表 ============
            handle_efetch = self.fetch_with_retry(
                Entrez.efetch,
                db="pubmed",
                rettype='medline',
                retmode="text",
                retstart=start,  # 从哪个位置开始
                retmax=self.batch_size,  # 获取多少条
                webenv=webenv,  # 使用 WebEnv
                query_key=query_key,  # 使用 QueryKey
                idtype="acc"
            )
            records_efetch = list(Medline.parse(handle_efetch))
            handle_efetch.close()
            
            # 过滤出需要处理的记录
            records_to_process = [
                r for r in records_efetch 
                if r.get('PMID') and r.get('PMID') not in existing_pmids
            ]
            
            # 统计跳过的文章数
            batch_skipped = len(records_efetch) - len(records_to_process)
            skipped_count += batch_skipped
            
            if not records_to_process:
                batch_progress.update(1)
                time.sleep(self.api_wait_time)
                continue
            
            # 批量获取引用信息
            batch_pmids = [record.get('PMID') for record in records_to_process]
            citation_data = self.fetch_citation_data_batch(batch_pmids)
            
            # 处理每篇文章
            for record_efetch in records_to_process:
                PMID = record_efetch.get('PMID', 'NA')
                
                # 获取引用信息
                linked, references = citation_data.get(PMID, ([], []))
                
                # 提取发布日期
                formatted_publication_date = self.extract_publication_date(record_efetch)
                
                # 创建记录
                record_dict = self.create_record_dict(
                    record_efetch, 
                    formatted_publication_date, 
                    linked, 
                    references
                )
                data.append(record_dict)
                
                # 更新统计信息和进度条
                self.stats["fetched_articles"] += 1
                processed_count += 1
                article_progress.update(1)
            
            # 更新批次进度
            batch_progress.update(1)
            
            # 定期保存结果
            if processed_count > 0:
                self.save_results(data, full_fname)
            
            # 保存统计信息
            self.save_stats()
            
            # 批次间休息
            if start + self.batch_size < count:
                time.sleep(self.api_wait_time)
        
        batch_progress.close()
        article_progress.close()
        
        # 最终保存
        self.save_results(data, full_fname)
        
        # 显示完成信息
        elapsed = (datetime.now() - self.stats["start_time"]).total_seconds() / 60
        total_processed = len(data)
        new_articles = len(data) - initial_data_count
        existing_articles = initial_data_count
        print(f"✅ 完成! 共处理 {total_processed} 篇文章 (新增: {new_articles}, 已有: {existing_articles})")
        print(f"⏱️  总用时: {elapsed:.2f} 分钟")
        print(f"💾 结果保存至: {full_fname}")
        
        self.log_message(f"完成! 共处理 {total_processed} 篇文章 (新增: {new_articles}, 已有: {existing_articles})")
    
    def fetch_citation_data_batch(self, pmid_list):
        """
        批量获取引用和参考文献信息
        
        参数:
        - pmid_list: PMID 列表
        
        返回值:
        - citation_dict: {PMID: (linked_list, references_list)} 字典
        """
        citation_dict = {}
        
        if not pmid_list:
            return citation_dict
        
        # 使用重试机制批量获取引用信息
        for attempt in range(self.max_retries):
            try:
                # 批量获取引用信息
                handle_elink = Entrez.elink(
                    db="pubmed", 
                    id=pmid_list,
                    linkname="pubmed_pubmed_citedin,pubmed_pubmed_refs",
                    retmode="xml", 
                    cmd="neighbor"
                )
                records_elink = Entrez.read(handle_elink)
                handle_elink.close()
                
                # 处理每个PMID的结果
                for i, record in enumerate(records_elink):
                    pmid = pmid_list[i] if i < len(pmid_list) else None
                    if not pmid:
                        continue
                        
                    linked = []
                    references = []
                    
                    if "LinkSetDb" in record:
                        for linkset in record["LinkSetDb"]:
                            if linkset["LinkName"] == "pubmed_pubmed_citedin" and "Link" in linkset:
                                linked.extend(link["Id"] for link in linkset["Link"] if link.get("Id"))
                            elif linkset["LinkName"] == "pubmed_pubmed_refs" and "Link" in linkset:
                                references.extend(link["Id"] for link in linkset["Link"] if link.get("Id"))
                    
                    citation_dict[pmid] = (linked, references)
                
                break
                
            except HTTPError as e:
                if e.code in [429, 500, 502, 503, 504]:
                    wait_time = self.retry_wait_time * (attempt + 1)
                    self.log_message(f"批量获取引用信息HTTP错误 {e.code}，等待 {wait_time} 秒后重试 (尝试 {attempt + 1}/{self.max_retries})...", "WARNING")
                    self.stats["retries"] += 1
                    time.sleep(wait_time)
                    continue
                else:
                    self.log_message(f"批量获取引用信息HTTP错误: {e}", "ERROR")
                    break
            except (ValueError, RuntimeError) as e:
                wait_time = self.retry_wait_time * (attempt + 1)
                self.log_message(f"批量 elink 解析失败，错误信息：{e}，{wait_time}s 后重试 (尝试 {attempt + 1}/{self.max_retries})", "WARNING")
                self.stats["retries"] += 1
                time.sleep(wait_time)
                continue
            except Exception as e:
                error_msg = str(e).lower()
                if any(keyword in error_msg for keyword in ['eof', 'connection', 'closed', 'timeout', 'read failed']):
                    wait_time = self.retry_wait_time * (attempt + 1)
                    self.log_message(f"批量获取引用信息网络错误，等待 {wait_time} 秒后重试 (尝试 {attempt + 1}/{self.max_retries}): {e}", "WARNING")
                    self.stats["retries"] += 1
                    time.sleep(wait_time)
                    if attempt < self.max_retries - 1:
                        continue
                else:
                    self.log_message(f"批量获取引用信息失败: {e}", "WARNING")
                    if attempt < self.max_retries - 1:
                        self.stats["retries"] += 1
                        time.sleep(self.retry_wait_time)
                        continue
                break
        
        return citation_dict
    
    def create_record_dict(self, record_efetch, publication_date, linked, references):
        """
        创建记录字典
        
        参数:
        - record_efetch: 文章记录
        - publication_date: 正式发表日期
        - linked: 引用 PMID 列表
        - references: 参考文献 PMID 列表
        
        返回值:
        - record_dict: 记录字典
        """
        return {
            'Title': record_efetch.get('TI', 'NA'),
            'Status': record_efetch.get('STAT', 'NA'),
            'Last Revision Date': record_efetch.get('LR', 'NA'),
            'ISSN': record_efetch.get('IS', 'NA'),
            'Type': record_efetch.get('PT', 'NA'),
            'Year of Publication': record_efetch.get('DP', 'NA').split(' ')[0] if 'DP' in record_efetch else 'NA',
            'Date of Electronic Publication': record_efetch.get('DEP', 'NA'),
            'Publication Date': publication_date,
            'Place of Publication': record_efetch.get('PL', 'NA'),
            'F_Author': record_efetch.get('FAU', 'NA'),
            'Author': record_efetch.get('AU', 'NA'),
            'Affiliation': record_efetch.get('AD', 'NA'),
            'Abstract': record_efetch.get('AB', 'NA'),
            'Language': record_efetch.get('LA', 'NA'),
            'Keywords': record_efetch.get('OT', 'NA'),
            'PMID': record_efetch.get('PMID', 'NA'),
            'Medline Volume': record_efetch.get('VI', 'NA'),
            'Medline Issue': record_efetch.get('IP', 'NA'),
            'Medline Pagination': record_efetch.get('PG', 'NA'),
            'DOI': record_efetch.get('LID', 'NA').split(' ')[0] if 'LID' in record_efetch else 'NA',
            'PMC': record_efetch.get('PMC', 'NA'),
            'Processing History': record_efetch.get('PHST', 'NA'),
            'Publication Status': record_efetch.get('PST', 'NA'),
            'Journal Title Abbreviation': record_efetch.get('TA', 'NA'),
            'Journal Title': record_efetch.get('JT', 'NA'),
            'Journal ID': record_efetch.get('JID', 'NA'),
            'Source': record_efetch.get('SO', 'NA'),
            'Grant List': record_efetch.get('GR', 'NA'),
            'cited': len(linked) if linked else 0,
            'cited_by': linked,
            'References': len(references) if references else 0,
            'References_PMID': references,
        }
    
    def check_existing_data(self, fname):
        """
        检查是否有现有数据（断点续传）
        
        参数:
        - fname: 文件名
        
        返回值:
        - existing_pmids: 已处理的 PMID 集合
        - existing_data: 已处理的数据
        """
        try:
            if os.path.exists(fname) and os.path.getsize(fname) > 0:
                print(f"📁 检测到现有数据文件: {fname}")
                existing_df = pd.read_csv(fname, keep_default_na=False, na_values=[''])
                print(f"📊 已有 {len(existing_df)} 篇文章，将进行断点续传")
                valid_pmids = existing_df['PMID'].dropna().astype(str)
                valid_pmids = [pmid for pmid in valid_pmids if pmid.strip() and pmid != 'nan']
                return set(valid_pmids), existing_df.to_dict('records')
            else:
                return set(), []
        except Exception as e:
            self.log_message(f"读取现有数据时出错: {e}", "ERROR")
            return set(), []
    
    def save_results(self, data, fname):
        """
        保存结果到 CSV 文件
        
        参数:
        - data: 数据列表
        - fname: 文件名
        """
        try:
            dir_path = os.path.dirname(os.path.abspath(fname))
            if dir_path:
                os.makedirs(dir_path, exist_ok=True)
            
            df = pd.DataFrame(data)
            df = df.fillna('NA')
            df.to_csv(fname, index=False, na_rep='NA')
            
            if self.overwrite_backup:
                backup_fname = f"{os.path.splitext(fname)[0]}_backup.csv"
            else:
                backup_fname = f"{os.path.splitext(fname)[0]}_backup_{datetime.now().strftime('%Y%m%d%H%M%S')}.csv"
            
            df.to_csv(backup_fname, index=False, na_rep='NA')
            
        except Exception as e:
            self.log_message(f"保存数据时出错: {e}", "ERROR")
    
    def save_stats(self):
        """保存统计信息"""
        self.stats["elapsed_minutes"] = (datetime.now() - self.stats["start_time"]).total_seconds() / 60
        
        stats_file = os.path.join(self.log_dir, "stats.json")
        with open(stats_file, "w") as f:
            json.dump(self.stats, f, indent=4, default=str)


def load_config(config_file):
    """
    加载配置文件
    
    参数:
    - config_file: 配置文件路径
    
    返回值:
    - config: 配置字典
    """
    if not os.path.exists(config_file):
        raise FileNotFoundError(f"配置文件不存在: {config_file}")
    
    with open(config_file, 'r', encoding='utf-8') as f:
        config = json.load(f)
    
    if 'search_tasks' not in config:
        raise ValueError("配置文件中缺少 'search_tasks' 配置项")
    
    if not config['search_tasks']:
        raise ValueError("配置文件中 'search_tasks' 为空")
    
    default_config = {
        'email': None,
        'api_key': None,
        'batch_size': 50,
        'retry_wait_time': 5,
        'max_retries': 5,
        'task_wait_time': 5,
        'api_wait_time': None,
        'overwrite_backup': True,
        'output_dir': './results',
        'log_dir': './logs'
    }
    
    for key, value in default_config.items():
        if key not in config:
            config[key] = value
    
    return config


def create_example_config():
    """创建示例配置文件"""
    example_config = {
        "email": "your.email@example.com",
        "api_key": "your_ncbi_api_key_here",
        "batch_size": 50,
        "retry_wait_time": 5,
        "max_retries": 5,
        "task_wait_time": 5,
        "api_wait_time": None,
        "overwrite_backup": True,
        "output_dir": "./results",
        "log_dir": "./logs",
        "search_tasks": [
            {
                "name": "结直肠癌相关的生物标志物研究",
                "term": "(biomarker[ti] OR marker[ti] OR diagnosis[ti] OR diagnostic[ti] OR prognosis[ti] OR prognostic[ti] OR indicat*[ti] OR predict*[ti] OR forecast*[ti] OR anticipate*[ti] OR target*[ti]) AND (colorectal[ti] OR colon[ti] OR rectal[ti] OR rectum[ti]) AND (tumor[ti] OR neoplasm[ti] OR cancer[ti] OR carcinoma[ti] OR malignancy[ti]) AND (\"2023/08/01\"[Date - Publication] : \"2025/08/31\"[Date - Publication])",
                "output_file": "biomarker_colorectal_cancer_2023_2025.csv"
            }
        ]
    }
    
    with open('pubmed_config.json', 'w', encoding='utf-8') as f:
        json.dump(example_config, f, indent=4, ensure_ascii=False)
    
    print("✅ 示例配置文件已创建: pubmed_config.json")
    print("📝 请根据需要修改配置文件，然后使用 --config pubmed_config.json 运行程序")


def parse_arguments():
    """解析命令行参数"""
    parser = argparse.ArgumentParser(description='PubMed 文献基础信息提取工具 (优化版 - 使用 History)')
    parser.add_argument('--config', type=str, help='JSON配置文件路径')
    parser.add_argument('--create-example', action='store_true', 
                      help='创建示例配置文件 (pubmed_config.json)')
    
    return parser.parse_args()


if __name__ == "__main__":
    try:
        # 解析命令行参数
        args = parse_arguments()
        
        # 如果用户请求创建示例配置文件
        if args.create_example:
            create_example_config()
            sys.exit(0)
        
        # 检查是否提供了配置文件
        if not args.config:
            print("❌ 错误: 必须指定配置文件")
            print("💡 使用 --create-example 创建示例配置文件")
            print("💡 或使用 --config <配置文件路径> 指定配置文件")
            sys.exit(1)
        
        # 加载配置
        print(f"📋 加载配置文件: {args.config}")
        config = load_config(args.config)
        
        # 显示配置信息
        email_status = config['email'] if config['email'] else "未设置 (可选，但NCBI建议提供)"
        api_key_status = "已设置 (每秒最多10个查询)" if config.get('api_key') else "未设置 (每秒最多3个查询)"
        
        print(f"📧 邮箱: {email_status}")
        print(f"🔑 API密钥: {api_key_status}")
        print(f"📁 输出目录: {config['output_dir']}")
        print(f"📄 日志目录: {config['log_dir']}")
        print(f"📦 批处理大小: {config['batch_size']}")
        print(f"📋 搜索任务数量: {len(config['search_tasks'])}")
        print(f"🚀 使用 NCBI History 功能进行优化")
        print("=" * 80)
        
        # 初始化PubMed检索工具
        fetcher = PubMedFetcher(config)
        
        # 创建总体进度条
        search_tasks = config['search_tasks']
        task_progress = tqdm(total=len(search_tasks), desc="🎯 总体进度", unit="task", position=0)
        
        # 处理每个搜索任务
        for i, task in enumerate(search_tasks, 1):
            task_name = task.get('name', f'任务 {i}')
            search_term = task['term']
            output_file = task['output_file']
            
            print(f"\n🎯 任务 {i}/{len(search_tasks)}: {task_name}")
            print(f"🔍 检索词: {search_term}")
            print(f"📁 输出文件: {output_file}")
            print("-" * 60)
            
            # 执行搜索
            fetcher.fetch_pubmed_data(search_term, output_file)
            
            task_progress.update(1)
            
            # 任务间休息
            if i < len(search_tasks):
                wait_time = config['task_wait_time']
                print(f"\n⏸️ 任务完成，{wait_time} 秒后继续下一个任务...")
                time.sleep(wait_time)
        
        task_progress.close()
        
        print(f"\n🎉 所有 {len(search_tasks)} 个任务已完成！")
        print(f"📊 结果保存在: {config['output_dir']}")
        print(f"📄 日志保存在: {config['log_dir']}")
    
    except KeyboardInterrupt:
        print("\n⛔ 用户中断操作")
        sys.exit(1)
    except Exception as e:
        print(f"\n💥 程序执行出错: {e}")
        import traceback
        traceback.print_exc()
        sys.exit(1)