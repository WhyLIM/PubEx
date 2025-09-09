"""
PubMed文献数据爬取工具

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

try:
    from tqdm import tqdm
except ImportError:
    print("警告: 未安装tqdm库，进度条功能不可用。可运行 'pip install tqdm' 来安装。")
    tqdm = None

class ProgressBar:
    """简单的进度条类，用于在没有tqdm的情况下显示进度"""
    def __init__(self, total, desc="Progress", width=50):
        self.total = total
        self.current = 0
        self.desc = desc
        self.width = width
        self.start_time = time.time()
    
    def update(self, n=1):
        self.current += n
        self._display()
    
    def _display(self):
        if self.total == 0:
            return
        
        progress = self.current / self.total
        filled = int(self.width * progress)
        bar = '█' * filled + '░' * (self.width - filled)
        
        elapsed = time.time() - self.start_time
        rate = self.current / elapsed if elapsed > 0 else 0
        eta = (self.total - self.current) / rate if rate > 0 else 0
        
        print(f"\r{self.desc}: {bar} {self.current}/{self.total} ({progress:.1%}) "
              f"[{elapsed:.0f}s<{eta:.0f}s, {rate:.2f}it/s]", end="", flush=True)
        
        if self.current >= self.total:
            print()  # 完成时换行
    
    def close(self):
        pass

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
        # 有api_key时每秒最多10个查询(0.1秒间隔)，否则每秒最多3个查询(0.33秒间隔)
        cfg_wait = config.get('api_wait_time', None)
        if cfg_wait is None:
            # 有 api_key 默认 0.1s；无 api_key 默认 0.33s
            self.api_wait_time = 0.1 if self.api_key else 0.33
        else:
            # 允许用户自定义为字符串/数值，统一转成 float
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
        # self.date_pattern = re.compile(r'\b\d{4} \b(?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)\b \d{1,2}')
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
    
    def create_progress_bar(self, total, desc="Processing"):
        """创建进度条"""
        if tqdm is not None:
            return tqdm(total=total, desc=desc, unit="articles", ncols=100,
                       bar_format='{l_bar}{bar}| {n_fmt}/{total_fmt} [{elapsed}<{remaining}, {rate_fmt}]')
        else:
            return ProgressBar(total=total, desc=desc)
    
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
                    wait_time = self.retry_wait_time * (attempt + 1)  # 线性增加等待时间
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
        # 优先使用DP(Date of Publication)字段
        if 'DP' in record:
            match = self.date_pattern.search(record['DP'])
            if match:
                return match.group()
        
        # 备选使用SO字段
        if 'SO' in record:
            match = self.date_pattern.search(record['SO'])
            if match:
                return match.group()
        
        return 'NA'
    
    def fetch_pubmed_data(self, term, fname):
        """
        从 PubMed 获取文献信息并保存到 CSV 文件
        
        参数:
        - term: 检索词
        - fname: 保存文件名
        """
        # 构建完整的文件路径
        full_fname = os.path.join(self.output_dir, fname)
        
        self.log_message(f"开始检索: {term}")
        self.log_message(f"输出文件: {full_fname}")
        
        # 检查是否有现有数据(断点续传)
        existing_pmids, data = self.check_existing_data(full_fname)
        
        # 获取符合条件的文章总数
        print("📊 正在查询文章总数...")
        handle_esearch = self.fetch_with_retry(Entrez.esearch, db="pubmed", term=term, retmax=0)
        record_esearch = Entrez.read(handle_esearch)
        handle_esearch.close()
        
        retmax = int(record_esearch.get("Count", 0) or 0)
        self.stats["total_articles"] = retmax
        self.log_message(f"找到符合条件的文章总数: {retmax}")
        
        if retmax == 0:
            print("❌ 没有找到符合条件的文章")
            return
        
        time.sleep(2)  # 减轻API负担
        
        # 获取PMID列表
        print("🔍 正在获取文章ID列表...")
        pmid_progress = self.create_progress_bar(1, "获取PMID")
        
        pmid_list = []
        if retmax < 10000:
            # 如果文章数量小于10000，一次性获取
            handle_esearch = self.fetch_with_retry(Entrez.esearch, db="pubmed", term=term, retmax=retmax)
            record_esearch = Entrez.read(handle_esearch)
            handle_esearch.close()
            pmid_list = record_esearch["IdList"]
        else:
            # 如果文章数量太多，按年份分批获取
            self.log_message(f"文章数量超过 9999，按年份分批获取")
            start_year = 2004
            end_year = datetime.now().year
            year_progress = self.create_progress_bar(end_year - start_year + 1, "按年份获取")
            
            for year in range(start_year, end_year + 1):
                subterm = term + f' AND (("{year}"[Date - Publication] : "{year}"[Date - Publication]))'
                handle_esearch = self.fetch_with_retry(Entrez.esearch, db="pubmed", term=subterm, retmax=0)
                record_esearch = Entrez.read(handle_esearch)
                handle_esearch.close()
                year_count = int(record_esearch.get("Count", 0) or 0)
                
                if year_count > 0:
                    handle_esearch = self.fetch_with_retry(Entrez.esearch, db="pubmed", term=subterm, retmax=year_count)
                    record_esearch = Entrez.read(handle_esearch)
                    handle_esearch.close()
                    pmid_list += record_esearch["IdList"]
                
                year_progress.update(1)
                time.sleep(2)  # 减轻API负担
            
            year_progress.close()
            # 去重并排序，过滤掉无效的PMID
            pmid_list = [pmid for pmid in set(pmid_list) if pmid and str(pmid).strip()]
            # 只保留数字字符串，避免转换错误
            pmid_list = [pmid for pmid in pmid_list if str(pmid).strip().isdigit()]
            pmid_list = sorted(pmid_list, key=lambda x: int(x), reverse=True)
        
        pmid_progress.update(1)
        pmid_progress.close()
        
        # 过滤已处理的PMID
        pmid_list = [pmid for pmid in pmid_list if pmid not in existing_pmids]
        self.log_message(f"总共需要处理的文章数: {len(pmid_list)}")
        self.log_message(f"已有处理过的文章数: {len(existing_pmids)}")
        
        if len(pmid_list) == 0:
            print("✅ 所有文章都已处理完成")
            return
        
        # 创建主进度条
        total_to_process = len(pmid_list)
        main_progress = self.create_progress_bar(total_to_process, f"📚 处理文章")
        
        # 分批处理文章
        batch_count = (len(pmid_list) - 1) // self.batch_size + 1
        
        for i in range(0, len(pmid_list), self.batch_size):
            batch_pmids = pmid_list[i:i + self.batch_size]
            batch_num = i // self.batch_size + 1
            
            # 获取文章详情
            handle_efetch = self.fetch_with_retry(Entrez.efetch, db="pubmed", id=batch_pmids, rettype='medline', retmode="text")
            records_efetch = list(Medline.parse(handle_efetch))
            handle_efetch.close()
            
            # 批量获取引用信息
            batch_pmids_valid = [record.get('PMID', 'NA') for record in records_efetch if record.get('PMID', 'NA') != 'NA']
            citation_data = self.fetch_citation_data_batch(batch_pmids_valid)
            
            # 处理每篇文章
            for record_efetch in records_efetch:
                PMID = record_efetch.get('PMID', 'NA')
                
                # 获取引用信息（从批量结果中获取）
                linked, references = citation_data.get(PMID, ([], []))
                
                # 提取发布日期
                formatted_publication_date = self.extract_publication_date(record_efetch)
                
                # 创建记录
                record_dict = self.create_record_dict(record_efetch, formatted_publication_date, linked, references)
                data.append(record_dict)
                
                # 更新统计信息和进度条
                self.stats["fetched_articles"] += 1
                main_progress.update(1)
            
            # 定期保存结果
            self.save_results(data, full_fname)
            
            # 保存统计信息
            self.save_stats()
            
            # 批次间休息
            if i + self.batch_size < len(pmid_list):
                time.sleep(self.api_wait_time)  # 减轻API负担
        
        main_progress.close()
        
        # 最终保存
        self.save_results(data, full_fname)
        
        # 显示完成信息
        elapsed = (datetime.now() - self.stats["start_time"]).total_seconds() / 60
        total_processed = len(data) + len(existing_pmids)
        print(f"✅ 完成! 共处理 {total_processed} 篇文章 (新增: {len(data)}, 已有: {len(existing_pmids)})")
        print(f"⏱️  总用时: {elapsed:.2f} 分钟")
        print(f"💾 结果保存至: {full_fname}")
        
        self.log_message(f"完成! 共处理 {total_processed} 篇文章")
    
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
        
        try:
            # 批量获取引用信息
            handle_elink = self.fetch_with_retry(Entrez.elink, db="pubmed", id=pmid_list, linkname="pubmed_pubmed_citedin,pubmed_pubmed_refs")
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
                
        except Exception as e:
            self.log_message(f"批量获取引用信息失败: {e}", "WARNING")
            # 如果批量获取失败，回退到单个获取
            for pmid in pmid_list:
                citation_dict[pmid] = self.fetch_citation_data(pmid)
        
        return citation_dict
    
    def fetch_citation_data(self, PMID):
        """
        获取单个文章的引用和参考文献信息（备用方法）
        
        参数:
        - PMID: PubMed 标识符
        
        返回值:
        - linked: 引用 PMID 列表
        - references: 参考文献 PMID 列表
        """
        linked = []
        references = []
        
        try:
            handle_elink = self.fetch_with_retry(Entrez.elink, db="pubmed", id=PMID, linkname="pubmed_pubmed_citedin,pubmed_pubmed_refs")
            record_elink = Entrez.read(handle_elink)
            handle_elink.close()
            
            if record_elink and "LinkSetDb" in record_elink[0]:
                for linkset in record_elink[0]["LinkSetDb"]:
                    if linkset["LinkName"] == "pubmed_pubmed_citedin" and "Link" in linkset:
                        linked.extend(link["Id"] for link in linkset["Link"] if link.get("Id"))
                    elif linkset["LinkName"] == "pubmed_pubmed_refs" and "Link" in linkset:
                        references.extend(link["Id"] for link in linkset["Link"] if link.get("Id"))
        except Exception as e:
            self.log_message(f"获取引用信息失败 PMID {PMID}: {e}", "WARNING")
        
        return linked, references
    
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
                existing_df = pd.read_csv(fname)
                print(f"📊 已有 {len(existing_df)} 篇文章，将进行断点续传")
                # 过滤掉无效的PMID值（NaN, None, 空字符串等）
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
            # 创建目录(如果不存在)
            dir_path = os.path.dirname(os.path.abspath(fname))
            if dir_path:
                os.makedirs(dir_path, exist_ok=True)
            
            # 保存数据
            df = pd.DataFrame(data)
            df.to_csv(fname, index=False)
            
            # 创建备份
            if self.overwrite_backup:
                backup_fname = f"{os.path.splitext(fname)[0]}_backup.csv"
            else:
                backup_fname = f"{os.path.splitext(fname)[0]}_backup_{datetime.now().strftime('%Y%m%d%H%M%S')}.csv"
            
            df.to_csv(backup_fname, index=False)
            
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
    
    # 验证必要的配置项
    if 'search_tasks' not in config:
        raise ValueError("配置文件中缺少 'search_tasks' 配置项")
    
    if not config['search_tasks']:
        raise ValueError("配置文件中 'search_tasks' 为空")
    
    # 设置默认值
    default_config = {
        'email': None,  # 邮箱不是强制性的，但NCBI建议提供以便出现问题时联系
        'api_key': None,  # API密钥，使用时每秒最多10个查询，否则每秒最多3个查询
        'batch_size': 50,
        'retry_wait_time': 5,
        'max_retries': 5,
        'task_wait_time': 5,
        'api_wait_time': None,  # 将根据是否有api_key自动设置
        'overwrite_backup': True,
        'output_dir': './results',
        'log_dir': './logs'
    }
    
    # 合并默认配置
    for key, value in default_config.items():
        if key not in config:
            config[key] = value
    
    return config


def create_example_config():
    """创建示例配置文件"""
    example_config = {
        "email": "your.email@example.com",  # 可选，但NCBI建议提供以便出现问题时联系
        "api_key": "your_ncbi_api_key_here",  # 可选，使用API密钥每秒最多10个查询，否则每秒最多3个查询
        "batch_size": 50,
        "retry_wait_time": 5,
        "max_retries": 5,
        "task_wait_time": 5,
        "api_wait_time": None,  # 自动根据是否有api_key设置：有api_key时0.1秒，无api_key时0.33秒
        "overwrite_backup": True,
        "output_dir": "./results",
        "log_dir": "./logs",
        "search_tasks": [
            {
                "name": "结直肠癌相关的生物标志物研究",
                "term": "(biomarker[ti] OR marker[ti] OR diagnosis[ti] OR diagnostic[ti] OR prognosis[ti] OR prognostic[ti] OR indicat*[ti] OR predict*[ti] OR forecast*[ti] OR anticipate*[ti] OR target*[ti]) AND (colorectal[ti] OR colon[ti] OR rectal[ti] OR rectum[ti]) AND (tumor[ti] OR neoplasm[ti] OR cancer[ti] OR carcinoma[ti] OR malignancy[ti]) AND (\"2023/08/01\"[Date - Publication] : \"2025/08/31\"[Date - Publication])",
                "output_file": "biomarker_colorectal_cancer_2023_2025.csv"
            },
            {
                "name": "放射性肠道毒性研究",
                "term": "(toxicities[ti] OR injury[ti] OR damage[ti] OR toxicity[ti] OR enteritis[ti]) AND (radiation[ti] OR radio*[ti]) AND (colorectal[ti] OR colon[ti] OR rectal[ti] OR rectum[ti] OR bowel[ti] OR intestine[ti] OR gastrointestinal[ti] OR intestinal[ti]) AND (\"2023/08/01\"[Date - Publication] : \"2025/08/31\"[Date - Publication])",
                "output_file": "radiation_toxicity_bowel_2023_2025.csv"
            }
        ]
    }
    
    with open('pubmed_config.json', 'w', encoding='utf-8') as f:
        json.dump(example_config, f, indent=4, ensure_ascii=False)
    
    print("✅ 示例配置文件已创建: pubmed_config.json")
    print("📝 请根据需要修改配置文件，然后使用 --config pubmed_config.json 运行程序")


def parse_arguments():
    """解析命令行参数"""
    parser = argparse.ArgumentParser(description='PubMed 文献基础信息提取工具')
    parser.add_argument('--config', type=str, help='JSON配置文件路径')
    parser.add_argument('--create-example', action='store_true', 
                      help='创建示例配置文件 (pubmed_config.json)')
    
    return parser.parse_args()


if __name__ == "__main__":
    try:
        # 检查是否安装了tqdm
        if tqdm is None:
            print("💡 提示: 安装 tqdm 库可获得更好的进度条体验: pip install tqdm")
            print()
        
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
        print("=" * 80)
        
        # 初始化PubMed检索工具
        fetcher = PubMedFetcher(config)
        
        # 创建总体进度条
        search_tasks = config['search_tasks']
        if tqdm is not None:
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
            
            if tqdm is not None:
                task_progress.update(1)
            
            # 任务间休息
            if i < len(search_tasks):
                wait_time = config['task_wait_time']
                print(f"⏸️  任务完成，{wait_time} 秒后继续下一个任务...")
                time.sleep(wait_time)
        
        if tqdm is not None:
            task_progress.close()
        
        print(f"\n🎉 所有 {len(search_tasks)} 个任务已完成！")
        print(f"📊 结果保存在: {config['output_dir']}")
        print(f"📄 日志保存在: {config['log_dir']}")
    
    except KeyboardInterrupt:
        print("\n⛔ 用户中断操作")
        sys.exit(1)
    except Exception as e:
        print(f"\n💥 程序执行出错: {e}")
        sys.exit(1)