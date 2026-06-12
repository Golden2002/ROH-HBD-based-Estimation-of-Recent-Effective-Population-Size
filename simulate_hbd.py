#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
模拟 ROH/HBD 片段，用于 Figure 7 对比分析（最终改进版）。

主要改进：
1. 染色体长度增大至 250 Mb（≈250 cM），更接近真实人类染色体。
2. 支持多个 TMRCA 阈值（20/50/100 代），分别输出结果。
3. 单次树序列模拟后对多个阈值进行后处理，效率高。
4. 输出 95% 置信区间和个体级别数据。
5. 固定个体数和重复次数，Ne 为唯一自变量。
6. 固定最小片段长度过滤（2 cM）。
7. 新增：支持模拟人类22条常染色体全长，或仅模拟指定染色体（便于试运行）。

输出文件（每个阈值一组）：
- roh_binned_fig7_t{threshold}.csv ：每个 Ne 在每个长度 bin 的平均每个体片段数及 SEM、95% CI
- roh_summary_t{threshold}.csv ：每个 Ne 的平均总片段数、平均片段长度及标准差
- roh_individuals_t{threshold}.csv ：每个个体在每个重复中的总片段数和平均片段长度

所有输出可直接供 R 脚本绘图。
"""

import msprime
import numpy as np
import pandas as pd
import os

# ============================================================
# 用户可配置参数区
# ============================================================

# 待模拟的有效种群大小列表
Ne_list = [100, 150, 200, 300, 500, 800, 1200, 1800] # , 5000, 10000

# 每个 Ne 重复模拟的次数（建议 ≥20 以稳定方差估计）
N_REPLICATES = 1

# 每个重复使用的个体数（固定，保证 Ne 是唯一变量）
N_INDIV = 50

# ---- 染色体模拟模式 ----
# 可选模式：
#   'single'   : 使用单条染色体（长度由 L 指定），便于调试
#   'autosomes': 使用真实人类 22 条常染色体（长度来自遗传图谱，单位 cM）
SIMULATION_MODE = 'autosomes'  # 'single' 或 'autosomes'

# 当 SIMULATION_MODE = 'single' 时使用的单条染色体长度 (bp)
L = 5e8   # 500 Mb ≈ 500 cM（如需模拟近似 1 号染色体可设为 2.5e8）

# 当 SIMULATION_MODE = 'autosomes' 时，需要模拟的染色体列表
# 若设为 None，则自动使用全部 22 条常染色体
# 若只测试某几条，可写为例如 ['1', '2'] 或 ['1']
AUTOSOME_LIST = ['1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18', '19', '20', '21', '22']

# 人类 22 条常染色体的遗传长度 (cM) —— 基于常用遗传图谱
HUMAN_AUTOSOMES_CM = {
    '1': 286.27, '2': 268.63, '3': 223.36, '4': 214.92,
    '5': 201.08, '6': 192.08, '7': 187.22, '8': 169.91,
    '9': 168.91, '10': 179.18, '11': 157.95, '12': 150.35,
    '13': 149.21, '14': 141.82, '15': 133.27, '16': 121.86,
    '17': 118.81, '18': 109.24, '19': 97.13, '20': 98.97,
    '21': 74.54, '22': 62.89
}
# -----------------------------------------------------------

# 重组率 (Morgan/bp)，默认 1e-8 对应 1 cM/Mb
R = 1e-8

# ROH 判定阈值列表（共同祖先时间，单位：世代）
# 可根据研究目的调整，例如比较近期（20）、中等（50）和较远（100）的共祖
TMRCA_THRESHOLDS = [25]

# 最小片段长度 (cM)，小于该值的片段不纳入统计
MIN_LENGTH_CM = 2.0

# 随机种子（保证可重复性）
SEED = 42

# 输出目录
OUTDIR = "msprime_roh_output"

# ROH 长度区间划分（cM），用于 Figure 7 的 bin
BINS = [
    (2, 4), (4, 6), (6, 8), (8, 10),
    (10, 12), (12, 14), (14, 16), (16, 18),
    (18, np.inf)
]
BIN_LABELS = [
    "2-4 cM", "4-6 cM", "6-8 cM", "8-10 cM",
    "10-12 cM", "12-14 cM", "14-16 cM", "16-18 cM", "18+ cM"
]

# ============================================================
# 以下为核心函数，通常无需修改
# ============================================================

def assign_bin(length_cm):
    """根据片段长度 (cM) 返回对应的 bin 标签"""
    for (a, b), label in zip(BINS, BIN_LABELS):
        if a <= length_cm < b:
            return label
    return None


def get_length_cm(bp):
    """将物理距离 (bp) 转换为遗传距离 (cM)"""
    return bp * R * 100.0


class Logger:
    """简单的日志记录器，同时输出到控制台和文件"""
    def __init__(self, logpath):
        self.logpath = logpath
        self.file = None

    def __enter__(self):
        self.file = open(self.logpath, 'w')
        return self

    def __exit__(self, *args):
        if self.file:
            self.file.close()

    def log(self, msg):
        print(msg)
        if self.file:
            self.file.write(msg + '\n')
            self.file.flush()


def extract_individual_tmrca_intervals(ts, n_indiv):
    """
    从树序列中提取每个个体的 (start, end, tmrca) 信息。
    返回一个列表，长度为 n_indiv，每个元素是该个体所有树区间的列表，
    每个区间表示为 (left, right, tmrca)。
    """
    ind_intervals = []
    for ind in range(n_indiv):
        h1 = 2 * ind
        h2 = 2 * ind + 1
        intervals = []
        for tree in ts.trees():
            left, right = tree.interval
            tmrca = tree.time(tree.mrca(h1, h2))
            intervals.append((left, right, tmrca))
        ind_intervals.append(intervals)
    return ind_intervals


def get_roh_from_intervals(intervals, threshold, chrom_length_bp):
    """
    根据个体树区间列表和 TMRCA 阈值，拼接 ROH 区间。
    返回 ROH 区间列表 [(start, end), ...]，单位为 bp。
    """
    rohs = []
    start = None
    last_right = None
    for left, right, tmrca in intervals:
        is_roh = tmrca < threshold
        if is_roh:
            if start is None:
                start = left
            last_right = right
        else:
            if start is not None:
                rohs.append((start, last_right))
                start = None
    if start is not None:
        rohs.append((start, chrom_length_bp))
    return rohs


def run_simulation():
    """主控函数：模拟所有 Ne，对所有阈值进行后处理并输出结果"""
    os.makedirs(OUTDIR, exist_ok=True)
    log_path = os.path.join(OUTDIR, "simulation.log")

    # ----- 准备染色体列表 -----
    if SIMULATION_MODE == 'single':
        chrom_configs = [('test', L)]   # (名称, 长度/bp)
    elif SIMULATION_MODE == 'autosomes':
        if AUTOSOME_LIST is None:
            autosomes_to_sim = list(HUMAN_AUTOSOMES_CM.keys())
        else:
            autosomes_to_sim = AUTOSOME_LIST
        # 每条染色体的物理长度 (bp) = 遗传长度 (cM) * 1e6 (因为 1 cM ≈ 1 Mb)
        chrom_configs = [(chr_name, HUMAN_AUTOSOMES_CM[chr_name] * 1_000_000) # 用整数？* 1e6
                         for chr_name in autosomes_to_sim]
    else:
        raise ValueError("SIMULATION_MODE 必须为 'single' 或 'autosomes'")

    total_genetic_length_cm = sum(get_length_cm(bp) for _, bp in chrom_configs)

    with Logger(log_path) as logger:
        logger.log("===== 最终改进版 ROH 模拟 =====")
        logger.log(f"Ne 列表: {Ne_list}")
        logger.log(f"每个 Ne 重复次数: {N_REPLICATES}")
        logger.log(f"每个重复个体数: {N_INDIV}")
        logger.log(f"模拟模式: {SIMULATION_MODE}")
        logger.log(f"染色体配置: {[name for name, _ in chrom_configs]}")
        logger.log(f"总遗传长度: {total_genetic_length_cm:.1f} cM")
        logger.log(f"重组率: {R} /bp")
        logger.log(f"TMRCA 阈值: {TMRCA_THRESHOLDS} 代")
        logger.log(f"最小片段长度: {MIN_LENGTH_CM} cM")
        logger.log("================================")

        # 为每个阈值准备结果容器
        for threshold in TMRCA_THRESHOLDS:
            logger.log(f"\n----- 处理阈值 TMRCA < {threshold} 代 -----")

            # 用于汇总该阈值下的所有数据
            fig7_rows = []
            summary_rows = []
            indiv_rows = []

            for ne in Ne_list:
                logger.log(f"  模拟 Ne={ne} ...")

                # 每个重复的统计量收集
                rep_bin_means = {label: [] for label in BIN_LABELS}
                rep_total_hbd = []
                rep_mean_length = []

                for rep in range(N_REPLICATES):
                    # ---------- 全基因组（或多染色体）ROH 片段收集 ----------
                    # ind_all_segments[ind] 存放该个体在所有染色体上的片段长度(cM)列表
                    ind_all_segments = [[] for _ in range(N_INDIV)]

                    for chrom_name, chrom_len_bp in chrom_configs:
                        # 1. 模拟该染色体的树序列
                        ts = msprime.sim_ancestry(
                            samples=N_INDIV * 2,
                            population_size=ne,
                            sequence_length=int(chrom_len_bp),
                            recombination_rate=R,
                            random_seed=SEED + ne * 100 + rep + hash(chrom_name) % 10000
                            # 使用染色体名生成微小偏移，避免不同染色体种子完全相同
                        )

                        # 2. 提取该染色体上每个个体的 TMRCA 区间
                        ind_intervals = extract_individual_tmrca_intervals(ts, N_INDIV)

                        # 3. 对每个个体，计算 ROH 片段并追加到全基因组列表
                        for ind in range(N_INDIV):
                            intervals = ind_intervals[ind]
                            roh_bp = get_roh_from_intervals(intervals, threshold, chrom_len_bp)
                            for (a, b) in roh_bp:
                                len_cm = get_length_cm(b - a)
                                if len_cm >= MIN_LENGTH_CM:
                                    ind_all_segments[ind].append(len_cm)

                    # ---------- 汇总本重复的统计量 ----------
                    # 每个个体的 bin 计数
                    bin_counts_per_ind = []
                    # 每个个体的片段长度列表（已是 cM）
                    seg_lengths_per_ind = ind_all_segments  # 直接使用

                    for segs in ind_all_segments:
                        bin_counter = {label: 0 for label in BIN_LABELS}
                        for l in segs:
                            bl = assign_bin(l)
                            if bl:
                                bin_counter[bl] += 1
                        bin_counts_per_ind.append(bin_counter)

                    # 每个 bin 的平均每个体片段数
                    for label in BIN_LABELS:
                        total = sum(d.get(label, 0) for d in bin_counts_per_ind)
                        rep_bin_means[label].append(total / N_INDIV)

                    # 平均总片段数（每个体）
                    total_counts = [sum(d.values()) for d in bin_counts_per_ind]
                    rep_total_hbd.append(np.mean(total_counts))

                    # 平均片段长度（所有个体所有片段的平均）
                    all_lengths = [l for segs in seg_lengths_per_ind for l in segs]
                    rep_mean_length.append(np.mean(all_lengths) if all_lengths else 0.0)

                    # 收集个体级别数据
                    for ind_idx in range(N_INDIV):
                        n_hbd = total_counts[ind_idx]
                        mean_len = np.mean(seg_lengths_per_ind[ind_idx]) if seg_lengths_per_ind[ind_idx] else 0.0
                        indiv_rows.append([ne, rep, ind_idx, n_hbd, mean_len])

                    if (rep + 1) % 10 == 0 or rep == N_REPLICATES - 1:
                        logger.log(f"    - 重复 {rep+1}/{N_REPLICATES} 完成 (Ne={ne})")

                # 5. 汇总该 Ne 在该阈值下的最终统计（跨重复）
                for label in BIN_LABELS:
                    means = rep_bin_means[label]
                    avg = np.mean(means)
                    sd = np.std(means, ddof=1) if len(means) > 1 else 0.0
                    sem = sd / np.sqrt(N_REPLICATES) if N_REPLICATES > 1 else 0.0
                    lower95 = avg - 1.96 * sem
                    upper95 = avg + 1.96 * sem
                    fig7_rows.append([ne, label, avg, sd, sem, lower95, upper95])

                avg_total = np.mean(rep_total_hbd)
                sd_total = np.std(rep_total_hbd, ddof=1) if len(rep_total_hbd) > 1 else 0.0
                avg_len = np.mean(rep_mean_length)
                sd_len = np.std(rep_mean_length, ddof=1) if len(rep_mean_length) > 1 else 0.0
                summary_rows.append([ne, avg_total, sd_total, avg_len, sd_len])

                logger.log(f"    Ne={ne} 汇总完成：平均总片段数={avg_total:.3f}，平均长度={avg_len:.3f} cM")

            # 6. 输出该阈值的所有 CSV
            # Figure 7 数据
            df_fig = pd.DataFrame(fig7_rows,
                                  columns=["Ne", "length_cat", "mean_count",
                                           "sd_count", "sem_count", "lower95", "upper95"])
            df_fig["length_cat"] = pd.Categorical(df_fig["length_cat"],
                                                  categories=BIN_LABELS, ordered=True)
            df_fig = df_fig.sort_values(["Ne", "length_cat"])
            fig_path = os.path.join(OUTDIR, f"roh_binned_fig7_t{threshold}.csv")
            df_fig.to_csv(fig_path, index=False)
            logger.log(f"  -> Figure 7 数据已保存: {fig_path}")

            # 汇总统计
            df_summary = pd.DataFrame(summary_rows,
                                      columns=["Ne", "mean_total_hbd",
                                               "sd_total_hbd", "mean_length_cm",
                                               "sd_length_cm"])
            sum_path = os.path.join(OUTDIR, f"roh_summary_t{threshold}.csv")
            df_summary.to_csv(sum_path, index=False)
            logger.log(f"  -> 汇总统计已保存: {sum_path}")

            # 个体级别数据
            df_indiv = pd.DataFrame(indiv_rows,
                                    columns=["Ne", "rep", "individual",
                                             "n_hbd", "mean_length_cm"])
            indiv_path = os.path.join(OUTDIR, f"roh_individuals_t{threshold}.csv")
            df_indiv.to_csv(indiv_path, index=False)
            logger.log(f"  -> 个体数据已保存: {indiv_path} (共 {len(df_indiv)} 条记录)")

        logger.log("\n===== 全部模拟完成 =====")


if __name__ == "__main__":
    run_simulation()