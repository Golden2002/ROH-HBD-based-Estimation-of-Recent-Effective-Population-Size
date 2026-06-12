# =============================================================================
# Figure 7: 对比指定人群（真实数据）与 msprime 模拟数据的 ROH 长度谱
# 
# 功能：读取真实 HBD 数据和模拟汇总数据，绘制每个长度 bin 的平均 ROH 数量，
#       真实数据为实线，模拟数据为半透明虚线。
#       支持多个群体批量分析，并自动估计各群体最匹配的 Ne（有效群体大小）。
# 
# 可配置参数集中在下面 "用户配置区"。
# =============================================================================

# 加载必要的包
library(dplyr)
library(ggplot2)
library(tidyr)

# ========================= 用户配置区 =========================
# 请根据实际路径修改以下参数

# 基础目录（用于输出）
base_dir <- "path/to/your/output/folder"

# 真实 HBD 数据文件路径（格式：ID1, ID2, CHR, Start, End, Length）
hbd_file <- "path/to/your/hbd_data.txt"

# 模拟数据 CSV 文件路径（由 Python 脚本生成，包含列：Ne, length_cat, mean_count, ...）
sim_file <- "path/to/your/roh_binned_fig7_t150.csv"

# 输出目录（自动创建）
output_dir <- file.path(base_dir, "Figure7_output")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# 过滤 ROH 长度范围（cM）
min_len <- 2
max_len <- 200

# 是否合并尾部稀有 bin（例如将 16-18 cM 和 18+ cM 合并为 "≥16 cM"）
# 建议设为 TRUE，因为长 ROH 数量稀少，合并后可提高统计稳定性
merge_tail_bins <- TRUE

# 模拟线条的透明度（0~1），0=完全透明，1=不透明
sim_alpha <- 0.7

# 图形尺寸（英寸）
fig_width <- 12
fig_height <- 7

# =============================================================================
# 多群体模式接口：指定要分析的群体名称和对应的样本列表文件路径
# 样本列表文件每行一个样本 ID（与 HBD 文件中的 ID1/ID2 对应）
# 可任意增减列表项，群体名称将用于输出文件命名和图例标签
# =============================================================================
pop_file_map <- list(
  # 示例：将以下路径替换为你的实际文件
  # Population1 = "path/to/Population1.list",
  # Population2 = "path/to/Population2.list"
  # 若只需分析一个群体，保留一项即可
)

# ========================= 全局函数定义 =========================

# 定义长度分类函数（可配置）
assign_length_cat <- function(len) {
  case_when(
    len >= 2  & len < 4  ~ "2-4 cM",
    len >= 4  & len < 6  ~ "4-6 cM",
    len >= 6  & len < 8  ~ "6-8 cM",
    len >= 8  & len < 10 ~ "8-10 cM",
    len >= 10 & len < 12 ~ "10-12 cM",
    len >= 12 & len < 14 ~ "12-14 cM",
    len >= 14 & len < 16 ~ "14-16 cM",
    len >= 16 & len < 18 ~ "16-18 cM",
    len >= 18            ~ "18+ cM"
  )
}

# ========================= 核心函数：单群体分析与绘图 =========================
run_population_analysis <- function(pop_name, sample_list_file, 
                                    hbd_data, sim_data,
                                    min_len, max_len, merge_tail_bins, sim_alpha,
                                    output_dir, fig_width, fig_height) {
  
  cat(sprintf("\n==================== Processing population: %s ====================\n", pop_name))
  
  # --- 提取该群体真实数据 ---
  target_samples <- scan(sample_list_file, what = "", quiet = TRUE)
  
  hbd_self <- hbd_data %>%
    filter(ID1 == ID2, ID1 %in% target_samples)
  
  # 使用 sim_data 中的全部 bin，确保缺失 bin 被补为 0（避免后续 RMSE 产生 NA）
  real_bin <- hbd_self %>%
    mutate(length_cat = assign_length_cat(Length)) %>%
    group_by(ID1, length_cat) %>%
    summarise(count = n(), .groups = "drop") %>%
    group_by(length_cat) %>%
    summarise(mean_count = mean(count), .groups = "drop")
  
  all_bins <- sim_data %>%
    pull(length_cat) %>%
    unique() %>%
    as.character()
  
  real_bin <- real_bin %>%
    right_join(
      data.frame(length_cat = all_bins),
      by = "length_cat"
    ) %>%
    mutate(
      mean_count = ifelse(is.na(mean_count), 0, mean_count),
      source = "real",
      label = pop_name
    )
  
  # --- 模拟数据：直接复制一份，避免修改全局 sim_data ---
  sim <- sim_data %>%
    mutate(
      source = "simulation",
      Ne_val = as.numeric(as.character(Ne)),
      label = paste0("Ne=", Ne_val)
    ) %>%
    select(Ne, length_cat, mean_count, source, label)
  
  # --- 可选合并尾部 bin ---
  if (merge_tail_bins) {
    sim <- sim %>%
      mutate(
        length_cat = case_when(
          length_cat %in% c("16-18 cM", "18+ cM") ~ "≥16 cM",
          TRUE ~ length_cat
        )
      ) %>%
      group_by(Ne, length_cat, source, label) %>%
      summarise(mean_count = sum(mean_count), .groups = "drop")
    
    real_bin <- real_bin %>%
      mutate(
        length_cat = case_when(
          length_cat %in% c("16-18 cM", "18+ cM") ~ "≥16 cM",
          TRUE ~ length_cat
        )
      ) %>%
      group_by(length_cat, source, label) %>%
      summarise(mean_count = sum(mean_count), .groups = "drop")
  }
  
  # --- 合并数据并统一因子顺序 ---
  plot_df <- bind_rows(real_bin, sim)
  
  if (merge_tail_bins) {
    levels_order <- c("2-4 cM", "4-6 cM", "6-8 cM", "8-10 cM",
                      "10-12 cM", "12-14 cM", "14-16 cM", "≥16 cM")
  } else {
    levels_order <- c("2-4 cM", "4-6 cM", "6-8 cM", "8-10 cM",
                      "10-12 cM", "12-14 cM", "14-16 cM", "16-18 cM", "18+ cM")
  }
  plot_df$length_cat <- factor(plot_df$length_cat, levels = levels_order)
  
  # --- 动态提取模拟数据中的 Ne 值，构建颜色和标签顺序 ---
  unique_Ne <- sort(unique(as.numeric(as.character(sim$Ne))))
  ne_labels <- paste0("Ne=", unique_Ne)
  
  label_levels <- c(pop_name, ne_labels)
  
  plot_df <- plot_df %>% filter(label %in% label_levels)
  plot_df$label <- factor(plot_df$label, levels = label_levels)
  
  # 构造每个图例项对应的线型（真实群体为 solid，模拟为 dashed）
  legend_linetypes <- ifelse(label_levels == pop_name, "solid", "dashed")
  
  # 移除完全无 ROH 的 Ne（所有 bin 的 mean_count 均为 0）
  plot_df <- plot_df %>%
    group_by(label) %>%
    filter(!all(mean_count == 0)) %>%
    ungroup()
  
  # 如果真实数据在所有 bin 均为 0，跳过该群体
  real_check <- plot_df %>% filter(source == "real")
  if (all(real_check$mean_count == 0)) {
    cat(sprintf("WARNING: Population %s has zero ROH in all bins. Skipping.\n", pop_name))
    return(NULL)
  }
  
  # 颜色定义（动态生成，适配任意 Ne 数量）
  n_sim <- length(ne_labels)
  base_colors <- c("#d73027", "#fc8d59", "#fee090", "#91bfdb", "#4575b4",
                   "#a6d96a", "#f1b6da", "#7b3294", "#008837", "#ca0020")
  if (n_sim > length(base_colors)) {
    base_colors <- c(base_colors, rep("grey50", n_sim - length(base_colors)))
  }
  sim_colors <- setNames(base_colors[1:n_sim], ne_labels)
  color_values <- c(setNames("black", pop_name), sim_colors)
  color_values <- color_values[names(color_values) %in% levels(plot_df$label)]
  
  # 调试代码：可取消注释以查看数据分布
  # cat("Real data labels:", unique(plot_df$label[plot_df$source == "real"]), "\n")
  # print(table(plot_df$source, plot_df$label))
  
  # --- 绘图 ---
  p <- ggplot(plot_df,
              aes(x = length_cat, y = mean_count,
                  group = label, color = label, linetype = source)) +
    geom_line(data = subset(plot_df, source == "real"), size = 1) +
    geom_point(data = subset(plot_df, source == "real"), size = 2.5) +
    geom_line(data = subset(plot_df, source == "simulation"),
              size = 1, alpha = sim_alpha) +
    geom_point(data = subset(plot_df, source == "simulation"),
               size = 2.5, alpha = sim_alpha) +
    scale_linetype_manual(values = c("real" = "solid", "simulation" = "dashed")) +
    scale_color_manual(name = "Population / Ne", values = color_values) +
    scale_x_discrete(drop = FALSE) +   # 即使某些 bin 无数据也保留在 x 轴上
    guides(
      color = guide_legend(
        override.aes = list(
          linetype = legend_linetypes,
          linewidth = 1
        )
      ),
      linetype = "none"
    ) +
    labs(title = paste0("ROH spectrum: ", pop_name, " vs msprime simulations"),
         x = "ROH length bin (cM)",
         y = "Mean ROH count per individual") +
    theme_minimal(base_size = 14) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = c(0.95, 0.95),
          legend.justification = c("right", "top"))
  
  # --- 保存 PDF ---
  out_pdf <- file.path(output_dir, paste0("Figure7_", pop_name, "_ROH_vs_sim.pdf"))
  ggsave(out_pdf, p, width = fig_width, height = fig_height)
  cat(sprintf("Figure saved to: %s\n", out_pdf))
  
  # --- 估计有效群体大小 (Estimated Ne) ---
  real_vals <- plot_df %>%
    filter(source == "real") %>%
    select(length_cat, mean_count_real = mean_count)
  
  sim_vals <- plot_df %>%
    filter(source == "simulation") %>%
    select(label, length_cat, mean_count_sim = mean_count)
  
  error_df <- sim_vals %>%
    left_join(real_vals, by = "length_cat") %>%
    group_by(label) %>%
    summarise(
      rmse = sqrt(mean((mean_count_sim - mean_count_real)^2)),
      mae  = mean(abs(mean_count_sim - mean_count_real)),
      .groups = "drop"
    ) %>%
    arrange(rmse)
  
  cat(sprintf("Error metrics for %s:\n", pop_name))
  print(as.data.frame(error_df))
  
  best <- error_df[1, ]
  cat(sprintf("Estimated effective population size for %s: %s (RMSE = %.4f)\n",
              pop_name, best$label, best$rmse))
  
  # 在图上添加估计结果注释
  p <- p +
    annotate("text", x = Inf, y = Inf,
             label = sprintf("Estimated %s (RMSE = %.3f)", best$label, best$rmse),
             hjust = 1.1, vjust = 1.5, size = 5, color = "grey20")
  
  # 重新保存带注释的图形
  ggsave(out_pdf, p, width = fig_width, height = fig_height)
  print(p)
  
  # 返回最佳估计信息
  return(data.frame(population = pop_name, best_Ne = best$label, RMSE = best$rmse, stringsAsFactors = FALSE))
}

# ========================= 主循环：多群体分析 =========================

# 先全局读取 HBD 和模拟数据（只读一次）
cat("Loading HBD data...\n")
hbd <- read.table(hbd_file, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
# 保留列：ID1, ID2, CHR, Start, End, Length (假设原始文件第1,3,5,6,7,9列，请根据实际调整)
hbd <- hbd[, -c(2, 4, 8)]
colnames(hbd) <- c("ID1", "ID2", "CHR", "Start", "End", "Length")
hbd <- hbd %>% filter(Length >= min_len, Length <= max_len)

cat("Loading simulation data...\n")
sim_data <- read.csv(sim_file)

# 存储所有群体的估计结果
all_estimates <- list()

for (pop in names(pop_file_map)) {
  sample_file <- pop_file_map[[pop]]
  if (!file.exists(sample_file)) {
    warning(sprintf("Sample list file for %s not found: %s. Skipping.", pop, sample_file))
    next
  }
  res <- run_population_analysis(
    pop_name = pop,
    sample_list_file = sample_file,
    hbd_data = hbd,
    sim_data = sim_data,
    min_len = min_len,
    max_len = max_len,
    merge_tail_bins = merge_tail_bins,
    sim_alpha = sim_alpha,
    output_dir = output_dir,
    fig_width = fig_width,
    fig_height = fig_height
  )
  if (!is.null(res)) {
    all_estimates[[pop]] <- res
  }
}

# 汇总所有群体的 Ne 估计
if (length(all_estimates) > 0) {
  summary_df <- do.call(rbind, all_estimates)
  cat("\n==================== Summary of Estimated Ne ====================\n")
  print(summary_df)
  write.csv(summary_df, file.path(output_dir, "estimated_Ne_summary.csv"), row.names = FALSE)
  cat(sprintf("Summary saved to: %s\n", file.path(output_dir, "estimated_Ne_summary.csv")))
} else {
  cat("No populations were processed. Please check your sample list files.\n")
}