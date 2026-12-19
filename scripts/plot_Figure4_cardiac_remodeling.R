library(ggplot2)
library(grid)

# 配色（与原图一致）
C_ECM <- "#B8322E"  # ECM / TGF-beta (BH FDR < 0.05)
C_MAC <- "#2D64B3"  # Macrophage / Inflammatory (BH FDR < 0.05)
C_REG <- "#1D7874"  # Regression attenuation (BH FDR < 0.05)
C_NS  <- "#AEBAC9"  # Directional trend (BH FDR >= 0.05)

# 数据严格对齐 Table 4
df_A <- data.frame(
  gene = c("Col3a1", "Col6a3", "Col1a1", "Postn", "Col6a2", "Col6a1", "Acta2", "Fn1"),
  fc   = c(2.77, 2.16, 2.11, 1.81, 1.61, 1.16, 1.09, 0.54),
  sig  = c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, FALSE),
  col  = c(C_ECM, C_ECM, C_ECM, C_NS, C_ECM, C_ECM, C_ECM, C_NS),
  lab  = c(
    "paste('+2.77* (FDR = 0.0027)')",
    "paste('+2.16* (FDR = ', 7.29 %*% 10^-5, ')')",
    "paste('+2.11* (FDR = ', 7.28 %*% 10^-4, ')')",
    "paste('+1.81 (FDR = 0.113)')",
    "paste('+1.61* (FDR = ', 1.14 %*% 10^-4, ')')",
    "paste('+1.16* (FDR = ', 2.04 %*% 10^-4, ')')",
    "paste('+1.09* (FDR = ', 8.85 %*% 10^-4, ')')",
    "paste('+0.54 (FDR = 0.0869)')"
  ),
  stringsAsFactors = FALSE
)
df_A$gene <- factor(df_A$gene, levels = rev(df_A$gene))

df_B <- data.frame(
  gene = c("Spp1", "Postn", "Trem2", "Thbs1", "Lgals3", "Mmp14", "Col1a1", "Fn1",
           "Col3a1", "Icam1", "Tgfb2", "Ctgf", "Col6a2", "Tgfbr1", "Col6a3", "Col6a1", "Tgfb1"),
  fc   = c(2.78, 2.43, 2.21, 1.96, 1.60, 1.28, 1.11, 1.09,
           1.06, 0.90, 0.82, 0.70, 0.69, 0.64, 0.61, 0.59, 0.35),
  sig  = rep(TRUE, 17),
  col  = c(C_MAC, C_ECM, C_MAC, C_ECM, C_MAC, C_ECM, C_ECM, C_ECM,
           C_ECM, C_MAC, C_ECM, C_ECM, C_ECM, C_ECM, C_ECM, C_ECM, C_ECM),
  lab  = c(
    "paste('+2.78* (FDR = 0.0037)')",
    "paste('+2.43* (FDR = 0.0045)')",
    "paste('+2.21* (FDR = 0.0098)')",
    "paste('+1.96* (FDR = 0.00039)')",
    "paste('+1.60* (FDR = 0.0022)')",
    "paste('+1.28* (FDR = 0.00027)')",
    "paste('+1.11* (FDR = 0.0014)')",
    "paste('+1.09* (FDR = 0.0030)')",
    "paste('+1.06* (FDR = 0.0495)')",
    "paste('+0.90* (FDR = 0.0030)')",
    "paste('+0.82* (FDR = 0.0017)')",
    "paste('+0.70* (FDR = 0.0411)')",
    "paste('+0.69* (FDR = 0.0040)')",
    "paste('+0.64* (FDR = 0.0011)')",
    "paste('+0.61* (FDR = 0.0481)')",
    "paste('+0.59* (FDR = 0.0094)')",
    "paste('+0.35* (FDR = 0.0131)')"
  ),
  stringsAsFactors = FALSE
)
df_B$gene <- factor(df_B$gene, levels = rev(df_B$gene))

df_C <- data.frame(
  gene = c("Tgfbr1", "Spp1", "Tgfb2", "Lgals3", "Postn"),
  fc   = c(-0.58, -2.00, -0.59, -0.99, -1.39),
  sig  = c(TRUE, FALSE, FALSE, FALSE, FALSE),
  col  = c(C_REG, C_NS, C_NS, C_NS, C_NS),
  lab  = c(
    "paste('-0.58* (FDR = 0.0132)')",
    "paste('-2.00 (FDR = 0.0501)')",
    "paste('-0.59 (FDR = 0.0516)')",
    "paste('-0.99 (FDR = 0.0759)')",
    "paste('-1.39 (FDR = 0.120)')"
  ),
  stringsAsFactors = FALSE
)
df_C$gene <- factor(df_C$gene, levels = rev(df_C$gene))

# 通用出版级主题
base_theme <- theme_classic(base_size = 11) +
  theme(
    plot.title   = element_text(size = 11.5, face = "bold", hjust = 0, margin = margin(b = 8)),
    axis.title.x = element_text(size = 10.5, margin = margin(t = 6)),
    axis.text.x  = element_text(size = 10, color = "#222222"),
    axis.text.y  = element_text(size = 10.5, face = "italic", color = "#1A1A1A"),
    axis.line    = element_line(color = "#333333", linewidth = 0.5),
    panel.grid.major.x = element_line(color = "#CCCCCC", linetype = "dashed", linewidth = 0.4),
    plot.margin  = margin(t = 12, r = 14, b = 10, l = 14)
  )

# Panel A
pA <- ggplot(df_A, aes(x = fc, y = gene)) +
  geom_col(aes(fill = col), width = 0.66, color = "#444444", linewidth = 0.35) +
  geom_text(aes(x = fc + 0.08, label = lab, color = ifelse(sig, "#1A1A1A", "#55606B")),
            parse = TRUE, hjust = 0, size = 3.35) +
  scale_fill_identity() +
  scale_color_identity() +
  scale_x_continuous(limits = c(0, 5.1), breaks = 0:4, expand = c(0, 0)) +
  labs(
    title = "A. Cardiac fibroblasts (GSE277073, limma-trend)",
    x = expression(log[2]~"fold change (CCl"[4]~"vs. control)"),
    y = NULL
  ) +
  base_theme

# Panel B
pB <- ggplot(df_B, aes(x = fc, y = gene)) +
  geom_col(aes(fill = col), width = 0.68, color = "#444444", linewidth = 0.35) +
  geom_text(aes(x = fc + 0.08, label = lab, color = ifelse(sig, "#1A1A1A", "#55606B")),
            parse = TRUE, hjust = 0, size = 3.35) +
  scale_fill_identity() +
  scale_color_identity() +
  scale_x_continuous(limits = c(0, 5.1), breaks = 0:4, expand = c(0, 0)) +
  labs(
    title = "B. MASLD-HFpEF whole hearts (GSE304630, joint 6-group edgeR QL)",
    x = expression(log[2]~"fold change (Foz WD24w vs. WT chow)"),
    y = NULL
  ) +
  base_theme

# Panel C（负向柱状图，基因名在右侧 y 轴）
pC <- ggplot(df_C, aes(x = fc, y = gene)) +
  geom_col(aes(fill = col), width = 0.62, color = "#444444", linewidth = 0.35) +
  geom_vline(xintercept = 0, color = "#333333", linewidth = 0.5) +
  geom_text(aes(x = fc - 0.08, label = lab, color = ifelse(sig, "#1A1A1A", "#55606B")),
            parse = TRUE, hjust = 1, size = 3.35) +
  scale_fill_identity() +
  scale_color_identity() +
  scale_y_discrete(position = "right") +
  scale_x_continuous(limits = c(-4.35, 0.05), breaks = seq(-4, 0, by = 1), expand = c(0, 0)) +
  labs(
    title = "C. Disease regression reversal (GSE304630, joint 6-group edgeR QL)",
    x = expression(log[2]~"fold change (R8w vs. Foz WD24w)"),
    y = NULL
  ) +
  base_theme +
  theme(axis.line.y.left = element_blank(), axis.ticks.y.left = element_blank())

# 组合排版函数（含总标题与底部图例）
draw_figure4 <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(
    nrow = 3, ncol = 1,
    heights = unit(c(0.55, 7.25, 0.80), "inches")
  )))

  # 顶部总标题
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
  grid.text(
    "FDR-controlled fibrotic and macrophage remodeling in direct murine cardiac datasets (Tier A)",
    gp = gpar(fontsize = 13.5, fontface = "bold", col = "#111111")
  )
  popViewport()

  # 中间双栏主体（左栏 A+C，右栏 B）
  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1))
  pushViewport(viewport(layout = grid.layout(
    nrow = 2, ncol = 2,
    widths  = unit(c(1.0, 1.06), "null"),
    heights = unit(c(8.3, 5.7), "null")
  )))
  print(pA, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(pC, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
  print(pB, vp = viewport(layout.pos.row = 1:2, layout.pos.col = 2))
  popViewport(2)

  # 底部图例
  pushViewport(viewport(layout.pos.row = 3, layout.pos.col = 1))
  grid.roundrect(x = 0.5, y = 0.48, width = 0.72, height = 0.74,
                 r = unit(0.08, "inches"),
                 gp = gpar(col = "#CCCCCC", fill = "white", lwd = 0.8))
  leg_x <- c(0.18, 0.53, 0.18, 0.53)
  leg_y <- c(0.66, 0.66, 0.30, 0.30)
  leg_col <- c(C_ECM, C_MAC, C_REG, C_NS)
  leg_txt <- list(
    expression("ECM / TGF-"*beta~"axis (BH FDR < 0.05)"),
    "Macrophage / Inflammatory axis (BH FDR < 0.05)",
    "Regression attenuation (BH FDR < 0.05)",
    expression("Directional trend (BH FDR " >= " 0.05)")
  )
  for (i in 1:4) {
    grid.rect(x = leg_x[i], y = leg_y[i], width = 0.022, height = 0.18,
              just = "left", gp = gpar(fill = leg_col[i], col = "#444444", lwd = 0.6))
    grid.text(leg_txt[[i]], x = leg_x[i] + 0.030, y = leg_y[i],
              just = "left", gp = gpar(fontsize = 10, col = "#222222"))
  }
  popViewport(2)
}

# 输出 600 dpi PNG 与 矢量 PDF 到桌面
out_png <- "C:/Users/40942/OneDrive/Desktop/Figure_4_600dpi.png"
out_pdf <- "C:/Users/40942/OneDrive/Desktop/Figure_4_vector.pdf"

png(out_png, width = 13.0, height = 8.6, units = "in", res = 600)
draw_figure4()
dev.off()

pdf(out_pdf, width = 13.0, height = 8.6, useDingbats = FALSE)
draw_figure4()
dev.off()

cat("Saved successfully:\n ", out_png, "\n ", out_pdf, "\n")