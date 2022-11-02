#####################################
###Gene Expression Analysis###
#####################################
library(dplyr)
library(ggplot2)
library(ggrepel)
library(tidyr)


deg_df <- champ_dmp_cell_line$CL01_to_RCiB10 %>% select("logFC","AveExpr","P.Value","adj.P.Val","gene") %>%
  group_by(gene) %>% summarise(logFC = mean(logFC),
                               AveExpr = mean(AveExpr),
                               P.Value = mean(P.Value),
                               adj.P.Val = mean(adj.P.Val)) %>%
  na_if("") %>% na.omit()

# g1 <- geom_line(data=deg_df,mapping = aes(deg_df$gene,deg_df$logFC))
# pdf(file.path(fig_dir, "line.pdf"), 6, 4.5)
# print(g1)
# dev.off()

deg_df$diffexpressed <- 'NOT REGULATED'

deg_df$diffexpressed[deg_df$logFC> 0.25 & deg_df$adj.P.Val<0.05] <- 'UP REGULATED'

deg_df$diffexpressed[deg_df$logFC< -0.25 & deg_df$adj.P.Val<0.05] <- 'DOWN REGULATED'

head(deg_df)

deg_df$delabel <- NA

deg_df$gene <- as.character(deg_df$gene)

deg_df$delabel[deg_df$diffexpressed != "NO"] <- deg_df$gene[deg_df$diffexpressed != "NO"]



arrange(deg_df,P.Value)
head(arrange(deg_df, P.Value),10)$P.Value

threshold=head(arrange(deg_df,P.Value),10)$P.Value[10]
threshold
head(deg_df)
head(arrange(deg_df,P.Value),10)$gene

deg_df$delabel[deg_df$P.Value <=threshold]<- (deg_df$gene[deg_df$P.Value<=threshold])
head(arrange(deg_df,P.Value),10)


options(ggrepel.max.overlaps = Inf)

mutated_deg_df <- mutate(deg_df, sig=ifelse(deg_df$adj.P.Val < 0.05, "Significant", "Not Sig"))

input <- cbind(genes=as.character(rownames(mutated_deg_df )), mutated_deg_df )

volc=ggplot(input, aes(logFC, -log10(P.Value))) + #volcanoplot with log2Foldchange versus pvalue
  geom_point(aes(col=diffexpressed)) + #add points colored by significance
  scale_color_manual(values=c("blue","black", "red")) +
  ggtitle("RCiB10 vs QH01 gene expression volcano plot")+
  geom_vline(xintercept = c(-0.25,0.25),col='darkred')+
  geom_hline(yintercept = -log10(0.05),col='darkred')+
  theme_minimal()

volc+geom_text_repel(data=head(arrange(input,P.Value), 10), aes(label=gene)) -> v2


pdf(file.path(fig_dir, "volcano_RCiB10vsQH01.pdf"), 6, 4.5)
print(v2)
dev.off()


##############################################################
deg_df <- all_dmp %>% select("logFC","AveExpr","P.Value","adj.P.Val","gene","deltaBeta") %>%
  filter(deltaBeta > 0.2 & adj.P.Val < 0.05)%>%
  group_by(gene) %>% summarise(logFC = mean(logFC),
                               AveExpr = mean(AveExpr),
                               P.Value = mean(P.Value),
                               adj.P.Val = mean(adj.P.Val),
                               deltaBeta = mean(deltaBeta)) %>%
  na_if("") %>% na.omit()


deg_df$diffexpressed <- 'NOT REGULATED'

deg_df$diffexpressed[deg_df$logFC> 0.2 & deg_df$adj.P.Val<0.05] <- 'UP REGULATED'

deg_df$diffexpressed[deg_df$logFC< -0.2 & deg_df$adj.P.Val<0.05] <- 'DOWN REGULATED'

head(deg_df)

deg_df$delabel <- NA

deg_df$gene <- as.character(deg_df$gene)

deg_df$delabel[deg_df$diffexpressed != "NO"] <- deg_df$gene[deg_df$diffexpressed != "NO"]



arrange(deg_df,P.Value)
head(arrange(deg_df, P.Value),10)$P.Value

threshold=head(arrange(deg_df,P.Value),10)$P.Value[10]
threshold
head(deg_df)
head(arrange(deg_df,P.Value),10)$gene

deg_df$delabel[deg_df$P.Value <=threshold]<- (deg_df$gene[deg_df$P.Value<=threshold])
head(arrange(deg_df,P.Value),10)


options(ggrepel.max.overlaps = Inf)

mutated_deg_df <- mutate(deg_df, sig=ifelse(deg_df$adj.P.Val < 0.05, "Significant", "Not Sig"))

input <- cbind(genes=as.character(rownames(mutated_deg_df )), mutated_deg_df )

volcano_test = ggplot(input, aes(logFC, -log10(P.Value))) + #volcanoplot with log2Foldchange versus pvalue
  geom_point(aes(col=diffexpressed)) + #add points colored by significance
  scale_color_manual(values=c("blue","black", "red")) +
  ggtitle("Combined volcano plot")+
  geom_vline(xintercept = c(-0.2,0.2),col='darkred')+
  geom_hline(yintercept = -log10(0.05),col='darkred')+
  theme_minimal()

volcano_test+geom_text_repel(data=head(arrange(input,P.Value), 10), aes(label=gene)) -> v1

v1

pdf(file.path(fig_dir, "volcano_all.pdf"), 6, 4.5)
print(v1)
dev.off()

plot_list <- list()
#This function creates list of volcano plots
gene_expression <- function(df){
  deg_df <- df %>% select("logFC","AveExpr","P.Value","adj.P.Val","gene") %>%
    group_by(gene) %>% summarise(logFC = mean(logFC),
                                 AveExpr = mean(AveExpr),
                                 P.Value = mean(P.Value),
                                 adj.P.Val = mean(adj.P.Val)) %>%
    na_if("") %>% na.omit()
  deg_df$diffexpressed <- 'NOT REGULATED'

  deg_df$diffexpressed[deg_df$logFC> 0.25 & deg_df$adj.P.Val<0.05] <- 'UP REGULATED'

  deg_df$diffexpressed[deg_df$logFC< -0.25 & deg_df$adj.P.Val<0.05] <- 'DOWN REGULATED'
  arrange(deg_df,P.Value)
  threshold=head(arrange(deg_df,P.Value),10)$P.Value[10]
  mutated_deg_df <- mutate(deg_df, sig=ifelse(deg_df$adj.P.Val < 0.05, "Significant", "Not Sig"))

  input <- cbind(genes=as.character(rownames(mutated_deg_df )), mutated_deg_df )
  options(ggrepel.max.overlaps = Inf)

  volc = ggplot(input, aes(logFC, -log10(P.Value))) + #volcanoplot with log2Foldchange versus pvalue
    geom_point(aes(col=diffexpressed)) + #add points colored by significance
    scale_color_manual(values=c("blue","black", "red")) +
    ggtitle("Combined volcano plot")+
    geom_vline(xintercept = c(-0.2,0.2),col='darkred')+
    geom_hline(yintercept = -log10(0.05),col='darkred')+
    theme_minimal()

  volc+geom_text_repel(data=head(arrange(input,P.Value), 10), aes(label=gene)) -> v1
  plot_list <- c(plot_list,v1)

}

gene_expression(champ_dmp_cell_line$CL01_to_L01)
grid.arrange(v1)

###############LIMMA#################################
library(limma)
library(ggplot2)
library(ggrepel)

design <- model.matrix(~champ_load$pd$cell_line)

fit <- lmFit(champ_load$beta, design)

eb <- eBayes(fit)

fc = fit$coef[,2]
sig = -log10(eb$p.value[,2])
df <- data.frame(fc, sig)
df$thre <- as.factor(abs(fc) < 0.4 & sig < -log10(0.05))
df$sig_probes <- rownames(df)

df$diffexpressed <- 'NOT REGULATED'

df$diffexpressed[df$fc> 0.25 & df$sig < -log10(0.05)] <- 'UP REGULATED'

df$diffexpressed[df$fc< -0.25 & df$sig < -log10(0.05)] <- 'DOWN REGULATED'

#pdf(file.path(fig_dir, "volcano.pdf"), 6, 4.5)
#png(filename = "volcano.jpeg", width = 480, height = 480)



df %>%
  ggplot(aes(x=logFC, y = adj.P.Val, color=diffexpressed)) +
  geom_point(alpha=.6, size=1.2, shape='.') +
  geom_text_repel(data= df, aes(label=sig_probes))+
  theme(legend.position="none") +
  xlab("Effect size") +
  ylab("-log10 p value") -> v1

print(v1)
dev.off()


library(gridExtra)
options(ggrepel.max.overlaps = Inf)
grid.arrange()



