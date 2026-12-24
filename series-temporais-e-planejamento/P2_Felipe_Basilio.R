# INSTRUÇÕES DE USO
# 1. Coloque o arquivo "Concrete_Data.csv" no mesmo diretório
#    deste script OU ajuste o caminho no read_csv().

# 2. Execute o script completo (Ctrl + Shift + Enter no RStudio).

# 3. O código irá automaticamente:
#    - Instalar e carregar os pacotes necessários
#    - Ler os dados
#    - Executar análise descritiva, exploratória, inferencial e diagnósticos
#    - Gerar tabelas e gráficos

# 4. Os resultados serão exibidos diretamente no console e nos plots.

# Observação:
# Não é necessário modificar o código para rodar a análise.

# =========================================================
# PROJETO 2 — ANÁLISE COMPLETA DE DADOS
# Regressão Linear Múltipla: Resistência à Compressão do Concreto
# Concrete Compressive Strength Dataset (UCI / Yeh, 1998)
# =========================================================

# 0. PACOTES

pacotes <- c("readr", "dplyr", "tidyr", "ggplot2", "knitr",
             "GGally", "car", "lmtest", "nortest", "broom")

for (p in pacotes) {
  if (!require(p, character.only = TRUE)) {
    install.packages(p)
    library(p, character.only = TRUE)
  }
}

tema <- theme_minimal()

# =========================================================
# 1. LEITURA E PREPARAÇÃO DOS DADOS
# =========================================================

Concrete <- read_csv("Concrete_Data.csv")

colnames(Concrete) <- c("Cement", "BlastFurnaceSlag", "FlyAsh", "Water",
                        "Superplasticizer", "CoarseAggregate",
                        "FineAggregate", "Age", "Strength")

cat("\n--- Dimensões do dataset ---\n")
cat("Linhas:", nrow(Concrete), "| Colunas:", ncol(Concrete), "\n")

cat("\n--- Valores ausentes por variável ---\n")
print(colSums(is.na(Concrete)))

# =========================================================
# 2. ANÁLISE DESCRITIVA
# =========================================================

cat("\n--- Resumo estatístico completo ---\n")
print(summary(Concrete))

# Tabela de estatísticas descritivas formatada
desc <- Concrete %>%
  summarise(across(everything(), list(
    Min    = min,
    Q1     = ~ quantile(.x, 0.25),
    Mediana= median,
    Media  = mean,
    Q3     = ~ quantile(.x, 0.75),
    Max    = max,
    DP     = sd,
    CV_pct = ~ 100 * sd(.x) / mean(.x)
  ))) %>%
  pivot_longer(everything(),
               names_to = c("Variavel", "Stat"),
               names_sep = "_(?=[^_]+$)") %>%
  pivot_wider(names_from = Stat, values_from = value)

cat("\n--- Tabela descritiva ---\n")
kable(desc, digits = 2)

# Histogramas de todas as variáveis
Concrete %>%
  pivot_longer(everything(), names_to = "Variavel", values_to = "Valor") %>%
  ggplot(aes(x = Valor)) +
  geom_histogram(bins = 30, fill = "steelblue", color = "white", alpha = 0.8) +
  facet_wrap(~Variavel, scales = "free") +
  labs(title = "Distribuição das Variáveis",
       x = "Valor", y = "Frequência") +
  tema

# Boxplots de todas as variáveis (padronizadas para comparação)
Concrete %>%
  mutate(across(everything(), scale)) %>%
  pivot_longer(everything(), names_to = "Variavel", values_to = "Valor") %>%
  ggplot(aes(x = reorder(Variavel, Valor, FUN = median), y = Valor)) +
  geom_boxplot(fill = "steelblue", alpha = 0.7, outlier.color = "red") +
  coord_flip() +
  labs(title = "Boxplots (variáveis padronizadas)",
       x = "", y = "Valor padronizado (z-score)") +
  tema

# =========================================================
# 3. ANÁLISE EXPLORATÓRIA
# =========================================================

# Matriz de correlações de Pearson
cat("\n--- Matriz de correlações (Pearson) ---\n")
cor_matrix <- cor(Concrete, method = "pearson")
kable(round(cor_matrix, 3))

# Correlação de cada preditor com a resposta (ordenada)
cor_strength <- data.frame(
  Variavel = rownames(cor_matrix),
  Correlacao = cor_matrix[, "Strength"]
) %>%
  filter(Variavel != "Strength") %>%
  arrange(desc(abs(Correlacao)))

cat("\n--- Correlação com Strength (|r| decrescente) ---\n")
kable(cor_strength, digits = 3)

ggplot(cor_strength, aes(x = reorder(Variavel, abs(Correlacao)),
                         y = Correlacao,
                         fill = Correlacao > 0)) +
  geom_col(show.legend = FALSE) +
  coord_flip() +
  scale_fill_manual(values = c("TRUE" = "steelblue", "FALSE" = "tomato")) +
  labs(title = "Correlação de Pearson com Strength",
       x = "", y = "Correlação") +
  tema

# Pairplot das variáveis mais correlacionadas com Strength
# (Age, Cement, Water, FlyAsh — em linha com P1)
vars_principais <- Concrete %>% select(Cement, FlyAsh, Water, Age, Strength)

ggpairs(vars_principais,
        lower  = list(continuous = wrap("points", alpha = 0.2, size = 0.5)),
        diag   = list(continuous = wrap("barDiag", fill = "steelblue")),
        upper  = list(continuous = wrap("cor", size = 3.5)),
        title  = "Pairplot — Fatores do Taguchi + Strength") +
  tema

# Dispersão Strength vs Age (não-linearidade conhecida)
ggplot(Concrete, aes(x = Age, y = Strength)) +
  geom_point(alpha = 0.3, color = "steelblue") +
  geom_smooth(method = "loess", se = TRUE, color = "tomato") +
  labs(title = "Strength vs Age (LOESS)",
       x = "Age (days)", y = "Strength (MPa)") +
  tema

# =========================================================
# 4. TRANSFORMAÇÃO LOG(AGE)
# =========================================================
# Age apresenta relação não-linear com Strength (ver gráfico acima).
# A transformação log é padrão na literatura de concreto (Yeh, 1998)
# e melhora a linearidade sem alterar a interpretação dos demais coeficientes.

Concrete <- Concrete %>%
  mutate(logAge = log(Age))

cat("\n--- Correlação Strength vs Age e log(Age) ---\n")
cat("r(Strength, Age)     =", round(cor(Concrete$Strength, Concrete$Age), 3), "\n")
cat("r(Strength, logAge)  =", round(cor(Concrete$Strength, Concrete$logAge), 3), "\n")

# =========================================================
# 5. MODELO DE REGRESSÃO LINEAR MÚLTIPLA — COMPLETO
# =========================================================

modelo_completo <- lm(
  Strength ~ Cement + BlastFurnaceSlag + FlyAsh + Water +
             Superplasticizer + CoarseAggregate + FineAggregate + logAge,
  data = Concrete
)

cat("\n--- Modelo Completo ---\n")
print(summary(modelo_completo))

# Tabela limpa dos coeficientes
tab_coef <- tidy(modelo_completo, conf.int = TRUE) %>%
  select(term, estimate, std.error, statistic, p.value, conf.low, conf.high)

cat("\n--- Coeficientes com IC 95% ---\n")
kable(tab_coef, digits = 4)

# Métricas globais do modelo
glance_completo <- glance(modelo_completo)
cat("\n--- Métricas do Modelo Completo ---\n")
kable(glance_completo %>% select(r.squared, adj.r.squared, sigma, statistic, p.value, AIC, BIC),
      digits = 4)

# =========================================================
# 6. SELEÇÃO DE VARIÁVEIS — STEPWISE (AIC)
# =========================================================

cat("\n--- Seleção de variáveis por Stepwise (AIC) ---\n")
modelo_step <- step(modelo_completo, direction = "both", trace = 0)

cat("\n--- Modelo após Stepwise ---\n")
print(summary(modelo_step))

tab_step <- tidy(modelo_step, conf.int = TRUE) %>%
  select(term, estimate, std.error, statistic, p.value, conf.low, conf.high)

cat("\n--- Coeficientes Modelo Stepwise ---\n")
kable(tab_step, digits = 4)

glance_step <- glance(modelo_step)
cat("\n--- Métricas do Modelo Stepwise ---\n")
kable(glance_step %>% select(r.squared, adj.r.squared, sigma, statistic, p.value, AIC, BIC),
      digits = 4)

# Comparação entre modelos
cat("\n--- Comparação: Completo vs Stepwise ---\n")
comparacao <- data.frame(
  Modelo       = c("Completo", "Stepwise"),
  R2_ajustado  = c(glance_completo$adj.r.squared, glance_step$adj.r.squared),
  RMSE         = c(glance_completo$sigma,          glance_step$sigma),
  AIC          = c(glance_completo$AIC,             glance_step$AIC),
  BIC          = c(glance_completo$BIC,             glance_step$BIC)
)
kable(comparacao, digits = 4)

# =========================================================
# 7. DIAGNÓSTICO DOS RESÍDUOS
# =========================================================

# Usamos o modelo stepwise para os diagnósticos

res_df <- augment(modelo_step) %>%
  mutate(obs = row_number())

# 7.1 Normalidade dos resíduos
cat("\n--- Teste de Shapiro-Wilk (amostra 5000) ---\n")
set.seed(42)
sw <- shapiro.test(sample(res_df$.resid, min(5000, nrow(res_df))))
print(sw)

cat("\n--- Teste de Lilliefors (Kolmogorov-Smirnov) ---\n")
print(lillie.test(res_df$.resid))

# QQ-plot
ggplot(res_df, aes(sample = .resid)) +
  stat_qq(alpha = 0.3, color = "steelblue") +
  stat_qq_line(color = "tomato") +
  labs(title = "QQ-Plot dos Resíduos",
       x = "Quantis Teóricos", y = "Quantis Empíricos") +
  tema

# Histograma dos resíduos
ggplot(res_df, aes(x = .resid)) +
  geom_histogram(aes(y = after_stat(density)),
                 bins = 40, fill = "steelblue", alpha = 0.7) +
  geom_density(color = "tomato", linewidth = 1) +
  labs(title = "Histograma dos Resíduos",
       x = "Resíduo", y = "Densidade") +
  tema

# 7.2 Homocedasticidade
cat("\n--- Teste de Breusch-Pagan (homocedasticidade) ---\n")
print(bptest(modelo_step))

# Resíduos vs Valores Ajustados
ggplot(res_df, aes(x = .fitted, y = .resid)) +
  geom_point(alpha = 0.3, color = "steelblue") +
  geom_hline(yintercept = 0, color = "tomato", linetype = "dashed") +
  geom_smooth(method = "loess", se = FALSE, color = "darkorange") +
  labs(title = "Resíduos vs Valores Ajustados",
       x = "Valores Ajustados (Ŷ)", y = "Resíduos") +
  tema

# Scale-Location (raiz dos resíduos padronizados)
ggplot(res_df, aes(x = .fitted, y = sqrt(abs(.std.resid)))) +
  geom_point(alpha = 0.3, color = "steelblue") +
  geom_smooth(method = "loess", se = FALSE, color = "darkorange") +
  labs(title = "Scale-Location",
       x = "Valores Ajustados (Ŷ)", y = "√|Resíduos Padronizados|") +
  tema

# 7.3 Multicolinearidade (VIF)
cat("\n--- Fator de Inflação da Variância (VIF) ---\n")
vif_vals <- vif(modelo_step)
vif_df <- data.frame(
  Variavel = names(vif_vals),
  VIF      = round(vif_vals, 3)
) %>% arrange(desc(VIF))

kable(vif_df)

ggplot(vif_df, aes(x = reorder(Variavel, VIF), y = VIF)) +
  geom_col(fill = "steelblue", alpha = 0.8) +
  geom_hline(yintercept = 5,  color = "orange", linetype = "dashed", linewidth = 0.8) +
  geom_hline(yintercept = 10, color = "tomato",  linetype = "dashed", linewidth = 0.8) +
  coord_flip() +
  labs(title = "VIF por Variável (linhas: 5 e 10)",
       x = "", y = "VIF") +
  tema

# 7.4 Observações influentes (Cook's Distance)
cat("\n--- Top 10 observações mais influentes (Cook's D) ---\n")
top_cook <- res_df %>%
  arrange(desc(.cooksd)) %>%
  select(obs, .fitted, .resid, .cooksd, .hat) %>%
  head(10)

kable(top_cook, digits = 4)

ggplot(res_df, aes(x = obs, y = .cooksd)) +
  geom_col(fill = "steelblue", alpha = 0.7) +
  geom_hline(yintercept = 4 / nrow(res_df),
             color = "tomato", linetype = "dashed") +
  labs(title = "Cook's Distance por Observação",
       subtitle = paste0("Limiar: 4/n = ", round(4/nrow(res_df), 4)),
       x = "Observação", y = "Cook's D") +
  tema

# =========================================================
# 8. COMPARAÇÃO COM OS RESULTADOS DO TAGUCHI (P1)
# =========================================================
# No P1, os fatores foram ranqueados por Delta S/N:
#   1º B - Fly Ash    (43,08%)
#   2º C - Water      (34,83%)
#   3º D - Age        (13,15%)
#   4º A - Cement     ( 8,94%)
#
# Aqui comparamos com os coeficientes padronizados da regressão,
# que indicam a importância relativa de cada preditor.

cat("\n--- Coeficientes Padronizados (Beta) ---\n")
Concrete_scaled <- Concrete %>%
  mutate(across(-Strength, scale))

modelo_padronizado <- lm(
  Strength ~ Cement + BlastFurnaceSlag + FlyAsh + Water +
             Superplasticizer + CoarseAggregate + FineAggregate + logAge,
  data = Concrete_scaled
)

beta_df <- tidy(modelo_padronizado) %>%
  filter(term != "(Intercept)") %>%
  select(term, estimate) %>%
  rename(Beta_padronizado = estimate) %>%
  arrange(desc(abs(Beta_padronizado)))

cat("(|Beta| maior = maior importância relativa)\n")
kable(beta_df, digits = 4)

ggplot(beta_df, aes(x = reorder(term, abs(Beta_padronizado)),
                    y = Beta_padronizado,
                    fill = Beta_padronizado > 0)) +
  geom_col(show.legend = FALSE, alpha = 0.85) +
  coord_flip() +
  scale_fill_manual(values = c("TRUE" = "steelblue", "FALSE" = "tomato")) +
  labs(title = "Importância Relativa — Coeficientes Padronizados",
       x = "", y = "Beta padronizado") +
  tema

# =========================================================
# 9. VALORES PREDITOS vs OBSERVADOS
# =========================================================

ggplot(res_df, aes(x = Strength, y = .fitted)) +
  geom_point(alpha = 0.3, color = "steelblue") +
  geom_abline(slope = 1, intercept = 0, color = "tomato",
              linetype = "dashed", linewidth = 1) +
  labs(title = "Valores Observados vs Preditos",
       x = "Strength Observado (MPa)",
       y = "Strength Predito (MPa)") +
  tema

# RMSE e MAE do modelo final
rmse <- sqrt(mean(res_df$.resid^2))
mae  <- mean(abs(res_df$.resid))

cat("\n--- Desempenho Preditivo (Modelo Stepwise) ---\n")
cat("RMSE:", round(rmse, 3), "MPa\n")
cat("MAE :", round(mae,  3), "MPa\n")
cat("R²  :", round(glance_step$r.squared, 4), "\n")
cat("R²aj:", round(glance_step$adj.r.squared, 4), "\n")
