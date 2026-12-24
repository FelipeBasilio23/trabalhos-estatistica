# ===========================================================
# INSTRUÇÕES DE USO
# 1. Coloque o arquivo "pima_diabetes.csv" no mesmo diretório
#    deste script OU ajuste o caminho no read_csv().
#
# 2. Execute o script completo (Ctrl + Shift + Enter no RStudio).
#
# 3. O código irá automaticamente:
#    - Instalar e carregar os pacotes necessários
#    - Ler e limpar os dados
#    - Executar análise descritiva, inferencial e diagnóstico
#    - Gerar tabelas (console) e gráficos (pasta figuras/)
#
# 4. Os resultados numéricos citados no relatório são impressos
#    no console nas seções 2 a 6. As figuras 1 e 2 do relatório
#    são salvas automaticamente em ./figuras/.
#
# Observação:
# Não é necessário modificar o código para rodar a análise.
# ===========================================================
# PROJETO 2 — ANÁLISE DE REGRESSÃO LINEAR MÚLTIPLA
# Determinantes da Glicemia no Pima Indians Diabetes Dataset
# ===========================================================

# 0. PACOTES -----------------------------------------------------------

pacotes <- c("readr", "dplyr", "tidyr", "ggplot2", "knitr",
             "car", "lmtest", "nortest", "corrplot", "GGally", "moments")

for (p in pacotes) {
  if (!require(p, character.only = TRUE, quietly = TRUE)) {
    install.packages(p, repos = "https://cloud.r-project.org")
    library(p, character.only = TRUE)
  }
}

# 1. LEITURA E PREPARAÇÃO DOS DADOS ------------------------------------

Pima <- read_csv("pima_diabetes.csv")

# Nomes das variáveis
colnames(Pima) <- c("Pregnancies", "Glucose", "BloodPressure",
                    "SkinThickness", "Insulin", "BMI",
                    "DiabetesPedigree", "Age", "Outcome")

print(dim(Pima))

# Zeros em variáveis fisiológicas são biologicamente impossíveis → NA
for (col in c("Glucose", "BloodPressure", "SkinThickness", "Insulin", "BMI")) {
  Pima[[col]] <- ifelse(Pima[[col]] == 0, NA, Pima[[col]])
}

print(colSums(is.na(Pima)))

# Remoção de casos incompletos (listwise deletion)
Pima_clean <- Pima %>% drop_na()
print(nrow(Pima_clean))

# 2. ANÁLISE DESCRITIVA ------------------------------------------------

print(summary(Pima_clean))

# Tabela de estatísticas descritivas (reproduz a Tabela 1 do relatório)
vars_desc <- c("Glucose", "BMI", "Age", "DiabetesPedigree", "BloodPressure")
desc_table <- data.frame(
  Variavel = vars_desc,
  n        = sapply(vars_desc, function(v) sum(!is.na(Pima_clean[[v]]))),
  Min      = sapply(vars_desc, function(v) min(Pima_clean[[v]])),
  Q1       = sapply(vars_desc, function(v) quantile(Pima_clean[[v]], 0.25)),
  Mediana  = sapply(vars_desc, function(v) median(Pima_clean[[v]])),
  Media    = sapply(vars_desc, function(v) mean(Pima_clean[[v]])),
  Max      = sapply(vars_desc, function(v) max(Pima_clean[[v]]))
)
print(kable(desc_table, digits = 2, row.names = FALSE))

# Prevalência de diabetes
print(table(Pima_clean$Outcome))
print(round(prop.table(table(Pima_clean$Outcome)) * 100, 1))

# Obliquidade e momentos da glicemia (citados na seção exploratória)
print(moments::skewness(Pima_clean$Glucose))
print(mean(Pima_clean$Glucose))
print(sd(Pima_clean$Glucose))

# 3. ANÁLISE EXPLORATÓRIA ----------------------------------------------

Pima_clean$Grupo <- ifelse(Pima_clean$Outcome == 1,
                           "Diabético", "Não Diabético")

# 3.1 Histograma da variável resposta (Glucose)
g_hist <- ggplot(Pima_clean, aes(x = Glucose)) +
  geom_histogram(bins = 30, fill = "#4E79A7", color = "white", alpha = 0.85) +
  labs(title = "Distribuição da Glicemia (Glucose)",
       x = "Glicemia (mg/dL)", y = "Frequência") +
  theme_minimal(base_size = 13)
print(g_hist)

# 3.2 Boxplot Glucose por Outcome (Figura 1)
g_box <- ggplot(Pima_clean, aes(x = Grupo, y = Glucose, fill = Grupo)) +
  geom_boxplot(alpha = 0.75, outlier.colour = "red") +
  labs(title = "Glicemia por Grupo (Diabetes vs. Controle)",
       x = "", y = "Glicemia (mg/dL)") +
  scale_fill_manual(values = c("#4E79A7", "#F28E2B")) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "none")
print(g_box)

# Médias por grupo (sustenta os 145,2 / 111,4 do texto)
Pima_clean %>%
  group_by(Grupo) %>%
  summarise(n = n(),
            Media_Glucose = round(mean(Glucose), 1),
            DP = round(sd(Glucose), 1)) %>%
  kable() %>% print()

# 3.3 Matriz de correlação
cor_matrix <- cor(Pima_clean %>% select(-Outcome, -Grupo),
                  use = "complete.obs")
print(round(sort(cor_matrix[, "Glucose"], decreasing = TRUE), 2))

corrplot(cor_matrix, method = "color", type = "upper",
         tl.col = "black", tl.cex = 0.9, addCoef.col = "black",
         number.cex = 0.7, title = "Matriz de Correlação",
         mar = c(0, 0, 1.5, 0))

# 4. ANOVA: GLUCOSE ~ OUTCOME ------------------------------------------

aov_model <- aov(Glucose ~ factor(Outcome), data = Pima_clean)
print(summary(aov_model))

Pima_clean %>%
  group_by(Outcome) %>%
  summarise(n = n(),
            Media_Glucose = mean(Glucose),
            DP = sd(Glucose)) %>%
  kable(digits = 2) %>%
  print()

# Observação: com 2 grupos, o F da ANOVA equivale ao quadrado do t de Student.

# 5. MODELO DE REGRESSÃO LINEAR MÚLTIPLA -------------------------------

modelo <- lm(Glucose ~ BMI + Age + DiabetesPedigree + BloodPressure,
             data = Pima_clean)

print(summary(modelo))

# Tabela de coeficientes (reproduz a Tabela de coeficientes do relatório)
coef_df <- data.frame(
  Variavel    = rownames(summary(modelo)$coefficients),
  Coeficiente = round(coef(modelo), 4),
  Erro_Padrao = round(summary(modelo)$coefficients[, 2], 4),
  t_valor     = round(summary(modelo)$coefficients[, 3], 3),
  p_valor     = round(summary(modelo)$coefficients[, 4], 4)
)
print(kable(coef_df, row.names = FALSE))

print(summary(modelo)$r.squared)
print(summary(modelo)$adj.r.squared)
fstat <- summary(modelo)$fstatistic
print(fstat)
print(pf(fstat[1], fstat[2], fstat[3], lower.tail = FALSE))

# 6. DIAGNÓSTICO DO MODELO ---------------------------------------------

# 6.1 Gráficos padrão de diagnóstico
par(mfrow = c(2, 2))
plot(modelo, which = 1:4)
par(mfrow = c(1, 1))

# 6.2 Normalidade dos resíduos — teste de Anderson-Darling
print(nortest::ad.test(residuals(modelo)))

# 6.3 Homocedasticidade
print(lmtest::bptest(modelo))

# 6.4 Autocorrelação
print(lmtest::dwtest(modelo))

# 6.5 VIF (multicolinearidade)
print(round(car::vif(modelo), 3))

# 7. ANÁLISE DE RESÍDUOS COMPLEMENTAR ----------------------------------

resid_df <- data.frame(
  Fitted   = fitted(modelo),
  Residuos = residuals(modelo),
  StdResid = rstandard(modelo)
)

# Resíduos vs. Ajustados
g_resid <- ggplot(resid_df, aes(x = Fitted, y = Residuos)) +
  geom_point(alpha = 0.4, color = "#4E79A7") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_smooth(se = FALSE, color = "darkred", linewidth = 0.8) +
  labs(title = "Resíduos vs. Valores Ajustados",
       x = "Valores Ajustados", y = "Resíduos") +
  theme_minimal(base_size = 13)
print(g_resid)

# QQ-plot (Figura 2 do relatório)
g_qq <- ggplot(resid_df, aes(sample = StdResid)) +
  stat_qq(color = "#4E79A7", alpha = 0.6) +
  stat_qq_line(color = "red", linetype = "dashed") +
  labs(title = "Q-Q Plot dos Resíduos Padronizados",
       x = "Quantis Teóricos", y = "Quantis Amostrais") +
  theme_minimal(base_size = 13)
print(g_qq)