# INSTRUÇÕES DE USO
# 1. Coloque o arquivo "GDP.csv" no mesmo diretório
#    deste script OU ajuste o caminho no read_csv().

# 2. Execute o script completo (Ctrl + Shift + Enter no RStudio).

# 3. O código irá automaticamente:
#    - Instalar e carregar os pacotes necessários
#    - Ler os dados
#    - Executar a análise de Modelos de Espaço de Estados e Filtro de Kalman
#    - Gerar gráficos

# 4. Os resultados serão exibidos diretamente no console e nos plots.

# Observação:
# Não é necessário modificar o código para rodar a análise.

# =====================================================
# ME607 - Séries Temporais - Projeto 1
# Modelos de Espaço de Estados (LLT)
# =====================================================

# -------------------------------
# 0. Pacotes
# -------------------------------

pacotes <- c("readr", "dplyr", "lubridate", "ggplot2", "KFAS", "tseries")

for (p in pacotes) {
  if (!require(p, character.only = TRUE)) {
    install.packages(p)
    library(p, character.only = TRUE)
  }
}

# -------------------------------
# 1. Leitura dos dados
# -------------------------------
ARQUIVO <- "GDP.csv"

df <- read_csv(ARQUIVO)

df <- df %>%
  mutate(observation_date = ymd(observation_date)) %>%
  arrange(observation_date)

# Série log
y <- ts(log(df$GDP), start = c(1947, 1), frequency = 4)

cat("Observações:", length(y), "\n")
cat("Período:", start(y), "até", end(y), "\n")

# -------------------------------
# 2. Modelo LLT
# -------------------------------

modelo <- SSModel(y ~ SSMtrend(degree = 2, Q = list(NA, NA)), H = NA)

fit <- fitSSM(modelo, inits = c(0, 0, 0), method = "BFGS")

modelo_fit <- fit$model

kfs <- KFS(modelo_fit)

cat("\n=== Hiperparâmetros estimados ===\n")
print(exp(fit$optim.out$par))

loglik <- logLik(modelo_fit)
cat("\nLog-verossimilhança =", loglik, "\n")

# -------------------------------
# 3. Diagnósticos
# -------------------------------

resid <- residuals(kfs, type = "recursive")[-(1:2)]

lb <- Box.test(resid, lag = 10, type = "Ljung-Box")
jb <- jarque.bera.test(resid)

cat("\n=== Diagnósticos ===\n")
cat("Ljung-Box: Q =", lb$statistic, " p =", lb$p.value, "\n")
cat("Jarque-Bera: JB =", jb$statistic, " p =", jb$p.value, "\n")

# -------------------------------
# 4. Previsões
# -------------------------------

fc <- predict(modelo_fit, n.ahead = 8, interval = "confidence", level = 0.95)

fc_mean <- exp(fc[, "fit"])
fc_low  <- exp(fc[, "lwr"])
fc_high <- exp(fc[, "upr"])

cat("\n=== Previsões ===\n")
for(i in 1:length(fc_mean)){
  cat(i, "->",
      "ponto =", round(fc_mean[i],2),
      "IC95 = [", round(fc_low[i],2), ",", round(fc_high[i],2), "]\n")
}

# Inclinação anualizada
slope <- kfs$alphahat[,2] * 400

cat("\nTaxa de crescimento final:",
    round(tail(slope,1),2), "% a.a.\n")

# -------------------------------
# 5. Gráficos (AGORA PLOTANDO)
# -------------------------------

df_plot <- data.frame(
  date = df$observation_date,
  GDP = df$GDP,
  slope = slope
)

# 📈 PIB
p1 <- ggplot(df_plot, aes(x = date, y = GDP)) +
  geom_line() +
  labs(title = "PIB nominal dos EUA",
       x = "",
       y = "Bilhões USD")

print(p1)

# 📉 Inclinação
p2 <- ggplot(df_plot, aes(x = date, y = slope)) +
  geom_line() +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title = "Taxa de crescimento suavizada",
       x = "",
       y = "% a.a.")

print(p2)

# 🔍 ACF dos resíduos
acf(resid, main = "ACF dos Resíduos Recursivos")

# -------------------------------
# 6. Previsão (plot)
# -------------------------------

hist <- tail(df_plot, 40)

fc_df <- data.frame(
  date = seq(max(df$observation_date) + months(3),
             by = "3 months",
             length.out = 8),
  mean = fc_mean,
  low = fc_low,
  high = fc_high
)

p3 <- ggplot() +
  geom_line(data = hist, aes(x = date, y = GDP)) +
  geom_line(data = fc_df, aes(x = date, y = mean), linetype = "dashed") +
  geom_ribbon(data = fc_df,
              aes(x = date, ymin = low, ymax = high),
              alpha = 0.2) +
  labs(title = "Previsão do PIB - 8 trimestres à frente",
       x = "",
       y = "PIB (nível)")

print(p3)