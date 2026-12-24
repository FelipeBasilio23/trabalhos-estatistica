# INSTRUÇÕES DE USO
# 1. Coloque o arquivo "USCarrier_Traffic_20260531184457.csv" no mesmo diretório
#    deste script OU ajuste o caminho na variável ARQUIVO abaixo.
#
# 2. Execute o script completo (Ctrl + Shift + Enter no RStudio).
#
# 3. O código irá automaticamente:
#    - Instalar e carregar os pacotes necessários
#    - Ler os dados
#    - Executar análise exploratória (gráficos, FAC/FACP, sazonalidade)
#    - Aplicar testes de raiz unitária (ADF)
#    - Estimar e comparar modelos SARIMA
#    - Realizar diagnóstico dos resíduos
#    - Gerar previsão contrafactual para 2020–2023
#
# 4. Os resultados são exibidos no console e nos painéis de gráficos.
#
# Observação:
# Não é necessário modificar o código para rodar a análise.

# =====================================================
# ME607 - Séries Temporais - Projeto 2
# Modelos SARIMA Sazonais
# Série: Passageiros Domésticos EUA (BTS) 2010–2023
# =====================================================

# 0. Pacotes

pacotes <- c("readr", "dplyr", "lubridate", "ggplot2",
             "forecast", "tseries", "scales", "gridExtra")

for (p in pacotes) {
  if (!require(p, character.only = TRUE)) {
    install.packages(p)
    library(p, character.only = TRUE)
  }
}

# 1. Leitura e preparação dos dados

ARQUIVO <- "USCarrier_Traffic_20260531184457.csv"

df_raw <- read_csv(ARQUIVO)

# Renomeia colunas para facilitar o uso
colnames(df_raw) <- c("periodo", "passageiros")

# Converte passageiros de milhares para milhões
df_raw <- df_raw %>%
  mutate(
    data = my(periodo),               # e.g. "January 2010" -> Date
    passageiros_M = passageiros / 1e3 # milhares → milhões
  ) %>%
  arrange(data)

print(nrow(df_raw))
print(c(min(df_raw$data), max(df_raw$data)))

# 2. Estatísticas descritivas

df_completo <- df_raw
df_precovid <- df_raw %>% filter(data < as.Date("2020-01-01"))

cv <- function(x) sd(x) / mean(x) * 100

desc <- function(s) {
  data.frame(
    n      = length(s),
    Minimo = round(min(s), 1),
    Maximo = round(max(s), 1),
    Media  = round(mean(s), 1),
    DP     = round(sd(s), 1),
    CV     = round(cv(s), 1)
  )
}

print(rbind(
  Completo_2010_2023 = desc(df_completo$passageiros_M),
  PreCOVID_2010_2019 = desc(df_precovid$passageiros_M)
))

# 3. Construção das séries temporais

# Série completa (original e log)
y_completo <- ts(df_completo$passageiros_M,
                 start = c(2010, 1), frequency = 12)
y_log_completo <- log(y_completo)

# Série pré-COVID para estimação do modelo
y_precovid <- ts(df_precovid$passageiros_M,
                 start = c(2010, 1), frequency = 12)
y_log <- log(y_precovid)

# 4. Análise Exploratória — Figura 1: Série original e log

df_plot_pre <- df_precovid %>%
  mutate(log_pass = log(passageiros_M))

p1a <- ggplot(df_plot_pre, aes(x = data, y = passageiros_M)) +
  geom_line(color = "#2166AC", linewidth = 0.8) +
  labs(
    title = "Passageiros Domésticos EUA — Escala Original (2010–2019)",
    subtitle = "Fonte: Bureau of Transportation Statistics (BTS)",
    x = NULL,
    y = "Passageiros (milhões)"
  ) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  theme_bw(base_size = 11)

p1b <- ggplot(df_plot_pre, aes(x = data, y = log_pass)) +
  geom_line(color = "#D6604D", linewidth = 0.8) +
  labs(
    title = expression("Transformação Logarítmica  " * y[t] == log(X[t])),
    x = NULL,
    y = "log(Passageiros)"
  ) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  theme_bw(base_size = 11)

grid.arrange(p1a, p1b, nrow = 2)

# 5. Análise Exploratória — Figura 2: FAC e Perfil Sazonal

par(mfrow = c(1, 2))

acf(y_log, lag.max = 48,
    main = expression("FAC de  " * y[t] == log(X[t])),
    xlab = "Defasagem (meses)", ylab = "ACF",
    col = "#2166AC")

# Perfil sazonal: cada ano como uma linha
df_sazonal <- df_plot_pre %>%
  mutate(mes = month(data), ano = factor(year(data)))

palette_anos <- colorRampPalette(c("#AEDAED", "#08306B"))(10)

p_saz <- ggplot(df_sazonal, aes(x = mes, y = passageiros_M,
                                group = ano, color = ano)) +
  geom_line(linewidth = 0.8) +
  scale_color_manual(values = palette_anos, name = "Ano") +
  scale_x_continuous(breaks = 1:12,
                     labels = c("Jan","Fev","Mar","Abr","Mai","Jun",
                                "Jul","Ago","Set","Out","Nov","Dez")) +
  labs(
    title = "Perfil Sazonal por Ano (2010–2019)",
    x = "Mês", y = "Passageiros (milhões)"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "right")

print(p_saz)

par(mfrow = c(1, 1))

# 6. Testes de Raiz Unitária (ADF)

adf_nivel   <- adf.test(y_log)
adf_d1      <- adf.test(diff(y_log, differences = 1))
adf_d1_D1   <- adf.test(diff(diff(y_log, lag = 12), differences = 1))

adf_tab <- data.frame(
  Serie    = c("y_t (sem dif.)", "∇y_t (d=1)", "∇∇12 y_t (d=D=1)"),
  Estat    = round(c(adf_nivel$statistic, adf_d1$statistic, adf_d1_D1$statistic), 3),
  p_valor  = round(c(adf_nivel$p.value, adf_d1$p.value, adf_d1_D1$p.value), 3)
)
print(adf_tab)

# 7. Identificação — Figura 3: FAC e FACP da série diferenciada

y_diff <- diff(diff(y_log, lag = 12), differences = 1)

par(mfrow = c(2, 1))
acf(y_diff,  lag.max = 48,
    main = expression("FAC de  " * nabla * nabla[12] * y[t]),
    xlab = "Defasagem", ylab = "ACF", col = "#2166AC")
pacf(y_diff, lag.max = 48,
     main = expression("FACP de  " * nabla * nabla[12] * y[t]),
     xlab = "Defasagem", ylab = "PACF", col = "#D6604D")
par(mfrow = c(1, 1))

# 8. Estimação dos modelos SARIMA

# Modelo principal: SARIMA(1,1,1)(1,1,1)_12
mod1 <- Arima(y_log,
              order    = c(1, 1, 1),
              seasonal = list(order = c(1, 1, 1), period = 12),
              method   = "ML")

# Modelo alternativo: "airline model" SARIMA(0,1,1)(0,1,1)_12
mod2 <- Arima(y_log,
              order    = c(0, 1, 1),
              seasonal = list(order = c(0, 1, 1), period = 12),
              method   = "ML")

print(summary(mod1))
print(summary(mod2))

# Tabela comparativa AIC / BIC
comp_tab <- data.frame(
  Modelo = c("SARIMA(1,1,1)(1,1,1)_12", "SARIMA(0,1,1)(0,1,1)_12"),
  AIC    = round(c(mod1$aic, mod2$aic), 2),
  BIC    = round(c(mod1$bic, mod2$bic), 2)
)
print(comp_tab)

# 9. Diagnóstico dos Resíduos — Figura 4

resid_pad <- residuals(mod1) / sqrt(mod1$sigma2)

# Testes formais
lb12 <- Box.test(residuals(mod1), lag = 12, type = "Ljung-Box", fitdf = 4)
lb24 <- Box.test(residuals(mod1), lag = 24, type = "Ljung-Box", fitdf = 4)
jb   <- jarque.bera.test(residuals(mod1))

print(lb12)
print(lb24)
print(jb)

# Gráficos diagnósticos
df_resid <- data.frame(
  t     = time(residuals(mod1)),
  resid = as.numeric(resid_pad)
)

pr1 <- ggplot(df_resid, aes(x = t, y = resid)) +
  geom_line(color = "#555555") +
  geom_hline(yintercept = c(-2, 0, 2), linetype = c("dashed","solid","dashed"),
             color = c("red","black","red")) +
  labs(title = "Resíduos Padronizados", x = "Tempo", y = "Resíduo") +
  theme_bw(base_size = 10)

pr2 <- ggplot(df_resid, aes(sample = resid)) +
  stat_qq(color = "#2166AC") + stat_qq_line(color = "red") +
  labs(title = "QQ-Plot dos Resíduos", x = "Quantis Teóricos", y = "Quantis Amostrais") +
  theme_bw(base_size = 10)

pr3 <- ggplot(df_resid, aes(x = resid)) +
  geom_histogram(aes(y = after_stat(density)), bins = 20,
                 fill = "#AEC7E8", color = "white") +
  stat_function(fun = dnorm, color = "red", linewidth = 0.9) +
  labs(title = "Histograma dos Resíduos", x = "Resíduo", y = "Densidade") +
  theme_bw(base_size = 10)

grid.arrange(pr1, pr2, pr3, nrow = 2,
             layout_matrix = rbind(c(1,1), c(2,3)))

# FAC dos resíduos (base R para manter o mesmo padrão do P1)
acf(residuals(mod1), lag.max = 36,
    main = "FAC dos Resíduos — SARIMA(1,1,1)(1,1,1)_12",
    col = "#2166AC")

# 10. Previsão Contrafactual 2020–2023 — Figura 5

n_ahead <- 48   # Jan/2020 a Dez/2023

fc_log <- forecast(mod1, h = n_ahead, level = 95)

# Reverter log para escala original (milhões de passageiros)
fc_mean <- exp(fc_log$mean)
fc_low  <- exp(fc_log$lower[, 1])
fc_high <- exp(fc_log$upper[, 1])

# Datas das previsões
datas_fc <- seq(as.Date("2020-01-01"), by = "month", length.out = n_ahead)

df_fc <- data.frame(
  data  = datas_fc,
  media = as.numeric(fc_mean),
  low   = as.numeric(fc_low),
  high  = as.numeric(fc_high)
)

# Dados observados para o período completo
df_obs_full <- df_raw %>%
  mutate(tipo = ifelse(data < as.Date("2020-01-01"), "pré-COVID", "observado"))

# Tabela 2020
df_2020 <- df_fc %>%
  filter(format(data, "%Y") == "2020") %>%
  left_join(df_raw %>% select(data, passageiros_M), by = "data") %>%
  mutate(impacto = passageiros_M - media)

print(df_2020)
print(c(Total_previsto  = sum(df_2020$media),
        Total_observado = sum(df_2020$passageiros_M, na.rm = TRUE),
        Impacto_total   = sum(df_2020$impacto, na.rm = TRUE)))

# Figura 5
covid_ini <- as.Date("2020-03-01")
covid_fim <- as.Date("2021-09-30")

p_fc <- ggplot() +
  # Região COVID
  annotate("rect",
           xmin = covid_ini, xmax = covid_fim,
           ymin = -Inf, ymax = Inf,
           fill = "#FF7F00", alpha = 0.15) +
  annotate("text", x = covid_ini + 90, y = 15,
           label = "Choque COVID-19", color = "#B85C00", size = 3.2) +
  # Série observada completa
  geom_line(data = df_obs_full,
            aes(x = data, y = passageiros_M),
            color = "#2166AC", linewidth = 0.8) +
  # IC 95 %
  geom_ribbon(data = df_fc,
              aes(x = data, ymin = low, ymax = high),
              fill = "#F4A582", alpha = 0.45) +
  # Previsão contrafactual
  geom_line(data = df_fc,
            aes(x = data, y = media),
            color = "#D6604D", linewidth = 0.9, linetype = "dashed") +
  labs(
    title    = "Previsão Contrafactual: SARIMA(1,1,1)(1,1,1)₁₂  —  2020–2023",
    subtitle = "Linha azul = observado  |  Linha vermelha tracejada = contrafactual  |  Faixa rosa = IC 95%",
    x = NULL,
    y = "Passageiros (milhões)",
    caption = "Fonte: BTS — Bureau of Transportation Statistics"
  ) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  theme_bw(base_size = 11)

print(p_fc)