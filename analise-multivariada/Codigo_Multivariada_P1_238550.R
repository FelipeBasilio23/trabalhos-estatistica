# cran: robustbase gridExtra
#
# INSTRUÇÕES DE USO
# 1. Não é necessário nenhum arquivo externo. Os dados são lidos pela internet
#    (seção 1), direto do arquivo de dados do pacote mclust no espelho do
#    CRAN no GitHub (github.com/cran), com a versão do pacote fixada (6.1.3).
#
# 2. Reinicie o R antes de rodar (Session > Restart R) e execute o script
#    completo (Ctrl + Shift + Enter no RStudio).
#
# 3. O código irá automaticamente:
#    - Instalar e carregar os pacotes necessários
#    - Ler os dados e produzir estatísticas descritivas
#    - Executar análise exploratória (perfis por grupo, correlações)
#    - Calcular a distância de Mahalanobis clássica e a robusta (MCD)
#    - Comparar três pontos de corte (qui-quadrado, Beta exata, Monte Carlo)
#    - Construir o distance-distance plot e os QQ-plots
#    - Analisar cada grupo separadamente (contaminação vs. heterogeneidade)
#    - Simular o colapso do estimador clássico sob contaminação crescente
#    - Avaliar a sensibilidade do MCD à escolha de h
#
# 4. Os resultados são exibidos no console e nos painéis de gráficos.
#
# Observação:
# Não é necessário modificar o código para rodar a análise. A seção 11
# (simulação) é a mais lenta; para um teste rápido, mude TESTE_RAPIDO para TRUE.

# =====================================================
# ME731 - Análise Multivariada - Projeto 1
# Distância de Mahalanobis: estimadores clássicos e robustos
# Dados: 200 cédulas suíças de 1000 francos, 6 medidas (mm)
# Fonte: Flury & Riedwyl (1988), ISBN 978-0-412-30020-2
# =====================================================

# 0. Pacotes

pacotes <- c("robustbase", "ggplot2", "scales", "gridExtra")

for (p in pacotes) {
  if (!require(p, character.only = TRUE)) {
    install.packages(p, repos = "https://cloud.r-project.org")
    library(p, character.only = TRUE)
  }
}

set.seed(238550)       # a calibração Monte Carlo e a simulação usam aleatoriedade
TESTE_RAPIDO <- FALSE  # TRUE reduz as réplicas de simulação para testar o script

# 1. Leitura e preparação dos dados

#    Arquivo de dados que acompanha o pacote mclust (objeto "banknote"),
#    lido do espelho do CRAN no GitHub. A versão 6.1.3 está fixada no link,
#    então o arquivo não muda com novas versões do pacote.
URL_DADOS <- "https://raw.githubusercontent.com/cran/mclust/6.1.3/data/banknote.txt"

df_raw <- read.table(URL_DADOS, header = TRUE, stringsAsFactors = FALSE)

# Conferência da leitura: 200 cédulas, status + 6 medidas
stopifnot(nrow(df_raw) == 200, ncol(df_raw) == 7)
colnames(df_raw) <- c("status", "comprimento", "borda_esq", "borda_dir",
                      "margem_inf", "margem_sup", "diagonal")

df_raw$status <- factor(df_raw$status,
                        levels = c("genuine", "counterfeit"),
                        labels = c("genuína", "falsificada"))

X <- as.matrix(df_raw[, -1])
status <- df_raw$status
n <- nrow(X)
p <- ncol(X)

print(c(n = n, p = p))
print(table(status))

print(c(n_maior_30 = n >= 30, p_maior_4 = p >= 4, n_maior_p = n > p))

# 2. Estatísticas descritivas

cv <- function(x) sd(x) / mean(x) * 100

desc <- function(s) {
  data.frame(
    n      = length(s),
    Minimo = round(min(s), 2),
    Maximo = round(max(s), 2),
    Media  = round(mean(s), 2),
    DP     = round(sd(s), 3),
    CV     = round(cv(s), 2)
  )
}

desc_tab <- do.call(rbind, lapply(colnames(X), function(v) desc(X[, v])))
rownames(desc_tab) <- colnames(X)
print(desc_tab)

print(round(cor(X), 3))

# 3. Análise Exploratória — Figura 1: perfis por grupo e correlações

vars <- colnames(df_raw)[-1]
df_longo <- data.frame(
  status   = rep(df_raw$status, times = length(vars)),
  variavel = rep(vars, each = nrow(df_raw)),
  valor    = unlist(df_raw[, vars], use.names = FALSE)
)

p1a <- ggplot(df_longo, aes(x = variavel, y = valor, fill = status)) +
  geom_boxplot(outlier.size = 0.9, linewidth = 0.4) +
  scale_fill_manual(values = c("#2166AC", "#D6604D"), name = NULL) +
  labs(
    title    = "Distribuição das Seis Medidas por Tipo de Cédula",
    subtitle = "Fonte: Flury & Riedwyl (1988) — cédulas suíças de 1000 francos",
    x = NULL,
    y = "Medida (mm)"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "top",
        axis.text.x = element_text(angle = 25, hjust = 1))

df_cor <- as.data.frame(as.table(cor(X)))
colnames(df_cor) <- c("v1", "v2", "r")

p1b <- ggplot(df_cor, aes(x = v1, y = v2, fill = r)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(r, 2)), size = 2.8) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#D6604D",
                       midpoint = 0, limits = c(-1, 1), name = "r") +
  labs(
    title = "Matriz de Correlação — justifica o uso de S^-1",
    x = NULL, y = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

grid.arrange(p1a, p1b, nrow = 2)

# 4. Distância de Mahalanobis clássica

mu_cl <- colMeans(X)
S_cl  <- cov(X)
d2_cl <- mahalanobis(X, center = mu_cl, cov = S_cl)

print(summary(d2_cl))

# 5. Distância robusta — MCD (Rousseeuw & Van Driessen, 1999)

fit_mcd <- covMcd(X, alpha = 0.75, nsamp = "deterministic")
d2_rob  <- fit_mcd$mah

print(c(h_escolhido = length(fit_mcd$best)))
print(summary(d2_rob))

# 6. Pontos de corte

alpha_corte <- 0.025

corte_chi2 <- qchisq(1 - alpha_corte, df = p)
corte_beta <- ((n - 1)^2 / n) * qbeta(1 - alpha_corte, p / 2, (n - p - 1) / 2)

calibra_mc <- function(n, p, B = 500, prob = 1 - alpha_corte) {
  qc <- qr <- numeric(B)
  for (b in seq_len(B)) {
    Z <- matrix(rnorm(n * p), n, p)
    qc[b] <- quantile(mahalanobis(Z, colMeans(Z), cov(Z)), prob)
    qr[b] <- quantile(covMcd(Z, alpha = 0.75, nsamp = "deterministic")$mah, prob)
  }
  c(classica = mean(qc), robusta = mean(qr))
}

B_mc <- if (TESTE_RAPIDO) 20 else 500
cortes_mc <- calibra_mc(n, p, B = B_mc)

corte_tab <- data.frame(
  Regra = c("Qui-quadrado (p gl)", "Beta exata — Wilks (clássica)",
            "Monte Carlo (clássica)", "Monte Carlo (robusta)"),
  Corte = round(c(corte_chi2, corte_beta,
                  cortes_mc["classica"], cortes_mc["robusta"]), 3)
)
print(corte_tab)

# Comentário esperado no relatório: o corte qui-quadrado fica ABAIXO do
# calibrado para a distância robusta, ou seja, acusa pontos limpos em excesso.

# 7. Quantos pontos cada regra sinaliza

sinal_tab <- data.frame(
  Regra = c("clássica + qui-quadrado", "clássica + Beta", "clássica + MC",
            "robusta + qui-quadrado",  "robusta + MC"),
  Sinalizados = c(sum(d2_cl  > corte_chi2),
                  sum(d2_cl  > corte_beta),
                  sum(d2_cl  > cortes_mc["classica"]),
                  sum(d2_rob > corte_chi2),
                  sum(d2_rob > cortes_mc["robusta"]))
)
print(sinal_tab)

# 8. Figura 2: Distance-distance plot (Rousseeuw & Van Zomeren, 1990)

mascarados <- which(d2_rob > cortes_mc["robusta"] &
                      d2_cl  <= cortes_mc["classica"])

df_dd <- data.frame(
  obs     = seq_len(n),
  classica = sqrt(d2_cl),
  robusta  = sqrt(d2_rob),
  status   = status,
  mascara  = seq_len(n) %in% mascarados
)

lim <- range(c(df_dd$classica, df_dd$robusta))

p_dd <- ggplot(df_dd, aes(x = classica, y = robusta)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = sqrt(cortes_mc["robusta"]),  color = "#D6604D") +
  geom_vline(xintercept = sqrt(cortes_mc["classica"]), color = "#D6604D") +
  geom_hline(yintercept = sqrt(corte_chi2), color = "#F4A582", linetype = "dotted") +
  geom_point(aes(color = status, shape = status), size = 1.9, alpha = 0.85) +
  geom_text(data = subset(df_dd, mascara), aes(label = obs),
            hjust = -0.35, size = 2.6, color = "black") +
  scale_color_manual(values = c("#2166AC", "#D6604D"), name = NULL) +
  scale_shape_manual(values = c(1, 17), name = NULL) +
  coord_equal(xlim = lim, ylim = lim) +
  labs(
    title    = "Distance-Distance Plot — Clássica vs. MCD",
    subtitle = paste0("Linhas vermelhas = corte Monte Carlo  |  ",
                      "Linha pontilhada = corte qui-quadrado  |  ",
                      "Diagonal tracejada = concordância"),
    x = "Distância de Mahalanobis clássica",
    y = "Distância de Mahalanobis robusta (MCD)"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "top")

print(p_dd)

cat("Observações mascaradas (a robusta sinaliza, a clássica não):\n")
print(mascarados)

# 9. Figura 3: QQ-plots de D^2 contra quantis qui-quadrado

q_teor <- qchisq(ppoints(n), df = p)

df_qq <- data.frame(
  teorico   = rep(q_teor, 2),
  amostral  = c(sort(d2_cl), sort(d2_rob)),
  estimador = rep(c("Clássica", "Robusta (MCD)"), each = n)
)

p_qq <- ggplot(df_qq, aes(x = teorico, y = amostral)) +
  geom_point(color = "#2166AC", size = 1.4, alpha = 0.8) +
  geom_abline(slope = 1, intercept = 0, color = "#D6604D", linewidth = 0.8) +
  facet_wrap(~ estimador, scales = "free_y") +
  labs(
    title = expression("QQ-Plot de  " * D^2 * "  contra quantis " * chi[p]^2),
    x = "Quantis teóricos", y = expression(D^2 * " ordenada")
  ) +
  theme_bw(base_size = 11)

print(p_qq)

# 10. Figura 4: Análise por grupo

df_grupo <- do.call(rbind, lapply(levels(status), function(g) {
  Xg <- X[status == g, , drop = FALSE]
  data.frame(
    status   = factor(g, levels = levels(status)),
    classica = sqrt(mahalanobis(Xg, colMeans(Xg), cov(Xg))),
    robusta  = sqrt(covMcd(Xg, alpha = 0.75, nsamp = "deterministic")$mah)
  )
}))

p_grupo <- ggplot(df_grupo, aes(x = classica, y = robusta)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
  geom_point(color = "#2166AC", size = 1.6, alpha = 0.8) +
  facet_wrap(~ status, scales = "free") +
  labs(
    title    = "Distâncias Estimadas Dentro de Cada Grupo",
    subtitle = "Dispersão acentuada no grupo falsificado sugere sub-estrutura, não contaminação",
    x = "Distância clássica", y = "Distância robusta (MCD)"
  ) +
  theme_bw(base_size = 11)

print(p_grupo)

# 11. Figura 5: Simulação — colapso do estimador clássico

simula <- function(eps, n = 200, p = 6, desloc = 8, R = 100, alpha = 0.75) {
  out <- matrix(NA_real_, R, 4,
                dimnames = list(NULL, c("det_cl", "fp_cl", "det_rb", "fp_rb")))
  k <- floor(eps * n)
  for (r in seq_len(R)) {
    Z <- matrix(rnorm(n * p), n, p)
    contaminado <- rep(FALSE, n)
    if (k > 0) {
      idx <- seq_len(k)
      Z[idx, 1] <- Z[idx, 1] + desloc
      contaminado[idx] <- TRUE
    }
    sc <- mahalanobis(Z, colMeans(Z), cov(Z)) > corte_chi2
    sr <- covMcd(Z, alpha = alpha, nsamp = "deterministic")$mah > corte_chi2
    out[r, ] <- c(
      if (k > 0) mean(sc[contaminado]) else NA_real_,
      mean(sc[!contaminado]),
      if (k > 0) mean(sr[contaminado]) else NA_real_,
      mean(sr[!contaminado])
    )
  }
  colMeans(out, na.rm = TRUE)
}

grade_eps <- c(0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40)
R_sim <- if (TESTE_RAPIDO) 10 else 100

res_sim <- data.frame(eps = grade_eps,
                      t(sapply(grade_eps, simula, R = R_sim)))
print(round(res_sim, 3))

df_sim <- data.frame(
  eps       = rep(res_sim$eps, 2),
  taxa      = c(res_sim$det_cl, res_sim$det_rb),
  estimador = factor(rep(c("Clássica", "Robusta (MCD)"), each = nrow(res_sim)),
                     levels = c("Clássica", "Robusta (MCD)"))
)

p_sim <- ggplot(df_sim, aes(x = eps, y = taxa,
                            color = estimador, shape = estimador)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.4) +
  geom_vline(xintercept = 0.25, linetype = "dotted", color = "grey30") +
  annotate("text", x = 0.25, y = 0.6, hjust = 1.05, size = 3.2,
           color = "grey30", label = "ponto de ruptura\ndo MCD (alpha = 0,75)") +
  scale_color_manual(values = c("#2166AC", "#D6604D"), name = NULL) +
  scale_shape_manual(values = c(16, 17), name = NULL) +
  scale_y_continuous(limits = c(0, 1), labels = percent_format(accuracy = 1)) +
  scale_x_continuous(labels = percent_format(accuracy = 1)) +
  labs(
    title    = "Mascaramento: Taxa de Detecção sob Contaminação Crescente",
    subtitle = "Corte qui-quadrado a 97,5% | contaminação deslocada em 8 DP na primeira coordenada",
    x = "Fração de contaminação (eps)", y = "Taxa de detecção"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "top")

print(p_sim)

# 12. Sensibilidade à escolha de h

alphas <- c(0.50, 0.60, 0.75, 0.90)

sens_tab <- data.frame(
  alpha       = alphas,
  h           = sapply(alphas, h.alpha.n, n = n, p = p),  # h usado pelo covMcd
  Ruptura_pct = round((1 - alphas) * 100, 1),
  Sinalizados = sapply(alphas, function(a)
    sum(covMcd(X, alpha = a, nsamp = "deterministic")$mah > corte_chi2))
)
print(sens_tab)

p_sens <- ggplot(sens_tab, aes(x = alpha, y = Sinalizados)) +
  geom_line(color = "#2166AC", linewidth = 0.9) +
  geom_point(color = "#D6604D", size = 3) +
  labs(
    title    = "Sensibilidade do MCD à Escolha de h",
    subtitle = "Número de observações sinalizadas em função da fração retida",
    x = expression(alpha ~ " (fração h/n)"), y = "Observações sinalizadas"
  ) +
  theme_bw(base_size = 11)

print(p_sens)

# 13. Medidas complementares

# faixa mínimo-máximo de dois conjuntos de valores
faixa <- function(...) {
  m <- rbind(...)
  colnames(m) <- c("min", "max")
  m
}

# MCD: h = observações usadas pelo MCD; obs_peso_1 = observações com peso 1
# na estimativa reponderada
sinal_rob <- which(d2_rob > cortes_mc["robusta"])
print(c(h = length(fit_mcd$best), obs_peso_1 = sum(fit_mcd$mcd.wt)))

# média das distâncias clássicas ao quadrado e seu valor esperado p(n-1)/n
print(c(media_D2_classica = mean(d2_cl), p_n1_sobre_n = p * (n - 1) / n))

# observações sinalizadas pela robusta: quantidade e menor/maior D^2 robusta
print(c(n_sinalizadas = length(sinal_rob), D2_min = min(d2_rob[sinal_rob]),
        D2_max = max(d2_rob)))

# observações sinalizadas pela clássica (corte qui-quadrado), por tipo de
# cédula, e se todas também são sinalizadas pela robusta
sinal_cl <- which(d2_cl > corte_chi2)
print(list(classica_genuinas = sinal_cl[status[sinal_cl] == "genuína"],
           classica_falsificadas = sinal_cl[status[sinal_cl] == "falsificada"],
           todas_na_robusta = all(sinal_cl %in% sinal_rob)))

# observações abaixo dos dois cortes: quantas são e razão mediana entre a
# distância robusta e a clássica
regulares <- which(d2_cl <= corte_chi2 & d2_rob <= corte_chi2)
print(c(n_regulares = length(regulares),
        razao_mediana = median(sqrt(d2_rob[regulares]) / sqrt(d2_cl[regulares]))))

# observações mascaradas: quantidade por tipo de cédula e faixa de D^2
print(table(status[mascarados]))
print(faixa(classica = range(d2_cl[mascarados]),
            robusta  = range(d2_rob[mascarados])))

# distâncias calculadas dentro de cada grupo: correlação entre a clássica e
# a robusta e número de observações sinalizadas por cada uma
print(do.call(rbind, lapply(levels(status), function(g) {
  dg <- df_grupo[df_grupo$status == g, ]
  data.frame(grupo = g,
             correlacao = cor(dg$classica, dg$robusta),
             sinaliz_classica = sum(dg$classica^2 > corte_chi2),
             sinaliz_robusta = sum(dg$robusta^2 > corte_chi2))
})))

# falsificadas com distância robusta maior que 6: faixa das duas distâncias,
# quantas são e quantas delas são mascaradas
dg <- df_grupo[df_grupo$status == "falsificada", ]
bloco <- dg$robusta > 6
print(faixa(classica = range(dg$classica[bloco]),
            robusta  = range(dg$robusta[bloco])))
print(c(n_bloco = sum(bloco),
        mascaradas_no_bloco = sum(mascarados %in% which(status == "falsificada")[bloco])))

# mascaradas com número entre 101 e 200 (cédulas falsificadas) e total
print(c(mascaradas_101_200 = sum(mascarados >= 101 & mascarados <= 200),
        mascaradas_total = length(mascarados)))

# diferença percentual entre o corte qui-quadrado e o Monte Carlo da
# clássica, e razão n/p
print(c(variacao_cortes_pct = unname((corte_chi2 - cortes_mc["classica"]) / corte_chi2 * 100),
        n_sobre_p = n / p))

# 14. Reprodutibilidade

print(sessionInfo())