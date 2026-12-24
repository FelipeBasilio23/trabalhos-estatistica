# cran: haven psych heplots
#
# ME731 - Análise Multivariada - Projeto 2
# Felipe Basilio da Silva Santos - RA 238550
# Dados: Doshi & Hauser (2024), https://doi.org/10.5061/dryad.qfttdz0pm
# Não é necessário nenhum arquivo externo. Os dados são lidos pela internet
# (seção 1), de uma cópia dos arquivos originais do Dryad (licença CC0)
# hospedada no GitHub. As figuras são salvas na pasta figuras/.

# ---- 0. Pacotes ----------------------------------------------------------

for (pacote in c("haven", "psych", "heplots")) {
  if (!require(pacote, character.only = TRUE)) {
    install.packages(pacote, repos = "https://cloud.r-project.org")
    library(pacote, character.only = TRUE)
  }
}

dir.create("figuras", showWarnings = FALSE)
if (dev.cur() == 1) dev.new()
dev.control("enable")   # necessário para o dev.copy() salvar as figuras


# ---- 1. Leitura dos dados ------------------------------------------------

# Arquivos already_processed_data/creators.dta e evaluators_stories.dta do
# Dryad, copiados para o GitHub. O código do commit no link fixa a versão,
# então os arquivos lidos não mudam.
URL_BASE <- "https://raw.githubusercontent.com/FelipeBasilio23/me731-p2-dados-238550/5d58255f1b6a14d35602e59bc17e1454fc27c6ca/"

escritores <- as.data.frame(zap_labels(read_dta(paste0(URL_BASE, "creators.dta"))))
avaliacoes <- as.data.frame(zap_labels(read_dta(paste0(URL_BASE, "evaluators_stories.dta"))))

# Conferência da leitura: 293 escritores e 3.600 avaliações
stopifnot(nrow(escritores) == 293, nrow(avaliacoes) == 3600)

itens <- c(novo        = "eval_novel",
           original    = "eval_original",
           raro        = "eval_rare",
           adequado    = "eval_appropriate",
           viavel      = "eval_feasible",
           publicavel  = "eval_publishable",
           agradavel   = "eval_tt_enjoyed",
           bem_escrito = "eval_tt_well_written",
           entediante  = "eval_tt_boring",
           engracado   = "eval_tt_funny",
           reviravolta = "eval_tt_twist",
           expectativa = "eval_tt_future")

# Mantém as 293 histórias do artigo e tira a média das notas por história
avaliacoes <- avaliacoes[avaliacoes$story_id %in% escritores$story_id, ]
medias <- aggregate(avaliacoes[, itens],
                    by = list(story_id = avaliacoes$story_id), FUN = mean)
names(medias) <- c("story_id", names(itens))

dados <- merge(escritores[, c("story_id", "condition", "sim_cstories", "used_ai")],
               medias, by = "story_id")
dados$condicao <- factor(dados$condition, levels = 1:3,
                         labels = c("Só humano", "1 ideia IA", "5 ideias IA"))

X <- as.matrix(dados[, names(itens)])

dim(X)
table(dados$condicao)

nrow(avaliacoes)
length(unique(avaliacoes$eval_id))
summary(as.vector(table(avaliacoes$story_id)))

table(dados$condicao, usou_ia = dados$used_ai)

cores <- c("grey50", "steelblue", "tomato")


# ---- 2. Estatística descritiva -------------------------------------------

descritiva <- data.frame(Media  = colMeans(X),
                         DP     = apply(X, 2, sd),
                         Minimo = apply(X, 2, min),
                         Maximo = apply(X, 2, max))
round(descritiva, 2)

medias_cond <- aggregate(X, by = list(condicao = dados$condicao), FUN = mean)
medias_cond[, -1] <- round(medias_cond[, -1], 2)
medias_cond

dp_cond <- aggregate(X, by = list(condicao = dados$condicao), FUN = sd)
dp_cond[, -1] <- round(dp_cond[, -1], 2)
dp_cond

# Figura 1
matplot(t(as.matrix(medias_cond[, -1])), type = "b", pch = 16, lty = 1,
        col = cores, xaxt = "n", xlab = "", ylab = "Nota média (1 a 9)",
        main = "Perfil médio das notas por condição")
axis(1, at = 1:12, labels = names(itens), las = 2, cex.axis = 0.8)
legend("topright", legend = levels(dados$condicao), col = cores,
       pch = 16, lty = 1, bty = "n")
dev.copy(pdf, "figuras/fig1.pdf", width = 8, height = 5.5); dev.off()


# ---- 3. Correlações e adequação à análise fatorial -----------------------

R <- cor(X)
round(R, 2)

# Figura 2
cor.plot(R, numbers = TRUE, main = "Correlações entre os 12 itens",
         cex = 0.6, las = 2)
dev.copy(pdf, "figuras/fig2.pdf", width = 7, height = 7); dev.off()

KMO(R)
cortest.bartlett(R, n = nrow(X))


# ---- 4. Componentes principais -------------------------------------------

pca <- prcomp(X, scale. = TRUE)
summary(pca)

autovalores <- pca$sdev^2
round(autovalores, 3)
sum(autovalores > 1)   # critério de Kaiser

# Figura 3
plot(autovalores, type = "b", pch = 16, xlab = "Componente",
     ylab = "Autovalor", main = "Scree plot")
abline(h = 1, lty = 2, col = "red")
dev.copy(pdf, "figuras/fig3.pdf", width = 7, height = 5); dev.off()

round(pca$rotation[, 1:2], 3)

# Figura 4
plot(pca$x[, 1], pca$x[, 2], col = cores[dados$condicao], pch = 16,
     xlab = "CP1", ylab = "CP2",
     main = "Histórias nos dois primeiros componentes")
legend("topright", legend = levels(dados$condicao), col = cores,
       pch = 16, bty = "n")
dev.copy(pdf, "figuras/fig4.pdf", width = 7, height = 6); dev.off()


# ---- 5. Análise fatorial -------------------------------------------------

af <- factanal(X, factors = 2, rotation = "varimax", scores = "regression")
print(af, cutoff = 0.4, digits = 2)
round(1 - af$uniquenesses, 2)   # comunalidades

# Promax: correlação entre os fatores ("Factor Correlations")
af_promax <- factanal(X, factors = 2, rotation = "promax")
print(af_promax, cutoff = 0.4, digits = 2)

# Identifica os fatores pela carga em "publicavel" (Qualidade) e "raro"
# (Novidade) e fixa o sinal dos escores
cargas <- unclass(af$loadings)
fator_qualidade <- which.max(abs(cargas["publicavel", ]))
fator_novidade  <- 3 - fator_qualidade

dados$Qualidade <- af$scores[, fator_qualidade] * sign(cargas["publicavel", fator_qualidade])
dados$Novidade  <- af$scores[, fator_novidade]  * sign(cargas["raro", fator_novidade])

# Figura 5
par(mfrow = c(1, 2))
boxplot(Qualidade ~ condicao, data = dados, col = cores, xlab = "",
        main = "Fator Qualidade")
boxplot(Novidade ~ condicao, data = dados, col = cores, xlab = "",
        main = "Fator Novidade")
dev.copy(pdf, "figuras/fig5.pdf", width = 8, height = 4.5); dev.off()
par(mfrow = c(1, 1))


# ---- 6. MANOVA -----------------------------------------------------------

# Pillai é o teste principal (robusto à falta de normalidade)
manova_itens <- manova(X ~ condicao, data = dados)
summary(manova_itens, test = "Pillai")
summary(manova_itens, test = "Wilks")

F2 <- as.matrix(dados[, c("Qualidade", "Novidade")])
manova_fatores <- manova(F2 ~ condicao, data = dados)
summary(manova_fatores, test = "Pillai")
summary(manova_fatores, test = "Wilks")

# ANOVA por fator e comparações de Tukey
summary.aov(manova_fatores)
aggregate(cbind(Qualidade, Novidade) ~ condicao, data = dados, FUN = mean)
TukeyHSD(aov(Qualidade ~ condicao, data = dados))
TukeyHSD(aov(Novidade ~ condicao, data = dados))

# Pressupostos: M de Box (covariâncias iguais) e Mardia (normalidade)
boxM(X, dados$condicao)
boxM(F2, dados$condicao)
mardia(residuals(manova_itens), plot = FALSE)
mardia(residuals(manova_fatores), plot = FALSE)


# ---- 7. Similaridade de texto entre as histórias -------------------------

aggregate(sim_cstories ~ condicao, data = dados, FUN = mean)
aggregate(sim_cstories ~ condicao, data = dados, FUN = sd)

summary(aov(sim_cstories ~ condicao, data = dados))
TukeyHSD(aov(sim_cstories ~ condicao, data = dados))

# Figura 6
boxplot(sim_cstories ~ condicao, data = dados, col = cores, xlab = "",
        ylab = "Similaridade com as outras histórias",
        main = "Similaridade de texto por condição")
dev.copy(pdf, "figuras/fig6.pdf", width = 7, height = 5); dev.off()


# ---- 8. Versões -----------------------------------------------------------

sessionInfo()