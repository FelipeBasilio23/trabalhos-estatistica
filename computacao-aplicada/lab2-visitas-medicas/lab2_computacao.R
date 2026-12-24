# me524 lab 2 poisson inflado em zero por perfil de risco

dados <- read.csv("visitas_medicas.csv")
str(dados)

perfis <- c("baixo", "medio", "alto")
y <- split(dados$visitas, factor(dados$perfil, levels = perfis))
sapply(y, length)
lapply(y, table)

dir.create("figuras", showWarnings = FALSE)
cores <- c("grey40", "steelblue", "tomato")

# a log-verossimilhanca so depende de n, do numero de zeros e da soma das visitas
# entao cada perfil vira uma linha com esses tres numeros e nada mais precisa
# percorrer os dados. cte e a soma de log(y!), que nao depende de p nem de lambda
est <- t(sapply(y, function(v) c(n = length(v), n0 = sum(v == 0), s = sum(v),
                                 cte = sum(lfactorial(v)))))
est

descr <- data.frame(media = sapply(y, mean), variancia = sapply(y, var),
                    zeros = est[, "n0"] / est[, "n"],
                    zeros_poisson = exp(-sapply(y, mean)))
round(descr, 4)

# frequencia observada contra uma poisson com a mesma media
png("figuras/fig_dados.png", width = 1800, height = 620, res = 150)
par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
for (g in perfis) {
  k <- 0:max(y[[g]])
  obs <- tabulate(y[[g]] + 1, length(k)) / est[g, "n"]
  esp <- dpois(k, mean(y[[g]]))
  b <- barplot(obs, names.arg = k, ylim = c(0, max(obs, esp) * 1.15), col = "grey85",
               main = paste("Perfil", g), xlab = "Consultas no ano",
               ylab = "Frequência relativa")
  lines(b, esp, type = "b", pch = 16, col = "tomato")
}
legend("topright", c("Observado", "Poisson, mesma média"), fill = c("grey85", NA),
       border = c("black", NA), col = c(NA, "tomato"), pch = c(NA, 16), lty = c(NA, 1),
       bty = "n")
dev.off()


# modelo zip
# log-verossimilhanca vetorizada em p e lam (serve tambem pra grade do grafico)

loglik <- function(p, lam, e) {
  e[["n0"]] * log(p + (1 - p) * exp(-lam)) +
    (e[["n"]] - e[["n0"]]) * (log(1 - p) - lam) + e[["s"]] * log(lam) - e[["cte"]]
}

# referencia pra conferir os tres metodos: igualando os scores a zero, lambda sai
# da equacao de uma variavel lam / (1 - exp(-lam)) = media dos positivos
# (emv da poisson truncada no zero) e p sai em forma fechada
emv_exato <- function(e) {
  m <- e[["n"]] - e[["n0"]]
  lam <- uniroot(function(l) l / (1 - exp(-l)) - e[["s"]] / m,
                 c(1e-6, 50), tol = 1e-14)$root
  c(p = 1 - m / (e[["n"]] * (1 - exp(-lam))), lam = lam)
}

emv <- t(sapply(perfis, function(g) emv_exato(est[g, ])))
emv

# o zip ajustado reproduz a variancia amostral? Var[Y] = (1 - p) lam (1 + p lam)
cbind(amostral = descr$variancia,
      zip = (1 - emv[, "p"]) * emv[, "lam"] * (1 + emv[, "p"] * emv[, "lam"]))


# parte 1 otimizacao numerica

# 1.1 optim
# p = plogis(a) e lam = exp(b) deixam a e b livres na reta toda
nll <- function(par, e) -loglik(plogis(par[1]), exp(par[2]), e)

inicios <- expand.grid(a = c(-4, 0, 4), b = log(c(0.2, 2, 20)))

roda_optim <- function(e) {
  r <- apply(inicios, 1, function(st) {
    f <- optim(st, nll, e = e, method = "BFGS", control = list(reltol = 1e-12))
    c(p = plogis(f$par[[1]]), lam = exp(f$par[[2]]), loglik = -f$value,
      conv = f$convergence, iter = f$counts[[2]])
  })
  data.frame(p_ini = plogis(inicios$a), lam_ini = exp(inicios$b), t(r))
}

fits_optim <- lapply(perfis, function(g) roda_optim(est[g, ]))
names(fits_optim) <- perfis
fits_optim

# os nove inicios chegam no mesmo ponto? maior distancia ate o emv exato
sapply(perfis, function(g) max(abs(as.matrix(fits_optim[[g]][, c("p", "lam")]) -
                                     rep(emv[g, ], each = nrow(inicios)))))

emv_optim <- t(sapply(fits_optim, function(f) unlist(f[which.max(f$loglik), c("p", "lam", "loglik")])))
emv_optim

# 1.2 newton-raphson
# derivadas em forma fechada, com q = exp(-lam) e pi0 = p + (1 - p) q = P(Y = 0)

score <- function(p, lam, e) {
  m <- e[["n"]] - e[["n0"]]
  q <- exp(-lam)
  pi0 <- p + (1 - p) * q
  c(e[["n0"]] * (1 - q) / pi0 - m / (1 - p),
    -e[["n0"]] * (1 - p) * q / pi0 - m + e[["s"]] / lam)
}

# componentes da hessiana, vetorizados pra poder varrer uma grade
hess_comp <- function(p, lam, e) {
  m <- e[["n"]] - e[["n0"]]
  q <- exp(-lam)
  pi0 <- p + (1 - p) * q
  list(pp = -e[["n0"]] * (1 - q)^2 / pi0^2 - m / (1 - p)^2,
       pl = e[["n0"]] * q / pi0^2,
       ll = e[["n0"]] * p * (1 - p) * q / pi0^2 - e[["s"]] / lam^2)
}

hessiana <- function(p, lam, e) with(hess_comp(p, lam, e), matrix(c(pp, pl, pl, ll), 2))

# hpp e sempre negativo, entao a hessiana e negativa definida se e so se o
# determinante for positivo. fora dessa regiao a funcao nao e concava
concava <- function(p, lam, e) with(hess_comp(p, lam, e), pp * ll - pl^2 > 0)

# hessiana no emv: autovalores negativos e erro padrao assintotico
for (g in perfis) {
  H <- hessiana(emv[g, "p"], emv[g, "lam"], est[g, ])
  print(g)
  print(eigen(H)$values)
  print(sqrt(diag(solve(-H))))
}

# fracao da grade em que a log-verossimilhanca nao e concava
pg <- seq(0.005, 0.995, length.out = 200)
lg <- seq(0.05, 10, length.out = 200)
sapply(perfis, function(g) mean(!outer(pg, lg, concava, e = est[g, ])))

newton <- function(e, p, lam, iter = 10) {
  traj <- matrix(NA, iter + 1, 4, dimnames = list(0:iter, c("p", "lam", "loglik", "norma_score")))
  for (k in 0:iter) {
    if (k > 0) {
      th <- c(p, lam) - solve(hessiana(p, lam, e), score(p, lam, e))
      p <- th[1]
      lam <- th[2]
    }
    # passo que sai do espaco parametrico encerra o metodo
    if (!(p > 0 && p < 1 && lam > 0)) {
      traj[k + 1, 1:2] <- c(p, lam)
      break
    }
    traj[k + 1, ] <- c(p, lam, loglik(p, lam, e), sqrt(sum(score(p, lam, e)^2)))
  }
  traj
}

# ponto inicial pelos momentos: E[Y] = (1 - p) lam e Var[Y] = E[Y] (1 + p lam)
momentos <- function(v) {
  lam <- var(v) / mean(v) + mean(v) - 1
  c(p = 1 - mean(v) / lam, lam = lam)
}
ini_mom <- t(sapply(y, momentos))
ini_mom

nr <- lapply(perfis, function(g) newton(est[g, ], ini_mom[g, "p"], ini_mom[g, "lam"]))
names(nr) <- perfis
nr

# diferenca final para o emv exato e para o optim
t(sapply(perfis, function(g) c(nr[[g]][11, 1:2] - emv[g, ],
                               nr[[g]][11, 1:2] - emv_optim[g, 1:2])))

# bacia de atracao: de quais pontos iniciais as 10 iteracoes chegam no emv
grade <- expand.grid(p = seq(0.05, 0.95, by = 0.05), lam = seq(0.25, 10, by = 0.25))

chega <- function(e, alvo) {
  apply(grade, 1, function(st) {
    fim <- newton(e, st[[1]], st[[2]])[11, ]
    !is.na(fim[["loglik"]]) && max(abs(fim[1:2] - alvo)) < 1e-6
  })
}
bacia <- sapply(perfis, function(g) chega(est[g, ], emv[g, ]))
colMeans(bacia)

# um inicio ruim pra ilustrar a falha
nr_ruim <- lapply(perfis, function(g) newton(est[g, ], 0.9, 8))
names(nr_ruim) <- perfis
nr_ruim

# fundo cinza: hessiana nao negativa definida. pontos azuis: inicios de onde
# o newton chega no emv em 10 iteracoes. curvas: niveis da log-verossimilhanca
png("figuras/fig_newton.png", width = 1800, height = 720, res = 150)
par(mfrow = c(1, 3), mar = c(4, 4, 3, 1), oma = c(2.5, 0, 0, 0))
for (g in perfis) {
  z <- outer(pg, lg, loglik, e = est[g, ])
  nc <- !outer(pg, lg, concava, e = est[g, ])
  image(pg, lg, nc, col = c("white", "grey80"), xlab = "p", ylab = expression(lambda),
        main = paste("Perfil", g))
  niveis <- max(z) - c(1, 5, 20, 50, 100, 200, 400)
  contour(pg, lg, z, levels = niveis, drawlabels = FALSE, add = TRUE, col = "grey45")
  points(grade$p[bacia[, g]], grade$lam[bacia[, g]], pch = 16, cex = 0.45, col = "steelblue")
  points(ini_mom[g, "p"], ini_mom[g, "lam"], pch = 17, cex = 1.3, col = "tomato")
  points(emv[g, "p"], emv[g, "lam"], pch = 19, cex = 1)
  box()
}
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot.new()
legend("bottom", c("Hessiana não negativa definida", "Início de onde o Newton converge",
                   "Início pelos momentos", "EMV"),
       pch = c(15, 16, 17, 19), col = c("grey80", "steelblue", "tomato", "black"),
       horiz = TRUE, bty = "n", cex = 0.9)
dev.off()


# parte 2 algoritmo em
# o peso de um y positivo e zero e o de um y nulo e o mesmo pra todos os zeros,
# entao o passo e calcula um numero so e o passo m usa n0, n e s

em <- function(e, p = 0.5, lam = 1, tol = 1e-12, max_iter = 5000) {
  ll <- loglik(p, lam, e)
  for (k in 1:max_iter) {
    # passo e
    w0 <- p / (p + (1 - p) * exp(-lam))
    # passo m
    p <- e[["n0"]] * w0 / e[["n"]]
    lam <- e[["s"]] / (e[["n"]] - e[["n0"]] * w0)
    ll[k + 1] <- loglik(p, lam, e)
    if (ll[k + 1] - ll[k] < tol) break
  }
  list(p = p, lam = lam, loglik = ll, iter = k)
}

fits_em <- lapply(perfis, function(g) em(est[g, ]))
names(fits_em) <- perfis

emv_em <- t(sapply(fits_em, function(f) c(p = f$p, lam = f$lam, loglik = tail(f$loglik, 1),
                                          iter = f$iter)))
emv_em
emv_em[, c("p", "lam")] - emv

# o em nunca diminui a verossimilhanca
sapply(fits_em, function(f) min(diff(f$loglik)))

# taxa de convergencia: razao entre distancias sucessivas ate o maximo
sapply(perfis, function(g) {
  d <- max(fits_em[[g]]$loglik) - fits_em[[g]]$loglik
  d <- d[d > 1e-9]
  median(tail(d, -1) / head(d, -1))
})

png("figuras/fig_em.png", width = 1800, height = 1150, res = 150)
par(mfrow = c(2, 3), mar = c(4, 4.5, 3, 1))
for (g in perfis) {
  ll <- fits_em[[g]]$loglik
  plot(seq_along(ll) - 1, ll, type = "b", pch = 16, cex = 0.6, xlab = "Iteração",
       ylab = "Log-verossimilhança", main = paste("Perfil", g))
  abline(h = max(ll), lty = 2, col = "tomato")
}
for (g in perfis) {
  ll <- fits_em[[g]]$loglik
  d <- max(ll) - ll
  i <- d > 1e-10
  plot((seq_along(ll) - 1)[i], log10(d[i]), type = "b", pch = 16, cex = 0.6,
       xlab = "Iteração", ylab = expression(log[10](hat(l) - l^(t))),
       main = paste("Distância ao máximo, perfil", g))
}
dev.off()


# parte 3 gibbs sampler
# todas as cadeias de todos os perfis andam juntas: rbinom, rbeta e rgamma aceitam
# vetores de parametros, entao cada iteracao atualiza as 9 cadeias de uma vez.
# entre os n0 zeros, cada z e bernoulli com a mesma probabilidade, entao a soma
# dos z (a unica coisa que as condicionais de p e lambda usam) e binomial(n0, .)
# p ~ beta(1, 1) e lambda ~ gamma(1, 0.01) na parametrizacao de taxa

n_iter <- 10000
burn <- 2000
n_cad <- 3
cad <- rep(perfis, each = n_cad)
p_ini <- rep(c(0.05, 0.5, 0.95), length(perfis))
lam_ini <- rep(c(0.5, 3, 10), length(perfis))

gibbs <- function(n_iter, p, lam, a = 1, b = 1, alfa = 1, beta = 0.01) {
  n <- est[cad, "n"]
  n0 <- est[cad, "n0"]
  s <- est[cad, "s"]
  k <- length(cad)
  sp <- sl <- matrix(NA, n_iter, k, dimnames = list(NULL, cad))
  for (t in 1:n_iter) {
    z <- rbinom(k, n0, p / (p + (1 - p) * exp(-lam)))
    p <- rbeta(k, a + z, b + n - z)
    lam <- rgamma(k, shape = alfa + s, rate = beta + n - z)
    sp[t, ] <- p
    sl[t, ] <- lam
  }
  list(p = sp, lam = sl)
}

set.seed(238550)
cadeias <- gibbs(n_iter, p_ini, lam_ini)

pos <- (burn + 1):n_iter
resumo <- function(x) c(media = mean(x), mediana = median(x), quantile(x, c(.025, .975)))

post_p <- t(sapply(perfis, function(g) resumo(cadeias$p[pos, cad == g])))
post_lam <- t(sapply(perfis, function(g) resumo(cadeias$lam[pos, cad == g])))
post_p
post_lam

# diagnosticos: r-hat de gelman-rubin, tamanho efetivo e autocorrelacao
rhat <- function(x) {
  n <- nrow(x)
  B <- n * var(colMeans(x))
  W <- mean(apply(x, 2, var))
  sqrt(((n - 1) / n * W + B / n) / W)
}

# soma as autocorrelacoes ate a primeira negativa
ess <- function(x) {
  r <- acf(x, lag.max = 100, plot = FALSE)$acf[-1]
  corte <- which(r < 0)[1]
  if (!is.na(corte)) r <- r[seq_len(corte - 1)]
  length(x) / (1 + 2 * sum(r))
}

diag_mcmc <- t(sapply(perfis, function(g) {
  xp <- cadeias$p[pos, cad == g]
  xl <- cadeias$lam[pos, cad == g]
  c(rhat_p = rhat(xp), rhat_lam = rhat(xl),
    ess_p = sum(apply(xp, 2, ess)), ess_lam = sum(apply(xl, 2, ess)),
    acf1_p = mean(apply(xp, 2, function(v) cor(v[-1], v[-length(v)]))),
    acf1_lam = mean(apply(xl, 2, function(v) cor(v[-1], v[-length(v)]))),
    cor_p_lam = cor(c(xp), c(xl)))
}))
round(diag_mcmc, 4)

# onde cada cadeia esta nas primeiras iteracoes
cadeias$p[1:5, ]
cadeias$lam[1:5, ]

png("figuras/fig_traco.png", width = 1800, height = 1100, res = 150)
par(mfrow = c(2, 3), mar = c(4, 4.5, 3, 1))
for (par_nome in c("p", "lam")) {
  for (g in perfis) {
    x <- cadeias[[par_nome]][, cad == g]
    lim <- range(x[pos, ])
    lim <- lim + c(-1, 1) * 0.4 * diff(lim)
    matplot(x, type = "l", lty = 1, col = adjustcolor(cores, 0.6), ylim = lim,
            xlab = "Iteração", ylab = if (par_nome == "p") "p" else expression(lambda),
            main = paste("Perfil", g))
    abline(v = burn, lty = 2)
  }
}
dev.off()

png("figuras/fig_traco_inicio.png", width = 1800, height = 1100, res = 150)
par(mfrow = c(2, 3), mar = c(4, 4.5, 3, 1))
for (par_nome in c("p", "lam")) {
  for (g in perfis) {
    x <- rbind(if (par_nome == "p") p_ini[cad == g] else lam_ini[cad == g],
               cadeias[[par_nome]][1:30, cad == g])
    matplot(0:30, x, type = "b", pch = 16, cex = 0.5, lty = 1, col = cores,
            xlab = "Iteração", ylab = if (par_nome == "p") "p" else expression(lambda),
            main = paste("Perfil", g))
  }
}
legend("topright", paste("Cadeia", 1:3), col = cores, lty = 1, pch = 16, bg = "white", cex = 0.8)
dev.off()

png("figuras/fig_posteriori.png", width = 1800, height = 1100, res = 150)
par(mfrow = c(2, 3), mar = c(4, 4.5, 3, 1))
for (par_nome in c("p", "lam")) {
  for (g in perfis) {
    x <- cadeias[[par_nome]][pos, cad == g]
    hist(x, breaks = 50, freq = FALSE, col = "grey85", border = "white",
         xlab = if (par_nome == "p") "p" else expression(lambda), ylab = "Densidade",
         main = paste("Perfil", g))
    q <- if (par_nome == "p") post_p[g, ] else post_lam[g, ]
    abline(v = q[3:4], lty = 3)
    abline(v = q[["mediana"]], lwd = 2)
    abline(v = emv[g, par_nome], lwd = 2, lty = 2, col = "tomato")
  }
}
legend("topright", c("Mediana a posteriori", "IC 95%", "EMV"), lty = c(1, 3, 2),
       lwd = c(2, 1, 2), col = c("black", "black", "tomato"), bg = "white", cex = 0.8)
dev.off()

# comparacao final dos tres metodos
comp <- data.frame(
  perfil = rep(perfis, 2),
  parametro = rep(c("p", "lambda"), each = 3),
  optim = c(emv_optim[, "p"], emv_optim[, "lam"]),
  em = c(emv_em[, "p"], emv_em[, "lam"]),
  mediana_post = c(post_p[, "mediana"], post_lam[, "mediana"]),
  ic_inf = c(post_p[, "2.5%"], post_lam[, "2.5%"]),
  ic_sup = c(post_p[, "97.5%"], post_lam[, "97.5%"])
)
comp

# erro padrao assintotico do emv, pra comparar com a largura do intervalo
ep_emv <- t(sapply(perfis, function(g) sqrt(diag(solve(-hessiana(emv[g, "p"], emv[g, "lam"], est[g, ]))))))
dimnames(ep_emv) <- list(perfis, c("p", "lam"))
ep_emv
cbind(emv - 1.96 * ep_emv, emv + 1.96 * ep_emv)


# parte 4 aplicacao
# E[Y] = (1 - p) lam, custo de 250 por consulta e lucro alvo de 100 por cliente

valor <- function(p, lam) 250 * (1 - p) * lam + 100

# a posteriori do valor sai direto das amostras
valor_post <- t(sapply(perfis, function(g) {
  v <- valor(cadeias$p[pos, cad == g], cadeias$lam[pos, cad == g])
  c(mediana = median(v), quantile(v, c(.025, .975)))
}))

tab_valor <- data.frame(
  perfil = perfis,
  optim = valor(emv_optim[, "p"], emv_optim[, "lam"]),
  em = valor(emv_em[, "p"], emv_em[, "lam"]),
  gibbs = valor(post_p[, "mediana"], post_lam[, "mediana"]),
  gibbs_post = valor_post[, "mediana"],
  ic_inf = valor_post[, "2.5%"],
  ic_sup = valor_post[, "97.5%"],
  media_amostral = 250 * sapply(y, mean) + 100,
  row.names = perfis
)
tab_valor

# metodos mal convergidos
# optim_falso: para em p perto de zero e ainda devolve convergence = 0
# optim_5_iter: interrompido depois de 5 iteracoes
# em_1_iter: em com uma iteracao so
# no emv (1 - p) lam e exatamente a media amostral, e o passo m do em ja garante
# isso depois da primeira iteracao, entao o valor dele sai certo mesmo longe do emv
cenarios <- function(g) {
  e <- est[g, ]
  fa <- optim(c(4, log(0.2)), nll, e = e, method = "BFGS", control = list(reltol = 1e-12))
  fb <- optim(c(0, log(20)), nll, e = e, method = "BFGS", control = list(maxit = 5))
  fc <- em(e, max_iter = 1)
  pars <- rbind(emv = emv[g, ],
                optim_falso = c(plogis(fa$par[[1]]), exp(fa$par[[2]])),
                optim_5_iter = c(plogis(fb$par[[1]]), exp(fb$par[[2]])),
                em_1_iter = c(fc$p, fc$lam))
  p <- pars[, 1]
  lam <- pars[, 2]
  data.frame(perfil = g, metodo = rownames(pars), p, lam, valor = valor(p, lam),
             dp_custo = 250 * sqrt((1 - p) * lam * (1 + p * lam)),
             p_zero = p + (1 - p) * exp(-lam), row.names = NULL)
}
mal <- do.call(rbind, lapply(perfis, cenarios))

# diferenca no faturamento de uma carteira de 400 clientes por perfil
mal$erro_carteira <- (mal$valor - rep(tab_valor$optim, each = 4)) * 400
mal


# versoes
sessionInfo()
