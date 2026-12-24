# me524 lab 1 brasileirao 2026 por monte carlo

jogos <- read.csv("brasileirao_2026.csv", encoding = "UTF-8")
str(jogos)

times <- sort(unique(c(jogos$time_mandante, jogos$time_visitante)))
n_times <- length(times)
times
n_times

# indice inteiro no lugar do nome deixa o resto todo vetorizado
jogos$im <- match(jogos$time_mandante, times)
jogos$iv <- match(jogos$time_visitante, times)

feito <- !is.na(jogos$gols_mandante) & !is.na(jogos$gols_visitante)
jogados <- jogos[feito, ]
restantes <- jogos[!feito, ]
nrow(jogados)
nrow(restantes)

# tapply sozinho perde o time que nao aparece no subconjunto
soma <- function(idx, x, n = n_times) {
  s <- numeric(n)
  tmp <- tapply(x, idx, sum)
  s[as.integer(names(tmp))] <- tmp
  s
}


# classificacao
# desempate na ordem pontos vitorias saldo gols pro

classificacao <- function(dados, nomes = times) {
  dados <- dados[!is.na(dados$gols_mandante) & !is.na(dados$gols_visitante), ]
  n <- length(nomes)
  
  # cada jogo entra duas vezes, uma do ponto de vista de cada time
  i <- match(c(dados$time_mandante, dados$time_visitante), nomes)
  gp <- c(dados$gols_mandante, dados$gols_visitante)
  gc <- c(dados$gols_visitante, dados$gols_mandante)
  
  tab <- data.frame(
    time = nomes,
    J = tabulate(i, n),
    V = soma(i, gp > gc, n),
    E = soma(i, gp == gc, n),
    D = soma(i, gp < gc, n),
    GP = soma(i, gp, n),
    GC = soma(i, gc, n)
  )
  tab$SG <- tab$GP - tab$GC
  tab$P <- 3 * tab$V + tab$E
  
  tab <- tab[order(-tab$P, -tab$V, -tab$SG, -tab$GP), ]
  data.frame(pos = 1:n, tab, row.names = NULL)
}

tabela_atual <- classificacao(jogos)
tabela_atual


# theta e phi
# media de gols marcados e sofridos por jogo
# a tabela atual ja tem jogos e gols pro e contra

atual <- tabela_atual[match(times, tabela_atual$time), ]
theta <- atual$GP / atual$J
phi <- atual$GC / atual$J

parametros <- data.frame(time = times, jogos = atual$J, theta, phi)
parametros[order(-parametros$theta), ]


# simulacao
# as taxas nao mudam entre replicas entao sorteia todos os jogos de todas as
# replicas numa matriz jogos x replicas, em blocos pra nao pesar na memoria
# as matrizes indicadoras levam o resultado de cada jogo pro total de cada time
# num produto so e so os resumos ficam guardados

ri <- restantes$im
rv <- restantes$iv
Am <- diag(n_times)[, ri]
Av <- diag(n_times)[, rv]

simula <- function(B, theta, phi, lam_m = NULL, lam_v = NULL, bloco = 1000) {
  # o modelo com fator casa (extra) ja manda as taxas prontas
  if (is.null(lam_m)) lam_m <- (theta[ri] + phi[rv]) / 2
  if (is.null(lam_v)) lam_v <- (theta[rv] + phi[ri]) / 2
  R <- length(ri)
  
  n_camp <- n_reb <- numeric(n_times)
  n_desemp <- 0
  pts_camp <- numeric(B)
  # q5 e q6: quantas vezes cada pontuacao final saiu e quantas deu titulo ou queda
  # 114 pontos no maximo mais a posicao do zero
  n_pts <- camp_pts <- reb_pts <- numeric(115)
  
  for (k in seq(1, B, by = bloco)) {
    b <- min(bloco, B - k + 1)
    
    Gm <- matrix(rpois(R * b, lam_m), nrow = R)
    Gv <- matrix(rpois(R * b, lam_v), nrow = R)
    vm <- Gm > Gv
    vv <- Gv > Gm
    em <- Gm == Gv
    
    P <- atual$P + Am %*% (3 * vm + em) + Av %*% (3 * vv + em)
    V <- atual$V + Am %*% vm + Av %*% vv
    GP <- atual$GP + Am %*% Gm + Av %*% Gv
    GC <- atual$GC + Am %*% Gv + Av %*% Gm
    
    # uma chave so pra ordenar pelos quatro criterios de uma vez
    # os pesos nao deixam um criterio invadir o outro e o total fica abaixo de 2^53
    chave <- P * 1e12 + V * 1e8 + (GP - GC + 500) * 1e4 + GP
    pos <- apply(-chave, 2, rank, ties.method = "first")
    camp <- pos == 1
    reb <- pos >= n_times - 3
    
    n_camp <- n_camp + rowSums(camp)
    n_reb <- n_reb + rowSums(reb)
    
    # titulo no desempate quando 2 ou mais times fecham com a maior pontuacao
    top <- apply(P, 2, max)
    n_desemp <- n_desemp + sum(colSums(P == rep(top, each = n_times)) >= 2)
    pts_camp[k:(k + b - 1)] <- top
    
    n_pts <- n_pts + tabulate(P + 1, 115)
    camp_pts <- camp_pts + tabulate(P[camp] + 1, 115)
    reb_pts <- reb_pts + tabulate(P[reb] + 1, 115)
  }
  
  list(p_camp = n_camp / B, p_reb = n_reb / B, p_desemp = n_desemp / B,
       pts_camp = pts_camp, n_pts = n_pts, camp_pts = camp_pts, reb_pts = reb_pts)
}

set.seed(238550)
B <- 20000
sim <- simula(B, theta, phi)


# respostas

ep <- function(p, n) sqrt(p * (1 - p) / n)

# q1
p1 <- data.frame(time = times, prob_titulo = sim$p_camp, se = ep(sim$p_camp, B))
p1 <- p1[order(-p1$prob_titulo), ]
p1

# margem de baixo maior pra caber o nome inteiro dos times
op <- par(mar = c(9, 4, 3, 1))
barplot(head(p1$prob_titulo, 8) * 100,
        names.arg = head(p1$time, 8), las = 2,
        main = "Probabilidade de ser campeao (%)",
        ylab = "%")
par(op)

# q2
p2 <- data.frame(time = times, prob_rebaix = sim$p_reb, se = ep(sim$p_reb, B))
p2 <- p2[order(-p2$prob_rebaix), ]
p2

op <- par(mar = c(9, 4, 3, 1))
barplot(head(p2$prob_rebaix, 8) * 100,
        names.arg = head(p2$time, 8), las = 2,
        main = "Probabilidade de rebaixamento (%)",
        ylab = "%")
par(op)

# q3
sim$p_desemp
ep(sim$p_desemp, B)

# q4
media <- mean(sim$pts_camp)
ep_media <- sd(sim$pts_camp) / sqrt(B)
media
ep_media
media + c(-1, 1) * 1.96 * ep_media

quantile(sim$pts_camp, c(.025, .5, .975))

hist(sim$pts_camp, breaks = 30,
     main = "Pontuacao do campeao (simulada)",
     xlab = "Pontos")
abline(v = media, lwd = 2)

# q5 e q6
# prob condicional a pontuacao final: entre os pares time x replica que fecharam
# com p pontos em quantos o time foi campeao (ou escapou da queda)
# so vale pontuacao com pelo menos n_min casos e o corte tem que valer pra toda
# pontuacao acima dele senao um p baixo passa so por ruido

pts_necessarios <- function(n, n_ev, alvo, n_min = 50) {
  pontos <- seq_along(n) - 1
  ok <- n >= n_min
  prob <- ifelse(ok, n_ev / n, NA)
  ultima_falha <- max(which(ok & prob < alvo), 0)
  i <- which(ok & seq_along(n) > ultima_falha)
  list(pontos = pontos[i[1]], tabela = data.frame(pontos, n, prob)[ok, ])
}

q5 <- pts_necessarios(sim$n_pts, sim$camp_pts, 0.90)
q5$pontos
tail(q5$tabela, 15)

q6 <- pts_necessarios(sim$n_pts, sim$n_pts - sim$reb_pts, 0.95)
q6$pontos
head(q6$tabela, 28)

tab5 <- q5$tabela
tab6 <- q6$tabela

plot(tab5$pontos, tab5$prob, type = "l", lwd = 2,
     main = "P(ser campeao | pontos) e P(nao rebaixado | pontos)",
     xlab = "Pontos ao fim do campeonato", ylab = "Probabilidade")
lines(tab6$pontos, tab6$prob, lwd = 2, lty = 2)
abline(h = c(0.90, 0.95), col = "grey50", lty = 3)
abline(v = c(q5$pontos, q6$pontos), col = c("red", "blue"), lty = 3)
legend("right", c("campeao", "nao rebaixado"), lty = c(1, 2), lwd = 2)


# bootstrap
# reamostra os jogos de cada time com reposicao levando o par marcados e
# sofridos junto pra nao quebrar a dependencia dentro da partida

set.seed(238550)
B_boot <- 5000
boot_theta <- boot_phi <- matrix(NA, n_times, B_boot)

for (i in 1:n_times) {
  casa <- jogados$im == i
  fora <- jogados$iv == i
  marc <- c(jogados$gols_mandante[casa], jogados$gols_visitante[fora])
  sofr <- c(jogados$gols_visitante[casa], jogados$gols_mandante[fora])
  k <- length(marc)
  idx <- sample.int(k, k * B_boot, replace = TRUE)
  boot_theta[i, ] <- colMeans(matrix(marc[idx], nrow = k))
  boot_phi[i, ] <- colMeans(matrix(sofr[idx], nrow = k))
}

ic_theta <- t(apply(boot_theta, 1, quantile, c(.025, .975)))
ic_phi <- t(apply(boot_phi, 1, quantile, c(.025, .975)))

resumo_boot <- data.frame(
  time = times,
  theta,
  theta_ic_inf = ic_theta[, 1], theta_ic_sup = ic_theta[, 2],
  theta_ep = apply(boot_theta, 1, sd),
  phi,
  phi_ic_inf = ic_phi[, 1], phi_ic_sup = ic_phi[, 2],
  phi_ep = apply(boot_phi, 1, sd)
)
resumo_boot[order(-resumo_boot$theta), ]

ord <- order(theta)
y <- 1:n_times

op <- par(mar = c(4, 8, 3, 1))
plot(NA, xlim = range(0, ic_theta, ic_phi), ylim = c(-1, n_times + 0.5),
     yaxt = "n", xlab = "Gols por jogo", ylab = "",
     main = "IC bootstrap 95% para theta (marcados) e phi (sofridos)")
axis(2, at = y, labels = times[ord], las = 1, cex.axis = 0.6)
abline(h = y, col = "grey90")

segments(ic_theta[ord, 1], y + 0.15, ic_theta[ord, 2], y + 0.15, lwd = 2)
points(theta[ord], y + 0.15, pch = 16)

segments(ic_phi[ord, 1], y - 0.15, ic_phi[ord, 2], y - 0.15, lwd = 2, col = "tomato")
points(phi[ord], y - 0.15, pch = 17, col = "tomato")

# legenda embaixo, no espaco vazio, pra nao cobrir nenhum time
legend("bottom", c("theta (marcados)", "phi (sofridos)"), horiz = TRUE,
       pch = c(16, 17), col = c("black", "tomato"), lwd = 2, bg = "white", cex = 0.8)
par(op)

# largura media dos ics
mean(ic_theta[, 2] - ic_theta[, 1])
mean(ic_phi[, 2] - ic_phi[, 1])

# quanto a incerteza dos parametros mexe na prob de titulo
# refaz a simulacao com theta e phi sorteados do bootstrap
set.seed(238550)
n_rep <- 40
pt <- matrix(NA, n_times, n_rep)

for (r in 1:n_rep) {
  j <- sample.int(B_boot, 1)
  pt[, r] <- simula(500, boot_theta[, j], boot_phi[, j])$p_camp
}

incerteza <- data.frame(
  time = times,
  prob_fixa = sim$p_camp,
  media_com_incerteza = rowMeans(pt),
  dp_entre_parametros = apply(pt, 1, sd)
)
head(incerteza[order(-incerteza$prob_fixa), ], 8)


# extra: fator casa
# no modelo original theta e phi ignoram o mando mas nos dados o mandante marca
# bem mais gols, entao cada time ganha parametros separados pra casa e pra fora
#   gols do mandante ~ poisson((theta_casa[m] + phi_fora[v]) / 2)
#   gols do visitante ~ poisson((theta_fora[v] + phi_casa[m]) / 2)
# o preco e que cada media sai com metade dos jogos e a variancia sobe

im <- jogados$im
iv <- jogados$iv
gm <- jogados$gols_mandante
gv <- jogados$gols_visitante

mean(gm)
mean(gv)
mean(gm > gv)
mean(gm == gv)
mean(gm < gv)

n_casa <- tabulate(im, n_times)
n_fora <- tabulate(iv, n_times)

theta_casa <- soma(im, gm) / n_casa
phi_casa <- soma(im, gv) / n_casa
theta_fora <- soma(iv, gv) / n_fora
phi_fora <- soma(iv, gm) / n_fora

data.frame(time = times, theta_casa, theta_fora, phi_casa, phi_fora)

set.seed(238550)
sim2 <- simula(B, theta, phi,
               lam_m = (theta_casa[ri] + phi_fora[rv]) / 2,
               lam_v = (theta_fora[rv] + phi_casa[ri]) / 2)

comparacao <- data.frame(
  time = times,
  titulo_original = sim$p_camp,
  titulo_com_casa = sim2$p_camp,
  rebaix_original = sim$p_reb,
  rebaix_com_casa = sim2$p_reb
)
comparacao <- comparacao[order(-comparacao$titulo_original), ]
comparacao

c(sim$p_desemp, sim2$p_desemp)
c(mean(sim$pts_camp), mean(sim2$pts_camp))

plot(comparacao$titulo_original, comparacao$titulo_com_casa,
     xlab = "Modelo original", ylab = "Modelo com fator casa",
     main = "Probabilidade de titulo: dois modelos", pch = 16)
abline(0, 1, lty = 2)

# os modelos reproduzem os jogos que ja rolaram?
# simula de novo os jogos feitos e compara vitoria empate derrota e gols com o real

resumo <- function(xm, xv) {
  c(mandante = mean(xm > xv), empate = mean(xm == xv), visitante = mean(xm < xv),
    gols_mandante = mean(xm), gols_visitante = mean(xv))
}

valida <- function(lam_m, lam_v, n_rep = 2000) {
  xm <- rpois(length(lam_m) * n_rep, lam_m)
  xv <- rpois(length(lam_v) * n_rep, lam_v)
  resumo(xm, xv)
}

set.seed(238550)
rbind(observado = resumo(gm, gv),
      modelo_original = valida((theta[im] + phi[iv]) / 2, (theta[iv] + phi[im]) / 2),
      modelo_com_casa = valida((theta_casa[im] + phi_fora[iv]) / 2,
                               (theta_fora[iv] + phi_casa[im]) / 2))