# INSTRUÇÕES DE USO
# 1. Coloque o arquivo "Concrete_Data.csv" no mesmo diretório
#    deste script OU ajuste o caminho no read_csv().

# 2. Execute o script completo (Ctrl + Shift + Enter no RStudio).

# 3. O código irá automaticamente:
#    - Instalar e carregar os pacotes necessários
#    - Ler os dados
#    - Executar a análise de Taguchi (L9)
#    - Gerar tabelas e gráficos

# 4. Os resultados serão exibidos diretamente no console e nos plots.

# Observação:
# Não é necessário modificar o código para rodar a análise.

# =========================================================
# PROJETO 1 — MÉTODO DE TAGUCHI (L9)
# Planejamento Experimental com Dataset de Concreto
# =========================================================

# 0. PACOTES 

pacotes <- c("readr", "dplyr", "tidyr", "ggplot2", "knitr")

for (p in pacotes) {
  if (!require(p, character.only = TRUE)) {
    install.packages(p)
    library(p, character.only = TRUE)
  }
}

# 1. LEITURA E PREPARAÇÃO DOS DADOS

Concrete <- read_csv("Concrete_Data.csv")

colnames(Concrete) <- c("Cement", "BlastFurnaceSlag", "FlyAsh", "Water",
                        "Superplasticizer", "CoarseAggregate",
                        "FineAggregate", "Age", "Strength")

summary(Concrete)

# 2. DEFINIÇÃO DOS FATORES E NÍVEIS

fatores <- data.frame(
  Fator     = c("A", "B", "C", "D"),
  Descricao = c("Cement (kg/m³)", "Fly Ash (kg/m³)",
                "Water (kg/m³)",  "Age (days)"),
  Nivel1    = c(180,  0,  160,  7),
  Nivel2    = c(280, 60,  185, 28),
  Nivel3    = c(380, 120, 210, 90)
)

kable(fatores)

# 3. ARRANJO ORTOGONAL L9

L9 <- data.frame(
  Experimento = 1:9,
  A = c(1,1,1, 2,2,2, 3,3,3),
  B = c(1,2,3, 1,2,3, 1,2,3),
  C = c(1,2,3, 2,3,1, 3,1,2),
  D = c(1,2,3, 3,1,2, 2,3,1)
)

kable(L9)

# 4. CATEGORIZAÇÃO DOS DADOS

Concrete_taguchi <- Concrete %>%
  mutate(
    A = case_when(
      Cement <= 200 ~ 1,
      Cement <= 320 ~ 2,
      TRUE ~ 3
    ),
    B = case_when(
      FlyAsh <= 20 ~ 1,
      FlyAsh <= 100 ~ 2,
      TRUE ~ 3
    ),
    C = case_when(
      Water <= 170 ~ 1,
      Water <= 195 ~ 2,
      TRUE ~ 3
    ),
    D = case_when(
      Age <= 14 ~ 1,
      Age <= 60 ~ 2,
      TRUE ~ 3
    )
  )

# 5. MAPEAMENTO PARA O L9

Concrete_L9 <- Concrete_taguchi %>%
  inner_join(L9, by = c("A", "B", "C", "D"),
             relationship = "many-to-many")

contagem <- Concrete_L9 %>%
  count(Experimento) %>%
  rename(Replicatas = n)

kable(contagem)

# 6. RAZÃO SINAL-RUÍDO (S/N)

resultado <- Concrete_L9 %>%
  group_by(Experimento, A, B, C, D) %>%
  summarise(
    n = n(),
    Media = mean(Strength),
    DP = sd(Strength),
    SN = -10 * log10(mean(1 / Strength^2)),
    .groups = "drop"
  )

kable(resultado, digits = 2)

# 7. EFEITOS PRINCIPAIS

calc_efeito <- function(df, fator_col, nome) {
  df %>%
    group_by(Nivel = .data[[fator_col]]) %>%
    summarise(SN_medio = mean(SN), .groups = "drop") %>%
    mutate(Fator = nome,
           Delta = max(SN_medio) - min(SN_medio))
}

efeitos <- bind_rows(
  calc_efeito(resultado, "A", "A - Cement"),
  calc_efeito(resultado, "B", "B - Fly Ash"),
  calc_efeito(resultado, "C", "C - Water"),
  calc_efeito(resultado, "D", "D - Age")
)

# 8. TABELA RESPONSE

response <- efeitos %>%
  group_by(Fator) %>%
  summarise(
    Nivel1 = SN_medio[Nivel == 1],
    Nivel2 = SN_medio[Nivel == 2],
    Nivel3 = SN_medio[Nivel == 3],
    Delta = max(SN_medio) - min(SN_medio),
    .groups = "drop"
  ) %>%
  arrange(desc(Delta)) %>%
  mutate(Rank = row_number())

kable(response, digits = 2)

# 9. CONTRIBUIÇÃO DOS FATORES

SN_global <- mean(resultado$SN)

ss_fator <- function(df) {
  n <- nrow(resultado) / 3
  sum((df$SN_medio - SN_global)^2) * n
}

SS <- data.frame(
  Fator = unique(efeitos$Fator),
  SS = c(
    ss_fator(filter(efeitos, Fator == "A - Cement")),
    ss_fator(filter(efeitos, Fator == "B - Fly Ash")),
    ss_fator(filter(efeitos, Fator == "C - Water")),
    ss_fator(filter(efeitos, Fator == "D - Age"))
  )
) %>%
  mutate(Contribuicao = 100 * SS / sum(SS)) %>%
  arrange(desc(Contribuicao))

kable(SS, digits = 2)

# 10. CONFIGURAÇÃO ÓTIMA

otimo <- efeitos %>%
  group_by(Fator) %>%
  slice_max(SN_medio, n = 1)

kable(otimo)

# 11. GRÁFICOS

tema <- theme_minimal()

ggplot(efeitos, aes(x = factor(Nivel), y = SN_medio, group = Fator)) +
  geom_line() +
  geom_point() +
  facet_wrap(~Fator, scales = "free") +
  labs(title = "Efeitos Principais (S/N)",
       x = "Nível", y = "S/N médio") +
  tema

# 12. GRÁFICO DE CONTRIBUIÇÃO

ggplot(SS, aes(x = reorder(Fator, Contribuicao),
               y = Contribuicao, fill = Fator)) +
  geom_col(show.legend = FALSE) +
  coord_flip() +
  labs(title = "Contribuição dos Fatores",
       x = "", y = "%") +
  tema