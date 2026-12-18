# ===================================================================
# INTERAKTIVNÍ SHINY APLIKACE: GENETICKÁ VARIANCE KVANTITATIVNÍCH ZNAKŮ
# A JEJÍ HODNOCENÍ (QG) - verze 1.0
# (Jeden lokus, frekvence alel a dominance, polygenní simulace a odhad
#  heritability, epistáze, G x E a korelace genotypu a prostředí)
# Vychází z textu "4 Kvantitativní genetika - Úvod" (T. Urban, MENDELU)
# Závislosti: pouze shiny a ggplot2 (shinythemes a jsonlite volitelně)
# ===================================================================

if (!requireNamespace("shiny", quietly = TRUE)) install.packages("shiny")
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")

library(shiny)
library(ggplot2)

if (utils::packageVersion("ggplot2") < "3.4.0") {
  stop("Aplikace vyžaduje balíček ggplot2 verze 3.4.0 nebo novější (parametr linewidth). ",
       "Aktualizujte jej příkazem install.packages(\"ggplot2\").")
}

app_theme <- if (requireNamespace("shinythemes", quietly = TRUE)) {
  shinythemes::shinytheme("sandstone")
} else {
  NULL
}

app_version <- "1.0"

# Barvy (Okabe-Ito, rozlišitelné i při poruchách barevného vidění)
COL <- c(A = "#0072B2", D = "#D55E00", G = "#56B4E9", E = "#009E73",
         I = "#CC79A7", P = "#444444", GE = "#E69F00")

# Popisky složek variance v grafech: dolní indexy přes plotmath (V[A] se vykreslí jako V s dolním indexem A)
names_V  <- c("V_A", "V_D", "V_G")
labels_V <- expression(V[A], V[D], V[G])

# -------------------------------------------------------------------
# LOGO (soubor www/logo.png je volitelný)
# -------------------------------------------------------------------
logo_soubor <- "logo.png"
logo_odkaz  <- "https://umfgz.af.mendelu.cz"
logo_text   <- "MENDELU"
logo_vyska  <- 36

vytvor_logo_html <- function() {
  obsah <- if (file.exists(file.path("www", logo_soubor))) {
    tags$img(src = logo_soubor, alt = logo_text, style = paste0("height: ", logo_vyska, "px;"))
  } else {
    logo_text
  }
  as.character(tags$a(href = logo_odkaz, target = "_blank", rel = "noopener noreferrer",
                      class = "navbar-logo", title = logo_text, obsah))
}

js_string <- function(x) {
  # bezpečné vložení řetězce do JavaScriptu bez závislosti na jsonlite
  x <- gsub("\\\\", "\\\\\\\\", x)
  x <- gsub("\"", "\\\\\"", x)
  x <- gsub("\n", " ", x)
  paste0("\"", x, "\"")
}

logo_js <- paste0(
  "var logoHtml = ", js_string(vytvor_logo_html()), ";\n",
  "$(function() { $('.navbar > .container-fluid').first().append(logoHtml); });"
)

app_css <- "
.navbar-logo { position: absolute; right: 15px; top: 0; height: 56px; display: flex;
  align-items: center; z-index: 1100; color: #fff; font-weight: bold; text-decoration: none; }
.navbar-logo:hover, .navbar-logo:focus { opacity: 0.85; color: #fff; text-decoration: none; }
@media (max-width: 767px) { .navbar-logo { right: 60px; } }
.formula-box { background-color: #f8f9fa; border: 1px solid #0072B2; border-radius: 6px;
  padding: 10px 14px; margin: 10px 0; font-family: 'Segoe UI', Arial, sans-serif; line-height: 1.7; }
.vbox { display: inline-block; min-width: 118px; margin: 4px 6px 4px 0; padding: 6px 12px;
  border-left: 4px solid #0072B2; background: #f8f9fa; border-radius: 4px; vertical-align: top; }
.vbox .lab { font-size: 0.8em; color: #555; }
.vbox .val { font-size: 1.25em; font-weight: bold; }
.note-box { background: #fff8e1; border-left: 4px solid #E69F00; padding: 8px 12px;
  margin: 10px 0; border-radius: 4px; }
.ok-box { background: #e8f5e9; border-left: 4px solid #2e7d32; padding: 8px 12px;
  margin: 10px 0; border-radius: 4px; }
.r-code-box { background-color: #272822; color: #f8f8f2; border-radius: 6px; padding: 12px;
  font-family: 'Consolas', 'Courier New', monospace; font-size: 0.88em; overflow-x: auto; white-space: pre; }
.table { font-size: 0.95em; }
"

# -------------------------------------------------------------------
# POMOCNÉ FUNKCE (formátování)
# -------------------------------------------------------------------
fmt <- function(x, d = 2) {
  unname(ifelse(is.na(x), "NA", formatC(round(x, d) + 0, format = "f", digits = d, decimal.mark = ",")))
}
# Bezpečné semínko pro set.seed(): ošetří prázdné pole, desetinná, záporná a příliš velká čísla
# (set.seed vyžaduje celé číslo do 2^31 - 1; semínko se v kódu násobí a sčítá).
seed_int <- function(x, mult = 1, add = 0) {
  x <- if (is.null(x) || length(x) == 0 || is.na(x)) 1 else x
  as.integer((floor(abs(x)) %% 1000000) * mult + add)
}
fmt_p <- function(p) unname(ifelse(is.na(p), "NA", ifelse(p < 0.001, "< 0,001", fmt(p, 3))))
vbox <- function(label, value, col = "#0072B2") {
  div(class = "vbox", style = paste0("border-left-color:", col, ";"),
      div(class = "lab", HTML(label)), div(class = "val", value))
}
Vs <- function(s) paste0("<i>V</i><sub>", s, "</sub>")   # V s dolním indexem

# -------------------------------------------------------------------
# JÁDRO 1: JEDEN LOKUS (dvě alely A, a; genotypové hodnoty +a, d, -a)
# -------------------------------------------------------------------
locus_vc <- function(p, a, d) {
  q <- 1 - p
  alpha <- a + d * (q - p)                 # průměrný efekt substituce
  M <- a * (p - q) + 2 * p * q * d         # průměr populace (odchylka od středu homozygotů)
  VA <- 2 * p * q * alpha^2
  VD <- (2 * p * q * d)^2
  list(p = p, q = q, a = a, d = d, alpha = alpha, M = M, VA = VA, VD = VD, VG = VA + VD)
}

locus_table <- function(p, a, d) {
  v <- locus_vc(p, a, d); q <- v$q
  data.frame(
    Genotyp = c("AA", "Aa", "aa"),
    X = c(2, 1, 0),
    freq = c(p^2, 2 * p * q, q^2),
    G = c(a, d, -a),
    A = c(2 * q * v$alpha, (q - p) * v$alpha, -2 * p * v$alpha),
    D = c(-2 * q^2 * d, 2 * p * q * d, -2 * p^2 * d),
    stringsAsFactors = FALSE
  )
}

# maxima složek variance přes mřížku frekvencí
peak_p <- function(a, d) {
  pg <- seq(0.001, 0.999, by = 0.001)
  v <- locus_vc(pg, a, d)
  c(VA = pg[which.max(v$VA)], VD = pg[which.max(v$VD)], VG = pg[which.max(v$VG)])
}

# -------------------------------------------------------------------
# JÁDRO 2: POLYGENNÍ POPULACE (L nezávislých lokusů, HWE, bez epistáze)
# -------------------------------------------------------------------
gen_loci <- function(L, p0, a0, k, varied, seed) {
  set.seed(seed)
  if (varied) {
    p <- runif(L, 0.1, 0.9)
    a <- a0 * rgamma(L, shape = 2, rate = 2)       # střední hodnota a0, efekty se liší
  } else {
    p <- rep(p0, L)
    a <- rep(a0, L)
  }
  d <- k * a
  vc <- locus_vc(p, a, d)
  list(L = L, p = p, a = a, d = d, alpha = vc$alpha, M = vc$M, VA = vc$VA, VD = vc$VD)
}

theory <- function(par) {
  VA <- sum(par$VA); VD <- sum(par$VD)
  list(M = sum(par$M), VA = VA, VD = VD, VG = VA + VD)
}

VE_of <- function(par, H2) {
  VG <- theory(par)$VG
  if (VG <= 0) return(1)
  if (H2 >= 0.999) return(0)
  VG * (1 / H2 - 1)
}

geno_matrix <- function(X, a, d) {
  N <- nrow(X); L <- ncol(X)
  Am <- matrix(rep(a, each = N), N, L)
  Dm <- matrix(rep(d, each = N), N, L)
  ifelse(X == 2, Am, ifelse(X == 1, Dm, -Am))
}

gamete <- function(X) {
  matrix(rbinom(length(X), 1, as.vector(X) / 2), nrow(X), ncol(X))
}

sim_pop <- function(par, N, VE) {
  L <- par$L
  X <- matrix(rbinom(N * L, 2, rep(par$p, each = N)), N, L)
  G <- rowSums(geno_matrix(X, par$a, par$d))
  th <- theory(par)
  E <- rnorm(N, 0, sqrt(VE))
  A <- as.vector((X - matrix(rep(2 * par$p, each = N), N, L)) %*% par$alpha)
  D <- G - th$M - A
  list(X = X, G = G, E = E, P = G + E, A = A, D = D)
}

# odhad h2 regresí potomek - rodič (náhodné páření uvnitř populace)
est_po <- function(pop, par, VE) {
  N <- nrow(pop$X); n2 <- N %/% 2
  f <- seq_len(n2); m <- n2 + seq_len(n2)
  Xo <- gamete(pop$X[f, , drop = FALSE]) + gamete(pop$X[m, , drop = FALSE])
  Po <- rowSums(geno_matrix(Xo, par$a, par$d)) + rnorm(n2, 0, sqrt(VE))
  MP <- (pop$P[f] + pop$P[m]) / 2
  b_mp <- cov(Po, MP) / var(MP)
  b_1  <- cov(Po, pop$P[f]) / var(pop$P[f])
  se_mp <- sqrt(max(0, (1 - cor(Po, MP)^2)) * var(Po) / (var(MP) * (n2 - 2)))
  se_1  <- sqrt(max(0, (1 - cor(Po, pop$P[f])^2)) * var(Po) / (var(pop$P[f]) * (n2 - 2)))
  list(mid = b_mp, one = 2 * b_1, se_mid = se_mp, se_one = 2 * se_1)
}

# odhad h2 z polosourozeneckých rodin (S otců, m potomků na otce, náhodné matky)
# fe = podíl VE, který je společný potomkům téhož otce (společné prostředí)
est_hs <- function(par, VE, S, m, fe = 0) {
  L <- par$L
  Xs <- matrix(rbinom(S * L, 2, rep(par$p, each = S)), S, L)
  Xr <- Xs[rep(seq_len(S), each = m), , drop = FALSE]
  n <- S * m
  Xo <- gamete(Xr) + matrix(rbinom(n * L, 1, rep(par$p, each = n)), n, L)
  fam <- rep(seq_len(S), each = m)
  Ec <- rnorm(S, 0, sqrt(fe * VE))[fam]
  Ei <- rnorm(n, 0, sqrt((1 - fe) * VE))
  Po <- rowSums(geno_matrix(Xo, par$a, par$d)) + Ec + Ei
  means <- tapply(Po, fam, mean)
  gm <- mean(Po)
  SSb <- m * sum((means - gm)^2)
  SSw <- sum((Po - rep(means, each = m))^2)
  MSb <- SSb / (S - 1); MSw <- SSw / (S * (m - 1))
  s2s <- (MSb - MSw) / m
  t_ic <- s2s / (s2s + MSw)
  tt <- min(max(t_ic, 0), 0.999)
  se_t <- sqrt(2 * (1 - tt)^2 * (1 + (m - 1) * tt)^2 / (m * (m - 1) * (S - 1)))
  list(h2 = 4 * t_ic, t = t_ic, se_h2 = 4 * se_t, MSb = MSb, MSw = MSw, s2s = s2s)
}

run_rep <- function(par, VE, N, S, m, fe, nrep, seed, progress = NULL) {
  out <- matrix(NA_real_, nrep, 3, dimnames = list(NULL, c("PO_mid", "PO_1", "HS")))
  for (i in seq_len(nrep)) {
    set.seed(seed + i)
    pop <- sim_pop(par, N, VE)
    po <- est_po(pop, par, VE)
    hs <- est_hs(par, VE, S, m, fe)
    out[i, ] <- c(po$mid, po$one, hs$h2)
    if (!is.null(progress) && i %% 20 == 0) progress(i / nrep)
  }
  out
}

# -------------------------------------------------------------------
# JÁDRO 3: EPISTÁZE (dva lokusy, F2, ortogonální kódování)
# -------------------------------------------------------------------
epi_components <- function(aA, aB, dA, dB, gaa, gad, gda, gdd) {
  c(A_A = aA^2 / 2, A_B = aB^2 / 2, D_A = dA^2 / 4, D_B = dB^2 / 4,
    AA = gaa^2 / 4, AD = gad^2 / 8, DA = gda^2 / 8, DD = gdd^2 / 16)
}

epi_grid <- function(aA, aB, dA, dB, gaa, gad, gda, gdd) {
  Z <- c(AA = 1, Aa = 0, aa = -1)
  W <- c(AA = -0.5, Aa = 0.5, aa = -0.5)
  pr <- c(AA = 0.25, Aa = 0.5, aa = 0.25)
  g <- expand.grid(GA = names(Z), GB = names(Z), stringsAsFactors = FALSE)
  g$ZA <- Z[g$GA]; g$WA <- W[g$GA]; g$ZB <- Z[g$GB]; g$WB <- W[g$GB]
  g$prob <- pr[g$GA] * pr[g$GB]
  g$G <- g$ZA * aA + g$ZB * aB + g$WA * dA + g$WB * dB +
    g$ZA * g$ZB * gaa + g$ZA * g$WB * gad + g$WA * g$ZB * gda + g$WA * g$WB * gdd
  g
}

# -------------------------------------------------------------------
# JÁDRO 4: G x E (2 genotypy x 2 prostředí) a rGE
# -------------------------------------------------------------------
gxe_decomp <- function(m11, m12, m21, m22) {
  m <- matrix(c(m11, m12, m21, m22), 2, byrow = TRUE)   # řádky = genotypy, sloupce = prostředí
  gm <- mean(m)
  g <- rowMeans(m) - gm
  e <- colMeans(m) - gm
  ge <- m - matrix(rep(g, 2), 2) - matrix(rep(e, each = 2), 2) - gm
  d1 <- m[1, 1] - m[2, 1]; d2 <- m[1, 2] - m[2, 2]
  typ <- if (all(abs(ge) < 1e-9)) {
    "Bez interakce (reakční normy jsou rovnoběžné)"
  } else if (d1 * d2 < 0) {
    "Interakce se změnou pořadí genotypů (reakční normy se kříží)"
  } else {
    "Škálový efekt (reakční normy nejsou rovnoběžné, ale nekříží se)"
  }
  list(m = m, gm = gm, VG = mean(g^2), VE = mean(e^2), VGE = mean(ge^2), typ = typ)
}

sim_rge <- function(n, sdG, sdE, rho, seed) {
  set.seed(seed)
  G <- rnorm(n, 0, sdG)
  Gs <- (G - mean(G)) / sd(G)
  z <- rnorm(n); z <- z - mean(z); z <- z - Gs * sum(z * Gs) / sum(Gs^2)  # nekorelovaný se G
  z <- z / sd(z)
  E <- sdE * (rho * Gs + sqrt(1 - rho^2) * z)
  data.frame(G = G, E = E, P = G + E)
}

# -------------------------------------------------------------------
# UŽIVATELSKÉ ROZHRANÍ
# -------------------------------------------------------------------
ui <- navbarPage(
  theme = app_theme,
  title = "QG 2: Genetická variance kvantitativních znaků",
  header = tags$head(
    tags$style(HTML(app_css)),
    tags$script(HTML(logo_js))
  ),
  footer = tags$div(
    class = "text-muted",
    style = "text-align: center; padding: 12px; margin-top: 20px; border-top: 1px solid #ddd; font-size: 0.9em;",
    HTML(paste0("Autor: <b>Tomáš Urban</b>, UMFGZ, AF MENDELU © ", format(Sys.Date(), "%Y"),
                " (verze ", app_version, ") | ")),
    actionLink("btn_cite_modal", "Jak citovat tuto aplikaci", icon = icon("quote-right"),
               style = "font-weight: bold; color: #2c7be5;")
  ),

  # =================================================================
  # 0. ÚVOD
  # =================================================================
  tabPanel(
    "Úvod",
    fluidRow(column(
      10, offset = 1,
      h3("Genetická variance kvantitativních znaků a její hodnocení"),
      p("Aplikace doprovází text ", tags$i("4 Kvantitativní genetika – Úvod"),
        " a umožňuje na simulacích sledovat, jak z genotypových hodnot a frekvencí alel vznikají složky genetické variance, ",
        "jak se mění s dominancí a frekvencí alel a jak se z nich hodnotí heritabilita."),
      div(class = "formula-box", HTML(paste0(
        "<b>Rozklad fenotypové variance:</b> ", Vs("P"), " = ", Vs("G"), " + ", Vs("E"),
        " (+ ", Vs("GE"), " + 2cov(G,E))<br>",
        "<b>Rozklad genetické variance:</b> ", Vs("G"), " = ", Vs("A"), " + ", Vs("D"), " + ", Vs("I"), "<br>",
        "<b>Jeden lokus (HWE):</b> ", Vs("A"), " = 2<i>pq</i>α², &nbsp; ", Vs("D"), " = (2<i>pqd</i>)², &nbsp; ",
        "α = <i>a</i> + <i>d</i>(<i>q</i> − <i>p</i>)<br>",
        "<b>Heritabilita:</b> <i>h</i>² = ", Vs("A"), "/", Vs("P"), " (v užším smyslu), &nbsp; ",
        "<i>H</i>² = ", Vs("G"), "/", Vs("P"), " (v širším smyslu)"))),
      h4("Obsah záložek"),
      tags$ol(
        tags$li(tags$b("Jeden lokus:"), " genotypové hodnoty ", HTML("+<i>a</i>, <i>d</i>, −<i>a</i>"),
                ", aditivní (plemenná) hodnota genotypu A, dominanční odchylka D, ", HTML(paste0(Vs("A"), ", ", Vs("D"))),
                " a heritabilita; regresní výklad α."),
        tags$li(tags$b("Frekvence alel a dominance:"), " jak se složky variance mění s frekvencí alely při různém stupni dominance."),
        tags$li(tags$b("Polygenní populace a heritabilita:"), " simulace mnoha lokusů, rozklad G, E, P a odhad ",
                HTML("<i>h</i>²"), " z regrese potomek–rodič a z polosourozenců včetně přesnosti odhadu."),
        tags$li(tags$b("Epistáze:"), " dva lokusy v populaci F2 a osm nezávislých složek variance."),
        tags$li(tags$b("G×E a rGE:"), " reakční normy, rozklad interakce a korelace genotypu a prostředí."),
        tags$li(tags$b("Přehled vzorců:"), " souhrn symbolů, vzorců a předpokladů.")
      ),
      div(class = "note-box", HTML(paste0(
        "<b>Jak s aplikací pracovat:</b> nejprve zkuste přednastavené příklady (nabídka „Příklad“ v záložce 1), ",
        "ověřte shodu s ručním výpočtem a teprve potom měňte parametry. U simulací (záložky 3 a 5) se výsledky při každém ",
        "novém běhu mírně liší; právě na kolísání odhadů mezi opakováními je vidět, proč jsou odhady genetických parametrů ",
        "z malých souborů nepřesné.")))
    ))
  ),

  # =================================================================
  # 1. JEDEN LOKUS
  # =================================================================
  tabPanel(
    "1. Jeden lokus",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        h4("Parametry lokusu"),
        selectInput("lc_preset", "Příklad:",
                    choices = c("Vlastní nastavení" = "own",
                                "Př. 1: aditivita – dojivost (p = 0,7; a = 200; d = 0)" = "ex1",
                                "Př. 2: úplná dominance – výška (p = 0,6; a = 10; d = 10)" = "ex2",
                                "Neúplná dominance (p = 0,5; a = 10; d = 5)" = "inc",
                                "Superdominance (p = 0,83; a = 10; d = 15)" = "over",
                                "Recesivní alela A (p = 0,3; a = 10; d = −10)" = "rec")),
        sliderInput("lc_p", HTML("Frekvence alely A (<i>p</i>):"), min = 0.01, max = 0.99, value = 0.6, step = 0.01),
        numericInput("lc_a", HTML("Aditivní efekt <i>a</i> (polovina rozdílu homozygotů):"), value = 10, min = 0, step = 1),
        numericInput("lc_d", HTML("Dominanční efekt <i>d</i> (odchylka heterozygota od středu):"), value = 10, step = 1),
        numericInput("lc_ve", HTML(paste0("Variance prostředí ", Vs("E"), " (pro heritabilitu):")), value = 40, min = 0, step = 5),
        hr(),
        div(class = "formula-box", style = "font-size:0.92em;", HTML(paste0(
          "Genotyp AA, Aa, aa má hodnotu +<i>a</i>, <i>d</i>, −<i>a</i> měřenou od středu homozygotů a frekvence ",
          "<i>p</i>², 2<i>pq</i>, <i>q</i>² (Hardy-Weinbergova rovnováha).<br>",
          "Poměr <i>d</i>/<i>a</i> = stupeň dominance: 0 aditivita, 1 úplná dominance, &gt; 1 superdominance.")))
      ),
      mainPanel(
        width = 8,
        uiOutput("lc_boxes"),
        fluidRow(
          column(6, plotOutput("lc_reg", height = "340px")),
          column(6, plotOutput("lc_vp", height = "340px"))
        ),
        h4("Rozklad genotypové hodnoty G − M = A + D"),
        tableOutput("lc_table"),
        uiOutput("lc_check"),
        tags$details(
          tags$summary(tags$b(style = "color:#0072B2;", "Generovaný R kód pro tento výpočet")),
          div(class = "r-code-box", textOutput("lc_code"))
        ),
        uiOutput("lc_interp")
      )
    )
  ),

  # =================================================================
  # 2. FREKVENCE ALEL A DOMINANCE
  # =================================================================
  tabPanel(
    "2. Frekvence alel a dominance",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        h4("Parametry"),
        numericInput("fq_a", HTML("Aditivní efekt <i>a</i>:"), value = 10, min = 0.1, step = 1),
        sliderInput("fq_k", HTML("Stupeň dominance <i>d</i>/<i>a</i>:"), min = -1.5, max = 1.5, value = 1, step = 0.1),
        sliderInput("fq_p", HTML("Zvýrazněná frekvence <i>p</i>:"), min = 0.01, max = 0.99, value = 0.5, step = 0.01),
        hr(),
        div(class = "formula-box", style = "font-size:0.92em;", HTML(paste0(
          "<b>Aditivita (<i>d</i> = 0):</b> ", Vs("A"), " = 2<i>pqa</i>², maximum při <i>p</i> = 0,5.<br>",
          "<b>Úplná dominance (<i>d</i> = <i>a</i>):</b> ", Vs("A"), " = 8<i>pq</i>³<i>a</i>², maximum při <i>p</i> = 0,25; ",
          Vs("D"), " = 4<i>p</i>²<i>q</i>²<i>a</i>², maximum při <i>p</i> = 0,5.<br>",
          "<b>Superdominance (<i>d</i> &gt; <i>a</i>):</b> při <i>p</i> = ½(1 + <i>a</i>/<i>d</i>) je α = 0, tedy ", Vs("A"), " = 0.")))
      ),
      mainPanel(
        width = 8,
        uiOutput("fq_boxes"),
        plotOutput("fq_main", height = "340px"),
        h4("Čtyři modely dominance (každý panel má vlastní osu y)"),
        plotOutput("fq_four", height = "420px"),
        h4("Frekvence, při nichž složky variance dosahují maxima"),
        tableOutput("fq_peaks"),
        uiOutput("fq_interp")
      )
    )
  ),

  # =================================================================
  # 3. POLYGENNÍ POPULACE A HERITABILITA
  # =================================================================
  tabPanel(
    "3. Polygenní populace a heritabilita",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        h4("Genetická architektura znaku"),
        sliderInput("pg_L", "Počet lokusů:", min = 1, max = 100, value = 20, step = 1),
        sliderInput("pg_p", HTML("Frekvence alely A (<i>p</i>):"), min = 0.05, max = 0.95, value = 0.5, step = 0.05),
        numericInput("pg_a", HTML("Průměrný aditivní efekt lokusu <i>a</i>:"), value = 1, min = 0.1, step = 0.1),
        sliderInput("pg_k", HTML("Stupeň dominance <i>d</i>/<i>a</i>:"), min = -1, max = 1.5, value = 0, step = 0.1),
        checkboxInput("pg_var", "Lokusy se liší (náhodné p a a)", value = FALSE),
        h4("Prostředí a velikost vzorku"),
        sliderInput("pg_H2", HTML("Zadaná heritabilita v širším smyslu <i>H</i>²:") , min = 0.05, max = 0.95, value = 0.5, step = 0.05),
        sliderInput("pg_N", "Počet jedinců N:", min = 200, max = 5000, value = 1000, step = 100),
        numericInput("pg_seed", "Počáteční hodnota generátoru (seed):", value = 1, min = 1, max = 999999, step = 1),
        helpText("Stejné číslo dává stejné náhodné výsledky, jiné číslo dá jinou simulaci."),
        actionButton("pg_go", "Nová simulace", class = "btn-primary", icon = icon("refresh")),
        helpText(HTML("Variance prostředí se dopočte tak, aby platilo <i>H</i>² = <i>V</i><sub>G</sub> / (<i>V</i><sub>G</sub> + <i>V</i><sub>E</sub>)."))
      ),
      mainPanel(
        width = 8,
        tabsetPanel(
          id = "pg_tabs",
          tabPanel(
            "3A. Populace: G, E a P",
            br(),
            uiOutput("pg_boxes"),
            fluidRow(
              column(6, plotOutput("pg_hist", height = "400px")),
              column(6, plotOutput("pg_scatter", height = "400px"))
            ),
            h4("Teoretické a skutečné (ze vzorku) složky variance"),
            tableOutput("pg_table"),
            downloadButton("pg_dl", "Stáhnout simulovaná data (CSV)"),
            uiOutput("pg_interp")
          ),
          tabPanel(
            "3B. Odhad h² z příbuzných",
            br(),
            fluidRow(
              column(4, sliderInput("rl_S", "Počet otců (polosourozenecké rodiny):", min = 5, max = 300, value = 40, step = 5)),
              column(4, sliderInput("rl_m", "Potomků na otce:", min = 3, max = 60, value = 20, step = 1)),
              column(4, sliderInput("rl_fe", HTML("Podíl <i>V</i><sub>E</sub> společný rodině (společné prostředí):"),
                                    min = 0, max = 0.8, value = 0, step = 0.05))
            ),
            fluidRow(
              column(6, actionButton("rl_go", "Odhadnout z jedné simulace", class = "btn-primary", icon = icon("flask"))),
              column(6, actionButton("rl_rep", "Opakovat simulaci 200×", class = "btn-success", icon = icon("repeat")))
            ),
            br(),
            tableOutput("rl_table"),
            plotOutput("rl_plot", height = "280px"),
            h4("Rozdělení odhadů při opakování (200 nezávislých pokusů)"),
            plotOutput("rl_rep_plot", height = "320px"),
            tableOutput("rl_rep_table"),
            uiOutput("rl_interp")
          )
        )
      )
    )
  ),

  # =================================================================
  # 4. EPISTÁZE
  # =================================================================
  tabPanel(
    "4. Epistáze",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        h4("Dvoulokusový model v populaci F2"),
        selectInput("ep_preset", "Příklad:",
                    choices = c("Vlastní nastavení" = "own",
                                "Čistě aditivní" = "add",
                                "Aditivní + dominance" = "addom",
                                "Aditivně-aditivní epistáze" = "aa",
                                "Dominančně-dominanční epistáze" = "dd")),
        fluidRow(
          column(6, sliderInput("ep_aA", HTML("<i>a</i><sub>A</sub>"), min = -10, max = 10, value = 5, step = 0.5),
                 sliderInput("ep_dA", HTML("<i>d</i><sub>A</sub>"), min = -10, max = 10, value = 0, step = 0.5),
                 sliderInput("ep_gaa", HTML("γ<sub>aa</sub>"), min = -10, max = 10, value = 0, step = 0.5),
                 sliderInput("ep_gda", HTML("γ<sub>da</sub>"), min = -10, max = 10, value = 0, step = 0.5)),
          column(6, sliderInput("ep_aB", HTML("<i>a</i><sub>B</sub>"), min = -10, max = 10, value = 5, step = 0.5),
                 sliderInput("ep_dB", HTML("<i>d</i><sub>B</sub>"), min = -10, max = 10, value = 0, step = 0.5),
                 sliderInput("ep_gad", HTML("γ<sub>ad</sub>"), min = -10, max = 10, value = 0, step = 0.5),
                 sliderInput("ep_gdd", HTML("γ<sub>dd</sub>"), min = -10, max = 10, value = 0, step = 0.5))
        ),
        numericInput("ep_ve", HTML(paste0("Variance prostředí ", Vs("E"), ":")), value = 20, min = 0, step = 5),
        div(class = "formula-box", style = "font-size:0.9em;", HTML(paste0(
          "Platí pro <i>p</i> = <i>q</i> = 0,5 a vazebnou rovnováhu. ",
          "Kódování: Z = 1, 0, −1 a W = −½, ½, −½ pro AA, Aa, aa.<br>",
          Vs("G"), " = ½<i>a</i><sub>A</sub>² + ½<i>a</i><sub>B</sub>² + ¼<i>d</i><sub>A</sub>² + ¼<i>d</i><sub>B</sub>² + ",
          "¼γ<sub>aa</sub>² + ⅛γ<sub>ad</sub>² + ⅛γ<sub>da</sub>² + 1⁄16 γ<sub>dd</sub>²")))
      ),
      mainPanel(
        width = 8,
        uiOutput("ep_boxes"),
        fluidRow(
          column(6, plotOutput("ep_grid", height = "330px")),
          column(6, plotOutput("ep_bars", height = "330px"))
        ),
        h4("Složky genetické variance"),
        tableOutput("ep_table"),
        uiOutput("ep_interp")
      )
    )
  ),

  # =================================================================
  # 5. G x E A rGE
  # =================================================================
  tabPanel(
    "5. G×E a rGE",
    tabsetPanel(
      id = "ge_tabs",
      tabPanel(
        "5A. Interakce G×E (reakční normy)",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            selectInput("ge_preset", "Příklad:",
                        choices = c("Vlastní nastavení" = "own",
                                    "Bez interakce" = "none",
                                    "Škálový efekt" = "scale",
                                    "Změna pořadí genotypů" = "cross")),
            h5("Průměry v jednotlivých buňkách"),
            fluidRow(
              column(6, numericInput("ge_m11", "Genotyp 1, prostředí 1:", 120)),
              column(6, numericInput("ge_m12", "Genotyp 1, prostředí 2:", 90))
            ),
            fluidRow(
              column(6, numericInput("ge_m21", "Genotyp 2, prostředí 1:", 100)),
              column(6, numericInput("ge_m22", "Genotyp 2, prostředí 2:", 70))
            ),
            sliderInput("ge_sd", "Směrodatná odchylka uvnitř buňky:", min = 1, max = 20, value = 6, step = 1),
            sliderInput("ge_n", "Počet jedinců v buňce:", min = 3, max = 100, value = 25, step = 1),
            actionButton("ge_go", "Nová simulace", class = "btn-primary", icon = icon("refresh"))
          ),
          mainPanel(
            width = 8,
            uiOutput("ge_boxes"),
            plotOutput("ge_plot", height = "340px"),
            h4("Dvoufaktorová ANOVA simulovaných dat"),
            tableOutput("ge_anova"),
            uiOutput("ge_interp")
          )
        )
      ),
      tabPanel(
        "5B. Korelace genotypu a prostředí (rGE)",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            sliderInput("rg_rho", "Korelace genotypu a prostředí r(G,E):", min = -0.8, max = 0.8, value = 0.5, step = 0.05),
            sliderInput("rg_sdG", HTML("Směrodatná odchylka genotypových hodnot <i>s</i><sub>G</sub>:"), min = 2, max = 20, value = 10, step = 1),
            sliderInput("rg_sdE", HTML("Směrodatná odchylka prostředí <i>s</i><sub>E</sub>:"), min = 2, max = 20, value = 6, step = 1),
            sliderInput("rg_n", "Počet jedinců:", min = 50, max = 2000, value = 300, step = 50),
            numericInput("rg_seed", "Počáteční hodnota generátoru (seed):", value = 123, min = 1, max = 999999, step = 1),
            helpText("Stejné číslo dává stejné náhodné výsledky, jiné číslo dá jinou simulaci."),
            div(class = "formula-box", style = "font-size:0.92em;", HTML(paste0(
              Vs("P"), " = ", Vs("G"), " + ", Vs("E"), " + 2cov(G,E)")))
          ),
          mainPanel(
            width = 8,
            uiOutput("rg_boxes"),
            plotOutput("rg_plot", height = "340px"),
            tableOutput("rg_table"),
            uiOutput("rg_interp")
          )
        )
      )
    )
  ),

  # =================================================================
  # 6. PŘEHLED VZORCŮ
  # =================================================================
  tabPanel(
    "6. Přehled vzorců",
    fluidRow(column(
      10, offset = 1,
      h3("Souhrn symbolů a vzorců"),
      tableOutput("ref_table"),
      h4("Předpoklady použitých vzorců"),
      tags$ul(
        tags$li("Hardy-Weinbergova rovnováha v populaci (náhodné oplození, bez selekce, migrace a mutací)."),
        tags$li("Lokusy jsou nezávislé (vazebná rovnováha); variance lokusů se sčítají."),
        tags$li("Rozklad ", HTML(paste0(Vs("G"), " = ", Vs("A"), " + ", Vs("D"))),
                " je přesný jen při HWE, protože teprve tehdy je cov(A, D) = 0."),
        tags$li("Hodnoty ", HTML("<i>a</i> a <i>d</i>"),
                " jsou vlastností lokusu v dané populaci; frekvence alel se po selekci mění, a tím i α a ",
                HTML(Vs("A")), "."),
        tags$li("Odhad ", HTML("<i>h</i>²"),
                " z příbuzných předpokládá, že příbuzní nesdílejí prostředí víc než nepříbuzní (jinak je odhad nadhodnocen) a že genetické interakce (epistáze) jsou zanedbatelné.")
      )
    ))
  )
)

# -------------------------------------------------------------------
# SERVEROVÁ LOGIKA
# -------------------------------------------------------------------
server <- function(input, output, session) {

  base_theme <- theme_minimal(base_size = 13) + theme(legend.position = "bottom")

  # Citace -------------------------------------------------------------
  observeEvent(input$btn_cite_modal, {
    showModal(modalDialog(
      title = "Jak citovat tuto aplikaci", size = "m", easyClose = TRUE, footer = modalButton("Zavřít"),
      p("Pokud aplikaci využijete ve své práci nebo výuce, citujte ji prosím následovně:"),
      tags$b("APA 7:"),
      div(style = "background: #f4f6f8; border-left: 3px solid #28a745; padding: 8px 12px; margin: 5px 0 10px 0; font-family: monospace; font-size: 0.9em;",
          paste0("Urban, T. (", format(Sys.Date(), "%Y"),
                 "). QG 2: Genetická variance kvantitativních znaků a její hodnocení [Interaktivní webová aplikace]. ",
                 "Mendelova univerzita v Brně. [https://tgu-gen.github.io/QG2/]"))
    ))
  })

  # =================================================================
  # 1. JEDEN LOKUS
  # =================================================================
  observeEvent(input$lc_preset, {
    pr <- switch(input$lc_preset,
                 ex1 = c(0.7, 200, 0), ex2 = c(0.6, 10, 10), inc = c(0.5, 10, 5),
                 over = c(0.83, 10, 15), rec = c(0.3, 10, -10), NULL)
    if (!is.null(pr)) {
      updateSliderInput(session, "lc_p", value = pr[1])
      updateNumericInput(session, "lc_a", value = pr[2])
      updateNumericInput(session, "lc_d", value = pr[3])
      updateNumericInput(session, "lc_ve", value = if (input$lc_preset == "ex1") 33200 else 40)
    }
  })

  lc <- reactive({
    req(input$lc_p, input$lc_a, input$lc_d)
    v <- locus_vc(input$lc_p, input$lc_a, input$lc_d)
    VE <- ifelse(is.na(input$lc_ve), 0, input$lc_ve)
    v$VE <- VE; v$VP <- v$VG + VE
    v$h2 <- if (v$VP > 0) v$VA / v$VP else NA
    v$H2 <- if (v$VP > 0) v$VG / v$VP else NA
    v
  })

  output$lc_boxes <- renderUI({
    v <- lc()
    tagList(
      vbox("průměr <i>M</i>", fmt(v$M, 2), "#444444"),
      vbox("α (substituce)", fmt(v$alpha, 3), COL["A"]),
      vbox(Vs("A"), fmt(v$VA, 2), COL["A"]),
      vbox(Vs("D"), fmt(v$VD, 2), COL["D"]),
      vbox(Vs("G"), fmt(v$VG, 2), COL["G"]),
      vbox("<i>h</i>² = <i>V</i><sub>A</sub>/<i>V</i><sub>P</sub>", fmt(v$h2, 3), COL["A"]),
      vbox("<i>H</i>² = <i>V</i><sub>G</sub>/<i>V</i><sub>P</sub>", fmt(v$H2, 3), COL["G"])
    )
  })

  output$lc_reg <- renderPlot({
    v <- lc(); tb <- locus_table(v$p, v$a, v$d)
    tb$Yhat <- v$M + v$alpha * (tb$X - 2 * v$p)
    rng <- max(abs(c(tb$G, tb$Yhat)), 1)
    ggplot(tb) +
      geom_abline(intercept = v$M - v$alpha * 2 * v$p, slope = v$alpha, linewidth = 0.9, colour = COL["A"]) +
      geom_segment(aes(x = X, xend = X, y = Yhat, yend = G), linetype = "dashed", colour = COL["D"], linewidth = 0.8) +
      geom_point(aes(x = X, y = Yhat), size = 3.5, colour = COL["A"]) +
      geom_point(aes(x = X, y = G, size = freq), shape = 21, fill = "white", stroke = 1.3) +
      annotate("point", x = 2 * v$p, y = v$M, shape = 18, size = 5, colour = "#E69F00") +
      scale_size_continuous(range = c(3, 11), guide = "none") +
      scale_x_continuous(breaks = 0:2, labels = c("aa (0)", "Aa (1)", "AA (2)"), limits = c(-0.3, 2.3)) +
      scale_y_continuous(limits = c(-rng * 1.15, rng * 1.15)) +
      labs(title = "Regrese G na počet alel A",
           subtitle = "sklon = α, úsečky = D, velikost kroužku = frekvence genotypu, ◆ = (2p; M)",
           x = "Genotyp (počet alel A)", y = "Genotypová hodnota (škála 1)") +
      theme_minimal(base_size = 13)
  })

  output$lc_vp <- renderPlot({
    v <- lc()
    pg <- seq(0.005, 0.995, by = 0.005)
    w <- locus_vc(pg, v$a, v$d)
    df <- rbind(data.frame(p = pg, V = w$VA, Slozka = "V_A"),
                data.frame(p = pg, V = w$VD, Slozka = "V_D"),
                data.frame(p = pg, V = w$VG, Slozka = "V_G"))
    pt <- data.frame(p = v$p, V = c(v$VA, v$VD, v$VG), Slozka = c("V_A", "V_D", "V_G"))
    ggplot(df, aes(p, V, colour = Slozka)) +
      geom_line(linewidth = 1.1) +
      geom_vline(xintercept = v$p, linetype = "dotted") +
      geom_point(data = pt, size = 3.5) +
      scale_colour_manual(values = c(V_A = COL[["A"]], V_D = COL[["D"]], V_G = COL[["G"]]),
                          breaks = names_V, labels = labels_V) +
      labs(title = "Složky variance v závislosti na p", x = "Frekvence alely A (p)", y = "Variance", colour = "Složka") +
      base_theme
  })

  output$lc_table <- renderTable({
    v <- lc(); tb <- locus_table(v$p, v$a, v$d)
    data.frame(
      Genotyp = tb$Genotyp, Frekvence = fmt(tb$freq, 3), `G` = fmt(tb$G, 2),
      `G − M` = fmt(tb$G - v$M, 2), `A (plemenná hodnota)` = fmt(tb$A, 2),
      `D (dominanční odchylka)` = fmt(tb$D, 2), `A + D` = fmt(tb$A + tb$D, 2),
      check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lcrrrrr")

  output$lc_check <- renderUI({
    v <- lc(); tb <- locus_table(v$p, v$a, v$d)
    EA <- sum(tb$freq * tb$A); ED <- sum(tb$freq * tb$D); cAD <- sum(tb$freq * tb$A * tb$D)
    VAt <- sum(tb$freq * tb$A^2); VDt <- sum(tb$freq * tb$D^2)
    VGd <- sum(tb$freq * (tb$G - v$M)^2)
    ok <- abs(VGd - (VAt + VDt)) < 1e-8 * max(1, abs(VGd)) && abs(cAD) < 1e-8 * max(1, abs(VGd))
    div(class = if (ok) "ok-box" else "note-box", HTML(paste0(
      "<b>Kontrola (HWE):</b> E(A) = ", fmt(EA, 3), ", E(D) = ", fmt(ED, 3), ", cov(A, D) = ", fmt(cAD, 3),
      "; ", Vs("A"), " z tabulky = ", fmt(VAt, 2), " (vzorec ", fmt(v$VA, 2), "), ",
      Vs("D"), " z tabulky = ", fmt(VDt, 2), " (vzorec ", fmt(v$VD, 2), "), ",
      Vs("G"), " přímo = ", fmt(VGd, 2), " = ", Vs("A"), " + ", Vs("D"), ".")))
  })

  output$lc_code <- renderText({
    v <- lc()
    paste0(
      "p <- ", v$p, "; q <- 1 - p; a <- ", v$a, "; d <- ", v$d, "; Ve <- ", v$VE, "\n",
      "alpha <- a + d * (q - p)           # průměrný efekt substituce\n",
      "M     <- a * (p - q) + 2 * p * q * d # průměr populace\n",
      "Va <- 2 * p * q * alpha^2\n",
      "Vd <- (2 * p * q * d)^2\n",
      "Vg <- Va + Vd; Vp <- Vg + Ve\n",
      "round(c(alpha = alpha, M = M, Va = Va, Vd = Vd, Vg = Vg,\n",
      "        h2 = Va / Vp, H2 = Vg / Vp), 3)\n\n",
      "# regresní výklad alpha: vážená regrese G na počet alel A\n",
      "X <- c(0, 1, 2); G <- c(-a, d, a); w <- c(q^2, 2*p*q, p^2)\n",
      "coef(lm(G ~ X, weights = w))[2]    # = alpha"
    )
  })

  output$lc_interp <- renderUI({
    v <- lc()
    txt <- c()
    if (abs(v$d) < 1e-9) {
      txt <- c(txt, paste0("Bez dominance (<i>d</i> = 0) je α = <i>a</i>, ", Vs("D"), " = 0 a veškerá genetická variance je aditivní."))
    }
    if (v$VG > 0) {
      txt <- c(txt, paste0("Aditivní složka tvoří ", fmt(100 * v$VA / v$VG, 1), " % genetické variance lokusu; ",
                           "zbytek (", fmt(100 * v$VD / v$VG, 1), " %) se na potomky nepřenáší a neovlivňuje odpověď na selekci <i>R</i> = <i>h</i>²<i>S</i>."))
    }
    if (v$d > v$a && v$a > 0 && abs(v$alpha) < 0.05 * v$a) {
      txt <- c(txt, "Jde o případ blízký α = 0: aditivní variance téměř mizí, ačkoli genetická variabilita existuje; selekce nemá z čeho vybírat.")
    }
    if (!is.na(v$H2) && v$VE > 0) {
      txt <- c(txt, paste0("Rozdíl <i>H</i>² − <i>h</i>² = ", fmt(v$H2 - v$h2, 3), " tvoří dominanční variance. ",
                           "Heritabilita je vlastností znaku v dané populaci a prostředí."))
    }
    div(class = "note-box", HTML(paste0("<b>Interpretace:</b> ", paste(txt, collapse = " "))))
  })

  # =================================================================
  # 2. FREKVENCE ALEL A DOMINANCE
  # =================================================================
  fq_df <- function(a, k, pg = seq(0.005, 0.995, by = 0.005)) {
    w <- locus_vc(pg, a, k * a)
    data.frame(p = rep(pg, 3), V = c(w$VA, w$VD, w$VG),
               Slozka = rep(c("V_A", "V_D", "V_G"), each = length(pg)))
  }

  output$fq_boxes <- renderUI({
    req(input$fq_a, input$fq_k)
    v <- locus_vc(input$fq_p, input$fq_a, input$fq_k * input$fq_a)
    tagList(
      vbox("α při zvolené <i>p</i>", fmt(v$alpha, 3), COL["A"]),
      vbox(Vs("A"), fmt(v$VA, 2), COL["A"]),
      vbox(Vs("D"), fmt(v$VD, 2), COL["D"]),
      vbox(Vs("G"), fmt(v$VG, 2), COL["G"]),
      vbox("podíl <i>V</i><sub>A</sub>/<i>V</i><sub>G</sub>", if (v$VG > 0) paste0(fmt(100 * v$VA / v$VG, 1), " %") else "–", COL["A"]),
      vbox("průměr <i>M</i>", fmt(v$M, 2), "#444444")
    )
  })

  output$fq_main <- renderPlot({
    req(input$fq_a, input$fq_k)
    a <- input$fq_a; k <- input$fq_k
    df <- fq_df(a, k)
    pk <- peak_p(a, k * a)
    ggplot(df, aes(p, V, colour = Slozka)) +
      geom_line(linewidth = 1.2) +
      geom_vline(xintercept = input$fq_p, linetype = "dotted") +
      geom_vline(xintercept = pk["VA"], linetype = "dashed", colour = COL["A"], alpha = 0.6) +
      scale_colour_manual(values = c(V_A = COL[["A"]], V_D = COL[["D"]], V_G = COL[["G"]]),
                          breaks = names_V, labels = labels_V) +
      labs(title = paste0("Složky variance pro d/a = ", fmt(k, 1), " (a = ", fmt(a, 1), ")"),
           subtitle = expression(paste("tečkovaná čára = zvolená ", italic(p), "; čárkovaná modrá = maximum ", V[A])),
           x = "Frekvence alely A (p)", y = "Variance", colour = "Složka") +
      base_theme
  })

  output$fq_four <- renderPlot({
    req(input$fq_a)
    a <- input$fq_a
    ks <- c(0, 0.5, 1, 1.5)
    labs4 <- c("Aditivita (d/a = 0)", "Neúplná dominance (d/a = 0,5)",
               "Úplná dominance (d/a = 1)", "Superdominance (d/a = 1,5)")
    df <- do.call(rbind, lapply(seq_along(ks), function(i) {
      x <- fq_df(a, ks[i]); x$Model <- labs4[i]; x
    }))
    df$Model <- factor(df$Model, levels = labs4)
    ggplot(df, aes(p, V, colour = Slozka)) +
      geom_line(linewidth = 1) +
      facet_wrap(~Model, scales = "free_y", ncol = 2) +
      scale_colour_manual(values = c(V_A = COL[["A"]], V_D = COL[["D"]], V_G = COL[["G"]]),
                          breaks = names_V, labels = labels_V) +
      labs(x = "Frekvence alely A (p)", y = "Variance", colour = "Složka") +
      base_theme
  })

  output$fq_peaks <- renderTable({
    req(input$fq_a)
    a <- input$fq_a
    ks <- c(input$fq_k, 0, 0.5, 1, 1.5, -1)
    nm <- c("Zvolený model", "d/a = 0", "d/a = 0,5", "d/a = 1", "d/a = 1,5", "d/a = −1 (recesivní A)")
    do.call(rbind, lapply(seq_along(ks), function(i) {
      pk <- peak_p(a, ks[i] * a)
      p0 <- if (abs(ks[i]) > 1e-9) 0.5 * (1 + 1 / ks[i]) else NA
      data.frame(Model = nm[i], `<i>p</i> při max. <i>V</i><sub>A</sub>` = fmt(pk["VA"], 2),
                 `<i>p</i> při max. <i>V</i><sub>D</sub>` = ifelse(abs(ks[i]) < 1e-9, "–", fmt(pk["VD"], 2)),
                 `<i>p</i> při max. <i>V</i><sub>G</sub>` = fmt(pk["VG"], 2),
                 `<i>p</i>, kde α = 0` = ifelse(!is.na(p0) && p0 > 0 && p0 < 1 && abs(ks[i]) > 1, fmt(p0, 2), "–"),
                 check.names = FALSE, stringsAsFactors = FALSE)
    }))
  }, striped = TRUE, bordered = TRUE, align = "lcccc", sanitize.text.function = function(x) x)

  output$fq_interp <- renderUI({
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> Bez dominance je ", Vs("A"), " nejvyšší při středních frekvencích (<i>p</i> = 0,5). ",
      "Při úplné dominanci se maximum ", Vs("A"), " posouvá k nízké frekvenci dominantní alely (<i>p</i> = 0,25): vzácná dominantní alela se vyskytuje téměř jen v heterozygotech, ",
      "takže její nahrazení výrazně mění fenotyp (α je velké). Je-li dominantní alela častá, je recesivní alela „skryta“ v heterozygotech a α, tím i ", Vs("A"), ", klesá. ",
      "Dominanční variance je symetrická kolem <i>p</i> = 0,5. Při superdominanci existuje frekvence, při níž je ", Vs("A"), " = 0, ačkoli ", Vs("D"), " &gt; 0. ",
      "Protože selekce mění frekvence alel, mění se během ní i ", Vs("A"), " a heritabilita; s blížící se fixací jedné alely variance mizí.")))
  })

  # =================================================================
  # 3. POLYGENNÍ POPULACE A HERITABILITA
  # =================================================================
  pg_par <- reactive({
    req(input$pg_L, input$pg_p, input$pg_a)
    gen_loci(input$pg_L, input$pg_p, input$pg_a, input$pg_k, isTRUE(input$pg_var), seed_int(input$pg_seed))
  })
  pg_VE <- reactive(VE_of(pg_par(), input$pg_H2))

  pg_pop <- reactive({
    req(input$pg_N)
    par <- pg_par()
    set.seed(seed_int(input$pg_seed, 1, 7919 * (input$pg_go + 1)))
    sim_pop(par, input$pg_N, pg_VE())
  })

  output$pg_boxes <- renderUI({
    th <- theory(pg_par()); VE <- pg_VE(); VP <- th$VG + VE
    tagList(
      vbox(Vs("A"), fmt(th$VA, 2), COL["A"]),
      vbox(Vs("D"), fmt(th$VD, 2), COL["D"]),
      vbox(Vs("G"), fmt(th$VG, 2), COL["G"]),
      vbox(Vs("E"), fmt(VE, 2), COL["E"]),
      vbox(Vs("P"), fmt(VP, 2), COL["P"]),
      vbox("<i>h</i>² (teorie)", fmt(th$VA / VP, 3), COL["A"]),
      vbox("<i>H</i>² (teorie)", fmt(th$VG / VP, 3), COL["G"])
    )
  })

  output$pg_hist <- renderPlot({
    pop <- pg_pop(); th <- theory(pg_par())
    df <- rbind(data.frame(x = pop$G - mean(pop$G), Slozka = "Genotypová hodnota G"),
                data.frame(x = pop$E - mean(pop$E), Slozka = "Prostredi E"),
                data.frame(x = pop$P - mean(pop$P), Slozka = "Fenotyp P = G + E"))
    df$Slozka <- factor(df$Slozka, levels = unique(df$Slozka))
    ggplot(df, aes(x, fill = Slozka)) +
      geom_histogram(aes(y = after_stat(density)), bins = 30, colour = "white") +
      facet_wrap(~Slozka, ncol = 1) +
      scale_fill_manual(values = c(COL[["G"]], COL[["E"]], COL[["P"]])) +
      labs(title = "Rozdělení složek (odchylky od průměru)", x = "Hodnota", y = "Hustota") +
      base_theme + theme(legend.position = "none")
  })

  output$pg_scatter <- renderPlot({
    pop <- pg_pop(); th <- theory(pg_par()); VP <- th$VG + pg_VE()
    n <- length(pop$P); idx <- if (n > 1500) sample.int(n, 1500) else seq_len(n)
    df <- data.frame(P = pop$P[idx] - mean(pop$P), A = pop$A[idx])
    b <- cov(pop$A, pop$P) / var(pop$P)
    ggplot(df, aes(P, A)) +
      geom_point(alpha = 0.35, colour = COL["A"]) +
      geom_abline(intercept = 0, slope = b, colour = COL["D"], linewidth = 1.1) +
      labs(title = "Plemenná hodnota A a fenotyp P",
           subtitle = paste0("regresní sklon A na P = ", fmt(b, 3), " (teoretické h² = ", fmt(th$VA / VP, 3), ")"),
           x = "Fenotyp P (odchylka od průměru)", y = "Plemenná hodnota A") +
      theme_minimal(base_size = 13)
  })

  output$pg_table <- renderTable({
    pop <- pg_pop(); th <- theory(pg_par()); VE <- pg_VE(); VP <- th$VG + VE
    data.frame(
      Veličina = c("<i>V</i><sub>A</sub> (aditivní)", "<i>V</i><sub>D</sub> (dominanční)", "<i>V</i><sub>G</sub> (genetická)",
                   "<i>V</i><sub>E</sub> (prostředí)", "<i>V</i><sub>P</sub> (fenotypová)",
                   "<i>h</i>² = <i>V</i><sub>A</sub> / <i>V</i><sub>P</sub>", "<i>H</i>² = <i>V</i><sub>G</sub> / <i>V</i><sub>P</sub>"),
      Teorie = c(fmt(th$VA, 3), fmt(th$VD, 3), fmt(th$VG, 3), fmt(VE, 3), fmt(VP, 3), fmt(th$VA / VP, 3), fmt(th$VG / VP, 3)),
      `Skutečné ve vzorku` = c(fmt(var(pop$A), 3), fmt(var(pop$D), 3), fmt(var(pop$G), 3), fmt(var(pop$E), 3),
                                fmt(var(pop$P), 3), fmt(var(pop$A) / var(pop$P), 3), fmt(var(pop$G) / var(pop$P), 3)),
      check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lrr", sanitize.text.function = function(x) x)

  output$pg_dl <- downloadHandler(
    filename = function() paste0("qg4_simulace_", Sys.Date(), ".csv"),
    content = function(file) {
      pop <- pg_pop()
      write.csv(data.frame(G = pop$G, A = pop$A, D = pop$D, E = pop$E, P = pop$P), file, row.names = FALSE)
    }
  )

  output$pg_interp <- renderUI({
    th <- theory(pg_par())
    L <- input$pg_L
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> S rostoucím počtem lokusů (nyní ",  L, ") se rozdělení G blíží normálnímu (centrální limitní věta) a fenotyp P = G + E je spojitý. ",
      "Skutečné variance ve vzorku kolísají kolem teoretických hodnot; při malém <i>N</i> či několika lokusech je kolísání větší. ",
      "Je-li <i>d</i>/<i>a</i> ≠ 0, vzniká ", Vs("D"), " a <i>H</i>² je větší než <i>h</i>². ",
      "Heritabilita <i>h</i>² není vlastností genotypu, ale znaku v dané populaci a prostředí: změna ", Vs("E"), " ji mění, i když geny zůstanou stejné.")))
  })

  # ---- 3B: odhad h2 z příbuzných -----------------------------------
  rl_one <- eventReactive(input$rl_go, {
    par <- pg_par(); VE <- pg_VE(); th <- theory(par); VP <- th$VG + VE
    set.seed(seed_int(input$pg_seed, 1, 31 * (input$rl_go + 1)))
    pop <- sim_pop(par, input$pg_N, VE)
    po <- est_po(pop, par, VE)
    hs <- est_hs(par, VE, input$rl_S, input$rl_m, input$rl_fe)
    list(po = po, hs = hs, true = th$VA / VP, N = input$pg_N, S = input$rl_S, m = input$rl_m)
  }, ignoreNULL = FALSE)

  rl_df <- reactive({
    r <- rl_one()
    data.frame(
      Metoda = c("Regrese potomek–střední rodič", "Regrese potomek–jeden rodič (2b)", "Polosourozenci (4t)"),
      Odhad = c(r$po$mid, r$po$one, r$hs$h2),
      SE = c(r$po$se_mid, r$po$se_one, r$hs$se_h2),
      Pravdivé = r$true
    )
  })

  output$rl_table <- renderTable({
    d <- rl_df()
    data.frame(Metoda = d$Metoda, `Odhad h²` = fmt(d$Odhad, 3), `Směrodatná chyba` = fmt(d$SE, 3),
               `95% interval` = paste0(fmt(d$Odhad - 1.96 * d$SE, 2), " až ", fmt(d$Odhad + 1.96 * d$SE, 2)),
               `Pravdivé h²` = fmt(d$Pravdivé, 3), check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lcccc")

  output$rl_plot <- renderPlot({
    d <- rl_df(); d$Metoda <- factor(d$Metoda, levels = rev(d$Metoda))
    ggplot(d, aes(x = Odhad, y = Metoda)) +
      geom_vline(xintercept = d$Pravdivé[1], colour = COL["D"], linewidth = 1, linetype = "dashed") +
      geom_segment(aes(x = Odhad - 1.96 * SE, xend = Odhad + 1.96 * SE, y = Metoda, yend = Metoda), colour = COL["A"], linewidth = 0.9) +
      geom_point(size = 3.5, colour = COL["A"]) +
      labs(title = "Odhady h² z jedné simulace (čárkovaně pravdivá hodnota)", x = "h²", y = NULL) +
      theme_minimal(base_size = 13)
  })

  rep_res <- eventReactive(input$rl_rep, {
    par <- pg_par(); VE <- pg_VE()
    withProgress(message = "Opakuji simulaci...", value = 0, {
      run_rep(par, VE, input$pg_N, input$rl_S, input$rl_m, input$rl_fe, 200,
              seed = seed_int(input$pg_seed, 1000), progress = function(x) setProgress(x))
    })
  })

  output$rl_rep_plot <- renderPlot({
    out <- rep_res(); th <- theory(pg_par()); true <- th$VA / (th$VG + pg_VE())
    df <- data.frame(h2 = as.vector(out),
                     Metoda = rep(c("Potomek–střední rodič", "Potomek–jeden rodič", "Polosourozenci"), each = nrow(out)))
    df$Metoda <- factor(df$Metoda, levels = unique(df$Metoda))
    ggplot(df, aes(h2)) +
      geom_histogram(bins = 30, fill = COL["G"], colour = "white") +
      geom_vline(xintercept = true, colour = COL["D"], linewidth = 1, linetype = "dashed") +
      facet_wrap(~Metoda, ncol = 3) +
      labs(title = "Odhady h² při 200 opakováních (čárkovaně pravdivé h²)", x = "Odhad h²", y = "Počet pokusů") +
      theme_minimal(base_size = 13)
  })

  output$rl_rep_table <- renderTable({
    out <- rep_res(); th <- theory(pg_par()); true <- th$VA / (th$VG + pg_VE())
    nm <- c("Potomek–střední rodič", "Potomek–jeden rodič", "Polosourozenci")
    data.frame(Metoda = nm,
               `Průměr odhadů` = fmt(colMeans(out), 3),
               `Směrodatná odchylka odhadů` = fmt(apply(out, 2, sd), 3),
               `Odhad mimo interval 0–1` = paste0(fmt(100 * colMeans(out < 0 | out > 1), 1), " %"),
               `Pravdivé h²` = fmt(rep(true, 3), 3), check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lcccc")

  output$rl_interp <- renderUI({
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> Heritabilitu nelze změřit přímo; odhaduje se z podobnosti příbuzných. ",
      "Regrese potomka na středního rodiče má sklon <i>h</i>², na jednoho rodiče <i>h</i>²/2; mezi polosourozenci je kovariance ¼", Vs("A"),
      ", proto <i>h</i>² = 4<i>t</i> (<i>t</i> je vnitrotřídní korelace). Dominanční variance se do těchto odhadů nepromítá. ",
      "<b>Přesnost</b> odhadu závisí na počtu zvířat: s několika otci je směrodatná chyba <i>h</i>² velká a jednotlivé odhady mohou vyjít i mimo interval 0–1; ",
      "reálné odhady vyžadují desítky až stovky otců. ",
      "<b>Společné prostředí rodin</b> (posuvník podílu) zvětšuje podobnost sourozenců a odhad z polosourozenců nadhodnocuje o 4 × (podíl společného prostředí v ",
      Vs("P"), "), zatímco regrese potomek–rodič jím v této simulaci ovlivněna není.")))
  })

  # =================================================================
  # 4. EPISTÁZE
  # =================================================================
  observeEvent(input$ep_preset, {
    pr <- switch(input$ep_preset,
                 add = c(5, 5, 0, 0, 0, 0, 0, 0),
                 addom = c(5, 5, 3, 3, 0, 0, 0, 0),
                 aa = c(2, 2, 0, 0, 6, 0, 0, 0),
                 dd = c(2, 2, 2, 2, 0, 0, 0, 8), NULL)
    if (!is.null(pr)) {
      ids <- c("ep_aA", "ep_aB", "ep_dA", "ep_dB", "ep_gaa", "ep_gad", "ep_gda", "ep_gdd")
      for (i in seq_along(ids)) updateSliderInput(session, ids[i], value = pr[i])
    }
  })

  ep <- reactive({
    cm <- epi_components(input$ep_aA, input$ep_aB, input$ep_dA, input$ep_dB,
                         input$ep_gaa, input$ep_gad, input$ep_gda, input$ep_gdd)
    g <- epi_grid(input$ep_aA, input$ep_aB, input$ep_dA, input$ep_dB,
                  input$ep_gaa, input$ep_gad, input$ep_gda, input$ep_gdd)
    mG <- sum(g$prob * g$G)
    VGd <- sum(g$prob * (g$G - mG)^2)
    VA <- unname(cm["A_A"] + cm["A_B"]); VD <- unname(cm["D_A"] + cm["D_B"])
    VI <- unname(sum(cm[c("AA", "AD", "DA", "DD")]))
    VE <- ifelse(is.na(input$ep_ve), 0, input$ep_ve)
    list(cm = cm, grid = g, VGd = VGd, VA = VA, VD = VD, VI = VI, VG = VA + VD + VI, VE = VE)
  })

  output$ep_boxes <- renderUI({
    e <- ep(); VP <- e$VG + e$VE
    tagList(
      vbox(Vs("A"), fmt(e$VA, 3), COL["A"]), vbox(Vs("D"), fmt(e$VD, 3), COL["D"]),
      vbox(Vs("I") , fmt(e$VI, 3), COL["I"]), vbox(Vs("G"), fmt(e$VG, 3), COL["G"]),
      vbox("<i>h</i>² = <i>V</i><sub>A</sub>/<i>V</i><sub>P</sub>", if (VP > 0) fmt(e$VA / VP, 3) else "–", COL["A"]),
      vbox("<i>H</i>² = <i>V</i><sub>G</sub>/<i>V</i><sub>P</sub>", if (VP > 0) fmt(e$VG / VP, 3) else "–", COL["G"])
    )
  })

  output$ep_grid <- renderPlot({
    g <- ep()$grid
    g$GA <- factor(g$GA, levels = c("AA", "Aa", "aa"))
    g$GB <- factor(unname(c(AA = "BB", Aa = "Bb", aa = "bb")[g$GB]), levels = c("bb", "Bb", "BB"))
    ggplot(g, aes(GA, GB, fill = G)) +
      geom_tile(colour = "white") +
      geom_text(aes(label = fmt(G, 1)), size = 5) +
      scale_fill_gradient2(low = "#D55E00", mid = "white", high = "#0072B2", midpoint = 0, name = "G") +
      labs(title = "Genotypové hodnoty 9 genotypů F2", subtitle = "odchylky od průměru populace F2",
           x = "Lokus A", y = "Lokus B") +
      theme_minimal(base_size = 13)
  })

  output$ep_bars <- renderPlot({
    e <- ep()
    # popisky jako plotmath: V[A] se vykreslí jako V s dolním indexem A
    nm <- c("V[A]~'(lokus A)'", "V[A]~'(lokus B)'", "V[D]~'(lokus A)'", "V[D]~'(lokus B)'",
            "V[AA]", "V[AD]", "V[DA]", "V[DD]")
    grp <- c("Aditivní", "Aditivní", "Dominanční", "Dominanční", "Epistatická", "Epistatická", "Epistatická", "Epistatická")
    df <- data.frame(Slozka = factor(nm, levels = rev(nm)), V = as.numeric(e$cm), Typ = grp)
    ggplot(df, aes(V, Slozka, fill = Typ)) +
      geom_col() +
      scale_y_discrete(labels = function(x) parse(text = x)) +
      scale_fill_manual(values = c(Aditivní = COL[["A"]], Dominanční = COL[["D"]], Epistatická = COL[["I"]])) +
      labs(title = "Osm nezávislých složek genetické variance", x = "Variance", y = NULL) +
      base_theme
  })

  output$ep_table <- renderTable({
    e <- ep(); cm <- e$cm
    nm <- c("<i>V</i><sub>A</sub>, lokus A (½ <i>a</i><sub>A</sub>²)", "<i>V</i><sub>A</sub>, lokus B (½ <i>a</i><sub>B</sub>²)",
            "<i>V</i><sub>D</sub>, lokus A (¼ <i>d</i><sub>A</sub>²)", "<i>V</i><sub>D</sub>, lokus B (¼ <i>d</i><sub>B</sub>²)",
            "<i>V</i><sub>AA</sub> (¼ γ<sub>aa</sub>²)", "<i>V</i><sub>AD</sub> (⅛ γ<sub>ad</sub>²)",
            "<i>V</i><sub>DA</sub> (⅛ γ<sub>da</sub>²)", "<i>V</i><sub>DD</sub> (1/16 γ<sub>dd</sub>²)")
    tot <- sum(cm)
    tb <- data.frame(Slozka = c(nm, "Součet složek", "<i>V</i><sub>G</sub> přímo z 9 genotypů"),
                     Variance = c(fmt(cm, 3), fmt(tot, 3), fmt(e$VGd, 3)),
                     `Podíl z <i>V</i><sub>G</sub>` = c(if (tot > 0) paste0(fmt(100 * cm / tot, 1), " %") else rep("–", 8),
                                        if (tot > 0) "100,0 %" else "–", ""),
                     check.names = FALSE, stringsAsFactors = FALSE)
    names(tb)[1] <- "Složka"
    tb
  }, striped = TRUE, bordered = TRUE, align = "lrr", sanitize.text.function = function(x) x)

  output$ep_interp <- renderUI({
    e <- ep()
    ok <- abs(e$VGd - e$VG) < 1e-8 * max(1, e$VG)
    txt <- paste0(
      "Při kódování Z a W jsou všechny členy modelu nekorelované, a proto se variance přesně sčítá (součet složek = ",
      fmt(e$VG, 3), ", přímý výpočet ze 9 genotypů = ", fmt(e$VGd, 3), if (ok) ": shoda" else ": rozdíl", "). ",
      if (e$VG > 0) paste0("Epistatická variance tvoří ", fmt(100 * e$VI / e$VG, 1), " % genetické variance, aditivní ",
                           fmt(100 * e$VA / e$VG, 1), " %. ") else "",
      "Silná epistáze může existovat i při nulové ", Vs("A"), " (zkuste příklad „Dominančně-dominanční epistáze“): znak je pak geneticky podmíněn, ",
      "ale podobnost příbuzných a odpověď na selekci jsou malé. ",
      "Epistatické složky se navíc rozpadají při rekombinaci, proto je pro šlechtění důležitá především ", Vs("A"), ".")
    div(class = "note-box", HTML(paste0("<b>Interpretace:</b> ", txt)))
  })

  # =================================================================
  # 5A. G x E
  # =================================================================
  observeEvent(input$ge_preset, {
    pr <- switch(input$ge_preset,
                 none = c(120, 90, 100, 70), scale = c(130, 100, 100, 90), cross = c(120, 60, 100, 80), NULL)
    if (!is.null(pr)) {
      updateNumericInput(session, "ge_m11", value = pr[1]); updateNumericInput(session, "ge_m12", value = pr[2])
      updateNumericInput(session, "ge_m21", value = pr[3]); updateNumericInput(session, "ge_m22", value = pr[4])
    }
  })

  ge <- reactive({
    req(input$ge_m11, input$ge_m12, input$ge_m21, input$ge_m22)
    gxe_decomp(input$ge_m11, input$ge_m12, input$ge_m21, input$ge_m22)
  })

  output$ge_boxes <- renderUI({
    x <- ge(); sd <- input$ge_sd
    tagList(
      vbox(Vs("G"), fmt(x$VG, 2), COL["G"]), vbox(Vs("E"), fmt(x$VE, 2), COL["E"]),
      vbox(Vs("GE"), fmt(x$VGE, 2), COL["GE"]), vbox("<i>V</i><sub>uvnitř buňky</sub>", fmt(sd^2, 2), "#444444"),
      div(style = "margin-top:6px;", tags$b("Typ: "), x$typ)
    )
  })

  ge_data <- reactive({
    x <- ge(); input$ge_go
    set.seed(1000 + input$ge_go)
    n <- input$ge_n
    df <- data.frame(Genotyp = factor(rep(c("Genotyp 1", "Genotyp 2"), each = 2 * n)),
                     Prostredi = factor(rep(rep(c("Prostredi 1", "Prostredi 2"), each = n), 2)))
    mu <- c(x$m[1, 1], x$m[1, 2], x$m[2, 1], x$m[2, 2])
    df$y <- rep(mu, each = n) + rnorm(4 * n, 0, input$ge_sd)
    df
  })

  output$ge_plot <- renderPlot({
    x <- ge(); df <- ge_data()
    cm <- data.frame(Genotyp = rep(c("Genotyp 1", "Genotyp 2"), each = 2),
                     Prostredi = rep(c("Prostredi 1", "Prostredi 2"), 2),
                     y = c(x$m[1, 1], x$m[1, 2], x$m[2, 1], x$m[2, 2]))
    ggplot(df, aes(Prostredi, y, colour = Genotyp)) +
      geom_jitter(alpha = 0.3, width = 0.15) +
      geom_line(data = cm, aes(group = Genotyp), linewidth = 1.5) +
      geom_point(data = cm, size = 4, shape = 18) +
      scale_colour_manual(values = c(COL[["A"]], COL[["D"]])) +
      labs(title = "Reakční normy", x = "Prostředí", subtitle = "kosočtverce = zadané průměry, body = simulovaní jedinci", y = "Fenotyp") +
      base_theme
  })

  output$ge_anova <- renderTable({
    df <- ge_data()
    a <- anova(lm(y ~ Genotyp * Prostredi, data = df))
    data.frame(Zdroj = c("Genotyp", "Prostredi", "Genotyp × prostředí", "Reziduální"),
               SS = fmt(a[["Sum Sq"]], 1), df = a[["Df"]], MS = fmt(a[["Mean Sq"]], 1),
               F = c(fmt(a[["F value"]][1:3], 2), ""), p = c(fmt_p(a[["Pr(>F)"]][1:3]), ""),
               stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lrrrrr")

  output$ge_interp <- renderUI({
    x <- ge()
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> Interakce G×E znamená, že rozdíl mezi genotypy závisí na prostředí. ",
      "Bez interakce jsou reakční normy rovnoběžné. Při škálovém efektu se mění velikost rozdílu, pořadí genotypů zůstává; ",
      "při změně pořadí je nejlepší genotyp v jednom prostředí horší v druhém, což vyžaduje výběr zvlášť pro každé prostředí. ",
      "Interakce je významná, když je p-hodnota řádku „Genotyp × prostředí“ malá; při velkém počtu jedinců se prokáže i slabá interakce, při malém ",
      "se silná interakce nemusí prokázat. Zde platí: ", x$typ, ".")))
  })

  # =================================================================
  # 5B. rGE
  # =================================================================
  rg <- reactive({
    sim_rge(input$rg_n, input$rg_sdG, input$rg_sdE, input$rg_rho, seed_int(input$rg_seed))
  })

  output$rg_boxes <- renderUI({
    d <- rg(); VG <- var(d$G); VE <- var(d$E); cv <- cov(d$G, d$E); VP <- var(d$P)
    tagList(
      vbox(Vs("G"), fmt(VG, 1), COL["G"]), vbox(Vs("E"), fmt(VE, 1), COL["E"]),
      vbox("cov(G,E)", fmt(cv, 1), COL["GE"]), vbox(Vs("P"), fmt(VP, 1), COL["P"]),
      vbox("<i>V</i><sub>G</sub>/<i>V</i><sub>P</sub>", fmt(VG / VP, 3), COL["G"]),
      vbox("cov(G,P)/<i>V</i><sub>P</sub>", fmt(cov(d$G, d$P) / VP, 3), COL["D"])
    )
  })

  output$rg_plot <- renderPlot({
    d <- rg()
    ggplot(d, aes(G, E)) +
      geom_point(alpha = 0.5, colour = COL["A"]) +
      geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = COL["D"]) +
      labs(title = paste0("Genotyp a prostředí: r(G,E) = ", fmt(cor(d$G, d$E), 2)),
           x = "Genotypová hodnota G", y = "Odchylka prostředí E") +
      theme_minimal(base_size = 13)
  })

  output$rg_table <- renderTable({
    d <- rg(); VG <- var(d$G); VE <- var(d$E); cv <- cov(d$G, d$E)
    data.frame(`<i>V</i><sub>G</sub>` = fmt(VG, 2), `<i>V</i><sub>E</sub>` = fmt(VE, 2), `cov(G,E)` = fmt(cv, 2),
               `<i>V</i><sub>P</sub>` = fmt(var(d$P), 2),
               `<i>V</i><sub>G</sub> + <i>V</i><sub>E</sub> + 2cov` = fmt(VG + VE + 2 * cv, 2),
               check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "ccccc", sanitize.text.function = function(x) x)

  output$rg_interp <- renderUI({
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> Při nenulové korelaci G a E se fenotypová variance liší od součtu ", Vs("G"), " + ", Vs("E"),
      " o 2cov(G,E) (poslední sloupec tabulky se vždy shoduje s ", Vs("P"), "). ",
      "Při kladné rGE (lepší genotypy dostávají lepší prostředí) se část vlivu prostředí „přilepí“ ke genotypu; podíl, o který je fenotyp svázán s genotypem (cov(G,P)/", Vs("P"),
      "), je pak větší než ", Vs("G"), "/", Vs("P"), " a genetika se zdánlivě přeceňuje. Při záporné rGE je tomu naopak. ",
      "rGE je jev odlišný od interakce G×E: interakce říká, že rozdíl genotypů závisí na prostředí, rGE že genotypy nejsou mezi prostředími rozloženy náhodně.")))
  })

  # =================================================================
  # 6. PŘEHLED VZORCŮ
  # =================================================================
  output$ref_table <- renderTable({
    data.frame(
      Pojem = c("Průměr populace (1 lokus)", "Průměrný efekt substituce", "Plemenná hodnota AA / Aa / aa",
                "Dominanční odchylka AA / Aa / aa", "Aditivní variance", "Dominanční variance",
                "Genetická variance (1 lokus)", "Fenotypová variance", "Heritabilita (úzký smysl)",
                "Heritabilita (široký smysl)", "Odpověď na selekci", "<i>h</i>² z regrese potomek–střední rodič",
                "<i>h</i>² z polosourozenců", "Epistáze (F2, <i>p</i> = <i>q</i> = ½)"),
      Vzorec = c("<i>M</i> = <i>a</i>(<i>p</i> − <i>q</i>) + 2<i>pqd</i>", "α = <i>a</i> + <i>d</i>(<i>q</i> − <i>p</i>)",
                 "2<i>q</i>α ; (<i>q</i> − <i>p</i>)α ; −2<i>p</i>α",
                 "−2<i>q</i>²<i>d</i> ; 2<i>pqd</i> ; −2<i>p</i>²<i>d</i>",
                 "<i>V</i><sub>A</sub> = 2<i>pq</i>α²", "<i>V</i><sub>D</sub> = (2<i>pqd</i>)²",
                 "<i>V</i><sub>G</sub> = <i>V</i><sub>A</sub> + <i>V</i><sub>D</sub>",
                 "<i>V</i><sub>P</sub> = <i>V</i><sub>G</sub> + <i>V</i><sub>E</sub> (+ <i>V</i><sub>GE</sub> + 2cov(G,E))",
                 "<i>h</i>² = <i>V</i><sub>A</sub> / <i>V</i><sub>P</sub>",
                 "<i>H</i>² = <i>V</i><sub>G</sub> / <i>V</i><sub>P</sub>", "<i>R</i> = <i>h</i>² <i>S</i>", "<i>b</i> = <i>h</i>²",
                 "<i>h</i>² = 4<i>t</i>, <i>t</i> = (MS<sub>mezi</sub> − MS<sub>uvnitř</sub>) / (MS<sub>mezi</sub> + (<i>m</i> − 1)·MS<sub>uvnitř</sub>)",
                 "<i>V</i><sub>G</sub> = ½<i>a</i><sub>A</sub>² + ½<i>a</i><sub>B</sub>² + ¼<i>d</i><sub>A</sub>² + ¼<i>d</i><sub>B</sub>² + ¼γ<sub>aa</sub>² + ⅛γ<sub>ad</sub>² + ⅛γ<sub>da</sub>² + 1/16 γ<sub>dd</sub>²"),
      stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "ll", sanitize.text.function = function(x) x)
}

shinyApp(ui, server)
