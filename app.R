# =====================================================================
#  app.R  —  Association-Surface Reliability Explorer
#  Interactive companion to:
#    "A reliability diagnostic for estimated-covariate error in
#     nonlinear association surfaces of two-stage joint models"
#
#  Simulates a two-stage joint model live, computes the per-subject
#  reliability rho = Var(eta)/(Var(eta)+Sigma_u), and shows how
#  estimated-covariate (BLUP) error distorts the recovered association
#  surface relative to an ORACLE fitted on the true latent summaries.
#
#  Dependencies (CRAN): shiny, mgcv, nlme, MASS
#  Run locally:   shiny::runApp("app.R")
#  Deploy:        rsconnect::deployApp()  (Posit Connect / shinyapps.io)
# =====================================================================
suppressMessages({library(shiny); library(mgcv); library(nlme); library(MASS)})

# ---------------------------------------------------------------------
# 1. Engine: truth surface, data generation, Stage 1 (EBLUP + kernel),
#    Stage 2 (penalized Cox surface).  Validated against the manuscript
#    pipeline; reliability rises with visit density and the plug-in
#    surface is wigglier than the oracle at low reliability.
# ---------------------------------------------------------------------
f_true <- function(e1, e2, truth) {
  z1 <- (e1 - 78)/8; z2 <- (e2 - 95)/12
  if (truth == "linear")        -0.45*z1 + 0.10*z2
  else if (truth == "additive") -1.2*plogis(-2*z1) + 0.3*tanh(1.2*z2)
  else                          -1.2*plogis(-2*z1) + 0.3*tanh(1.2*z2) + 0.55*z1*z2*(z1 < 0)
}

sim_data <- function(N, truth, visits, t0 = 5, tau = 12, lambda0 = 0.10, gamma = 0.5) {
  b1 <- c(90, -2.5); b2 <- c(70, 5); s1 <- 5; s2 <- 15
  G1 <- matrix(c(9, -0.6, -0.6, 0.25), 2); G2 <- matrix(c(16, 0.8, 0.8, 0.36), 2)
  re1 <- mvrnorm(N, c(0, 0), G1); re2 <- mvrnorm(N, c(0, 0), G2)
  eta1 <- (b1[1] + re1[, 1]) + (b1[2] + re1[, 2]) * t0
  eta2 <- (b2[1] + re2[, 1]) + (b2[2] + re2[, 2]) * t0
  w <- rbinom(N, 1, .5)
  ft <- f_true(eta1, eta2, truth)
  rate <- lambda0 * exp(gamma * w + ft - mean(ft))
  Tt <- rexp(N, rate); Tobs <- pmin(Tt, tau); status <- as.integer(Tt <= tau)
  long <- vector("list", N)
  for (i in 1:N) {
    ni <- sample(visits[1]:visits[2], 1); tt <- sort(runif(ni, 0, 10))
    long[[i]] <- data.frame(id = i, time = tt,
      y1 = (b1[1] + re1[i, 1]) + (b1[2] + re1[i, 2]) * tt + rnorm(ni, 0, s1),
      y2 = (b2[1] + re2[i, 1]) + (b2[2] + re2[i, 2]) * tt + rnorm(ni, 0, s2))
  }
  list(surv = data.frame(id = 1:N, w = w, Tobs = Tobs, status = status,
                         eta1_true = eta1, eta2_true = eta2),
       long = do.call(rbind, long), t0 = t0)
}

# Stage 1: analytic EBLUP current value at t0 + posterior error variance su.
stage1 <- function(d) {
  N <- nrow(d$surv); t0 <- d$t0
  f1 <- lme(y1 ~ time, random = ~ time | id, data = d$long,
            control = lmeControl(opt = "optim", returnObject = TRUE))
  f2 <- lme(y2 ~ time, random = ~ time | id, data = d$long,
            control = lmeControl(opt = "optim", returnObject = TRUE))
  fe1 <- fixef(f1); fe2 <- fixef(f2); r1 <- ranef(f1); r2 <- ranef(f2)
  G1 <- as.matrix(getVarCov(f1)); G2 <- as.matrix(getVarCov(f2)); x0 <- c(1, t0)
  e1 <- e2 <- su1 <- su2 <- numeric(N)
  for (i in 1:N) {
    ti <- d$long$time[d$long$id == i]; Zi <- cbind(1, ti)
    e1[i] <- x0 %*% (fe1 + as.numeric(r1[i, ]))
    e2[i] <- x0 %*% (fe2 + as.numeric(r2[i, ]))
    su1[i] <- x0 %*% solve(crossprod(Zi)/f1$sigma^2 + solve(G1)) %*% x0
    su2[i] <- x0 %*% solve(crossprod(Zi)/f2$sigma^2 + solve(G2)) %*% x0
  }
  data.frame(id = 1:N, eta1_hat = e1, eta2_hat = e2, su1 = su1, su2 = su2)
}

# Stage 2: penalized Cox association surface (ties broken for mgcv cox.ph).
fit_surface <- function(surv, e1, e2) {
  df <- data.frame(Tobs = surv$Tobs + runif(nrow(surv), 0, 1e-5),
                   status = surv$status, w = surv$w, e1 = e1, e2 = e2)
  df <- df[order(df$Tobs), ]
  g <- try(gam(Tobs ~ w + te(e1, e2, k = 5), family = cox.ph(),
               weights = status, data = df), silent = TRUE)
  if (inherits(g, "try-error")) NULL else g
}
edf_of   <- function(g) if (is.null(g)) NA else sum(g$edf[grepl("te\\(e1,e2\\)", names(g$edf))])
surf_grid <- function(g, gg) {
  if (is.null(g)) return(rep(NA, nrow(gg)))
  v <- as.numeric(predict(g, data.frame(w = 0, e1 = gg$e1, e2 = gg$e2),
                          type = "terms")[, "te(e1,e2)"]); v - mean(v)
}
# raw te() term at arbitrary points (uncentered); caller subtracts the grid mean
pred_term <- function(g, e1, e2) {
  if (is.null(g)) return(rep(NA, length(e1)))
  as.numeric(predict(g, data.frame(w = 0, e1 = e1, e2 = e2),
                     type = "terms")[, "te(e1,e2)"])
}
rho_vec <- function(eta, su) var(eta)/(var(eta) + su)   # per-subject reliability

PAL <- function() hcl.colors(40, "YlOrRd", rev = TRUE)
panel <- function(Z, e1g, e2g, ttl, zl) {
  image(e1g, e2g, Z, col = PAL(), zlim = zl, xlab = "Biomarker 1 summary",
        ylab = "Biomarker 2 summary", main = ttl)
  contour(e1g, e2g, Z, add = TRUE, nlevels = 8, col = "grey25", labcex = .6)
}
badge <- function(label, value, ok) {
  col <- if (isTRUE(ok)) "#1a7f37" else "#b35900"
  bg  <- if (isTRUE(ok)) "#dafbe1" else "#fff1e0"
  div(style = sprintf("background:%s;border-left:6px solid %s;padding:10px 14px;
                       border-radius:6px;margin-bottom:8px;", bg, col),
      div(style = "font-size:12px;color:#444;", label),
      div(style = sprintf("font-size:22px;font-weight:700;color:%s;", col), value))
}

# ---------------------------------------------------------------------
# 2. UI
# ---------------------------------------------------------------------
ui <- fluidPage(
  titlePanel("Association-Surface Reliability Explorer"),
  tags$p(style = "color:#555;margin-top:-8px;",
         "Two-stage joint model, live: how estimated-covariate (BLUP) error ",
         "distorts a nonlinear risk surface, and what the per-subject ",
         tags$b("reliability diagnostic \u03c1"), " tells you before any survival fit."),
  sidebarLayout(
    sidebarPanel(width = 3,
      selectInput("truth", "True association surface",
                  c("Linear (T0)" = "linear",
                    "Additive nonlinear (T1)" = "additive",
                    "Interaction (T2)" = "interaction"),
                  selected = "interaction"),
      selectInput("rel", "Measurement density (reliability)",
                  c("Low (4-6 visits)" = "4,6",
                    "Moderate (8-14 visits)" = "8,14",
                    "High (24-44 visits)" = "24,44"),
                  selected = "8,14"),
      sliderInput("N", "Number of subjects (N)", 200, 800, 400, step = 50),
      sliderInput("seed", "Replicate seed (resample)", 1, 200, 11, step = 1),
      checkboxInput("simex", "Add naive surface-SIMEX (slower)", FALSE),
      actionButton("go", "Simulate / refit", class = "btn-primary",
                   style = "width:100%;margin-top:6px;"),
      helpText("The ORACLE surface is fitted on the true latent summaries; the ",
               "PLUG-IN surface on the noisy BLUP summaries. Lower reliability = ",
               "larger BLUP error. Resample the seed to see that the distortion is ",
               "partly systematic (bias) and partly variance.")
    ),
    mainPanel(width = 9,
      tabsetPanel(
        tabPanel("Reliability diagnostic",
          br(),
          fluidRow(
            column(4, uiOutput("box_rho1")),
            column(4, uiOutput("box_rho2")),
            column(4, uiOutput("box_verdict"))
          ),
          plotOutput("relPlot", height = "360px"),
          uiOutput("relText")
        ),
        tabPanel("Surfaces",
          br(),
          fluidRow(
            column(4, uiOutput("box_edf")),
            column(4, uiOutput("box_events")),
            column(4, uiOutput("box_cens"))
          ),
          plotOutput("surfPlot", height = "330px"),
          helpText("True surface vs oracle (true \u03b7) vs plug-in (BLUP \u03b7). ",
                   "At low reliability the plug-in surface is flattened in places ",
                   "and erratic in others \u2014 not a clean attenuation.")
        ),
        tabPanel("Individual prediction",
          br(),
          fluidRow(
            column(5,
              uiOutput("subjUI"),
              div(style = "margin:4px 0 10px 0;",
                actionButton("pick_low",  "Least reliable", class = "btn-sm btn-default"),
                actionButton("pick_high", "Most reliable",  class = "btn-sm btn-default"),
                actionButton("pick_rand", "Random",         class = "btn-sm btn-default")),
              uiOutput("box_irho1"), uiOutput("box_irho2"), uiOutput("box_ipred")),
            column(7, plotOutput("indivPlot", height = "370px"))
          ),
          uiOutput("indivText")
        ),
        tabPanel("About",
          br(),
          HTML("<div style='max-width:760px;font-size:14px;line-height:1.5;'>
          <h4>What this shows</h4>
          <p>A two-stage joint model plugs a BLUP latent summary into a penalized
          Cox <i>association surface</i>. The plugged-in covariate carries a known,
          per-subject error kernel &Sigma;<sub>u,i</sub>. The per-subject
          <b>reliability</b> is</p>
          <p style='text-align:center;'>&rho;<sub>ij</sub> =
          Var(&eta;<sub>ij</sub>) / (Var(&eta;<sub>ij</sub>) +
          [&Sigma;<sub>u,i</sub>]<sub>jj</sub>).</p>
          <p>Values near 1 mean the plug-in covariate is trustworthy; a left-skewed
          &rho; distribution warns that the recovered surface &mdash; and any apparent
          interaction &mdash; cannot be trusted. The conventional <b>0.70</b> trust line
          is marked.</p>
          <h4>How to read it</h4>
          <ul>
          <li><b>Reliability diagnostic</b> tab: the &rho; distribution per axis and a
          TRUST / CAUTION verdict, available before any survival modelling.</li>
          <li><b>Surfaces</b> tab: the true, oracle, and plug-in surfaces side by side.
          Lower the reliability to watch curvature attenuation and variance inflation
          appear.</li>
          <li>The optional <b>surface-SIMEX</b> correction is shown to illustrate that
          it does not reliably recover the truth (it over-extrapolates).</li>
          </ul>
          <p style='color:#777;'>Companion to Bhattacharjee, <i>A reliability diagnostic
          for estimated-covariate error in nonlinear association surfaces of two-stage
          joint models</i>. This is an exploration tool, not a substitute for a full
          Monte-Carlo study.</p></div>")
        )
      )
    )
  )
)

# ---------------------------------------------------------------------
# 3. Server
# ---------------------------------------------------------------------
server <- function(input, output, session) {

  fit <- eventReactive(input$go, {
    v <- as.numeric(strsplit(input$rel, ",")[[1]])
    set.seed(input$seed)
    withProgress(message = "Simulating and fitting...", value = 0.2, {
      d <- sim_data(input$N, input$truth, v); incProgress(0.3)
      s <- stage1(d);                          incProgress(0.3)
      n <- 36
      e1g <- seq(quantile(s$eta1_hat, .03), quantile(s$eta1_hat, .97), length = n)
      e2g <- seq(quantile(s$eta2_hat, .03), quantile(s$eta2_hat, .97), length = n)
      gg <- expand.grid(e1 = e1g, e2 = e2g)
      zt <- f_true(gg$e1, gg$e2, input$truth); zt <- zt - mean(zt)
      go <- fit_surface(d$surv, d$surv$eta1_true, d$surv$eta2_true)
      gp <- fit_surface(d$surv, s$eta1_hat, s$eta2_hat)
      trp <- pred_term(gp, gg$e1, gg$e2); gm <- mean(trp, na.rm = TRUE)
      out <- list(e1g = e1g, e2g = e2g, n = n, gg = gg, N = input$N,
                  truth = input$truth, s = s, surv = d$surv, gp = gp, gm = gm,
                  Zt = matrix(zt, n, n),
                  Zo = matrix(surf_grid(go, gg), n, n), edo = edf_of(go),
                  Zp = matrix(trp - gm, n, n), edp = edf_of(gp),
                  rho1 = rho_vec(s$eta1_hat, s$su1),
                  rho2 = rho_vec(s$eta2_hat, s$su2),
                  cens = mean(1 - d$surv$status), ev = sum(d$surv$status),
                  Zx = NULL)
      if (input$simex) {
        incProgress(0.1, message = "Running SIMEX...")
        zeta <- c(0, 0.6, 1.2, 2); B <- 8
        store <- array(NA, c(length(zeta), nrow(gg)))
        for (z in seq_along(zeta)) {
          acc <- matrix(NA, B, nrow(gg))
          for (b in 1:B) {
            e1b <- s$eta1_hat + rnorm(nrow(s), 0, sqrt(zeta[z]*s$su1))
            e2b <- s$eta2_hat + rnorm(nrow(s), 0, sqrt(zeta[z]*s$su2))
            gb <- fit_surface(d$surv, e1b, e2b); acc[b, ] <- surf_grid(gb, gg)
          }
          store[z, ] <- colMeans(acc, na.rm = TRUE)
        }
        ex <- apply(store, 2, function(y)
          predict(lm(y ~ zeta + I(zeta^2)), newdata = data.frame(zeta = -1)))
        out$Zx <- matrix(ex - mean(ex), n, n)
      }
      out
    })
  }, ignoreNULL = FALSE)

  m1 <- reactive(median(fit()$rho1)); m2 <- reactive(median(fit()$rho2))

  output$box_rho1 <- renderUI(badge("Median reliability \u2014 Biomarker 1",
                                    sprintf("%.2f", m1()), m1() >= 0.7))
  output$box_rho2 <- renderUI(badge("Median reliability \u2014 Biomarker 2",
                                    sprintf("%.2f", m2()), m2() >= 0.7))
  output$box_verdict <- renderUI({
    ok <- m1() >= 0.7 && m2() >= 0.7
    badge("Diagnostic verdict",
          if (ok) "TRUST surface" else "CAUTION", ok)
  })
  output$box_edf <- renderUI(badge("EDF  oracle \u2192 plug-in",
        sprintf("%.1f \u2192 %.1f", fit()$edo, fit()$edp), TRUE))
  output$box_events <- renderUI(badge("Events", sprintf("%d", fit()$ev), TRUE))
  output$box_cens <- renderUI(badge("Censoring", sprintf("%.0f%%", 100*fit()$cens), TRUE))

  output$relPlot <- renderPlot({
    a <- fit()
    d1 <- density(a$rho1, from = 0, to = 1); d2 <- density(a$rho2, from = 0, to = 1)
    par(mar = c(4.2, 4.2, 2, 1))
    plot(d1, col = "#1f6feb", lwd = 3, xlim = c(0, 1),
         ylim = c(0, max(d1$y, d2$y) * 1.05),
         main = "Per-subject reliability \u03c1", xlab = expression(rho[i]),
         ylab = "density")
    lines(d2, col = "#d1495b", lwd = 3)
    abline(v = 0.7, lty = 2, col = "grey40")
    text(0.71, max(d1$y, d2$y) * 0.95, "0.70 trust line", pos = 4,
         col = "grey40", cex = 0.9)
    legend("topleft", c(sprintf("Biomarker 1 (median %.2f)", median(a$rho1)),
                        sprintf("Biomarker 2 (median %.2f)", median(a$rho2))),
           col = c("#1f6feb", "#d1495b"), lwd = 3, bty = "n")
  })

  output$relText <- renderUI({
    a <- fit()
    b1 <- 100*mean(a$rho1 < 0.7); b2 <- 100*mean(a$rho2 < 0.7)
    HTML(sprintf("<div style='color:#555;font-size:13px;'>%.0f%% of subjects fall
      below the 0.70 trust line on Biomarker 1, %.0f%% on Biomarker 2. A surface
      axis that is largely below the line should not be read for interaction or
      near-additivity \u2014 a flat surface there may be attenuation, not biology.</div>",
      b1, b2))
  })

  output$surfPlot <- renderPlot({
    a <- fit()
    Zs <- list(a$Zt, a$Zo, a$Zp); if (!is.null(a$Zx)) Zs <- c(Zs, list(a$Zx))
    zl <- range(unlist(Zs), na.rm = TRUE)
    np <- length(Zs); par(mfrow = c(1, np), mar = c(4, 4, 2.5, 1))
    panel(a$Zt, a$e1g, a$e2g, "True surface", zl)
    panel(a$Zo, a$e1g, a$e2g, sprintf("Oracle (EDF=%.1f)", a$edo), zl)
    panel(a$Zp, a$e1g, a$e2g, sprintf("Plug-in (EDF=%.1f)", a$edp), zl)
    if (!is.null(a$Zx)) panel(a$Zx, a$e1g, a$e2g, "SIMEX-corrected", zl)
  })

  # ---- individual-level prediction + measurement-error cloud ----
  subj <- reactiveVal(1)
  output$subjUI <- renderUI(
    sliderInput("subj", "Subject (i)", 1, fit()$N, min(subj(), fit()$N), step = 1))
  observeEvent(input$subj, subj(input$subj))
  observeEvent(input$pick_low,  { a <- fit(); subj(which.min(pmin(a$rho1, a$rho2)))
    updateSliderInput(session, "subj", value = subj()) })
  observeEvent(input$pick_high, { a <- fit(); subj(which.max(pmin(a$rho1, a$rho2)))
    updateSliderInput(session, "subj", value = subj()) })
  observeEvent(input$pick_rand, { a <- fit(); subj(sample(a$N, 1))
    updateSliderInput(session, "subj", value = subj()) })

  indiv <- reactive({
    a <- fit(); i <- max(1, min(subj(), a$N))
    e1i <- a$s$eta1_hat[i]; e2i <- a$s$eta2_hat[i]
    su1 <- a$s$su1[i];      su2 <- a$s$su2[i]
    pred <- pred_term(a$gp, e1i, e2i) - a$gm
    M <- 400
    u1 <- rnorm(M, 0, sqrt(su1)); u2 <- rnorm(M, 0, sqrt(su2))
    cloud <- pred_term(a$gp, e1i + u1, e2i + u2) - a$gm
    tt <- f_true(a$gg$e1, a$gg$e2, a$truth)
    truth_i <- f_true(a$surv$eta1_true[i], a$surv$eta2_true[i], a$truth) - mean(tt)
    list(i = i, e1i = e1i, e2i = e2i, rho1 = a$rho1[i], rho2 = a$rho2[i],
         pred = pred, lo = quantile(cloud, .05, names = FALSE),
         hi = quantile(cloud, .95, names = FALSE),
         ce1 = e1i + u1, ce2 = e2i + u2, truth_i = truth_i)
  })

  output$box_irho1 <- renderUI({ v <- indiv(); badge("Reliability \u2014 Biomarker 1",
        sprintf("%.2f", v$rho1), v$rho1 >= 0.7) })
  output$box_irho2 <- renderUI({ v <- indiv(); badge("Reliability \u2014 Biomarker 2",
        sprintf("%.2f", v$rho2), v$rho2 >= 0.7) })
  output$box_ipred <- renderUI({ v <- indiv(); badge("Predicted relative hazard",
        sprintf("%.2f   (log-HR %.2f)", exp(v$pred), v$pred),
        (v$rho1 >= 0.7 && v$rho2 >= 0.7)) })

  output$indivPlot <- renderPlot({
    a <- fit(); v <- indiv(); par(mar = c(4, 4, 2.5, 1))
    image(a$e1g, a$e2g, a$Zp, col = PAL(), xlab = "Biomarker 1 summary",
          ylab = "Biomarker 2 summary",
          main = sprintf("Subject %d on the risk surface (\u03c1 = %.2f, %.2f)",
                         v$i, v$rho1, v$rho2))
    contour(a$e1g, a$e2g, a$Zp, add = TRUE, nlevels = 8, col = "grey35", labcex = .6)
    points(v$ce1, v$ce2, pch = 16, cex = .45, col = adjustcolor("#1f6feb", .16))
    points(v$e1i, v$e2i, pch = 21, bg = "white", col = "black", cex = 2.2, lwd = 2)
  })

  output$indivText <- renderUI({
    v <- indiv(); covered <- v$truth_i >= v$lo && v$truth_i <= v$hi
    HTML(sprintf("<div style='color:#555;font-size:13px;max-width:840px;'>
      The white dot is subject %d's plug-in summary; the blue cloud is where this
      subject's <b>measurement error</b> (kernel &Sigma;<sub>u,i</sub>) could place
      them on the risk landscape. Predicted log-HR = <b>%.2f</b>, but the
      estimated-covariate 90%% band spans <b>[%.2f, %.2f]</b> &mdash; a width set
      entirely by this subject's reliability. The true log-HR is %.2f, which lies
      <b>%s</b> the band. A wide cloud spanning different risk regions means the
      individual prediction cannot be trusted, even though the cohort surface looks
      smooth.</div>",
      v$i, v$pred, v$lo, v$hi, v$truth_i, if (covered) "inside" else "outside"))
  })
}

shinyApp(ui, server)
