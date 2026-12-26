##
## Generate table of scenarios
##
rm(list = ls())
library(kableExtra)

save.result <- TRUE
##
## Scenarios of data
##
load("scenarios/set.RData")

scen <- cbind.data.frame(id = 1:8, set[, -c(3, 4, 7)]) |> round(3)
colnames(scen) <- c(
  "No.",
  "Se",
  "Sp",
  "$\\tau_1^2$",
  "$\\tau_2^2$",
  "$\\tau_{12}$",
  "$s_{mean}$",
  "$\\lambda$",
  "$\\gamma$",
  "SAUC"
)
rownames(scen) <- NULL

## save latex in txt
# sink("scenarios/sce.txt")
kbl(
  scen,
  format = ifelse(save.result, "latex", "html"),
  longtable = F,
  booktabs = T,
  digits = 4,
  align = "r",
  linesep = "",
  escape = FALSE,
  caption = "Scenarios for simulation studies",
  label = "dgp"
) |>
  footnote(
    general = "
    Se and Sp indicate Sensitivity and Specificity, respectively.
    $s_{mean}$ indicates the mean used to generate the within-study variances.
    $\\\\lambda$ is calculated by $\\\\tau_{12}/\\\\tau_2^2$.
    $\\\\gamma$ is calculated by $\\\\theta_1-\\\\lambda\\\\theta_2$.
    SAUC indicates the true SAUC.",
    escape = FALSE,
    threeparttable = TRUE,
    general_title = ""
  )
# on.exit(sink(), add = TRUE)
# sink()

##
##
##
to_sideways <- function(x) {
  if (attr(x, "format") != "latex") {
    return(x)
  }
  out <- sub(
    "\\\\begin\\{table\\}(\\[[^]]*\\])?",
    "\\\\begin{sidewaystable}",
    x
  )
  out <- sub("\\\\end\\{table\\}", "\\\\end{sidewaystable}", out)
  attributes(out) <- attributes(x)
  out
}
n_lead <- 1 # columns with no spanning header (e.g. Scenario)
##
## S1: parameters
##
t_alpha <- vector("list", length = 3)
for (i in 1:3) {
  set <- ifelse(i == 1, "1_1", ifelse(i == 2, "1_0", "0_1"))
  load(paste0("scenarios/true_alpha_", set, ".RData"))
  t_alpha[[i]] <- true.alpha
}

output <- do.call("cbind", t_alpha) |> round(3)
output <- cbind.data.frame(id = 1:8, output)
colnames(output) <- c(
  "No.",
  rep(
    c(
      "$\\alpha_0$",
      "$\\alpha_1$",
      "$\\rho_0$",
      "$\\rho_2$",
      "\\beta_1",
      "\\beta_2"
    ),
    3
  )
)


hdr <- c(
  " " = n_lead,
  "Selection driven by lnDOR" = 6,
  "Selection driven by Se" = 6,
  "Selection driven by Sp" = 6
)

kbl(
  output,
  format = ifelse(save.result, "latex", "html"),
  longtable = FALSE,
  booktabs = TRUE,
  digits = 4,
  align = "r",
  linesep = "",
  escape = FALSE,
  caption = "Scenarios for simulation studies",
  label = "true_alpha"
) |>
  add_header_above(hdr, bold = TRUE, line = TRUE) |>
  to_sideways()


##
## S2: alpha
##
t_alpha <- vector("list", length = 3)
for (i in 1:3) {
  set <- ifelse(i == 1, "0.3_0.3", ifelse(i == 2, "0.3_0", "0_0.3"))
  load(paste0("scenarios/heckman_alpha_", set, ".RData"))
  t_alpha[[i]] <- heckman.alpha
}

output <- do.call("cbind", t_alpha) |> round(3)
output <- cbind.data.frame(id = 1:8, output)
colnames(output) <- c(
  "No.",
  rep(
    c(
      "$\\alpha_0$",
      "$\\alpha_1$",
      "$\\alpha_2$",
      "$\\rho_0$",
      "$\\rho_2$"
    ),
    3
  )
)

hdr <- c(
  " " = n_lead,
  "Selection driven by lnDOR" = 5,
  "Selection driven by Se" = 5,
  "Selection driven by Sp" = 5
)

kbl(
  output,
  format = ifelse(save.result, "latex", "html"),
  longtable = FALSE,
  booktabs = TRUE,
  digits = 4,
  align = "r",
  linesep = "",
  escape = FALSE,
  caption = "Scenarios for simulation studies",
  label = "true_alpha"
) |>
  add_header_above(hdr, bold = TRUE, line = TRUE) |>
  to_sideways()
