# .layer.noise.floor (util_dimreduction.R): per layer, the share of its variance a component fitted to its own noise
# reaches. On pure noise it follows (1 + sqrt(p/n))^2 / p, so it is higher for small layers; a layer of MOFA's input
# padded with NA samples is scored on its own samples; a planted factor stays far above the floor.
# .fa.spread (util_factor_atlas.R): layers under their floor do not count.
#   cd src/main/webapp/resources/rscripts/OmicsAnalystR && Rscript tools/test_layer_floor.R
source("R/util_dimreduction.R")
spread <- local({ src <- readLines("R/util_factor_atlas.R"); i <- grep("^\\.fa\\.spread <-", src); eval(parse(text = src[i:(i + 9)])); .fa.spread })
set.seed(2); n <- 120
noise <- function(p, m = n) matrix(rnorm(p * m), p, dimnames = list(paste0("f", seq_len(p)), paste0("s", seq_len(m))))
fl <- .layer.noise.floor(list(a = noise(5000), b = noise(500), c = noise(50)))
mp <- c(a = 5000, b = 500, c = 50); mp <- (1 + sqrt(mp / n))^2 / mp
print(round(100 * rbind(floor = fl, formula = mp), 2))
stopifnot(all(abs(fl / mp - 1) < 0.15), fl["c"] > fl["b"], fl["b"] > fl["a"])
pad <- noise(50); pad[, 1:40] <- NA                                   # 80 samples of this layer, MOFA pads the rest
fp <- .layer.noise.floor(list(c = pad))
stopifnot(abs(fp / ((1 + sqrt(50 / 80))^2 / 50) - 1) < 0.15)
z <- rnorm(n); sig <- noise(50) + outer(rnorm(50), z)                 # one planted factor
X <- sig - rowMeans(sig); top <- svd(X)$d[1]^2 / sum(X^2)
stopifnot(top > 5 * .layer.noise.floor(list(sig))[[1]])
# spread: c's 4% is under its 5% floor, so the factor is "mostly a", not shared; under the floor everywhere: weak, noise
s1 <- spread(c(a = 0.06, b = 0.01, c = 0.04), fl); s2 <- spread(c(a = 0.005, b = 0.01, c = 0.03), fl)
stopifnot(s1$kind == "specific", s1$layers == "a", s2$kind == "weak", isTRUE(s2$noise),
          spread(c(a = 0.06, b = 0.01, c = 0.04))$kind == "shared")   # without floors as before
cat("ok\n")
