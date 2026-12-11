#### Script to download the predator size / optimal prey size (OPS) database of Garcia-Oliva and Wirtz (2025)
#### and fit the TAME OPS model for gelatinous zooplankton (Chaetognatha, Cnidaria, Ctenophora)
#### Database: https://github.com/ovgarol/aquatic-food-webs-Z/blob/main/data/database.csv
#### Paper:    https://www.nature.com/articles/s41559-025-02647-1
if( requireNamespace("rstudioapi", quietly=TRUE) && rstudioapi::isAvailable() ){
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path)) # Change path to R script directory
}

## Download dataset
if( !file.exists('GO2025.csv') ){ # Raw version of the file given in 'URL database'
  file.name = "https://raw.githubusercontent.com/ovgarol/aquatic-food-webs-Z/main/data/database.csv"
  download.file(file.name, destfile="GO2025.csv", mode='w')
}

go = read.csv(file='GO2025.csv') # esd and opt are in microns
# Note: this database already includes the Fuchs (2010) records (source == "Fuchs 2010"),
# so Fuchs2010.csv does not need to be added separately (it would duplicate those entries)

#### Find the specialization s and feeding mode m to fit the OPS model of TAME (functions from fit_OPS_TAME.R)
library(nloptr)

## OPS model following Garcia-Oliva and Wirtz, 2025 (Equation 11)
OPS.model = function(lesd, s, m){
  PFG.list = log( c(50, 1e2, 1e3, 1e4, 1e5, 1e6) )
  PFGi = PFG.list[sapply(lesd, function(x) which.min(abs(x-PFG.list)))] # Corresponding predator feeding group

  Stiff = 0.05 * exp(0.26 * PFGi) # Stiffness

  mf = 0.12 - 0.23 * PFGi # Ref. feeding mode

  smax = 1.9e-2 * PFGi**2 # Max specialization

  sf = s * smax # Scaled specialization

  lops.mod = -1.73 + exp(-sf**2) * (lesd - PFGi) + PFGi -0.011 * (lesd - (PFGi -3))**2 + m + mf + sf/sqrt(Stiff)

  return(lops.mod)
}

## Fit s and m: global search (ISRES) followed by a local refinement (L-BFGS), minimizing the MAE
fit.OPS.model = function(lesd, y.ops, lb, ub, suggestpar){

  RMSE = function(params, lesd, y.ops){

    s = params[1] ; m = params[2]
    ops.mod = OPS.model(lesd, s, m)

    rmse.calculate = function(x, y){
      sum( abs(y - x), na.rm=T ) / length( na.omit(x) ) # MAE
      #sqrt( sum( (y - x)**2, na.rm=T ) / length( na.omit(x) ) ) # RMSD
    }

    rmse = rmse.calculate(y.ops, ops.mod)

    return( rmse )
  }

  # NLOPT
  mod = isres(x0 = suggestpar, fn = RMSE,
              lower = lb, upper = ub, maxeval = 5e5L,
              lesd=lesd, y.ops=y.ops)

  suggestpar = mod$par
  lb = suggestpar * 0.9 * ( (1-sign(mod$par))*0.1 + 1 )
  ub = suggestpar * 1.1 * ( -(1-sign(mod$par))*0.1 + 1 )

  mod = lbfgs(x0 = suggestpar, fn = RMSE,
              lower = lb, upper = ub,
              lesd=lesd, y.ops=y.ops)
  print(mod$value)
  mod.par = mod$par

  return(mod.par)
}

## Extract the data of Chaetognaths, Jellyfish, and Ctenophores
inv.n = c("Chaetognatha", "Cnidaria", "Ctenophora")
gel = go[ which(go$phylum %in% inv.n & go$esd > 0 & go$opt > 0), ]

gel.ops = data.frame( esd    = gel$esd,
                      opt    = gel$opt,
                      spec   = gel$specie,
                      phylum = gel$phylum,
                      source = gel$source )

gel.ops$lesd = log(gel.ops$esd)
gel.ops$lops = log(gel.ops$opt)

## Fit the model to the OPS data
ops.par = fit.OPS.model(gel.ops$lesd, gel.ops$lops,
                        c(-5, 0),
                        c(5, 5),
                        c(0, 1) )
names(ops.par) = c('s', 'm')

gel.ops$lops.mod = OPS.model(gel.ops$lesd, ops.par[1], ops.par[2])
res  = gel.ops$lops - gel.ops$lops.mod
r2   = 1 - sum(res**2) / sum( (gel.ops$lops - mean(gel.ops$lops))**2 )
rmse = sqrt(mean(res**2))

print(ops.par)
cat("n =", nrow(gel.ops), " R2 =", round(r2, 2), " RMSE (log) =", round(rmse, 2), "\n")

ops.df = data.frame(
  ops  = exp( round(mean(gel.ops$lops), 2) ),
  lops = round(mean(gel.ops$lops), 2),
  s    = ops.par[1],
  m    = ops.par[2],
  n    = nrow(gel.ops),
  r2   = r2
)

# write.csv(ops.df, 'ops_gelatinous_params_GO2025.csv', row.names=F)

## Plot: data + fitted OPS model
phy.col = c("Chaetognatha" = rgb(0.2, 0.5, 0.2, alpha=0.7),
            "Cnidaria"     = rgb(0.2, 0.3, 0.9, alpha=0.7),
            "Ctenophora"   = rgb(0.9, 0.1, 0.2, alpha=0.7))

x.seq   = seq( min(gel.ops$lesd) - 0.5, max(gel.ops$lesd) + 0.5, by=0.01 )
ops.mod = OPS.model(x.seq, ops.par[1], ops.par[2])

x11(width=7, height=7)
par(mar=c(3, 4, 1, 1), mgp=c(3, 0.5, 0), cex=1.6, tck=0.02, las=1)

# OPS vs predator size
plot(gel.ops$esd, gel.ops$opt, log='xy', pch=19, col=phy.col[gel.ops$phylum],
     xlim = exp(range(x.seq)), ylim = exp(range(c(gel.ops$lops, ops.mod))),
     xlab = '', ylab = '', xaxt='n')
axis(1, at=c(1e3, 1e4, 1e5), labels=c(1e3, 1e4, 1e5)*1e-3)
lines(exp(x.seq), exp(ops.mod), col='white', lwd=4)
lines(exp(x.seq), exp(ops.mod), lwd=3)
legend('topleft', bty='n', cex=0.9,
       legend = c(names(phy.col), 'model'),
       pch = c(19, 19, 19, NA), col = c(phy.col, 'black', 'gray40'), pt.cex=1.4,
       lty = c(NA, NA, NA, 1), lwd = c(NA, NA, NA, 5), x.intersp=0.3, inset=c(0,-0.01))
# mtext(side=1, expression('predator size, '*mu*'m ESD'), cex=1.6, line=1.7)
mtext(side=1, expression('predator size, mm ESD'), cex=1.6, line=1.7)
mtext(side=2, expression('optimal prey size, '*mu*'m ESD'), cex=1.6, line=2.7, las=0)

# dev.copy2pdf(file='~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/gelatinous_OPS.pdf')
# dev.off()