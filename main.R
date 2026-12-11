#### Script to fit the metabolic activity model to copepod grazing rates
setwd(dirname(rstudioapi::getActiveDocumentContext()$path)) # Change path to R script directory

# TODO check in the fit.model function, and in the OPS function, and remove the case for 3 OPS groups

library(plyr)
library(dplyr)
library(nloptr)
library(mixtools)
library(parallel)
library(gdata)
# library(readxl)
library(shape)
library(GA)
library(KernSmooth) # Function dpih for binwidths of aggregated data based on an extended rule of thumb by Wand (1995)

## Load other source files
source("get_data/get_other_compilations.R")    # Download datasets from Brun et al. (2016) and Pata and Hunt (2023)
source("get_data/get_respiration_data.R")      # Extract the respiration rates from Brun et al. (2016)
source("get_data/get_feeding_behavior_data.R") # Extract the feeding behavior information

## Colors per feeding mode - @TODO change names
col.filter   = rgb(0.2, 0.3, 0.9, alpha = 0.9)
col.ambush   = rgb(0.9, 0.1, 0.2, alpha = 0.9)
col.switcher = 'gray50'

## Read the OPS dataset
modb = read.csv(file = "copepod_ops_database.csv", header = T)
# modb = read.csv(file = "modb.csv", header = T)
modb$lops = log(modb$ops)
modb$lesd = log(modb$pred.esd)

# library(mclust)
# plot(Mclust(modb$lops), what='uncertainty')

## Split the OPS values into groups
find.ops.group = function(lops = modb$lops){
  # Fit a gaussian mixture model with the AIC criteria to find the specialization groups, using the s
  wmult = makemultdata(lops, cuts = seq(1, 7, by=0.5))                     # Prepared subsets of data to fit mixed gaussians on
  multmixmodel.sel(wmult, comps=1:length(seq(1, 7, by=0.5)), epsilon=1e-3) # AIC selects 2 kernels
  w1 = normalmixEM(lops, lambda = 0.5, mu = c(1,7), arbvar=F)
  #w1 = normalmixEM(modb$lops, lambda=0.5, arbmean=T, arbvar=F)
  
  # Choose the group by using the posterior probabilities of observation
  g=rep(NA, length(lops))
  g[w1$posterior[,1] < w1$posterior[,2]] = 2
  g[w1$posterior[,1] >= w1$posterior[,2]] = 1
  
  return(g)
}

# Check the probability of returning 2 groups of OPS
# n=1000 ; groups.number=rep(NA, n)
# for(ni in 1:n){
#   groups.number[ni] = length(unique(find.ops.group(modb$lops)) ) # 1 or 2 groups?
# }
# length(groups.number[groups.number==2]) / length(groups.number) # 88 % of the time, there are 2 groups

# Make sure there are 2 groups of OPS, otherwise the script does not work properly
g=1
while(length( unique(g) )!=2){
  g=find.ops.group(modb$lops)
}

modb$gp.k = g
plot(modb$lesd, modb$lops, col = modb$gp.k, pch=19)

## Read the Imax data

# Plot the raw Imax dataset
pref = read.csv(file = "copepod_feeding_rates.csv")

## Select the max Ingestion rate per study and species/stage; a bit less evolved than the OPS detection
pref$ind.row = row(pref)[,1]
pref.max = ddply(pref[which(!is.na(pref$Imax.at.15.degreeC..mugC.mugC.1.h.1.)),], 
                 .(species, stage, primary.reference), summarize,
                 i.max = ind.row[ which.max(Imax.at.15.degreeC..mugC.mugC.1.h.1.) ] )

pref.max = pref[pref.max$i.max,]
pref.max = add_feeding_trait(pref.max, feeding.behavior)

## Give an OPS group to Imax

# Give a 'Low' or 'High' criteria for the groups
gp.mops = ddply(modb, .(gp.k), summarize, mops = mean(lops, na.rm=T))
# gp.mops$group = c('low', 'high')[c( which.min(gp.mops$mops), which.max(gp.mops$mops) )]
# 
# modb = merge(modb, gp.mops[c('gp', 'group')], by='gp')

# Based on distance of prey_esd to the mean OPS
pref.max$gp.k = NA
dist.high = abs( log(pref.max$prey.esd) - gp.mops$mops[gp.mops$gp.k==2] ) # Or w1$mu?
dist.low  = abs( log(pref.max$prey.esd) - gp.mops$mops[gp.mops$gp.k==1] )

pref.max$gp.k[dist.high < dist.low]  = 2
pref.max$gp.k[dist.high >= dist.low] = 1

plot(log(pref.max$pred.esd), log(pref.max$Imax.at.15.degreeC..mugC.mugC.1.h.1.), col = pref.max$gp.k, pch=19)

## Adding the feeding behavior traits to the other datasets
modb      = add_feeding_trait(modb, feeding.behavior)
resp.data = add_feeding_trait(resp.data, feeding.behavior)

## Function to add the plot coding (pch, color) to the dataset
add_graphics_trait = function(dt, is.group.ops=F){
  
  # if(is.group.ops){
  #   dt$colo                   = col.filter
  #   dt$colo[dt$group=='high'] = col.ambush
  # }
  # 
  # dt$pch = 18 # Other
  # dt$pch[dt$ac=='P'] = 1
  # dt$pch[dt$ac=='A'] = 19

  dt$pch = 19 # Other
  dt$colo = 'gray50'
  dt$colo[dt$ac=='P'] = col.ambush
  dt$colo[dt$ac=='S'] = 'darkorange'
  dt$colo[dt$ac=='A'] = col.filter
  
  # + feeding mode detail
  dt$colo.fm = 'gray50'
  dt$colo.fm[dt$detail=='mixed'] = 'darkorange'
  dt$colo.fm[dt$detail=='filter'] = 'blue'
  dt$colo.fm[dt$detail=='ambusher'] = 'red'
  dt$colo.fm[dt$detail=='cruiser'] = 'brown'
  
  return(dt)
}

modb      = add_graphics_trait(modb,     is.group.ops=T)
pref.max  = add_graphics_trait(pref.max, is.group.ops=T)
resp.data = add_graphics_trait(resp.data)

pref.max$lesd  = log(pref.max$pred.esd)
resp.data$lesd = log(resp.data$esd)

plot(modb$lesd, modb$lops, pch=19, col=modb$colo)
plot(pref.max$pred.esd, pref.max$Imax.at.15.degreeC..mugC.mugC.1.h.1., pch=19, 
     col=pref.max$colo, log='xy')
plot(resp.data$esd, resp.data$r, pch=19, col=resp.data$colo, log='xy')

add_OPS_colo = function(dt, is.resp.dt=F, ops.dt=modb){ # Add colors related to the OPS group
  
  if(is.resp.dt){ # Need to check the OPS group in the respiration dataset
    dt$gp.k = NA # Initialize
    
    dt.stage = dt$stage
    dt.stage[dt.stage %in% c('F', 'M')] = 'A' # Adults
    dt.species = gsub("\\s*\\([^\\)]+\\)","",dt$species) # Remove parentheses to compare
    
    for(li in 1:nrow(dt)){
      di = dt[li,]
      
      # print(li)
      # Search for same species and closest stage or size
      ind.species = grep(dt.species[li], ops.dt$species)
      
      if(length(ind.species)>0){
        ind.stage = intersect(ind.species, which(dt.stage[li] == ops.dt$stage))
        
        if(length(ind.stage)<1){
          ind.stage = which.min(abs(dt$lesd[li] - ops.dt$lesd[ind.species]))
          if(length(ind.stage)>0){dt$gp.k[li] = ops.dt$gp.k[ind.species][ind.stage]}
          
        }else{
          dt$gp.k[li] = max(ops.dt$gp.k[ind.stage])
        }
      }
    }
  }
  
  dt$colo = 'gray50'
  dt$colo[dt$gp.k==1] = rgb(0.6, 0.72, 0.3)
  # dt$colo[dt$gp.k==2] = rgb(0.3, 0.4, 0.8)
  dt$colo[dt$gp.k==2] = rgb(0.26, 0.02, 0.)
  # dt$colo[dt$gp.k==4] = rgb(0.8, 0.23, 0.2)
  
  return(dt)
}

modb = add_OPS_colo(modb)
plot(modb$lesd, modb$lops, pch=19, col=modb$colo)

pref.max = add_OPS_colo(pref.max)
plot(pref.max$pred.esd, pref.max$Imax.at.15.degreeC..mugC.mugC.1.h.1., pch=19, 
     col=pref.max$colo, log='xy')

resp.data = add_OPS_colo(resp.data, is.resp.dt=T)
plot(resp.data$esd, resp.data$r, pch=19, col=resp.data$colo, log='xy')

## Preparing the datasets and convert rates to .d-1 for better plotting
pref.max$imax = pref.max$Imax.at.15.degreeC..mugC.mugC.1.h.1. * 24
resp.data$r   = resp.data$r * 24

## Functions to fit a new specialization model
activity = function(lesd, params){
  k_a=params[1]; a_f=params[2]; a_shift=params[3]
  
  a = ( a_f + exp(-k_a*(lesd-a_shift)) ) / ( 1 + exp(-k_a*(lesd-a_shift)) )
  
  return( a )
}

ops.specialization = function(lesd, params, params.activity.1=NULL, params.activity.2=NULL, linear=F){
  specialization=params[1]; m=params[2]

  if(!linear){ # Bifurcation
    if(is.null(params.activity.2)){
      a = activity(lesd, params.activity.1)
    }else{
      a = activity(lesd, params.activity.1) * activity(lesd, params.activity.2)
    }
  }else{ # Feeding mode constant
    a = 1
  }
  
  lops.estim = exp(-specialization**2) * lesd + m * a
    
  return(lops.estim)
}

imax.new = function(params, params.activity.1, params.activity.2, params.scale.1, params.scale.2, lesd, lops, n){
  a0 = params[1] # See Wirtz, 2013
  v = params[2]
  
  #lops = a1 * lops
  a = n * a0 * (lesd -(-1)**n * lops)
  
  a.lim=2
  a[which(a < 0.0)] = 0
  a[which(a > a.lim)] = a.lim
  
  a.scale = activity(lesd, params.scale.1) * activity(lesd, params.scale.2)
  act  = activity(lesd, params.activity.1) * activity(lesd, params.activity.2)
  vdig = v * act
  
  # Eq.4 in Wirtz JPR 2013 with additional factor e^8: 172h-1*24*e^-8 = 1.4 d-1
  Imax = 6 * vdig * exp( (a + (a.lim - a) * lops + (a - a.lim-1) * lesd) * a.scale ) *24
  
  return( list(Imax, a) )
}

resp.imax = function(params, params.activity.1, params.activity.2, params.scale.1, params.scale.2, lesd){
  gamma = params[1]
  r0    = params[2]
  a_shift = params[3]

  a.scale = activity(lesd, params.scale.1) * activity(lesd, params.scale.2)
  a = activity(lesd, params.activity.1) * activity(lesd, params.activity.2)
  resp.mod = r0 * a * exp(gamma*lesd * a.scale) *24
  return(resp.mod)
}

## Size limits of the feeding modes
# - ac_1: size where other behaviors are more likely than P
# - ac_2: size where active behavior becomes more likely than switching, 
#         or where the probability of switching decreases (eg. peak of density) in the bootstrap
#         it helps to keep ac_2 defined if switchers are under represented by the resample  
derive.esd.limits = function(lesd, fm, n.grid=512, lesd.max.peak=log(1000)){
  fm.groups = split(lesd, fm)
  if(!all(c('P', 'S', 'A') %in% names(fm.groups))) return(c(NA, NA))
  
  lesd.seq = seq(min(lesd), max(lesd), length.out=n.grid)
  bw       = bw.nrd0(lesd)
  
  dens.fm = do.call(cbind, lapply(fm.groups, function(x){
    d = density(x, bw=bw, from=min(lesd.seq), to=max(lesd.seq), n=n.grid)
    d$y * length(x)
  }))
  prob.fm = dens.fm / rowSums(dens.fm)
  
  # ac_1: P drops below 0.5
  ac.1 = lesd.seq[ which(prob.fm[, 'P'] <= 0.5)[1] ]
  
  # ac_2: first size after the switcher peak where active feeders are more likely than switchers
  w      = which(lesd.seq < lesd.max.peak)
  k.peak = w[ which.max(prob.fm[w, 'S']) ]
  after  = k.peak:n.grid
  ac.2   = lesd.seq[ after[ which(prob.fm[after, 'A'] > prob.fm[after, 'S'])[1] ] ]
  
  c(ac.1, ac.2)
}

## Derive the esd limits of size classes
# Take only the adults
# ind.adults.pref = intersect(is.na(pref.max$stage),
#                             which(pref.max$stage %in% c('', 'F', 'M', 'CV + F', 'CV + A',
#                                                         'A', 'CVI M', 'CVI F')) )
# 
# ind.adults.resp = which(resp.data$stage %in% c('?', 'F', 'M', 'A'))
# 
# # Only adults
# fm.dt = na.omit( rbind( pref.max[ind.adults.pref,   c('species', 'pred.esd', 'ac')],
#                         setNames(resp.data[ind.adults.resp, c('species', 'esd', 'ac')], c('species', 'pred.esd', 'ac')) )
# )

# Take adults + copepodites
ind.adults.pref = grep('N', pref.max$stage, fixed=T, invert=T)
ind.adults.resp = grep('N', resp.data$stage, fixed=T, invert=T)

fm.dt = na.omit( rbind( pref.max[ind.adults.pref,   c('species', 'stage', 'pred.esd', 'ac')],
                        setNames(resp.data[ind.adults.resp, c('species', 'stage', 'esd', 'ac')], 
                                 c('species', 'stage', 'pred.esd', 'ac')) )
)

fm.dt$lesd = log(fm.dt$pred.esd)

# fm.dt$UID  = paste(fm.dt$species, fm.dt$stage)
# 
# fm.dt = fm.dt %>% group_by(UID) %>% summarize(lesd = mean(lesd, na.rm=T), ac=unique(ac))

# All copepods
# fm.dt = na.omit( rbind( pref.max[c('species', 'pred.esd', 'ac')],
#                         setNames(resp.data[c('species', 'esd', 'ac')], c('species', 'pred.esd', 'ac')) )
# )

esd.limits = derive.esd.limits(fm.dt$lesd, fm.dt$ac)

## Conceptual figure of the metabolic speed of copepods ----
# Continuous distribution
# df has columns: size, group
fm.groups = split(fm.dt$lesd, fm.dt$ac)

# common lESD-grid and bandwidth so all groups are smoothed the same way
lesd.seq = seq(min(fm.dt$lesd), max(fm.dt$lesd), length.out = 512)
bw       = bw.nrd0(fm.dt$lesd)

# density for each group, weighted by sample size so group prevalence matters
dens_list = lapply(fm.groups, function(x) {
  d = density(x, bw = bw, from = min(lesd.seq), to = max(lesd.seq), n = length(lesd.seq))
  d$y * length(x)   # weight by n so bigger groups contribute proportionally more
})

dens_fm = do.call(cbind, dens_list)     # Normlized densities of feeding groups
prob_fm = dens_fm / rowSums(dens_fm)    # normalize across groups -> probability at each size
prob_fm = prob_fm[,c('P','S','A')]      # modify order for plotting
cum_mat  = t(apply(prob_fm, 1, cumsum)) # cumulative sums for stacking

x11(height=7, width=14)

lesd.shift = agg.par[c('ac_1', 'ac_2')]
x.seq.theoric = seq(lesd.shift[1]-1, lesd.shift[2]+1, length.out=200)

params.a.metab.1 = agg.par[c('ka', 'af_metab', 'ac_1')]
params.a.metab.2 = agg.par[c('ka', 'af_metab', 'ac_2')]
ac = activity(x.seq.theoric, params.a.metab.1) * activity(x.seq.theoric, params.a.metab.2)

# Add limits of the feeding modes (same definition as in the bootstrap, see derive.esd.limits):
# P < 50%, and active feeding more probable than switching after the switcher peak
# esd.limits = c(lesd.seq[ which(prob_fm[,'P']<=0.5)[1] ],
#                lesd.seq[ which(prob_fm[,'S']<=0.5 & lesd.seq>=log(400))[1] ] )

# Free space for the drawing of feeding modes
par(fig=c(0,0.5,0.7,0.95), mgp=c(3, 0.3, 0), mar=c(2.5, 3.5, 0.1, 0.1), tck=0.04, cex=1.6)
plot(NULL, xlim = c(0, 1), ylim = c(0, 1), ann = F, axes=F)
mtext(side=3, 'A', line=0.3, cex=1.5, font=2, 
      at=par('usr')[1] - abs(diff(par('usr')[1:2]))*0.1, xpd=T)

# Size distribution of foraging modes
par(fig=c(0,0.5, 0,0.7), new=T)

# Foraging modes distribution
cols = c('P'=col.ambush, 'S'='darkorange', 'A'=col.filter)
plot(NULL, xlim = range(x.seq.theoric), ylim = c(0, 1),
     ann = F, xaxt='n', yaxt='n',
     xaxs='i', yaxs='i')

# Stripped area, no adult data
polygon(c( c(0,min(lesd.seq)), rev(c(0,min(lesd.seq)))), 
        c( c(0,0), c(10,10)),
        density=4, angle=45, lwd=10,
        col = 'gray90', border = NA)

polygon(c( range(lesd.seq), rev(range(lesd.seq))), 
        c( c(0,0), c(10,10)), col = 'white', border = NA) # Clean background

# Polygons of behaviors
prev = rep(0, length(lesd.seq))
for( i in seq_len(ncol(prob_fm)) ){ # names are A, P, S
  polygon(c(lesd.seq, rev(lesd.seq)), c(prev, rev(cum_mat[, i])),
          col = adjustcolor(cols[ colnames(prob_fm)[i] ], alpha.f=0.9), 
          border = NA)
  prev = cum_mat[, i]
}

abline(v=esd.limits, lty=2, lwd=4, col='white')
# abline(h=0.5, lty=1, lwd=3, col='gray40')
lines(x=range(lesd.seq), y=rep(0.5, 2), lty=1, lwd=3, col='gray40')
mtext(side=2, 'nauplii', line=-2., cex=1.6)

axis(2, at=c(0, 0.5, 1), labels=c(0, 0.5, 1), tck=0.04, las=1)
axis(1, at=log(c(100, 200, 500, 1e3, 2e3)), labels=c(100, 200, 500, 1e3, 2e3), tck=0.04)

# mtext(side=3, 'B', line=0.3, cex=1.5, font=2, 
# at=par('usr')[1] - abs(diff(par('usr')[1:2]))*0.1, xpd=T)
# mtext(side=2, 'frequency of observations', line=2., cex=1.6)
mtext(side=2, 'relative frequency of behaviors', line=2., cex=1.6)
mtext(side=1, expression('copepod body size, ESD ' *mu *'m'), line=1.6, cex=1.6)

# Legend - banner
par(fig=c(0,0.5,0.7,0.75), mar=c(0, 3.5, 0, 0.1), new=T)

# x.lim = range(lesd.seq)
x.lim = range(x.seq.theoric)
plot(0:1, 0:1, type='n', ann=F, ylim=c(0, 1), xlim=x.lim, axes=F, xaxs='i') # xaxs='i' for cancelling shift in text

text(x=(esd.limits[1] + min(lesd.seq))/2, y=0.5, 'Passive', col=col.ambush, adj=0.5)
text(x=(esd.limits[1] + esd.limits[2])/2, y=0.5, 'Switcher', col='darkorange', adj=0.5)
text(x=(esd.limits[2] + max(x.lim))/2, y=0.5, 'Active foraging', col=col.filter, adj=0.5)

# Theoretical figure
par(fig=c(0.5,1, 0.,0.95), mgp=c(3, 0.5, 0), mar=c(2.5, 3.5, 0.1, 0.1), tck=0.04, new=T)

plot(x.seq.theoric, ac, lwd=5, 
     col='gray60', ann=F, type='l', yaxt='n', xaxt='n', xaxs='i')

axis(1, at=log(c(100, 200, 500, 1e3, 2e3)), labels=c(100, 200, 500, 1e3, 2e3), tck=0.02)
axis(2, at=c(min(ac), max(ac)),
     labels=c(1, expression(alpha['max'])), las=1 )

abline(v=esd.limits, lty=2, lwd=4, col='gray50')

# text(x=rep(esd.limits[1], 3)*1.01, 
#      y=par('usr')[3] + abs(diff(par('usr')[3:4]))*0.5-c(0,1.2,2.4),
#      labels=c('+ metabolic rates', '+ swimming', '+ predation risk'), adj=0, srt=55)

# text(x=rep(par('usr')[1], 3)*1.01,
#      y=par('usr')[3] + abs(diff(par('usr')[3:4]))*0.3-c(0,0.7,1.4),
#      labels=c('metabolic rates', 'motile activity', 'predation risk'), adj=0)
text(x=rep(par('usr')[1], 2)*1.01,
     y=par('usr')[3] + abs(diff(par('usr')[3:4]))*0.3-c(0,0.7),
     labels=c('metabolic rates', 'motile activity'), adj=0)
text(x=par('usr')[1]*1.01,
     y=par('usr')[3] + abs(diff(par('usr')[3:4]))*0.35,
     labels='Low', adj=0, font=2)

text(x=par('usr')[1]*1.5,
     y=par('usr')[3] + abs(diff(par('usr')[3:4]))*0.8,
     labels='High', adj=0, font=2)

mtext(side=1, expression('copepod body size, ESD ' *mu *'m'), line=1.5, cex=1.5)
mtext(side=2, expression('metabolic activity ' *alpha *', relative to the min.'), line=1.2, cex=1.5)
mtext(side=3, 'B', line=0.3, cex=1.5, font=2, 
      at=par('usr')[1] - abs(diff(par('usr')[1:2]))*0.1, xpd=T)

# Legend - banner
par(fig=c(0.5,1,0.95,1), mar=c(0, 3.5, 0, 0.1), new=T)

x.lim = range(x.seq.theoric)
plot(0:1, 0:1, type='n', ann=F, ylim=c(0, 1), xlim=x.lim, axes=F, xaxs='i') # xaxs='i' for cancelling shift in text

lines(x = c(min(lesd.seq), esd.limits[1])*0.99, y = rep(0, 2), lty = 1, lwd=4, col=col.ambush)
lines(x = c(esd.limits[1], esd.limits[2]), y = rep(0, 2), lty = 1, lwd=4, col='darkorange')
lines(x = c(esd.limits[2], 10)*c(1.01,1), y = rep(0, 2), lty = 1, lwd=4, col=col.filter)

text(x=(esd.limits[1] + min(lesd.seq))*0.99/2, y=0.5, 'Passive', col=col.ambush, adj=0.5)
text(x=(esd.limits[1] + esd.limits[2])/2, y=0.5, 'Switcher', col='darkorange', adj=0.5)
text(x=(esd.limits[2] + x.lim[2])/2, y=0.5, 'Active', col=col.filter, adj=0.5)

dev.copy2pdf(file='~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/activity_ESD.pdf')
dev.off()
## ----

## Fit the OPS, Imax, and Resp with one framework
fit.all = function(lesd.ops, y.ops, ops.group, lesd.imax, y.imax, imax.group, lesd.resp, y.resp, lb, ub, suggestpar, n=1){
  
  RMSE = function(params, lesd.ops, y.ops, lesd.imax, y.imax, lesd.resp, y.resp, n0){
    params = setNames(params, names.par)

    # Fix some paremeter values?
    # params[c('ac_1', 'ac_2')] = c(5.5, 6.5)
    
    params.ops  = params[c('s', 'm')]
    params.imax = params[c('b0', 'vdig')]
    params.resp = params[c('gamma', 'r0', 'af_scale')]
    
    #ops.mod  = ops.specialization(lesd.ops, params.ops) # No bifurcation
    params.a.ops.1 = params[c('ka', 'af_ops', 'ac_1')]
    params.a.ops.2 = params[c('ka', 'af_ops', 'ac_2')]
    
    # Special rule for the shift
    # params.a.ops.1['af_ops'] = params.a.ops.1['af_ops'] * params.a.ops.1['ac_1']
    # params.a.ops.2['af_ops'] = params.a.ops.2['af_ops'] * params.a.ops.2['ac_2']
    
    # ind.ops.low  = which(lesd.ops < params['ac_1'] | ops.group==1) # All points before the shift of in the 'low' group
    # ind.ops.mid  = which(lesd.ops < params['ac_1'] | ops.group==2) 
    # ind.ops.high = which(lesd.ops < params['ac_2'] | ops.group==3) 
    ind.ops.low  = which(ops.group==1) # All points in the 'low' OPS group
    ind.ops.mid  = which(ops.group==2) 
    # ind.ops.high = which(ops.group==4) 
    
    ops.mod.low  = ops.specialization(lesd.ops[ind.ops.low], params.ops, linear=T)
    ops.mod.mid  = ops.specialization(lesd.ops[ind.ops.mid], params.ops, params.a.ops.1)
    # ops.mod.high = ops.specialization(lesd.ops[ind.ops.high], params.ops, params.a.ops.1, params.a.ops.2)
    
    params.a.metab.1 = params[c('ka', 'af_metab', 'ac_1')]
    params.a.metab.2 = params[c('ka', 'af_metab', 'ac_2')]
    
    params.a.scale.1 = params[c('ka', 'af_scale', 'ac_1')]
    params.a.scale.2 = params[c('ka', 'af_scale', 'ac_2')]
    
    # imax.mod = imax.new(params.imax, lesd.imax, 
    #                     ops.specialization(lesd.imax, params.ops), n0)[[1]]
    # ind.imax.low  = which(lesd.imax < params['ac_1'] | imax.group==1) # All points before the shift of in the 'low' group
    # ind.imax.mid  = which(lesd.imax < params['ac_1'] | imax.group==2) 
    # ind.imax.high = which(lesd.imax < params['ac_2'] | imax.group==3) 
    ind.imax.low  = which(imax.group==1) # All points before the shift of in the 'low' group
    ind.imax.mid  = which(imax.group==2) 
    # ind.imax.high = which(imax.group==4) 
    
    imax.mod.low = imax.new(params.imax, params.a.metab.1, params.a.metab.2,
                            params.a.scale.1, params.a.scale.2, lesd.imax[ind.imax.low], 
                            ops.specialization(lesd.imax[ind.imax.low], params.ops, linear = T), n0)[[1]]
    imax.mod.mid = imax.new(params.imax, params.a.metab.1, params.a.metab.2, 
                            params.a.scale.1, params.a.scale.2, lesd.imax[ind.imax.mid], 
                             ops.specialization(lesd.imax[ind.imax.mid], params.ops, params.a.ops.1), n0)[[1]]
    # imax.mod.high = imax.new(params.imax, params.a.metab.1, params.a.metab.2, 
    #                          params.a.scale.1, params.a.scale.2, lesd.imax[ind.imax.high], 
    #                          ops.specialization(lesd.imax[ind.imax.high], params.ops, params.a.ops.1, params.a.ops.2), n0)[[1]]
    
    resp.mod = resp.imax(params.resp, params.a.metab.1, 
                         params.a.metab.2, params.a.scale.1, params.a.scale.2, lesd.resp)
    
    rmse.calculate = function(x, y, normalize=T, log.var=T){
      #if(sd.use) sd.y = sd(y, na.rm=T) else sd.y = 1
      if(log.var){ x=log(x); y=log(y) }
      if(normalize) sd.x = sd(x, na.rm=T) else sd.x = 1
      
      #sqrt( sum( (y - x)**2, na.rm=T ) / sd.y) / length( na.omit(x) )
      # sum( abs(y - x), na.rm=T ) / sd.y / length( na.omit(x) )
      sum( abs(y - x), na.rm=T ) / length( na.omit(x) ) / sd.x   # NMAE
      # sqrt( sum( (y - x)**2, na.rm=T ) / length( na.omit(x) ) ) / sd.x # NRMSD
    }

    #rmse.ops = rmse.calculate(y.ops, ops.mod) # No bifurcation
    
    # Choose the closest branch, can be sensitive to fit
    # rmse.ops.high = rmse.calculate(y.ops, ops.mod.high)
    # rmse.ops.low = rmse.calculate(y.ops, ops.mod.low)
    # rmse.ops = apply(rbind(rmse.ops.high, rmse.ops.low), 2, 'min', na.rm=T)
    
    # Based on group, data partitioning more robust
    # rmse.ops = rmse.calculate(y.ops[c(ind.ops.high, ind.ops.mid, ind.ops.low)], 
    #                           c(ops.mod.high, ops.mod.mid, ops.mod.low),
    #                           log.var=F)
    rmse.ops = rmse.calculate(y.ops[c(ind.ops.mid, ind.ops.low)], 
                              c(ops.mod.mid, ops.mod.low),
                              log.var=F)

    # rmse.imax = rmse.calculate(y.imax[c(ind.imax.high, ind.imax.mid, ind.imax.low)],
    #                            c(imax.mod.high, imax.mod.mid, imax.mod.low)
    #                            )
    rmse.imax = rmse.calculate(y.imax[c(ind.imax.mid, ind.imax.low)],
                               c(imax.mod.mid, imax.mod.low)
                              )
    
    rmse.resp = rmse.calculate(y.resp, resp.mod)
    rmse = ( rmse.ops + rmse.imax + rmse.resp ) /3
    # rmse = (rmse.resp + rmse.imax)/2
    # rmse = rmse.imax
    
    return( rmse )
  } 
  
  # NLOPT
  # mod = isres(x0 = suggestpar, fn = RMSE,
  #             lower = lb, upper = ub, maxeval = 5e5L,
  #             lesd.ops=lesd.ops, y.ops=y.ops,
  #             lesd.imax=lesd.imax, y.imax=y.imax,
  #             lesd.resp=lesd.resp, y.resp=y.resp, n0=n)
  mod = crs2lm(x0 = suggestpar, fn = RMSE,
               lower = lb, upper = ub, maxeval = 6e5L,
               pop.size = 80 * (length(suggestpar) + 1),
               lesd.ops=lesd.ops, y.ops=y.ops,
               lesd.imax=lesd.imax, y.imax=y.imax,
               lesd.resp=lesd.resp, y.resp=y.resp, n0=n)

  # suggestpar = mod$par
  # lb = suggestpar * 0.9 * ( (1-sign(mod$par))*0.1 + 1 )
  # ub = suggestpar * 1.1 * ( -(1-sign(mod$par))*0.1 + 1 )
  # 
  # mod = lbfgs(x0 = suggestpar, fn = RMSE,
  #             lower = lb, upper = ub,
  #             lesd.ops=lesd.ops, y.ops=y.ops,
  #             lesd.imax=lesd.imax, y.imax=y.imax,
  #             lesd.resp=lesd.resp, y.resp=y.resp, n0=n)
  
  print(mod$value)
  mod.par = mod$par
  
  return( mod.par )
}

# Remove the max extrema
# pref.max = pref.max[ which(pref.max$imax<=0.25*24), ]

# Parameters for the non-linear model fit
names.par = c('af_ops', 'af_metab', 'af_scale',
              'ka', 'ac_1', 'ac_2',
              's', 'm',
              'b0', 'vdig',
              'gamma', 'r0')

lb = setNames( c(1, 1, 1,
                 1, esd.limits[1], esd.limits[2],
                 0, 0, 
                 0.0, 0.0,
                 -1.3, 0.),
                 names.par )

ub = setNames( c(5, 15, 1,
                 30, esd.limits[1], esd.limits[2],
                 10, 10,
                 0.3, 0.4,
                 -0.5, 1.5), 
                 names.par )

suggestpar = setNames( c(1.9, 3.4, 1,
                         2, esd.limits[1], esd.limits[2],
                         5, 3,
                         0.24, 0.07,
                         -1, 0.4),
                       names.par )

## Visualizing the distribution of observations - skewed to large copepods
fit.dens.plot = function(ops.dt=modb, imax.dt=pref.max, resp.dt=resp.data){
 
  # Refined rule from Hardle et al (2004)
  thumbs.rule = function( esd.data ){
    logesd = rep( esd.data, max( 1, 3-length(esd.data) ) )
    # Avoid error if only one point (if more than 1 point, does not change anything)
    
    R = quantile(logesd, probs=c(0.25, 0.75)) 
    h = 1.06 * min( sd(logesd) , (R[2] - R[1])/1.34 ) * length(logesd) ** (-1/5)
    return(h) } 
  
  # Or per dataset?
  x.obs = c(ops.dt$lesd, imax.dt$lesd, resp.dt$lesd[which(!is.na(resp.dt$lesd))])
  bw.bin = thumbs.rule( x.obs )
  print( paste('bw =', round(bw.bin, 2)) )
  
  x.lim = c(4, 8.5)
  
  # Get the colors
  col.low.ops  = unique(ops.dt$colo[ops.dt$gp.k==1])
  col.mid.ops  = unique(ops.dt$colo[ops.dt$gp.k==2])
  col.uncl.ops = unique(resp.dt$colo[is.na(resp.dt$gp.k)])
  # col.high.ops = unique(ops.dt$colo[ops.dt$gp.k==4])
  
  # Model fit
  par(fig=c(0,1,0.66,1), mgp=c(3, 0.3, 0), cex=1.5, mar=c(2.5, 4, 0.5, 0.1), tck=0.04, xpd=F)
  
  # Density of observations
  plot.dens = function(dat, per.gp=T){
    if(!per.gp){dat$gp.k=1; dat$colo='gray50'}
    
    for(gi in unique(dat$gp.k)){
      ind.gi = which(dat$gp.k==gi & !is.na(dat$lesd))
      
      d = density(dat$lesd[ind.gi], bw=thumbs.rule(dat$lesd[ind.gi]), 
                  from = min(x.lim), to = max(x.lim), n = 200)
      polygon(c(d$x, rev(d$x)), c(rep(0, length(d$x)), rev(d$y)), border=NA, 
              col=adjustcolor(unique(dat$colo[ind.gi]), alpha.f=0.5))
    }
  }
  
  # OPS
  plot(0:1, 0:1, type='n', ann=F, ylim=c(0, 1), xlim=x.lim, xaxt='n', yaxt='n', xaxs='i', yaxs='i')
  plot.dens(ops.dt)
  axis(2, at=c(0, 0.5, 1), labels=c(0, 0.5, 1), tck=0.04, las=1)
  axis(1, at=log(c(100, 200, 500, 1e3, 2e3)), labels=F, tck=0.04)
  mtext(side=3, adj=0.04, 'A OPS observations', line=-1.4, cex=1.5, font=2)
  
  text(x=log(100), y=0.5,  'low OPS', adj=0., col=col.low.ops)
  text(x=log(900), y=0.5, 'high OPS', adj=0., col=col.mid.ops)
  
  # Imax
  par(fig=c(0,1,0.33,0.66), new=T)
  
  plot(0:1, 0:1, type='n', ann=F, ylim=c(0, 1), xlim=x.lim, xaxt='n', yaxt='n', xaxs='i', yaxs='i')
  plot.dens(imax.dt)
  axis(2, at=c(0, 0.5, 1), labels=c(0, 0.5, 1), tck=0.04, las=1)
  axis(1, at=log(c(100, 200, 500, 1e3, 2e3)), labels=F, tck=0.04)
  mtext(side=3, adj=0.04, 'B Imax observations', line=-1.4, cex=1.5, font=2)
  mtext(side=2, 'distribution frequency', line=2, cex=1.5)
  
  # Respiration
  par(fig=c(0,1,0,0.33), new=T)
  
  plot(0:1, 0:1, type='n', ann=F, ylim=c(0, 1), xlim=x.lim, xaxt='n', yaxt='n', xaxs='i', yaxs='i')
  plot.dens(resp.dt, per.gp=F)
  axis(2, at=c(0, 0.5, 1), labels=c(0, 0.5, 1), tck=0.04, las=1)
  axis(1, at=log(c(100, 200, 500, 1e3, 2e3)), labels=c(100, 200, 500, 1e3, 2e3), tck=0.04)
  mtext(side=3, adj=0.04, 'C Respiration observations', line=-1.4, cex=1.5, font=2)
  mtext(side=1, expression('copepod body size, ESD ' *mu *'m'), line=1.5, cex=1.5)
  
  # text(x=log(400), y=0.5,  'unclear', adj=0., col=col.uncl.ops)
}

x11(height=12, width=7)

fit.dens.plot()

dev.copy2pdf(file='~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/observations_densities.pdf')
dev.off()

# ops.bin  = bins.aggregate(c(modb$lesd, pref.max$lesd, resp.data$lesd))
# imax.bin = bins.aggregate(c(modb$lesd, pref.max$lesd, resp.data$lesd))
# resp.bin = bins.aggregate(c(modb$lesd, pref.max$lesd, resp.data$lesd))

resp.data$lr = log(resp.data$r)
pref.max$li  = log(pref.max$imax)

# Calculate aggregated datasets
# coded as a function, it is reused in the bootstrap
agg.datasets=function(modb, pref.max, resp.data){
  
  bins.aggregate = function(x){
    h = dpih(x[!is.na(x)])
    bins = seq(min(x, na.rm=T)-h, max(x, na.rm=T)+h, by=h)
    return(bins)
  } # See Wand (1995)
  
  ops.agg = data.frame() ; imax.agg = data.frame() ; resp.agg = data.frame()
  ops.bin  = bins.aggregate(modb$lesd)
  imax.bin = bins.aggregate(pref.max$lesd)
  resp.bin = bins.aggregate(resp.data$lesd)
  
  for( ix in 1:(length(resp.bin)-1) ){
    xi = resp.bin[ix] ; xf = resp.bin[ix+1]
    
    # No groups in resp
    ind.resp = which(resp.data$lesd >= xi & resp.data$lesd < xf )
    
    resp.agg = rbind( resp.agg,
                      setNames(resp.data[ind.resp,c('lesd', 'lr')] %>% summarise_all(list('mean', 'sd'), na.rm=T),
                               c( c('lesd', 'lr'), paste(c('lesd', 'lr'), 'sd', sep='_') ) )
    )
  }
  
  for( ix in 1:(length(imax.bin)-1) ){
    xi = imax.bin[ix] ; xf = imax.bin[ix+1]
    
    for(gi in 1:max(pref.max$gp.k)){
      ind.imax = which(pref.max$lesd >= xi & pref.max$lesd < xf & pref.max$gp.k == gi)
      
      imax.add = setNames(pref.max[ind.imax,c('lesd', 'li')] %>% summarise_all(list('mean', 'sd'), na.rm=T),
                          c( c('lesd', 'li'), paste(c('lesd', 'li'), 'sd', sep='_') ) )
      imax.add$gp.k = gi
      imax.add$colo = unique(pref.max$colo[pref.max$gp.k==gi])
      
      imax.agg = rbind(imax.agg, imax.add)
    }
  }
  
  for( ix in 1:(length(ops.bin)-1) ){
    xi = ops.bin[ix] ; xf = ops.bin[ix+1]
    
    for(gi in 1:max(modb$gp.k)){
      ind.ops  = which(modb$lesd  >= xi & modb$lesd  < xf & modb$gp.k  == gi)
      
      ops.add = setNames(modb[ind.ops,c('lesd', 'lops')] %>% summarise_all(list('mean', 'sd'), na.rm=T),
                         c( c('lesd', 'lops'), paste(c('lesd', 'lops'), 'sd', sep='_') ) )
      ops.add$gp.k = gi
      ops.add$colo = unique(modb$colo[modb$gp.k==gi])
      
      ops.agg = rbind(ops.agg, ops.add)
    }
  }
  
  resp.agg$pch = 19
  imax.agg$pch = 19
  ops.agg$pch  = 19
  
  return( list(ops.agg, imax.agg, resp.agg) )
}

ops.agg  = agg.datasets(modb, pref.max, resp.data)
resp.agg = ops.agg[[3]] ; imax.agg = ops.agg[[2]] ; ops.agg = ops.agg[[1]]

# for( ix in 1:(length(bin.seq)-1) ){
#   xi = bin.seq[ix] ; xf = bin.seq[ix+1]
#   
#   # No groups in resp
#   ind.resp = which(resp.dt$lesd >= xi & resp.dt$lesd < xf )
#   
#   resp.local = rbind( resp.local,
#                       setNames(resp.dt[ind.resp,c('lesd', 'lr')] %>% summarise_all(list('mean', 'sd'), na.rm=T),
#                                c( c('lesd', 'lr'), paste(c('lesd', 'lr'), 'sd', sep='_') ) )
#   )
#   
#   for(gi in 1:max(imax.dt$gp.k)){
#     ind.imax = which(imax.dt$lesd >= xi & imax.dt$lesd < xf & imax.dt$gp.k == gi)
#     ind.ops  = which(ops.dt$lesd  >= xi & ops.dt$lesd  < xf & ops.dt$gp.k  == gi)
#     
#     imax.add = setNames(imax.dt[ind.imax,c('lesd', 'li')] %>% summarise_all(list('mean', 'sd'), na.rm=T),
#                         c( c('lesd', 'li'), paste(c('lesd', 'li'), 'sd', sep='_') ) )
#     imax.add$gp.k = gi
#     imax.add$colo = unique(imax.dt$colo[imax.dt$gp.k==gi])
#     
#     ops.add = setNames(ops.dt[ind.ops,c('lesd', 'lops')] %>% summarise_all(list('mean', 'sd'), na.rm=T),
#                        c( c('lesd', 'lops'), paste(c('lesd', 'lops'), 'sd', sep='_') ) )
#     ops.add$gp.k = gi
#     ops.add$colo = unique(ops.dt$colo[ops.dt$gp.k==gi])
#     
#     imax.local = rbind(imax.local, imax.add)
#     ops.local  = rbind(ops.local,  ops.add )
#   }
# }

## Fitting the non-linear model to aggregated data points
agg.par = fit.all(ops.agg$lesd,  ops.agg$lops,     ops.agg$gp.k,
                  imax.agg$lesd, exp(imax.agg$li), imax.agg$gp.k,
                  resp.agg$lesd, exp(resp.agg$lr),
                  lb, ub, suggestpar)
# agg.par = read.csv(file='/home/imbert/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/agg.csv', 
#                    sep=' ', header=F, skip=1)
# agg.par = setNames(as.data.frame(t(agg.par[,2])), names.par)
agg.par = setNames(agg.par, names.par)

## Fitting the non-linear model to all data points
all.par = fit.all(modb$lesd,      modb$lops,     modb$gp.k,
                  pref.max$lesd,  pref.max$imax, pref.max$gp.k,
                  resp.data$lesd, resp.data$r,
                  lb, ub, suggestpar)
all.par = setNames(all.par, names.par)

## Plotting function for the model fit
pref.max$li  = log(pref.max$imax)
resp.data$lr = log(resp.data$r)

# mean grazing rate used in models, taken from Rohr et al (2023) https://doi.org/10.1038/s43247-023-00871-w
g.model = c(1.2, 2, 1.58, 2, 2.2, 0.85, 0.5, 0.75, 2, 0.57, 0.23) * 2.8 ** ((15-15.3)*0.1) # grazing rates of 11 models
g.mean = mean(g.model)
g.sd   = sd(g.model)
g.qt   = quantile(g.model, probs=c(0.1, 0.9))

# calculates the model predictions using a parameter set (vec.par)
calc.model = function(vec.par, x.seq){
  # Model predictions
  params.ops  = vec.par[c('s', 'm')]
  params.imax = vec.par[c('b0', 'vdig')]
  params.resp = vec.par[c('gamma', 'r0', 'af_scale')]
  
  params.a.ops.1 = vec.par[c('ka', 'af_ops', 'ac_1')]
  params.a.ops.2 = vec.par[c('ka', 'af_ops', 'ac_2')]
  
  # Special rule for the OPS shift
  # params.a.ops.1['af_ops'] = params.a.ops.1['af_ops'] * params.a.ops.1['ac_1']
  # params.a.ops.2['af_ops'] = params.a.ops.2['af_ops'] * params.a.ops.2['ac_2']
  
  params.a.metab.1 = vec.par[c('ka', 'af_metab', 'ac_1')]
  params.a.metab.2 = vec.par[c('ka', 'af_metab', 'ac_2')]
  params.a.scale.1 = vec.par[c('ka', 'af_scale', 'ac_1')]
  params.a.scale.2 = vec.par[c('ka', 'af_scale', 'ac_2')]
  
  # dataset
  model.out = data.frame(ops.seq.low = ops.specialization(x.seq, params.ops, linear=T) )
  model.out$ops.seq.mid  = ops.specialization(x.seq, params.ops, params.a.ops.1)
  
  model.out$imax.seq.low = imax.new(params.imax, params.a.metab.1, params.a.metab.2, 
                          params.a.scale.1, params.a.scale.2, x.seq, model.out$ops.seq.low, 1)[[1]]
  model.out$imax.seq.mid = imax.new(params.imax, params.a.metab.1, params.a.metab.2, 
                          params.a.scale.1, params.a.scale.2, x.seq, model.out$ops.seq.mid, 1)[[1]]
  
  model.out$resp.seq =  resp.imax(params.resp, params.a.metab.1, params.a.metab.2, 
                                  params.a.scale.1, params.a.scale.2, x.seq)
  
  return(model.out)
}

fit.plot = function(vec.par, ops.dt, imax.dt, resp.dt, agg=F){

  # x-axis
  x.seq             = seq(3, 9, length.out=150)
  x.lim             = c(4, 8.5)
  lesd.shift        = vec.par[c('ac_1', 'ac_2')]
  
  # Model predictions
  model.out = calc.model(vec.par, x.seq)
  
  ops.seq.low  = model.out$ops.seq.low
  ops.seq.mid  = model.out$ops.seq.mid

  imax.seq.low = model.out$imax.seq.low
  imax.seq.mid = model.out$imax.seq.mid

  resp.seq =  model.out$resp.seq
  
  # Functions for a nice plot
  axis.ticks = function(side.ax, tck = 0.04, log = F, axis.lab = T, ...){
    ticks = (-100:100)  # Tick positions
    
    # Sub-ticks
    for( xi in 1:10 ){
      if(log){
        axis(side.ax, at = log(10^ticks*xi), labels = F, tck = tck * 0.5, ...)
      }else{
        axis(side.ax, at = 10^ticks*xi, labels = F, tck = tck * 0.5, ...)
      }
    }
    
    # Main ticks
    for( xi in c(5,10) ){
      if(log){
        axis(side.ax, at = log(10^ticks*xi), 
             labels = 10^ticks*xi, #parse(text = paste0(xi,"^", ticks)), 
             tck = tck, ...)
      }else{
        axis(side.ax, at = 10^ticks*xi, tck = tck, ...)
      }
    }
    
    # if(axis.lab){
    #   axis.lab = parse(text = paste0("10^", ticks))
    # }
    
  } # Plot log10 ticks
  
  # Error bars
  plot.error.bars = function(mean.x.dt, sd.x.dt, mean.y.dt, sd.y.dt, log=F, col.error=rgb(0.5, 0.5, 0.5, alpha = 0.5)){
    
    # Clean the vectors from NAs
    sd.x.dt[ is.na(sd.x.dt) | is.nan(sd.x.dt) ] = 0
    sd.y.dt[ is.na(sd.y.dt) | is.nan(sd.y.dt) ] = 0
    
    for(i in 1:length(mean.x.dt)){
      if(sd.x.dt[i] > 0 | sd.y.dt[i] > 0){
        sd.vec.x = c( mean.x.dt[i] - sd.x.dt[i], mean.x.dt[i] + sd.x.dt[i] ) # Plot the mu +/- sd
        sd.vec.y = c( mean.y.dt[i] - sd.y.dt[i], mean.y.dt[i] + sd.y.dt[i] )
        
        if(log){ # Put in log scale, if necessary
          sd.vec.x = log(sd.vec.x)
          sd.vec.y = log(sd.vec.y)
          mean.x.dt[i] = log(mean.x.dt[i])
          mean.y.dt[i] = log(mean.y.dt[i])
        }
        
        # Plot the error bars
        Arrows(sd.vec.x[1], mean.y.dt[i], sd.vec.x[2], mean.y.dt[i], lty = 1, col = col.error,
               lwd = 1, arr.type = "T", code = 3, arr.length = 0.2)
        Arrows(mean.x.dt[i], sd.vec.y[1], mean.x.dt[i], sd.vec.y[2], lty = 1, col = col.error,
               lwd = 1, arr.type = "T", code = 3, arr.length = 0.2)
      }
    }
  }
  
  # Line with color gradient 
  line.col.gradient = function(x, y, x.shift, col1, col2, ...){
    ind.shift = which.min( abs(x-x.shift) )
    n = length(x)
    
    col.middle = colorRampPalette( c(col1, col2) )(3)[2] # Middle color between blue and red
    
    col.seq.1 = colorRampPalette( c(col1, col.middle) )(ind.shift)
    col.seq.2 = colorRampPalette( c(col.middle, col2) )(n- ind.shift)
    cols = c(col.seq.1, col.seq.2)
    
    segments(x[-n], y[-n], x[-1], y[-1], col = cols, ...)
  }
  
  # Polygons showing the breaking point of similar values to decreasing trend in Imax and R
  pol.trend.rates = function(dt.rate, dt.lesd, type, col.pol='gray90', rect.l = 1.01){
    # rect.l controls the widht of the rectangle, should it be the same than the lesd range
    # of observations (rect.l==1) or not (!=1)
    
    # Horizontal band
    ind = dt.lesd<=breaks.slope[type]
    y.before = dt.rate[ind]
    mean.before = mean(y.before, na.rm=T)
    sd.before   = sd(y.before, na.rm=T)
    polygon(x=c( min(dt.lesd[ind], na.rm=T) * (1/rect.l), 
                 c(max(dt.lesd[ind], na.rm=T), max(dt.lesd[ind], na.rm=T)) * rect.l, 
                 min(dt.lesd[ind], na.rm=T) * (1/rect.l) ),
            y=c(rep(mean.before+sd.before,2),  rep(mean.before-sd.before,2)),
            border=NA, col=col.pol)
    
    # Band for value with negative slope
    ind = dt.lesd>breaks.slope[type]
    y.after.detrend = residuals(lm(dt.rate[ind] ~ dt.rate[ind]))
    sd.after = sd(y.after.detrend, na.rm=T)
    y.after.coeffs = lm(dt.rate[ind] ~ dt.lesd[ind])$coefficients
    y.after = c(y.after.coeffs[[1]] + y.after.coeffs[[2]] * min(dt.lesd[ind], na.rm=T) * (1/rect.l),
                y.after.coeffs[[1]] + y.after.coeffs[[2]] * max(dt.lesd[ind], na.rm=T) * rect.l)
    
    polygon(x=c( min(dt.lesd[ind], na.rm=T) * (1/rect.l), 
                 c(max(dt.lesd[ind], na.rm=T), max(dt.lesd[ind], na.rm=T)) * rect.l,
                 min(dt.lesd[ind], na.rm=T) * (1/rect.l) ),
            y=c(y.after+sd.before,  rev(y.after-sd.before)),
            border=NA, col=col.pol)
  }
  
  # Get the colors
  col.low.ops  = unique(ops.dt$colo[ops.dt$gp.k==1])
  col.mid.ops  = unique(ops.dt$colo[ops.dt$gp.k==2])

  par(fig=c(0,1,0.65,0.95), mgp=c(3, 0.5, 0), cex=1.5, mar=c(1, 4, 0.1, 0.1), tck=0.04, pch=19, xpd=F)
  
  # OPS
  if(agg){ y.lim=c(1.5, 6.5) }else{ y.lim=c(1.3, 6.5) }
  plot(ops.dt$lesd, ops.dt$lops, type='n', ann=F, ylim=y.lim, xlim=x.lim, xaxt='n', yaxt='n')
  axis(2, at=log(c(5, 12, 30, 60, 120, 240)), labels=c(5, 12, 30, 60, 120, 240), tck=0.04, las=1)
  axis(1, at=log(c(100, 200, 500, 1e3, 2e3)), labels=F, tck=0.04)
  
  lines(x.seq, x.seq + log(0.1), col='gray50', lwd=4, lty=1)
  
  lines(x.seq, ops.seq.mid,  col='white', lwd=6)
  line.col.gradient(x.seq, ops.seq.mid, lesd.shift[1], col.low.ops, col.mid.ops, lwd=4)
  lines(x.seq, ops.seq.low,  col='white', lwd=6)
  lines(x.seq, ops.seq.low,  col=col.low.ops, lwd=4)
  
  abline(v = lesd.shift[1], col='gray50', lty=2, lwd=4)
  points(ops.dt$lesd, ops.dt$lops, cex=1.4, col='white')
  if(agg){
    plot.error.bars(ops.dt$lesd, ops.dt$lesd_sd, ops.dt$lops, ops.dt$lops_sd)
  }
  points(ops.dt$lesd, ops.dt$lops, col=adjustcolor(ops.dt$colo, alpha.f=0.7))
  
  mtext(side=2, expression('OPS ESD, ' *mu *'m'), line=2.5, cex=1.5)
  mtext(side=3, adj=0.02, 'A', line=-1.1, cex=1.5, font=2)

  text(x=log(700), y=log(500), 'high OPS', col=col.mid.ops, adj=0)
  text(x=log(700), y=log(8),   'low OPS',  col=col.low.ops, adj=0)
  text(x=log(800), y=log(50),  'linear scaling', col='gray50', adj=0)
  
  # Imax
  par(fig=c(0,1,0.35,0.65), new=T)
  
  if(agg){ y.lim=log(c(0.1, 4)) }else{ y.lim=c(-6, -0.85)+log(24) }
  plot(imax.dt$lesd, imax.dt$li, type='n', ann=F, 
       ylim=y.lim, xlim=x.lim, xaxt='n', yaxt='n')
  axis.ticks(2, log=T, las=1)
  axis(1, at=log(c(100, 200, 500, 1e3, 2e3)), labels=F, tck=0.04)
  
  # plot the range of grazing rates used in biogeochemical models
  polygon(x = c(-1e6, 1e6, 1e6, -1e6),
          y = log( c(g.qt[1], g.qt[1], g.qt[2], g.qt[2]) ),
          border = NA, col=adjustcolor('firebrick1', alpha=0.1))
  lines(c(-1e6, 1e6), log( rep(g.mean, 2) ), lwd=2.5, col=adjustcolor('firebrick1', alpha=0.8))
  text(x = par('usr')[1]+diff(par('usr')[1:2])*0.7, 
       y = log(g.mean)+diff(par('usr')[3:4])*0.07, 
       col = adjustcolor('firebrick1', alpha=0.8), adj = 0,
       labels = expression('mean Imax*') )
  
  saiz.model = log( exp(0.225)* ( (exp(x.seq)**3*0.523)/(8.3*1e6) )**(0.703-1) )
  lines(x.seq, saiz.model, col='gray50', lwd=4, lty=1)
  
  lines(x.seq, log(imax.seq.mid),  col='white',      lwd=6)
  line.col.gradient(x.seq, log(imax.seq.mid), lesd.shift[1], col.low.ops, col.mid.ops, lwd=4)
  lines(x.seq, log(imax.seq.low),  col='white',      lwd=6)
  lines(x.seq, log(imax.seq.low),  col=col.low.ops,  lwd=4)
  
  abline(v = lesd.shift, col='gray50', lty=2, lwd=4)
  points(imax.dt$lesd, imax.dt$li, cex=1.4, col='white')
  
  if(agg){
    plot.error.bars(imax.dt$lesd, imax.dt$lesd_sd, imax.dt$li, imax.dt$li_sd)
  }
  points(imax.dt$lesd, imax.dt$li, col=adjustcolor(imax.dt$colo, alpha.f=0.7), lwd=2.5)
  
  mtext(side=2, expression('Imax, d'^-1), line=2.5, cex=1.5)
  mtext(side=3, adj=0.02, 'B', line=-1.1, cex=1.5, font=2)
  
  # Respiration
  par(fig=c(0,1,0.05,0.35), new=T)
  
  if(agg){ y.lim=log(c(0.01, 0.2)) }else{ y.lim=c(-8, -4)+log(24) }
  plot(resp.dt$lesd, resp.dt$lr, type='n', ann=F, 
       ylim=y.lim, xlim=x.lim, xaxt='n', yaxt='n')
  axis.ticks(2, log=T, las=1)
  axis(1, at=log(c(100, 200, 500, 1e3, 2e3)), labels=c(100, 200, 500, 1e3, 2e3), tck=0.04)
  
  lm.resp = lm(lr + 0.75 * lesd ~ 1, data=resp.dt) # Specified slope
  abline(lm.resp$coefficients, -0.75, lty=1, col='gray50', lwd=4)
  
  lines(x.seq, log(resp.seq), lwd=6, col='white')
  lines(x.seq, log(resp.seq), lwd=4, col='black')
  
  abline(v = lesd.shift, col='gray50', lty=2, lwd=4)
  points(resp.dt$lesd, resp.dt$lr, cex=1.4, col='white')
  if(agg){
    plot.error.bars(resp.dt$lesd, resp.dt$lesd_sd, resp.dt$lr, resp.dt$lr_sd)
  }
  points(resp.dt$lesd, resp.dt$lr, lwd=2.5, col='black')#adjustcolor('gray50', alpha.f=0.7))
  
  mtext(side=2, expression('respiration rate, d'^-1), line=2.5, cex=1.5)
  mtext(side=1, expression('copepod body size ESD, ' *mu *'m'), line=1.8, cex=1.5)
  
  mtext(side=3, adj=0.02, 'C', line=-1.1, cex=1.5, font=2)
  
  # Legend
  par(fig=c(0,1,0.95,1), mar=c(0, 4, 0, 0.1), new=T)
  
  plot(0:1, 0:1, type='n', ann=F, ylim=c(0, 1), xlim=x.lim, axes=F)
  
  lines(x = c(0, lesd.shift[1])*c(1.01,0.99), y = rep(0, 2), lty = 1, lwd=4, col='gray50')
  lines(x = c(lesd.shift[1], lesd.shift[2])*c(1.01,0.99), y = rep(0, 2), lty = 1, lwd=4, col='gray50')
  lines(x = c(lesd.shift[2], 10)*c(1.01,0.99), y = rep(0, 2), lty = 1, lwd=4, col='gray50')
  
  text(x=(lesd.shift[1] + x.lim[1])/2,      y=0.4, 'Passive',  adj=0.5)
  text(x=(lesd.shift[1] + lesd.shift[2])/2, y=0.4, 'Switcher', adj=0.5)
  text(x=(lesd.shift[2] + x.lim[2])/2,      y=0.4, 'Active',   adj=0.5)
}

## Plot
x11(height=12, width=7)

fit.plot(agg.par, ops.agg, imax.agg, resp.agg, agg=T)

dev.copy2pdf(file='~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/physio_model_agg.pdf')
dev.off()

x11(height=12, width=7)

fit.plot(all.par, modb, pref.max, resp.data)

dev.copy2pdf(file='~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/physio_model_all.pdf')
dev.off()

## Save the parameters
write.table(as.data.frame(agg.par), 
            '~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/agg.csv')

write.table(as.data.frame(all.par), 
            '~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/all.csv')

## Cluster bootstrap at the species level, as measurements for the same species are not independent
# Whole species are resampled with replacement in the 3 datasets
# A draw is rejected and redrawn if size classes cannot be derived
# If small.from=NULL, the condition becomes more strict, and a draw is rejected if one of the size class
# missing from any of the 3 dataset
bootstrap3 = function(ops.dt, imax.dt, resp.dt, nDraws=1000, agg=T,
                      min.n=1, max.tries=1000, seed=NULL,
                      free.ac=F, ac.range=rbind(ac_1=c(5.2, 5.7), ac_2=c(5.9, 6.4)),
                      derive.ac=F, fm.from=c('imax', 'resp'),
                      small.from=c('imax', 'resp'),
                      fit.ref=(free.ac | derive.ac)){

  if(free.ac & derive.ac) stop('Choose either free.ac or derive.ac, not both')
  fm.from = match.arg(fm.from, c('imax', 'resp', 'ops'), several.ok=TRUE)
  if(length(small.from) > 0) small.from = match.arg(small.from, c('ops', 'imax', 'resp'), several.ok=TRUE)

  clean.sp = function(x) trimws(gsub("\\s*\\([^\\)]+\\)", "", x)) # same cleaning as add_OPS_colo

  # Rows usable to derive the feeding mode limits: feeding mode known, adults and copepodites
  fm.usable = function(dt){
    if(!all(c('ac', 'stage') %in% names(dt))) return(rep(FALSE, nrow(dt)))
    !is.na(dt$ac) & !is.na(dt$stage) & !grepl('N', dt$stage, fixed=TRUE)
  }
  ops.dt$fm.use  = fm.usable(ops.dt)
  imax.dt$fm.use = fm.usable(imax.dt)
  resp.dt$fm.use = fm.usable(resp.dt)
  # make sure the column ac exists
  if(!('ac' %in% names(ops.dt)))  ops.dt$ac  = NA
  if(!('ac' %in% names(imax.dt))) imax.dt$ac = NA
  if(!('ac' %in% names(resp.dt))) resp.dt$ac = NA

  # Keep the columns needed by fit.all, agg.datasets and the feeding mode limits; remove incomplete rows
  ops.dt  = ops.dt[ complete.cases(ops.dt[c('lesd', 'lops', 'gp.k')]),
                    c('species', 'lesd', 'lops', 'gp.k', 'colo', 'ac', 'fm.use')]
  imax.dt = imax.dt[complete.cases(imax.dt[c('lesd', 'li', 'gp.k')]),
                    c('species', 'lesd', 'li', 'gp.k', 'colo', 'ac', 'fm.use')]
  resp.dt = resp.dt[complete.cases(resp.dt[c('lesd', 'lr')]),
                    c('species', 'lesd', 'lr', 'ac', 'fm.use')]

  ops.dt$sp  = clean.sp(ops.dt$species)
  imax.dt$sp = clean.sp(imax.dt$species)
  resp.dt$sp = clean.sp(resp.dt$species)

  # Feeding mode data (lesd, ac) of a (resampled) set of datasets
  get.fm = function(ops.i, imax.i, r.i){
    dts = list(ops=ops.i, imax=imax.i, resp=r.i)[fm.from]
    do.call(rbind, lapply(dts, function(dt) dt[dt$fm.use, c('lesd', 'ac')]))
  }

  # Clusters: union of the species of the three datasets
  sp.all = sort(unique(c(ops.dt$sp, imax.dt$sp, resp.dt$sp)))

  # Row indices per species, computed once
  rows.by.sp = function(dt) split(seq_len(nrow(dt)), factor(dt$sp, levels=sp.all))
  ops.idx = rows.by.sp(ops.dt) ; imax.idx = rows.by.sp(imax.dt) ; resp.idx = rows.by.sp(resp.dt)

  take.clusters = function(dt, idx, sp.draw){ # duplicated species give duplicated rows
    dt[unlist(idx[sp.draw], use.names=FALSE), , drop=FALSE]
  }

  # Bounds and starting values used in this bootstrap (global lb, ub, suggestpar are not modified)
  lb.bs = lb ; ub.bs = ub ; sp.bs = suggestpar
  ac.names = c('ac_1', 'ac_2')
  if(free.ac){
    ac.range = as.matrix(ac.range)[ac.names, , drop=FALSE]
    if(any(ac.range[, 1] >= ac.range[, 2])) stop('ac.range: lower bounds must be < upper bounds')
    if(ac.range['ac_1', 2] >= ac.range['ac_2', 1]) stop('ac.range: the ranges of ac_1 and ac_2 overlap')
    lb.bs[ac.names] = ac.range[, 1]
    ub.bs[ac.names] = ac.range[, 2]
    sp.bs[ac.names] = rowMeans(ac.range) # start in the middle of the ranges
  }

  # Derive ac_1, ac_2 from the feeding modes of a (resampled) dataset; NULL if not possible
  derive.ac.values = function(fm.i){
    if(any(table(factor(fm.i$ac, levels=c('P', 'S', 'A'))) < min.n)) return(NULL)
    lim = derive.esd.limits(fm.i$lesd, fm.i$ac)
    if(any(is.na(lim)) || lim[1] >= lim[2]) return(NULL)
    setNames(lim, ac.names)
  }

  # Size classes: with fixed ac, lower = upper and this reduces to < ac_1, [ac_1, ac_2), >= ac_2
  n.size.class = function(lesd, lo, hi) c(small = sum(lesd <  lo[[1]]),
                                          mid   = sum(lesd >= hi[[1]] & lesd < lo[[2]]),
                                          large = sum(lesd >= hi[[2]]))

  # Number of rows per size class (rows) and dataset (columns)
  size.counts = function(ops.i, imax.i, r.i, lo, hi){
    cbind(ops  = n.size.class(ops.i$lesd,  lo, hi),
          imax = n.size.class(imax.i$lesd, lo, hi),
          resp = n.size.class(r.i$lesd,    lo, hi))
  }

  valid.draw = function(ops.i, imax.i, r.i, lo, hi){
    cnt = size.counts(ops.i, imax.i, r.i, lo, hi)
    # mid and large classes in each dataset
    ok.size = all(cnt[c('mid', 'large'), ] >= min.n)
    # small class: in each dataset not listed in small.from, and in at least one of small.from
    own = setdiff(colnames(cnt), small.from)
    ok.size = ok.size && all(cnt['small', own] >= min.n)
    if(length(small.from) > 0) ok.size = ok.size && sum(cnt['small', small.from]) >= min.n

    ok.gp = function(dt) all(table(factor(dt$gp.k, levels=1:2)) >= min.n)
    ok.size && ok.gp(ops.i) && ok.gp(imax.i)
  }

  # Limits on the original data
  ac.orig = NULL
  if(derive.ac){
    ac.orig = derive.ac.values(get.fm(ops.dt, imax.dt, resp.dt))
    if(is.null(ac.orig)) stop('ac_1/ac_2 cannot be derived from the feeding modes of the original data')
    cat('bootstrap3: ac_1, ac_2 derived from the original data =', round(ac.orig, 3), '\n')
    lb.bs[ac.names] = ub.bs[ac.names] = sp.bs[ac.names] = ac.orig
  }

  # The original data must satisfy the criteria, otherwise no draw can
  if(!valid.draw(ops.dt, imax.dt, resp.dt, lb.bs[ac.names], ub.bs[ac.names])){
    stop('The original datasets do not contain all size classes / OPS groups')
  }

  # Aggregate (optional) and fit one dataset; lb.i, ub.i, sp.i are the bounds of this fit
  fit.one = function(ops.i, imax.i, r.i, lb.i=lb.bs, ub.i=ub.bs, sp.i=sp.bs){
    if(agg){
      a = agg.datasets(ops.i, imax.i, r.i)
      ops.i = a[[1]] ; imax.i = a[[2]] ; r.i = a[[3]]
    }

    par.i = tryCatch(
      fit.all(ops.i$lesd,  ops.i$lops,     ops.i$gp.k,
              imax.i$lesd, exp(imax.i$li), imax.i$gp.k,
              r.i$lesd,    exp(r.i$lr),
              lb.i, ub.i, sp.i),
      error = function(e) rep(NA, length(names.par)))

    setNames(par.i, names.par)
  }

  fit.bs = function(){
    n.rej = 0
    repeat{
      sp.draw = sample(sp.all, length(sp.all), replace=T)
      ops.i  = take.clusters(ops.dt,  ops.idx,  sp.draw)
      imax.i = take.clusters(imax.dt, imax.idx, sp.draw)
      r.i    = take.clusters(resp.dt, resp.idx, sp.draw)

      # Bounds of this draw: re-derived limits, or the common bounds
      lb.i = lb.bs ; ub.i = ub.bs ; sp.i = sp.bs
      ok = TRUE
      if(derive.ac){
        ac.i = derive.ac.values(get.fm(ops.i, imax.i, r.i))
        if(is.null(ac.i)){
          ok = FALSE
        }else{
          lb.i[ac.names] = ub.i[ac.names] = sp.i[ac.names] = ac.i
        }
      }

      if(ok && valid.draw(ops.i, imax.i, r.i, lb.i[ac.names], ub.i[ac.names])) break
      n.rej = n.rej + 1
      if(n.rej >= max.tries) stop('Could not draw a valid bootstrap sample')
    }

    n.small = size.counts(ops.i, imax.i, r.i, lb.i[ac.names], ub.i[ac.names])['small', ]

    c(fit.one(ops.i, imax.i, r.i, lb.i, ub.i, sp.i), n.rej = n.rej,
      setNames(n.small, paste0('n.small.', names(n.small))))
  }

  # Reference fit on the original data, with the same bounds as the bootstrap
  par.ref = NULL
  if(fit.ref) par.ref = fit.one(ops.dt, imax.dt, resp.dt)

  # Reproducible parallel streams if a seed is given
  if(!is.null(seed)){
    old.kind = RNGkind()[1]
    RNGkind("L'Ecuyer-CMRG") ; set.seed(seed)
    on.exit(RNGkind(old.kind), add=TRUE)
  }

  n.cores = max(1, detectCores() - 4)
  res = mclapply(seq_len(nDraws), function(i) fit.bs(), mc.cores=n.cores)
  res = do.call(rbind, res)

  n.rej     = res[, 'n.rej']
  params.bs = res[, names.par, drop=FALSE]
  n.small   = res[, paste0('n.small.', c('ops', 'imax', 'resp')), drop=FALSE]
  colnames(n.small) = c('ops', 'imax', 'resp')

  rej.rate = sum(n.rej) / (nDraws + sum(n.rej))
  n.failed = sum(!complete.cases(params.bs))
  cat('bootstrap3: redraw rate =', round(100 * rej.rate, 2), '%; failed fits =', n.failed, '\n')
  cat('bootstrap3: draws without small species (< ac_1), per dataset (%):',
      paste(colnames(n.small), round(100 * colMeans(n.small == 0), 1), sep='=', collapse=', '), '\n')

  params.mean = apply(params.bs, 2, mean,     na.rm=T)
  params.sd   = apply(params.bs, 2, sd,       na.rm=T)
  params.qt   = apply(params.bs, 2, quantile, probs=c(0.05, 0.5, 0.95), na.rm=T)

  out = list('mean'=params.mean, 'sd'=params.sd, 'qt'=params.qt,
             'params'=params.bs, 'rej.rate'=rej.rate, 'n.failed'=n.failed,
             'n.small'=n.small)

  if(free.ac){
    # Fraction of draws stuck at a bound (within 2% of the range): high values mean that
    # the data do not constrain the parameter within the range given
    at.bound = sapply(ac.names, function(p){
      x = params.bs[, p] ; w = ub.bs[[p]] - lb.bs[[p]]
      mean( (x - lb.bs[[p]]) < 0.02 * w | (ub.bs[[p]] - x) < 0.02 * w, na.rm=T )
    })
    cat('bootstrap3: fraction of draws at the bounds:',
        paste(ac.names, round(at.bound, 2), sep='=', collapse=', '), '\n')

    out$ac.at.bound = at.bound
    out$ac.bounds   = rbind(lower=lb.bs[ac.names], upper=ub.bs[ac.names])
  }
  if(derive.ac) out$ac.orig = ac.orig # limits derived from the original data
  if(fit.ref) out$ref = par.ref

  return( out )
}

# To compare draws with and without small respiration species
no.small = bs$n.small[, 'resp'] == 0
apply(bs$params[ no.small, c('r0', 'gamma')], 2, quantile, c(0.05, 0.5, 0.95), na.rm=T)
apply(bs$params[!no.small, c('r0', 'gamma')], 2, quantile, c(0.05, 0.5, 0.95), na.rm=T)

# Re-derive ac_1, ac_2 in each draw from the feeding modes of the resampled Imax and respiration data:
# bs3.der = bootstrap3(modb, pref.max, resp.data, nDraws=1000, agg=T, seed=1, derive.ac=T)

bs32 = bootstrap3(modb, pref.max, resp.data, nDraws=10, derive.ac=T, agg=T)
apply(bs32$params, 2, sd)   # should be non-zero for the free parameters
bs32$qt; agg.par            # agg.par should mostly fall inside the 5–95% range

bs3 = bootstrap3(modb, pref.max, resp.data, nDraws=1000, agg=T, derive.ac=T)
bs3$qt; agg.par

# bs.sensitivity = bs.parameters(modb, pref.max, resp.data, nDraws=1000, agg=T)
for( ni in names(bs3) ){
  file.name = paste('~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/bootstrap/bs_params_', ni, 
                    '.csv', sep='')
  write.csv(bs3[[ni]], file=file.name, row.names = T)
}

## Cross-correlation of the bootstrap parameters
## removes constant parameters (e.g. fixed ac_1, ac_2).
bs.cor.plot = function(params, method='spearman', rel.tol=1e-8,
                       col.pts=adjustcolor('gray30', alpha.f=0.4), cex.names=1.8){

  params = params[complete.cases(params), , drop=FALSE] # remove failed fits

  # Remove the parameters that do not vary across the draws
  rng  = apply(params, 2, function(x) diff(range(x)))
  keep = rng > rel.tol * pmax(apply(abs(params), 2, max), 1)
  if(any(!keep)){
    cat('bs.cor.plot: constant parameters removed:', paste(colnames(params)[!keep], collapse=', '), '\n')
  }
  params = params[, keep, drop=FALSE]
  np = ncol(params)
  if(np < 2) stop('Less than 2 parameters vary across the bootstrap draws')

  cor.mat = cor(params, method=method)
  col.pal = colorRampPalette(c('#2166AC', 'white', '#B2182B'))(201) # -1 blue, 0 white, +1 red

  op = par(mfrow=c(np, np), mar=rep(0.2, 4), oma=rep(1, 4))
  on.exit(par(op))

  for(i in 1:np) for(j in 1:np){
    x = params[, j] ; y = params[, i]

    if(i == j){ # Name of the parameter, centered
      plot(NA, xlim=0:1, ylim=0:1, axes=F, ann=F, xaxs='i', yaxs='i')
      text(0.5, 0.5, colnames(params)[j], font=2, cex=cex.names)

    }else if(i > j){ # Scatter of the draws
      plot(x, y, pch=16, cex=0.5, col=col.pts, axes=F, ann=F)

    }else{ # Correlation coefficient
      r = cor.mat[i, j]
      plot(NA, xlim=0:1, ylim=0:1, axes=F, ann=F, xaxs='i', yaxs='i')
      rect(0, 0, 1, 1, col=col.pal[round((r + 1) * 100) + 1], border=NA)
      text(0.5, 0.5, sprintf('%.2f', r), cex=0.9 + 0.8 * abs(r), font=ifelse(abs(r) >= 0.5, 2, 1))
    }
    box(col='gray50')
  }

  invisible(cor.mat)
}

x11(height=10, width=10)
bs.cor = bs.cor.plot(bs3$params)
dev.copy2pdf(file='~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/bootstrap/bs_params_correlation.pdf')
dev.off()

## Sensitivity of the model to parameters
sensitivity.plot = function(vec.par, par.to.change, sens=0.5, w.cols=c(0,1), y.lab=T, x.lab=T, legend.p=T, add.p=F){
  
  # set the plot width using w.cols
  # set the axis ticks labels
  y.labs=y.lab # If false, it will not print anything. If True, will print the numerics
  x.labs=x.lab
  
  # x-axis
  x.seq             = seq(3, 9, length.out=150)
  x.lim             = c(4, 8.5)
  lesd.shift        = vec.par[c('ac_1', 'ac_2')]
  
  # Model predictions
  model.out = calc.model(vec.par, x.seq)
  
  vec.plus   = vec.par; vec.plus[par.to.change] = vec.plus[par.to.change]* (1+sens)
  model.plus = calc.model(vec.plus, x.seq)
  
  vec.min   = vec.par; vec.min[par.to.change] = vec.min[par.to.change]* (1-sens)
  model.min = calc.model(vec.min, x.seq)
  
  # Functions for a nice plot
  axis.ticks = function(side.ax, tck = 0.04, log = F, axis.lab = T, ...){
    ticks = (-100:100)  # Tick positions
    
    # Sub-ticks
    for( xi in 1:10 ){
      if(log){
        axis(side.ax, at = log(10^ticks*xi), labels = F, tck = tck * 0.5, ...)
      }else{
        axis(side.ax, at = 10^ticks*xi, labels = F, tck = tck * 0.5, ...)
      }
    }
    
    # Main ticks
    for( xi in c(5,10) ){
      if(log){
        axis(side.ax, at = log(10^ticks*xi), 
             labels = 10^ticks*xi, #parse(text = paste0(xi,"^", ticks)), 
             tck = tck, ...)
      }else{
        axis(side.ax, at = 10^ticks*xi, tck = tck, ...)
      }
    }
    
    # if(axis.lab){
    #   axis.lab = parse(text = paste0("10^", ticks))
    # }
    
  } # Plot log10 ticks
  
  # Line with color gradient 
  line.col.gradient = function(x, y, x.shift, col1, col2, ...){
    ind.shift = which.min( abs(x-x.shift) )
    n = length(x)
    
    col.middle = colorRampPalette( c(col1, col2) )(3)[2] # Middle color between blue and red
    
    col.seq.1 = colorRampPalette( c(col1, col.middle) )(ind.shift)
    col.seq.2 = colorRampPalette( c(col.middle, col2) )(n- ind.shift)
    cols = c(col.seq.1, col.seq.2)
    
    segments(x[-n], y[-n], x[-1], y[-1], col = cols, ...)
  }
  
  # Get the colors
  col.low.ops  = unique(ops.agg$colo[ops.agg$gp.k==1])
  col.mid.ops  = unique(ops.agg$colo[ops.agg$gp.k==2])
  
  par(fig=c(w.cols[1],w.cols[2],0.65,0.95), mgp=c(3, 0.5, 0), cex=1.5, mar=c(1, 4, 0.1, 0.1), tck=0.04, pch=19, xpd=F, new=add.p)
  
  # OPS
  y.lim=c(1.5, 6.5)
  plot(x.seq, model.out$ops.seq.mid, type='n', ann=F, ylim=y.lim, xlim=x.lim, xaxt='n', yaxt='n')
  
  if(y.lab){
    y.labs=c(5, 12, 30, 60, 120, 240)
  }
  axis(2, at=log(c(5, 12, 30, 60, 120, 240)), labels=y.labs, tck=0.04, las=1)
  
  axis(1, at=log(c(100, 200, 500, 1e3, 2e3)), labels=F, tck=0.04)
  
  lines(x.seq, model.plus$ops.seq.mid,  col='gray10', lwd=4, lty=2)
  lines(x.seq, model.plus$ops.seq.low,  col='gray10', lwd=4, lty=2)
  
  lines(x.seq, model.min$ops.seq.mid,  col='gray80', lwd=4, lty=3)
  lines(x.seq, model.min$ops.seq.low,  col='gray80', lwd=4, lty=3)
  
  lines(x.seq, model.out$ops.seq.mid,  col='gray50', lwd=4)
  lines(x.seq, model.out$ops.seq.low,  col='gray50', lwd=4)
  
  if(legend.p){
    legend('topleft', legend=c('basis', paste('-', sens*100, '%'), paste('+', sens*100, '%')), 
           col=c('gray50', 'gray80', 'gray10'), lwd=4, lty=c(1, 3, 2), bty='n')
  }
  
  # Imax
  par(fig=c(w.cols[1],w.cols[2],0.35,0.65), new=T)
  
  y.lim=log(c(0.1, 4))
  plot(x.seq, model.out$imax.seq.mid, type='n', ann=F, ylim=y.lim, xlim=x.lim, xaxt='n', yaxt='n')
  
  if(y.lab){
    axis.ticks(2, log=T, las=1)
  }else{
    axis.ticks(2, log=T, las=1, axis.lab=F)
  }
  axis(1, at=log(c(100, 200, 500, 1e3, 2e3)), labels=F, tck=0.04)
  
  lines(x.seq, log(model.min$imax.seq.mid),  col='gray80', lwd=4, lty=3)
  lines(x.seq, log(model.min$imax.seq.low),  col='gray80', lwd=4, lty=3)
  
  lines(x.seq, log(model.plus$imax.seq.mid),  col='gray10', lwd=4, lty=2)
  lines(x.seq, log(model.plus$imax.seq.low),  col='gray10', lwd=4, lty=2)
  
  lines(x.seq, log(model.out$imax.seq.mid),  col='gray50', lwd=4)
  lines(x.seq, log(model.out$imax.seq.low),  col='gray50', lwd=4)

  # Respiration
  par(fig=c(w.cols[1],w.cols[2],0.05,0.35), new=T)
  
  y.lim=log(c(0.01, 0.2))
  plot(x.seq, model.out$resp.seq, type='n', ann=F, ylim=y.lim, xlim=x.lim, xaxt='n', yaxt='n')
  if(y.lab){
    axis.ticks(2, log=T, las=1)
  }else{
    axis.ticks(2, log=T, las=1, axis.lab=F)
  }  
  
  if(x.lab){
    x.labs=c(100, 200, 500, 1e3, 2e3)
  }
  axis(1, at=log(c(100, 200, 500, 1e3, 2e3)), labels=x.labs, tck=0.04)

  lines(x.seq, log(model.plus$resp.seq), lwd=4, col='gray10', lty=2)
  
  lines(x.seq, log(model.min$resp.seq), lwd=4, col='gray80', lty=3)
  
  lines(x.seq, log(model.out$resp.seq), lwd=4, col='gray50')
}

## Plot
x11(height=12, width=21)

sensitivity.plot(agg.par, 'ka', sens=0.3, w.cols=c(0,0.33))
sensitivity.plot(agg.par, c('af_metab', 'af_ops'), sens=0.3, w.cols=c(0.33,0.66), add.p=T, legend.p=F)
sensitivity.plot(agg.par, c('ac_1', 'ac_2'), sens=0.3, w.cols=c(0.66,1), add.p=T, legend.p=F)

par(fig=c(0,1,0,1), mar=rep(0,4), new=T)
matplot(0,0, type='n', axes=F)
mtext(side=2, expression('OPS ESD, ' *mu *'m'), line=-1.5, cex=1.5, adj=0.85)
mtext(side=2, expression('Imax, d'^-1), line=-1.5, cex=1.5)
mtext(side=2, expression('respiration rate, d'^-1), line=-1.5, cex=1.5, adj=0.15)
mtext(side=1, expression('copepod body size ESD, ' *mu *'m'), line=-1., cex=1.5, adj=0.5)

mtext(side=3, 'A', font=2, line=-1.5, cex=1.5, adj=0.07)
mtext(side=3, expression('k'[alpha] *' sensitivity'), line=-1.7, cex=1.5, adj=0.09)
mtext(side=3, 'B', font=2, line=-1.5, cex=1.5, adj=0.4)
mtext(side=3, expression('f'[p] *' increase factor'), line=-1.7, cex=1.5, adj=0.46)
mtext(side=3, 'C', font=2, line=-1.5, cex=1.5, adj=0.74)
mtext(side=3, expression('l'[i]^'*' *' size class limits'), line=-1.7, cex=1.5, adj=0.83)

dev.copy2pdf(file='~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/model_sensitivity_agg.pdf')
dev.off()

## Plot the ecdf of OPS data ----
ecdf.low.ops  = ecdf(modb$lesd[modb$gp.k==1])
ecdf.mid.ops  = ecdf(modb$lesd[modb$gp.k==2])
# ecdf.high.ops = ecdf(modb$lesd[modb$gp.k==4])

x.seq = seq(1, 10, by=0.05)
lesd.shift    = agg.par[c('ac_1', 'ac_2')]
min.ops.shift = ecdf.mid.ops(lesd.shift[1])
#mean( c(ecdf.mid.ops(lesd.shift[1]), ecdf.high.ops(lesd.shift[2])) )

x11(height=7, width=7)
par(fig=c(0,1,0,0.9), mgp=c(3, 0.3, 0), cex=1.5, mar=c(4, 4, 0.1, 0.1), tck=0.04, xpd=F)

plot(ecdf.low.ops, ylim=c(0,1), xlim=range(modb$lesd), ann=F, verticals=T, do.points=F,
     xaxt='n', yaxt='n', lwd=3, col=unique(modb$colo[modb$gp.k==1]))
plot(ecdf.mid.ops, add=T, verticals=T, do.points=F, lwd=3,
     col=unique(modb$colo[modb$gp.k==2]))
# plot(ecdf.high.ops, add=T, verticals=T, do.points=F, lwd=3,
#      col=unique(modb$colo[modb$gp.k==4]))

axis(2, at=c(0, 0.5, 1), labels=c(0, 0.5, 1), las=1)
axis(2, at=min.ops.shift, labels=round(min.ops.shift, 2), font=2, las=1)
axis(1, at=log(c(100, 200, 500, 1e3, 2e3)), labels=c(100, 200, 500, 1e3, 2e3))
mtext(side=1, expression('copepod body size, ESD ' *mu *'m'), line=2, cex=1.5)
mtext(side=2, 'cumulative distribution function', line=2.5, cex=1.5)

# abline(v = lesd.shift[1], col='gray50', lty=2, lwd=4)
abline(v = lesd.shift[1], col='gray50', lty=2, lwd=4)
abline(h = min.ops.shift, col='gray40', lty=3, lwd=2)

# legend('bottomright', c('low OPS', 'Medium OPS', 'High OPS'),
#        pch=NA, col=c(unique(modb$colo[modb$gp.k==1]), unique(modb$colo[modb$gp.k==2]), unique(modb$colo[modb$gp.k==4])),
#        lwd=4, bty='n', x.intersp=0.4, inset=c(0., 0.25), xpd=T)
legend('bottomright', c('low OPS', 'high OPS'),
       pch=NA, col=c(unique(modb$colo[modb$gp.k==1]), unique(modb$colo[modb$gp.k==2])),
       lwd=4, bty='n', x.intersp=0.4, inset=c(0., 0.25), xpd=T)

# Legend
par(fig=c(0,1,0.9,1), mar=c(0.1,4,0.1,0.1), new=T)

x.lim = range(modb$lesd)
plot(0:1, 0:1, type='n', ann=F, ylim=c(0, 1), xlim=x.lim, axes=F)

lines(x = c(0, lesd.shift[1])*c(1.01,0.99), y = rep(0, 2), lty = 1, lwd=4, col='gray50')
lines(x = c(lesd.shift[1], 10)*c(1.01,0.99), y = rep(0, 2), lty = 1, lwd=4, col='gray50')
# lines(x = c(lesd.shift[2], 10)*c(1.01,0.99), y = rep(0, 2), lty = 1, lwd=4, col='gray50')

text(x=(lesd.shift[1] + x.lim[1])/2, y=0.3, 'Passive', adj=0.5)
text(x=(lesd.shift[1] + x.lim[2])/2, y=0.3, 'Switcher + Active', adj=0.5)
# text(x=(lesd.shift[2] + x.lim[2])/2, y=0.3, 'Active', adj=0.5)

dev.copy2pdf(file='~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/ecdf_OPS.pdf')
dev.off()
## ----

## Compare the MAEs of the reference models VS metabolic model
pref.max$li  = log(pref.max$imax)
resp.data$lr = log(resp.data$r)
MAE.model = function(vec.par, ops.dt, imax.dt, resp.dt){
  mae = function(y.obs, y.model){
    sum( abs(y.obs-y.model), na.rm=T ) / length( na.omit(y.obs) )
    #sqrt( sum( (y.obs-y.model)**2, na.rm=T ) / length( na.omit(y.obs) ) )
  }
  
  # Model predictions
  # params.ops  = vec.par[c('s', 'm')]
  # params.imax = vec.par[c('b0', 'vdig')]
  # params.resp = vec.par[c('gamma', 'r0', 'af_scale')]
  # 
  # params.a.ops.1 = vec.par[c('ka', 'af_ops', 'ac_1')]
  # params.a.ops.2 = vec.par[c('ka', 'af_ops', 'ac_2')]
  # 
  # # Special rule for the OPS shift
  # params.a.ops.1['af_ops'] = params.a.ops.1['af_ops'] * params.a.ops.1['ac_1']
  # params.a.ops.2['af_ops'] = params.a.ops.2['af_ops'] * params.a.ops.2['ac_2']
  # 
  # params.a.metab.1 = vec.par[c('ka', 'af_metab', 'ac_1')]
  # params.a.metab.2 = vec.par[c('ka', 'af_metab', 'ac_2')]
  # params.a.scale.1 = vec.par[c('ka', 'af_scale', 'ac_1')]
  # params.a.scale.2 = vec.par[c('ka', 'af_scale', 'ac_2')]
  
  # x-axis
  x.seq             = seq(3, 9, length.out=150)
  x.lim             = c(4, 8.5)
  lesd.shift        = vec.par[c('ac_1', 'ac_2')]
  
  ## Calculate the model series
  
  # Respiration
  lm.resp = lm(lr + 0.75 * lesd ~ 1, data=resp.dt) # Specified slope
  resp.mod.l  = resp.dt$lesd*(-0.75) + lm.resp$coefficients
  
  # resp.mod.nl = resp.imax(params.resp, params.a.metab.1, params.a.metab.2, params.a.scale.1, params.a.scale.2, resp.dt$lesd)
  resp.mod.nl = calc.model(vec.par, resp.dt$lesd)$resp.seq
  
  # OPS
  ops.mod.l  = ops.dt$lesd + log(0.1)
  
  # ops.seq.low  = ops.specialization(ops.dt$lesd[ops.dt$gp.k==1], params.ops, linear=T)
  # ops.seq.mid  = ops.specialization(ops.dt$lesd[ops.dt$gp.k==2], params.ops, params.a.ops.1)
  # # ops.seq.high = ops.specialization(ops.dt$lesd[ops.dt$gp.k==3], params.ops, params.a.ops.1, params.a.ops.2)
  # # ops.mod.nl   = c(ops.seq.low, ops.seq.mid)#, ops.seq.high)
  # ops.mod.nl   = c(ops.specialization(ops.dt$lesd, params.ops, linear=T)[ops.dt$gp.k==1], 
  #                  ops.specialization(ops.dt$lesd, params.ops, params.a.ops.1)[ops.dt$gp.k==2])#, ops.seq.high)
  ops.mod.nl = ops.dt$gp.k
  # ops.mod.nl[ops.dt$gp.k==1] = ops.specialization(ops.dt$lesd, params.ops, linear=T)[ops.dt$gp.k==1]
  # ops.mod.nl[ops.dt$gp.k==2] = ops.specialization(ops.dt$lesd, params.ops, params.a.ops.1)[ops.dt$gp.k==2]
  ops.mod.nl[ops.dt$gp.k==1] = exp( calc.model(vec.par, ops.dt$lesd)$ops.seq.low[ops.dt$gp.k==1] )
  ops.mod.nl[ops.dt$gp.k==2] = exp( calc.model(vec.par, ops.dt$lesd)$ops.seq.mid[ops.dt$gp.k==2] )
  
  # Imax
  imax.mod.l = log( exp(0.225)* ( (exp(imax.dt$lesd)**3*0.523)/(8.3*1e6) )**(0.703-1) )
  
  # imax.mod.low = imax.new(params.imax, params.a.metab.1, params.a.metab.2, params.a.scale.1, params.a.scale.2,
  #                         imax.dt$lesd[imax.dt$gp.k==1], 
  #                         ops.specialization(imax.dt$lesd[imax.dt$gp.k==1], params.ops, linear = T), 1)[[1]]
  # imax.mod.mid = imax.new(params.imax, params.a.metab.1, params.a.metab.2, params.a.scale.1, params.a.scale.2,
  #                         imax.dt$lesd[imax.dt$gp.k==2], 
  #                         ops.specialization(imax.dt$lesd[imax.dt$gp.k==2], params.ops, params.a.ops.1), 1)[[1]]
  # # imax.mod.high = imax.new(params.imax, params.a.metab.1, params.a.metab.2, params.a.scale.1, params.a.scale.2,
  # #                          imax.dt$lesd[imax.dt$gp.k==3], 
  # #                          ops.specialization(imax.dt$lesd[imax.dt$gp.k==3], params.ops, params.a.ops.1, params.a.ops.2), 1)[[1]]
  # imax.mod.nl = c(imax.mod.low, imax.mod.mid)#, imax.mod.high)
  
  imax.mod.nl = imax.dt$gp.k
  # imax.mod.nl[imax.dt$gp.k==1] = imax.new(params.imax, params.a.metab.1, params.a.metab.2, params.a.scale.1, params.a.scale.2,
  #                                         imax.dt$lesd[imax.dt$gp.k==1], 
  #                                         ops.specialization(imax.dt$lesd[imax.dt$gp.k==1], params.ops, linear = T), 1)[[1]]
  # imax.mod.nl[imax.dt$gp.k==2] = imax.new(params.imax, params.a.metab.1, params.a.metab.2, params.a.scale.1, params.a.scale.2,
  #                                         imax.dt$lesd[imax.dt$gp.k==2], 
  #                                         ops.specialization(imax.dt$lesd[imax.dt$gp.k==2], params.ops, params.a.ops.1), 1)[[1]]
  imax.mod.nl[imax.dt$gp.k==1] = calc.model(vec.par, imax.dt$lesd)$imax.seq.low[imax.dt$gp.k==1]
  imax.mod.nl[imax.dt$gp.k==2] = calc.model(vec.par, imax.dt$lesd)$imax.seq.mid[imax.dt$gp.k==2]
  
  ## Calculate the MAEs - per size group (P/S/A) and all
  size.gp.lb = c(0,  0,                  lesd.shift['ac_1'], lesd.shift['ac_2'])
  size.gp.ub = c(10, lesd.shift['ac_1'], lesd.shift['ac_2'], 10)
  # Total / First group / Second group / Third group
  
  mae.dt   = matrix(NA, nrow=6, ncol=length(size.gp.lb))
  name.col = c()
  
  for(si in 1:length(size.gp.lb)){
    # MAE of respiration
    ind.r = which(resp.dt$lesd >= size.gp.lb[si] & resp.dt$lesd < size.gp.ub[si])
    mae.r.nl = mae(resp.dt$lr[ind.r], log(resp.mod.nl)[ind.r]) # Model
    mae.r.l  = mae(resp.dt$lr[ind.r], resp.mod.l[ind.r])    # Linear regression
    
    # MAE of OPS
    ind.ops = which(ops.dt$lesd >= size.gp.lb[si] & ops.dt$lesd < size.gp.ub[si])
    mae.ops.l  = mae(ops.dt$lops[ind.ops], ops.mod.l[ind.ops]) 
    
    ind.ops.gp = c( which(ops.dt$lesd >= size.gp.lb[si] & ops.dt$lesd < size.gp.ub[si] & ops.dt$gp.k == 1),
                    which(ops.dt$lesd >= size.gp.lb[si] & ops.dt$lesd < size.gp.ub[si] & ops.dt$gp.k == 2)#,
                    # which(ops.dt$lesd >= size.gp.lb[si] & ops.dt$lesd < size.gp.ub[si] & ops.dt$gp.k == 4)
                  )
    mae.ops.nl = mae(ops.dt$lops[ind.ops.gp], ops.mod.nl[ind.ops.gp])
    
    # MAE of Imax
    ind.i = which(imax.dt$lesd >= size.gp.lb[si] & imax.dt$lesd < size.gp.ub[si])
    mae.imax.l = mae(imax.dt$li[ind.i], imax.mod.l[ind.i])
    
    ind.i.gp = c( which(imax.dt$lesd >= size.gp.lb[si] & imax.dt$lesd < size.gp.ub[si] & imax.dt$gp.k == 1),
                  which(imax.dt$lesd >= size.gp.lb[si] & imax.dt$lesd < size.gp.ub[si] & imax.dt$gp.k == 2)#,
                  # which(imax.dt$lesd >= size.gp.lb[si] & imax.dt$lesd < size.gp.ub[si] & imax.dt$gp.k == 4)
                )
    mae.imax.nl = mae(imax.dt$li[ind.i.gp], log( imax.mod.nl[ind.i.gp] ))
    
    # Save
    name.col = c(name.col, paste(size.gp.lb[si], size.gp.ub[si], sep=' / ') )
    mae.dt[,si] = c(mae.r.l, mae.r.nl, mae.ops.l, mae.ops.nl, mae.imax.l, mae.imax.nl)
  }
  
  colnames(mae.dt) = name.col
  rownames(mae.dt) = c('mae.r.l', 'mae.r.nl', 'mae.ops.l', 'mae.ops.nl', 'mae.imax.l', 'mae.imax.nl')
  
  return(mae.dt)
}

mae.agg = MAE.model(agg.par, ops.agg, imax.agg, resp.agg)
mae.all = MAE.model(all.par, modb,    pref.max, resp.data)

write.table(round(mae.agg, 3), 
            '~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/MAE_agg.csv')

write.table(round(mae.all, 3), 
            '~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/MAE_all.csv')

## ANOVA for the slope of respiration rates (size limit at 800 mu m ESD)
resp.data$size_group = 's'
resp.data$size_group[resp.data$lesd >= agg.par['ac_2']] = 'l'

linear_model = lm(lr ~ lesd * size_group, data = resp.data)#[resp.data$ac=='A',])
myanova = anova(linear_model)
qf(1-0.05, myanova[3,1], myanova[4,1]) # Critical F value

coef(lm(lr ~ lesd, resp.data[resp.data$size_group=='l',]))
coef(lm(lr ~ lesd, resp.data[resp.data$size_group=='s',]))

## Compare the classical model formulations and the non-linear model
source("get_data/get_zoo_time_series.R") # Extract a copepod time series with size > cop.ts

# Get parameters
params.ops  = agg.par[c('s', 'm')]
params.imax = agg.par[c('b0', 'vdig')]
params.resp = agg.par[c('gamma', 'r0', 'af_scale')]

params.a.ops.1 = agg.par[c('ka', 'af_ops', 'ac_1')]
params.a.ops.2 = agg.par[c('ka', 'af_ops', 'ac_2')]

# Special rule for the OPS shift
params.a.ops.1['af_ops'] = params.a.ops.1['af_ops'] * params.a.ops.1['ac_1']
params.a.ops.2['af_ops'] = params.a.ops.2['af_ops'] * params.a.ops.2['ac_2']

params.a.metab.1 = agg.par[c('ka', 'af_metab', 'ac_1')]
params.a.metab.2 = agg.par[c('ka', 'af_metab', 'ac_2')]
params.a.scale.1 = agg.par[c('ka', 'af_scale', 'ac_1')]
params.a.scale.2 = agg.par[c('ka', 'af_scale', 'ac_2')]

# Assign foraging behavior to the copepods time series
# Differenciate cruisers (high OPS) and current feeders (low OPS)
cop.ts$species = cop.ts$Species
cop.b = add_feeding_trait(cop.ts, feeding.behavior)
# unique(cop.b$detail) # No cruiser detected

cop.b$ops = NA # Search for the OPS in the database, check if low or high OPS
for(si in unique(cop.b$Species)){ # Check for the same species first
  ops.sdi = modb[which(modb$species == si),]
  
  if(nrow(ops.sdi)<1){ # Search larger, to the genera level
    si = strsplit(si, ' ')[[1]][1]
    ops.sdi = modb[grep(si, modb$species, fixed=T),]
  }
  
  if(nrow(ops.sdi)>1){
    OPSi = ops.sdi[ unlist(sapply(cop.ts$mean.esd[cop.ts$Species == si], 
                                  function(x) which.min(abs(x-ops.sdi$pred.esd)))), ]
    
    cop.b$ops[cop.b$Species == si] = OPSi$ops
  }
}
cop.b$gp.k = NA
dist.high = abs( log(cop.b$ops) - gp.mops$mops[gp.mops$gp.k==2] ) # Or w1$mu?
dist.low  = abs( log(cop.b$ops) - gp.mops$mops[gp.mops$gp.k==1] )

cop.b$gp.k[dist.high < dist.low]  = 2
cop.b$gp.k[dist.high >= dist.low] = 1

# Species with gp=1 or ac!='cruiser' are small prey feeders 
cop.b$gp.k[ which(is.na(cop.b$gp.k) & cop.b$detail!='cruiser') ] = 1
# And the small copepods, which are below the first transition in metabolic activity
cop.b$gp.k[ which(is.na(cop.b$gp.k) & cop.b$mean.esd < exp(agg.par['ac_1'])) ] = 1

# Remove species with unknown feeding habits
cop.b = cop.b[ which(!is.na(cop.b$gp.k)), ]
# nrow(cop.b) / nrow(cop.ts) # 94 % kept

# Calculate the grazing preferences
# Respiration
lm.resp = lm(lr + 0.75 * lesd ~ 1, data=resp.agg) # Specified slope
cop.b$r.linear = exp( log(cop.b$mean.esd)*(-0.75) + lm.resp$coefficients )
cop.b$r.metab  = resp.imax(params.resp, params.a.metab.1, params.a.metab.2, params.a.scale.1, params.a.scale.2, log(cop.b$mean.esd))

# OPS
cop.b$ops.linear = log(cop.b$mean.esd) + log(0.1)

ind.1 = which(cop.b$gp.k==1)
ind.2 = which(cop.b$gp.k==2)
cop.b$ops.metab[ind.1] = ops.specialization(log(cop.b$mean.esd[ind.1]), params.ops, linear=T) # low OPS
cop.b$ops.metab[ind.2] = ops.specialization(log(cop.b$mean.esd[ind.2]), params.ops, params.a.ops.1) # high OPS

# Imax
cop.b$imax.linear = exp(0.225)* ( (cop.b$mean.esd**3*0.523)/(8.3*1e6) )**(0.703-1)
cop.b$imax.metab  = imax.new(params.imax, params.a.metab.1, params.a.metab.2, params.a.scale.1, params.a.scale.2,
                             log(cop.b$mean.esd), cop.b$ops.metab, 1)[[1]]

# Calculate the biomass-weighted-means of the rates
# Statistical analysis functions
time.average = function(station, date, biomass, size, ops, imax, resp){
  # Reconstruct the samples, as they are exploded into multiple lines (one per species observed)
  usi = paste( station, "_", date, sep="" )
  data = data.frame( usi = usi, station = station,
                     biomass = biomass, size = size,
                     ops = ops, imax = imax, resp = resp) # Data set that will be used to compute the averages
  
  data.sample = ddply( data, .(usi, date), summarize, 
                       biomass.tot = sum( biomass, na.rm=T), 
                       size.mean = sum( biomass * size, na.rm = T ),
                       ops.mean  = sum( biomass * ops, na.rm = T ),
                       imax.mean = sum( biomass * imax, na.rm = T ),
                       resp.mean = sum( biomass * resp, na.rm = T ) ) # Total biomass in a sample
  data.sample$size.mean = data.sample$size.mean / data.sample$biomass.tot # Mean size in a sample
  data.sample$ops.mean  = data.sample$ops.mean / data.sample$biomass.tot 
  data.sample$imax.mean = data.sample$imax.mean / data.sample$biomass.tot 
  data.sample$resp.mean = data.sample$resp.mean / data.sample$biomass.tot 
  
  # Daily averages, for the whole Wadden Sea
  data.day = ddply( data.sample, .(date), summarize, 
                    biomass = exp( mean( log(biomass.tot), na.rm=T ) ),
                    size = exp( mean( log(size.mean), na.rm = T ) ),
                    ops  = exp( mean( log(ops.mean), na.rm = T ) ),
                    imax = exp( mean( log(imax.mean), na.rm = T ) ),
                    resp = exp( mean( log(resp.mean), na.rm = T ) ),
                    ops.sd  = exp( sd( log(ops.mean), na.rm = T ) ),
                    imax.sd = exp( sd( log(imax.mean), na.rm = T ) ),
                    resp.sd = exp( sd( log(resp.mean), na.rm = T ) ) ) # Mean per day
  
  # return(data.day)
  
  # Monthly averages
  data.day$yr = year(data.day$date) ; data.day$mth = month(data.day$date) # Month and year information

  data.month = ddply(data.day, .(yr, mth), summarize,
                     biomass = mean( log(biomass), na.rm = T ),
                     size = mean( log(size), na.rm = T ),
                     ops  = mean( log(ops),  na.rm = T ),
                     imax = mean( log(imax), na.rm = T ),
                     resp = mean( log(resp), na.rm = T ),
                     nb = sum( mth ) )
  data.month$nb = data.month$nb / data.month$mth # Number of samples per month
  # date.mth = paste( data.month$yr, "-", data.month$mth, "-15", sep = "" )
  # data.month$date = ymd( date.mth )

  # Climatology, as in Barton et al, 2003
  weight.mth = ddply( data.month, .(mth), summarize, tot.nb = sum( nb ) ) # Weights are the number of samples in a month
  data.month = merge( data.month, weight.mth,  by = "mth")
  data.month$wi = data.month$nb / data.month$tot.nb

  # data.sample$biomass = log(data.month$biomass) # Return to log scale for averaging
  # data.sample$size = log(data.month$size)

  climat = ddply(data.month, .(mth), summarize,
                 bio.clim  = sum( biomass * wi, na.rm = T ),
                 size.clim = sum( size * wi, na.rm = T ),
                 ops.clim  = sum( ops  * wi, na.rm = T ),
                 imax.clim = sum( imax * wi, na.rm = T ),
                 resp.clim = sum( resp * wi, na.rm = T ) ) # Climatology

  # Standard deviations
  sd.month = merge(data.month, climat, by = "mth", all.x=T)
  sd.month$sd.bio  = sd.month$wi * ( sd.month$biomass - sd.month$bio.clim )**2
  sd.month$sd.size = sd.month$wi * ( sd.month$size -    sd.month$size.clim )**2
  sd.month$sd.ops  = sd.month$wi * ( sd.month$ops -     sd.month$ops.clim )**2
  sd.month$sd.imax = sd.month$wi * ( sd.month$imax -    sd.month$imax.clim )**2
  sd.month$sd.resp = sd.month$wi * ( sd.month$resp -    sd.month$resp.clim )**2

  sd.clim = ddply(sd.month, .(mth), summarize,
                  sd.bio  = sqrt( sum(sd.bio, na.rm = T) ),
                  sd.size = sqrt( sum(sd.size, na.rm = T) ),
                  sd.ops  = sqrt( sum(sd.ops, na.rm = T) ),
                  sd.imax = sqrt( sum(sd.imax, na.rm = T) ),
                  sd.resp = sqrt( sum(sd.resp, na.rm = T) ) )

  climat = merge(climat, sd.clim, by="mth")

  return(climat)
}# Stop at climatology

cop.linear = time.average(cop.b$Event, cop.b$date, cop.b$C..mg.m..3.,
                          cop.b$mean.esd, exp(cop.b$ops.linear), cop.b$imax.linear,
                          cop.b$r.linear)

cop.metab  = time.average(cop.b$Event, cop.b$date, cop.b$C..mg.m..3.,
                          cop.b$mean.esd, exp(cop.b$ops.metab), cop.b$imax.metab,
                          cop.b$r.metab)

time.average2 = function(station, date, biomass, size, ops.l, imax.l, resp.l, ops.m, imax.m, resp.m){
  # Reconstruct the samples, as they are exploded into multiple lines (one per species observed)
  usi = paste( station, "_", date, sep="" )
  data = data.frame( usi = usi, station = station,
                     biomass = biomass, size = size,
                     ops.l = ops.l, imax.l = imax.l, resp.l = resp.l,
                     ops.m = ops.m, imax.m = imax.m, resp.m = resp.m) # Data set that will be used to compute the averages
  
  # Calculate the difference in rates
  data$ops.diff  = data$ops.l/data$ops.m
  data$imax.diff = data$imax.l/data$imax.m
  data$resp.diff = data$resp.l/data$resp.m
  
  # Difference of imax with the constant grazing rate
  data$imax.diff.c = g.mean/data$imax.m
  
  data.sample = ddply( data, .(usi, date), summarize, 
                       biomass.tot = sum( biomass, na.rm=T), 
                       size.mean = sum( biomass * size, na.rm = T ),
                       ops.diff  = sum( biomass * ops.diff, na.rm = T ),
                       imax.diff = sum( biomass * imax.diff, na.rm = T ),
                       imax.diff.c = sum( biomass * imax.diff.c, na.rm = T ),
                       resp.diff = sum( biomass * resp.diff, na.rm = T ) ) # Total biomass in a sample
  data.sample$size.mean = data.sample$size.mean / data.sample$biomass.tot # Mean size in a sample
  data.sample$ops.diff  = data.sample$ops.diff  / data.sample$biomass.tot 
  data.sample$imax.diff = data.sample$imax.diff / data.sample$biomass.tot 
  data.sample$imax.diff.c = data.sample$imax.diff.c / data.sample$biomass.tot 
  data.sample$resp.diff = data.sample$resp.diff / data.sample$biomass.tot 
  
  # Daily averages, for the whole Wadden Sea
  data.day = ddply( data.sample, .(date), summarize, 
                    biomass = exp( mean( log(biomass.tot), na.rm=T ) ),
                    size = exp( mean( log(size.mean), na.rm = T ) ),
                    ops  = mean( ops.diff, na.rm = T ),
                    imax = mean( imax.diff, na.rm = T ),
                    imax.c = mean( imax.diff.c, na.rm = T ),
                    resp = mean( resp.diff, na.rm = T ) ) # Mean per day
  
  # return(data.day)
  
  # Climatological distribution
  data.day$yr = year(data.day$date) ; data.day$mth = month(data.day$date) # Month and year information
  
  climat = ddply(data.day, .(mth), summarize,
                 bio.clim  = sum( biomass, na.rm = T ),
                 size.med = median( size, na.rm = T ),
                 size.975 = quantile( size, probs=0.975, na.rm = T ),
                 size.025 = quantile( size, probs=0.025, na.rm = T ),
                 
                 ops.med = median( ops, na.rm = T ),
                 ops.975 = quantile( ops, probs=0.975, na.rm = T ),
                 ops.025 = quantile( ops, probs=0.025, na.rm = T ),
                 
                 imax.med = median( imax, na.rm = T ),
                 imax.975 = quantile( imax, probs=0.975, na.rm = T ),
                 imax.025 = quantile( imax, probs=0.025, na.rm = T ),
                 imax.c.med = median( imax.c, na.rm = T ),
                 imax.c.975 = quantile( imax.c, probs=0.975, na.rm = T ),
                 imax.c.025 = quantile( imax.c, probs=0.025, na.rm = T ),
                 
                 resp.med = median( resp, na.rm = T ),
                 resp.975 = quantile( resp, probs=0.975, na.rm = T ),
                 resp.025 = quantile( resp, probs=0.025, na.rm = T ) ) # Climatology
  
  return(climat)
}# Stop at climatology

cop.diff = time.average2(cop.b$Event, cop.b$date, cop.b$C..mg.m..3.,
                        cop.b$mean.esd, 
                        exp(cop.b$ops.linear), cop.b$imax.linear, cop.b$r.linear,
                        exp(cop.b$ops.metab), cop.b$imax.metab, cop.b$r.metab)

# Plot
ts.plot2 = function(dt.diff=cop.diff, lesd.shift=exp(agg.par[c('ac_1', 'ac_2')])){
  
  # Functions for a nice plot
  timeticks = function(date.x, side = 1, tck = 0.02, all=F, labs=T, ...){
    at.ax = range( year( ymd(date.x) ) )
    x.ats = ymd( paste(at.ax[1]:at.ax[2], "-01-15", sep = "") )
    x.labs = paste(at.ax[1]:at.ax[2], "-01", sep = "")
    
    if(labs){
      axis(side = side, at = x.ats, labels = x.labs, tck = tck,  ...)
    }else{
      axis(side = side, at = x.ats, labels = labs, tck = tck,  ...)
    }
    
    if(all){
      for(i in 2:12){
        if(i<10){ii=paste("0", i, sep="")}
        else{ii=i}
        x.labsmid = ymd( paste(at.ax[1]:at.ax[2], "-", ii, "-15", sep = "") )
        axis(side = side, at = x.labsmid, labels = F, tck = tck*0.5, ...)}
    }else{
      x.labsmid = ymd( paste(at.ax[1]:at.ax[2], "-07-01", sep = "") )
      axis(side = side, at = x.labsmid, labels = F, tck = tck*0.5, ...)}
  }
  
  # Error bars
  plot.error.bars = function(mean.x.dt, sd.x.dt, mean.y.dt, sd.y.dt, log=F, col.error=rgb(0.5, 0.5, 0.5, alpha = 0.5)){
    
    # Clean the vectors from NAs
    sd.x.dt[ is.na(sd.x.dt) | is.nan(sd.x.dt) ] = 0
    sd.y.dt[ is.na(sd.y.dt) | is.nan(sd.y.dt) ] = 0
    
    for(i in 1:length(mean.x.dt)){
      if(sd.x.dt[i] > 0 | sd.y.dt[i] > 0){
        sd.vec.x = c( mean.x.dt[i] - sd.x.dt[i], mean.x.dt[i] + sd.x.dt[i] ) # Plot the mu +/- sd
        sd.vec.y = c( mean.y.dt[i] - sd.y.dt[i], mean.y.dt[i] + sd.y.dt[i] )
        
        if(log){ # Put in log scale, if necessary
          sd.vec.x = log(sd.vec.x)
          sd.vec.y = log(sd.vec.y)
          mean.x.dt[i] = log(mean.x.dt[i])
          mean.y.dt[i] = log(mean.y.dt[i])
        }
        
        # Plot the error bars
        Arrows(sd.vec.x[1], mean.y.dt[i], sd.vec.x[2], mean.y.dt[i], lty = 1, col = col.error,
               lwd = 1, arr.type = "T", code = 3, arr.length = 0.2)
        Arrows(mean.x.dt[i], sd.vec.y[1], mean.x.dt[i], sd.vec.y[2], lty = 1, col = col.error,
               lwd = 1, arr.type = "T", code = 3, arr.length = 0.2)
      }
    }
  }
  
  # Line with color gradient 
  line.col.gradient = function(x, y, x.shift, col1, col2, ...){
    ind.shift = which.min( abs(x-x.shift) )
    n = length(x)
    
    col.middle = colorRampPalette( c(col1, col2) )(3)[2] # Middle color between blue and red
    
    col.seq.1 = colorRampPalette( c(col1, col.middle) )(ind.shift)
    col.seq.2 = colorRampPalette( c(col.middle, col2) )(n- ind.shift)
    cols = c(col.seq.1, col.seq.2)
    
    segments(x[-n], y[-n], x[-1], y[-1], col = cols, ...)
  }

  # Polygon of error distribution
  pol.error = function(x, y.low, y.high, limit=1){
    y.low  = smooth.lines(x, y.low)
    y.high = smooth.lines(x, y.high)
    
    # Above the limit
    p.low.plus = y.low$y
    p.low.plus[p.low.plus<limit] = limit # All that is below the limit will have another color
    p.high.plus = y.high$y
    p.high.plus[p.high.plus<limit] = limit
    
    # Below the limit
    p.low.minus = y.low$y 
    p.low.minus[p.low.plus>limit] = limit # All that is above the limit will have another color
    p.high.minus = y.high$y
    p.high.minus[p.high.plus>limit] = limit
    
    
    x.seq = y.low$x
    
    # Low polygon
    polygon(c(x.seq, rev(x.seq)), 
            c(p.low.minus, rev(p.high.minus)),
            border=NA, col=adjustcolor('royalblue', alpha=0.3))
    
    # High polygon
    polygon(c(x.seq, rev(x.seq)), 
            c(p.low.plus, rev(p.high.plus)),
            border=NA, col=adjustcolor('firebrick2', alpha=0.3))
  }
  
  # Colored lines based on the relative value
  cex.line = 0.05 # Imitate a line using small dots
  col.high = 'indianred4'
  col.low  = 'steelblue'
  
  # Calculate smooth lines
  smooth.lines = function(points, data, span=0.5){
    predni = seq( min(points), max(points), length.out = 2000) # Prediction points
    
    model  = loess( data ~ points, span = span )
    smooth = predict( model, newdata = predni )
    
    return( data.frame(x=predni, y=smooth))
  } 
  
  # Get the colors
  col.line = 'gray40'
  
  # x-axis
  x.lim = range(dt.diff$mth)
  month.labels = data.frame( mth = 1:12,
                             name = c( "Jan", "Feb", "Mar", "April", "May", "June", "July", "Aug", "Sep", "Oct", "Nov", "Dec" ),
                             full.name = c( "January", "February", "March", "April", "May", "June", "July", "August",
                                            "September", "October", "November", "December" ))
  
  # Revert to non-log space
  y.figs = rev(seq(0, 0.95, length.out=5)) # y coordinates for fig drawings. Blank on top for title
  par(fig=c(0,1,y.figs[2], y.figs[1]), mgp=c(3, 0.1, 0), cex=1.5, mar=c(1, 5, 0.1, 0.1), tck=0.04, pch=19, xpd=F)
  
  # OPS
  sm.vec = smooth.lines(dt.diff$mth, dt.diff$ops.med)
  plot(sm.vec$x, sm.vec$y, col=ifelse(sm.vec$y>1, col.high,col.low), cex=cex.line,
       ann=F, xlim=x.lim, xaxt='n', yaxt='n', lwd=2, xaxs='i', 
       ylim=c(min(dt.diff$ops.025), max(dt.diff$ops.975)) )
  pol.error(dt.diff$mth, dt.diff$ops.025, dt.diff$ops.975)
  abline(h=1, col=col.line, lwd=2)
  axis(2, at=seq(-2, 2, 0.3), labels=paste( round((seq(-2, 2, 0.3)-1)*100, 0), '%'), las=1 )
  # Mean diff or red area
  # mean.diff = mean(dt.diff$ops.med)-1
  axis(1, 1:12, labels=F)
  
  mtext(side=3, adj=0.04, 'A', line=-1.1, cex=1.5, font=2)
  mtext(side=3, adj=0.12, ' optimal prey size', line=-1.1, cex=1.5)
  mtext(side=3, adj=0.04, 'copepod community characteristics', line=0.5, cex=1.5, font=2, xpd=T)
  
  # Print the range and the year mean of the deviation
  print('> OPS')
  print(paste('range:', range(dt.diff$ops.med-1)*100))
  print(paste('mean:',  mean(dt.diff$ops.med-1)*100))
  
  par(fig=c(0,1,y.figs[3], y.figs[2]), new=T)
  
  # Imax
  sm.vec = smooth.lines(dt.diff$mth, dt.diff$imax.med)
  plot(sm.vec$x, sm.vec$y, col=ifelse(sm.vec$y>1, col.high,col.low), cex=cex.line,
       ann=F, xlim=x.lim, xaxt='n', yaxt='n', lwd=2, xaxs='i',
       ylim=c(min(dt.diff$imax.025), max(dt.diff$imax.975)))
  pol.error(dt.diff$mth, dt.diff$imax.025, dt.diff$imax.975)
  abline(h=1, col=col.line, lwd=2)
  axis(2, at=seq(0.7, 2, 0.3), labels=paste( round((seq(0.7, 2, 0.3)-1)*100, 0), '%'), las=1 )
  axis(1, 1:12, labels=F)
  
  # mtext(side=2, 'difference of linear vs non-linear scaling', line=2.8, cex=1.5)
  mtext(side=2, 
        expression('relative difference ' *frac(italic('Y'['l'] *' - Y'['nl']),italic('Y'['nl']))),
        'difference of linear vs non-linear scaling', line=2.6, cex=1.5)
  
  mtext(side=3, adj=0.04, 'B', line=-1.3, cex=1.5, font=2)
  mtext(side=3, adj=0.08, ' Imax', line=-1.3, cex=1.5)
  
  # Print the range and the year mean of the deviation
  print('> Imax')
  print(paste('range:', range(dt.diff$imax.med-1)*100))
  print(paste('mean:',  mean(dt.diff$imax.med-1)*100))
  
  par(fig=c(0,1,y.figs[4], y.figs[3]), new=T)
  
  # Respiration
  sm.vec = smooth.lines(dt.diff$mth, dt.diff$resp.med)
  plot(sm.vec$x, sm.vec$y, col=ifelse(sm.vec$y>1, col.high,col.low), cex=cex.line,
       ann=F, xlim=x.lim, xaxt='n', yaxt='n', lwd=2, xaxs='i',
       ylim=c(min(dt.diff$resp.025), max(dt.diff$resp.975)))
  pol.error(dt.diff$mth, dt.diff$resp.025, dt.diff$resp.975)
  abline(h=1, col=col.line, lwd=2)
  axis(2, at=seq(-2, 2, 0.2), labels=paste( round((seq(-2, 2, 0.2)-1)*100, 0), '%'), las=1 )
  axis(1, 1:12, labels=F)
  
  mtext(side=3, adj=0.04, 'C', line=-1.3, cex=1.5, font=2)
  mtext(side=3, adj=0.1, ' respiration', line=-1.3, cex=1.5)
  
  # Print the range and the year mean of the deviation
  print('> Respiration')
  print(paste('range:', range(dt.diff$resp.med-1)*100))
  print(paste('mean:',  mean(dt.diff$resp.med-1)*100))
  
  par(fig=c(0,1,y.figs[5], y.figs[4]), new=T)
  
  # Mean size ESD
  sm.vec = smooth.lines(dt.diff$mth, dt.diff$size.med)
  sd.low.vec = smooth.lines(dt.diff$mth, dt.diff$size.025)
  sd.high.vec = smooth.lines(dt.diff$mth, dt.diff$size.975)
  plot(sm.vec$x, sm.vec$y, type='n', ann=F, xlim=x.lim, 
       xaxt='n', yaxt='n', xaxs='i', 
       ylim=c(min(sd.low.vec$y), max(sd.high.vec$y)) )
  polygon(c(sm.vec$x, rev(sm.vec$x)),
          c(sd.low.vec$y, rev(sd.high.vec$y)),
          border=NA, col=adjustcolor(col.line, alpha=0.25))
  
  lines(sm.vec$x, sm.vec$y, col=col.line, lwd=2)
  # points(dt.diff$mth, dt.diff$size.med, pch=19) # Check
  # points(dt.diff$mth, dt.diff$size.025, pch=19) # Check
  # points(dt.diff$mth, dt.diff$size.975, pch=19) # Check
  
  axis(2, at=seq(200, 600, 150), las=1)
  axis(1, 3:9, labels=month.labels$name[3:9])
  abline(h=lesd.shift, lty=2, lwd=4, col='gray50')
  
  text(x=3.3, y=c(lesd.shift[1]*0.88, lesd.shift[1]*1.12),
       labels=c('passive', 'switcher'), col=c(col.ambush, 'darkorange'), adj=0)
  
  mtext(side=3, adj=0.04, 'D', line=-1.1, cex=1.5, font=2)
  mtext(side=3, adj=0.1, ' body size', line=-1.1, cex=1.5)
  mtext(side=2, expression('copepod ESD, ' *mu*'m'), line=2.6, cex=1.5)
}

x11(height=12, width=7)

ts.plot2()

dev.copy2pdf(file='~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/climatology_difference.pdf')
dev.off()

## Sensitivity of the metabolic activity to the k_a (slope), see bootstrap results
x11(height=4, width=7)
par(mgp=c(3, 0.5, 0), cex=1.5, mar=c(2.5, 3.5, 0.1, 0.1), tck=0.04)

x.seq.theoric = seq(lesd.shift-3, lesd.shift+3, length.out=200)
params.activity.sens = params.activity

# k_a = 10
params.activity.sens[3] = 10
ac = activity(x.seq.theoric, params.activity.sens)
plot(x.seq.theoric, ac, lwd=5, 
     col='gray60', ann=F, type='l', yaxt='n', xaxt='n', xaxs='i')

# k_a = 20
params.activity.sens[3] = 20
ac = activity(x.seq.theoric, params.activity.sens)
lines(x.seq.theoric, ac, lwd=4, col='gray30', lty=2)

# k_a = 50
params.activity.sens[3] = 50
ac = activity(x.seq.theoric, params.activity.sens)
lines(x.seq.theoric, ac, lwd=3, col='black', lty=3)

log10ticks(1, tck=0.02, log=T)
axis( 2, at=c(min(ac), max(ac)),
      labels=c(expression(alpha['i']), expression(alpha['max'])), las=1 )
mtext(side=1, expression('copepod body size, ESD ' *mu *'m'), line=1.5, cex=1.5)
mtext(side=2, 'metabolic activity', line=1.2, cex=1.5)

legend('topleft', 
       legend=c(expression('k'[alpha]*'=10'),
                expression('k'[alpha]*'=20'),
                expression('k'[alpha]*'=50')),
       bty='n', pch=NA, col=c('gray60','gray30','black'), lwd=5, lty=1:3,
       inset=c(0.1,0.1))

dev.copy2pdf(file='~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/activity_ka_sensitivity.pdf')
dev.off()

## Figure showing the error in Imax after the Q10 correction
hist(log(pref.max$Imax.sd / pref.max$Imax.at.15.degreeC..mugC.mugC.1.h.1.), breaks=20,
     main = expression('Histogram of relative deviation to I'['max']), 
                       las=1, xaxt='n', xlim=c(-10, 2), xlab = '')
log10ticks(1, tck=-0.04, log=T, line=-0.45)
mtext( expression( sigma['measurement'] *' / I'['max']), side=1, line=1.8)
#mtext('log relative error of Imax measurements', side=1, line=1.5)

dev.copy2pdf(file='~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/Imax_relative_error_measurements.pdf')
dev.off()

## Figure showing the experiment temperature, before correction to 15 C
hist( as.numeric(pref.max$temperature),
     main = expression('Histogram of experiments temperature'), 
     las=1, xaxt='n', xlab = '', col=rgb(0.9, 0.4, 0.4))
axis(1, at=seq(0, 30, 2), tck=-0.02, line=-0.45, labels=F)
axis(1, at=seq(0, 30, 4), tck=-0.04, line=-0.45)

mtext('temperature, °C', side=1, line=1.8)
abline(v=15, lty=3, lwd=2)
mtext(side=3, 'reference temperature, 15°C', line=0)

dev.copy2pdf(file='~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/experiments_temperature.pdf')
dev.off()

# Impute the Imax error according to the distribution of relative errors
pref.max$Imax.sd[which(is.na(pref.max$Imax.sd))] =
  exp( median(log(pref.max$Imax.sd / pref.max$Imax.at.15.degreeC..mugC.mugC.1.h.1.), na.rm=T) ) *
  pref.max$Imax.at.15.degreeC..mugC.mugC.1.h.1.[which(is.na(pref.max$Imax.sd))]

# Calculating the final error in Imax after the Q10 correction
sd.Q10 = sqrt( (3.8-1.9)**2/12 ) # If Q10 follows a uniform law

# Error propagation
pref.max$imax.uncorrected = pref.max$Imax.at.15.degreeC..mugC.mugC.1.h.1. / 
  ( 2.8 ** ( 0.1*(as.numeric(pref.max$temperature) - 15)) )

df.dq10  = pref.max$imax.uncorrected * (as.numeric(pref.max$temperature) - 15)/10 * 2.8**( 0.1*(as.numeric(pref.max$temperature) - 15) -1)
df.dimax = 2.8**( 0.1*(as.numeric(pref.max$temperature) - 15))
pref.max$Imax.error.correction = sqrt( (df.dq10 * sd.Q10)**2 + (df.dimax * pref.max$Imax.sd)**2 )

# Plot
plot.error.bars = function(mean.x.dt, sd.x.dt, mean.y.dt, sd.y.dt, log=F, col.error=rgb(0.5, 0.5, 0.5, alpha = 0.5)){
  
  #col.error = rgb(0.5, 0.5, 0.5, alpha = 0.5)
  
  # Clean the vectors from NAs
  sd.x.dt[ is.na(sd.x.dt) | is.nan(sd.x.dt) ] = 0
  sd.y.dt[ is.na(sd.y.dt) | is.nan(sd.y.dt) ] = 0
  
  for(i in 1:length(mean.x.dt)){
    if(sd.x.dt[i] > 0 | sd.y.dt[i] > 0){
      sd.vec.x = c( mean.x.dt[i] - sd.x.dt[i], mean.x.dt[i] + sd.x.dt[i] ) # Plot the mu +/- sd
      sd.vec.y = c( mean.y.dt[i] - sd.y.dt[i], mean.y.dt[i] + sd.y.dt[i] )
      
      if(log){ # Put in log scale, if necessary
        sd.vec.x = log(sd.vec.x)
        sd.vec.y = log(sd.vec.y)
        mean.x.dt[i] = log(mean.x.dt[i])
        mean.y.dt[i] = log(mean.y.dt[i])
      }
      
      # Plot the error bars
      Arrows(sd.vec.x[1], mean.y.dt[i], sd.vec.x[2], mean.y.dt[i], lty = 1, col = col.error,
             lwd = 1, arr.type = "T", code = 3, arr.length = 0.2)
      Arrows(mean.x.dt[i], sd.vec.y[1], mean.x.dt[i], sd.vec.y[2], lty = 1, col = col.error,
             lwd = 1, arr.type = "T", code = 3, arr.length = 0.2)
    }
  }
}

x11(height=5, width=8)
par(mgp=c(3, 0.5, 0), cex=1.5, mar=c(2.5, 3.5, 0.1, 0.1), tck=0.04)

plot(pref.max$lesd, pref.max$Imax.at.15.degreeC..mugC.mugC.1.h.1., 
     type='n', lwd=2.5, ann=F, xlim=x.lim, xaxt='n', yaxt='n', log='y')
plot.error.bars(pref.max$lesd, 0, pref.max$Imax.at.15.degreeC..mugC.mugC.1.h.1., pref.max$Imax.error.correction,
                col.error = 'gray30')
points(pref.max$lesd, pref.max$Imax.at.15.degreeC..mugC.mugC.1.h.1., pch=19, col='gray60')
log10ticks(1, tck=0.04, log=T)
log10ticks(2, tck=0.04, log=F, las=1)

mtext(side=2, expression('Imax, h'^-1), line=2.1, cex=1.4)
mtext(side=1, expression('copepod body size, ESD ' *mu *'m'), line=1.6, cex=1.5)

dev.copy2pdf(file='~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/Imax_error_propagation.pdf')
dev.off()

## Boxplots of copepod sizes in Passive and Active
adult_groups = c("F", "M", "NA", "CVI", "A")
ind.adults = unique( c(grep( paste(adult_groups, collapse='|'), pref.max$stage ),
                       which(pref.max$stage=='' | is.na(pref.max$stage))) )
pref.max$stage[ind.adults] = "A"

pref.max$stage.group=NA
indN=grep("N", pref.max$stage) ; indC=grep("C", pref.max$stage)
pref.max$stage.group[ indN ] = "N"
pref.max$stage.group[ indC ] = "C"
pref.max$stage.group[ intersect(indN, indC) ] = "NC"
pref.max$stage.group[ pref.max$stage == 'A' | is.na(pref.max$stage) ] = "A"

x11(height=5, width=8)
par(mgp=c(3, 0.5, 0), cex=2, mar=c(2.5, 3.5, 0.1, 0.1), tck=0.04)

bp = boxplot(pref.max$pred.esd[pref.max$ac == 'P' & pref.max$stage.group %in% c('C','A')],
             pref.max$pred.esd[pref.max$ac == 'S' & pref.max$stage.group %in% c('C','A')],
             pref.max$pred.esd[pref.max$ac == 'A' & pref.max$stage.group %in% c('C','A')],
             pch=1, log='y',
             col=adjustcolor('darkorange', alpha.f=0.7), # c(col.ambush, col.filter), 
             ann=F, cex.axis=1, las=1, yaxt='n',
             names=c('Passive', 'Switcher', 'Active'))
log10ticks(2, log=F, cex.axis=1, las=1, tck=0.05)
mtext(expression('copepod body size, ESD ' *mu*'m'), side=2, line=2.3, cex=2, adj=1)

for (i in seq_along(bp$names)) {
  # 'i' is the x-position of each box
  text(x = i,
       y = bp$stats[5,i]*0.85, 
       labels = paste0("n=", bp$n[i]), col='black', font=2,
       pos = 3,   # above the point
       cex = 0.8)
}

dev.copy2pdf(file='~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/FM_body_size.pdf')
dev.off()


## Plots of OPS and metabolic rates following the cyclopoid / calanoid traits

cyclopoida <- c(
  "Corycaeus anglicus",
  "Diacyclops thomasi",
  "Oithona davisae",
  "Oithona nana",
  "Oithona similis",
  "Oithona spinirostris",
  "Oncaea mediterranea"
)

ind.imax = which(pref.max$species %in% cyclopoida)

plot(pref.max$lesd[-ind.imax], log(pref.max$Imax.at.15.degreeC..mugC.mugC.1.h.1.[-ind.imax]), 
     pch=19, col=col.filter, lwd=2.5,
     ann=F, xaxt='n', yaxt='n')
points(pref.max$lesd[ind.imax], log(pref.max$Imax.at.15.degreeC..mugC.mugC.1.h.1.[ind.imax]), 
       pch=1, col=col.ambush, lwd=2.5)
log10ticks(1, tck=0.04, log=T)
log10ticks(2, tck=0.04, log=T, las=1)
mtext(side=2, expression('Imax, h'^-1), line=2.4, cex=1.4)
mtext(side=1, expression('copepod body size, ESD ' *mu *'m'), line=2.5, cex=1.5)

dev.copy2pdf(file='~/PhD/Work/Copepods project/Latex-feeding-modes/Imax_model_adaptation/Imax_error_propagation.pdf')
dev.off()

# Not much difference. Only a few cyclopoida are active feeders in the Imax dataset
# > Oncaea mediterranea and Diacyclops thomasi, otherwise no change 
