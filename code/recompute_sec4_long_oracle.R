# recompute_sec4_long_oracle.R
# -------------------------------------------------------
# Sec. 4 and Appendix C numbers with Oracle:BART = the long chain
# (gibbs_oracle: 200 BART + 1,000 Gibbs burn-in sweeps, 20,000 draws) in place
# of the 200-draw single fit. Decision of 4 Nov 2026: the paper keeps the
# n = 500 / 500-test-point runs (summary/n1000 and summary/diag, which despite
# the folder name are n = 500) and swaps in the long-chain Oracle.
# Rogue = chain MSE > 10 x long-chain Oracle MSE on the same replicate.
#
#   cd summary && Rscript ../code/recompute_sec4_long_oracle.R
# -------------------------------------------------------
a<-readRDS("n1000/mc_aggregate.rds"); M<-a$mse_mat; C<-a$cov_mat
p<-read.csv("diag/diag_pairs.csv"); p<-p[order(p$seed),]; stopifnot(all(p$seed==1:1000))
d<-read.csv("diag/diag_per_seed.csv")
s<-1:1000; m<-M[s,]; cv<-C[s,]; ora<-m[,"gibbs_oracle"]
f<-function(x) sprintf("%.2f ± %.2f", mean(x), 2*sd(x)/sqrt(length(x)))
cat("== Table 1 ==\n"); fl<-p$rhat_cate>1.1; ok<-!fl; cat("flagged",sum(fl),"\n")
for (k in c("oracle","gibbs_oracle","gibbs_bart_init","omit_bart","mice_rf_withY","cc"))
  cat(sprintf("%-16s all %s %.1f | clean %s %.1f\n",k,f(m[,k]),100*mean(cv[,k]),f(m[ok,k]),100*mean(cv[ok,k])))
cat("== rogue vs long oracle ==\n")
rc<-m[,"gibbs_bart"]>10*ora; ri<-m[,"gibbs_bart_init"]>10*ora
rw<-m[,"gibbs_bart_warm"]>10*ora; rcl<-m[,"gibbs_bart_clip"]>10*ora
cat("old defs: cold",sum(m[,"gibbs_bart"]>10*m[,"oracle"])," init",sum(m[,"gibbs_bart_init"]>10*m[,"oracle"]),"\n")
cat("new: cold",sum(rc)," init",sum(ri)," warm",sum(rw)," clip",sum(rcl)," any",sum(rc|ri)," both",sum(rc&ri),"\n")
cat("rhat flags with rogue:",sum(fl&(rc|ri))," of ",sum(rc|ri),"; missed seeds:",which(!fl&(rc|ri)),"\n")
cat("init rogues in flagged:",sum(fl&ri),"of",sum(ri),"\n")
one<-xor(rc,ri); good<-ifelse(rc[one],"init","cold"); cat("one-rogue",sum(one)," lower-sigma right",sum(p$lower_sigma_chain[one]==good),"\n")
cat("median cold-rogue ratio",median(m[rc,"gibbs_bart"]/ora[rc]),"\n")
dc<-d[d$chain=="cold",]; dc<-dc[order(dc$seed),]
for (v in c("flip_mean","mcate_mean","sigma_mean","frac_noflip")) cat(v," rogue",median(dc[[v]][rc])," other",median(dc[[v]][!rc])," max",max(dc[[v]]),"\n")
cat("== Table 7 (all 1060 rows for clean) ==\n")
O<-M[,"gibbs_oracle"]
for (k in c("gibbs_bart","gibbs_bart_init","gibbs_bart_warm","gibbs_bart_clip")) {
  r<-M[,k]>10*O; r1<-r[s]; okk<-which(!r)
  cl<-if(length(okk)>=1000) okk[1:1000] else NA
  cat(sprintf("%-16s rogue %d (%.1f%%) all %s %.1f | clean(n=%d avail) %s %.1f\n",k,sum(r1),100*mean(r1),f(M[s,k]),100*mean(C[s,k]),length(okk),
    if(!anyNA(cl)) f(M[cl,k]) else "NA", if(!anyNA(cl)) 100*mean(C[cl,k]) else NA))
}
cat("== Table 6 clean panel: non-rogue seeds among 1-1000 ==\n")
for (k in c("gibbs_bart","gibbs_bart_init","gibbs_bart_warm","gibbs_bart_clip")) {
  r <- m[, k] > 10 * ora
  cat(sprintf("%-16s n %d %s %.1f\n", k, sum(!r), f(m[!r, k]), 100 * mean(cv[!r, k])))
}
