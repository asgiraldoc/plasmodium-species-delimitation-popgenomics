# BPP analysis A10: species delimitation on a fixed guide tree.
# Replace every <...>. Priors and MCMC settings are those of the clade-level runs;
# other runs may use different values.
seed      = 666
seqfile   = <SEQFILE>
Imapfile  = <IMAPFILE>
jobname   = <JOBNAME>

speciesdelimitation = 1 1 2 1    # rjMCMC: algorithm 1, alpha 2, m 1
speciestree         = 0          # fixed guide tree
speciesmodelprior   = 1

species&tree = <N> <POPULATION_NAMES>
                   <SEQUENCES_PER_POPULATION>
                   <GUIDE_TREE_NEWICK>;
phase     = <ZERO_PER_POPULATION>   # haploid sequences
usedata   = 1
cleandata = 0
nloci     = <NLOCI>

model      = GTR
alphaprior = 1 1 4
locusrate  = 1 100 100 5 iid
clock      = 3 10.0 100.0 10.0 iid LN   # relaxed clock

thetaprior = invgamma 3 0.002 E
tauprior   = invgamma 3 0.004

finetune   = 1
print      = 1 0 0 0
burnin     = 50000
sampfreq   = 10
nsample    = 20000
threads    = <THREADS>
checkpoint = 200000 200000
