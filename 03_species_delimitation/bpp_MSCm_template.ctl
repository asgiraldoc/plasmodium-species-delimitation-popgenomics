# A00 under MSC-migration: fixed tree with directional migration bands.
seed      = 666
seqfile   = <SEQFILE>
Imapfile  = <IMAPFILE>
jobname   = <JOBNAME>

speciesdelimitation = 0
speciestree         = 0

species&tree = <N> <POPULATION_NAMES>
                   <SEQUENCES_PER_POPULATION>
                   <TREE_NEWICK>;
phase     = <ZERO_PER_POPULATION>   # haploid sequences
usedata   = 1
cleandata = 0
nloci     = <NLOCI>

model      = GTR
alphaprior = 1 1 4
locusrate  = 1 0 0 5 iid

thetaprior = invgamma 3 0.002 E
tauprior   = invgamma 3 0.004

heredity   = 2 <HEREDITY_FILE>
migration  = <NUMBER_OF_BANDS>
             <SOURCE> <TARGET>
wprior     = 2 200

finetune   = 1
print      = 1 0 0 0
burnin     = 10000
sampfreq   = 10
nsample    = 25000
threads    = <THREADS>
checkpoint = 200000 200000
