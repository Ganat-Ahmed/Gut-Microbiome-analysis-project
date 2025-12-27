###install needed packages###
install.packages("BiocManager")
BiocManager::install("dada2")
library(dada2)
packageVersion("dada2")
BiocManager::install(c("phyloseq", "vegan"))
library(phyloseq)
library(vegan)
library(ggplot2)

#specify path of FASTQ files

path ="C:/Galaxy_R/FASTQ_reads/Paired-end data (fastq-dump)/"

fastq_files= list.files(
  path,
  pattern="fastqsanger.gz",
  recursive = TRUE,
  full.names = TRUE
)
fastq_files

####sort files to ensure forward and reverse reads
fnFs= sort(fastq_files[grepl("forward.fastqsanger.gz$", fastq_files)])
fnRs= sort(fastq_files[grepl("reverse.fastqsanger.gz$", fastq_files)])
length(fnFs)
length(fnRs)

###sample names 
sample.names= sapply(strsplit(basename(fnFs), "_",`[`, 1))
sample.names


#Check quality of FASTQ reads
library(dada2)
plotQualityProfile(fnFs[1:2]) 
plotQualityProfile(fnRs[1:2])

#filter FASTQ reads to be ready for error learning using DADA2
#create sub_directory for filtered FASTQ reads 
filtFs= file.path(path, "filtered", paste0(sample.names,"_F_filt.fastq.gz"))
filtRs= file.path(path, "filtered", paste0(sample.names,"_R_filt.fastq.gz"))
names(filtFs)= sample.names
names(filtRs)=sample.names

#filtering and trimming of FASTQ reads
out= filterAndTrim(fnFs,filtFs,fnRs,filtRs,truncLen =c(260,220), maxN =0, maxEE =c(2,2), truncQ =2, rm.phix =TRUE, compress =TRUE, multithread = FALSE)
head(out)


#Error learning from data
errF=learnErrors(filtFs, multithread = TRUE)
errR=learnErrors(filtRs, multithread = TRUE)

##denoising and create feature table
#Apply core denoising algorithm
dadaFs=dada(filtFs,err=errF,multithread = TRUE)
dadaFs=dada(filtRs,err=errR,multithread = TRUE)

#Merge forward and reverse reads
mergers= mergePairs(dadaFs,filtFs, dadaRs,filtRs,verbose= TRUE)

#Construct the ASV table 
seqtab= makeSequenceTable(mergers)

#remove chimeras
seqtab.nochim= removeBimeraDenovo(seqtab, method="consensus",multithread = TRUE,verbose=TRUE) #loading ASV Table for

##########################

#Download Reference Database

# Download the SILVA v138.1 reference database formatted for DADA2

download.file(
    url="[https://zenodo.org/record/4587955/files/silva_nr99_v138.1_train_set.fa.gz] 
    (https://zenodo.org/record/4587955/files/silva_nr99_v138.1_train_set.fa.gz)", 
    destfile="silva_nr99_v138.1_train_set.fa.gz" 
)

# Assign Taxonomy
taxa = assignTaxonomy(seqtab.nochim, "silva_nr99_v138.1_train_set.fa.gz", multithread=TRUE)

# Add Species
taxa = addSpecies (taxa, "silva_species_assignment_v138.1.fa.gz")

#Print the taxonomic assignments of the first few ASVs
taxa.print = taxa
rownames (taxa.print) = NULL
head(taxa.print)

####Create Phyloseq Object
#Load data (feature table, taxonomy, metadata)
library(phyloseq)
library(vegan)
library(ggplot2)
seqtab.nochim= removeBimeraDenovo(seqtab, method="consensus",multithread = TRUE,verbose=TRUE)
taxa = assignTaxonomy(seqtab.nochim, "silva_nr99_v138.1_train_set.fa.gz", multithread=TRUE)
samdf = read.csv("your_metadata.csv", row.names=1)

#Combine into a phyloseq object
ps = phyloseq(otu_table(seqtab.nochin, taxa_are_rows=FALSE),
              sample_data(samdf),
              tax_table(taxa))

#Alpha Diversity
#Calculate alpha diversity metrics
alpha_diversity = estimate_richness(ps, measures=c("Shannon", "Chao1", "Simpson"))

#Perform statistical test (e.g., Kruskal-Wallis)

kruskal.test(alpha_diversity$Shannon ~sample_data(ps)$Group)

#Visualize with a box plot
plot_richness(ps, x="Group", measures=c("Shannon", "Chao1")) + geom_boxplot()

#Beta Diversity
#Normalize data (rarefaction)
ps.rarefied = rarefy_even_depth(ps, sample.size = min(sample_sums(ps)))

#Calculate Bray-Curtis distance
dist_matrix = distance(ps.rarefied, method="bray")

#Run PERMANOVA test

adonis2(dist_matrix~ sample_data(ps.rarefied)$Group)

#Visualize with a PCOA plot

pcoa = ordinate(ps.rarefied, method="PCOA", distance=dist_matrix)
plot_ordination(ps.rarefied, pcoa, color="Group")+
  geom_point(size=5) +
  ggtitle("PCOA of Bray-Curtis Distances")
