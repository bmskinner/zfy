# Analysis pipeline for ZFX/ZFY evolutionary analysis

# Binaries are expected on the PATH:
# PAML
# IQ-TREE
# hmmsearch (HMMR v3.3)
# MACSE        https://www.agap-ge2pop.org/wp-content/uploads/macse/releases/macse_v2.07.jar
# NLStradamus  http://www.moseslab.csb.utoronto.ca/NLStradamus/NLStradamus/NLStradamus.1.8.tar.gz
# pwm_predict  https://zf.princeton.edu/downloads/pwm_predict.1.0.tar.gz
# muscle5.1    https://github.com/rcedgar/muscle/releases/download/v5.1/muscle5.1.linux_intel64

# HyPhy is a python package installed into a conda environment:
# conda create -n hyphy # create conda environment
# conda activate hyphy # enter the environment
# conda install -c bioconda hyphy # install hyphy from bioconda
# To activate conda from a shell script:
# source activate hyphy

#### Imports #####

source("src/functions.R")
source("src/binaries.R")
source("src/find9aaTADs.R")
source("src/findZF.R")
source("src/calcCharge.R")
source("src/calcHydrophobicity.R")
flog.info("Packages loaded")
#### Create output directory structure #####

# Create directories that remain constant
filesstrings::create_dir("paml")
filesstrings::create_dir("paml/site-specific")
filesstrings::create_dir("paml/exon_1_3-6")
filesstrings::create_dir("paml/exon_2")
filesstrings::create_dir("paml/exon_7")

# Clear previous analyses if present
flog.info("Removing existing output directories")
filesstrings::remove_dir(c("aln", "figure"))

# Create missing dirs if needed
flog.info("Creating output directories")
create.output.dir <- function(dir.path){
  if(!filesstrings::create_dir(dir.path)) stop(paste0("Could not create output directory '", dir.path, "'"))
}

create.output.dir("aln")
create.output.dir("aln/mammal")
create.output.dir("aln/combined")
create.output.dir("aln/exons")
create.output.dir("aln/hyphy")
create.output.dir("aln/nls")
create.output.dir("aln/pwm")
create.output.dir("aln/zfx_only")
create.output.dir("aln/zfy_only")
create.output.dir("aln/final.intron.zfx")
create.output.dir("aln/final.intron.zfy")
create.output.dir("aln/final.intron")
create.output.dir("figure")

# Output the packages and versions used
writeLines(capture.output(sessionInfo()), "figure/session_info.txt")

# Read species-specific FASTA files, combine into files for analysis.
# Make metadata from file names and FASTA headers, export in Excel format.
METADATA <- prepare.fas.files()

#### Run alignments ####

##### Run combined mammal/outgroup AA and DNA alignment #####

flog.info("Creating mammal plus outgroup alignments")
# Expect java on the PATH. Macse download from https://www.agap-ge2pop.org/macsee-pipelines/
# Direct download link:
# https://www.agap-ge2pop.org/wp-content/uploads/macse/releases/macse_v2.07.jar
# Use macse to align the nt files for combined species
macse.align(fa.file = FILES$combined.nt.fas,
            out.dir = "aln/combined")

##### Read alignments and create partition files ######
flog.info("Creating mammal alignments")
# Run a codon aware alignment with MACSE
macse.align(fa.file = FILES$mammal.nt.fas,
            out.dir = "aln/mammal")

# Read all alignments in ape and Biostrings formats
ALIGNMENTS <- read.alignments()

# Identify the coordinates of the exon boundaries in the gapped alignments
# Based on the mouse Zfy1 sequence
mouse.exons <- find.exons()

# Create NEXUS format alignments with partition information for the mammal and
# combined alignments 
# We consider three partitions: Exons 1 & 3-6 Exon 2 Exon 7
write_file(paste0("BEGIN SETS;\n",
                  "\tcharset exon13456 = ", mouse.exons$start_nt_codon_offset_mammal[1], "-", mouse.exons$end_nt_codon_offset_mammal[1],
                  " ", mouse.exons$start_nt_codon_offset_mammal[3], "-", mouse.exons$end_nt_codon_offset_mammal[6],";\n",
                  "\tcharset exon2 = ", mouse.exons$start_nt_codon_offset_mammal[2], "-", mouse.exons$end_nt_codon_offset_mammal[2],";\n",
                  "\tcharset exon7 = ", mouse.exons$start_nt_codon_offset_mammal[7], "-", mouse.exons$end_nt_codon_offset_mammal[7],";\n",
                  "END;\n"),
           FILES$mammal.nt.partition)

write_file(paste0("BEGIN SETS;\n",
                  "\tcharset exon13456 = ", mouse.exons$start_nt_codon_offset_combined[1], "-", mouse.exons$end_nt_codon_offset_combined[1],
                  " ", mouse.exons$start_nt_codon_offset_combined[3], "-", mouse.exons$end_nt_codon_offset_combined[6],";\n",
                  "\tcharset exon2 = ", mouse.exons$start_nt_codon_offset_combined[2], "-", mouse.exons$end_nt_codon_offset_combined[2],";\n",
                  "\tcharset exon7 = ", mouse.exons$start_nt_codon_offset_combined[7], "-", mouse.exons$end_nt_codon_offset_combined[7],";\n",
                  "END;\n"),
           FILES$combined.nt.partition)

# Resave the alignment in NEXUS format with the partitions
# Uses fmichonneau/chopper from Github
chopper::alg2nex(FILES$mammal.nt.aln, format = "fasta", interleaved = FALSE, gap = "-",
        missing = "?", partition.file = FILES$mammal.nt.partition)

chopper::alg2nex(FILES$combined.nt.aln, format = "fasta", interleaved = FALSE, gap = "-",
        missing = "?", partition.file = FILES$combined.nt.partition)


#### Create ML trees ####

##### Create combined mammal/outgroup AA trees #####

flog.info("Creating trees")

# Combined data with all outgroups
FILES$combined.aa.aln.treefile <- iqtree3(aln.file = FILES$combined.aa.aln,
                                          "--ufboot 1000",
                                          "--alrt 1000"
)

# Mammal only
FILES$mammal.aa.aln.treefile <- iqtree3(aln.file = FILES$mammal.aa.aln,
                                        "--ufboot 1000",  # number of bootstrap replicates
                                        "--alrt 1000"  # number of approximate likelihood ratio test replicates
)

##### Create CDS NT trees #####

# Make ML tree and reconstruct ancestral sequences
# Note model testing is automatically performed in IQTREE v1.5.4 onwards

# All outgroups
FILES$combined.nt.aln.treefile <- iqtree3(aln.file = FILES$combined.nt.aln,
                                          "--ufboot 1000",  # number of bootstrap replicates
                                          "--alrt 1000" ,  # number of approximate likelihood ratio test replicates
                                          "--seqtype CODON",
                                          "--ancestral" # Ancestral sequence resconstruction
)

# Mammal only
FILES$mammal.nt.aln.treefile <- iqtree3(aln.file = FILES$mammal.nt.aln,
                                        "--ufboot 1000",  # number of bootstrap replicates
                                        "--alrt 1000" ,  # number of approximate likelihood ratio test replicates
                                          "--seqtype CODON",
                                          "--ancestral" # Ancestral sequence resconstruction
)

##### Make individual mammal exon NT trees #####

# Aim here is to look for signs of gene conversion in the final exon versus others
# 
# exon.aln - the alignment for the region of interest
# name - the name for output files
create.exon.alignment <- function(exon.aln, name){
  exon.aln <- ape::del.colgapsonly(exon.aln, threshold = 0.2) # remove columns with >20% gaps
  exon.aln.file <- paste0("aln/exons/", name)
  
  ape::write.FASTA(exon.aln, file = exon.aln.file)
  
  iqtree3(aln.file = exon.aln.file,
          "--ufboot 1000",  # number of bootstrap replicates
          "--alrt 1000")
}

exon.2.aln <- as.matrix(ALIGNMENTS$nt.mammal.ape)[,mouse.exons$start_nt_mammal[2]:mouse.exons$end_nt_mammal[2]]
create.exon.alignment(exon.2.aln, "exon_2.aln")

exon.7.aln <- as.matrix(ALIGNMENTS$nt.mammal.ape)[,mouse.exons$start_nt_mammal[7]:mouse.exons$end_nt_mammal[7]]
create.exon.alignment(exon.7.aln, "exon_7.aln")

# All except exon 7
exon.1.6.aln <- as.matrix(ALIGNMENTS$nt.mammal.ape)[,mouse.exons$start_nt_mammal[1]:mouse.exons$end_nt_mammal[6]]
create.exon.alignment(exon.1.6.aln, "exon_1-6.aln")

# All except exon 2 and 7
exon1.3_6.locs <- c(mouse.exons$start_nt_codon_offset_mammal[1]:mouse.exons$end_nt_codon_offset_mammal[1],
                    mouse.exons$start_nt_codon_offset_mammal[3]:mouse.exons$end_nt_codon_offset_mammal[6])
exon1.3_6.aln <- as.matrix(ALIGNMENTS$nt.mammal.ape)[,exon1.3_6.locs]
create.exon.alignment(exon1.3_6.aln, "exon_1.3-6.aln")

#### Identify structural features ####

##### Find binding motifs of the ZFs  #####
pwm.predict(FILES$combined.aa.fas)

##### Find 9aaTADs and NLS #####
flog.info("Identifying structural features")
# Read the combined tree and find the taxa order
combined.outgroup.tree <- read.combined.outgroup.tree(FILES$combined.aa.aln.treefile)
combined.aa.tree <- plot.tree(combined.outgroup.tree, col = "group")
combined.taxa.name.order <- ggtree::get_taxa_name(combined.aa.tree) 

# Find and export ZFs
locations.zf <- locate.zfs.in.alignment(FILES$combined.aa.aln, FILES$combined.nt.aln, combined.taxa.name.order)
readr::write_tsv(locations.zf, "aln/locations.zf.combined.tsv")

# Find and export 9aaTADS
locations.9aaTAD <- locate.9aaTADs.in.alignment(FILES$combined.aa.aln, FILES$combined.nt.aln, combined.taxa.name.order)
readr::write_tsv(locations.9aaTAD, "aln/locations.9aaTAD.combined.tsv")

# Find and export NLS
locations.NLS <- locate.NLS.in.alignment(FILES$combined.aa.aln, FILES$combined.nt.aln, combined.taxa.name.order)
readr::write_tsv(locations.NLS, "aln/locations.NLS.combined.tsv")

# Also find the locations of these features in the mammal-only alignments

mammal.outgroup.tree <- read.mammal.outgroup.tree(FILES$mammal.aa.aln.treefile)
mammal.aa.tree <- plot.tree(mammal.outgroup.tree, col = "group")
mammal.taxa.name.order <- ggtree::get_taxa_name(mammal.aa.tree) 

locations.zf <- locate.zfs.in.alignment(FILES$mammal.aa.aln, FILES$mammal.nt.aln, mammal.taxa.name.order)
readr::write_tsv(locations.zf, "aln/locations.zf.mammal.tsv")

# Find and export 9aaTADS
locations.9aaTAD <- locate.9aaTADs.in.alignment(FILES$mammal.aa.aln, FILES$mammal.nt.aln, mammal.taxa.name.order)
readr::write_tsv(locations.9aaTAD, "aln/locations.9aaTAD.mammal.tsv")

# Find and export NLS
locations.NLS <- locate.NLS.in.alignment(FILES$mammal.aa.aln, FILES$mammal.nt.aln, mammal.taxa.name.order)
readr::write_tsv(locations.NLS, "aln/locations.NLS.mammal.tsv")

#### Make species trees ####

##### Fetch TimeTree divergence times to highlight the rapid evolution in the rodents #####

# get.time.tree <- function(tax.a, tax.b){
#   tryCatch({
#     tt <- httr::GET(paste0("http://timetree.temple.edu/api/pairwise/",tax.a, "/", tax.b))
#     Sys.sleep(0.5) # rate limit
#     if(as.numeric(tt$headers$`content-length`)>1000){
#       message(paste("Cannot get data for taxa", tax.a, "and", tax.b))
#       return(data.frame("taxon_a_id" = tax.a,"taxon_b_id" = tax.b,"scientific_name_a" = NA,
#                         "scientific_name_b" = NA,"all_total" = NA,"precomputed_age" = NA,
#                         "precomputed_ci_low" = NA,"precomputed_ci_high" = NA,"adjusted_age" = NA))
#     }
#     
#     ct <- content(tt)
#     # Parse the response
#     data <- as.data.frame( str_split(ct, "\r\n"), col.names = c("V1")) %>% 
#       dplyr::slice_tail(n=1) %>%
#       tidyr::separate_wider_delim( cols = V1, delim = ",", 
#                                    names = c("taxon_a_id","taxon_b_id","scientific_name_a",
#                                              "scientific_name_b","all_total","precomputed_age",
#                                              "precomputed_ci_low","precomputed_ci_high","adjusted_age"))
#     return(data)
#   }, error = function(e) { 
#     message(paste("Cannot get data for taxa", tax.a, "and", tax.b))
#     message("Original error message:")
#     message(conditionMessage(e))
#     
#     return(data.frame("taxon_a_id" = tax.a,"taxon_b_id" = tax.b,"scientific_name_a" = NA,
#                       "scientific_name_b" = NA,"all_total" = NA,"precomputed_age" = NA,
#                       "precomputed_ci_low" = NA,"precomputed_ci_high" = NA,"adjusted_age" = NA))
#   }  ) 
# }

# # Save to avoid repeated API calls
# if(!file.exists( "time.tree.data.tsv")){
#   
#   # Get the NCBI taxon ids for each species and add to metadata
#   taxon.data <- lapply( METADATA$mammal$species, \(x) httr::GET( paste0("http://timetree.temple.edu/api/taxon/",curl::curl_escape(x)))  ) 
#   taxon.ids <- sapply(lapply(taxon.data, httr::content), \(x) x$taxon_id)
#   METADATA$mammal$taxon_id <- taxon.ids
#   
#   # Find the pairwise distances between each species
#   pairwise.species <- expand.grid(unique(METADATA$mammal$taxon_id), unique(METADATA$mammal$taxon_id)) %>%
#     dplyr::filter(Var1!=Var2, Var1<Var2) %>% # only call each pair once
#     dplyr::arrange(Var1, Var2)
#   
#   pairwise.times <- do.call(rbind, mapply(get.time.tree, pairwise.species$Var1, pairwise.species$Var2, SIMPLIFY = FALSE))
#   write_tsv(pairwise.times, file = "time.tree.data.tsv", col_names = T, quote = "none")
# }

##### Create species trees for ZFX and ZFY using TimeTree Newick tree #####

# Create a species list for use in bulk TimeTree website. Note that this may not 
# retrieve the full species tree - check manually. The manual output is saved
# to ./species_names.nwk
# write.table(unique(METADATA$mammal$species), file = "figure/species_names.tsv", 
#             row.names = FALSE, col.names = FALSE, quote = FALSE)


# Read the species tree downloaded from TimeTree
# Replace the Latin names with common names, and ZFX/ZFY suffix to make
# gene specific species trees
species.tree <- ape::read.tree("species_names.nwk")
species.tree$tip.label <- gsub("_", " ", species.tree$tip.label)


# Given an input tree, add clade names to the intermediate nodes. These are the
# best taxonomic names found to represent the taxa we have
set.node.clade.names <- function(species.tree){
  # Set a new node label for the common ancestral node of the given species
  # tree - the tree to update
  # new.name - the new name for a node
  # ... the tip labels defining the node to update; MRCA of given tips.
  update.node.label <- function(tree, new.name, ...){
    test.node <- ape::getMRCA(tree, c(...))
    tree$node.label[test.node-length(tree$tip.label)] <- new.name
    tree
  }
  
  # When searching TimeTree, we only want a single species - so we specified a
  # subspecies. The divergence times are correct for the species overall, so
  # we can remove the subspecies to match our species metadata
  species.tree <- replace.tip.label(species.tree, "Mus musculus domesticus", "Mus musculus")
  species.tree <- replace.tip.label(species.tree, "Homo sapiens neanderthalensis", "Homo sapiens")
  species.tree <- replace.tip.label(species.tree, "Rattus rattus complex lineage III", "Rattus rattus")
  species.tree <- replace.tip.label(species.tree, "Peromyscus maniculatus bairdii", "Peromyscus maniculatus")
  species.tree <- replace.tip.label(species.tree, "Castor fiber fiber", "Castor fiber")
  species.tree <- replace.tip.label(species.tree, "Sicista subtilis trizona", "Sicista trizona")
  species.tree <- replace.tip.label(species.tree, "Urocitellus parryii parryii", "Urocitellus parryii")
  species.tree <- replace.tip.label(species.tree, "Ictidomys tridecemlineatus arenicola", "Ictidomys tridecemlineatus")
  species.tree <- replace.tip.label(species.tree, "Pan troglodytes ellioti", "Pan troglodytes")
  species.tree <- replace.tip.label(species.tree, "Macaca mulatta vestita", "Macaca mulatta")
  species.tree <- replace.tip.label(species.tree, "Odobenus rosmarus rosmarus", "Odobenus rosmarus")
  species.tree <- replace.tip.label(species.tree, "Canis lupus lupus", "Canis lupus")
  species.tree <- replace.tip.label(species.tree, "Capra hircus cretica", "Capra hircus")
  species.tree <- replace.tip.label(species.tree, "Sus scrofa domesticus", "Sus scrofa")
  species.tree <- replace.tip.label(species.tree, "Vulpes vulpes montana", "Vulpes vulpes")
  
  # Set node names for species tree
  species.tree <- update.node.label(species.tree, "Mus-Arvicanthis", "Mus musculus", "Arvicanthis niloticus")
  species.tree <- update.node.label(species.tree, "Mus-Tokudaia", "Mus musculus", "Tokudaia osimensis")
  species.tree <- update.node.label(species.tree, "Rattus", "Rattus norvegicus", "Rattus rattus")
  species.tree <- update.node.label(species.tree, "Murinae", "Mus musculus", "Rattus rattus")
  species.tree <- update.node.label(species.tree, "Muridae", "Mus musculus", "Meriones unguiculatus")
  species.tree <- update.node.label(species.tree, "Cricetidae", "Peromyscus maniculatus", "Phodopus roborovskii")
  species.tree <- update.node.label(species.tree, "Eumuroida", "Mus musculus", "Phodopus roborovskii")
  species.tree <- update.node.label(species.tree, "Muroidea", "Mus musculus", "Castor canadensis")
  species.tree <- update.node.label(species.tree, "Castor", "Castor fiber", "Castor canadensis")
  species.tree <- update.node.label(species.tree, "Bathyergidae", "Fukomys damarensis", "Heterocephalus glaber")
  species.tree <- update.node.label(species.tree, "Muroidea-Bathyergidae", "Mus musculus", "Fukomys damarensis")
  species.tree <- update.node.label(species.tree, "Myomorpha", "Sicista trizona", "Mus musculus")
  species.tree <- update.node.label(species.tree, "Marmotini", "Marmota marmota", "Urocitellus parryii")
  species.tree <- update.node.label(species.tree, "Ictidomys-Urocitellus", "Ictidomys tridecemlineatus", "Urocitellus parryii")
  species.tree <- update.node.label(species.tree, "Sciuridae", "Marmota marmota", "Sciurus carolinensis")
  species.tree <- update.node.label(species.tree, "Rodentia", "Mus musculus", "Sciurus carolinensis")
  species.tree <- update.node.label(species.tree, "Hominini", "Pan troglodytes", "Homo sapiens")
  species.tree <- update.node.label(species.tree, "Homininae", "Gorilla gorilla", "Homo sapiens")
  species.tree <- update.node.label(species.tree, "Hominidae", "Pongo pygmaeus", "Homo sapiens")
  species.tree <- update.node.label(species.tree, "Cercopithecinae", "Macaca mulatta", "Papio anubis")
  species.tree <- update.node.label(species.tree, "Cercopithecidae", "Rhinopithecus roxellana", "Papio anubis")
  species.tree <- update.node.label(species.tree, "Catarrhini", "Homo sapiens", "Papio anubis")
  species.tree <- update.node.label(species.tree, "Simiiformes", "Callithrix jacchus", "Papio anubis")
  species.tree <- update.node.label(species.tree, "Euarchonoglires", "Mus musculus", "Papio anubis")
  species.tree <- update.node.label(species.tree, "Otarioidea", "Zalophus californianus", "Odobenus rosmarus")
  species.tree <- update.node.label(species.tree, "Otarioidea-Mustela", "Mustela erminea", "Odobenus rosmarus")
  species.tree <- update.node.label(species.tree, "Ursus", "Ursus arctos", "Ursus maritimus")
  species.tree <- update.node.label(species.tree, "Arctoidea", "Mustela erminea", "Ursus maritimus")
  species.tree <- update.node.label(species.tree, "Canidae", "Canis lupus", "Vulpes vulpes")
  species.tree <- update.node.label(species.tree, "Caniformia", "Canis lupus", "Odobenus rosmarus")
  species.tree <- update.node.label(species.tree, "Carnivora", "Canis lupus", "Felis catus")
  species.tree <- update.node.label(species.tree, "Felinae", "Lynx canadensis", "Felis catus")
  species.tree <- update.node.label(species.tree, "Ferae", "Manis pentadactyla", "Felis catus")
  species.tree <- update.node.label(species.tree, "Panperissodactyla", "Equus caballus", "Felis catus")
  species.tree <- update.node.label(species.tree, "Bovidae", "Capra hircus", "Bos taurus")
  species.tree <- update.node.label(species.tree, "Pecora", "Odocoileus virginianus", "Bos taurus")
  species.tree <- update.node.label(species.tree, "Cetacea", "Balaenoptera musculus", "Monodon monoceros")
  species.tree <- update.node.label(species.tree, "Cetruminantia", "Balaenoptera musculus", "Bos taurus")
  species.tree <- update.node.label(species.tree, "Artiodactyla", "Sus scrofa", "Bos taurus")
  species.tree <- update.node.label(species.tree, "Euungulata", "Sus scrofa", "Zalophus californianus")
  species.tree <- update.node.label(species.tree, "Scrotifera", "Phyllostomus discolor", "Bos taurus")
  species.tree <- update.node.label(species.tree, "Boreoeutheria", "Mus musculus", "Bos taurus")
  species.tree <- update.node.label(species.tree, "Atlantogenata", "Choloepus didactylus", "Loxodonta africana")
  species.tree <- update.node.label(species.tree, "Eutheria", "Mus musculus", "Loxodonta africana")
  species.tree <- update.node.label(species.tree, "Marsupialia", "Monodelphis domestica", "Phascolarctos cinereus")
  species.tree <- update.node.label(species.tree, "Theria", "Mus musculus", "Phascolarctos cinereus")
  species.tree <- update.node.label(species.tree, "Monotremata", "Ornithorhynchus anatinus", "Tachyglossus aculeatus")
  species.tree <- update.node.label(species.tree, "Mammalia", "Mus musculus", "Tachyglossus aculeatus")
  species.tree
}

species.tree <- set.node.clade.names(species.tree)
# Write out a tree that has the brance lengths as divergence ages
ape::write.tree(species.tree, "aln/node.labeled.species.tree.nwk")

# Now remove branch lengths - we just want to keep the topology
species.tree$edge.length <- NULL # remove times

# Make the species tree for ZFX evolutionary rate analysis
zfx.phylogeny <- species.tree
zfx.phylogeny$tip.label <- sapply(zfx.phylogeny$tip.label, \(x) unique(METADATA$mammal[METADATA$mammal$species==x & (METADATA$mammal$group=="ZFX" | METADATA$mammal$group=="Outgroup"),]$common.name), simplify = TRUE)
zfx.phylogeny$tip.label <- gsub(" ", "_", zfx.phylogeny$tip.label)
ape::write.tree(zfx.phylogeny, "aln/zfx_only/zfx.nt.species.nwk")

# For ZFY, we need to account for the two copies in mouse and Nile Rat. Create
# two tips for each species
zfy.phylogeny <- species.tree
mus.node <- which(zfy.phylogeny$tip.label=="Mus musculus")
zfy.phylogeny <- phytools::bind.tip(zfy.phylogeny, "Mus musculus", where=mus.node)
arvicanthis.node <- which(zfy.phylogeny$tip.label=="Arvicanthis niloticus")
zfy.phylogeny <- phytools::bind.tip(zfy.phylogeny, "Arvicanthis niloticus", where=arvicanthis.node)

# Replace node numbers for the newly added sequences
zfy.phylogeny <- update.node.label(zfy.phylogeny, "Mus", "Mus musculus", "Mus musculus")
zfy.phylogeny <- update.node.label(zfy.phylogeny, "Arvicanthis", "Arvicanthis niloticus", "Arvicanthis niloticus")

# Get the ordered set of tip labels from metadata based on the tree order. 
# Search only unique species names, gets two hits for Mus+Arvicanthis, flatten the list result
zfy.phylogeny$tip.label <- unlist( lapply(unique(zfy.phylogeny$tip.label),
                                  \(x) unique(METADATA$mammal[METADATA$mammal$species==x & 
                                                                (METADATA$mammal$group=="ZFY" | 
                                                                   METADATA$mammal$group=="Outgroup"),]$common.name) ))
zfy.phylogeny$tip.label <- gsub(" ", "_", zfy.phylogeny$tip.label)
ape::write.tree(zfy.phylogeny, "aln/zfy_only/zfy.nt.species.nwk")


##### Export ZFX and ZFY alignments separately #####

# Write ZFX nt sequences to file
zfx.nt.aln <- ALIGNMENTS$nt.mammal.biostrings@unmasked[names(ALIGNMENTS$nt.mammal.biostrings@unmasked) %in% c(METADATA$mammal$common.name[METADATA$mammal$group=="ZFX"], 
                                                                                                              METADATA$mammal$common.name[METADATA$mammal$group=="Outgroup"])]
Biostrings::writeXStringSet(zfx.nt.aln,  file = "aln/zfx_only/zfx.nt.aln", format = "fasta")

# Write ZFY nt sequences to file
zfy.nt.aln <- ALIGNMENTS$nt.mammal.biostrings@unmasked[names(ALIGNMENTS$nt.mammal.biostrings@unmasked) %in% c(METADATA$mammal$common.name[METADATA$mammal$group=="ZFY"], 
                                                                                                              METADATA$mammal$common.name[METADATA$mammal$group=="Outgroup"])]
Biostrings::writeXStringSet(zfy.nt.aln,  file = "aln/zfy_only/zfy.nt.aln", format = "fasta")


# Write ZFX aa sequences to file
zfx.aa.aln <- ALIGNMENTS$aa.mammal.biostrings@unmasked[names(ALIGNMENTS$aa.mammal.biostrings@unmasked) %in% c(METADATA$mammal$common.name[METADATA$mammal$group=="ZFX"], 
                                                                                                              METADATA$mammal$common.name[METADATA$mammal$group=="Outgroup"])]
Biostrings::writeXStringSet(zfx.aa.aln,  file = "aln/zfx_only/zfx.aa.aln", format = "fasta")

# Write ZFY aa sequences to file
zfy.aa.aln <- ALIGNMENTS$aa.mammal.biostrings@unmasked[names(ALIGNMENTS$aa.mammal.biostrings@unmasked) %in% c(METADATA$mammal$common.name[METADATA$mammal$group=="ZFY"], 
                                                                                                              METADATA$mammal$common.name[METADATA$mammal$group=="Outgroup"])]
Biostrings::writeXStringSet(zfy.aa.aln,  file = "aln/zfy_only/zfy.aa.aln", format = "fasta")


##### Create separate trees for ZFX and ZFY sequences using species trees #####

flog.info("Running ancestral sequence reconstruction with species tree")

# Run the ancestral reconstructions for protein
zfx.aa.aln.treefile <- iqtree3("aln/zfx_only/zfx.aa.aln", 
           "-t aln/zfx_only/zfx.nt.species.nwk", # user tree 
           "--tree-fix", # compute with this fixed tree
           "-keep_empty_seq",
           "--ancestral")

zfy.aa.aln.treefile <- iqtree3("aln/zfy_only/zfy.aa.aln", 
           "-t aln/zfy_only/zfy.nt.species.nwk", # user tree fixed
           "--tree-fix",
           "-keep_empty_seq",
           "--ancestral")

# Run the ancestral reconstructions for nucleotides
zfx.nt.aln.treefile <- iqtree3("aln/zfx_only/zfx.nt.aln", 
                               "-nt AUTO", # number of threads
                               "-t aln/zfx_only/zfx.nt.species.nwk", # user tree guide
                               "-st CODON",
                               "--tree-fix",
                               "-keep_empty_seq",
                               "--ancestral")

zfy.nt.aln.treefile <- iqtree3("aln/zfy_only/zfy.nt.aln", 
                               "-nt AUTO", # number of threads
                               "-t aln/zfy_only/zfy.nt.species.nwk", # user tree guide
                               "-st CODON",
                               "--tree-fix",
                               "-keep_empty_seq",
                               "--ancestral")

##### Remove duplicate species nodes from the protein trees  #####
# For a ~species tree, we only need one sequence per species. Either can be dropped,
# since they give the same branching order

# Read the ML ZFX and ZFY trees 
zfx.aa.aln.tree <- ape::read.tree(zfx.aa.aln.treefile)
zfy.aa.aln.tree <- ape::read.tree(zfy.aa.aln.treefile)

# Drop the second ZFYs in mouse and rat
zfy.aa.aln.tree <- tidytree::drop.tip(zfy.aa.aln.tree, "Mouse_Zfy2") 
zfy.aa.aln.tree <- tidytree::drop.tip(zfy.aa.aln.tree, "African_Grass_Rat_ZFY2-like_1") 

# Root the trees on monotremes
zfx.aa.aln.tree <- reroot.tree(zfx.aa.aln.tree, c("Platypus_ZFX", "Autralian_echidna_ZFX"), position = 0.015)
zfy.aa.aln.tree <- reroot.tree(zfy.aa.aln.tree, c("Platypus_ZFX", "Autralian_echidna_ZFX"), position = 0.015)

# Remove gene names so tip labels are comparable
zfx.aa.aln.tree$tip.label <- str_replace(zfx.aa.aln.tree$tip.label, "_Z[F|f][X|x].*", "")
zfy.aa.aln.tree$tip.label <- str_replace(zfy.aa.aln.tree$tip.label, "(_putative)?(_|-)Z[F|f][X|x|Y|y].*", "")

##### Remove duplicate species nodes from the nucleotide trees  #####
# For a ~species tree, we only need one sequence per species. Either can be dropped,
# since they give the same branching order

# Read the ML ZFX and ZFY trees 
zfx.nt.aln.tree <- ape::read.tree(zfx.nt.aln.treefile)
zfy.nt.aln.tree <- ape::read.tree(zfy.nt.aln.treefile)

# Drop the second ZFYs in mouse and rat
zfy.nt.aln.tree <- tidytree::drop.tip(zfy.nt.aln.tree, "Mouse_Zfy2") 
zfy.nt.aln.tree <- tidytree::drop.tip(zfy.nt.aln.tree, "African_Grass_Rat_ZFY2-like_1") 

# Root the trees on monotremes
zfx.nt.aln.tree <- reroot.tree(zfx.nt.aln.tree, c("Platypus_ZFX", "Autralian_echidna_ZFX"), position = 0.015)
zfy.nt.aln.tree <- reroot.tree(zfy.nt.aln.tree, c("Platypus_ZFX", "Autralian_echidna_ZFX"), position = 0.015)

# Remove gene names so tip labels are comparable
zfx.nt.aln.tree$tip.label <- str_replace(zfx.nt.aln.tree$tip.label, "_Z[F|f][X|x].*", "")
zfy.nt.aln.tree$tip.label <- str_replace(zfy.nt.aln.tree$tip.label, "(_putative)?(_|-)Z[F|f][X|x|Y|y].*", "")

##### Plot ZFX / ZFY tree comparisons  #####

# Plot the two trees with node labels
zfx.nt.aln.tree.plot <- plot.tree(zfx.nt.aln.tree) + geom_nodelab(size=2, nudge_x = -0.003, nudge_y = 0.5, hjust=1,  node = "internal")
zfy.nt.aln.tree.plot <- plot.tree(zfy.nt.aln.tree) + geom_nodelab(size=2, nudge_x = -0.003, nudge_y = 0.5, hjust=1,  node = "internal")

save.double.width("figure/species.tree.nt.zfx.png", zfx.nt.aln.tree.plot)
save.double.width("figure/species.tree.nt.zfy.png", zfy.nt.aln.tree.plot)

zfx.aa.aln.tree.plot <- plot.tree(zfx.aa.aln.tree) + geom_nodelab(size=2, nudge_x = -0.003, nudge_y = 0.5, hjust=1,  node = "internal")
zfy.aa.aln.tree.plot <- plot.tree(zfy.aa.aln.tree) + geom_nodelab(size=2, nudge_x = -0.003, nudge_y = 0.5, hjust=1,  node = "internal")

save.double.width("figure/species.tree.aa.zfx.png", zfx.aa.aln.tree.plot)
save.double.width("figure/species.tree.aa.zfy.png", zfy.aa.aln.tree.plot)

# Run ancestral sequence reconstruction ####

##### Create ancestral protein sequence reconstructions including indels as per ancseq #####

# Find indels from alignment
convert.indels.to.binary <- function(aln.file){

  aln <- Biostrings::readAAMultipleAlignment(aln.file, format="fasta")
  # Find the indels, mark as binary character
  mat <- as.matrix(aln)
  mat <- apply(mat, 2, \(x) ifelse(x=="-"|x=="X", 1, 0))
  
  # Convert back to FASTA
  bin.aln <- matrix.aln.to.list(mat)
  
  out.file <- paste0(aln.file, ".indel.aln")
  seqinr::write.fasta(bin.aln, names(bin.aln), out.file)
  out.file
}

zfy.indels <- convert.indels.to.binary("aln/zfy_only/zfy.aa.aln")
zfx.indels <- convert.indels.to.binary("aln/zfx_only/zfx.aa.aln")

# Create ancestral indel states

# ZFY
run.iqtree(zfy.indels, "-asr",
           "-te aln/zfy_only/zfy.nt.species.nwk",
           "-st BIN", # binary data
           "-blfix", # Fix branch lengths of tree passed via -te.
           "-m JC2", # Jukes-Cantor binary model
           "-keep_empty_seq"
           )

# ZFX
run.iqtree(zfx.indels, "-asr",
           "-te aln/zfx_only/zfx.nt.species.nwk",
           "-st BIN", # binary data
           "-blfix", # Fix branch lengths of tree passed via -te.
           "-m JC2", # Jukes-Cantor binary model
           "-keep_empty_seq"
)

# Read ancestral indel states
ancestral.zfy.indels <- read.table("aln/zfy_only/zfy.aa.aln.indel.aln.state", header=TRUE)
ancestral.zfx.indels <- read.table("aln/zfx_only/zfx.aa.aln.indel.aln.state", header=TRUE)

# Read the ancestral states for the nodes
ancestral.zfy.seqs <- read.table("aln/zfy_only/zfy.aa.aln.state", header=TRUE)
ancestral.zfx.seqs <- read.table("aln/zfx_only/zfx.aa.aln.state", header=TRUE)

# Remove ancestral sites marked as indels

ancestral.zfy.seqs <- merge(ancestral.zfy.seqs, ancestral.zfy.indels, by = c("Node", "Site"), all.x = TRUE) %>%
  dplyr::mutate(State.x = ifelse(State.y == 0, State.x, "-"))
ancestral.zfx.seqs <- merge(ancestral.zfx.seqs, ancestral.zfx.indels, by = c("Node", "Site"), all.x = TRUE) %>%
  dplyr::mutate(State.x = ifelse(State.y == 0, State.x, "-"))

write.table(ancestral.zfy.seqs, "aln/zfy_only/zfy.indel.filtered.state")
write.table(ancestral.zfx.seqs, "aln/zfx_only/zfx.indel.filtered.state")

##### Export ancestral protein ZFX/Y reconstructions for each node in the species tree #####

get.node.sequence <- function(node.name, ancestral.seq.table, type){
  ancestral.seq.table %>%
    dplyr::filter(Node==node.name) %>%
    dplyr::arrange(Site) %>%
    dplyr::select(State.x) %>%
    dplyr::summarise(Seq =  paste0(">", type, "_", node.name, "\n", paste(State.x, collapse = "")))
}

# 
# # Get the ancestral sequences for these node pairs
anc.zfx <- sapply(species.tree$node.label[-1], # skip Mammalia
                                       get.node.sequence,
                                       ancestral.seq.table=ancestral.zfx.seqs, type="ZFX")
anc.zfy <- sapply(species.tree$node.label[-1], # skip Mammalia
                                       get.node.sequence,
                                       ancestral.seq.table=ancestral.zfy.seqs, type="ZFY")


# Write the node sequences to fasta
anc.node.seqs <- paste0(c(anc.zfx, anc.zfy, "\n"), collapse = "\n")
write_file(anc.node.seqs, "aln/ancestral.zfx.zfy.nodes.fa")

# Combine with existing ZFX/Y sequence file
ape::write.dna(ALIGNMENTS$nt.mammal.ape, "aln/ancestral.zfx.zfy.nodes.fa", format="fasta", 
               append = TRUE, colsep = "", nbcol=-1)

#### Write geneconv configuration file ####

# Put Zfx and Zfy for each ancestral node in a group string
ancestral.node.string <- paste( paste0("-group ", species.tree$node.label[-1], " ZFX_", species.tree$node.label[-1], " ZFY_", species.tree$node.label[-1]), collapse = "\n")

# Now do the same for the species sequences
split.gene.names <- METADATA$mammal %>%
  # Since we're about to split on 'Z', remove secondary instances of the string
  # keeping whatever - or _ was in the original name
  dplyr::mutate(common.name = str_replace(common.name, "(?i)putative-Zfy", "putative-Y"),
                common.name = str_replace(common.name, "(?i)putative_Zfy", "putative_Y")) %>%
  separate_wider_delim(common.name, 
                       delim= "Z", names = c("Species", "Gene"), too_few = "debug", too_many = "debug") %>%
  dplyr::mutate(Species = str_replace(Species, "_$", ""),
                Gene = paste0("Z", Gene)) %>%
  # Repair gene names following the split earlier
  dplyr::mutate( Gene = str_replace(Gene, fixed("Zfx-like_putative_Y"), "Zfx-like_putative_Zfy"),
                 Gene = str_replace(Gene, fixed("ZFX-like_putative_Y"), "ZFX-like_putative_ZFY"),
                 Gene = str_replace(Gene, fixed("Zfx-like_putative-Y"), "Zfx-like_putative-Zfy"),
                 Gene = str_replace(Gene, fixed("ZFX-like_putative-Y"), "ZFX-like_putative-ZFY"),
                 Seq = paste0(Species, "_", Gene)) %>%
  dplyr::arrange(Species, Gene) %>%
  dplyr::group_by(Species) %>%
  dplyr::reframe(GroupString =  paste("-group", Species, paste(Seq, collapse = " "))) %>%
  dplyr::distinct()


species.string <- paste(split.gene.names$GroupString, collapse = "\n")

# Make the geneconv control file
# e.g 
#GCONV_CONFIG
# -Startseed=123   -MaxSimGlobalPval=0.05
# -group GRPI   S1  S2
# -group GRPII  H1 C1 I2
# -group GRPII  O1  O2
# -group GRPIII G1 G2 R1 R2 
anc.gene.conv.control <- paste0("#GCONV_CONFIG\n",
                                "-Startseed=123   -MaxSimGlobalPval=0.05\n",
                                species.string, "\n", ancestral.node.string, "\n")

write_file(anc.gene.conv.control, "aln/anc.zfx.zfy.geneconv.cfg")

#### Analyse final intron ####

##### Read final intron sequences ######
flog.info("Processing final intron sequences")
# Read all unaligned sequence files with .fa extension
zfy.files <- list.files(path = "fasta/final.intron.zfy", pattern = "*.fa$", 
                        include.dirs = T, full.names = T)

# Combine to single FASTA file
zfy.read  <- lapply(zfy.files, ape::read.FASTA)
# # Remove existing names from sequences
zfy.read <- do.call(c, lapply(zfy.read,\(x)x))

# Reduce to simple names
names(zfy.read) <- gsub(" ", "_", str_extract(names(zfy.read), "\\[(.*)\\]", group = 1))
ape::write.FASTA(zfy.read, file = FILES$final.intron.zfy.nt.fas)

# Read all unaligned sequence files with .fa extension
zfx.files <- list.files(path = "fasta/final.intron.zfx", pattern = "*.fa$", 
                        include.dirs = T, full.names = T)

# Combine to single FASTA file
zfx.read  <- lapply(zfx.files, ape::read.FASTA)
zfx.read <- do.call(c, lapply(zfx.read,\(x)x))

# Reduce to simple names
names(zfx.read) <- gsub(" ", "_", str_extract(names(zfx.read), "\\[(.*)\\]", group = 1))
ape::write.FASTA(zfx.read, file = FILES$final.intron.zfx.nt.fas)

# Add to a single combined file for checking overall alignment
zf.all <- c(zfx.read, zfy.read)
ape::write.FASTA(zf.all, file = FILES$final.intron.nt.fas)

##### Write final intron metadata to supplement #####

list.files(path = c("fasta/final.intron.zfx","fasta/final.intron.zfy" ), 
           pattern = "*.fa$", include.dirs = T, full.names = T) %>%
  lapply(., read.fasta) %>%
  read.metadata(.) %>%
  dplyr::mutate(Species_common_name = str_replace(common.name, "_Z[F|f][X|x].*", ""),
                Species_common_name = str_replace(Species_common_name, "(_putative)?(_|-)Z[F|f][X|x|Y|y].*", "")) %>%
  dplyr::rename(Accession = accession, Species = species, Group = group,
                Name_in_figures = common.name, Description = original.name  ) %>%
  dplyr::distinct() %>%
  dplyr::select(Accession, Species, Group, Name_in_figures, Description ) %>%
  dplyr::arrange(Group, Species) %>%
  create.xlsx(., "figure/accessions.final.intron.supplement.xlsx")

##### Remove final intron repeats via RepeatMasker #####

flog.info("Running RepeatMasker")
# Repeats and low complexity regions make the alignments harder. Remove as much
# as possible before we align
system2("RepeatMasker", paste("-s -species mammals", 
                              "-dir aln/final.intron.zfy/zfy.masked", 
                              "-libdir /usr/local/RepeatMasker/Libraries/ ", 
                              FILES$final.intron.zfy.nt.fas))
# Remove masked repeats and blank lines
system2("sed", paste("'s/NN\\+//g' aln/final.intron.zfy/zfy.masked/final.intron.zfy.nt.fas.masked | sed -e '/^$/d' > aln/final.intron.zfy/final.intron.zfy.nt.trim.fas"))

system2("RepeatMasker", paste("-s -species mammals", 
                              "-dir aln/final.intron.zfx/zfx.masked", 
                              "-libdir /usr/local/RepeatMasker/Libraries/ ", 
                              FILES$final.intron.zfx.nt.fas))
system2("sed", paste("'s/NN\\+//g' aln/final.intron.zfx/zfx.masked/final.intron.zfx.nt.fas.masked | sed -e '/^$/d' > aln/final.intron.zfx/final.intron.zfx.nt.trim.fas"))


# Create a single combined ZFX/Y file for overall alignment
zf.all <- c(zfx.read, zfy.read)
ape::write.FASTA(zf.all, file = FILES$final.intron.nt.fas)

zfy.trim <- ape::read.FASTA("aln/final.intron.zfy/final.intron.zfy.nt.trim.fas")
zfx.trim <- ape::read.FASTA("aln/final.intron.zfx/final.intron.zfx.nt.trim.fas")
zfx.trim$Platypus_ZFX <- NULL # remove duplicate outgroups before combining
zfx.trim$Koala_ZFX <- NULL
zfx.trim$Opossum_ZFX <- NULL
zfx.trim$Australian_echidna_ZFX <- NULL

zf.trim  <- c(zfx.trim, zfy.trim)
ape::write.FASTA(zf.trim, file = "aln/final.intron/final.intron.nt.trim.fas")

##### Align final intron sequences ######

# Use MUSCLE to align  - non coding
flog.info("Aligning final inton sequences")
muscle(fa.file = FILES$final.intron.zfy.nt.fas, out.dir = "aln/final.intron.zfy")
muscle(fa.file = FILES$final.intron.zfx.nt.fas, out.dir = "aln/final.intron.zfx")
muscle(fa.file = FILES$final.intron.nt.fas,     out.dir = "aln/final.intron")

##### Run divvier to improve high-confidence homologies in final intron alignments #####

final.intron.zfy.nt.divvy.aln <- divvier(FILES$final.intron.zfy.nt.aln, "-mincol 2")
final.intron.zfx.nt.divvy.aln <- divvier(FILES$final.intron.zfx.nt.aln, "-mincol 2")
final.intron.nt.divvy.aln <- divvier(FILES$final.intron.nt.aln, "-mincol 2")

##### Make ML tree based on final intron raw alignments ######

flog.info( "Creating final intron ML trees using raw alignments")

# Make ZFY tree without species phylogeny
final.intron.zfy.nt.aln.treefile <- iqtree3("aln/final.intron.zfy/final.intron.zfy.nt.filt.aln", 
                                            "--ufboot 1000",
                                            "--alrt 1000",
                                            "-keep-ident"
) 

# Make ZFX tree without species phylogeny
final.intron.zfx.nt.aln.treefile <- iqtree3("aln/final.intron.zfx/final.intron.zfx.nt.filt.aln", 
                                            "--ufboot 1000",
                                            "--alrt 1000",
                                            "-keep-ident"
)

final.intron.nt.aln.treefile <- iqtree3("aln/final.intron/final.intron.nt.filt.aln", 
                                        "--ufboot 1000",
                                        "--alrt 1000",
                                        "-keep-ident"
) 

##### Make ML tree based on final intron divvied alignments #####
flog.info( "Creating divvied alignment trees")

# ZFY
final.intron.zfy.nt.divvy.aln.treefile <- iqtree3(final.intron.zfy.nt.divvy.aln,
                                                  "--ufboot 1000",
                                                  "--alrt 1000",
                                                     "-keep-ident"
)

# ZFX
final.intron.zfx.nt.divvy.aln.treefile <- iqtree3(final.intron.zfx.nt.divvy.aln,
                                                  "--ufboot 1000",
                                                  "--alrt 1000",
                                                     "-keep-ident"
)

# ZFX/Y
final.intron.zfx.nt.divvy.aln.treefile <- iqtree3(final.intron.nt.divvy.aln,
                                                  "--ufboot 1000",
                                                  "--alrt 1000",
                                                  "-keep-ident"
)

#### Run site-specific selection testing

##### Prepare codeml site model to check for site-specific selection #####

flog.info("Creating CODEML site model control files")
# Adapted from Beginner's Guide on the Use of PAML to Detect Positive Selection
# https://academic.oup.com/mbe/article/40/4/msad041/7140562 for details

# Two files need to be uploaded to the cluster for running codeml:
# - alignment
# - tree file (unrooted)

# The treefile created earlier needs node names and branch lengths removing.
# Set node names to the empty string, and set branch lengths to 1
labelled.tree <- ape::read.tree(paste0(FILES$mammal.nt.aln, ".treefile"))
labelled.tree$node.label <- rep("", length(labelled.tree$node.label))
labelled.tree$edge.length <- rep(1, length(labelled.tree$edge.length))
ape::write.tree(labelled.tree, file = "paml/site-specific/zfxy.nt.aln.paml.treefile")

# We now read the tree as a raw string to remove the branch lengths entirely,
# separate the labels from taxon names and resave
labelled.tree <- readr::read_file("paml/site-specific/zfxy.nt.aln.paml.treefile")
labelled.tree <- gsub(":1", "", labelled.tree)
readr::write_file(labelled.tree, "paml/site-specific/zfxy.nt.aln.paml.treefile")

# This control file tests site models With heterogeneous ω Across Sites
paml.site.file <- paste0("seqfile   = ../../", FILES$mammal.nt.aln, " * alignment file\n",
                         "treefile  = zfxy.nt.aln.paml.treefile * tree in Newick format without nodes\n", # 
                         "outfile   = site.specific.paml.out.txt\n",
                         "\n",
                         "noisy     = 3 * on screen logging\n",
                         "verbose   = 1 * detailed output in file\n",
                         "\n",
                         "seqtype   = 1 * codon data\n",
                         "ndata     = 1 * one gene alignment\n",
                         "icode     = 0 * universal genetic code\n",
                         "cleandata = 0 * keep sites with ambiguity data\n",
                         "\n",
                         "model     = 0 * ω consistent across branches\n",
                         "NSsites   = 0 1 2 7 8 * ω variation across sites\n",
                         "CodonFreq = 7 * use mutation selection model\n",
                         "estFreq   = 0 * use observed frequencies to calc fitness/freq pairs\n",
                         "clock     = 0 * assume no clock\n",
                         "fix_omega = 0 * enables option to estimate omega\n",
                         "omega     = 0.5 * initial omega value\n")
write_file(paml.site.file, "paml/site-specific/zfy.site-specific.paml.ctl")

##### Prepare codeml branch-site model to look for selection specifically in Eumuroida #####

flog.info( "Creating CODEML branch-site model control files")
# To look at the rodent clade, we need a rooted tree
nt.aln.tree <- ape::read.tree(FILES$mammal.nt.aln.treefile)
# Root the tree on platypus and resave
# The root is arbitrarily placed in the platypus branch to fit neatly
nt.aln.tree <- reroot.tree(nt.aln.tree, c("Platypus_ZFX", "Australian_echidna_ZFX"), position = 0.015)
ape::write.tree(nt.aln.tree, file = paste0(FILES$mammal.nt.aln, ".rooted.treefile"))

# Find the nodes that are ZFY vs ZFX and add to tree
mammal.gene.groups <- split(METADATA$mammal$common.name, METADATA$mammal$group)
nt.aln.tree <- tidytree::groupOTU(nt.aln.tree, mammal.gene.groups, group_name = "group")



# Label the given node and its children and save to the given files
# Creates null model and test model directories
write.paml.fg.tree <- function(fg.node, dir.base){
  filesstrings::create_dir(dir.base)
  filesstrings::create_dir(paste0(dir.base, "-null"))
  # Remove existing node labels, label the nodes and tips of the tree with #1
  # for foreground branches
  labelled.tree <- nt.aln.tree
  labelled.tree$node.label <- rep("", length(labelled.tree$node.label))
  labelled.tree$edge.length <- rep(1, length(labelled.tree$edge.length))
  labelled.tree <- treeio::label_branch_paml(labelled.tree, fg.node, "#1")
  
  tree.file <- paste0(dir.base, "/tree.treefile")
  tree.file.null <- paste0(dir.base, "-null/tree.treefile")
  fg.tree.file <- paste0(dir.base, "/tree.fg.treefile")
  fg.tree.file.null <- paste0(dir.base, "-null/tree.fg.treefile")
  control.file <- paste0(dir.base, "/paml.ctl")
  control.file.null <- paste0(dir.base, "-null/paml.ctl")
  
  ape::write.tree(labelled.tree, file = tree.file)
  ape::write.tree(labelled.tree, file = tree.file.null)
  
  # Then remove the branch lengths, separate the labels from taxon names and resave
  newick.test <- read_file(tree.file)
  newick.test <- gsub(":1", "", newick.test) # branch lengths we set to 1
  newick.test <- gsub("_#1", " #1", newick.test) # fg labels
  write_file(newick.test, fg.tree.file)
  write_file(newick.test, fg.tree.file.null)
  
  # Create control files for the test and null codeml
  # This control file tests site models With heterogeneous ω across Sites
  control.file.data <- paste0("seqfile   = ../../", FILES$mammal.nt.aln, " * alignment file\n",
                              "treefile  = tree.fg.treefile * tree in Newick format without nodes\n", # 
                              "outfile   = paml.out.txt\n",
                              "\n",
                              "noisy     = 3 * on screen logging\n",
                              "verbose   = 1 * detailed output in file\n",
                              "\n",
                              "seqtype   = 1 * codon data\n",
                              "ndata     = 1 * one gene alignment\n",
                              "icode     = 0 * universal genetic code\n",
                              "cleandata = 0 * keep sites with ambiguity data\n",
                              "\n",
                              "model     = 2 * 2 ω values across branches\n",
                              "NSsites   = 2 * Model M2a\n",
                              "CodonFreq = 7 * use mutation selection model\n",
                              "estFreq   = 0 * use observed frequencies to calc fitness/freq pairs\n",
                              "clock     = 0 * assume no clock\n",
                              "fix_omega = 0 * enables option to estimate omega\n",
                              "omega     = 0.5 * initial omega value\n")
  write_file(control.file.data, control.file)
  
  # Prepare codeml branch-site null model to look for selection specifically in Muroidea
  # This control file tests null branch site model With fixed ω across sites
  control.file.data.null <- paste0("seqfile   = ../../", FILES$mammal.nt.aln, " * alignment file\n",
                                   "treefile  = tree.fg.treefile * tree in Newick format without nodes\n", # 
                                   "outfile   = paml.out.txt\n",
                                   "\n",
                                   "noisy     = 3 * on screen logging\n",
                                   "verbose   = 1 * detailed output in file\n",
                                   "\n",
                                   "seqtype   = 1 * codon data\n",
                                   "ndata     = 1 * one gene alignment\n",
                                   "icode     = 0 * universal genetic code\n",
                                   "cleandata = 0 * keep sites with ambiguity data\n",
                                   "\n",
                                   "model     = 2 * 2 ω values across branches\n",
                                   "NSsites   = 2 * Model M2a\n",
                                   "CodonFreq = 7 * use mutation selection model\n",
                                   "estFreq   = 0 * use observed frequencies to calc fitness/freq pairs\n",
                                   "clock     = 0 * assume no clock\n",
                                   "fix_omega = 1 * The value of ω2 for foreground branches will be fixed\n",
                                   "omega     = 1 * The fixed value will be ω2 = 1\n")
  write_file(control.file.data.null, control.file.null)
  
}

rodentia.node <- ape::getMRCA(nt.aln.tree, c("Mouse_Zfy2", "Gray_squirrel_Zfy"))
write.paml.fg.tree(rodentia.node, 
                   "paml/branch-site-rodentia")

# Find the MRCA of the rodents with rapid ZFY evolution
eumuroida.node <- ape::getMRCA(nt.aln.tree, c("Mouse_Zfy2", "Desert_hamster_Zfx-like_putative-Zfy"))
# Create labelled tree for rodent node
write.paml.fg.tree(eumuroida.node, 
                   "paml/branch-site-eumuroida")

flog.info("Creating CODEML control script")
# Add a script to submit these jobs to the cluster
# Run the commands manually - this takes a long time to run, so only invoke when needed
paml.shell.script <- paste0("#!/bin/bash\n\n",
                            "# qsubme is an alias to submit the job to the cluster\n",
                            "shopt -s expand_aliases\n",
                            "source ~/.bashrc\n\n",
                            
                            "cd paml/site-specific\n",
                            "# codeml zfy.site-specific.paml.ctl\n",
                            "qsubme codeml zfy.site-specific.paml.ctl\n\n",

                            "cd ../branch-site-eumuroida\n",
                            "qsubme codeml paml.ctl\n",
                            "cd ../branch-site-eumuroida-null\n",
                            "qsubme codeml paml.ctl\n"
)
write_file(paml.shell.script, "run_paml.sh")

##### Run HyPhy RELAX to test for relaxed selection and MEME for diversifying selection #####

flog.info( "Creating HyPhy RELAX and MEME control files")
# Create and save a tree in HyPhy format. Set test branches to the given node, all others
# as reference. 
create.mammal.hyphy.relax.tree.file <- function(fg.node, node.name){
  # Newick tree tips and nodes need to be tagged with {Test} and {Reference}
  # Set all branches and nodes to reference
  hyphy.tree <- ape::read.tree(FILES$mammal.nt.aln.treefile)
  
  # Root the tree on platypus
  # The root is arbitrarily placed in the platypus branch to fit neatly
  hyphy.tree <- reroot.tree(hyphy.tree, c("Platypus_ZFX", "Australian_echidna_ZFX"), position = 0.015)
  
  # Find the nodes that are ZFY vs ZFX and add to tree
  mammal.gene.groups <- split(METADATA$mammal$common.name, METADATA$mammal$group)
  hyphy.tree <- tidytree::groupOTU(hyphy.tree, mammal.gene.groups, group_name = "group")
  
  hyphy.tree$node.label <- rep("", length(hyphy.tree$node.label)) # remove all node names
  hyphy.tree$node.label <- paste0(hyphy.tree$node.label, "{Reference}") # everything is reference
  hyphy.tree$tip.label <- paste0(hyphy.tree$tip.label, "{Reference}") # everything is reference
  hyphy.tree <- treeio::label_branch_paml(hyphy.tree, fg.node, "{Test}") # now rodents are test
  hyphy.tree$node.label <- gsub("\\{Reference\\} \\{Test\\}", "{Test}", hyphy.tree$node.label) # remove reference from anything in test
  hyphy.tree$tip.label <- gsub("\\{Reference\\} \\{Test\\}", "{Test}", hyphy.tree$tip.label) # remove reference from anything in test
  
  tree.file <- paste0("aln/hyphy/mammal.", node.name, ".hyphy.relax.treefile")
  
  ape::write.tree(hyphy.tree, file = tree.file)
}

create.combined.hyphy.relax.tree.file <- function(fg.node, node.name){
  # Newick tree tips and nodes need to be tagged with {Test} and {Reference}
  # Set all branches and nodes to reference
  hyphy.tree <- ape::read.tree(FILES$combined.nt.aln.treefile)
  
  # Root on Xenopus
  xenopus.node <- ape::getMRCA(hyphy.tree, c("Xenopus_ZFX.S","Xenopus_ZFX.L"))
  hyphy.tree <- phytools::reroot(hyphy.tree, xenopus.node, position = 0.01)
  
  # Find the nodes that are ZFY vs ZFX and add to tree
  gene.groups <- split(METADATA$combined$common.name, METADATA$combined$group)
  hyphy.tree <- tidytree::groupOTU(hyphy.tree, gene.groups, group_name = "group")
  
  hyphy.tree$node.label <- rep("", length(hyphy.tree$node.label)) # remove all node names
  hyphy.tree$node.label <- paste0(hyphy.tree$node.label, "{Reference}") # everything is reference
  hyphy.tree$tip.label <- paste0(hyphy.tree$tip.label, "{Reference}") # everything is reference
  hyphy.tree <- treeio::label_branch_paml(hyphy.tree, fg.node, "{Test}") # now rodents are test
  hyphy.tree$node.label <- gsub("\\{Reference\\} \\{Test\\}", "{Test}", hyphy.tree$node.label) # remove reference from anything in test
  hyphy.tree$tip.label <- gsub("\\{Reference\\} \\{Test\\}", "{Test}", hyphy.tree$tip.label) # remove reference from anything in test
  
  tree.file <- paste0("aln/hyphy/combined.", node.name, ".hyphy.relax.treefile")
  
  ape::write.tree(hyphy.tree, file = tree.file)
}

# MEME cannot handle either / or . in node names. Replace both
create.mammal.hyphy.meme.tree.file <- function(fg.node, node.name){
  hyphy.tree <- ape::read.tree(FILES$mammal.nt.aln.treefile)
  
  # Root the tree on platypus
  # The root is arbitrarily placed in the platypus branch to fit neatly
  hyphy.tree <- reroot.tree(hyphy.tree, c("Platypus_ZFX", "Australian_echidna_ZFX"), position = 0.015)
  
  # Find the nodes that are ZFY vs ZFX and add to tree
  mammal.gene.groups <- split(METADATA$mammal$common.name, METADATA$mammal$group)
  hyphy.tree <- tidytree::groupOTU(hyphy.tree, mammal.gene.groups, group_name = "group")
  
  hyphy.tree$node.label <- gsub("\\.", "_", hyphy.tree$node.label)
  hyphy.tree$node.label <- gsub("/", "_", hyphy.tree$node.label)
  
  hyphy.tree$node.label <- paste0(hyphy.tree$node.label, "{Reference}") # everything is reference
  hyphy.tree$tip.label <- paste0(hyphy.tree$tip.label, "{Reference}") # everything is reference
  hyphy.tree <- treeio::label_branch_paml(hyphy.tree, fg.node, "{Test}") # now rodents are test
  hyphy.tree$node.label <- gsub("\\{Reference\\} \\{Test\\}", "{Test}", hyphy.tree$node.label) # remove reference from anything in test
  hyphy.tree$tip.label <- gsub("\\{Reference\\} \\{Test\\}", "{Test}", hyphy.tree$tip.label) # remove reference from anything in test
  
  tree.file <- paste0("aln/hyphy/mammal.", node.name,".meme.hyphy.treefile")
  ape::write.tree(hyphy.tree, file = tree.file)
}

create.combined.hyphy.meme.tree.file <- function(fg.node, node.name){
  hyphy.tree <- ape::read.tree(FILES$combined.nt.aln.treefile)
  
  # Root on Xenopus
  hyphy.tree <- reroot.tree(hyphy.tree, c("Xenopus_ZFX.S","Xenopus_ZFX.L"), position = 0.01)
  
  # Find the nodes that are ZFY vs ZFX and add to tree
  gene.groups <- split(METADATA$combined$common.name, METADATA$combined$group)
  hyphy.tree <- tidytree::groupOTU(hyphy.tree, gene.groups, group_name = "group")
  
  hyphy.tree$node.label <- gsub("\\.", "_", hyphy.tree$node.label)
  hyphy.tree$node.label <- gsub("/", "_", hyphy.tree$node.label)
  
  hyphy.tree$node.label <- paste0(hyphy.tree$node.label, "{Reference}") # everything is reference
  hyphy.tree$tip.label <- paste0(hyphy.tree$tip.label, "{Reference}") # everything is reference
  hyphy.tree <- treeio::label_branch_paml(hyphy.tree, fg.node, "{Test}") # now rodents are test
  hyphy.tree$node.label <- gsub("\\{Reference\\} \\{Test\\}", "{Test}", hyphy.tree$node.label) # remove reference from anything in test
  hyphy.tree$tip.label <- gsub("\\{Reference\\} \\{Test\\}", "{Test}", hyphy.tree$tip.label) # remove reference from anything in test
  
  tree.file <- paste0("aln/hyphy/combined.", node.name,".meme.hyphy.treefile")
  ape::write.tree(hyphy.tree, file = tree.file)
}

# nodes <- c(eumuroida.node)
# node.names <- c("eumuroida") #, "muridae", "murinae", "rodentia",

# mapply(create.combined.hyphy.relax.tree.file, nodes, node.names)
create.mammal.hyphy.relax.tree.file(eumuroida.node, "eumuroida")
# mapply(create.combined.hyphy.meme.tree.file,  nodes, node.names)
create.mammal.hyphy.meme.tree.file(eumuroida.node, "eumuroida")

# Create Hyphy RELAX invokations for shell scripting for the given node names
# create.hyphy.relax.invokation <- function(node.name){
#   paste0(
#     "# Mammal alignment for ", node.name, "\n",
#     "hyphy relax --alignment  ", FILES$mammal.nt.aln, 
#     " --tree aln/hyphy/mammal.", node.name , ".hyphy.relax.treefile --reference 'Reference'", 
#     " --test 'Test' --output aln/hyphy/mammal.", node.name, ".relax.json\n"
#   )
# }
# 
# # Create Hyphy MEME invokations for shell scripting for the given node names
# # Use a partition model to allow three different classes of evolution:
# # Exons 1, 3-6, exon 2 and exon 7
# create.hyphy.meme.invokation <- function(node.name){
#   paste0(
#     "# Mammal partitioned alignment for ", node.name, "\n",
#     "hyphy meme --alignment  ", FILES$mammal.nt.nexus, " --tree aln/hyphy/mammal.", node.name , ".meme.hyphy.treefile --branches Test --output aln/hyphy/mammal.", node.name, ".meme.json\n",
#     "# Combined partitioned alignment for ", node.name, "\n",
#     "hyphy meme --alignment  ", FILES$combined.nt.nexus, " --tree aln/hyphy/combined.", node.name , ".meme.hyphy.treefile --branches Test --output aln/hyphy/combined.", node.name, ".meme.json\n")
# }
# 
# 

# HyPhy is installed in a conda environment (hence we can't use 'system2' to
# directly call 'hyphy'). This creates a script to activate the conda
# environment and run RELAX.
write_file(paste0("#!/bin/bash\n",
                  "source activate hyphy\n\n",
                  "# RELAX test for relaxed purifying selection in test branches\n",
                    "# Mammal alignment for eumuroida\n",
                    "hyphy relax --alignment  ", FILES$mammal.nt.aln, 
                      " --tree aln/hyphy/mammal.eumuroida.hyphy.relax.treefile --reference 'Reference'", 
                      " --test 'Test' --output aln/hyphy/mammal.eumuroida.relax.json\n\n",
                  
                  "# MEME test for positive selection at individual sites in test branches\n",
                  "hyphy meme --alignment  ", FILES$mammal.nt.nexus, 
                    " --tree aln/hyphy/mammal.eumuroida.meme.hyphy.treefile ",
                    " --branches Test",
                    " --output aln/hyphy/mammal.eumuroida.meme.json\n"
),
"run_hyphy.sh")

flog.info( "Running HyPhy RELAX and MEME")
system2("bash", "run_hyphy.sh")

#### Tar the outputs ####
system2("tar", "czf aln.tar.gz aln")
flog.info( "Done!")