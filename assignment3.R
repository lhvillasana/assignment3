##***************************
## Assignment 3 - Clustering
##
## Luis Humberto Villasana Avila
##
## 2026-12-09
##
##***************************

## _ Packages used ----
library(tidyverse)
conflicted::conflicts_prefer(dplyr::filter())
library(viridis)
library(Biostrings)
# + scale_color/fill_viridis_c/d()
theme_set(theme_light())

# Startup ends here



## _ PREPARING THE DATA ----
#Loading tables
df_nativa <- read.csv("../data/nativa.csv")
df_murrelli <- read.csv("../data/murrelli.csv")
df_britovi <- read.csv("../data/britovi.csv")
df_zimbabwensis <- read.csv("../data/zimbabwensis.csv")
df_sp_t6 <- read.csv("../data/sp_T6.csv")
df_papuae <- read.csv("../data/papuae.csv")
df_pseudospiralis <- read.csv("../data/pseudospiralis.csv")

# Adding a new column with the species name
df_nativa$species <- "nativa"
df_murrelli$species <- "murreli"
df_britovi$species <- "britovi"
df_zimbabwensis$species <- "zimbabwensis"
df_sp_t6$species <- "sp_t6"
df_papuae$species <- "papuae"
df_pseudospiralis$species <- "pseudospiralis"

# combining all the tables into one
all_trichinella <- rbind(df_nativa, df_murrelli, df_britovi, df_zimbabwensis, df_sp_t6, df_papuae, df_pseudospiralis)

#removing all the non-TE
non_te <- c("Simple_repeat", "Low_complexity", "Satellite", "rRNA", "snRNA", "ARTEFACT", "Unknown")

all_trichinella <- all_trichinella |> 
  filter(matching_class %notin% non_te)

# removing all the TE that are not LTR
ltr_elements <- c("LTR/Pao", "LTR/Gypsy", "LTR/Ngaro", "LTR/DIRS")

all_trichinella <- all_trichinella |> 
  filter(matching_class %in% ltr_elements)


## _ CREATING TABLES FOR CLUSTERING ----
## Because is a lot of information, only a sample is going to be used, so the information need to be preprared.

# Setting seed for replicating results
set.seed(14)

# Table with only LTR/Pao
pao <-  all_trichinella |> 
  filter(matching_class %in% "LTR/Pao")

# Table with only LTR/Gypsy
gypsy <-  all_trichinella |> 
  filter(matching_class %in% "LTR/Gypsy")

# table with only LTR/Ngaro
ngaro <-  all_trichinella |> 
  filter(matching_class %in% "LTR/Ngaro") 

#table with only LTR/DIRS
dirs <-  all_trichinella |> 
  filter(matching_class %in% "LTR/DIRS") #===> only 3, so im not going to use it.

# Obtaining sample of 50 for LTR/Pao and LTR/Gypsy

# LTR/Pao
pao_sample <- slice_sample(pao, n = 50)

# LTR/Gypsy
gypsy_sample <- slice_sample(gypsy, n = 50)

# All the LTR elements
all_trichinella_sample <- slice_sample(all_trichinella, n = 50)

# Converting the nucleotides to DNAStringSet class for LTR/Pao
pao_sample <- as.data.frame(pao_sample)
pao_sample$nucl_seq <- DNAStringSet(pao_sample$nucl_seq)
class(pao_sample$nucl_seq)

# Converting the nucleotides to DNAStringSet class for LTR/Gypsy
gypsy_sample <- as.data.frame(gypsy_sample)
gypsy_sample$nucl_seq <- DNAStringSet(gypsy_sample$nucl_seq)
class(gypsy_sample$nucl_seq)

# Converting the nucleotides to DNAStringSet class for LTR/Ngaro
ngaro <- as.data.frame(ngaro)
ngaro$nucl_seq <- DNAStringSet(ngaro$nucl_seq)
class(ngaro$nucl_seq)

# Converting the nucleotides to DNAStringSet class for all the LTR elements
all_trichinella_sample <- as.data.frame(all_trichinella_sample)
all_trichinella_sample$nucl_seq <- DNAStringSet(all_trichinella_sample$nucl_seq)
class(all_trichinella_sample$nucl_seq)

## _ OBTAINING K-MER FREQUENCIES ----
#Adding dinucleotide frequency (k-mers of length 2) for LTR/Pao
pao_sample2 <- cbind(pao_sample, as.data.frame(dinucleotideFrequency(pao_sample$nucl_seq, as.prob = TRUE)))

#Adding dinucleotide frequency (k-mers of length 2) for LTR/Gypsy
gypsy_sample2 <- cbind(gypsy_sample, as.data.frame(dinucleotideFrequency(gypsy_sample$nucl_seq, as.prob = TRUE)))

#Adding dinucleotide frequency (k-mers of length 2) for LTR/Ngaro
ngaro2 <- cbind(ngaro, as.data.frame(dinucleotideFrequency(ngaro$nucl_seq, as.prob = TRUE)))

#Adding dinucleotide frequency (k-mers of length 2) for all
all_trichinella_sample2 <- cbind(all_trichinella_sample, as.data.frame(dinucleotideFrequency(all_trichinella_sample$nucl_seq, as.prob = TRUE)))



#Adding dinucleotide frequency (k-mers of length 3) for LTR/Pao
pao_sample3 <- cbind(pao_sample, as.data.frame(trinucleotideFrequency(pao_sample$nucl_seq, as.prob = TRUE)))

#Adding dinucleotide frequency (k-mers of length 3) for LTR/Gypsy
gypsy_sample3 <- cbind(gypsy_sample, as.data.frame(trinucleotideFrequency(gypsy_sample$nucl_seq, as.prob = TRUE)))

#Adding dinucleotide frequency (k-mers of length 3) for LTR/Ngaro
ngaro3 <- cbind(ngaro, as.data.frame(trinucleotideFrequency(ngaro$nucl_seq, as.prob = TRUE)))

#Adding dinucleotide frequency (k-mers of length 3) for all LTR elements
all_trichinella_sample3 <- cbind(all_trichinella_sample, as.data.frame(trinucleotideFrequency(all_trichinella_sample$nucl_seq, as.prob = TRUE)))



## _ 2-MER CLUSTERING ----
# LTR/Pao 2-MERS
# Recalculating the distance matrix based on 2-mer frequencies only using the 2-mer columns
dist_pao2 = dist(pao_sample2[, 18:33], method = "euclidean")
# Performing hierarchical clustering using complete linkage
hier_pao2 = hclust(dist_pao2, method = "complete")
# Plotting the dendrogram labeled by species
plot(hier_pao2, labels = pao_sample2$species, cex = 0.5)
# Highlighting 2 clusters with a red border
rect.hclust(hier_pao2, k = 2, border = "red")


#LTR/Gypsy 2-MERS
# Recalculating the distance matrix based on 2-mer frequencies only using the 2-mer columns
dist_gypsy2 = dist(gypsy_sample2[, 18:33], method = "euclidean")
# Performing hierarchical clustering using complete linkage
hier_gypsy2 = hclust(dist_gypsy2, method = "complete")
# Plotting the dendrogram labeled by species
plot(hier_gypsy2, labels = gypsy_sample2$species, cex = 0.5)
# Highlighting 2 clusters with a red border
rect.hclust(hier_gypsy2, k = 2, border = "red")


#LTR/Ngaro 2-MERS
# Recalculating the distance matrix based on 2-mer frequencies only using the 2-mer columns
dist_ngaro2 = dist(ngaro2[, 18:33], method = "euclidean")
# Performing hierarchical clustering using complete linkage
hier_ngaro2 = hclust(dist_ngaro2, method = "complete")
# Plotting the dendrogram labeled by species
plot(hier_ngaro2, labels = ngaro2$species, cex = 0.5)
# Highlighting 2 clusters with a red border
rect.hclust(hier_ngaro2, k = 2, border = "red")


# all LTR elements 2-MERS
# Recalculating the distance matrix based on 2-mer frequencies only using the 2-mer columns
dist_all = dist(all_trichinella_sample2[, 18:33], method = "euclidean")
# Performing hierarchical clustering using complete linkage
hier_all = hclust(dist_all, method = "complete")
# Plotting the dendrogram labeled by species
plot(hier_all, labels = all_trichinella_sample2$species, cex = 0.5)
# Highlighting 2 clusters with a red border
rect.hclust(hier_all, k = 2, border = "red")




## _ 3-MER CLUSTERING ----
# LTR/Pao 3-MERS
# Recalculating the distance matrix based on 3-mer frequencies
dist_pao3 = dist(pao_sample3[, 18:81], method = "euclidean")
# Performing hierarchical clustering using complete linkage
hier_pao3 = hclust(dist_pao3, method = "complete")
# Plotting the dendrogram labeled by species
plot(hier_pao3, labels = pao_sample3$species, cex = 0.5)
# Highlighting 2 clusters with a red border
rect.hclust(hier_pao3, k = 2, border = "red")


# LTR/Gypsy 3-MERS
# Recalculating the distance matrix based on 3-mer frequencies
dist_gypsy3 = dist(gypsy_sample3[, 18:81], method = "euclidean")
# Performing hierarchical clustering using complete linkage
hier_gypsy3 = hclust(dist_gypsy3, method = "complete")
# Plotting the dendrogram labeled by species
plot(hier_gypsy3, labels = gypsy_sample3$species, cex = 0.5)
# Highlighting 2 clusters with a red border
rect.hclust(hier_gypsy3, k = 2, border = "red")


# LTR/Ngaro 3-MERS
# Recalculating the distance matrix based on 2-mer frequencies
dist_ngaro3 = dist(ngaro3[, 18:81], method = "euclidean")
# Performing hierarchical clustering using complete linkage
hier_ngaro3 = hclust(dist_ngaro3, method = "complete")
# Plotting the dendrogram labeled by species
plot(hier_ngaro3, labels = ngaro3$species, cex = 0.5)
# Highlighting 2 clusters with a red border
rect.hclust(hier_ngaro3, k = 2, border = "red")


# all LTR elements 3-MERS
# Recalculating the distance matrix based on 2-mer frequencies
dist_all3 = dist(all_trichinella_sample3[, 18:81], method = "euclidean")
# Performing hierarchical clustering using complete linkage
hier_all3 = hclust(dist_all3, method = "complete")
# Plotting the dendrogram labeled by species
plot(hier_all3, labels = all_trichinella_sample3$species, cex = 0.5)
# Highlighting 2 clusters with a red border
rect.hclust(hier_all3, k = 2, border = "red")

