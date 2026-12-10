options(scipen=999)

x_list <- read.table("/lustre/scratch/johbeam/TEs/raw_reference_list.txt")
x_info <- read.table("/lustre/scratch/johbeam/TEs/10_filtered/_assembly_info.txt", header=T)

# make all chromosome names uppercase
x_info$chr <- toupper(x_info$chr)
# keep only full chromosomes at least 500 kbp
x_info2 <- x_info[x_info$role == "assembled-molecule",]
x_info2 <- x_info2[x_info2$chr != "MT",]
x_info2 <- x_info2[x_info2$chr != "MIT",]
x_info2 <- x_info2[x_info2$chr != "NEO-PAR",]
x_info2 <- x_info2[x_info2$chr != "LG34",]
x_info2 <- x_info2[x_info2$chr != "LG35",]
x_info2 <- x_info2[x_info2$chr != "25LG1",]
x_info2 <- x_info2[x_info2$chr != "25LG2",]
x_info2 <- x_info2[x_info2$chr != "LGE22",]
x_info2 <- x_info2[x_info2$length >= 500000,]

# For some reason, the information in x_list is not correct for Baeolophus bicolor and doesn't match the actual file names in this directory. 
# We're going to change the info in x_list to match the correct file information. 
x_list <- x_list %>%
  mutate(V1 = case_when(
    V3 %in% c("Baeo_bico") ~ "GCA_055761795.1", # change it from GCA_055754725.1
    .default = V1                      # leave every other row unchanged
  )) %>%
  mutate(V2 = case_when(
    V3 %in% c("Baeo_bico") ~ "GCA_055761795.1_bBaeBic1.hap2_genomic.fna", # change it from GCA_055754725.1_bBaeBic1.hap1_genomic.fna
    .default = V2 
  ))


# There are several accessions 
# (GCA_056459205, GCA_056776775, GCA_055672795, GCA_055697235, GCA_057381115, GCA_965287015, GCA_055697325) 
# where the sex chromosomes are not labeled as Z or W but as 40 or 41. 
# This messes things up if we try to aggregate the sex chromosomes, 
# because those that are labeled 40 or 41 get labeled as autosomes but are not!

# Rename chromosomes that are 40 or 41 as Z if they are over 50mb, or as W if they are over 10mb (many W chroms are not well assembled, and thus have great variance in size)
x_info2 <- x_info2 %>%
  mutate(chr = case_when(
    chr %in% c("40", "41") & length > 50000000 ~ "Z",
    chr %in% c("40", "41") & length > 10000000 ~ "W",
    .default = chr                      # leave every other row unchanged
  ))

# We've almost fixed all the data, however according to NCBI the sex chromosome naming for Acanthisitta chloris (GCA_016904835.1) are reversed. 
# Let's fix this so that the resulting file is correct. 
x_info2 <- x_info2 %>%
  mutate(chr = case_when(
    assembly %in% c("GCA_016904835.1") & scaffold == "CM029219.1" ~ "Z",
    assembly %in% c("GCA_016904835.1") & scaffold == "CM029220.1" ~ "W",
    .default = chr                      # leave every other row unchanged
  ))

# Quick sanity check that there are no other mis-labeled chromosomes
x_info2 %>%
  select(chr, length) %>%
  ggplot(aes(x = chr, y = length))+
  geom_boxplot()+
  theme_classic()

# There are a couple W chromosomes that look pretty long, but those are probably just neo-sex chroms
x_info2 %>%
  select(assembly, chr, length) %>%
  filter(chr == "W" & length > 70000000) 
# the only odd one is from GCA_052056855.1 which is European Starling. The Z chrom length looks good,
# so not sure why the W is so large!

# Now we can continue with the downstream summaries with these fixed

# function to read srf files, as some are empty
read_srf <- function(file) {
	tryCatch(
		read.table(file, header=F), 
		error = function(e) {
		message("File was empty or unreadable.")
		return(c("")) # Returns NULL instead of breaking the script
		}
	)
}


species_list <- c()
chr_group_list <- c()
LINE_list <- c()
LTR_list <- c()
DNA_list <- c()
SINE_list <- c()
other_list <- c()
unknown_list <- c()
simple_list <- c()
satellite_list <- c()
tandem_repeat_list <- c()
groups_not_other <- c("LINE", "LTR", "DNA", "SINE", "Unknown", "Simple_repeat", "Satellite")
counter <- 1
for(a in 1:nrow(x_list)) {
	print(a)
	
	a_assembly <- x_list[a,1]
	a_species <- x_list[a,5]
	a_info <- x_info2[x_info2$assembly == a_assembly,]
	a_autosomes <- a_info[a_info$chr != "Z" & a_info$chr != "W",]
	a_Z <- a_info[a_info$chr == "Z",]
	a_W <- a_info[a_info$chr == "W",]

	a_rm <- read.table(paste0(x_list[a,2], ".no_dups.out"), header=T, fill=T)
	a_srf <- read_srf(paste0(x_list[a,3], ".filtered.srf.bed"))
	a_ultra <- read.table(paste0(x_list[a,3], ".filtered.ultra"), header=T, comment.char="")
	
	# keep only ultra with >= 30 quality score
	a_ultra <- a_ultra[as.numeric(sapply(strsplit(a_ultra$Score.PValue, ","), "[[", 1)) >= 30,]
	
	# find the unique classes 
	a_class <- unique(sapply(strsplit(paste0(a_rm$class.family, "/"), "/"), "[[", 1))
	
	# find elements on autosomes
	if(nrow(a_autosomes) > 0) {
		species_list[[counter]] <- a_species
		chr_group_list[[counter]] <- "Autosomes"
		scaffolds <- a_autosomes$scaffold
		chr_length <- sum(a_autosomes$length)
		# pull out rm output for this group
		rm_rep <- a_rm[a_rm$query %in% scaffolds,]
		# get the TE classes
		classes <- sapply(strsplit(paste0(rm_rep$class.family, "/"), "/"), "[[", 1)
		# get numbers for each class of interest
		a_temp <- rm_rep[classes == "LINE", ]
		LINE_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes == "LTR", ]
		LTR_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes == "DNA", ]
		DNA_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes == "SINE", ]
		SINE_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes %in% groups_not_other == FALSE, ]
		other_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes == "Unknown", ]
		unknown_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes == "Simple_repeat", ]
		simple_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes == "Satellite", ]
		satellite_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		
		if(is.null(nrow(a_srf)) == FALSE) {
			srf_rep <- a_srf[a_srf[,1] %in% scaffolds,]
			satellite_list[[counter]] <- satellite_list[[counter]] + ((sum(srf_rep[,3] - srf_rep[,2])) / chr_length)
		}
		
		if(is.null(nrow(a_ultra)) == FALSE) {
			ultra_rep <- a_ultra[a_ultra$SeqID %in% scaffolds,]
			tandem_repeat_list[[counter]] <- sum(ultra_rep$End - ultra_rep$Start) / chr_length
		}
		counter <- counter + 1
	}
	
	
	
	# find elements on Z
	if(nrow(a_Z) > 0) {
		species_list[[counter]] <- a_species
		chr_group_list[[counter]] <- "Z"
		scaffolds <- a_Z$scaffold
		chr_length <- sum(a_Z$length)
		# pull out rm output for this group
		rm_rep <- a_rm[a_rm$query %in% scaffolds,]
		# get the TE classes
		classes <- sapply(strsplit(paste0(rm_rep$class.family, "/"), "/"), "[[", 1)
		# get numbers for each class of interest
		a_temp <- rm_rep[classes == "LINE", ]
		LINE_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes == "LTR", ]
		LTR_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes == "DNA", ]
		DNA_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes == "SINE", ]
		SINE_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes %in% groups_not_other == FALSE, ]
		other_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes == "Unknown", ]
		unknown_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes == "Simple_repeat", ]
		simple_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes == "Satellite", ]
		satellite_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		
		if(is.null(nrow(a_srf)) == FALSE) {
			srf_rep <- a_srf[a_srf[,1] %in% scaffolds,]
			satellite_list[[counter]] <- satellite_list[[counter]] + ((sum(srf_rep[,3] - srf_rep[,2])) / chr_length)
		}
		
		if(is.null(nrow(a_ultra)) == FALSE) {
			ultra_rep <- a_ultra[a_ultra$SeqID %in% scaffolds,]
			tandem_repeat_list[[counter]] <- sum(ultra_rep$End - ultra_rep$Start) / chr_length
		}
		counter <- counter + 1
	}
	
	
	# find elements on W
	if(nrow(a_W) > 0) {
		species_list[[counter]] <- a_species
		chr_group_list[[counter]] <- "W"
		scaffolds <- a_W$scaffold
		chr_length <- sum(a_W$length)
		# pull out rm output for this group
		rm_rep <- a_rm[a_rm$query %in% scaffolds,]
		# get the TE classes
		classes <- sapply(strsplit(paste0(rm_rep$class.family, "/"), "/"), "[[", 1)
		# get numbers for each class of interest
		a_temp <- rm_rep[classes == "LINE", ]
		LINE_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes == "LTR", ]
		LTR_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes == "DNA", ]
		DNA_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes == "SINE", ]
		SINE_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes %in% groups_not_other == FALSE, ]
		other_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes == "Unknown", ]
		unknown_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes == "Simple_repeat", ]
		simple_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		a_temp <- rm_rep[classes == "Satellite", ]
		satellite_list[[counter]] <- sum(a_temp$q_end - a_temp$q_start + 1) / chr_length
		
		if(is.null(nrow(a_srf)) == FALSE) {
			srf_rep <- a_srf[a_srf[,1] %in% scaffolds,]
			satellite_list[[counter]] <- satellite_list[[counter]] + ((sum(srf_rep[,3] - srf_rep[,2])) / chr_length)
		}
		
		if(is.null(nrow(a_ultra)) == FALSE) {
			ultra_rep <- a_ultra[a_ultra$SeqID %in% scaffolds,]
			tandem_repeat_list[[counter]] <- sum(ultra_rep$End - ultra_rep$Start) / chr_length
		}
		counter <- counter + 1
	}	
}


species_list <- unlist(species_list)
chr_group_list <- unlist(chr_group_list)
LINE_list <- unlist(LINE_list)
LTR_list <- unlist(LTR_list)
DNA_list <- unlist(DNA_list)
SINE_list <- unlist(SINE_list)
other_list <- unlist(other_list)
unknown_list <- unlist(unknown_list)
simple_list <- unlist(simple_list)
satellite_list <- unlist(satellite_list)
tandem_repeat_list <- unlist(tandem_repeat_list)

output <- data.frame(species=as.character(species_list), chr=as.character(chr_group_list), LINE=as.numeric(LINE_list), LTR=as.numeric(LTR_list), DNA=as.numeric(DNA_list), SINE=as.numeric(SINE_list), other=as.numeric(other_list), unknown=as.numeric(unknown_list), simple_repeats=as.numeric(simple_list), Satellite=as.numeric(satellite_list), tandem_repeats=as.numeric(tandem_repeat_list))


# As a result, we now have this summary table of the repeats by chromosome type. This file is used as an input
# in the analysis script PassTEs_analysis.Rmd
write.table(output, file="_repeat_summary.txt", quote=F, sep="\t", row.names=F)







