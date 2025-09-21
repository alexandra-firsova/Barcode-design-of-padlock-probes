# load the necessary libraries
library("plyr")
library("dplyr")
library("spgs")
library("rmelting")
# set the working directory
setwd("C:/Users/Sasha/Documents/SU Wenner Gren Institute/In Situ Hybridisation/Probe design/Human probe design/Genes 2023-NE/ASCL3/")
#====================================================================================================================
# The present script uses specific Taqman probe sequences, which have been designed with IDT PrimerQuest Tool, to create padlock probes.
# During the analysis, we should set some parameters, according to the results of the melting temperature (Tm) calculations.
# The parameters to be set are fount in lines: 37, 40, 46-49, 52 (set one of the 46-49), 55, 79 (optimal length of gene specific barcode), 131, 134, 158, 187 (padlock number). The result of the pipeline is 
# a *.csv file with all the information about the padlock probe and its U-detection oligo. Considering that, we have to set some parameters, during the analysis, further automization would be problematic.
#====================================================================================================================

#Buffer sequence
A <- "TCCTCTATGATCCTCTATGA"
# Backbone-1
B1 <- "TTACTGACTGCGTCTATTTA"
# Backbone-2 for highly abundant genes
B2 <- "GACGTATATCTTGCG"

# These are the sequeces for the formation of the U-oligos
D1 <- "ATCCGTCCATGAACGT"  
# detection AF488-ACGTTCATGGACGGAT-AF488
D2 <- "CGCTCTATGCTCGAGA" 
# detection TCTCGAGCATAGAGCG-Cy3
D3 <- "CGTGGCCGCATTATAAT"  
# detection ATTATAATGCGGCCACG-TR
D4 <- "GGTACTTATACAGCATCGG" 
# detection CCGATGCTGTATAAGTACC-AF647
D5 <- "TCGTTCGCAAGGTATACA" 
# detection AF750-TGTATACCTTGCGAACGA-AF750

#=========================================
# Set the information about the targeted mRNA
# the analyzed sequence is (e.g. target <- "HES6_NM_018645.6"):
target <- "ASCL3_NM_020646.3"

# Set the gene specific barcode. It can be any irrelevant sequence or a Taqman probe of the targeted gene, that will not be used or overlap with Taq1-4
C<- "CTTTATCAGGGTACAGAAGAGACTGCAGGTAGTTAATGTAC" #463-503 PlusMinus
# analyze the characteristics of the gene specific barcode (Tm etc)
t <-melting(sequence = C, nucleic.acid.conc = 5*10^(-8), 
            hybridisation.type = "dnadna", Na.conc = 1.25*10^(-3), Mg.conc=10*10^(-3), formamide.conc=20, Tris.conc=20*10^(-3), K.conc=75*10^(-3),correction.formamide="lincorr")

# Provide the Taqman probe sequences for probe design. It is important to use proper orientation of the sequence. BLAST to transcriptome will help to check the orientation and obtain the proper sequence.
Taq1 <- "CTTCTCTTTCCCGATGCCTTATCCAAATTACAGAGGGTG"
Taq2 <- "CGATCAAGTACATTAACTACCTGCAGTCTCTTCTGTACC"
Taq3 <- "CTCTAGTCTACCTGACAAACTTCCTATCTTCCCTGATTCTG"
Taq4 <- "CAGCGACTCTCTTATCCTGGGAAATTACAGTGAACCCTG"

# Set the sequence for probe design
Taq <-Taq1

# Set the sequence for the anchor primer
B <- B1

#-------------------------------
# backbone construction 
# measure the Tm of the candidate barcode and choose the proper length for Tm ~36.2oC 
# The length of the default barcode is 23nt. If the selected barcode sequence has smaller 
# length, compensate with the buffer sequence "A".
{
barcode_Tm_list <- data.frame(matrix(nrow = (nchar(C)-10), ncol =2))
barcode_Tm_list<- setNames(barcode_Tm_list, c("length", "Tm"))
for (i in 0:(nchar(C)-11)){
 C1 <- substr(C, 1, (nchar(C)-i))
 t1 <- melting(sequence = C1, nucleic.acid.conc = 5*10^(-8), 
               hybridisation.type = "dnadna", Na.conc = 39*10^(-3), formamide.conc=20,correction.formamide="lincorr")
 barcode_Tm_list[(i+1),2] <-t1[["Results"]][["Melting temperature (C)"]]
 barcode_Tm_list[(i+1),1] <- nchar(C1)
 rm(C1, t1)
}

# select the optimal barcode length according to: 
opt <- barcode_Tm_list[barcode_Tm_list$Tm >35.7 & barcode_Tm_list$Tm <36.7,]
print(opt)}
# if no value is returned, check the "backbone_Tm_list" and
# Set optimal length "L", for Tm close to the 36.2oC  
L <- 25
# Analyze individually the selected barcode 
{t_ogsb <- melting(sequence = substr(C, 1, L), nucleic.acid.conc = 5*10^(-8), 
                  hybridisation.type = "dnadna", Na.conc = 39*10^(-3), formamide.conc=20,correction.formamide="lincorr")

# Obtain the optimal buffer sequencing length to keep the backbone length at 53nt 
A2 <- substr(A, (nchar(paste0(B,substr(C, 1, L)))-32), 20)

# BACKBONE
backbone <- paste(A2, B, substr(C, 1, L))
# Check that the backbone length is 55nt (53 plus 2 "spaces")
nchar(backbone)

#==================================================
# Design of padlock arms
arm_list <- data.frame(matrix(nrow = 20, ncol =26))
arm_list<- setNames(arm_list, c("Seq", "Tm"))
for (i in 0:9){
        a <- substr(Taq, 1, (nchar(Taq)-i))
        t1 <- melting(sequence = a, nucleic.acid.conc = 5*10^(-8), 
                      hybridisation.type = "dnadna", Na.conc = 1.25*10^(-3), Mg.conc=10*10^(-3), formamide.conc=20, Tris.conc=20*10^(-3), K.conc=75*10^(-3),correction.formamide="lincorr")
        arm_list[(2*i+1),1] <- t1[["Environment"]][["Sequence"]]
        arm_list[(2*i+1),2] <-t1[["Results"]][["Melting temperature (C)"]]
        b <- substr(Taq, (i+1), nchar(Taq))
        t2 <- melting(sequence = b, nucleic.acid.conc = 5*10^(-8), 
                      hybridisation.type = "dnadna", Na.conc = 1.25*10^(-3), Mg.conc=10*10^(-3), formamide.conc=20, Tris.conc=20*10^(-3), K.conc=75*10^(-3),correction.formamide="lincorr")
        arm_list[(2*i+2),1] <- t2[["Environment"]][["Sequence"]]
        arm_list[(2*i+2),2] <-t2[["Results"]][["Melting temperature (C)"]]
        rm(a, b, t1, t2)
}

# The script calculates the Tm values of the arms, for 6 nucleotides around the middle of the targeted sequence. 
for (i in 1:12)
for (j in 1:20){
m <- as.integer(nchar(arm_list[j,1])/2)
a5 <- substr(arm_list[j,1], 1, m+i-6)

t_a5 <- melting(sequence = a5, nucleic.acid.conc = 5*10^(-8), 
                hybridisation.type = "dnadna", Na.conc = 1.25*10^(-3), Mg.conc=10*10^(-3), formamide.conc=20, Tris.conc=20*10^(-3), K.conc=75*10^(-3),correction.formamide="lincorr")
        arm_list[j,(2*i)+1] <-t_a5[["Results"]][["Melting temperature (C)"]]
        names(arm_list)[(2*i)+1] <- paste0("5arm-nt",i)
        
a3 <- substr(arm_list[j,1], m+i-5, nchar(arm_list[j,1]))
t_a3 <- melting(sequence = a3, nucleic.acid.conc = 5*10^(-8), 
                hybridisation.type = "dnadna", Na.conc = 1.25*10^(-3), Mg.conc=10*10^(-3), formamide.conc=20, Tris.conc=20*10^(-3), K.conc=75*10^(-3),correction.formamide="lincorr")
        arm_list[j,(2*i)+2] <-t_a3[["Results"]][["Melting temperature (C)"]]
        names(arm_list)[(2*i)+2] <- paste0("3arm-nt",i)
}
rm(m, a5, a3, t_a5, t_a3, i, j)
}
# The Tm of the targeted sequence should be 60+/-3oC. 
# Set "M" between 1 and 20 based on the Tm results of the "arm_list". The average of 12 randomly selected is 60oC but we have also working probes with Tm ~55oC
M <- 3

#set the optimal cutting position in order to have equal Tm values for two branches
k <- 4

{m <- as.integer(nchar(arm_list[M,1])/2)
a5 <- substr(arm_list[M,1], 1, m+k-6)
a3 <- substr(arm_list[M,1], m+k-5, nchar(arm_list[M,1]))
c_a3 <-reverseComplement(a3, case="upper")
t_c_a3 <- melting(sequence = c_a3, nucleic.acid.conc = 5*10^(-8), 
                  hybridisation.type = "dnadna", Na.conc = 1.25*10^(-3), Mg.conc=10*10^(-3), formamide.conc=20, Tris.conc=20*10^(-3), K.conc=75*10^(-3),correction.formamide="lincorr")

c_a5 <-reverseComplement(a5, case="upper")
t_c_a5 <- melting(sequence = c_a5, nucleic.acid.conc = 5*10^(-8), 
                  hybridisation.type = "dnadna", Na.conc = 1.25*10^(-3), Mg.conc=10*10^(-3), formamide.conc=20, Tris.conc=20*10^(-3), K.conc=75*10^(-3),correction.formamide="lincorr")

#===========================================
#===========================================
padlock <- paste(c_a5, backbone, c_a3)

padlock1 <- paste0(c_a5, A2, B, substr(C, 1, L), c_a3)
padlock_info <- melting(sequence = padlock1, nucleic.acid.conc = 5*10^(-8), 
                        hybridisation.type = "dnadna", Na.conc = 1.25*10^(-3), Mg.conc=10*10^(-3), formamide.conc=20, Tris.conc=20*10^(-3), K.conc=75*10^(-3),correction.formamide="lincorr")
}
#=====================================================
# prepare a direct detection oligo, that recognises the gene specific backbone
# set the fluorophore between the [FAM], [Cy3], [TxRed], [Cy5], [AF750]
fluor <- "[Cy3]"
{direct_oligo <- paste(substr(C, 1, L), fluor)

#====================================================
#====================================================
# Creat a summary file
summary <- vector(mode = "list", length = 20)

summary[[1]] <-"mRNA target"
summary[[2]] <- target
summary[[3]] <- "targeted sequence and Tm (oC)"
summary[[4]] <- c(arm_list[M,1], arm_list[M,2])
summary[[5]] <- "Anchor Sequence"
summary[[6]] <- B
summary[[7]] <- "padlock Sequence"
summary[[8]] <- padlock
summary[[9]] <- "padlock Tm (oC)"
summary[[10]] <- padlock_info[["Results"]][["Melting temperature (C)"]]
summary[[11]] <- "Arm Tm (oC)"
summary[[12]] <- c(t_c_a3[["Results"]][["Melting temperature (C)"]], 
                   t_c_a5[["Results"]][["Melting temperature (C)"]])
summary[[13]] <- "gene specific barcode and Tm (oC)"
summary[[14]] <- c(substr(C, 1, L), t_ogsb[["Results"]][["Melting temperature (C)"]])
summary[[15]] <- "Fluorescence related sequences"
summary[[19]] <- "Direct detection oligo"
summary[[20]] <- direct_oligo
}
        
# export the summary (by default in the "documents" direcrory)
name = paste0(target, "_padlock_1_summary.csv")
capture.output(summary, file=name)


#=======================================
#default_barcode <- "GTGGAGCCAAGACTATCTTCTTT"
#default_barcode_t1 <- melting(sequence = default_barcode, nucleic.acid.conc = 5*10^(-8), 
#                              hybridisation.type = "dnadna", Na.conc = 39*10^(-3), formamide.conc=20,correction.formamide="lincorr")


#D1_tm <- melting(sequence = D1, nucleic.acid.conc = 2*10^(-8), 
#                  hybridisation.type = "dnadna", Na.conc = 39*10^(-3), formamide.conc=20,correction.formamide="lincorr")
#D2_tm <- melting(sequence = D2, nucleic.acid.conc = 2*10^(-8), 
#                   hybridisation.type = "dnadna", Na.conc = 39*10^(-3), formamide.conc=20,correction.formamide="lincorr")
#D3_tm <- melting(sequence = D3, nucleic.acid.conc = 2*10^(-8), 
#                hybridisation.type = "dnadna", Na.conc = 39*10^(-3), formamide.conc=20,correction.formamide="lincorr")
#D4_tm <- melting(sequence = D4, nucleic.acid.conc = 2*10^(-8), 
#                hybridisation.type = "dnadna", Na.conc = 39*10^(-3), formamide.conc=20,correction.formamide="lincorr")
#D5_tm <- melting(sequence = D5, nucleic.acid.conc = 2*10^(-8), 
#                 hybridisation.type = "dnadna", Na.conc = 39*10^(-3), formamide.conc=20,correction.formamide="lincorr")

