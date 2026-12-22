


###### step 5 mock commu added ######
# by Qiushi-Li, IM-CAS


#####  packages we needed.
library(tidyverse) # R4DS

library(reshape2)

# read & writexl
library(readxl)
library(writexl)

# multi session calcu
library(furrr) 
library(future)
plan(multisession)

# numeric ecology
library(vegan)
library(compositions)


# radar plot
library(ggradar)
library(gghalves)

# net plot
# library(igraph)
# library(ggraph)
# library(tidygraph)

library(ggrepel)

# merge plot
library(patchwork)


# EPICON_metadata1 %>% view()


# FRRN table
# cla tab
FRRN_cla_tab <- FRRN_taxa_FG %>% select(cla, Both_ITS_LSU) %>%
  group_by(cla) %>% summarise(rDNA_m = mean(Both_ITS_LSU))
FRRN_cla_tab %>% view()

# phy tab
FRRN_phy_tab <- FRRN_taxa_FG %>% select(phy, Both_ITS_LSU) %>%
  group_by(phy) %>% summarise(rDNA_m = mean(Both_ITS_LSU))
FRRN_phy_tab %>% view()

# GS table
GS_cla_tab <- FRRN_rlt_taxa_spl_GSGN %>% select(cla, Assembly_Length) %>%
  group_by(cla) %>% summarise(GS_m = mean(Assembly_Length)) %>% 
  mutate(GS_m = GS_m / 1000000) %>% 
  mutate(
    cla = str_sub(cla, start = 3)
  )
GS_cla_tab

# phy tab
GS_phy_tab <- FRRN_rlt_taxa_spl_GSGN %>% select(phy, Assembly_Length) %>%
  group_by(phy) %>% summarise(GS_m = mean(Assembly_Length)) %>% 
  mutate(GS_m = GS_m / 1000000)
GS_phy_tab %>% view()


GS_phy_tab %>% left_join(FRRN_phy_tab) %>% view()


######## amp vs metagenome #####
EPICON_metadata_amp_meg <- EPICON_metadata1 %>% filter(
  Methods.x == "Metagenome" & Methods.y == "Amplicon"
) %>% distinct(Sample_ID, .keep_all = T)

# EPICON_metadata_amp_meg %>% view()

# metadata G
EPICON_metadata_amp_meg <- 
  EPICON_metadata_amp_meg %>% 
  mutate(
    COMPARTMENT = str_split_i(Group, pattern = "_", 2)
  ) %>% mutate(
    TIME = str_split_i(Group, pattern = "_", 4)
  ) %>% mutate(
    Treatment = str_split_i(Group, patter = "_", 3)
  )


EPICON_metadata_amp_meg$COMPARTMENT %>% table()
EPICON_metadata_amp_meg$TIME %>% table()
EPICON_metadata_amp_meg$Treatment %>% table()



# EPICON_fungal_otutab1_1
EPICON_frDNA_anno


# amp
EPICON_amp1_meg <- EPICON_fungal_otutab1_1 %>% 
  dplyr::select(OTU_ID, all_of(EPICON_metadata_amp_meg$Sample_ID_1))

# EPICON_amp1_meg %>% dim()

# meg
EPICON_meg <- EPICON_MG_MT %>% 
  dplyr::select(Taxon, all_of(EPICON_metadata_amp_meg$ID))

EPICON_meg %>% dim()

# rename
colnames(EPICON_amp1_meg)
colnames(EPICON_meg) <- colnames(EPICON_amp1_meg)


EPICON_meg_taxa <- EPICON_meg %>% select(
  OTU_ID
) %>% separate_wider_delim(
  OTU_ID, names = c("Kingdom", "Phylum", "Class"),
  delim = ";", too_few = "debug") %>%
  select(-OTU_ID_ok, -OTU_ID_pieces, -OTU_ID_remainder) %>% 
  filter(
    Kingdom == "k__Eukaryota"
  ) %>% filter(Phylum %in% Fungi_phy)


EPICON_meg %>% select(
  OTU_ID
) %>% separate_wider_delim(
  OTU_ID, names = c("Kingdom", "Phylum", "Class"),
  delim = ";", too_few = "debug") %>%
  select(-OTU_ID_ok, -OTU_ID_pieces, -OTU_ID_remainder) %>% 
  filter(
    Kingdom == "k__Eukaryota"
  ) %>% filter(Phylum == "p__NA")


# summary
EPICON_amp1_meg_cla <- EPICON_amp1_meg %>% left_join(
  EPICON_fungi_taxa1 %>% select(ID, Subphylum, Class), by = c("OTU_ID" = "ID")) %>% 
  select(Class, all_of(EPICON_metadata_amp_meg$Sample_ID_1)) %>% 
  group_by(Class) %>% 
  summarise(across(all_of(EPICON_metadata_amp_meg$Sample_ID_1), ~ sum(.x))) %>% 
  filter(Class != "unclassified") %>% 
  filter(!is.na(Class))


# EPICON_amp1_meg_cla$Class %>% unique()

EPICON_meg_cla <- EPICON_meg %>% 
  filter(OTU_ID %in% EPICON_meg_taxa$OTU_ID) %>% 
  mutate(
    Class = str_split_i(OTU_ID, pattern = ";", 3)
  ) %>% filter(!is.na(Class)) %>% 
  mutate(
    Class = str_sub(Class, start = 4)
  ) %>% select(Class, all_of(EPICON_metadata_amp_meg$Sample_ID_1)) %>% 
  group_by(Class) %>% 
  summarise(across(all_of(EPICON_metadata_amp_meg$Sample_ID_1), ~ sum(.x)))


# RRN adj tab MEG
EPICON_amp1_meg_Class_tax <-   
  EPICON_amp1_meg %>% left_join(
    EPICON_fungi_taxa1 %>% 
      select(ID, Subphylum, Class), by = c("OTU_ID" = "ID")) %>% 
  select(Subphylum, Class) %>% 
  distinct_all() %>% drop_na()
colnames(EPICON_amp1_meg_Class_tax) <- c("Phylum", "Class")

EPICON_amp1_meg_Class_RRN_tab_ok <- 
  EPICON_amp1_meg_Class_tax %>% 
  left_join(
    FRRN_cla_tab, by = c("Class" = "cla")
  ) %>% filter(!is.na(rDNA_m)) %>% 
  left_join(
    GS_cla_tab, by = c("Class" = "cla")
  )

EPICON_amp1_meg_Class_RRN_tab_na <- 
  EPICON_amp1_meg_Class_tax %>% 
  left_join(
    FRRN_cla_tab, by = c("Class" = "cla")
  ) %>% filter(is.na(rDNA_m)) %>% select(-rDNA_m) %>% 
  left_join(
    FRRN_phy_tab, by = c("Phylum" = "phy")
  ) %>% drop_na() %>% 
  left_join(
    GS_phy_tab, by = c("Phylum" = "phy")
  )

EPICON_amp_meg_RRN_tab <- rbind(EPICON_amp1_meg_Class_RRN_tab_ok,
                                EPICON_amp1_meg_Class_RRN_tab_na)

EPICON_amp_meg_RRN_mean <- EPICON_amp_meg_RRN_tab$rDNA_m %>% mean()
EPICON_amp_meg_GS_mean <- EPICON_amp_meg_RRN_tab$GS_m %>% mean()


# wider to longer
# amp
EPICON_amp1_meg_cla
EPICON_amp1_meg_cla_l <- 
  EPICON_amp1_meg_cla %>% pivot_longer(
    names_to = "Sample_ID", values_to = "Reads_num_amp", -Class
  )


# amp adj(RRN, GS, RRNGS)
EPICON_amp1_meg_cla_l_adj <- 
  EPICON_amp1_meg_cla_l %>% left_join(
    EPICON_amp_meg_RRN_tab %>% select(Class, rDNA_m, GS_m), by = "Class") %>% 
  mutate(
    rDNA_m = if_else(is.na(rDNA_m), EPICON_amp_meg_RRN_mean, rDNA_m),
    GS_m = if_else(is.na(GS_m), EPICON_amp_meg_GS_mean, GS_m)
  ) %>% mutate(
    Reads_num_amp_adj_RRN = Reads_num_amp / rDNA_m,
    Reads_num_amp_adj_GS = Reads_num_amp * GS_m,
    Reads_num_amp_adj_RRNGS = Reads_num_amp / rDNA_m * GS_m
  ) %>% group_by(
    Sample_ID
  ) %>% mutate(
    R_p = Reads_num_amp / sum(Reads_num_amp),
    R_p_adj_RRN = Reads_num_amp_adj_RRN / sum(Reads_num_amp_adj_RRN),
    R_p_adj_GS = Reads_num_amp_adj_GS / sum(Reads_num_amp_adj_GS),
    R_p_adj_RRNGS = Reads_num_amp_adj_RRNGS / sum(Reads_num_amp_adj_RRNGS)
  ) %>% mutate(
    MERGE_index = str_c(Class, Sample_ID, sep = "_")
  )

# EPICON_amp1_meg_cla_adj <- EPICON_amp1_meg_cla_l_adj %>% 
#   select(Class, Sample_ID, Reads_num_amp_adj, Reads_num_amp_adj_GS) %>% 
#   pivot_wider(
#     names_from = Sample_ID, values_from = Reads_num_amp_adj:Reads_num_amp_adj_GS
#   )

# adj RRN
EPICON_amp1_meg_cla_adj_RRN <- EPICON_amp1_meg_cla_l_adj %>%
  select(Class, Sample_ID, Reads_num_amp_adj_RRN) %>%
  pivot_wider(
    names_from = Sample_ID, values_from = Reads_num_amp_adj_RRN
  )

# adj GS
EPICON_amp1_meg_cla_adj_GS <- EPICON_amp1_meg_cla_l_adj %>%
  select(Class, Sample_ID, Reads_num_amp_adj_GS) %>%
  pivot_wider(
    names_from = Sample_ID, values_from = Reads_num_amp_adj_GS
  )

# adj RRNGS
EPICON_amp1_meg_cla_adj_RRNGS <- EPICON_amp1_meg_cla_l_adj %>%
  select(Class, Sample_ID, Reads_num_amp_adj_RRNGS) %>%
  pivot_wider(
    names_from = Sample_ID, values_from = Reads_num_amp_adj_RRNGS
  )


#### meg
# meg
EPICON_meg_cla
EPICON_meg_cla_l <- 
  EPICON_meg_cla %>% pivot_longer(
    names_to = "Sample_ID", values_to = "Reads_num_meg", -Class
  )

# meg adj (gs)
EPICON_meg_cla_l_adj <- 
  EPICON_meg_cla_l %>% left_join(
    EPICON_amp_meg_RRN_tab %>% select(Class, GS_m), by = "Class") %>% 
  mutate(
    GS_m = if_else(is.na(GS_m), EPICON_amp_meg_GS_mean, GS_m)
  ) %>% 
  mutate(
    Reads_num_meg_adj_GS = Reads_num_meg / GS_m
  ) %>% 
  group_by(
    Sample_ID
  ) %>% 
  mutate(
    R_p_meg = Reads_num_meg / sum(Reads_num_meg),
    R_p_meg_adj_GS = Reads_num_meg_adj_GS / sum(Reads_num_meg_adj_GS)
  ) %>% mutate(
    MERGE_index = str_c(Class, Sample_ID, sep = "_")
  ) %>% ungroup()


# meg adj GS
EPICON_meg_cla_adj_GS <- EPICON_meg_cla_l_adj %>%
  select(Class, Sample_ID, Reads_num_meg_adj_GS) %>%
  pivot_wider(
    names_from = Sample_ID, values_from = Reads_num_meg_adj_GS
  )



# Glomer no-adj or adj
EPICON_amp_meg_cla_adj <- 
  EPICON_amp1_meg_cla_l_adj %>%
  filter(Class == "Glomeromycetes") %>% 
  left_join(EPICON_meg_cla_l_adj %>% 
              filter(Class == "Glomeromycetes") %>% 
              select(MERGE_index, Reads_num_meg, R_p_meg, Reads_num_meg_adj_GS, R_p_meg_adj_GS), by = "MERGE_index")



# EPICON_amp_met_cla_adj %>% filter(R_p_met > 0.5)
# percentage
p_amp_meg_non_adj <- 
  ggplot(EPICON_amp_meg_cla_adj,
         aes(R_p, R_p_meg)) +
  geom_smooth(method = "lm") +
  scale_x_continuous(limits = c(0, 1)) +
  scale_y_continuous(limits = c(0, 1)) +
  geom_point() +
  geom_abline(slope = 1)

p_amp_meg_adj_GS <- 
  ggplot(EPICON_amp_meg_cla_adj,
         aes(R_p_adj_GS, R_p_meg)) +
  geom_smooth(method = "lm") +
  scale_x_continuous(limits = c(0, 1)) +
  scale_y_continuous(limits = c(0, 1)) +
  geom_point() +
  geom_abline(slope = 1)

p_amp_meg_adj_RRN <- 
  ggplot(EPICON_amp_meg_cla_adj,
         aes(R_p_adj_RRN, R_p_meg)) +
  geom_smooth(method = "lm") +
  scale_x_continuous(limits = c(0, 1)) +
  scale_y_continuous(limits = c(0, 1)) +
  geom_point() +
  geom_abline(slope = 1)

p_amp_meg_adj_RRNGS <- 
  ggplot(EPICON_amp_meg_cla_adj,
         aes(R_p_adj_RRNGS, R_p_meg)) +
  geom_smooth(method = "lm") +
  scale_x_continuous(limits = c(0, 1)) +
  scale_y_continuous(limits = c(0, 1)) +
  geom_point() +
  geom_abline(slope = 1)


p_amp_meg_non_adj + p_amp_meg_adj_GS + p_amp_meg_adj_RRN + p_amp_meg_adj_RRNGS
# ggsave("bias_percentage_amp_met.pdf")

p_meg_meg_adj_GS <- 
  ggplot(EPICON_amp_meg_cla_adj,
         aes(R_p_meg_adj_GS, R_p_meg)) +
  geom_smooth(method = "lm") +
  scale_x_continuous(limits = c(0, 1)) +
  scale_y_continuous(limits = c(0, 1)) +
  geom_point() +
  geom_abline(slope = 1)


p_amp_RRN_meg_GS <- 
  ggplot(EPICON_amp_meg_cla_adj,
         aes(R_p_adj_RRN, R_p_meg_adj_GS)) +
  geom_smooth(method = "lm") +
  scale_x_continuous(limits = c(0, 1)) +
  scale_y_continuous(limits = c(0, 1)) +
  geom_point() +
  geom_abline(slope = 1)

p_amp_meg_adj_RRNGS + p_amp_RRN_meg_GS

# composition
EPICON_amp1_meg_cla_l_adj
EPICON_meg_cla_l


# within and all
amp1_meg_within_Class <- EPICON_amp1_meg_cla$Class[EPICON_amp1_meg_cla$Class %in% EPICON_meg_cla$Class]
all_Class <- c(EPICON_amp1_meg_cla$Class, EPICON_meg_cla$Class) %>% unique()


amp1_meg_unadj_total_arrange <- 
  EPICON_amp1_meg_cla_l_adj %>% group_by(Class) %>% 
  summarise(
    total_p_sum = sum(Reads_num_amp)
  ) %>% arrange(desc(total_p_sum))
amp1_meg_unadj_total_arrange


# check Saccharomycetes
EPICON_amp1_meg_cla_l_adj %>% 
  filter(
    Class == "Saccharomycetes"
  )



amp1_meg_unadj_within_Class <- 
  amp1_meg_unadj_total_arrange %>% filter(
    Class %in% amp1_meg_within_Class
  ) %>% select(Class) %>% pull()
# top
amp1_meg_unadj_top_Class <- amp1_meg_unadj_within_Class[1:10]


amp1_meg_adj_total_arrange <- 
  EPICON_amp1_meg_cla_l_adj %>% group_by(Class) %>% 
  summarise(
    total_p_sum = sum(Reads_num_amp_adj_GS)
  ) %>% arrange(desc(total_p_sum))
amp1_meg_adj_total_arrange

amp1_meg_adj_within_Class <- 
  amp1_meg_adj_total_arrange %>% filter(
    Class %in% amp1_meg_within_Class
  ) %>% select(Class) %>% pull()
# top
amp1_meg_adj_top_Class <- amp1_meg_adj_within_Class[1:10]


meg_total_arrange <- 
  EPICON_meg_cla_l %>% group_by(Class) %>% 
  summarise(
    total_p_sum = sum(Reads_num_meg)
  ) %>% arrange(desc(total_p_sum))
meg_total_arrange

meg_within_Class <- 
  meg_total_arrange %>% filter(
    Class %in% amp1_meg_within_Class
  ) %>% select(Class) %>% pull()
# top
meg_top_Class <- meg_within_Class[1:10]

# check Saccharomycetes
# EPICON_meg_cla_l %>% 
#   filter(
#     Class == "Saccharomycetes"
#   ) %>% left_join(
#     EPICON_metadata_amp_meg, by = c("Sample_ID" = "Sample_ID_1")
#   ) %>% view()



amp1_meg_Class_top <- c(amp1_meg_unadj_top_Class,
                        amp1_meg_adj_top_Class,
                        meg_top_Class) %>% unique()


EPICON_comp_amp_meg_part1 <- 
  EPICON_amp1_meg_cla_l_adj %>% 
  select(Class, Sample_ID, 
         Reads_num_amp, Reads_num_amp_adj_GS, Reads_num_amp_adj_RRN, Reads_num_amp_adj_RRNGS) %>% 
  mutate(
    Class1 = if_else(Class %in% amp1_meg_Class_top, Class, "Others")
  ) %>% left_join(
    EPICON_metadata_amp_meg %>% select(Sample_ID_1, COMPARTMENT, TIME, Treatment),
    by = c("Sample_ID" = "Sample_ID_1")) %>% 
  group_by(Sample_ID) %>% 
  mutate(
    per_amp = Reads_num_amp / sum(Reads_num_amp),
    per_amp_adj_GS = Reads_num_amp_adj_GS / sum(Reads_num_amp_adj_GS),
    per_amp_adj_RRN = Reads_num_amp_adj_RRN / sum(Reads_num_amp_adj_RRN),
    per_amp_adj_RRNGS = Reads_num_amp_adj_RRNGS / sum(Reads_num_amp_adj_RRNGS)
  ) %>% ungroup() %>% 
  group_by(COMPARTMENT, TIME, Treatment, Class1) %>% 
  summarise(
    p_amp_unadj_m = mean(per_amp),
    p_amp_adj_GS_m = mean(per_amp_adj_GS),
    p_amp_adj_RRN_m = mean(per_amp_adj_RRN),
    p_amp_adj_RRNGS_m = mean(per_amp_adj_RRNGS)
  ) %>% ungroup() %>% 
  pivot_longer(
    names_to = "Methods", values_to = "abd", 5:8
  )


EPICON_comp_amp_meg_part2 <- 
  EPICON_meg_cla_l_adj %>% select(Class, Sample_ID, Reads_num_meg, Reads_num_meg_adj_GS) %>% 
  mutate(
    Class1 = if_else(Class %in% amp1_meg_Class_top, Class, "Others")
  ) %>% left_join(
    EPICON_metadata_amp_meg %>% select(Sample_ID_1, COMPARTMENT, TIME, Treatment),
    by = c("Sample_ID" = "Sample_ID_1")) %>% 
  group_by(Sample_ID) %>% 
  mutate(
    per_meg = Reads_num_meg / sum(Reads_num_meg),
    per_meg_adj_GS = Reads_num_meg_adj_GS / sum(Reads_num_meg_adj_GS)
  ) %>% ungroup() %>% 
  group_by(COMPARTMENT, TIME, Treatment, Class1) %>% 
  summarise(
    per_meg_m = mean(per_meg),
    per_meg_adj_GS_m = mean(per_meg_adj_GS)
  ) %>% 
  pivot_longer(
    names_to = "Methods", values_to = "abd", 5:6
  )

# EPICON_comp_amp_met_part2 %>% filter(TIME == "TP02")


# EPICON_meg_cla_l %>% select(Class, Sample_ID, Reads_num_meg) %>% 
#   mutate(
#     Class1 = if_else(Class %in% amp1_meg_Class_top, Class, "Others")
#   ) %>% left_join(
#     EPICON_metadata_amp_meg %>% select(Sample_ID_1, TIME, Treatment),
#     by = c("Sample_ID" = "Sample_ID_1")) %>% 
#   group_by(Sample_ID) %>% 
#   mutate(
#     per_meg = Reads_num_meg / sum(Reads_num_meg)
#   ) %>% ungroup() %>% 
#   filter(
#     TIME == "TP02"
#   ) %>% 
#   filter(
#     Treatment == "Control"
#   ) %>% filter(
#     Class == "Saccharomycetes"
#   )



# merge
EPICON_comp_amp_meg <- 
  rbind(EPICON_comp_amp_meg_part1, EPICON_comp_amp_meg_part2)


EPICON_comp_amp_meg$Class1 %>% unique()

EPICON_comp_amp_meg_lev <- 
  EPICON_comp_amp_meg_part2 %>% group_by(Class1) %>% 
  summarise(
    total_abd = sum(abd)
  ) %>% arrange(desc(total_abd)) %>% select(Class1) %>% pull()
EPICON_comp_amp_meg_lev

# Class level
EPICON_comp_amp_meg_lev1 <- c(EPICON_comp_amp_meg_lev[-13], "Others")



EPICON_comp_amp_meg$Class1 <- factor(EPICON_comp_amp_meg$Class1, 
                                     levels = EPICON_comp_amp_meg_lev1)

EPICON_comp_amp_meg1 <- 
  EPICON_comp_amp_meg %>% 
  mutate(
    TIME = str_replace(TIME, pattern = "TP0", "")
  ) %>% 
  mutate(
    TIME = str_replace(TIME, pattern = "TP", "")
  )

EPICON_comp_amp_meg1$TIME %>% unique()


EPICON_comp_amp_meg1$TIME <- factor(EPICON_comp_amp_meg1$TIME,
                                    levels = c(3, 4, 8, 9, 10, 11))


my_colors_soft_meg <- c(
  "#6CA6CD",
  "#FF007F",
  "#66CDAA",
  "#EEAD0E",
  "#7EC8E3",
  "blue",
  "#B0A8D1",
  "black",
  "violet",
  "yellowgreen",
  "peachpuff",
  "pink",
  "#A9A9A9"
)

EPICON_comp_amp_meg1$Methods %>% table()

##### fig4f amp adj RRN, meg adj gs #####
fig4f_EPICON_comp_amp_meg_C1 <- 
  ggplot(EPICON_comp_amp_meg1 %>% filter(Treatment == "Control") %>% filter(COMPARTMENT == "Soil") %>% 
           filter(Methods != "p_amp_adj_GS_m" & Methods != "p_amp_adj_RRNGS_m" & Methods != "per_meg_m"), 
         aes(Methods, abd, fill = Class1)) +
  geom_col(position = "fill", width = 0.8) +
  scale_x_discrete(limits = c("p_amp_unadj_m", "per_meg_adj_GS_m", "p_amp_adj_RRN_m"),
                   labels = c("uncorrected",
                              "metagenome",
                              "rrn corrected")) +
  facet_grid(COMPARTMENT ~ as.factor(TIME)) +
  scale_fill_manual(values = my_colors_soft_meg) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.025))) +
  labs(y = "Relative abundance") +
  theme_bw() +
  theme(axis.title.x = element_blank(), 
        strip.text = element_text(size = 15,face = "bold"), 
        panel.spacing = unit(0, "lines"),
        legend.title = element_text(colour = "black", size = 8, face = "bold"),
        legend.text = element_text(colour = "black", size = 10, face = "bold.italic"),
        axis.text = element_text(size = 10, face = "bold", colour = "black"),
        axis.title = element_text(size = 15, face = "bold", colour = "black"),
        title = element_text(size = 15, face = "bold"),
        legend.position = "right",
        axis.text.x = element_text(angle = 65, vjust = 1, hjust = 1)) +
  guides(fill = guide_legend(title = "", byrow = T, ncol = 1, title.position = "left", title.hjust = 0.5))

fig4f_EPICON_comp_amp_meg_C1

fig4f_EPICON_comp_amp_meg_C2 <- 
  ggplot(EPICON_comp_amp_meg1 %>% filter(Treatment == "Control") %>% filter(COMPARTMENT == "Rhizosphere") %>% 
           filter(Methods != "p_amp_adj_GS_m" & Methods != "p_amp_adj_RRNGS_m" & Methods != "per_meg_m"), 
         aes(Methods, abd, fill = Class1)) +
  geom_col(position = "fill", width = 0.8) +
  scale_x_discrete(limits = c("p_amp_unadj_m", "per_meg_adj_GS_m", "p_amp_adj_RRN_m"),
                   labels = c("uncorrected",
                              "metagenome",
                              "rrn corrected")) +
  facet_grid(COMPARTMENT ~ as.factor(TIME)) +
  scale_fill_manual(values = my_colors_soft_meg) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.025)), position = "right") +
  labs(y = "Relative abundance") +
  theme_bw() +
  theme(axis.title.x = element_blank(), 
        strip.text = element_text(size = 15,face = "bold"), 
        panel.spacing = unit(0, "lines"),
        legend.title = element_text(colour = "black", size = 8, face = "bold"),
        legend.text = element_text(colour = "black", size = 10, face = "bold.italic"),
        axis.text = element_text(size = 10, face = "bold", colour = "black"),
        axis.title = element_text(size = 15, face = "bold", colour = "black"),
        title = element_text(size = 15, face = "bold"),
        legend.position = "right",
        axis.text.x = element_text(angle = 65, vjust = 1, hjust = 1)) +
  guides(fill = guide_legend(title = "", byrow = T, ncol = 1, title.position = "left", title.hjust = 0.5))

fig4f_EPICON_comp_amp_meg_C2


no_y <- theme(
  axis.title.y = element_blank(),
  axis.text.y  = element_blank(),
  axis.ticks.y = element_blank()
)

margin_adj <- theme(
  plot.margin = margin(t = 5.5, b = 5.5, r = 10, l = 1.5)
)

no_row_strip <- theme(strip.text.y = element_blank())


fig4f_new <- 
  (fig4f_EPICON_comp_amp_meg_C1 + margin_adj) + 
  (fig4f_EPICON_comp_amp_meg_C2 + margin_adj + no_y) +
  plot_layout(guides = "collect")


tm <- now() %>% str_split_i(pattern = " ", 1)
fig4f_new_pdf <- str_c("fig4f_new_", "EPICON_comp_amp_meg_", tm, ".pdf", sep = "")
fig4f_new_jpg <- str_c("fig4f_new_", "EPICON_comp_amp_meg_", tm, ".jpg", sep = "")

# figs were saved in 4.figs
fig_path <- "./4.figs/"

fig_fullpath_4f_new_pdf <- str_c(fig_path, fig4f_new_pdf)
fig_fullpath_4f_new_jpg <- str_c(fig_path, fig4f_new_jpg)

ggsave(fig_fullpath_4f_new_pdf, fig4f_new, width = 15.3, height = 4.46)
ggsave(fig_fullpath_4f_new_jpg, fig4f_new, width = 15.3, height = 4.46)

##### drought samples
##### figS11 amp adj RRN, meg adj gs ####
figS11_EPICON_comp_amp_meg_C1 <- 
  ggplot(EPICON_comp_amp_meg1 %>% filter(Treatment == "Preflowering") %>% filter(COMPARTMENT == "Soil") %>% 
           filter(Methods != "p_amp_adj_GS_m" & Methods != "p_amp_adj_RRNGS_m" & Methods != "per_meg_m"), 
         aes(Methods, abd, fill = Class1)) +
  geom_col(position = "fill", width = 0.8) +
  scale_x_discrete(limits = c("p_amp_unadj_m", "per_meg_adj_GS_m", "p_amp_adj_RRN_m"),
                   labels = c("uncorrected",
                              "metagenome",
                              "rrn corrected")) +
  facet_grid(COMPARTMENT ~ as.factor(TIME)) +
  scale_fill_manual(values = my_colors_soft_meg) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.025))) +
  labs(y = "Relative abundance") +
  theme_bw() +
  theme(axis.title.x = element_blank(), 
        strip.text = element_text(size = 15,face = "bold"), 
        panel.spacing = unit(0, "lines"),
        legend.title = element_text(colour = "black", size = 8, face = "bold"),
        legend.text = element_text(colour = "black", size = 10, face = "bold.italic"),
        axis.text = element_text(size = 10, face = "bold", colour = "black"),
        axis.title = element_text(size = 15, face = "bold", colour = "black"),
        title = element_text(size = 15, face = "bold"),
        legend.position = "right",
        axis.text.x = element_text(angle = 65, vjust = 1, hjust = 1)) +
  guides(fill = guide_legend(title = "", byrow = T, ncol = 1, title.position = "left", title.hjust = 0.5))

figS11_EPICON_comp_amp_meg_C1

figS11_EPICON_comp_amp_meg_C2 <- 
  ggplot(EPICON_comp_amp_meg1 %>% filter(Treatment == "Preflowering") %>% filter(COMPARTMENT == "Rhizosphere") %>% 
           filter(Methods != "p_amp_adj_GS_m" & Methods != "p_amp_adj_RRNGS_m" & Methods != "per_meg_m"), 
         aes(Methods, abd, fill = Class1)) +
  geom_col(position = "fill", width = 0.8) +
  scale_x_discrete(limits = c("p_amp_unadj_m", "per_meg_adj_GS_m", "p_amp_adj_RRN_m"),
                   labels = c("uncorrected",
                              "metagenome",
                              "rrn corrected")) +
  facet_grid(COMPARTMENT ~ as.factor(TIME)) +
  scale_fill_manual(values = my_colors_soft_meg) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.025)), position = "right") +
  labs(y = "Relative abundance") +
  theme_bw() +
  theme(axis.title.x = element_blank(), 
        strip.text = element_text(size = 15,face = "bold"), 
        panel.spacing = unit(0, "lines"),
        legend.title = element_text(colour = "black", size = 8, face = "bold"),
        legend.text = element_text(colour = "black", size = 10, face = "bold.italic"),
        axis.text = element_text(size = 10, face = "bold", colour = "black"),
        axis.title = element_text(size = 15, face = "bold", colour = "black"),
        title = element_text(size = 15, face = "bold"),
        legend.position = "right",
        axis.text.x = element_text(angle = 65, vjust = 1, hjust = 1)) +
  guides(fill = guide_legend(title = "", byrow = T, ncol = 1, title.position = "left", title.hjust = 0.5))

figS11_EPICON_comp_amp_meg_C2


no_y <- theme(
  axis.title.y = element_blank(),
  axis.text.y  = element_blank(),
  axis.ticks.y = element_blank()
)

margin_adj <- theme(
  plot.margin = margin(t = 5.5, b = 5.5, r = 10, l = 1.5)
)

no_row_strip <- theme(strip.text.y = element_blank())


figS11_new <- 
  (figS11_EPICON_comp_amp_meg_C1 + margin_adj) + 
  (figS11_EPICON_comp_amp_meg_C2 + margin_adj + no_y) +
  plot_layout(guides = "collect")


tm <- now() %>% str_split_i(pattern = " ", 1)
figS11_new_pdf <- str_c("figS11_new_", "EPICON_comp_amp_meg_drought_", tm, ".pdf", sep = "")
figS11_new_jpg <- str_c("figS11_new_", "EPICON_comp_amp_meg_drought_", tm, ".jpg", sep = "")

# figs were saved in 4.figs
fig_path <- "./4.figs/"

fig_fullpath_S11_new_pdf <- str_c(fig_path, figS11_new_pdf)
fig_fullpath_S11_new_jpg <- str_c(fig_path, figS11_new_jpg)

ggsave(fig_fullpath_S11_new_pdf, figS11_new, width = 15.3, height = 4.46)
ggsave(fig_fullpath_S11_new_jpg, figS11_new, width = 15.3, height = 4.46)

##### figS11 adj GS #####
# figS11a_EPICON_comp_amp_meg_C1_ADJGS <- 
#   ggplot(EPICON_comp_amp_meg1 %>% filter(Treatment == "Control") %>% filter(COMPARTMENT == "Soil") %>% 
#            filter(Methods != "p_amp_adj_RRN_m" & Methods != "p_amp_adj_RRNGS_m"), 
#          aes(Methods, abd, fill = Class1)) +
#   geom_col(position = "fill", width = 0.8) +
#   scale_x_discrete(limits = c("p_amp_unadj_m", "per_meg_m", "p_amp_adj_GS_m"),
#                    labels = c("uncorrected",
#                               "metagenome",
#                               "gs corrected")) +
#   facet_grid(COMPARTMENT ~ as.factor(TIME)) +
#   scale_fill_manual(values = my_colors_soft_meg) +
#   scale_y_continuous(expand = expansion(mult = c(0, 0.025))) +
#   labs(y = "Relative abundance") +
#   theme_bw() +
#   theme(axis.title.x = element_blank(), 
#         strip.text = element_text(size = 15,face = "bold"), 
#         panel.spacing = unit(0, "lines"),
#         legend.title = element_text(colour = "black", size = 8, face = "bold"),
#         legend.text = element_text(colour = "black", size = 10, face = "bold.italic"),
#         axis.text = element_text(size = 10, face = "bold", colour = "black"),
#         axis.title = element_text(size = 15, face = "bold", colour = "black"),
#         title = element_text(size = 15, face = "bold"),
#         legend.position = "right",
#         axis.text.x = element_text(angle = 65, vjust = 1, hjust = 1)) +
#   guides(fill = guide_legend(title = "", byrow = T, ncol = 1, title.position = "left", title.hjust = 0.5))
# 
# figS11a_EPICON_comp_amp_meg_C1_ADJGS
# 
# 
# 
# figS11a_EPICON_comp_amp_meg_C2_ADJGS <- 
#   ggplot(EPICON_comp_amp_meg1 %>% filter(Treatment == "Control") %>% filter(COMPARTMENT == "Rhizosphere") %>% 
#            filter(Methods != "p_amp_adj_RRN_m" & Methods != "p_amp_adj_RRNGS_m"), 
#          aes(Methods, abd, fill = Class1)) +
#   geom_col(position = "fill", width = 0.8) +
#   scale_x_discrete(limits = c("p_amp_unadj_m", "per_meg_m", "p_amp_adj_GS_m"),
#                    labels = c("uncorrected",
#                               "metagenome",
#                               "gs corrected")) +
#   facet_grid(COMPARTMENT ~ as.factor(TIME)) +
#   scale_fill_manual(values = my_colors_soft_meg) +
#   scale_y_continuous(expand = expansion(mult = c(0, 0.025)), position = "right") +
#   labs(y = "Relative abundance") +
#   theme_bw() +
#   theme(axis.title.x = element_blank(), 
#         strip.text = element_text(size = 15,face = "bold"), 
#         panel.spacing = unit(0, "lines"),
#         legend.title = element_text(colour = "black", size = 8, face = "bold"),
#         legend.text = element_text(colour = "black", size = 10, face = "bold.italic"),
#         axis.text = element_text(size = 10, face = "bold", colour = "black"),
#         axis.title = element_text(size = 15, face = "bold", colour = "black"),
#         title = element_text(size = 15, face = "bold"),
#         legend.position = "right",
#         axis.text.x = element_text(angle = 65, vjust = 1, hjust = 1)) +
#   guides(fill = guide_legend(title = "", byrow = T, ncol = 1, title.position = "left", title.hjust = 0.5))
# 
# figS11a_EPICON_comp_amp_meg_C2_ADJGS
# 
# 
# figS11a_ADJGS_new <- 
#   (figS11a_EPICON_comp_amp_meg_C1_ADJGS + margin_adj) + 
#   (figS11a_EPICON_comp_amp_meg_C2_ADJGS + margin_adj + no_y) +
#   plot_layout(guides = "collect")
# 
# 
# tm <- now() %>% str_split_i(pattern = " ", 1)
# figS11a_ADJGS_new_pdf <- str_c("figS11a_ADJGS_new_", "EPICON_comp_amp_meg_", tm, ".pdf", sep = "")
# figS11a_ADJGS_new_jpg <- str_c("figS11a_ADJGS_new_", "EPICON_comp_amp_meg_", tm, ".jpg", sep = "")
# 
# # figs were saved in 4.figs
# fig_path <- "./4.figs/"
# 
# fig_fullpath_S11a_ADJGS_new_pdf <- str_c(fig_path, figS11a_ADJGS_new_pdf)
# fig_fullpath_S11a_ADJGS_new_jpg <- str_c(fig_path, figS11a_ADJGS_new_jpg)
# 
# ggsave(fig_fullpath_S11a_ADJGS_new_pdf, figS11a_ADJGS_new, width = 15.3, height = 4.46)
# ggsave(fig_fullpath_S11a_ADJGS_new_jpg, figS11a_ADJGS_new, width = 15.3, height = 4.46)
# 
# 
# 
# ##### figS12a adj RRN #####
# figS12a_EPICON_comp_amp_meg_C1_ADJRRN <- 
#   ggplot(EPICON_comp_amp_meg1 %>% filter(Treatment == "Control") %>% filter(COMPARTMENT == "Soil") %>% 
#            filter(Methods != "p_amp_adj_GS_m" & Methods != "p_amp_adj_RRNGS_m"), 
#          aes(Methods, abd, fill = Class1)) +
#   geom_col(position = "fill", width = 0.8) +
#   scale_x_discrete(limits = c("p_amp_unadj_m", "per_meg_m", "p_amp_adj_RRN_m"),
#                    labels = c("uncorrected",
#                               "metagenome",
#                               "rrn corrected")) +
#   facet_grid(COMPARTMENT ~ as.factor(TIME)) +
#   scale_fill_manual(values = my_colors_soft_meg) +
#   scale_y_continuous(expand = expansion(mult = c(0, 0.025))) +
#   labs(y = "Relative abundance") +
#   theme_bw() +
#   theme(axis.title.x = element_blank(), 
#         strip.text = element_text(size = 15,face = "bold"), 
#         panel.spacing = unit(0, "lines"),
#         legend.title = element_text(colour = "black", size = 8, face = "bold"),
#         legend.text = element_text(colour = "black", size = 10, face = "bold.italic"),
#         axis.text = element_text(size = 10, face = "bold", colour = "black"),
#         axis.title = element_text(size = 15, face = "bold", colour = "black"),
#         title = element_text(size = 15, face = "bold"),
#         legend.position = "right",
#         axis.text.x = element_text(angle = 65, vjust = 1, hjust = 1)) +
#   guides(fill = guide_legend(title = "", byrow = T, ncol = 1, title.position = "left", title.hjust = 0.5))
# figS12a_EPICON_comp_amp_meg_C1_ADJRRN
# 
# figS12a_EPICON_comp_amp_meg_C2_ADJRRN <- 
#   ggplot(EPICON_comp_amp_meg1 %>% filter(Treatment == "Control") %>% filter(COMPARTMENT == "Rhizosphere") %>% 
#            filter(Methods != "p_amp_adj_GS_m" & Methods != "p_amp_adj_RRNGS_m"), 
#          aes(Methods, abd, fill = Class1)) +
#   geom_col(position = "fill", width = 0.8) +
#   scale_x_discrete(limits = c("p_amp_unadj_m", "per_meg_m", "p_amp_adj_RRN_m"),
#                    labels = c("uncorrected",
#                               "metagenome",
#                               "rrn corrected")) +
#   facet_grid(COMPARTMENT ~ as.factor(TIME)) +
#   scale_fill_manual(values = my_colors_soft_meg) +
#   scale_y_continuous(expand = expansion(mult = c(0, 0.025)), position = "right") +
#   labs(y = "Relative abundance") +
#   theme_bw() +
#   theme(axis.title.x = element_blank(), 
#         strip.text = element_text(size = 15,face = "bold"), 
#         panel.spacing = unit(0, "lines"),
#         legend.title = element_text(colour = "black", size = 8, face = "bold"),
#         legend.text = element_text(colour = "black", size = 10, face = "bold.italic"),
#         axis.text = element_text(size = 10, face = "bold", colour = "black"),
#         axis.title = element_text(size = 15, face = "bold", colour = "black"),
#         title = element_text(size = 15, face = "bold"),
#         legend.position = "right",
#         axis.text.x = element_text(angle = 65, vjust = 1, hjust = 1)) +
#   guides(fill = guide_legend(title = "", byrow = T, ncol = 1, title.position = "left", title.hjust = 0.5))
# 
# figS12a_EPICON_comp_amp_meg_C2_ADJRRN
# 
# 
# figS12a_ADJRRN_new <- 
#   (figS12a_EPICON_comp_amp_meg_C1_ADJRRN + margin_adj) + 
#   (figS12a_EPICON_comp_amp_meg_C2_ADJRRN + margin_adj + no_y) +
#   plot_layout(guides = "collect")
# 
# 
# tm <- now() %>% str_split_i(pattern = " ", 1)
# figS12a_ADJRRN_new_pdf <- str_c("figS12a_ADJRRN_new_", "EPICON_comp_amp_meg_", tm, ".pdf", sep = "")
# figS12a_ADJRRN_new_jpg <- str_c("figS12a_ADJRRN_new_", "EPICON_comp_amp_meg_", tm, ".jpg", sep = "")
# 
# # figs were saved in 4.figs
# fig_path <- "./4.figs/"
# 
# fig_fullpath_S12a_ADJRRN_new_pdf <- str_c(fig_path, figS12a_ADJRRN_new_pdf)
# fig_fullpath_S12a_ADJRRN_new_jpg <- str_c(fig_path, figS12a_ADJRRN_new_jpg)
# 
# ggsave(fig_fullpath_S12a_ADJRRN_new_pdf, figS12a_ADJRRN_new, width = 15.3, height = 4.46)
# ggsave(fig_fullpath_S12a_ADJRRN_new_jpg, figS12a_ADJRRN_new, width = 15.3, height = 4.46)
# 
# 
# ###### supp fig drought #######
# # adj GS
# figS10a_EPICON_comp_amp_meg_Pref_GS <- 
#   ggplot(EPICON_comp_amp_meg1 %>% filter(Treatment == "Preflowering") %>% 
#            filter(Methods != "p_amp_adj_RRNGS_m" & Methods != "p_amp_adj_RRN_m"), 
#          aes(Methods, abd, fill = Class1)) +
#   geom_col(position = "fill", width = 0.8) +
#   scale_x_discrete(limits = c("p_amp_unadj_m", "per_meg_m", "p_amp_adj_GS_m"),
#                    labels = c("uncorrected",
#                               "metagenome",
#                               "gs corrected")) +
#   facet_grid(COMPARTMENT ~ as.factor(TIME)) +
#   scale_fill_manual(values = my_colors_soft_meg) +
#   scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
#   labs(y = "Relative abundance", subtitle = "Drought") +
#   theme_bw() +
#   theme(axis.title.x = element_blank(), 
#         strip.text = element_text(size = 15,face = "bold"), 
#         panel.spacing = unit(0, "lines"),
#         legend.title = element_text(colour = "black", size = 8, face = "bold"),
#         legend.text = element_text(colour = "black", size = 10, face = "bold.italic"),
#         axis.text = element_text(size = 10, face = "bold", colour = "black"),
#         axis.title = element_text(size = 15, face = "bold", colour = "black"),
#         title = element_text(size = 15, face = "bold"),
#         legend.position = "right",
#         axis.text.x = element_text(angle = 65, vjust = 1, hjust = 1)) +
#   guides(fill = guide_legend(title = "", byrow = T, ncol = 1, title.position = "left", title.hjust = 0.5))
# figS10a_EPICON_comp_amp_meg_Pref_GS
# 
# # adj RRN
# figS10b_EPICON_comp_amp_meg_Pref_RRN <- 
#   ggplot(EPICON_comp_amp_meg1 %>% filter(Treatment == "Preflowering") %>% 
#            filter(Methods != "p_amp_adj_RRNGS_m" & Methods != "p_amp_adj_GS_m"), 
#          aes(Methods, abd, fill = Class1)) +
#   geom_col(position = "fill", width = 0.8) +
#   scale_x_discrete(limits = c("p_amp_unadj_m", "per_meg_m", "p_amp_adj_RRN_m"),
#                    labels = c("uncorrected",
#                               "metagenome",
#                               "rrn corrected")) +
#   facet_grid(COMPARTMENT ~ as.factor(TIME)) +
#   scale_fill_manual(values = my_colors_soft_meg) +
#   scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
#   labs(y = "Relative abundance", subtitle = "Drought") +
#   theme_bw() +
#   theme(axis.title.x = element_blank(), 
#         strip.text = element_text(size = 15,face = "bold"), 
#         panel.spacing = unit(0, "lines"),
#         legend.title = element_text(colour = "black", size = 8, face = "bold"),
#         legend.text = element_text(colour = "black", size = 10, face = "bold.italic"),
#         axis.text = element_text(size = 10, face = "bold", colour = "black"),
#         axis.title = element_text(size = 15, face = "bold", colour = "black"),
#         title = element_text(size = 15, face = "bold"),
#         legend.position = "right",
#         axis.text.x = element_text(angle = 65, vjust = 1, hjust = 1)) +
#   guides(fill = guide_legend(title = "", byrow = T, ncol = 1, title.position = "left", title.hjust = 0.5))
# 
# figS10b_EPICON_comp_amp_meg_Pref_RRN
# 
# 
# 
# # adj RRNGS
# figS10c_EPICON_comp_amp_meg_Pref_RRNGS <- 
#   ggplot(EPICON_comp_amp_meg1 %>% filter(Treatment == "Preflowering") %>% 
#            filter(Methods != "p_amp_adj_GS_m" & Methods != "p_amp_adj_RRN_m"), 
#          aes(Methods, abd, fill = Class1)) +
#   geom_col(position = "fill", width = 0.8) +
#   scale_x_discrete(limits = c("p_amp_unadj_m", "per_meg_m", "p_amp_adj_RRNGS_m"),
#                    labels = c("uncorrected",
#                               "metagenome",
#                               "corrected")) +
#   facet_grid(COMPARTMENT ~ as.factor(TIME)) +
#   scale_fill_manual(values = my_colors_soft_meg) +
#   scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
#   labs(y = "Relative abundance", subtitle = "Drought") +
#   theme_bw() +
#   theme(axis.title.x = element_blank(), 
#         strip.text = element_text(size = 15,face = "bold"), 
#         panel.spacing = unit(0, "lines"),
#         legend.title = element_text(colour = "black", size = 8, face = "bold"),
#         legend.text = element_text(colour = "black", size = 10, face = "bold.italic"),
#         axis.text = element_text(size = 10, face = "bold", colour = "black"),
#         axis.title = element_text(size = 15, face = "bold", colour = "black"),
#         title = element_text(size = 15, face = "bold"),
#         legend.position = "right",
#         axis.text.x = element_text(angle = 65, vjust = 1, hjust = 1)) +
#   guides(fill = guide_legend(title = "", byrow = T, ncol = 1, title.position = "left", title.hjust = 0.5))
# 
# figS10c_EPICON_comp_amp_meg_Pref_RRNGS
# 
# figS10_EPICON_amp_meg_drought <- figS10a_EPICON_comp_amp_meg_Pref_GS + 
#   figS10b_EPICON_comp_amp_meg_Pref_RRN + figS10c_EPICON_comp_amp_meg_Pref_RRNGS +
#   plot_layout(guides = "collect")
# 
# 
# tm <- now() %>% str_split_i(pattern = " ", 1)
# figS10_new_pdf <- str_c("figS10_new_", "EPICON_comp_amp_meg_drought_", tm, ".pdf", sep = "")
# figS10_new_jpg <- str_c("figS10_new_", "EPICON_comp_amp_meg_drought_", tm, ".jpg", sep = "")
# 
# # figs were saved in 4.figs
# fig_path <- "./4.figs/"
# 
# fig_fullpath_S10_new_pdf <- str_c(fig_path, figS10_new_pdf)
# fig_fullpath_S10_new_jpg <- str_c(fig_path, figS10_new_jpg)
# 
# ggsave(fig_fullpath_S10_new_pdf, figS10_EPICON_amp_meg_drought, width = 15.9, height = 5.23)
# ggsave(fig_fullpath_S10_new_jpg, figS10_EPICON_amp_meg_drought, width = 15.9, height = 5.23)
# # Saving 15.9 x 5.23 in image




###### prapare class level abd table cla ~ Cla -----------
EPICON_amp1_meg_Cla <- data.frame(
  Class = all_Class
) %>% left_join(EPICON_amp1_meg_cla, by = "Class") %>% 
  mutate(across(-Class, ~ replace_na(.x, 0)))
EPICON_amp1_meg_Cla %>% dim()


# ADJ GS
EPICON_amp1_meg_Cla_adjGS <- data.frame(
  Class = all_Class
) %>% left_join(EPICON_amp1_meg_cla_adj_GS, by = "Class") %>% 
  mutate(across(-Class, ~ replace_na(.x, 0)))
EPICON_amp1_meg_Cla_adjGS %>% dim()

# ADJ RRN
EPICON_amp1_meg_Cla_adjRRN <- data.frame(
  Class = all_Class
) %>% left_join(EPICON_amp1_meg_cla_adj_RRN, by = "Class") %>% 
  mutate(across(-Class, ~ replace_na(.x, 0)))
EPICON_amp1_meg_Cla_adjRRN %>% dim()

# ADJ GSRRN
EPICON_amp1_meg_Cla_adjRRNGS <- data.frame(
  Class = all_Class
) %>% left_join(EPICON_amp1_meg_cla_adj_RRNGS, by = "Class") %>% 
  mutate(across(-Class, ~ replace_na(.x, 0)))
EPICON_amp1_meg_Cla_adjRRNGS %>% dim()

# meg
EPICON_meg_Cla <- data.frame(
  Class = all_Class
) %>% left_join(EPICON_meg_cla, by = "Class") %>% 
  mutate(across(-Class, ~ replace_na(.x, 0)))
EPICON_meg_Cla %>% dim()

# meg ADJ GS
EPICON_meg_Cla_adj_GS <- data.frame(
  Class = all_Class
) %>% left_join(EPICON_meg_cla_adj_GS, by = "Class") %>% 
  mutate(across(-Class, ~ replace_na(.x, 0)))
EPICON_meg_Cla_adj_GS %>% dim()


###### CLR transform ######
# amp
EPICON_amp1_meg_Cla %>% dim()
# amp adj table
EPICON_amp1_meg_Cla_adjGS %>% dim()
EPICON_amp1_meg_Cla_adjRRN %>% dim()
EPICON_amp1_meg_Cla_adjRRNGS %>% dim()

# meg 
EPICON_meg_Cla %>% dim()
# meg adj table
EPICON_meg_Cla_adj_GS %>% dim()


# amp df
EPICON_amp1_meg_Cla_df <- EPICON_amp1_meg_Cla %>%
  select(-Class) %>% as.data.frame()
rownames(EPICON_amp1_meg_Cla_df) <- EPICON_amp1_meg_Cla$Class

# amp adj df
EPICON_amp1_meg_Cla_adjGS_df <- EPICON_amp1_meg_Cla_adjGS %>%
  select(-Class) %>% as.data.frame()
rownames(EPICON_amp1_meg_Cla_adjGS_df) <- EPICON_amp1_meg_Cla_adjGS$Class

EPICON_amp1_meg_Cla_adjRRN_df <- EPICON_amp1_meg_Cla_adjRRN %>%
  select(-Class) %>% as.data.frame()
rownames(EPICON_amp1_meg_Cla_adjRRN_df) <- EPICON_amp1_meg_Cla_adjRRN$Class

EPICON_amp1_meg_Cla_adjRRNGS_df <- EPICON_amp1_meg_Cla_adjRRNGS %>%
  select(-Class) %>% as.data.frame()
rownames(EPICON_amp1_meg_Cla_adjRRNGS_df) <- EPICON_amp1_meg_Cla_adjRRNGS$Class

# meg df
EPICON_meg_Cla_df <- EPICON_meg_Cla %>%
  select(-Class) %>% as.data.frame()
rownames(EPICON_meg_Cla_df) <- EPICON_meg_Cla$Class

# meg adj df
EPICON_meg_Cla_adj_GS_df <- EPICON_meg_Cla_adj_GS %>%
  select(-Class) %>% as.data.frame()
rownames(EPICON_meg_Cla_adj_GS_df) <- EPICON_meg_Cla_adj_GS$Class

# amp clr
EPICON_amp1_meg_Cla_clr <- clr(EPICON_amp1_meg_Cla_df %>% t()) %>%
  as.data.frame() %>% 
  select(all_of(amp1_meg_Class_top)) %>%
  mutate(Sample_ID = rownames(.)) %>% 
  pivot_longer(names_to = "Class", values_to = "non_adj_clr", all_of(amp1_meg_Class_top)) %>% 
  mutate(MERGE_INDEX = str_c(Sample_ID, Class, sep = "_"))


# EPICON_amp1_Cla_clr %>% filter(is.na(non_adj_clr))
# adj table clr
# GS
EPICON_amp1_meg_Cla_adjGS_clr <- clr(EPICON_amp1_meg_Cla_adjGS_df %>% t()) %>% 
  as.data.frame() %>% 
  select(all_of(amp1_meg_Class_top)) %>%
  mutate(Sample_ID = rownames(.)) %>% 
  pivot_longer(names_to = "Class", values_to = "adj_clr", all_of(amp1_meg_Class_top)) %>% 
  mutate(MERGE_INDEX = str_c(Sample_ID, Class, sep = "_")) %>% 
  select(MERGE_INDEX, adj_clr)

# RRN
EPICON_amp1_meg_Cla_adjRRN_clr <- clr(EPICON_amp1_meg_Cla_adjRRN_df %>% t()) %>% 
  as.data.frame() %>% 
  select(all_of(amp1_meg_Class_top)) %>%
  mutate(Sample_ID = rownames(.)) %>% 
  pivot_longer(names_to = "Class", values_to = "adj_clr", all_of(amp1_meg_Class_top)) %>% 
  mutate(MERGE_INDEX = str_c(Sample_ID, Class, sep = "_")) %>% 
  select(MERGE_INDEX, adj_clr)

# RRNGS
EPICON_amp1_meg_Cla_adjRRNGS_clr <- clr(EPICON_amp1_meg_Cla_adjRRNGS_df %>% t()) %>% 
  as.data.frame() %>% 
  select(all_of(amp1_meg_Class_top)) %>%
  mutate(Sample_ID = rownames(.)) %>% 
  pivot_longer(names_to = "Class", values_to = "adj_clr", all_of(amp1_meg_Class_top)) %>% 
  mutate(MERGE_INDEX = str_c(Sample_ID, Class, sep = "_")) %>% 
  select(MERGE_INDEX, adj_clr)

# EPICON_amp1_Cla_adj_clr %>% filter(is.na(adj_clr))

# meg clr
EPICON_meg_Cla_clr <- clr(EPICON_meg_Cla_df %>% t()) %>%
  as.data.frame() %>% 
  select(all_of(amp1_meg_Class_top)) %>%
  mutate(Sample_ID = rownames(.)) %>% 
  pivot_longer(names_to = "Class", values_to = "meg_clr", all_of(amp1_meg_Class_top)) %>% 
  mutate(MERGE_INDEX = str_c(Sample_ID, Class, sep = "_")) %>% 
  select(MERGE_INDEX, meg_clr)

# meg adj clr
EPICON_meg_Cla_adj_GS_clr <- clr(EPICON_meg_Cla_adj_GS_df %>% t()) %>%
  as.data.frame() %>% 
  select(all_of(amp1_meg_Class_top)) %>%
  mutate(Sample_ID = rownames(.)) %>% 
  pivot_longer(names_to = "Class", values_to = "meg_adj_GS_clr", all_of(amp1_meg_Class_top)) %>% 
  mutate(MERGE_INDEX = str_c(Sample_ID, Class, sep = "_")) %>% 
  select(MERGE_INDEX, meg_adj_GS_clr)


# bias table
# GS
EPICON_amp_meg_bias_GS <- 
  EPICON_amp1_meg_Cla_clr %>% 
  left_join(EPICON_amp1_meg_Cla_adjGS_clr) %>% 
  left_join(EPICON_meg_Cla_clr) %>% 
  mutate(
    amp_non_adj_bias = non_adj_clr - meg_clr,
    amp_adj_bias = adj_clr - meg_clr
  )

EPICON_amp_meg_bias_GS1 <- 
  EPICON_amp_meg_bias_GS %>% 
  select(Sample_ID, Class, amp_non_adj_bias, amp_adj_bias) %>% 
  group_by(Class) %>% 
  summarise(
    non_adj_bias_m = mean(amp_non_adj_bias),
    adj_bias_m = mean(amp_adj_bias)
  ) %>% pivot_longer(
    names_to = "group", values_to = "bias_m", -Class
  )
EPICON_amp_meg_bias_GS1$bias_m %>% range()

EPICON_amp_meg_bias_GS_radar <- 
  EPICON_amp_meg_bias_GS1 %>% 
  pivot_wider(
    names_from = Class, values_from = bias_m
  )

EPICON_amp_meg_bias_GS_radar$group <- c("uncorrected", "gs corrected")
EPICON_amp_meg_bias_GS_radar$group <- factor(EPICON_amp_meg_bias_GS_radar$group,
                                          levels = c("uncorrected", "gs corrected"))


# RRN
EPICON_amp_meg_bias_RRN <- 
  EPICON_amp1_meg_Cla_clr %>% 
  left_join(EPICON_amp1_meg_Cla_adjRRN_clr) %>% 
  left_join(EPICON_meg_Cla_clr) %>% 
  mutate(
    amp_non_adj_bias = non_adj_clr - meg_clr,
    amp_adj_bias = adj_clr - meg_clr
  )

EPICON_amp_meg_bias_RRN1 <- 
  EPICON_amp_meg_bias_RRN %>% 
  select(Sample_ID, Class, amp_non_adj_bias, amp_adj_bias) %>% 
  group_by(Class) %>% 
  summarise(
    non_adj_bias_m = mean(amp_non_adj_bias),
    adj_bias_m = mean(amp_adj_bias)
  ) %>% pivot_longer(
    names_to = "group", values_to = "bias_m", -Class
  )
EPICON_amp_meg_bias_RRN1$bias_m %>% range()

EPICON_amp_meg_bias_RRN_radar <- 
  EPICON_amp_meg_bias_RRN1 %>% 
  pivot_wider(
    names_from = Class, values_from = bias_m
  )

EPICON_amp_meg_bias_RRN_radar$group <- c("uncorrected", "rrn corrected")
EPICON_amp_meg_bias_RRN_radar$group <- factor(EPICON_amp_meg_bias_RRN_radar$group,
                                             levels = c("uncorrected", "rrn corrected"))



# RRNGS
EPICON_amp_meg_bias_RRNGS <- 
  EPICON_amp1_meg_Cla_clr %>% 
  left_join(EPICON_amp1_meg_Cla_adjRRNGS_clr) %>% 
  left_join(EPICON_meg_Cla_clr) %>% 
  mutate(
    amp_non_adj_bias = non_adj_clr - meg_clr,
    amp_adj_bias = adj_clr - meg_clr
  )

EPICON_amp_meg_bias_RRNGS1 <- 
  EPICON_amp_meg_bias_RRNGS %>% 
  select(Sample_ID, Class, amp_non_adj_bias, amp_adj_bias) %>% 
  group_by(Class) %>% 
  summarise(
    non_adj_bias_m = mean(amp_non_adj_bias),
    adj_bias_m = mean(amp_adj_bias)
  ) %>% pivot_longer(
    names_to = "group", values_to = "bias_m", -Class
  )
EPICON_amp_meg_bias_RRNGS1$bias_m %>% range()

EPICON_amp_meg_bias_RRNGS_radar <- 
  EPICON_amp_meg_bias_RRNGS1 %>% 
  pivot_wider(
    names_from = Class, values_from = bias_m
  )

EPICON_amp_meg_bias_RRNGS_radar$group <- c("uncorrected", "corrected")
EPICON_amp_meg_bias_RRNGS_radar$group <- factor(EPICON_amp_meg_bias_RRNGS_radar$group,
                                              levels = c("uncorrected", "corrected"))


# amp adj RRN, meg adj GS
EPICON_amp_RRN_meg_GS_bias <- 
  EPICON_amp1_meg_Cla_clr %>% 
  left_join(EPICON_amp1_meg_Cla_adjRRN_clr) %>% 
  left_join(EPICON_meg_Cla_adj_GS_clr) %>% 
  mutate(
    amp_non_adj_bias = non_adj_clr - meg_adj_GS_clr,
    amp_adj_bias = adj_clr - meg_adj_GS_clr
  )

EPICON_amp_RRN_meg_GS_bias1 <- 
  EPICON_amp_RRN_meg_GS_bias %>% 
  select(Sample_ID, Class, amp_non_adj_bias, amp_adj_bias) %>% 
  group_by(Class) %>% 
  summarise(
    non_adj_bias_m = mean(amp_non_adj_bias),
    adj_bias_m = mean(amp_adj_bias)
  ) %>% pivot_longer(
    names_to = "group", values_to = "bias_m", -Class
  )
EPICON_amp_RRN_meg_GS_bias1$bias_m %>% range()

EPICON_amp_RRN_meg_GS_bias1_radar <- 
  EPICON_amp_RRN_meg_GS_bias1 %>% 
  pivot_wider(
    names_from = Class, values_from = bias_m
  )

EPICON_amp_RRN_meg_GS_bias1_radar$group <- c("uncorrected", "rrn corrected")
EPICON_amp_RRN_meg_GS_bias1_radar$group <- factor(EPICON_amp_RRN_meg_GS_bias1_radar$group,
                                                levels = c("uncorrected", "rrn corrected"))



amp1_meg_Class_main <- c(amp1_meg_unadj_top_Class[1:5],
                         amp1_meg_adj_top_Class[1:5],
                         meg_top_Class[1:5]) %>% unique()




# amp1_meg_Class_main_sort <- EPICON_amp_meg_bias1 %>% filter(
#   Class %in% amp1_meg_Class_main
# ) %>% filter(group == "adj_bias_m") %>% arrange(desc(bias_m)) %>% select(Class) %>% pull()

# RRNGS
amp1_meg_Class_main_sort <- 
  EPICON_amp_RRN_meg_GS_bias1 %>% 
  pivot_wider(names_from = group, values_from = bias_m) %>% 
  filter(Class %in% amp1_meg_Class_main) %>% 
  mutate(bias_abs = abs(adj_bias_m - non_adj_bias_m)) %>% 
  arrange(desc(bias_abs)) %>% select(Class) %>% pull()

# EPICON_amp_meg_bias_radar_main_Class %>% select(-group) %>% range()

EPICON_amp_meg_bias_radar_main_Class <- EPICON_amp_RRN_meg_GS_bias1_radar %>% 
  select(group, all_of(amp1_meg_Class_main_sort))

fig_4h_new_EPICON_amp_meg_radar_mainC <- 
  ggradar(EPICON_amp_meg_bias_radar_main_Class,
          values.radar = c("-3", "0", "1"),
          grid.label.size = 10,
          #plot.extent.x.sf = 2,
          #plot.extent.y.sf = 2,
          grid.min = -3,
          grid.mid = 0, gridline.mid.linetype = 2, gridline.mid.colour = "black",
          grid.max = 1,
          group.line.width = 1, 
          group.point.size = 5,
          group.colours = c("#4455CC", "#FF007F"),
          axis.label.size = 6,
          # axis.labels = dPCR_rlts1$Taxa,
          axis.label.offset = 1.1,
          # plot.title = "Bias between metabarcoding and metagenome",
          legend.title = "Method",
          background.circle.colour = "grey95") +
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, vjust = 0.5)
  )
fig_4h_new_EPICON_amp_meg_radar_mainC

tm <- now() %>% str_split_i(pattern = " ", 1)
fig4h_new_pdf <- str_c("fig4h_new_", "EPICON_amp_meg_radar_mainC_", tm, ".pdf", sep = "")
fig4h_new_jpg <- str_c("fig4h_new_", "EPICON_amp_meg_radar_mainC_", tm, ".jpg", sep = "")

# figs were saved in 4.figs
fig_path <- "./4.figs/"

fig_fullpath_4h_new_pdf <- str_c(fig_path, fig4h_new_pdf)
fig_fullpath_4h_new_jpg <- str_c(fig_path, fig4h_new_jpg)

ggsave(fig_fullpath_4h_new_pdf, fig_4h_new_EPICON_amp_meg_radar_mainC, width = 7.96, height = 7.21)
ggsave(fig_fullpath_4h_new_jpg, fig_4h_new_EPICON_amp_meg_radar_mainC, width = 7.96, height = 7.21)

# Saving 6.69 x 5.75 in image ?

##### supp radar #####
# GS
# EPICON_amp_meg_bias_radar_main_Class %>% select(-group) %>% range()

EPICON_amp_meg_bias_radar_main_Class_GS <- EPICON_amp_meg_bias_GS_radar %>% 
  select(group, all_of(amp1_meg_Class_main_sort))

figS11c_new_EPICON_amp_meg_radar_mainC_GS <- 
  ggradar(EPICON_amp_meg_bias_radar_main_Class_GS,
          values.radar = c("-3", "0", "1"),
          grid.label.size = 10,
          #plot.extent.x.sf = 2,
          #plot.extent.y.sf = 2,
          grid.min = -3,
          grid.mid = 0, gridline.mid.linetype = 2, gridline.mid.colour = "black",
          grid.max = 1,
          group.line.width = 1, 
          group.point.size = 5,
          group.colours = c("#4455CC", "#FF007F"),
          axis.label.size = 6,
          # axis.labels = dPCR_rlts1$Taxa,
          axis.label.offset = 1.1,
          # plot.title = "Bias between metabarcoding and metagenome",
          legend.title = "Method",
          background.circle.colour = "grey95") +
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, vjust = 0.5)
  )
figS11c_new_EPICON_amp_meg_radar_mainC_GS

tm <- now() %>% str_split_i(pattern = " ", 1)
figS11c_new_pdf <- str_c("figS11c_new_GS_", "EPICON_amp_meg_radar_mainC_", tm, ".pdf", sep = "")
figS11c_new_jpg <- str_c("figS11c_new_GS_", "EPICON_amp_meg_radar_mainC_", tm, ".jpg", sep = "")

# figs were saved in 4.figs
fig_path <- "./4.figs/"

fig_fullpath_S11c_new_pdf <- str_c(fig_path, figS11c_new_pdf)
fig_fullpath_S11c_new_jpg <- str_c(fig_path, figS11c_new_jpg)

ggsave(fig_fullpath_S11c_new_pdf, figS11c_new_EPICON_amp_meg_radar_mainC_GS, width = 7.96, height = 7.21)
ggsave(fig_fullpath_S11c_new_jpg, figS11c_new_EPICON_amp_meg_radar_mainC_GS, width = 7.96, height = 7.21)



# RRN
# EPICON_amp_meg_bias_radar_main_Class %>% select(-group) %>% range()

EPICON_amp_meg_bias_radar_main_Class_RRN <- EPICON_amp_meg_bias_RRN_radar %>% 
  select(group, all_of(amp1_meg_Class_main_sort))

figS12c_new_EPICON_amp_meg_radar_mainC_RRN <- 
  ggradar(EPICON_amp_meg_bias_radar_main_Class_RRN,
          values.radar = c("-3", "0", "1"),
          grid.label.size = 10,
          #plot.extent.x.sf = 2,
          #plot.extent.y.sf = 2,
          grid.min = -3,
          grid.mid = 0, gridline.mid.linetype = 2, gridline.mid.colour = "black",
          grid.max = 1,
          group.line.width = 1, 
          group.point.size = 5,
          group.colours = c("#4455CC", "#FF007F"),
          axis.label.size = 6,
          # axis.labels = dPCR_rlts1$Taxa,
          axis.label.offset = 1.1,
          # plot.title = "Bias between metabarcoding and metagenome",
          legend.title = "Method",
          background.circle.colour = "grey95") +
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, vjust = 0.5)
  )
figS12c_new_EPICON_amp_meg_radar_mainC_RRN

tm <- now() %>% str_split_i(pattern = " ", 1)
figS12c_new_pdf <- str_c("figS12c_RRN_new_", "EPICON_amp_meg_radar_mainC_", tm, ".pdf", sep = "")
figS12c_new_jpg <- str_c("figS12c_RRN_new_", "EPICON_amp_meg_radar_mainC_", tm, ".jpg", sep = "")

# figs were saved in 4.figs
fig_path <- "./4.figs/"

fig_fullpath_S12c_new_pdf <- str_c(fig_path, figS12c_new_pdf)
fig_fullpath_S12c_new_jpg <- str_c(fig_path, figS12c_new_jpg)

ggsave(fig_fullpath_S12c_new_pdf, figS12c_new_EPICON_amp_meg_radar_mainC_RRN, width = 7.96, height = 7.21)
ggsave(fig_fullpath_S12c_new_jpg, figS12c_new_EPICON_amp_meg_radar_mainC_RRN, width = 7.96, height = 7.21)




###### AMF dev MEG ######
# amp rrn, meg gs
EPICON_amp_RRN_meg_GS_bias_Glo <- 
  EPICON_amp_RRN_meg_GS_bias %>% filter(Class == "Glomeromycetes") %>% 
  select(Sample_ID, amp_non_adj_bias, amp_adj_bias) %>% 
  left_join(
    EPICON_metadata_amp_meg %>% select(Sample_ID_1, COMPARTMENT, TIME, Treatment), 
    by = c("Sample_ID" = "Sample_ID_1") 
  ) %>% 
  pivot_longer(
    names_to = "Methods", values_to = "bias", 2:3
  )


EPICON_amp_RRN_meg_GS_bias_Glo1 <- 
  EPICON_amp_RRN_meg_GS_bias_Glo %>% 
  mutate(
    TIME = str_replace(TIME, pattern = "TP0", "")
  ) %>% 
  mutate(
    TIME = str_replace(TIME, pattern = "TP", "")
  )


EPICON_amp_RRN_meg_GS_bias_Glo1$TIME <- 
  factor(EPICON_amp_RRN_meg_GS_bias_Glo1$TIME, levels = c(3, 4, 8, 9, 10, 11))




EPICON_amp_RRN_meg_GS_bias_Glo1$Methods <- factor(EPICON_amp_RRN_meg_GS_bias_Glo1$Methods, 
                                           levels = c("amp_non_adj_bias", "amp_adj_bias"))

EPICON_bias_AMF_amp_RRN_meg_GS <- EPICON_amp_RRN_meg_GS_bias_Glo1

EPICON_bias_AMF_amp_RRN_meg_GS$TIME <- EPICON_bias_AMF_amp_RRN_meg_GS$TIME %>% as.vector() %>% as.numeric()

EPICON_bias_AMF_amp_RRN_meg_GS$TIME %>% table()

EPICON_bias_AMF_amp_RRN_meg_GS_t.test <- 
  EPICON_bias_AMF_amp_RRN_meg_GS %>% select(Sample_ID, Methods, bias) %>%
  pivot_wider(names_from = Methods, values_from = bias)


bias_AMF_amp_RRN_meg_GS_t.test <- 
  t.test(EPICON_bias_AMF_amp_RRN_meg_GS_t.test$amp_non_adj_bias,
         EPICON_bias_AMF_amp_RRN_meg_GS_t.test$amp_adj_bias, paired = T)

bias_AMF_amp_RRN_meg_GS_t.test$p.value
# 6.163312e-73

# help("geom_half_violin")

EPICON_bias_AMF_amp_RRN_meg_GS %>% group_by(Methods) %>% 
  summarise(
    bias_m = mean(bias)
  ) %>% 
  mutate(
    fold_m = exp(bias_m)
  ) %>% 
  mutate(
    fold_m1 = 1/fold_m
  )

# plot
fig_4i_new_amf_dev <- 
  ggplot(EPICON_bias_AMF_amp_RRN_meg_GS) +
  geom_half_violin(aes(Methods, bias), side = c("l", "r"), colour = NA, fill = "grey85") +
  geom_path(aes(Methods, bias, group = Sample_ID), colour = "grey95") +
  geom_point(aes(Methods, bias, colour = Methods), size = 2.8, alpha = 0.4, show.legend = F) +
  scale_x_discrete(limits = c("amp_non_adj_bias", "amp_adj_bias"),
                   labels = c("uncorrected", "rrn corrected")) +
  # scale_colour_gradient2(breaks = seq(3, 11, 2),
  #                        labels = seq(3, 11, 2),
  #                        # low = "#4455CC", high = "#FF007F",
  #                        low = "blue", high = "red",
  #                        mid = "grey90", midpoint = 7) +
  scale_colour_manual(values = c("#4455CC", "#FF007F")) +
  geom_hline(yintercept = 0, linetype = 2, colour = "black") +
  annotate(geom = "text", x = 1.5, y = 3, 
           label = expression(italic(t) == "-255.02;" ~~ "df" == "51"), size = 3.8) +
  annotate(geom = "text", x = 1.5, y = 2.5, 
           label = expression(italic(p) == "6.163e-73"), size = 3.8) +
  #scale_alpha(breaks = seq(2, 17, 1),
  #            labels = seq(2, 17, 1),
  #            range = c(0.05, 0.7)) +
  guides(colour = guide_legend(title = "Week")) +
  labs(y = "Devation of Glomeromycetes") +
  theme_bw() +
  theme(axis.title.x = element_blank(), 
        strip.text = element_text(size = 15,face = "bold"), 
        panel.spacing = unit(0, "lines"),
        legend.title = element_text(colour = "black", size = 15, face = "bold"),
        legend.text = element_text(colour = "black", size = 12, face = "bold"),
        axis.text = element_text(size = 12, face = "bold", colour = "black"),
        axis.title = element_text(size = 15, face = "bold", colour = "black"),
        title = element_text(size = 15, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        legend.position = "right")
fig_4i_new_amf_dev


tm <- now() %>% str_split_i(pattern = " ", 1)
fig_4i_new_pdf <- str_c("fig4i_new_", "EPICON_amf_dev_", tm, ".pdf", sep = "")
fig_4i_new_jpg <- str_c("fig4i_new_", "EPICON_amf_dev_", tm, ".jpg", sep = "")

# figs were saved in 4.figs
fig_path <- "./4.figs/"

fig_fullpath_4i_new_pdf <- str_c(fig_path, fig_4i_new_pdf)
fig_fullpath_4i_new_jpg <- str_c(fig_path, fig_4i_new_jpg)

ggsave(fig_fullpath_4i_new_pdf, fig_4i_new_amf_dev, width = 2.3, height = 5.52)
ggsave(fig_fullpath_4i_new_jpg, fig_4i_new_amf_dev, width = 2.3, height = 5.52)




# # GS
# EPICON_amp_meg_bias_Glo_GS <- 
#   EPICON_amp_meg_bias_GS %>% filter(Class == "Glomeromycetes") %>% 
#   select(Sample_ID, amp_non_adj_bias, amp_adj_bias) %>% 
#   left_join(
#     EPICON_metadata_amp_meg %>% select(Sample_ID_1, COMPARTMENT, TIME, Treatment), 
#     by = c("Sample_ID" = "Sample_ID_1") 
#   ) %>% 
#   pivot_longer(
#     names_to = "Methods", values_to = "bias", 2:3
#   )
# 
# 
# EPICON_amp_meg_bias_Glo_GS1 <- 
#   EPICON_amp_meg_bias_Glo_GS %>% 
#   mutate(
#     TIME = str_replace(TIME, pattern = "TP0", "")
#   ) %>% 
#   mutate(
#     TIME = str_replace(TIME, pattern = "TP", "")
#   )
# 
# 
# EPICON_amp_meg_bias_Glo_GS1$TIME <- 
#   factor(EPICON_amp_meg_bias_Glo_GS1$TIME, levels = c(3, 4, 8, 9, 10, 11))
# 
# 
# 
# 
# EPICON_amp_meg_bias_Glo_GS1$Methods <- factor(EPICON_amp_meg_bias_Glo_GS1$Methods, 
#                                               levels = c("amp_non_adj_bias", "amp_adj_bias"))
# 
# EPICON_bias_AMF_meg_GS <- EPICON_amp_meg_bias_Glo_GS1
# 
# EPICON_bias_AMF_meg_GS$TIME <- EPICON_bias_AMF_meg_GS$TIME %>% as.vector() %>% as.numeric()
# 
# # EPICON_bias_AMF_meg_GS$TIME %>% table()
# 
# EPICON_bias_AMF_meg_GS_t.test <- 
#   EPICON_bias_AMF_meg_GS %>% select(Sample_ID, Methods, bias) %>%
#   pivot_wider(names_from = Methods, values_from = bias)
# 
# 
# bias_AMF_meg_GS_t.test <- 
#   t.test(EPICON_bias_AMF_meg_GS_t.test$amp_non_adj_bias,
#          EPICON_bias_AMF_meg_GS_t.test$amp_adj_bias, paired = T)
# 
# bias_AMF_meg_GS_t.test$p.value
# # 1.336e-81
# 
# EPICON_bias_AMF_meg_GS %>% group_by(Methods) %>% 
#   summarise(
#     bias_m = mean(bias)
#   ) %>% 
#   mutate(
#     fold_m = exp(bias_m)
#   ) %>% 
#   mutate(
#     fold_m1 = 1/fold_m
#   )
# 
# # plot
# figS11d_new_amf_dev_GS <- 
#   ggplot(EPICON_bias_AMF_meg_GS) +
#   geom_half_violin(aes(Methods, bias), side = c("l", "r"), colour = NA, fill = "grey85") +
#   geom_path(aes(Methods, bias, group = Sample_ID), colour = "grey95") +
#   geom_point(aes(Methods, bias, colour = Methods), size = 2.8, alpha = 0.4, show.legend = F) +
#   scale_x_discrete(limits = c("amp_non_adj_bias", "amp_adj_bias"),
#                    labels = c("gs\nuncorrected", "gs\ncorrected")) +
#   # scale_colour_gradient2(breaks = seq(3, 11, 2),
#   #                        labels = seq(3, 11, 2),
#   #                        # low = "#4455CC", high = "#FF007F",
#   #                        low = "blue", high = "red",
#   #                        mid = "grey90", midpoint = 7) +
#   scale_colour_manual(values = c("#4455CC", "#FF007F")) +
#   geom_hline(yintercept = 0, linetype = 2, colour = "black") +
#   annotate(geom = "text", x = 1.5, y = 3, 
#            label = expression("t" == "-263.45;" ~~ "df" == "51"), size = 3.8) +
#   annotate(geom = "text", x = 1.5, y = 2.5, 
#            label = expression(italic(p) == "1.336e-81"), size = 3.8) +
#   #scale_alpha(breaks = seq(2, 17, 1),
#   #            labels = seq(2, 17, 1),
#   #            range = c(0.05, 0.7)) +
#   guides(colour = guide_legend(title = "Week")) +
#   labs(y = "Devation of Glomeromycetes") +
#   theme_bw() +
#   theme(axis.title.x = element_blank(), 
#         strip.text = element_text(size = 15,face = "bold"), 
#         panel.spacing = unit(0, "lines"),
#         legend.title = element_text(colour = "black", size = 15, face = "bold"),
#         legend.text = element_text(colour = "black", size = 12, face = "bold"),
#         axis.text = element_text(size = 12, face = "bold", colour = "black"),
#         axis.title = element_text(size = 15, face = "bold", colour = "black"),
#         title = element_text(size = 15, face = "bold"),
#         axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
#         legend.position = "right")
# figS11d_new_amf_dev_GS
# 
# 
# tm <- now() %>% str_split_i(pattern = " ", 1)
# fig_S11d_new_pdf <- str_c("figS11d_GS_new_", "EPICON_amf_dev_", tm, ".pdf", sep = "")
# fig_S11d_new_jpg <- str_c("figS11d_GS_new_", "EPICON_amf_dev_", tm, ".jpg", sep = "")
# 
# # figs were saved in 4.figs
# fig_path <- "./4.figs/"
# 
# fig_fullpath_S11d_new_pdf <- str_c(fig_path, fig_S11d_new_pdf)
# fig_fullpath_S11d_new_jpg <- str_c(fig_path, fig_S11d_new_jpg)
# 
# ggsave(fig_fullpath_S11d_new_pdf, figS11d_new_amf_dev_GS, width = 2.3, height = 5.52)
# ggsave(fig_fullpath_S11d_new_jpg, figS11d_new_amf_dev_GS, width = 2.3, height = 5.52)
# 
# 
# 
# 
# # RRN
# EPICON_amp_meg_bias_Glo_RRN <- 
#   EPICON_amp_meg_bias_RRN %>% filter(Class == "Glomeromycetes") %>% 
#   select(Sample_ID, amp_non_adj_bias, amp_adj_bias) %>% 
#   left_join(
#     EPICON_metadata_amp_meg %>% select(Sample_ID_1, COMPARTMENT, TIME, Treatment), 
#     by = c("Sample_ID" = "Sample_ID_1") 
#   ) %>% 
#   pivot_longer(
#     names_to = "Methods", values_to = "bias", 2:3
#   )
# 
# 
# EPICON_amp_meg_bias_Glo_RRN1 <- 
#   EPICON_amp_meg_bias_Glo_RRN %>% 
#   mutate(
#     TIME = str_replace(TIME, pattern = "TP0", "")
#   ) %>% 
#   mutate(
#     TIME = str_replace(TIME, pattern = "TP", "")
#   )
# 
# 
# EPICON_amp_meg_bias_Glo_RRN1$TIME <- 
#   factor(EPICON_amp_meg_bias_Glo_RRN1$TIME, levels = c(3, 4, 8, 9, 10, 11))
# 
# 
# 
# 
# EPICON_amp_meg_bias_Glo_RRN1$Methods <- factor(EPICON_amp_meg_bias_Glo_RRN1$Methods, 
#                                               levels = c("amp_non_adj_bias", "amp_adj_bias"))
# 
# EPICON_bias_AMF_meg_RRN <- EPICON_amp_meg_bias_Glo_RRN1
# 
# EPICON_bias_AMF_meg_RRN$TIME <- EPICON_bias_AMF_meg_RRN$TIME %>% as.vector() %>% as.numeric()
# 
# # EPICON_bias_AMF_meg_GS$TIME %>% table()
# 
# EPICON_bias_AMF_meg_RRN_t.test <- 
#   EPICON_bias_AMF_meg_RRN %>% select(Sample_ID, Methods, bias) %>%
#   pivot_wider(names_from = Methods, values_from = bias)
# 
# 
# bias_AMF_meg_RRN_t.test <- 
#   t.test(EPICON_bias_AMF_meg_RRN_t.test$amp_non_adj_bias,
#          EPICON_bias_AMF_meg_RRN_t.test$amp_adj_bias, paired = T)
# 
# bias_AMF_meg_RRN_t.test$p.value
# # 6.163e-73
# 
# EPICON_bias_AMF_meg_RRN %>% group_by(Methods) %>% 
#   summarise(
#     bias_m = mean(bias)
#   ) %>% 
#   mutate(
#     fold_m = exp(bias_m)
#   ) %>% 
#   mutate(
#     fold_m1 = 1/fold_m
#   )
# 
# # plot
# figS12d_new_amf_dev_RRN <- 
#   ggplot(EPICON_bias_AMF_meg_RRN) +
#   geom_half_violin(aes(Methods, bias), side = c("l", "r"), colour = NA, fill = "grey85") +
#   geom_path(aes(Methods, bias, group = Sample_ID), colour = "grey95") +
#   geom_point(aes(Methods, bias, colour = Methods), size = 2.8, alpha = 0.4, show.legend = F) +
#   scale_x_discrete(limits = c("amp_non_adj_bias", "amp_adj_bias"),
#                    labels = c("rrn\nuncorrected", "rrn\ncorrected")) +
#   # scale_colour_gradient2(breaks = seq(3, 11, 2),
#   #                        labels = seq(3, 11, 2),
#   #                        # low = "#4455CC", high = "#FF007F",
#   #                        low = "blue", high = "red",
#   #                        mid = "grey90", midpoint = 7) +
#   scale_colour_manual(values = c("#4455CC", "#FF007F")) +
#   geom_hline(yintercept = 0, linetype = 2, colour = "black") +
#   annotate(geom = "text", x = 1.5, y = 3, 
#            label = expression("t" == "-178.08;" ~~ "df" == "51"), size = 3.8) +
#   annotate(geom = "text", x = 1.5, y = 2.5, 
#            label = expression(italic(p) == "6.163e-73"), size = 3.8) +
#   #scale_alpha(breaks = seq(2, 17, 1),
#   #            labels = seq(2, 17, 1),
#   #            range = c(0.05, 0.7)) +
#   guides(colour = guide_legend(title = "Week")) +
#   labs(y = "Devation of Glomeromycetes") +
#   theme_bw() +
#   theme(axis.title.x = element_blank(), 
#         strip.text = element_text(size = 15,face = "bold"), 
#         panel.spacing = unit(0, "lines"),
#         legend.title = element_text(colour = "black", size = 15, face = "bold"),
#         legend.text = element_text(colour = "black", size = 12, face = "bold"),
#         axis.text = element_text(size = 12, face = "bold", colour = "black"),
#         axis.title = element_text(size = 15, face = "bold", colour = "black"),
#         title = element_text(size = 15, face = "bold"),
#         axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
#         legend.position = "right")
# figS12d_new_amf_dev_RRN
# 
# 
# tm <- now() %>% str_split_i(pattern = " ", 1)
# fig_S12d_new_pdf <- str_c("figS12d_RRN_new_", "EPICON_amf_dev_", tm, ".pdf", sep = "")
# fig_S12d_new_jpg <- str_c("figS12d_RRN_new_", "EPICON_amf_dev_", tm, ".jpg", sep = "")
# 
# # figs were saved in 4.figs
# fig_path <- "./4.figs/"
# 
# fig_fullpath_S12d_new_pdf <- str_c(fig_path, fig_S12d_new_pdf)
# fig_fullpath_S12d_new_jpg <- str_c(fig_path, fig_S12d_new_jpg)
# 
# ggsave(fig_fullpath_S12d_new_pdf, figS12d_new_amf_dev_RRN, width = 2.3, height = 5.52)
# ggsave(fig_fullpath_S12d_new_jpg, figS12d_new_amf_dev_RRN, width = 2.3, height = 5.52)

###### diff methods PCoA #####
# data

# amp 
EPICON_amp1_meg_Cla %>% dim()
# adj table
EPICON_amp1_meg_Cla_adjGS %>% dim()
EPICON_amp1_meg_Cla_adjRRN %>% dim()
EPICON_amp1_meg_Cla_adjRRNGS %>% dim()
# meg table 
EPICON_meg_Cla %>% dim()
EPICON_meg_Cla_adj_GS %>% dim()


# sub data
EPICON_amp1_meg_Cla_trt <- EPICON_amp1_meg_Cla %>% select(Class, all_of(EPICON_metadata_amp_meg %>%
                                                                  select(Sample_ID_1) %>% pull()))

# adj table
EPICON_amp1_meg_Cla_adjGS_trt <- EPICON_amp1_meg_Cla_adjGS %>% select(Class, all_of(EPICON_metadata_amp_meg %>%
                                                                          select(Sample_ID_1) %>% pull()))
EPICON_amp1_meg_Cla_adjRRN_trt <- EPICON_amp1_meg_Cla_adjRRN %>% select(Class, all_of(EPICON_metadata_amp_meg %>%
                                                                                      select(Sample_ID_1) %>% pull()))
EPICON_amp1_meg_Cla_adjRRNGS_trt <- EPICON_amp1_meg_Cla_adjRRNGS %>% select(Class, all_of(EPICON_metadata_amp_meg %>%
                                                                                      select(Sample_ID_1) %>% pull()))

colnames(EPICON_amp1_meg_Cla_trt)[-1] <- str_c(colnames(EPICON_amp1_meg_Cla_trt)[-1], "Unc", sep = "_")

# adj colnames
colnames(EPICON_amp1_meg_Cla_adjGS_trt)[-1] <- str_c(colnames(EPICON_amp1_meg_Cla_adjGS_trt)[-1], "C", sep = "_")
colnames(EPICON_amp1_meg_Cla_adjRRN_trt)[-1] <- str_c(colnames(EPICON_amp1_meg_Cla_adjRRN_trt)[-1], "C", sep = "_")
colnames(EPICON_amp1_meg_Cla_adjRRNGS_trt)[-1] <- str_c(colnames(EPICON_amp1_meg_Cla_adjRRNGS_trt)[-1], "C", sep = "_")

# meg table
EPICON_meg_Cla_trt <- EPICON_meg_Cla %>% select(Class, all_of(EPICON_metadata_amp_meg %>%
                                                                select(Sample_ID_1) %>% pull()))

colnames(EPICON_meg_Cla_trt)[-1] <- str_c(colnames(EPICON_meg_Cla_trt)[-1], "metaG", sep = "_")

EPICON_meg_Cla_adj_GS_trt <- EPICON_meg_Cla_adj_GS %>% select(Class, all_of(EPICON_metadata_amp_meg %>%
                                                                select(Sample_ID_1) %>% pull()))

colnames(EPICON_meg_Cla_adj_GS_trt)[-1] <- str_c(colnames(EPICON_meg_Cla_adj_GS_trt)[-1], "metaG", sep = "_")


# UCT meg table
EPICON_UCT_meg_GS <- 
  EPICON_amp1_meg_Cla_trt %>% 
  left_join(EPICON_amp1_meg_Cla_adjGS_trt) %>% 
  left_join(EPICON_meg_Cla_trt)
EPICON_UCT_meg_RRN <- 
  EPICON_amp1_meg_Cla_trt %>% 
  left_join(EPICON_amp1_meg_Cla_adjRRN_trt) %>% 
  left_join(EPICON_meg_Cla_trt)
EPICON_UCT_meg_RRNGS <- 
  EPICON_amp1_meg_Cla_trt %>% 
  left_join(EPICON_amp1_meg_Cla_adjRRNGS_trt) %>% 
  left_join(EPICON_meg_Cla_trt)

# new
EPICON_UCT_amp_RRN_meg_GS <- 
  EPICON_amp1_meg_Cla_trt %>% 
  left_join(EPICON_amp1_meg_Cla_adjRRN_trt) %>% 
  left_join(EPICON_meg_Cla_adj_GS_trt)


EPICON_UCT_meg_GS_df <- EPICON_UCT_meg_GS %>%
  select(-Class) %>% as.data.frame()
rownames(EPICON_UCT_meg_GS_df) <- EPICON_UCT_meg_GS$Class
EPICON_UCT_meg_RRN_df <- EPICON_UCT_meg_RRN %>%
  select(-Class) %>% as.data.frame()
rownames(EPICON_UCT_meg_RRN_df) <- EPICON_UCT_meg_RRN$Class
EPICON_UCT_meg_RRNGS_df <- EPICON_UCT_meg_RRNGS %>%
  select(-Class) %>% as.data.frame()
rownames(EPICON_UCT_meg_RRNGS_df) <- EPICON_UCT_meg_RRNGS$Class

# new
EPICON_UCT_amp_RRN_meg_GS_df <- EPICON_UCT_amp_RRN_meg_GS %>%
  select(-Class) %>% as.data.frame()
rownames(EPICON_UCT_amp_RRN_meg_GS_df) <- EPICON_UCT_amp_RRN_meg_GS$Class


EPICON_UCT_meg_GS_df_t <- EPICON_UCT_meg_GS_df %>% t() %>% as.data.frame()
EPICON_UCT_meg_RRN_df_t <- EPICON_UCT_meg_RRN_df %>% t() %>% as.data.frame()
EPICON_UCT_meg_RRNGS_df_t <- EPICON_UCT_meg_RRNGS_df %>% t() %>% as.data.frame()

# new
EPICON_UCT_amp_RRN_meg_GS_df_t <- EPICON_UCT_amp_RRN_meg_GS_df %>% t() %>% as.data.frame()

# EPICON_pcoa_UCT_clr <- clr() %>%
#   as.data.frame()

# metadata
EPICON_UCT_meg_METADATA <- data.frame(
  Sample_ID = rownames(EPICON_UCT_meg_df_t)
) %>% mutate(
  Methods = str_split_i(Sample_ID, pattern = "_", 2)
) %>% mutate(
  sample_id = str_split_i(Sample_ID, pattern = "_", 1)
) %>% left_join(
  EPICON_metadata_amp_meg %>% select(Sample_ID_1, COMPARTMENT, TIME, Treatment), by = c("sample_id" = "Sample_ID_1")
) %>% mutate(
  TIME = str_replace(TIME, pattern = "TP0", "")
) %>% mutate(
  TIME = str_replace(TIME, pattern = "TP", "")
)

EPICON_UCT_meg_METADATA$Methods <- as.factor(EPICON_UCT_meg_METADATA$Methods)
EPICON_UCT_meg_METADATA$TIME <- EPICON_UCT_meg_METADATA$TIME %>% as.vector() %>% as.numeric()

rownames(EPICON_UCT_meg_METADATA) <- EPICON_UCT_meg_METADATA$Sample_ID

# PCoA
parse_PcoA <- function(DF, METADATA, PRE_METHOD) {
  
  # calcu euclidean dist
  DF_rel <- decostand(DF, method = PRE_METHOD)
  
  DF_dist <- vegdist(DF_rel, method = "bray")
  
  # PCoA analysis
  TMP_pcoa_result <- wcmdscale(DF_dist, k = 2, eig = TRUE)
  
  # tmp
  # return(TMP_pcoa_result)
  
  TMP_points <- as.data.frame(TMP_pcoa_result$points)
  
  colnames(TMP_points) <- c("PCoA1", "PCoA2")
  
  TMP_points1 <- TMP_points %>% mutate(
    Sample_ID = rownames(.)
  ) %>% left_join(
    METADATA, by = "Sample_ID")
  
  # eig
  all_eig <- TMP_pcoa_result$eig
  pos_eig <- all_eig[all_eig > 0]
  
  TMP_var_explained <- round(pos_eig / sum(pos_eig) * 100, 2)[1:2]
  
  
  # rlts
  pcoa_rlts <- list(
    main_df = TMP_points1,
    dist = DF_dist,
    axis_eig = TMP_var_explained
  )
  
  return(pcoa_rlts)
  
}

# amp rrn, meg gs
# UCT pcoa
EPICON_UCT_amp_RRN_meg_GS_df_t

EPICON_UCT_amp_RRN_meg_GS_pcoa <- parse_PcoA(DF = EPICON_UCT_amp_RRN_meg_GS_df_t, METADATA = EPICON_UCT_meg_METADATA, PRE_METHOD = "total")
EPICON_UCT_amp_RRN_meg_GS_pcoa_adonis2 <- 
  adonis2(EPICON_UCT_amp_RRN_meg_GS_pcoa$dist ~ Methods, data = EPICON_UCT_amp_RRN_meg_GS_pcoa$main_df %>% select(Sample_ID, Methods),
          permutations = 999)
# dim(EPICON_UCT_meg_df_t)

# UT pcoa
EPICON_UCT_amp_RRN_meg_GS_df_t_UT <- EPICON_UCT_amp_RRN_meg_GS_df_t %>% mutate(Sample_ID = rownames(.)) %>% 
  filter(str_detect(Sample_ID, pattern = "_Unc") | str_detect(Sample_ID, pattern = "_metaG")) %>% 
  select(-Sample_ID)
# dim(EPICON_UCT_meg_df_t_UT)

EPICON_UT_amp_RRN_meg_GS_pcoa <- parse_PcoA(DF = EPICON_UCT_amp_RRN_meg_GS_df_t_UT, METADATA = EPICON_UCT_meg_METADATA, PRE_METHOD = "total")
adonis2(EPICON_UT_amp_RRN_meg_GS_pcoa$dist ~ Methods, data = EPICON_UT_amp_RRN_meg_GS_pcoa$main_df %>% select(Sample_ID, Methods, TIME))


# CT pcoa
EPICON_UCT_amp_RRN_meg_GS_df_t_CT <- EPICON_UCT_amp_RRN_meg_GS_df_t %>% mutate(Sample_ID = rownames(.)) %>% 
  filter(str_detect(Sample_ID, pattern = "_C") | str_detect(Sample_ID, pattern = "_metaG")) %>% 
  select(-Sample_ID)

EPICON_CT_amp_RRN_meg_GS_pcoa <- parse_PcoA(DF = EPICON_UCT_amp_RRN_meg_GS_df_t_CT, METADATA = EPICON_UCT_meg_METADATA, PRE_METHOD = "total")
adonis2(EPICON_CT_amp_RRN_meg_GS_pcoa$dist ~ Methods, data = EPICON_CT_amp_RRN_meg_GS_pcoa$main_df %>% select(Sample_ID, Methods))


# plot
fig_4g_new_EPICON_UCT_meg_pcoa_plot <- 
  ggplot() +
  geom_path(
    data = EPICON_UCT_amp_RRN_meg_GS_pcoa$main_df,
    aes(PCoA1, -PCoA2, group = sample_id),
    colour = "grey90"
  ) +
  geom_point(
    data = EPICON_UCT_amp_RRN_meg_GS_pcoa$main_df, 
    aes(PCoA1, -PCoA2, colour = Methods),
    size = 3.2, alpha = 0.7) +
  annotate(geom = "text", x = -0.25, y = 0.32, 
           label = expression("uncorrected vs metagenome:" ~~ italic(R^2) == 0.315 ~~ italic(p) == 0.001),
           size = 3.8, parse = T, hjust = 0) +
  annotate(geom = "text", x = -0.25, y = 0.28, 
           label = expression("rrn corrected vs metagenome:" ~~ italic(R^2) == 0.184 ~~ italic(p) == 0.001),
           size = 3.8, parse = T, hjust = 0) +
  # scale_alpha(breaks = c(seq(3, 11, 2)),
  #             labels = c(seq(3, 11, 2)),
  #             range = c(0.2, 0.7)) +
  scale_colour_manual(
    limits = c("Unc", "C", "metaG"),
    labels = c("uncorrected", "rrn corrected", "metagenome"),
    values = c("#4455CC", "#FF007F", "#F5B700")
  ) +
  guides(alpha = guide_legend(title = "Week", ncol = 1),
         colour = guide_legend(title = "Method", ncol = 1)) +
  labs(x = str_c("PCoA1 (", EPICON_UCT_meg_RRNGS_pcoa$axis_eig[1], "%)"),
       y = str_c("PCoA2 (", EPICON_UCT_meg_RRNGS_pcoa$axis_eig[2], "%)")) +
  # scale_x_continuous(limits = c(-0.2, 0.3)) +
  theme_bw() +
  theme(
    axis.text = element_text(face = "bold",
                             size = 12,
                             colour = "black",
                             hjust = 0.5, vjust = 0.5),
    axis.title.x = element_text(face = "bold",
                                size = 13),
    axis.title.y = element_text(face = "bold",
                                size = 13),
    axis.text.x = element_text(vjust = 0.5, hjust = 0.5),
    plot.title = element_text(
      colour = "darkgreen", size = 18, face = "bold.italic", hjust = 0.5, vjust = 0.5
    ),
    legend.title = element_text(size = 12, colour = "black", face = "bold"),
    legend.text = element_text(size = 10, colour = "black", face = "bold"),
    legend.box = "horizontal",
    legend.position = "inside",
    legend.position.inside = c(0.15, 0.19),
    legend.background = element_rect(fill = alpha("white", 0.7), colour = NA),
    legend.spacing.y = unit(0, "cm"),
    legend.margin = margin(2, 2, 2, 2, unit = "pt")
  )
fig_4g_new_EPICON_UCT_meg_pcoa_plot


tm <- now() %>% str_split_i(pattern = " ", 1)
fig_4g_new_pdf <- str_c("fig4g_new_", "EPICON_UCT_pcoa_", tm, ".pdf", sep = "")
fig_4g_new_jpg <- str_c("fig4g_new_", "EPICON_UCT_pcoa_", tm, ".jpg", sep = "")

# figs were saved in 4.figs
fig_path <- "./4.figs/"

fig_fullpath_4g_new_pdf <- str_c(fig_path, fig_4g_new_pdf)
fig_fullpath_4g_new_jpg <- str_c(fig_path, fig_4g_new_jpg)

ggsave(fig_fullpath_4g_new_pdf, fig_4g_new_EPICON_UCT_meg_pcoa_plot, width = 7.55, height = 4.65)
ggsave(fig_fullpath_4g_new_jpg, fig_4g_new_EPICON_UCT_meg_pcoa_plot, width = 7.55, height = 4.65)


fig4_new_design <- c("AAAAAAAAAAAABBBBBBBBCCC")

fig4ghi_new <- fig_4g_new_EPICON_UCT_meg_pcoa_plot + plot_spacer() + fig_4i_new_amf_dev + plot_layout(design = fig4_new_design)
fig4ghi_new

tm <- now() %>% str_split_i(pattern = " ", 1)
fig4ghi_new_pdf <- str_c("fig4g_new_", "ghi_", tm, ".pdf", sep = "")
fig4ghi_new_jpg <- str_c("fig4g_new_", "ghi_", tm, ".jpg", sep = "")

# figs were saved in 4.figs
fig_path <- "./4.figs/"

fig_fullpath_4ghi_new_pdf <- str_c(fig_path, fig4ghi_new_pdf)
fig_fullpath_4ghi_new_jpg <- str_c(fig_path, fig4ghi_new_jpg)

ggsave(fig_fullpath_4ghi_new_pdf, fig4ghi_new, width = 15.3, height = 5.8)
ggsave(fig_fullpath_4ghi_new_jpg, fig4ghi_new, width = 15.3, height = 5.8)







# # GS
# # UCT pcoa
# EPICON_UCT_meg_GS_pcoa <- parse_PcoA(DF = EPICON_UCT_meg_GS_df_t, METADATA = EPICON_UCT_meg_METADATA, PRE_METHOD = "total")
# EPICON_UCT_meg_GS_pcoa_adonis2 <- 
#   adonis2(EPICON_UCT_meg_GS_pcoa$dist ~ Methods, data = EPICON_UCT_meg_GS_pcoa$main_df %>% select(Sample_ID, Methods),
#           permutations = 999)
# # dim(EPICON_UCT_meg_df_t)
# 
# # UT pcoa
# EPICON_UCT_meg_GS_df_t_UT <- EPICON_UCT_meg_GS_df_t %>% mutate(Sample_ID = rownames(.)) %>% 
#   filter(str_detect(Sample_ID, pattern = "_Unc") | str_detect(Sample_ID, pattern = "_metaG")) %>% 
#   select(-Sample_ID)
# # dim(EPICON_UCT_meg_df_t_UT)
# 
# EPICON_UT_meg_GS_pcoa <- parse_PcoA(DF = EPICON_UCT_meg_GS_df_t_UT , METADATA = EPICON_UCT_meg_METADATA, PRE_METHOD = "total")
# adonis2(EPICON_UT_meg_GS_pcoa$dist ~ Methods, data = EPICON_UT_meg_GS_pcoa$main_df %>% select(Sample_ID, Methods, TIME))
# 
# 
# # CT pcoa
# EPICON_UCT_meg_GS_df_t_CT <- EPICON_UCT_meg_GS_df_t %>% mutate(Sample_ID = rownames(.)) %>% 
#   filter(str_detect(Sample_ID, pattern = "_C") | str_detect(Sample_ID, pattern = "_metaG")) %>% 
#   select(-Sample_ID)
# 
# EPICON_CT_meg_GS_pcoa <- parse_PcoA(DF = EPICON_UCT_meg_GS_df_t_CT, METADATA = EPICON_UCT_meg_METADATA, PRE_METHOD = "total")
# adonis2(EPICON_CT_meg_GS_pcoa$dist ~ Methods, data = EPICON_CT_meg_GS_pcoa$main_df %>% select(Sample_ID, Methods))
# 
# 
# # plot
# figS11b_new_EPICON_UCT_meg_pcoa_plot_GS <- 
#   ggplot() +
#   geom_path(
#     data = EPICON_UCT_meg_GS_pcoa$main_df,
#     aes(PCoA1, PCoA2, group = sample_id),
#     colour = "grey90"
#   ) +
#   geom_point(
#     data = EPICON_UCT_meg_GS_pcoa$main_df, 
#     aes(PCoA1, PCoA2, colour = Methods),
#     size = 3.2, alpha = 0.7) +
#   annotate(geom = "text", x = -0.15, y = 0.30, 
#            label = expression("uncorrected vs metagenome:" ~~ italic(R^2) == 0.459 ~~ italic(p) == 0.001),
#            size = 3.8, parse = T, hjust = 0) +
#   annotate(geom = "text", x = -0.15, y = 0.25, 
#            label = expression("gs corrected vs metagenome:" ~~ italic(R^2) == 0.363 ~~ italic(p) == 0.001),
#            size = 3.8, parse = T, hjust = 0) +
#   # scale_alpha(breaks = c(seq(3, 11, 2)),
#   #             labels = c(seq(3, 11, 2)),
#   #             range = c(0.2, 0.7)) +
#   scale_colour_manual(
#     limits = c("Unc", "C", "metaG"),
#     labels = c("uncorrected", "gs corrected", "metagenome"),
#     values = c("#4455CC", "#FF007F", "#F5B700")
#   ) +
#   guides(alpha = guide_legend(title = "Week", ncol = 1),
#          colour = guide_legend(title = "Method", ncol = 1)) +
#   labs(x = str_c("PCoA1 (", EPICON_UCT_meg_GS_pcoa$axis_eig[1], "%)"),
#        y = str_c("PCoA2 (", EPICON_UCT_meg_GS_pcoa$axis_eig[2], "%)")) +
#   # scale_x_continuous(limits = c(-0.2, 0.3)) +
#   theme_bw() +
#   theme(
#     axis.text = element_text(face = "bold",
#                              size = 12,
#                              colour = "black",
#                              hjust = 0.5, vjust = 0.5),
#     axis.title.x = element_text(face = "bold",
#                                 size = 13),
#     axis.title.y = element_text(face = "bold",
#                                 size = 13),
#     axis.text.x = element_text(vjust = 0.5, hjust = 0.5),
#     plot.title = element_text(
#       colour = "darkgreen", size = 18, face = "bold.italic", hjust = 0.5, vjust = 0.5
#     ),
#     legend.title = element_text(size = 12, colour = "black", face = "bold"),
#     legend.text = element_text(size = 10, colour = "black", face = "bold"),
#     legend.box = "horizontal",
#     legend.position = "inside",
#     legend.position.inside = c(0.85, 0.2),
#     legend.background = element_rect(fill = alpha("white", 0.7), colour = NA),
#     legend.spacing.y = unit(0, "cm"),
#     legend.margin = margin(2, 2, 2, 2, unit = "pt")
#   )
# figS11b_new_EPICON_UCT_meg_pcoa_plot_GS
# 
# 
# tm <- now() %>% str_split_i(pattern = " ", 1)
# fig_S11b_new_pdf <- str_c("figS11b_new_", "EPICON_UCT_pcoa_", tm, ".pdf", sep = "")
# fig_S11b_new_jpg <- str_c("figS11b_new_", "EPICON_UCT_pcoa_", tm, ".jpg", sep = "")
# 
# # figs were saved in 4.figs
# fig_path <- "./4.figs/"
# 
# fig_fullpath_S11b_new_pdf <- str_c(fig_path, fig_S11b_new_pdf)
# fig_fullpath_S11b_new_jpg <- str_c(fig_path, fig_S11b_new_jpg)
# 
# ggsave(fig_fullpath_S11b_new_pdf, figS11b_new_EPICON_UCT_meg_pcoa_plot_GS, width = 7.55, height = 4.65)
# ggsave(fig_fullpath_S11b_new_jpg, figS11b_new_EPICON_UCT_meg_pcoa_plot_GS, width = 7.55, height = 4.65)
# 
# 
# figS11_new_design <- c("AAAAAAAAAAAABBBBBBBBCCC")
# 
# figS11bcd_new <- figS11b_new_EPICON_UCT_meg_pcoa_plot_GS + plot_spacer() + figS11d_new_amf_dev_GS + plot_layout(design = fig4_new_design)
# figS11bcd_new
# 
# tm <- now() %>% str_split_i(pattern = " ", 1)
# figS11bcd_new_pdf <- str_c("figS11_new_", "bcd_", tm, ".pdf", sep = "")
# figS11bcd_new_jpg <- str_c("figS11_new_", "bcd_", tm, ".jpg", sep = "")
# 
# # figs were saved in 4.figs
# fig_path <- "./4.figs/"
# 
# fig_fullpath_S11bcd_new_pdf <- str_c(fig_path, figS11bcd_new_pdf)
# fig_fullpath_S11bcd_new_jpg <- str_c(fig_path, figS11bcd_new_jpg)
# 
# ggsave(fig_fullpath_S11bcd_new_pdf, figS11bcd_new, width = 15.3, height = 5.8)
# ggsave(fig_fullpath_S11bcd_new_jpg, figS11bcd_new, width = 15.3, height = 5.8)
# 
# 
# 
# 
# 
# # RRN
# # UCT pcoa
# EPICON_UCT_meg_RRN_pcoa <- parse_PcoA(DF = EPICON_UCT_meg_RRN_df_t, METADATA = EPICON_UCT_meg_METADATA, PRE_METHOD = "total")
# EPICON_UCT_meg_RRN_pcoa_adonis2 <- 
#   adonis2(EPICON_UCT_meg_RRN_pcoa$dist ~ Methods, data = EPICON_UCT_meg_RRN_pcoa$main_df %>% select(Sample_ID, Methods),
#           permutations = 999)
# # dim(EPICON_UCT_meg_df_t)
# 
# # UT pcoa
# EPICON_UCT_meg_RRN_df_t_UT <- EPICON_UCT_meg_RRN_df_t %>% mutate(Sample_ID = rownames(.)) %>% 
#   filter(str_detect(Sample_ID, pattern = "_Unc") | str_detect(Sample_ID, pattern = "_metaG")) %>% 
#   select(-Sample_ID)
# # dim(EPICON_UCT_meg_df_t_UT)
# 
# EPICON_UT_meg_RRN_pcoa <- parse_PcoA(DF = EPICON_UCT_meg_RRN_df_t_UT , METADATA = EPICON_UCT_meg_METADATA, PRE_METHOD = "total")
# adonis2(EPICON_UT_meg_RRN_pcoa$dist ~ Methods, data = EPICON_UT_meg_RRN_pcoa$main_df %>% select(Sample_ID, Methods, TIME))
# 
# 
# # CT pcoa
# EPICON_UCT_meg_RRN_df_t_CT <- EPICON_UCT_meg_RRN_df_t %>% mutate(Sample_ID = rownames(.)) %>% 
#   filter(str_detect(Sample_ID, pattern = "_C") | str_detect(Sample_ID, pattern = "_metaG")) %>% 
#   select(-Sample_ID)
# 
# EPICON_CT_meg_RRN_pcoa <- parse_PcoA(DF = EPICON_UCT_meg_RRN_df_t_CT, METADATA = EPICON_UCT_meg_METADATA, PRE_METHOD = "total")
# adonis2(EPICON_CT_meg_RRN_pcoa$dist ~ Methods, data = EPICON_CT_meg_RRN_pcoa$main_df %>% select(Sample_ID, Methods))
# 
# 
# # plot
# figS12b_new_EPICON_UCT_meg_pcoa_plot_RRN <- 
#   ggplot() +
#   geom_path(
#     data = EPICON_UCT_meg_RRN_pcoa$main_df,
#     aes(PCoA1, -PCoA2, group = sample_id),
#     colour = "grey90"
#   ) +
#   geom_point(
#     data = EPICON_UCT_meg_RRN_pcoa$main_df, 
#     aes(PCoA1, -PCoA2, colour = Methods),
#     size = 3.2, alpha = 0.7) +
#   annotate(geom = "text", x = -0.15, y = 0.30, 
#            label = expression("uncorrected vs metagenome:" ~~ italic(R^2) == 0.459 ~~ italic(p) == 0.001),
#            size = 3.8, parse = T, hjust = 0) +
#   annotate(geom = "text", x = -0.15, y = 0.25, 
#            label = expression("rrn corrected vs metagenome:" ~~ italic(R^2) == "0.300" ~~ italic(p) == 0.001),
#            size = 3.8, parse = T, hjust = 0) +
#   # scale_alpha(breaks = c(seq(3, 11, 2)),
#   #             labels = c(seq(3, 11, 2)),
#   #             range = c(0.2, 0.7)) +
#   scale_colour_manual(
#     limits = c("Unc", "C", "metaG"),
#     labels = c("uncorrected", "rrn corrected", "metagenome"),
#     values = c("#4455CC", "#FF007F", "#F5B700")
#   ) +
#   guides(alpha = guide_legend(title = "Week", ncol = 1),
#          colour = guide_legend(title = "Method", ncol = 1)) +
#   labs(x = str_c("PCoA1 (", EPICON_UCT_meg_RRN_pcoa$axis_eig[1], "%)"),
#        y = str_c("PCoA2 (", EPICON_UCT_meg_RRN_pcoa$axis_eig[2], "%)")) +
#   # scale_x_continuous(limits = c(-0.2, 0.3)) +
#   theme_bw() +
#   theme(
#     axis.text = element_text(face = "bold",
#                              size = 12,
#                              colour = "black",
#                              hjust = 0.5, vjust = 0.5),
#     axis.title.x = element_text(face = "bold",
#                                 size = 13),
#     axis.title.y = element_text(face = "bold",
#                                 size = 13),
#     axis.text.x = element_text(vjust = 0.5, hjust = 0.5),
#     plot.title = element_text(
#       colour = "darkgreen", size = 18, face = "bold.italic", hjust = 0.5, vjust = 0.5
#     ),
#     legend.title = element_text(size = 12, colour = "black", face = "bold"),
#     legend.text = element_text(size = 10, colour = "black", face = "bold"),
#     legend.box = "horizontal",
#     legend.position = "inside",
#     legend.position.inside = c(0.85, 0.2),
#     legend.background = element_rect(fill = alpha("white", 0.7), colour = NA),
#     legend.spacing.y = unit(0, "cm"),
#     legend.margin = margin(2, 2, 2, 2, unit = "pt")
#   )
# figS12b_new_EPICON_UCT_meg_pcoa_plot_RRN
# 
# 
# tm <- now() %>% str_split_i(pattern = " ", 1)
# fig_S12b_new_pdf <- str_c("figS12b_new_", "EPICON_UCT_pcoa_", tm, ".pdf", sep = "")
# fig_S12b_new_jpg <- str_c("figS12b_new_", "EPICON_UCT_pcoa_", tm, ".jpg", sep = "")
# 
# # figs were saved in 4.figs
# fig_path <- "./4.figs/"
# 
# fig_fullpath_S12b_new_pdf <- str_c(fig_path, fig_S12b_new_pdf)
# fig_fullpath_S12b_new_jpg <- str_c(fig_path, fig_S12b_new_jpg)
# 
# ggsave(fig_fullpath_S12b_new_pdf, figS12b_new_EPICON_UCT_meg_pcoa_plot_RRN, width = 7.55, height = 4.65)
# ggsave(fig_fullpath_S12b_new_jpg, figS12b_new_EPICON_UCT_meg_pcoa_plot_RRN, width = 7.55, height = 4.65)
# 
# 
# figS12bcd_new_design <- c("AAAAAAAAAAAABBBBBBBBCCC")
# 
# figS12bcd_new <- figS12b_new_EPICON_UCT_meg_pcoa_plot_RRN + plot_spacer() + figS12d_new_amf_dev_RRN + plot_layout(design = figS12bcd_new_design)
# figS12bcd_new
# 
# tm <- now() %>% str_split_i(pattern = " ", 1)
# figS12bcd_new_pdf <- str_c("figS12_new_", "bcd_", tm, ".pdf", sep = "")
# figS12bcd_new_jpg <- str_c("figS12_new_", "bcd_", tm, ".jpg", sep = "")
# 
# # figs were saved in 4.figs
# fig_path <- "./4.figs/"
# 
# fig_fullpath_S12bcd_new_pdf <- str_c(fig_path, figS12bcd_new_pdf)
# fig_fullpath_S12bcd_new_jpg <- str_c(fig_path, figS12bcd_new_jpg)
# 
# ggsave(fig_fullpath_S12bcd_new_pdf, figS12bcd_new, width = 15.3, height = 5.8)
# ggsave(fig_fullpath_S12bcd_new_jpg, figS12bcd_new, width = 15.3, height = 5.8)



