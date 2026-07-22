library(readr)
library(tidyr)
library(dplyr)
library(ggplot2)
library(stringr)

n2_gff_lon<- readr::read_tsv("../processed_data/gff/N2.WBonly.WS283.PConly.gff3",col_names = c("seqid","source","type","start","end","score","strand","phase","attributes"))
af_gff_lon<- readr::read_tsv("../processed_data/gff/c_briggsae.PRJNA10731.WS280.protein_coding.longest.gff",col_names = c("seqid","source","type","start","end","score","strand","phase","attributes"))
qx_gff_lon<- readr::read_tsv("../processed_data/gff/c_briggsae.QX1410_20250929.csq.longest.gff",col_names = c("seqid","source","type","start","end","score","strand","phase","attributes"))
cgc2_gff_lon <- readr::read_tsv("../processed_data/gff/CGC2.softMasked.braker.longest.gff3",col_names = c("seqid","source","type","start","end","score","strand","phase","attributes"))

qx_gff_ori <- readr::read_tsv("../processed_data/gff/c_briggsae.QX1410_20250929.csq.gff",col_names = c("seqid","source","type","start","end","score","strand","phase","attributes"))
cgc2_gff_ori <- readr::read_tsv("../processed_data/gff/CGC2.softMasked.Feb2026.braker.gff",col_names = c("seqid","source","type","start","end","score","strand","phase","attributes"))

orthos <- readr::read_tsv("../processed_data/orthofinder/briggsae/Orthogroups.tsv") %>% 
  dplyr::rename(QX1410=c_briggsae.QX1410_20250929.csq.longest.protein,
                CGC2=CGC2.softMasked.braker.longest.protein,
                AF16=c_briggsae.PRJNA10731.WS280.protein_coding.longest.prot,
                N2=N2.WBonly.WS283.PConly.prot)

orthos_counts <- orthos %>%
  dplyr::mutate(
    dplyr::across(
      -Orthogroup,
      ~ ifelse(
        is.na(.),
        NA_integer_,
        stringr::str_count(., ",") + 1),.names = "{.col}_counts")) 

all_sc <- orthos_counts %>% dplyr::filter(N2_counts==1 & QX1410_counts==1 & AF16_counts==1 & CGC2_counts==1)
sc_n2af <- orthos_counts %>% dplyr::filter(N2_counts==1 & AF16_counts==1)


sc_n2qx <- orthos_counts %>% dplyr::filter(N2_counts==1 & QX1410_counts==1) %>% dplyr::select(Orthogroup,N2,QX1410)
sc_n2cg<- orthos_counts %>% dplyr::filter(N2_counts==1 & CGC2_counts==1) %>% dplyr::select(Orthogroup,N2,CGC2)
sc_afqx <- orthos_counts %>% dplyr::filter(AF16_counts==1 & QX1410_counts==1) %>% dplyr::select(Orthogroup,AF16,QX1410) %>%
  dplyr::filter(!(Orthogroup %in% sc_n2qx$Orthogroup))
sc_afcg<- orthos_counts %>% dplyr::filter(AF16_counts==1 & CGC2_counts==1) %>% dplyr::select(Orthogroup,AF16,CGC2) %>%
  dplyr::filter(!(Orthogroup %in% sc_n2cg$Orthogroup))

#1:N:N:N
stable_3way<- orthos_counts %>% dplyr::filter(N2_counts==1 & CGC2_counts == AF16_counts & AF16_counts == QX1410_counts & QX1410_counts != 1)

# ggplot(stable_3way, aes(x = CGC2_counts)) +
#   geom_histogram(binwidth = 1, boundary = 0.5, color = "black", fill = "steelblue") +
#   scale_x_continuous(breaks = seq(min(stable_3way$CGC2_counts),
#                                   max(stable_3way$CGC2_counts), by = 1)) +
#   labs(
#     x = "Number of stable copies",
#     y = "Number of orthogroups",
#     title = "Value of N in 1:N:N:N (for ortholog copy ratio N2:CGC2:AF16:QX1410)"
#   ) +
#   theme_classic()

#1:N:?:N
stable_2way <- orthos_counts %>% dplyr::filter(N2_counts==1 & CGC2_counts==QX1410_counts & QX1410_counts != 1 & !(Orthogroup %in% stable_3way$Orthogroup))

# ggplot(stable_2way, aes(x = CGC2_counts)) +
#   geom_histogram(binwidth = 1, boundary = 0.5, color = "black", fill = "steelblue") +
#   scale_x_continuous(breaks = seq(min(stable_2way$CGC2_counts),
#                                   max(stable_2way$CGC2_counts), by = 1)) +
#   labs(
#     x = "Number of stable copies",
#     y = "Number of orthogroups",
#     title = "Value of N in 1:N:?:N (for ortholog copy ratio N2:CGC2:AF16:QX1410)"
#   ) +
#   theme_classic()

#N:N:N:N
stable_4way <- orthos_counts %>% dplyr::filter(N2_counts==CGC2_counts & CGC2_counts == AF16_counts & AF16_counts == QX1410_counts & QX1410_counts != 1)

# ggplot(stable_4way, aes(x = CGC2_counts)) +
#   geom_histogram(binwidth = 1, boundary = 0.5, color = "black", fill = "steelblue") +
#   scale_x_continuous(breaks = seq(min(stable_4way$CGC2_counts),
#                                   max(stable_4way$CGC2_counts), by = 1)) +
#   labs(
#     x = "Number of stable copies",
#     y = "Number of orthogroups",
#     title = "Value of N in N:N:N:N (for ortholog copy ratio N2:CGC2:AF16:QX1410)"
#   ) +
#   theme_classic()

#N:N:?:N
stable_3way_incN2 <- orthos_counts %>% dplyr::filter(N2_counts==CGC2_counts & CGC2_counts == QX1410_counts & QX1410_counts != 1 & !(Orthogroup %in% stable_4way$Orthogroup))

# ggplot(stable_3way_incN2, aes(x = CGC2_counts)) +
#   geom_histogram(binwidth = 1, boundary = 0.5, color = "black", fill = "steelblue") +
#   scale_x_continuous(breaks = seq(min(stable_3way_incN2$CGC2_counts),
#                                   max(stable_3way_incN2$CGC2_counts), by = 1)) +
#   labs(
#     x = "Number of stable copies",
#     y = "Number of orthogroups",
#     title = "Value of N in N:N:?:N (for ortholog copy ratio N2:CGC2:AF16:QX1410)"
#   ) +
#   theme_classic()

#?:N:N:N
stable_3way_cbonly <- orthos_counts %>% dplyr::filter(CGC2_counts == AF16_counts & AF16_counts == QX1410_counts & QX1410_counts != 1 & !(Orthogroup %in% stable_4way$Orthogroup) & !(Orthogroup %in% stable_3way$Orthogroup))

af_alias <- af_gff_lon %>%
  dplyr::filter(type=="mRNA") %>%
  tidyr::separate(attributes,into=c("ID","Parent","Name","locus","wormpep"),sep = ";" ) %>%
  dplyr::mutate(tmpwormpep=ifelse(is.na(wormpep),locus,wormpep)) %>%
  dplyr::mutate(locus=ifelse(is.na(wormpep),gsub("\\..*","",gsub("Name=","",Name)),locus)) %>%
  dplyr::mutate(locus=gsub("locus=Cbr-","",locus),ID=gsub("ID=","",ID)) %>%
  dplyr::select(-wormpep) %>%
  dplyr::rename(wormpep=tmpwormpep) %>%
  dplyr::select(ID,locus)

n2_l1 <- n2_gff_lon %>%
  dplyr::filter(type=="gene") %>%
  tidyr::separate(attributes,into=c("p1","Alias"),extra = "merge",sep=";Alias=") %>%
  tidyr::separate(p1,into=c("ID","Name","extra"),extra = "merge",sep = ";") %>%
  tidyr::separate(Alias,into=c("alias1","alias2"),sep=",") %>%
  dplyr::mutate(alias1=gsub("Alias=","",alias1),
                ID=gsub("ID=Gene:","",ID)) %>%
  dplyr::select(ID,locus=alias1)

n2_alias <- n2_gff_lon %>%
  dplyr::filter(type=="mRNA") %>%
  tidyr::separate(attributes,into=c("ID","Parent","extra"),extra="merge",sep=";") %>%
  dplyr::select(ID,Parent) %>%
  dplyr::mutate(ID=gsub("ID=","",ID),Parent=gsub("Parent=Gene:","",Parent)) %>%
  dplyr::left_join(n2_l1,by=c("Parent"="ID")) %>%
  dplyr::select(-Parent)

CGC2_tranbyog <- orthos %>%
  dplyr::select(Orthogroup, CGC2_transcript = CGC2) %>%
  tidyr::separate_longer_delim(CGC2_transcript, delim = ",") %>%
  dplyr::mutate(CGC2_transcript = trimws(CGC2_transcript)) %>%
  dplyr::filter(!is.na(CGC2_transcript), CGC2_transcript != "")

N2_tranbyog <- orthos %>%
  dplyr::select(Orthogroup, N2_transcript = N2) %>%
  tidyr::separate_longer_delim(N2_transcript, delim = ",") %>%
  dplyr::mutate(N2_transcript = trimws(N2_transcript)) %>%
  dplyr::filter(!is.na(N2_transcript), N2_transcript != "")

AF16_tranbyog <- orthos %>%
  dplyr::select(Orthogroup, AF16_transcript = AF16) %>%
  tidyr::separate_longer_delim(AF16_transcript, delim = ",") %>%
  dplyr::mutate(AF16_transcript = trimws(AF16_transcript)) %>%
  dplyr::filter(!is.na(AF16_transcript), AF16_transcript != "")

QX1410_tranbyog <- orthos %>%
  dplyr::select(Orthogroup, QX1410_transcript = QX1410) %>%
  tidyr::separate_longer_delim(QX1410_transcript, delim = ",") %>%
  dplyr::mutate(QX1410_transcript = trimws(QX1410_transcript)) %>%
  dplyr::filter(!is.na(QX1410_transcript), QX1410_transcript != "")


CGC2_to_N2_best <- readr::read_tsv("../processed_data/prot/qCG_lN2.pb.out",col_names = c("query","subject","ident","length","mismatch","gapop","qstart","qend","sstart","send","eval","bitscore")) %>%
  dplyr::group_by(query) %>%
  dplyr::filter(eval < 0.05) %>%
  dplyr::arrange(query,desc(bitscore),eval) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

N2_to_CGC2_best <- readr::read_tsv("../processed_data/prot/qN2_lCG.pb.out",col_names = c("query","subject","ident","length","mismatch","gapop","qstart","qend","sstart","send","eval","bitscore")) %>%
  dplyr::group_by(query) %>%
  dplyr::filter(eval < 0.05) %>%
  dplyr::arrange(query,desc(bitscore),eval) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

N2_to_CGC2_RBBH <- CGC2_to_N2_best %>%
  inner_join(N2_to_CGC2_best,
             by = c("query" = "subject",
                    "subject" = "query"),
             suffix = c("_CGC2", "_N2")) %>%
  dplyr::select(CGC2_transcript=query,N2_transcript=subject,ident_CGC2,ident_N2,bitscore_CGC2,bitscore_N2) %>%
  dplyr::mutate(N2_transcript=gsub(":","_",N2_transcript)) %>%
  dplyr::left_join(N2_tranbyog,by="N2_transcript") %>%
  dplyr::rename(N2_orthogroup=Orthogroup) %>%
  dplyr::left_join(CGC2_tranbyog,by="CGC2_transcript") %>%
  dplyr::rename(CGC2_orthogroup=Orthogroup) %>%
  dplyr::filter(N2_orthogroup==CGC2_orthogroup) %>%
  dplyr::left_join(n2_alias %>% dplyr::mutate(ID=gsub(":","_",ID)),by=c("N2_transcript"="ID"))

CGC2_to_AF_best <- readr::read_tsv("../processed_data/prot/qCG_lAF.pb.out",col_names = c("query","subject","ident","length","mismatch","gapop","qstart","qend","sstart","send","eval","bitscore")) %>%
  dplyr::group_by(query) %>%
  dplyr::filter(eval < 0.05) %>%
  dplyr::arrange(query,desc(bitscore),eval) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

AF_to_CGC2_best <- readr::read_tsv("../processed_data/prot/qAF_lCG.pb.out",col_names = c("query","subject","ident","length","mismatch","gapop","qstart","qend","sstart","send","eval","bitscore")) %>%
  dplyr::group_by(query) %>%
  dplyr::filter(eval < 0.05) %>%
  dplyr::arrange(query,desc(bitscore),eval) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

AF_to_CGC2_RBBH <- CGC2_to_AF_best %>%
  inner_join(AF_to_CGC2_best,
             by = c("query" = "subject",
                    "subject" = "query"),
             suffix = c("_CGC2", "_AF")) %>%
  dplyr::select(CGC2_transcript=query,AF16_transcript=subject,ident_CGC2,ident_AF,bitscore_CGC2,bitscore_AF) %>%
  dplyr::mutate(AF16_transcript=gsub(":","_",AF16_transcript)) %>%
  dplyr::left_join(AF16_tranbyog,by="AF16_transcript") %>%
  dplyr::rename(AF_orthogroup=Orthogroup) %>%
  dplyr::left_join(CGC2_tranbyog,by="CGC2_transcript") %>%
  dplyr::rename(CGC2_orthogroup=Orthogroup) %>%
  dplyr::filter(AF_orthogroup==CGC2_orthogroup) %>%
  dplyr::left_join(af_alias %>% dplyr::mutate(ID=gsub(":","_",ID)),by=c("AF16_transcript"="ID"))


sc_n2cg_wnames <- sc_n2cg %>% dplyr::left_join(n2_alias %>% dplyr::mutate(ID=gsub(":","_",ID)),by=c("N2"="ID"))
sc_afcg_wnames <- sc_afcg %>% dplyr::left_join(af_alias %>% dplyr::mutate(ID=gsub(":","_",ID)),by=c("AF16"="ID"))

#1:N:N:N
stable_3way_rbbh_af <- AF_to_CGC2_RBBH %>% 
  #dplyr::filter(!(CGC2_orthogroup %in% direct_anno_CGC2$Orthogroup)) %>% #this is redundant, given that stable 3way cannot have 1:1 orthologs
  dplyr::filter(CGC2_orthogroup %in% stable_3way$Orthogroup) %>%
  dplyr::arrange(CGC2_orthogroup) %>%
  dplyr::left_join(AF16_tranbyog %>% dplyr::group_by(Orthogroup)%>% dplyr::summarise(AF16_count=n()),by=c("AF_orthogroup"="Orthogroup")) %>%
  dplyr::left_join(CGC2_tranbyog %>% dplyr::group_by(Orthogroup)%>% dplyr::summarise(CGC2_count=n()),by=c("CGC2_orthogroup"="Orthogroup")) %>%
  dplyr::mutate(has_name=ifelse(grepl("CBG",locus),"unnamed","named")) %>%
  dplyr::group_by(CGC2_orthogroup) %>%
  dplyr::mutate(mapped_count=n()) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(CGC2_orthogroup,has_name) %>%
  dplyr::mutate(mapped_count_named=n()) %>%
  dplyr::ungroup() 

af_mapped_direct_1 <- stable_3way_rbbh_af %>%
  dplyr::group_by(AF_orthogroup) %>%
  dplyr::filter(
    mapped_count == AF16_count,
    all(has_name == "named")
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(Orthogroup=CGC2_orthogroup,CGC2_transcript,AF16_transcript,ident_CGC2,name=locus,-CGC2_count) %>%
  dplyr::mutate(name_source="AF16",
                name_method="direct_map_NN",
                propagate_source=NA)  %>%
  dplyr::rename(mapped_transcript=AF16_transcript)


all_mapped_some_named <- stable_3way_rbbh_af %>%
  dplyr::group_by(AF_orthogroup) %>%
  dplyr::filter(
    mapped_count == AF16_count,
    any(has_name == "named"),
    any(has_name == "unnamed")
  ) %>%
  dplyr::ungroup()%>%
  dplyr::select(CGC2_transcript,AF16_transcript,ident_CGC2,locus,Orthogroup=CGC2_orthogroup,CGC2_count)

some_mapped_propagate <- all_mapped_some_named %>%
  dplyr::filter(Orthogroup %in% (all_mapped_some_named %>% dplyr::filter(grepl("\\.",locus)))$Orthogroup) %>%
  tidyr::separate(locus,into=c("root","enum"),sep="\\.") %>%
  dplyr::group_by(Orthogroup) %>%
  dplyr::mutate(
    enum = {
      x <- as.integer(enum)
      available <- setdiff(1:4, x[!is.na(x)]) #this assumnes <4 members per OG
      
      replace(
        x,
        is.na(x),
        available[seq_len(sum(is.na(x)))]
      )
    }
  ) %>%
  dplyr::mutate(
    propagate_source = paste(
      CGC2_transcript[!stringr::str_starts(root, "CBG")],
      collapse = ","
    )
  ) %>%
  ungroup() %>%
  dplyr::mutate(
    root = {
      non_cbg <- unique(root[!stringr::str_starts(root, "CBG")])
      
      if (length(non_cbg) == 1L) {
        dplyr::if_else(
          stringr::str_starts(root, "CBG"),
          non_cbg[[1]],
          root
        )
      } else {
        root
      }
    }
  ) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(name=paste0(root,".",enum)) %>%
  dplyr::select(-root,-enum,-CGC2_count) %>%
  dplyr::mutate(name_method="propagate_NN_ex") %>%
  dplyr::mutate(name_source="AF16") %>%
  dplyr::rename(mapped_transcript=AF16_transcript)


some_mapped_propagate_2 <- all_mapped_some_named %>% 
  dplyr::filter(!(Orthogroup %in% unique(some_mapped_propagate$Orthogroup))) %>%
  dplyr::group_by(Orthogroup) %>%
  dplyr::mutate(
    n_unique_non_CBG = dplyr::n_distinct(
      locus[!stringr::str_starts(locus, "CBG")]
    )
  ) %>%
  dplyr::ungroup() %>%
  dplyr::filter(n_unique_non_CBG == 1) %>%
  dplyr::group_by(Orthogroup) %>%
  dplyr::mutate(
    original_locus = unique(
      locus[!is.na(locus) & !stringr::str_starts(locus, "CBG")]
    )[[1]],
    
    locus = dplyr::if_else(
      !stringr::str_starts(locus, "CBG"),
      paste0(original_locus, ".1"),
      paste0(
        original_locus,
        ".",
        cumsum(stringr::str_starts(locus, "CBG")) + 1L
      )
    )
  ) %>%
  dplyr::mutate(
    propagate_source = CGC2_transcript[
      !stringr::str_starts(locus, "CBG")
    ][1]
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(-original_locus,-CGC2_count,-n_unique_non_CBG) %>%
  dplyr::mutate(name_method="propagate_NN") %>%
  dplyr::mutate(name_source="AF16") %>%
  dplyr::rename(name=locus) %>%
  dplyr::rename(mapped_transcript=AF16_transcript)


some_mapped_direct <- all_mapped_some_named %>% 
  dplyr::filter(!(Orthogroup %in% unique(some_mapped_propagate$Orthogroup))) %>%
  dplyr::group_by(Orthogroup) %>%
  dplyr::mutate(
    n_unique_non_CBG = dplyr::n_distinct(
      locus[!stringr::str_starts(locus, "CBG")]
    )
  ) %>%
  dplyr::ungroup() %>%
  dplyr::filter(n_unique_non_CBG != 1) %>%
  dplyr::mutate(propagate_source=NA,
                name_method="direct_NN_partial",
                name_source="AF16") %>%
  dplyr::rename(name=locus) %>%
  dplyr::select(-CGC2_count,-n_unique_non_CBG) %>%
  dplyr::rename(mapped_transcript=AF16_transcript)


stable_3way_rbbh_n2 <- N2_to_CGC2_RBBH %>% 
  #dplyr::filter(!(CGC2_orthogroup %in% direct_anno_CGC2$Orthogroup)) %>% #this is redundant, given that stable 3way cannot have 1:1 orthologs
  dplyr::filter(CGC2_orthogroup %in% stable_3way$Orthogroup &
                !(CGC2_orthogroup %in% af_mapped_direct_1$Orthogroup) &
                !(CGC2_orthogroup %in% all_mapped_some_named$Orthogroup)) %>%
  dplyr::arrange(CGC2_orthogroup) %>%
  dplyr::left_join(N2_tranbyog %>% dplyr::group_by(Orthogroup)%>% dplyr::summarise(N2_count=n()),by=c("N2_orthogroup"="Orthogroup")) %>%
  dplyr::left_join(CGC2_tranbyog %>% dplyr::group_by(Orthogroup)%>% dplyr::summarise(CGC2_count=n()),by=c("CGC2_orthogroup"="Orthogroup")) %>%
  dplyr::mutate(has_name=ifelse(grepl("CBG",locus),"unnamed","named")) %>%
  dplyr::group_by(CGC2_orthogroup) %>%
  dplyr::mutate(mapped_count=n()) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(CGC2_orthogroup,has_name) %>%
  dplyr::mutate(mapped_count_named=n()) %>%
  dplyr::ungroup() 

ele_propagate_1 <- stable_3way %>%
  dplyr::filter(Orthogroup %in% stable_3way_rbbh_n2$CGC2_orthogroup) %>%
  dplyr::select(Orthogroup, CGC2_transcript=CGC2) %>%
  tidyr::separate_longer_delim(CGC2_transcript, delim = ", ") %>%
  dplyr:: left_join(stable_3way_rbbh_n2 %>%
  dplyr::select(propagate_source=CGC2_transcript,N2_transcript,ident_CGC2,CGC2_orthogroup,locus) %>%
  dplyr::arrange(CGC2_orthogroup),by=c("Orthogroup"="CGC2_orthogroup")) %>%
  dplyr::mutate(name_source="N2",name_method="propagate_1N") %>%
  dplyr::group_by(Orthogroup) %>%
  dplyr::mutate(
    enum = dplyr::row_number(),
    name = paste0(locus, ".", enum)) %>%
  dplyr::ungroup() %>%
  dplyr::select(-enum,-locus) %>%
  dplyr::rename(mapped_transcript=N2_transcript)

named_S3W <- rbind(af_mapped_direct_1,
                   some_mapped_propagate,
                   some_mapped_propagate_2,
                   ele_propagate_1,
                   some_mapped_direct)
unnamed_S3W <- stable_3way %>% dplyr::filter(!(Orthogroup %in% named_S3W$Orthogroup))

#1:N:?:N
S2W_focal <- stable_2way %>% dplyr::filter(CGC2_counts <= 4)

stable_2way_rbbh_n2 <- N2_to_CGC2_RBBH %>% 
  #dplyr::filter(!(CGC2_orthogroup %in% direct_anno_CGC2$Orthogroup)) %>% #this is redundant, given that stable 3way cannot have 1:1 orthologs
  dplyr::filter(CGC2_orthogroup %in% S2W_focal$Orthogroup) %>%
  #                 !(CGC2_orthogroup %in% all_mapped_all_named$CGC2_orthogroup) &
  #                 !(CGC2_orthogroup %in% all_mapped_some_named$Orthogroup)) %>%
  dplyr::arrange(CGC2_orthogroup) %>%
  dplyr::left_join(N2_tranbyog %>% dplyr::group_by(Orthogroup)%>% dplyr::summarise(N2_count=n()),by=c("N2_orthogroup"="Orthogroup")) %>%
  dplyr::left_join(CGC2_tranbyog %>% dplyr::group_by(Orthogroup)%>% dplyr::summarise(CGC2_count=n()),by=c("CGC2_orthogroup"="Orthogroup")) %>%
  dplyr::mutate(has_name=ifelse(grepl("CBG",locus),"unnamed","named")) %>%
  dplyr::group_by(CGC2_orthogroup) %>%
  dplyr::mutate(mapped_count=n()) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(CGC2_orthogroup,has_name) %>%
  dplyr::mutate(mapped_count_named=n()) %>%
  dplyr::ungroup() 

named_S2W <- stable_2way %>%
  dplyr::filter(Orthogroup %in% stable_2way_rbbh_n2$CGC2_orthogroup) %>%
  dplyr::select(Orthogroup, CGC2_transcript=CGC2) %>%
  tidyr::separate_longer_delim(CGC2_transcript, delim = ", ") %>%
  dplyr:: left_join(stable_2way_rbbh_n2 %>%
                      dplyr::select(propagate_source=CGC2_transcript,N2_transcript,ident_CGC2,CGC2_orthogroup,locus) %>%
                      dplyr::arrange(CGC2_orthogroup),by=c("Orthogroup"="CGC2_orthogroup")) %>%
  dplyr::mutate(name_source="N2",name_method="propagate_1N_unkAF") %>%
  dplyr::group_by(Orthogroup) %>%
  dplyr::mutate(
    enum = dplyr::row_number(),
    name = paste0(locus, ".", enum)) %>%
  dplyr::ungroup() %>%
  dplyr::select(-enum,-locus) %>%
  dplyr::rename(mapped_transcript=N2_transcript)

unnamed_S2W <- stable_2way %>% dplyr::filter(!(Orthogroup %in% named_S2W$Orthogroup))

#N:N:N:N
S4W_focal <- stable_4way %>% dplyr::filter(CGC2_counts <= 4)

stable_4way_rbbh_af <- AF_to_CGC2_RBBH %>% 
  dplyr::filter(CGC2_orthogroup %in% S4W_focal$Orthogroup) %>%
  dplyr::arrange(CGC2_orthogroup) %>%
  dplyr::left_join(AF16_tranbyog %>% dplyr::group_by(Orthogroup)%>% dplyr::summarise(AF16_count=n()),by=c("AF_orthogroup"="Orthogroup")) %>%
  dplyr::left_join(CGC2_tranbyog %>% dplyr::group_by(Orthogroup)%>% dplyr::summarise(CGC2_count=n()),by=c("CGC2_orthogroup"="Orthogroup")) %>%
  dplyr::mutate(has_name=ifelse(grepl("CBG",locus),"unnamed","named")) %>%
  dplyr::group_by(CGC2_orthogroup) %>%
  dplyr::mutate(mapped_count=n()) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(CGC2_orthogroup,has_name) %>%
  dplyr::mutate(mapped_count_named=n()) %>%
  dplyr::ungroup() 

#if all group members are named, map names directly
af_mapped_direct_2 <- stable_4way_rbbh_af %>%
  dplyr::group_by(AF_orthogroup) %>%
  dplyr::filter(
    mapped_count == AF16_count,
    all(has_name == "named")
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(Orthogroup=CGC2_orthogroup,CGC2_transcript,AF16_transcript,ident_CGC2,name=locus,-CGC2_count) %>%
  dplyr::mutate(name_source="AF16",
                name_method="direct_map_NNN",
                propagate_source=NA)  %>%
  dplyr::rename(mapped_transcript=AF16_transcript)


all_mapped_some_named_2 <- stable_4way_rbbh_af %>%
  dplyr::group_by(AF_orthogroup) %>%
  dplyr::filter(
    mapped_count == AF16_count,
    any(has_name == "named"),
    any(has_name == "unnamed")
  ) %>%
  dplyr::ungroup()%>%
  dplyr::select(CGC2_transcript,AF16_transcript,ident_CGC2,locus,Orthogroup=CGC2_orthogroup,CGC2_count)

#if some are named, and they already posses gene names with paralog suffixes, expand the existing suffix pool
some_mapped_propagate_3 <- all_mapped_some_named_2 %>%
  dplyr::filter(Orthogroup %in% (all_mapped_some_named_2 %>% dplyr::filter(grepl("\\.",locus)))$Orthogroup) %>%
  tidyr::separate(locus,into=c("root","enum"),sep="\\.") %>%
  dplyr::mutate(
    enum = ifelse(
      grepl("^[A-Za-z]$", enum),
      match(tolower(enum), letters),
      suppressWarnings(as.integer(enum)))) %>%
  dplyr::group_by(Orthogroup) %>%
  dplyr::mutate(
    enum = {
      x <- as.integer(enum)
      available <- setdiff(1:4, x[!is.na(x)]) #this assumnes <4 members per OG
      
      replace(
        x,
        is.na(x),
        available[seq_len(sum(is.na(x)))]
      )
    }
  ) %>%
  dplyr::mutate(
    propagate_source = paste(
      CGC2_transcript[!stringr::str_starts(root, "CBG")],
      collapse = ","
    )
  ) %>%
  ungroup() %>%
  dplyr::mutate(
    root = {
      non_cbg <- unique(root[!stringr::str_starts(root, "CBG")])
      
      if (length(non_cbg) == 1L) {
        dplyr::if_else(
          stringr::str_starts(root, "CBG"),
          non_cbg[[1]],
          root
        )
      } else {
        root
      }
    }
  ) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(name=paste0(root,".",enum)) %>%
  dplyr::select(-root,-enum,-CGC2_count) %>%
  dplyr::mutate(name_method="propagate_NNN_ex") %>%
  dplyr::mutate(name_source="AF16") %>%
  dplyr::rename(mapped_transcript=AF16_transcript)

#otherwise, if only one is named, generate new set of suffixes by enumerating paralogs, starting the count with the ortholog with an informative name.
some_mapped_propagate_4 <- all_mapped_some_named_2 %>% 
  dplyr::filter(!(Orthogroup %in% unique(some_mapped_propagate_3$Orthogroup))) %>%
  dplyr::group_by(Orthogroup) %>%
  dplyr::mutate(
    n_unique_non_CBG = dplyr::n_distinct(
      locus[!stringr::str_starts(locus, "CBG")]
    )
  ) %>%
  dplyr::ungroup() %>%
  dplyr::filter(n_unique_non_CBG == 1) %>%
  dplyr::group_by(Orthogroup) %>%
  dplyr::mutate(
    original_locus = unique(
      locus[!is.na(locus) & !stringr::str_starts(locus, "CBG")]
    )[[1]],
    
    locus = dplyr::if_else(
      !stringr::str_starts(locus, "CBG"),
      paste0(original_locus, ".1"),
      paste0(
        original_locus,
        ".",
        cumsum(stringr::str_starts(locus, "CBG")) + 1L
      )
    )
  ) %>%
  dplyr::mutate(
    propagate_source = CGC2_transcript[
      !stringr::str_starts(locus, "CBG")
    ][1]
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(-original_locus,-CGC2_count,-n_unique_non_CBG) %>%
  dplyr::mutate(name_method="propagate_NNN") %>%
  dplyr::mutate(name_source="AF16") %>%
  dplyr::rename(name=locus) %>%
  dplyr::rename(mapped_transcript=AF16_transcript)

#otherwise, if multiple are named, do not propagate suffix, and partially assign names to members have a known ortholog
#these don't appear to be encountered in this pattern block
some_mapped_direct_2 <- all_mapped_some_named_2 %>% 
  dplyr::filter(!(Orthogroup %in% unique(some_mapped_propagate_3$Orthogroup))) %>%
  dplyr::group_by(Orthogroup) %>%
  dplyr::mutate(
    n_unique_non_CBG = dplyr::n_distinct(
      locus[!stringr::str_starts(locus, "CBG")]
    )
  ) %>%
  dplyr::ungroup() %>%
  dplyr::filter(n_unique_non_CBG != 1) %>%
  dplyr::mutate(propagate_source=NA,
                name_method="direct_NN_partial",
                name_source="AF16") %>%
  dplyr::rename(name=locus) %>%
  dplyr::select(-CGC2_count,-n_unique_non_CBG) %>%
  dplyr::rename(mapped_transcript=AF16_transcript)

#if none are named, we resort to N2 for names
stable_4way_rbbh_n2 <- N2_to_CGC2_RBBH %>% 
  dplyr::filter(CGC2_orthogroup %in% S4W_focal$Orthogroup &
                !(CGC2_orthogroup %in% af_mapped_direct_2$Orthogroup) &
                !(CGC2_orthogroup %in% all_mapped_some_named_2$Orthogroup)) %>%
  dplyr::arrange(CGC2_orthogroup) %>%
  dplyr::left_join(N2_tranbyog %>% dplyr::group_by(Orthogroup)%>% dplyr::summarise(N2_count=n()),by=c("N2_orthogroup"="Orthogroup")) %>%
  dplyr::left_join(CGC2_tranbyog %>% dplyr::group_by(Orthogroup)%>% dplyr::summarise(CGC2_count=n()),by=c("CGC2_orthogroup"="Orthogroup")) %>%
  dplyr::mutate(has_name=ifelse(grepl("CBG",locus),"unnamed","named")) %>%
  dplyr::group_by(CGC2_orthogroup) %>%
  dplyr::mutate(mapped_count=n()) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(CGC2_orthogroup,has_name) %>%
  dplyr::mutate(mapped_count_named=n()) %>%
  dplyr::ungroup() 

#if all members have orthologs, we map names directly
ele_propagate_2 <- stable_4way_rbbh_n2 %>%
  dplyr::group_by(N2_orthogroup) %>%
  dplyr::filter(
    mapped_count == N2_count,
    all(has_name == "named")
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(Orthogroup=CGC2_orthogroup,CGC2_transcript,N2_transcript,ident_CGC2,name=locus,-CGC2_count) %>%
  dplyr::mutate(name_source="N2",
                name_method="direct_map_NNN",
                propagate_source=NA)  %>%
  dplyr::rename(mapped_transcript=N2_transcript)


named_S4W <- rbind(ele_propagate_2,
                   some_mapped_direct_2,
                   some_mapped_propagate_4,
                   some_mapped_propagate_3,
                   af_mapped_direct_2)

unnamed_S4W <- stable_4way %>% dplyr::filter(!(Orthogroup %in% named_S4W$Orthogroup))

# N:N:?:N  
S3WN_focal <- stable_3way_incN2  %>%
  dplyr::filter(CGC2_counts <= 4)
  
stable_3way_incN2_rbbh_n2 <- N2_to_CGC2_RBBH %>% 
  #dplyr::filter(!(CGC2_orthogroup %in% direct_anno_CGC2$Orthogroup)) %>% #this is redundant, given that stable 3way cannot have 1:1 orthologs
  dplyr::filter(CGC2_orthogroup %in% S3WN_focal$Orthogroup) %>%
  dplyr::arrange(CGC2_orthogroup) %>%
  dplyr::left_join(N2_tranbyog %>% dplyr::group_by(Orthogroup)%>% dplyr::summarise(N2_count=n()),by=c("N2_orthogroup"="Orthogroup")) %>%
  dplyr::left_join(CGC2_tranbyog %>% dplyr::group_by(Orthogroup)%>% dplyr::summarise(CGC2_count=n()),by=c("CGC2_orthogroup"="Orthogroup")) %>%
  dplyr::mutate(has_name=ifelse(grepl("CBG",locus),"unnamed","named")) %>%
  dplyr::group_by(CGC2_orthogroup) %>%
  dplyr::mutate(mapped_count=n()) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(CGC2_orthogroup,has_name) %>%
  dplyr::mutate(mapped_count_named=n()) %>%
  dplyr::ungroup() 

#alternative outcome where N:N has less than N mapped transcripts was not encountered for CGC2.
#it looks like stable orthologs with N2 that are not stable with AF16 are just coincidental
ele_mapped_direct <- stable_3way_incN2_rbbh_n2 %>%
  dplyr::group_by(N2_orthogroup) %>%
  dplyr::filter(
    mapped_count == N2_count,
    all(has_name == "named")
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(Orthogroup=CGC2_orthogroup,CGC2_transcript,N2_transcript,ident_CGC2,name=locus,-CGC2_count) %>%
  dplyr::mutate(name_source="N2",
                name_method="direct_map_NNN",
                propagate_source=NA)  %>%
  dplyr::rename(mapped_transcript=N2_transcript) 

named_S3WN <- rbind(ele_mapped_direct) #no additional sub-patterns to explore, this DF remains empty

unnamed_S3WN <- stable_3way_incN2 %>% dplyr::filter(!(Orthogroup %in% named_S3WN$Orthogroup)) # all in this group remain unnamed

#?:N:N:N
S3WCB_focal <- stable_3way_cbonly %>% dplyr::filter() %>%
  dplyr::filter(CGC2_counts <= 4)

stable_3way_cbonly_rbbh_af <- AF_to_CGC2_RBBH %>% 
  dplyr::filter(CGC2_orthogroup %in% S3WCB_focal$Orthogroup) %>%
  dplyr::arrange(CGC2_orthogroup) %>%
  dplyr::left_join(AF16_tranbyog %>% dplyr::group_by(Orthogroup)%>% dplyr::summarise(AF16_count=n()),by=c("AF_orthogroup"="Orthogroup")) %>%
  dplyr::left_join(CGC2_tranbyog %>% dplyr::group_by(Orthogroup)%>% dplyr::summarise(CGC2_count=n()),by=c("CGC2_orthogroup"="Orthogroup")) %>%
  dplyr::mutate(has_name=ifelse(grepl("CBG",locus),"unnamed","named")) %>%
  dplyr::group_by(CGC2_orthogroup) %>%
  dplyr::mutate(mapped_count=n()) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(CGC2_orthogroup,has_name) %>%
  dplyr::mutate(mapped_count_named=n()) %>%
  dplyr::ungroup() 

#if all group members are named, map names directly
af_mapped_direct_S3WCB <- stable_3way_cbonly_rbbh_af %>%
  dplyr::group_by(AF_orthogroup) %>%
  dplyr::filter(
    mapped_count == AF16_count,
    all(has_name == "named")
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(Orthogroup=CGC2_orthogroup,CGC2_transcript,AF16_transcript,ident_CGC2,name=locus,-CGC2_count) %>%
  dplyr::mutate(name_source="AF16",
                name_method="direct_map_NNN",
                propagate_source=NA)  %>%
  dplyr::rename(mapped_transcript=AF16_transcript)


all_mapped_some_named_S3WCB <- stable_3way_cbonly_rbbh_af %>%
  dplyr::group_by(AF_orthogroup) %>%
  dplyr::filter(
    mapped_count == AF16_count,
    any(has_name == "named"),
    any(has_name == "unnamed")
  ) %>%
  dplyr::ungroup()%>%
  dplyr::select(CGC2_transcript,AF16_transcript,ident_CGC2,locus,Orthogroup=CGC2_orthogroup,CGC2_count)

#if some are named, and they already posses gene names with paralog suffixes, expand the existing suffix pool
some_mapped_propagate_S3WCB <- all_mapped_some_named_S3WCB %>%
  dplyr::filter(Orthogroup %in% (all_mapped_some_named_S3WCB %>% dplyr::filter(grepl("\\.",locus)))$Orthogroup) %>%
  tidyr::separate(locus,into=c("root","enum"),sep="\\.") %>%
  dplyr::mutate(
    enum = ifelse(
      grepl("^[A-Za-z]$", enum),
      match(tolower(enum), letters),
      suppressWarnings(as.integer(enum)))) %>%
  dplyr::group_by(Orthogroup) %>%
  dplyr::mutate(
    enum = {
      x <- as.integer(enum)
      available <- setdiff(1:4, x[!is.na(x)]) #this assumnes <4 members per OG
      
      replace(
        x,
        is.na(x),
        available[seq_len(sum(is.na(x)))]
      )
    }
  ) %>%
  dplyr::mutate(
    propagate_source = paste(
      CGC2_transcript[!stringr::str_starts(root, "CBG")],
      collapse = ","
    )
  ) %>%
  ungroup() %>%
  dplyr::mutate(
    root = {
      non_cbg <- unique(root[!stringr::str_starts(root, "CBG")])
      
      if (length(non_cbg) == 1L) {
        dplyr::if_else(
          stringr::str_starts(root, "CBG"),
          non_cbg[[1]],
          root
        )
      } else {
        root
      }
    }
  ) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(name=paste0(root,".",enum)) %>%
  dplyr::select(-root,-enum,-CGC2_count) %>%
  dplyr::mutate(name_method="propagate_NNN_ex") %>%
  dplyr::mutate(name_source="AF16") %>%
  dplyr::rename(mapped_transcript=AF16_transcript)

#otherwise, if only one is named, generate new set of suffixes by enumerating paralogs, starting the count with the ortholog with an informative name.
some_mapped_propagate_S3WCB_2 <- all_mapped_some_named_S3WCB %>% 
  dplyr::filter(!(Orthogroup %in% unique(some_mapped_propagate_S3WCB$Orthogroup))) %>%
  dplyr::group_by(Orthogroup) %>%
  dplyr::mutate(
    n_unique_non_CBG = dplyr::n_distinct(
      locus[!stringr::str_starts(locus, "CBG")]
    )
  ) %>%
  dplyr::ungroup() %>%
  dplyr::filter(n_unique_non_CBG == 1) %>%
  dplyr::group_by(Orthogroup) %>%
  dplyr::mutate(
    original_locus = unique(
      locus[!is.na(locus) & !stringr::str_starts(locus, "CBG")]
    )[[1]],
    
    locus = dplyr::if_else(
      !stringr::str_starts(locus, "CBG"),
      paste0(original_locus, ".1"),
      paste0(
        original_locus,
        ".",
        cumsum(stringr::str_starts(locus, "CBG")) + 1L
      )
    )
  ) %>%
  dplyr::mutate(
    propagate_source = CGC2_transcript[
      !stringr::str_starts(locus, "CBG")
    ][1]
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(-original_locus,-CGC2_count,-n_unique_non_CBG) %>%
  dplyr::mutate(name_method="propagate_NNN") %>%
  dplyr::mutate(name_source="AF16") %>%
  dplyr::rename(name=locus) %>%
  dplyr::rename(mapped_transcript=AF16_transcript)

#otherwise, if multiple are named, do not propagate suffix, and partially assign names to members have a known ortholog
some_mapped_direct_S3WCB <- all_mapped_some_named_S3WCB %>% 
  dplyr::filter(!(Orthogroup %in% unique(some_mapped_propagate_S3WCB$Orthogroup))) %>%
  dplyr::group_by(Orthogroup) %>%
  dplyr::mutate(
    n_unique_non_CBG = dplyr::n_distinct(
      locus[!stringr::str_starts(locus, "CBG")]
    )
  ) %>%
  dplyr::ungroup() %>%
  dplyr::filter(n_unique_non_CBG != 1) %>%
  dplyr::mutate(propagate_source=NA,
                name_method="direct_NN_partial",
                name_source="AF16") %>%
  dplyr::rename(name=locus) %>%
  dplyr::select(-CGC2_count,-n_unique_non_CBG) %>%
  dplyr::rename(mapped_transcript=AF16_transcript)

named_S3WCB <- rbind(some_mapped_direct_S3WCB,
                     some_mapped_propagate_S3WCB_2,
                     some_mapped_propagate_S3WCB,
                     af_mapped_direct_S3WCB)

unnamed_S3WCB <- stable_3way_cbonly %>% dplyr::filter(!(Orthogroup %in% named_S3WCB$Orthogroup))

all_named <- rbind(named_S3WCB %>% dplyr::mutate(pattern="X.N.N.N"),
                   named_S3W %>% dplyr::mutate(pattern="1.N.N.N"),
                   named_S3WN %>% dplyr::mutate(pattern="N.N.X.N"),
                   named_S2W %>% dplyr::mutate(pattern="1.N.X.N"),
                   named_S4W %>% dplyr::mutate(pattern="N.N.N.N"))

direct_anno_CGC2 <- rbind(sc_n2cg_wnames %>% 
                            dplyr::select(Orthogroup,mapped_transcript=N2,CGC2_transcript=CGC2,name=locus) %>%
                            dplyr::mutate(name_source="N2",
                                          pattern="1.1",
                                          name_method="direct_1to1",
                                          propagate_source=NA,
                                          ident_CGC2=NA),
                          sc_afcg_wnames %>% 
                            dplyr::select(Orthogroup,mapped_transcript=AF16,CGC2_transcript=CGC2,name=locus) %>%
                            dplyr::filter(!grepl("CBG",name)) %>%
                            dplyr::mutate(name_source="AF16",
                                          pattern="1.1",
                                          name_method="direct_1to1",
                                          propagate_source=NA,
                                          ident_CGC2=NA))

all_named_wDirect <- rbind(direct_anno_CGC2,all_named)

append_RBBH_N2 <- N2_to_CGC2_RBBH %>% 
  dplyr::filter(!(CGC2_orthogroup %in% all_named_wDirect$Orthogroup)) %>%
  dplyr::select(Orthogroup=CGC2_orthogroup,mapped_transcript=N2_transcript,CGC2_transcript,name=locus,ident_CGC2) %>%
  dplyr::mutate(name_source="N2",
                pattern="1.1",
                name_method="rbbh_append",
                propagate_source=NA)

append_RBBH_AF <- AF_to_CGC2_RBBH %>% 
  dplyr::filter(!(CGC2_orthogroup %in% all_named_wDirect$Orthogroup)) %>%
  dplyr::filter(!(CGC2_orthogroup %in% append_RBBH_N2$Orthogroup)) %>%
  dplyr::filter(!grepl("CBG",locus)) %>%
  dplyr::select(Orthogroup=CGC2_orthogroup,mapped_transcript=AF16_transcript,CGC2_transcript,name=locus,ident_CGC2) %>%
  dplyr::mutate(name_source="AF16",
                pattern="1.1",
                name_method="rbbh_append",
                propagate_source=NA)

append_RBBH <- rbind(append_RBBH_N2,
                     append_RBBH_AF)

append_CBG_tags <- sc_afcg_wnames %>% 
  dplyr::select(Orthogroup,mapped_transcript=AF16,CGC2_transcript=CGC2,name=locus) %>%
  dplyr::filter(grepl("CBG",name)) %>%
  dplyr::filter(!(Orthogroup %in% all_named_wDirect$Orthogroup)) %>%
  dplyr::filter(!(Orthogroup %in% append_RBBH$Orthogroup)) %>%
  dplyr::mutate(name_source="AF16",
                pattern="1.1",
                name_method="CBG_append",
                propagate_source=NA,
                ident_CGC2=NA)

append_RBBH_CBG_tags <- AF_to_CGC2_RBBH %>% 
  dplyr::filter(!(CGC2_orthogroup %in% all_named_wDirect$Orthogroup)) %>%
  dplyr::filter(!(CGC2_orthogroup %in% append_RBBH$Orthogroup)) %>%
  dplyr::filter(!(CGC2_orthogroup  %in% append_CBG_tags$Orthogroup)) %>%
  dplyr::filter(grepl("CBG",locus)) %>%
  dplyr::select(Orthogroup=CGC2_orthogroup,mapped_transcript=AF16_transcript,CGC2_transcript,name=locus,ident_CGC2) %>%
  dplyr::mutate(name_source="AF16",
                pattern="1.1",
                name_method="rbbh_CBG_append",
                propagate_source=NA)

append_all <- rbind(append_RBBH,
                    append_CBG_tags,
                    append_RBBH_CBG_tags) 

final_names_draft <- rbind(all_named_wDirect,append_all)

diagnose_mapped <- final_names_draft %>% 
  dplyr::group_by(name) %>%
  dplyr::mutate(n=n()) %>%
  dplyr::ungroup() %>%
  dplyr::filter(n>=2) %>% 
  dplyr::arrange(name)

diagnose_mapped_renamed <- diagnose_mapped %>%
  dplyr::mutate(
    transcript_letter = stringr::str_match(
      mapped_transcript,
      "([a-z])\\.[1-3]$"
    )[, 2]
  ) %>%
  dplyr::group_by(name) %>%
  dplyr::mutate(
    all_N2 = all(name_source == "N2"),
    N2_count = sum(name_source == "N2"),
    new_name = dplyr::case_when(
      all_N2 & !is.na(transcript_letter) ~
        paste0(name, transcript_letter),
      !all_N2 & N2_count == 1 & name_source == "N2" ~
        name,
      !all_N2 & N2_count > 1 & name_source == "N2" &
        !is.na(transcript_letter) ~
        paste0(name, transcript_letter),
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(Orthogroup,mapped_transcript,CGC2_transcript,new_name,name_source,pattern,name_method,propagate_source,ident_CGC2) %>%
  dplyr::rename(name=new_name) %>%
  dplyr::filter(!is.na(name))

final_names_longest_iso <- rbind(final_names_draft %>% dplyr::filter(!(CGC2_transcript %in% diagnose_mapped$CGC2_transcript)),
                                 diagnose_mapped_renamed)

#one name per transcript
# test <- final_names_longest_iso %>% 
#   dplyr::group_by(name) %>%
#   dplyr::mutate(n=n()) %>%
#   dplyr::ungroup() %>%
#   dplyr::filter(n>=2) %>% 
#   dplyr::arrange(name)
#pass

#one transcript per name
# test <- final_names_longest_iso %>% 
#   dplyr::group_by(CGC2_transcript) %>%
#   dplyr::mutate(n=n()) %>%
#   dplyr::ungroup() %>%
#   dplyr::filter(n>=2) %>% 
#   dplyr::arrange(name)
#pass

#propagate names to other isoforms
L2_newatt <- cgc2_gff_ori %>% 
  dplyr::filter(type == "mRNA") %>%
  tidyr::separate(attributes, into = c("ID", "Parent"), sep = ";",extra = "drop") %>%
  dplyr::mutate(
    ID = gsub("ID=", "", ID),
    Parent = gsub("Parent=", "", Parent)
  ) %>%
  dplyr::select(ID, Parent) %>%
  dplyr::left_join(
    final_names_longest_iso %>% 
      dplyr::select(-Orthogroup) %>%
      dplyr::rename(identity = ident_CGC2),
    by = c("ID" = "CGC2_transcript")
  ) %>%
  dplyr::mutate(
    mapped_transcript = gsub("Transcript_", "", mapped_transcript),
    propagate_source = gsub("\\.t[0-9]", "", propagate_source)
  ) %>%
  dplyr::group_by(Parent) %>%
  tidyr::fill(
    mapped_transcript,
    name,
    name_source,
    pattern,
    name_method,
    propagate_source,
    identity,
    .direction = "downup"
  ) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(mapped_transcript=ifelse(!is.na(mapped_transcript),paste0("mapped_transcript=",mapped_transcript),mapped_transcript),
                name=ifelse(!is.na(name),paste0("name=",name),name),
                name_source=ifelse(!is.na(name_source),paste0("name_source=",name_source),name_source),
                pattern=ifelse(!is.na(pattern),paste0("name_pattern=",pattern),pattern),
                name_method=ifelse(!is.na(name_method),paste0("name_method=",name_method),name_method),
                propagate_source=ifelse(!is.na(propagate_source),paste0("propagate_source=",propagate_source),propagate_source),
                identity=ifelse(!is.na(identity),paste0("match_identity=",identity),identity))

L1_newatt <- L2_newatt %>% dplyr::group_by(Parent,name) %>% dplyr::distinct(Parent,name,.keep_all = T) %>%
  dplyr::select(-ID) %>%
  dplyr::rename(ID=Parent)

L1_feat <- cgc2_gff_ori %>% dplyr::filter(type == "gene") %>%
  tidyr::separate(attributes,into=c("ID"),sep=";",extra="drop") %>%
  dplyr::mutate(matcher=gsub("ID=","",ID)) %>%
  dplyr::left_join(L1_newatt,by=c("matcher"="ID")) %>%
  dplyr::select(-matcher) %>%
  dplyr::mutate(biotype="biotype=protein_coding") %>%
  dplyr::mutate(name=ifelse(is.na(name),paste0("name=",gsub("ID=g","CGC2.",ID)),name))

L2_feat <- cgc2_gff_ori %>% dplyr::filter(type == "mRNA") %>%
  tidyr::separate(attributes,into=c("ID","Parent"),sep=";",extra="drop") %>%
  dplyr::mutate(matcher=gsub("ID=","",ID)) %>%
  dplyr::left_join(L2_newatt %>% dplyr::select(-Parent),by=c("matcher"="ID")) %>%
  dplyr::select(-matcher) %>%
  dplyr::mutate(biotype="biotype=protein_coding") %>%
  dplyr::mutate(name=ifelse(is.na(name),paste0("name=",gsub("Parent=g","CGC2.",Parent)),name))

L3_feat <- cgc2_gff_ori %>% dplyr::filter(type == "CDS" | type =="exon") %>%
  tidyr::separate(attributes,into=c("ID","Parent"),sep=";",extra="drop") %>%
  dplyr::mutate(matcher=gsub("Parent=","",Parent)) %>%
  dplyr::left_join(L2_newatt %>% dplyr::select(-Parent),by=c("matcher"="ID")) %>%
  dplyr::select(-matcher) %>%
  dplyr::mutate(biotype="biotype=protein_coding") %>%
  dplyr::mutate(name=ifelse(is.na(name),paste0("name=",gsub("Parent=g","CGC2.",gsub("\\.t[0-9]", "", Parent))),name)) 

L1_CSQ <- L1_feat %>%
  dplyr::mutate(ID=gsub("ID=g","ID=gene:CGC2.",ID),
                name=gsub("name=","sequence_name=",name)) %>%
  tidyr::unite("attributes",ID,name,biotype,name_source,pattern,name_method,propagate_source,mapped_transcript,identity,sep = ";",na.rm = T)

L2_CSQ <- L2_feat %>%
  dplyr::mutate(ID=gsub("ID=g","ID=transcript:CGC2.",ID),
                Parent=gsub("Parent=g","Parent=gene:CGC2.",Parent),
                name=gsub("name=","sequence_name=",name)) %>%
  tidyr::unite("attributes",ID,Parent,name,biotype,name_source,pattern,name_method,propagate_source,mapped_transcript,identity,sep = ";",na.rm = T)

L3_CSQ <- L3_feat %>%
  dplyr::mutate(ID=ifelse(type=="exon",
                          gsub("ID=g","ID=exon:CGC2.",ID),
                          gsub("ID=g","ID=CDS:CGC2.",ID)),
                Parent=gsub("Parent=g","Parent=transcript:CGC2.",Parent),
                name=gsub("name=","sequence_name=",name)) %>%
  tidyr::unite("attributes",ID,Parent,name,biotype,sep = ";",na.rm = T) %>%
  dplyr::select(seqid,source,type,start,end,score,strand,phase,attributes)

CSQ_anno <- rbind(L1_CSQ,L2_CSQ,L3_CSQ) %>% dplyr::arrange(seqid,start) %>%
  dplyr::mutate(source="AndersenLab")

write.table(CSQ_anno,"../output/CGC2.softMasked.July2026.braker.named.csq.gff",col.names = F,row.names = F,quote = F,sep = "\t")

L1_WB <- L1_feat %>%
  dplyr::mutate(ID=gsub("ID=g","ID=gene:CGC2.",ID),
                locus=gsub("name=","locus=",name),
                Name=gsub("ID=gene:","Name=",ID),
                seqname=gsub("locus=","sequence_name=",locus),
                alias=ifelse(grepl("CGC",name),
                             gsub("name=","Alias=",name),
                             paste0(gsub("locus=","Alias=",locus),",",gsub("ID=gene:","",ID)))) %>%
  tidyr::unite("attributes",ID,Name,locus,seqname,biotype,alias,name_source,pattern,name_method,propagate_source,mapped_transcript,identity,sep = ";",na.rm = T) %>%
  dplyr::select(-name)

L2_WB <- L2_feat %>%
  dplyr::mutate(ID=gsub("ID=g","ID=transcript:CGC2.",ID),
                Parent=gsub("Parent=g","Parent=gene:CGC2.",Parent),
                locus=gsub("name=","locus=",name),
                Name=gsub("name=","Name=",name),
                seqname=gsub("locus=","sequence_name=",locus),
                alias=ifelse(grepl("CGC",name),
                             gsub("name=","Alias=",name),
                             paste0(gsub("locus=","Alias=",locus),",",gsub("Parent=gene:","",Parent)))) %>%
  tidyr::unite("attributes",ID,Parent,Name,locus,biotype,alias,name_source,pattern,name_method,propagate_source,mapped_transcript,identity,sep = ";",na.rm = T) %>%
  dplyr::select(-name,-seqname)

L3_WB <- L3_feat %>%
  dplyr::mutate(ID=ifelse(type=="exon",
                          gsub("ID=g","ID=exon:CGC2.",ID),
                          gsub("ID=g","ID=CDS:CGC2.",ID)),
                Parent=gsub("Parent=g","Parent=transcript:CGC2.",Parent),
                locus=gsub("name=","locus=",name),
                Name=gsub("name=","Name=",name),
                seqname=gsub("locus=","sequence_name=",locus),
                alias=ifelse(grepl("CGC",name),
                             gsub("name=","Alias=",name),
                             paste0(gsub("locus=","Alias=",locus),",",gsub("Parent=transcript:","",gsub("\\.t[0-9]","",Parent))))) %>%
  tidyr::unite("attributes",ID,Parent,Name,locus,biotype,alias,sep = ";",na.rm = T) %>%
  dplyr::select(seqid,source,type,start,end,score,strand,phase,attributes)

WB_anno <- rbind(L1_WB,L2_WB,L3_WB) %>% dplyr::arrange(seqid,start) %>%
  dplyr::mutate(source="AndersenLab")

write.table(WB_anno,"../output/CGC2.softMasked.July2026.braker.named.WB_fmt.gff",col.names = F,row.names = F,quote = F,sep = "\t")
