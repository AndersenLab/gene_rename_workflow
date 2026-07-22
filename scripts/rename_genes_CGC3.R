library(readr)
library(tidyr)
library(dplyr)
library(ggplot2)
library(stringr)

n2_gff <- readr::read_tsv("../processed_data/gff/N2.WBonly.WS283.PConly.gff3",col_names = c("seqid","source","type","start","end","score","strand","phase","attributes"))
nic58_gff <- readr::read_tsv("../processed_data/gff/c_tropicalis.NIC58_20251002.csq.gff",col_names = c("seqid","source","type","start","end","score","strand","phase","attributes"))

orthos <- readr::read_tsv("../processed_data/orthofinder/tropicalis/Orthogroups.tsv") %>% 
  dplyr::rename(CGC2=CGC2.softMasked.braker.longest.protein,
                NIC58=c_tropicalis.NIC58_20251002.csq.longest.protein,
                N2=N2.WBonly.WS283.PConly.prot) %>%
  dplyr::select(-CGC2)

orthos_counts <- orthos %>%
  dplyr::mutate(
    dplyr::across(
      -Orthogroup,
      ~ ifelse(
        is.na(.),
        NA_integer_,
        stringr::str_count(., ",") + 1),.names = "{.col}_counts")) 


all_sc <- orthos_counts %>% dplyr::filter(N2_counts==1 & NIC58_counts==1)
all_exp_l4 <- orthos_counts %>% dplyr::filter(N2_counts==1 & NIC58_counts<=4 & NIC58_counts!=1)
all_stable <- orthos_counts %>% dplyr::filter(N2_counts==NIC58_counts & NIC58_counts!=1 & NIC58_counts <=4)

n2_l1 <- n2_gff %>%
  dplyr::filter(type=="gene") %>%
  tidyr::separate(attributes,into=c("p1","Alias"),extra = "merge",sep=";Alias=") %>%
  tidyr::separate(p1,into=c("ID","Name","extra"),extra = "merge",sep = ";") %>%
  tidyr::separate(Alias,into=c("alias1","alias2"),sep=",") %>%
  dplyr::mutate(alias1=gsub("Alias=","",alias1),
                ID=gsub("ID=Gene:","",ID)) %>%
  dplyr::select(ID,locus=alias1)

n2_alias <- n2_gff %>%
  dplyr::filter(type=="mRNA") %>%
  tidyr::separate(attributes,into=c("ID","Parent","extra"),extra="merge",sep=";") %>%
  dplyr::select(ID,Parent) %>%
  dplyr::mutate(ID=gsub("ID=","",ID),Parent=gsub("Parent=Gene:","",Parent)) %>%
  dplyr::left_join(n2_l1,by=c("Parent"="ID")) %>%
  dplyr::select(-Parent)

sc_wnames <- all_sc %>% dplyr::left_join(n2_alias %>% dplyr::mutate(ID=gsub(":","_",ID)),by=c("N2"="ID"))

NIC58_tranbyog <- orthos %>%
  dplyr::select(Orthogroup, NIC58_transcript = NIC58) %>%
  tidyr::separate_longer_delim(NIC58_transcript, delim = ",") %>%
  dplyr::mutate(NIC58_transcript = trimws(NIC58_transcript)) %>%
  dplyr::filter(!is.na(NIC58_transcript), NIC58_transcript != "")

N2_tranbyog <- orthos %>%
  dplyr::select(Orthogroup, N2_transcript = N2) %>%
  tidyr::separate_longer_delim(N2_transcript, delim = ",") %>%
  dplyr::mutate(N2_transcript = trimws(N2_transcript)) %>%
  dplyr::filter(!is.na(N2_transcript), N2_transcript != "")

NIC58_to_N2_best <- readr::read_tsv("../processed_data/prot/qCT_lN2.pb.out",col_names = c("query","subject","ident","length","mismatch","gapop","qstart","qend","sstart","send","eval","bitscore")) %>%
  dplyr::group_by(query) %>%
  dplyr::filter(eval < 0.05) %>%
  dplyr::arrange(query,desc(bitscore),eval) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

N2_to_NIC58_best <- readr::read_tsv("../processed_data/prot/qN2_lCT.pb.out",col_names = c("query","subject","ident","length","mismatch","gapop","qstart","qend","sstart","send","eval","bitscore")) %>%
  dplyr::group_by(query) %>%
  dplyr::filter(eval < 0.05) %>%
  dplyr::arrange(query,desc(bitscore),eval) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

N2_to_NIC58_RBBH <- NIC58_to_N2_best %>%
  inner_join(N2_to_NIC58_best,
             by = c("query" = "subject",
                    "subject" = "query"),
             suffix = c("_NIC58", "_N2")) %>%
  dplyr::select(NIC58_transcript=query,N2_transcript=subject,ident_NIC58,ident_N2,bitscore_NIC58,bitscore_N2) %>%
  dplyr::mutate(N2_transcript=gsub(":","_",N2_transcript)) %>%
  dplyr::mutate(NIC58_transcript=gsub(":","_",NIC58_transcript)) %>%
  dplyr::left_join(N2_tranbyog,by="N2_transcript") %>%
  dplyr::rename(N2_orthogroup=Orthogroup) %>%
  dplyr::left_join(NIC58_tranbyog,by="NIC58_transcript") %>%
  dplyr::rename(NIC58_orthogroup=Orthogroup) %>%
  dplyr::filter(N2_orthogroup==NIC58_orthogroup) %>%
  dplyr::left_join(n2_alias %>% dplyr::mutate(ID=gsub(":","_",ID)),by=c("N2_transcript"="ID"))

exp_l4_rbbh <- N2_to_NIC58_RBBH %>% 
  #dplyr::filter(!(CGC2_orthogroup %in% direct_anno_CGC2$Orthogroup)) %>% #this is redundant, given that stable 3way cannot have 1:1 orthologs
  dplyr::filter(NIC58_orthogroup %in% all_exp_l4$Orthogroup) %>%
  dplyr::arrange(NIC58_orthogroup) %>%
  dplyr::left_join(N2_tranbyog %>% dplyr::group_by(Orthogroup)%>% dplyr::summarise(N2_count=n()),by=c("N2_orthogroup"="Orthogroup")) %>%
  dplyr::left_join(NIC58_tranbyog %>% dplyr::group_by(Orthogroup)%>% dplyr::summarise(NIC58_count=n()),by=c("NIC58_orthogroup"="Orthogroup")) %>%
  dplyr::mutate(has_name="named") %>%
  dplyr::group_by(NIC58_orthogroup) %>%
  dplyr::mutate(mapped_count=n()) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(NIC58_orthogroup,has_name) %>%
  dplyr::mutate(mapped_count_named=n()) %>%
  dplyr::ungroup() 

ele_propagate_1 <- all_exp_l4 %>%
  dplyr::filter(Orthogroup %in% exp_l4_rbbh$NIC58_orthogroup) %>%
  dplyr::select(Orthogroup, NIC58_transcript=NIC58) %>%
  tidyr::separate_longer_delim(NIC58_transcript, delim = ", ") %>%
  dplyr:: left_join(exp_l4_rbbh %>%
                      dplyr::select(propagate_source=NIC58_transcript,N2_transcript,ident_NIC58,NIC58_orthogroup,locus) %>%
                      dplyr::arrange(NIC58_orthogroup),by=c("Orthogroup"="NIC58_orthogroup")) %>%
  dplyr::mutate(name_source="N2",name_method="propagate_1N") %>%
  dplyr::group_by(Orthogroup) %>%
  dplyr::mutate(
    enum = dplyr::row_number(),
    name = paste0(locus, ".", enum)) %>%
  dplyr::ungroup() %>%
  dplyr::select(-enum,-locus) %>%
  dplyr::rename(mapped_transcript=N2_transcript)

stable_rbbh <- N2_to_NIC58_RBBH %>%
  dplyr::filter(NIC58_orthogroup %in% all_stable$Orthogroup) %>%
  dplyr::arrange(NIC58_orthogroup) %>%
  dplyr::left_join(N2_tranbyog %>% dplyr::group_by(Orthogroup)%>% dplyr::summarise(N2_count=n()),by=c("N2_orthogroup"="Orthogroup")) %>%
  dplyr::left_join(NIC58_tranbyog %>% dplyr::group_by(Orthogroup)%>% dplyr::summarise(NIC58_count=n()),by=c("NIC58_orthogroup"="Orthogroup")) %>%
  dplyr::mutate(has_name="named") %>%
  dplyr::group_by(NIC58_orthogroup) %>%
  dplyr::mutate(mapped_count=n()) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(NIC58_orthogroup,has_name) %>%
  dplyr::mutate(mapped_count_named=n()) %>%
  dplyr::ungroup()

ele_mapped_direct_1 <- stable_rbbh %>%
  dplyr::group_by(N2_orthogroup) %>%
  dplyr::filter(
    mapped_count == N2_count,
    all(has_name == "named")
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(Orthogroup=NIC58_orthogroup,NIC58_transcript,N2_transcript,ident_NIC58,name=locus,-NIC58_count) %>%
  dplyr::mutate(name_source="N2",
                name_method="direct_map_NN",
                propagate_source=NA)  %>%
  dplyr::rename(mapped_transcript=N2_transcript)

named_multi <- rbind(ele_mapped_direct_1 %>%
                       dplyr::mutate(pattern="N.N"),
                     ele_propagate_1 %>%
                       dplyr::mutate(pattern="1.N"))

direct_anno <- sc_wnames %>%
  dplyr::select(Orthogroup,mapped_transcript=N2,NIC58_transcript=NIC58,name=locus) %>%
  dplyr::mutate(name_source="N2",
                pattern="1.1",
                name_method="direct_1to1",
                propagate_source=NA,
                ident_NIC58=NA)

all_named_wDirect <- rbind(named_multi,direct_anno)

append_RBBH_N2 <- N2_to_NIC58_RBBH %>%
  dplyr::filter(!(NIC58_orthogroup %in% all_named_wDirect$Orthogroup)) %>%
  dplyr::select(Orthogroup=NIC58_orthogroup,mapped_transcript=N2_transcript,NIC58_transcript,name=locus,ident_NIC58) %>%
  dplyr::mutate(name_source="N2",
                pattern="1.1",
                name_method="rbbh_append",
                propagate_source=NA)

final_names_draft <- rbind(all_named_wDirect,append_RBBH_N2)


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
  dplyr::select(Orthogroup,mapped_transcript,NIC58_transcript,new_name,name_source,pattern,name_method,propagate_source,ident_NIC58) %>%
  dplyr::rename(name=new_name) %>%
  dplyr::filter(!is.na(name))

final_names_longest_iso <- rbind(final_names_draft %>% dplyr::filter(!(NIC58_transcript %in% diagnose_mapped$NIC58_transcript)),
                                 diagnose_mapped_renamed)

#one name per transcript
# test <- final_names_longest_iso %>%
#   dplyr::group_by(name) %>%
#   dplyr::mutate(n=n()) %>%
#   dplyr::ungroup() %>%
#   dplyr::filter(n>=2) %>%
#   dplyr::arrange(name)
# test

#one transcript per name
# test <- final_names_longest_iso %>%
#   dplyr::group_by(NIC58_transcript) %>%
#   dplyr::mutate(n=n()) %>%
#   dplyr::ungroup() %>%
#   dplyr::filter(n>=2) %>%
#   dplyr::arrange(name)
# test

L2_newatt <- nic58_gff %>%
  dplyr::filter(type == "mRNA") %>%
  tidyr::separate(attributes, into = c("ID", "Parent"), sep = ";",extra = "drop") %>%
  dplyr::mutate(
    ID = gsub("ID=", "", ID),
    Parent = gsub("Parent=", "", Parent)
  ) %>%
  dplyr::select(ID, Parent) %>%
  dplyr::left_join(
    final_names_longest_iso %>%
      dplyr::mutate(NIC58_transcript=gsub("_",":",NIC58_transcript)) %>%
      dplyr::select(-Orthogroup) %>%
      dplyr::rename(identity = ident_NIC58),
    by = c("ID" = "NIC58_transcript")
  ) %>%
  dplyr::mutate(
    mapped_transcript = gsub("Transcript_", "", mapped_transcript),
    propagate_source = gsub("\\.t[0-9]", "", gsub("transcript_","",propagate_source))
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

L1_feat <- nic58_gff %>% dplyr::filter(type == "gene") %>%
  tidyr::separate(attributes,into=c("ID"),sep=";",extra="drop") %>%
  dplyr::mutate(matcher=gsub("ID=","",ID)) %>%
  dplyr::left_join(L1_newatt,by=c("matcher"="ID")) %>%
  dplyr::select(-matcher) %>%
  dplyr::mutate(biotype="biotype=protein_coding") %>%
  dplyr::mutate(name=ifelse(is.na(name),paste0("name=",gsub("ID=gene:","",ID)),name))

L2_feat <- nic58_gff %>% dplyr::filter(type == "mRNA") %>%
  tidyr::separate(attributes,into=c("ID","Parent"),sep=";",extra="drop") %>%
  dplyr::mutate(matcher=gsub("ID=","",ID)) %>%
  dplyr::left_join(L2_newatt %>% dplyr::select(-Parent),by=c("matcher"="ID")) %>%
  dplyr::select(-matcher) %>%
  dplyr::mutate(biotype="biotype=protein_coding") %>%
  dplyr::mutate(name=ifelse(is.na(name),paste0("name=",gsub("Parent=gene:","",Parent)),name))

L3_feat <- nic58_gff %>% dplyr::filter(type == "CDS" | type =="exon") %>%
  tidyr::separate(attributes,into=c("ID","Parent"),sep=";",extra="drop") %>%
  dplyr::mutate(matcher=gsub("Parent=","",Parent)) %>%
  dplyr::left_join(L2_newatt %>% dplyr::select(-Parent),by=c("matcher"="ID")) %>%
  dplyr::select(-matcher) %>%
  dplyr::mutate(biotype="biotype=protein_coding") %>%
  dplyr::mutate(name=ifelse(is.na(name),paste0("name=",gsub("Parent=transcript:","",gsub("\\.t[0-9]", "", Parent))),name))

L1_CSQ <- L1_feat %>%
  dplyr::mutate(name=gsub("name=","sequence_name=",name)) %>%
  tidyr::unite("attributes",ID,name,biotype,name_source,pattern,name_method,propagate_source,mapped_transcript,identity,sep = ";",na.rm = T)

L2_CSQ <- L2_feat %>%
  dplyr::mutate(name=gsub("name=","sequence_name=",name)) %>%
  tidyr::unite("attributes",ID,Parent,name,biotype,name_source,pattern,name_method,propagate_source,mapped_transcript,identity,sep = ";",na.rm = T)

L3_CSQ <- L3_feat %>%
  dplyr::mutate(name=gsub("name=","sequence_name=",name)) %>%
  tidyr::unite("attributes",ID,Parent,name,biotype,sep = ";",na.rm = T) %>%
  dplyr::select(seqid,source,type,start,end,score,strand,phase,attributes)

CSQ_anno <- rbind(L1_CSQ,L2_CSQ,L3_CSQ) %>% dplyr::arrange(seqid,start)

write.table(CSQ_anno,"../output/c_tropicalis.NIC58_20260722.named.csq.gff",col.names = F,row.names = F,quote = F,sep = "\t")

L1_WB <- L1_feat %>%
  dplyr::mutate(locus=gsub("name=","locus=",name),
                Name=gsub("ID=gene:","Name=",ID),
                seqname=gsub("locus=","sequence_name=",locus),
                alias=ifelse(grepl("NIC58",name),
                             gsub("name=","Alias=",name),
                             paste0(gsub("locus=","Alias=",locus),",",gsub("ID=gene:","",ID)))) %>%
  tidyr::unite("attributes",ID,Name,locus,seqname,biotype,alias,name_source,pattern,name_method,propagate_source,mapped_transcript,identity,sep = ";",na.rm = T) %>%
  dplyr::select(-name)

L2_WB <- L2_feat %>%
  dplyr::mutate(locus=gsub("name=","locus=",name),
                Name=gsub("name=","Name=",name),
                seqname=gsub("locus=","sequence_name=",locus),
                alias=ifelse(grepl("NIC58",name),
                             gsub("name=","Alias=",name),
                             paste0(gsub("locus=","Alias=",locus),",",gsub("Parent=gene:","",Parent)))) %>%
  tidyr::unite("attributes",ID,Parent,Name,locus,biotype,alias,name_source,pattern,name_method,propagate_source,mapped_transcript,identity,sep = ";",na.rm = T) %>%
  dplyr::select(-name,-seqname)

L3_WB <- L3_feat %>%
  dplyr::mutate(locus=gsub("name=","locus=",name),
                Name=gsub("name=","Name=",name),
                seqname=gsub("locus=","sequence_name=",locus),
                alias=ifelse(grepl("NIC58",name),
                             gsub("name=","Alias=",name),
                             paste0(gsub("locus=","Alias=",locus),",",gsub("Parent=transcript:","",gsub("\\.t[0-9]","",Parent))))) %>%
  tidyr::unite("attributes",ID,Parent,Name,locus,biotype,alias,sep = ";",na.rm = T) %>%
  dplyr::select(seqid,source,type,start,end,score,strand,phase,attributes)


WB_anno <- rbind(L1_WB,L2_WB,L3_WB) %>% dplyr::arrange(seqid,start)

write.table(WB_anno,"../output/c_tropicalis.NIC58_20260722.named.WB_fmt.gff",col.names = F,row.names = F,quote = F,sep = "\t")
