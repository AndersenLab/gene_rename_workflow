library(readr)
library(tidyr)
library(dplyr)

curr_gff <- readr::read_tsv("../processed_data/gff/c_briggsae.QX1410_20250929.csq.gff",
                            col_names = c("seqid","source","type","start","end","score","strand","phase","attributes"))

L1 <- curr_gff %>% dplyr::filter(type=="gene") %>%
  tidyr::separate(attributes, into = c("ID","seqname","biotype","locus"), sep=";") %>%
  dplyr::rename(ncbi_locus=locus) %>%
  dplyr::mutate(ncbi_locus=gsub("locus=","ncbi_locus=",ncbi_locus)) %>%
  dplyr::mutate(loc1=gsub("ID=gene:","",ID)) %>%
  dplyr::mutate(loc2=gsub("sequence_name=","",seqname)) %>%
  dplyr::mutate(idloc=ifelse(loc1==loc2,T,F)) %>%
  dplyr::mutate(Alias=ifelse(idloc==F,paste0("Alias=",loc2,",",loc1),paste0("Alias=",loc1))) %>%
  dplyr::mutate(locus=gsub("sequence_name=","locus=",seqname)) %>%
  dplyr::select(-loc1,-loc2,-idloc) %>%
  dplyr::mutate(addname=gsub("ID=gene:","Name=",ID))
  
  
L2 <- curr_gff %>% dplyr::filter(type=="mRNA") %>%
  tidyr::separate(attributes, into = c("ID","Parent","seqname","biotype","locus"), sep=";") %>%
  dplyr::rename(ncbi_locus=locus) %>%
  dplyr::mutate(ncbi_locus=gsub("locus=","ncbi_locus=",ncbi_locus)) %>%
  dplyr::mutate(loc1=gsub("Parent=gene:","",Parent)) %>%
  dplyr::mutate(loc2=gsub("sequence_name=","",seqname)) %>%
  dplyr::mutate(idloc=ifelse(loc1==loc2,T,F)) %>%
  dplyr::mutate(Alias=ifelse(idloc==F,paste0("Alias=",loc2,",",loc1),paste0("Alias=",loc1))) %>%
  dplyr::mutate(locus=gsub("sequence_name=","locus=",seqname)) %>%
  dplyr::mutate(seqname=gsub("sequence_name=","Name=",seqname)) %>%
  dplyr::select(-loc1,-loc2,-idloc)

L1L2_lut <- L2 %>% dplyr::select(ID,Parent) %>%
  dplyr::mutate(ID=gsub("ID=transcript:","",ID)) %>%
  dplyr::mutate(Parent=gsub("Parent=gene:","",Parent)) %>%
  dplyr::rename(loc1=Parent)
  
L3 <- curr_gff %>% dplyr::filter(type!="gene" & type != "mRNA") %>%
  tidyr::separate(attributes, into = c("ID","Parent","seqname","biotype","locus"), sep=";") %>%
  dplyr::rename(ncbi_locus=locus) %>%
  dplyr::mutate(ncbi_locus=gsub("locus=","ncbi_locus=",ncbi_locus)) %>%
  dplyr::mutate(loc1_tmp=gsub("Parent=transcript:","",Parent)) %>%
  dplyr::left_join(L1L2_lut,by=c("loc1_tmp"="ID")) %>%
  dplyr::mutate(loc2=gsub("sequence_name=","",seqname)) %>%
  dplyr::mutate(idloc=ifelse(loc1==loc2,T,F)) %>%
  dplyr::mutate(Alias=ifelse(idloc==F,paste0("Alias=",loc2,",",loc1),paste0("Alias=",loc1))) %>%
  dplyr::mutate(locus=gsub("sequence_name=","locus=",seqname)) %>%
  dplyr::mutate(seqname=gsub("sequence_name=","Name=",seqname))  %>%
  dplyr::select(-loc1,-loc1_tmp,-loc2,-idloc)

wb_gff <- rbind(L1 %>% tidyr::unite("attributes",ID,addname,locus,seqname,biotype,Alias,ncbi_locus,sep = ";"),
                L2 %>% tidyr::unite("attributes",ID,Parent,seqname,locus,seqname,biotype,Alias,ncbi_locus,sep = ";"),
                L3 %>% tidyr::unite("attributes",ID,Parent,seqname,locus,seqname,biotype,Alias,ncbi_locus,sep = ";")) %>%
  dplyr::arrange(seqid,start)

write.table(wb_gff,"../output/c_briggsae.QX1410_20260706.wb_fmt.gff",sep = "\t",quote = F,row.names = F,col.names = F)

curr_gff <- readr::read_tsv("../processed_data/gff/c_tropicalis.NIC58_20251002.csq.gff",
                            col_names = c("seqid","source","type","start","end","score","strand","phase","attributes"))

L1 <- curr_gff %>% dplyr::filter(type=="gene") %>%
  tidyr::separate(attributes, into = c("ID","seqname","biotype"), sep=";") %>%
  dplyr::mutate(loc1=gsub("ID=gene:","",ID)) %>%
  dplyr::mutate(loc2=gsub("sequence_name=","",seqname)) %>%
  dplyr::mutate(idloc=ifelse(loc1==loc2,T,F)) %>%
  dplyr::mutate(Alias=ifelse(idloc==F,paste0("Alias=",loc2,",",loc1),paste0("Alias=",loc1))) %>%
  dplyr::mutate(locus=gsub("sequence_name=","locus=",seqname)) %>%
  dplyr::select(-loc1,-loc2,-idloc) %>%
  dplyr::mutate(addname=gsub("ID=gene:","Name=",ID))


L2 <- curr_gff %>% dplyr::filter(type=="mRNA") %>%
  tidyr::separate(attributes, into = c("ID","Parent","seqname","biotype"), sep=";") %>%
  dplyr::mutate(loc1=gsub("Parent=gene:","",Parent)) %>%
  dplyr::mutate(loc2=gsub("sequence_name=","",seqname)) %>%
  dplyr::mutate(idloc=ifelse(loc1==loc2,T,F)) %>%
  dplyr::mutate(Alias=ifelse(idloc==F,paste0("Alias=",loc2,",",loc1),paste0("Alias=",loc1))) %>%
  dplyr::mutate(locus=gsub("sequence_name=","locus=",seqname)) %>%
  dplyr::mutate(seqname=gsub("sequence_name=","Name=",seqname)) %>%
  dplyr::select(-loc1,-loc2,-idloc)

L1L2_lut <- L2 %>% dplyr::select(ID,Parent) %>%
  dplyr::mutate(ID=gsub("ID=transcript:","",ID)) %>%
  dplyr::mutate(Parent=gsub("Parent=gene:","",Parent)) %>%
  dplyr::rename(loc1=Parent)

L3 <- curr_gff %>% dplyr::filter(type!="gene" & type != "mRNA") %>%
  tidyr::separate(attributes, into = c("ID","Parent","seqname","biotype"), sep=";") %>%
  dplyr::mutate(loc1_tmp=gsub("Parent=transcript:","",Parent)) %>%
  dplyr::left_join(L1L2_lut,by=c("loc1_tmp"="ID")) %>%
  dplyr::mutate(loc2=gsub("sequence_name=","",seqname)) %>%
  dplyr::mutate(idloc=ifelse(loc1==loc2,T,F)) %>%
  dplyr::mutate(Alias=ifelse(idloc==F,paste0("Alias=",loc2,",",loc1),paste0("Alias=",loc1))) %>%
  dplyr::mutate(locus=gsub("sequence_name=","locus=",seqname)) %>%
  dplyr::mutate(seqname=gsub("sequence_name=","Name=",seqname))  %>%
  dplyr::select(-loc1,-loc1_tmp,-loc2,-idloc)

wb_gff <- rbind(L1 %>% tidyr::unite("attributes",ID,addname,locus,seqname,biotype,Alias,sep = ";"),
                L2 %>% tidyr::unite("attributes",ID,Parent,seqname,locus,seqname,biotype,Alias,sep = ";"),
                L3 %>% tidyr::unite("attributes",ID,Parent,seqname,locus,seqname,biotype,Alias,sep = ";")) %>%
  dplyr::arrange(seqid,start)

write.table(wb_gff,"../outputs/c_tropicalis.NIC58_20260706.wb_fmt.gff",sep = "\t",quote = F,row.names = F,col.names = F)
