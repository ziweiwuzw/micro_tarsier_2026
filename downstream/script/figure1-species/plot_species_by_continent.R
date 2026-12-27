#!/usr/bin/env Rscript
# Species-by-sampling-continent totals. Every S1 record is retained once.
suppressPackageStartupMessages({library(readxl);library(readr);library(dplyr);library(ggplot2);library(grid)})
a<-grep('^--file=',commandArgs(),value=TRUE)
root<-if(length(a)) normalizePath(file.path(dirname(sub('^--file=','',a[1])),'../..')) else getwd()
input<-file.path(root,'data/figure1-species/inputs'); derived<-file.path(root,'data/figure1-species/derived')
out<-file.path(root,'Figure1-Map');dir.create(derived,recursive=TRUE,showWarnings=FALSE);dir.create(out,recursive=TRUE,showWarnings=FALSE)
sumdata<-read_tsv(file.path(derived,'species_by_continent_source_data.tsv'),show_col_types=FALSE)
conts<-c('Central America','Africa','Asia','Europe')
stopifnot(nrow(sumdata)==38L,sum(sumdata$sample_n)==547L)
colors<-c('Insectivore'='#E64B35','Omnivore'='#3C5488','Folivore'='#00A087','Frugivore'='#8494B3','Other herbivores'='#7B6246')
sumdata<-sumdata%>%mutate(continent=factor(continent,levels=conts),key=paste(continent,species,sep='|'))%>%arrange(continent,nonhost_Gb,species)%>%mutate(key=factor(key,levels=key),diet=factor(diet,levels=names(colors)))
labels<-setNames(gsub('_',' ',sumdata$species),as.character(sumdata$key))
start<-10^floor(log10(min(sumdata$nonhost_Gb)))
p<-ggplot(sumdata,aes(y=key))+
 geom_segment(aes(x=start,xend=nonhost_Gb,yend=key),colour='#D5D5D0',linewidth=0.4)+
 geom_point(aes(x=nonhost_Gb,fill=diet),shape=21,size=2.6,colour='white',stroke=0.3)+
 facet_grid(continent~.,scales='free_y',space='free_y',switch='y')+
 scale_y_discrete(labels=labels,expand=expansion(add=0.65))+
 scale_x_log10(breaks=c(0.1,1,10,100,1000),labels=scales::label_number(big.mark=',',accuracy=0.1),expand=expansion(mult=c(0.01,0.04)))+
 scale_fill_manual(values=colors,breaks=names(colors),labels=c('Insectivore','Omnivores','Folivores','Frugivores','Other herbivores'),drop=FALSE,name='Diet')+
 labs(x='Host-removed sequencing data (Gb, log scale)',y=NULL)+
 theme_classic(base_size=8,base_family='Helvetica')+
 theme(axis.text.y=element_text(size=7.8,face='italic',colour='#252525',margin=margin(r=4)),
 axis.text.x=element_text(size=7.5,colour='#252525'),axis.title.x=element_text(size=8,margin=margin(t=6)),
 axis.line.y=element_blank(),axis.ticks.y=element_blank(),axis.line.x=element_line(linewidth=0.3),
 panel.spacing.y=unit(4,'mm'),strip.placement='outside',strip.background=element_blank(),
 strip.text.y.left=element_text(angle=0,size=8,face='bold',margin=margin(r=6)),
 legend.position='bottom',legend.title=element_text(size=8,face='bold'),legend.text=element_text(size=7.5),
 legend.key.width=unit(4,'mm'),legend.key.height=unit(4,'mm'),
 plot.margin=margin(5,6,5,5),plot.background=element_rect(fill='white',colour=NA))
w<-183/25.4;h<-245/25.4
base<-file.path(out,'Figure1_species_by_continent')
# Measure each actual rendered facet viewport, not unsolved null units.
g<-ggplotGrob(p)
pdf(file.path(derived,'alignment_probe.pdf'),width=w,height=h,family='Helvetica',useDingbats=FALSE)
grid.newpage();grid.draw(g);grid.force()
rows<-g$layout[grepl('^panel-',g$layout$name),];rows<-rows[order(rows$t),]
vpnames<-grid.ls(viewports=TRUE,grobs=FALSE,print=FALSE)$name
panels<-lapply(seq_len(nrow(rows)),function(i){
 r<-rows[i,];v<-paste0(r$name,'.',r$t,'-',r$l,'-',r$b,'-',r$r)
 stopifnot(v%in%vpnames);seekViewport(v)
 lo<-deviceLoc(unit(0,'npc'),unit(0,'npc'),valueOnly=TRUE);hi<-deviceLoc(unit(1,'npc'),unit(1,'npc'),valueOnly=TRUE)
 upViewport(0)
 list(id=conts[i],bbox_pt=c(lo$x,lo$y,hi$x,hi$y)*72)
})
dev.off();unlink(file.path(derived,'alignment_probe.pdf'))
jsonlite::write_json(list(schema_version=1L,backend='r-ggplot2-facets',figure=list(width_pt=w*72,height_pt=h*72),panels=panels,column_groups=list(conts),exemptions=list()),file.path(derived,'panel_layout.json'),auto_unbox=TRUE,pretty=TRUE)
pdf(paste0(base,'.pdf'),width=w,height=h,family='Helvetica',useDingbats=FALSE);print(p);dev.off()
svglite::svglite(paste0(base,'.svg'),width=w,height=h);print(p);dev.off()
ragg::agg_png(paste0(base,'.png'),width=183,height=245,units='mm',res=600);print(p);dev.off()
ragg::agg_png(file.path(derived,'preview.png'),width=183,height=245,units='mm',res=300);print(p);dev.off()
writeLines(capture.output(sessionInfo()),file.path(derived,'R_session_info.txt'))
cat('Saved',base,'\n')
