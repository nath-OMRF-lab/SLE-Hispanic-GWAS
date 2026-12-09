#!/usr/bin/env Rscript
invisible(Sys.setlocale('LC_CTYPE','C.UTF-8'))
suppressMessages({library(data.table);library(openxlsx);library(pROC);library(ggplot2);library(patchwork)})
args<-commandArgs(TRUE);val<-function(x)args[match(x,args)+1];manifest<-val('--manifest');famfile<-val('--fam');out<-val('--out-xlsx');done<-val('--done')
m<-fread(manifest);fam<-fread(famfile,header=FALSE);setnames(fam,1:6,c('FID','IID','PAT','MAT','SEX','PHENOTYPE'));fam[,Outcome:=fifelse(PHENOTYPE==2,1L,fifelse(PHENOTYPE==1,0L,NA_integer_))];fam<-fam[!is.na(Outcome),.(FID,IID,Outcome)]
readscore<-function(path,id){x<-fread(path);z<-intersect(c('PRS','SCORESUM','SCORE'),names(x))[1];if(is.na(z))stop('Missing score: ',path);x<-x[,.(FID,IID,V=get(z))];setnames(x,'V',id);x}
rows<-details<-scores<-list()
for(i in 1:nrow(m)){x<-m[i];s<-fread(x$Summary);d<-merge(fam,readscore(x$Score,x$Result_ID),by=c('FID','IID'));d<-d[is.finite(get(x$Result_ID))];r<-roc(d$Outcome,d[[x$Result_ID]],direction='<',quiet=TRUE);if(abs(as.numeric(auc(r))-s$AUC)>1e-10)stop('AUC mismatch: ',x$Result_ID)
 auc_se<-sqrt(as.numeric(var(r)))
 rows[[i]]<-data.table(Result_ID=x$Result_ID,Method=x$Method,Target=x$Target,Training_Data=x$Training_Data,AUC=s$AUC,AUC_SE_DeLong=auc_se,AUC_95CI=sprintf('%.4f (95%% CI: %.4f–%.4f)',s$AUC,s$AUC.Lower,s$AUC.Upper),Nagelkerke_R2=s$PRS.R2,Nagelkerke_R2_95CI=sprintf('%.4f (95%% CI: %.4f–%.4f)',s$PRS.R2,s$PRS.R2.Lower,s$PRS.R2.Upper),Liability_Adjusted_R2=s$PRS.R2.adj,Liability_Adjusted_R2_95CI=sprintf('%.4f (95%% CI: %.4f–%.4f)',s$PRS.R2.adj,s$PRS.R2.adj.Lower,s$PRS.R2.adj.Upper),P_value=s$P,Coefficient=s$Coefficient,Standard_Error=s$Standard.Error,SNPs=s$Num_SNP,Individuals=nrow(d),Cases=sum(d$Outcome==1),Controls=sum(d$Outcome==0),Threshold=s$Threshold,Prevalence=s$Prevalence)
 v<-d[[x$Result_ID]];details[[x$Result_ID]]<-data.table(Metric=c('Method','Target','Training data','AUC','Nagelkerke R²','Liability-adjusted R²','P-value','SNPs','Individuals','Cases','Controls','Threshold','Population prevalence','Score mean','Score SD','Score minimum','Score maximum','Summary source','Score source'),Value=c(x$Method,x$Target,x$Training_Data,sprintf('%.4f (95%% CI: %.4f–%.4f)',s$AUC,s$AUC.Lower,s$AUC.Upper),sprintf('%.4f (95%% CI: %.4f–%.4f)',s$PRS.R2,s$PRS.R2.Lower,s$PRS.R2.Upper),sprintf('%.4f (95%% CI: %.4f–%.4f)',s$PRS.R2.adj,s$PRS.R2.adj.Lower,s$PRS.R2.adj.Upper),format(s$P,scientific=TRUE,digits=4),format(s$Num_SNP,big.mark=','),nrow(d),sum(d$Outcome==1),sum(d$Outcome==0),s$Threshold,s$Prevalence,mean(v),sd(v),min(v),max(v),x$Summary,x$Score));scores[[x$Result_ID]]<-d}
overview<-rbindlist(rows)
pairs<-combn(m$Result_ID,2,simplify=FALSE);dl<-rbindlist(lapply(pairs,function(p){a<-copy(scores[[p[1]]]);b<-copy(scores[[p[2]]]);setnames(a,p[1],'A');setnames(b,p[2],'B');d<-merge(a,b,by=c('FID','IID','Outcome'));ra<-roc(d$Outcome,d$A,direction='<',quiet=TRUE);rb<-roc(d$Outcome,d$B,direction='<',quiet=TRUE);t<-roc.test(ra,rb,paired=TRUE,method='delong',conf.level=.95);ci<-if(is.null(t$conf.int))c(NA,NA)else as.numeric(t$conf.int);ia<-match(p[1],m$Result_ID);ib<-match(p[2],m$Result_ID);data.table(Model_A=p[1],Method_A=m$Method[ia],Training_Data_A=m$Training_Data[ia],AUC_A=as.numeric(auc(ra)),Model_B=p[2],Method_B=m$Method[ib],Training_Data_B=m$Training_Data[ib],AUC_B=as.numeric(auc(rb)),AUC_Difference_A_minus_B=as.numeric(auc(ra)-auc(rb)),Difference_95CI_Lower=ci[1],Difference_95CI_Upper=ci[2],DeLong_Z=as.numeric(t$statistic),DeLong_P=t$p.value,Individuals=nrow(d),Cases=sum(d$Outcome==1),Controls=sum(d$Outcome==0))}));dl[,DeLong_P_BH:=p.adjust(DeLong_P,'BH')];dl[,Significant_0.05:=DeLong_P<.05];dl[,Significant_BH_0.05:=DeLong_P_BH<.05]
# ------------------------------------------------------------------ #
# Combined figure: horizontal AUC bar chart (highest to lowest) beside a
# paired DeLong significance matrix (stars = BH-adjusted p-value). Method
# (PRSice vs PRS-CSx) is carried purely by colour (bar fill + a small
# coloured square tag beside each label) — every label itself shows only
# the cleaned-up training-dataset name, never the method name.
#
# Note: axis labels deliberately stay plain-text element_text(), not
# ggtext::element_markdown() — patchwork silently drops element_markdown's
# rich-text parsing when panels are combined (confirmed with
# patchwork 1.3.1 / ggplot2 4.0.0), so a markdown-coloured label would
# render as raw "<span style=...>" text instead. Plain geom_point tags do
# the same job without depending on that combination working.
# ------------------------------------------------------------------ #
ink<-'#0b0b0b';ink2<-'#52514e';muted<-'#898781';grid_col<-'#e1e0d9';card<-'#fcfcfb';stripe<-'#f0efec'
pal_method<-c(PRSice='#2a78d6','PRS-CSx'='#eb6834','PRS-CS'='#1baf7a')

# Publication-style training-dataset labels for the 11 known LAMR results.
# Raw tokens are dataset nicknames, not ancestry codes (EURFIN.tsv = the
# standalone EUR GWAS; Wang.tsv = the EAS GWAS; "hisp"/"Hisp" = AMR). Every
# ancestry now has a PRSice (clump+threshold) row AND a PRS-CS (continuous
# shrinkage) row, so single-ancestry labels are tagged by algorithm
# ("C+T" vs "CS") to stay unique; two-ancestry combos are tagged by *how*
# they're combined: PRSice_hisp* runs on a GWAS-level METAL meta-analysis
# ("GWAS meta"), while PRSCSx_AMR_* stacks separately-fit single-ancestry
# PRS scores after the fact ("PRS meta") — same nominal ancestry pair,
# methodologically different, so both need to read differently even though
# colour (Method) already separates them.
dataset_labels<-c(
  PRSice_EURFIN='EUR (C+T)',
  PRScs_EURFIN='EUR (CS)',
  PRSice_hispEUR='AMR-EUR (GWAS meta)',
  PRSCSx_AMR_EUR='AMR-EUR (PRS meta)',
  PRSice_Wang='EAS (C+T)',
  PRScs_Wang='EAS (CS)',
  PRSice_hispEAS='AMR-EAS (GWAS meta)',
  PRSCSx_AMR_EAS='AMR-EAS (PRS meta)',
  PRSice_Hisp='AMR (C+T)',
  PRScs_Hisp='AMR (CS)',
  PRSCSx_Joint_AMR_EUR_EAS='AMR-EUR-EAS (joint)')

# Fallback for any Result_ID not covered above (e.g. if the manifest grows):
# generic camelCase -> spaced cleanup with the same ancestry-code overrides.
name_overrides<-c(EURFIN='EUR',WANG='EAS',HISP='AMR')
clean_dataset_name<-function(id){
  x<-sub('^(PRSice|PRSCSx)_','',id)
  joint<-grepl('^Joint_',x);x<-sub('^Joint_','',x)
  x<-gsub('([a-z])([A-Z])','\\1 \\2',x)
  x<-trimws(gsub('\\s+',' ',gsub('_',' + ',x)))
  words<-vapply(strsplit(x,' ')[[1]],function(w){
    if(toupper(w)%in%names(name_overrides))return(name_overrides[[toupper(w)]])
    if(!grepl('^[A-Za-z]+$',w))return(w)
    if(grepl('^[A-Z]+$',w))return(w)
    paste0(toupper(substr(w,1,1)),substr(w,2,nchar(w)))
  },character(1))
  x<-paste(words,collapse=' ');if(joint)x<-paste0(x,' (meta)');x
}
overview[,DataName:=ifelse(Result_ID%in%names(dataset_labels),dataset_labels[Result_ID],
                            vapply(Result_ID,clean_dataset_name,character(1)))]
overview[,Rank:=frank(-AUC,ties.method='first')]

lvl_asc<-overview[order(AUC)]$DataName;lvl_desc<-rev(lvl_asc)
n_cat<-length(lvl_asc)
stripe_pos<-seq(2,n_cat,by=2)

n_ind<-overview$Individuals[1];n_case<-overview$Cases[1];n_ctrl<-overview$Controls[1]
caption_txt<-sprintf('LAMR cohort: N = %s (cases = %s, controls = %s). DeLong test BH-adjusted across %d pairwise comparisons. Row order and shaded bands match panel 1.',
                      format(n_ind,big.mark=','),format(n_case,big.mark=','),format(n_ctrl,big.mark=','),nrow(dl))

card_theme<-theme(plot.background=element_rect(fill=card,colour=grid_col,linewidth=0.5),
                   panel.background=element_rect(fill=card,colour=NA))

bar_df<-copy(overview);bar_df[,label:=factor(DataName,levels=lvl_asc)]
maxv<-max(bar_df$AUC)
p_bar<-ggplot(bar_df,aes(x=label,y=AUC))+
  geom_rect(data=data.frame(pos=stripe_pos),inherit.aes=FALSE,
            aes(xmin=pos-0.5,xmax=pos+0.5,ymin=-Inf,ymax=Inf),fill=stripe)+
  geom_col(aes(fill=Method),width=0.62,colour='white',linewidth=0.6)+
  geom_hline(yintercept=0.5,linetype='dashed',colour=muted,linewidth=0.5)+
  annotate('text',x=0.58,y=0.5,label='chance',colour=muted,size=2.8,vjust=1.3,hjust=0.5,fontface='italic')+
  geom_point(aes(y=-0.05*maxv,fill=Method),shape=21,size=7.5,colour='white',stroke=0.6,show.legend=FALSE)+
  geom_text(aes(y=-0.05*maxv,label=Rank),colour='white',size=2.5,fontface='bold')+
  geom_label(aes(label=sprintf('%.2f',AUC)),hjust=-0.12,size=3.4,colour=ink,
             fill='white',linewidth=0,label.padding=unit(0.16,'lines'),fontface='bold')+
  coord_flip(clip='off')+
  scale_y_continuous(limits=c(-0.1*maxv,maxv*1.2),expand=c(0,0),
                      breaks=scales::pretty_breaks(4),labels=scales::label_number(accuracy=0.01))+
  scale_fill_manual(values=pal_method)+
  labs(title='AUC ranking',subtitle='Highest to lowest, numbered by rank',x=NULL,y='AUC',fill='Method')+
  theme_minimal(base_size=12)+
  theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
        panel.grid.major.x=element_line(colour=grid_col),
        axis.text.y=element_text(colour=ink,size=10,margin=margin(r=4),face='bold'),
        axis.ticks=element_blank(),
        plot.title=element_text(face='bold',size=13,colour=ink),
        plot.subtitle=element_text(size=9.5,colour=ink2,face='italic'),
        plot.margin=margin(8,28,8,8),legend.position='bottom')+
  card_theme

sig<-rbind(dl[,.(Row=Model_A,Col=Model_B,P=DeLong_P_BH)],dl[,.(Row=Model_B,Col=Model_A,P=DeLong_P_BH)])
sig[,Stars:=as.character(cut(P,c(-Inf,.001,.01,.05,Inf),labels=c('***','**','*','ns')))]
sig[,Plabel:=sprintf('%.1e',P)]
sig[,TextCol:=ifelse(Stars%in%c('**','***'),'#ffffff',ink)]
id2name<-setNames(overview$DataName,overview$Result_ID)
sig[,Row:=id2name[Row]];sig[,Col:=id2name[Col]]
sig[,Row:=factor(Row,levels=lvl_asc)];sig[,Col:=factor(Col,levels=lvl_desc)]
# The matrix is symmetric (A-vs-B duplicates B-vs-A), so keep only the
# lower triangle — the diagonal runs top-left (best model) to bottom-right
# (worst), and RowNum+ColNum<=n_cat+1 is everything on or below it.
sig[,RowNum:=as.integer(Row)];sig[,ColNum:=as.integer(Col)]
sig<-sig[RowNum+ColNum<=n_cat+1]
diag_df<-overview[,.(Row=factor(DataName,levels=lvl_asc),Col=factor(DataName,levels=lvl_desc),AUC,Method)]
star_cols<-c(ns='#f0efec','*'='#b7d3f6','**'='#5598e7','***'='#1c5cab')

p_mat<-ggplot(sig,aes(Col,Row))+
  geom_rect(data=data.frame(pos=stripe_pos),inherit.aes=FALSE,
            aes(ymin=pos-0.5,ymax=pos+0.5,xmin=-Inf,xmax=Inf),fill=stripe)+
  geom_tile(aes(fill=Stars),width=0.86,height=0.86,colour=NA)+
  geom_text(aes(label=Stars,colour=TextCol),fontface='bold',size=3.1,vjust=-0.05)+
  geom_text(aes(label=Plabel,colour=TextCol),size=1.85,vjust=1.6)+
  scale_colour_identity()+
  geom_point(data=diag_df,aes(Col,Row),shape=21,size=15,fill=muted,colour='white',stroke=1.1)+
  geom_text(data=diag_df,aes(Col,Row,label=sprintf('%.2f',AUC)),colour='white',size=2.6,fontface='bold')+
  scale_fill_manual(values=star_cols,breaks=c('ns','*','**','***'),name='DeLong p (BH-adj.)',
                     labels=c('ns (>=.05)','* (<.05)','** (<.01)','*** (<.001)'))+
  labs(title='Pairwise significance',subtitle='Lower triangle only. Circles: model AUC. Cells: stars + exact BH-adjusted p, same order as panel 1',x=NULL,y=NULL)+
  coord_fixed()+
  theme_minimal(base_size=12)+
  theme(axis.text.x=element_text(angle=40,hjust=1,colour=ink,size=9),
        axis.text.y=element_text(colour=ink,size=10,face='bold'),
        axis.ticks=element_blank(),panel.grid=element_blank(),
        plot.title=element_text(face='bold',size=13,colour=ink),
        plot.subtitle=element_text(size=9.5,colour=ink2,face='italic'),
        plot.margin=margin(8,8,8,8),legend.position='bottom')+
  card_theme

combo<-(p_bar+p_mat+plot_layout(widths=c(1,1.2),guides='collect'))+plot_annotation(
  title='LAMR polygenic score comparison',
  subtitle='AUC ranking (left) and pairwise DeLong significance (right) across ancestry-informed PRSice, PRS-CS and PRS-CSx models',
  caption=caption_txt,
  theme=theme(plot.title=element_text(face='bold',size=16,colour=ink,margin=margin(b=2)),
              plot.subtitle=element_text(size=10.5,colour=ink2,margin=margin(b=8)),
              plot.caption=element_text(hjust=0,size=8.5,colour=muted,margin=margin(t=10))))&
  theme(legend.position='bottom')
summary_plot_path<-file.path(dirname(out),'LAMR_auc_delong_summary.png')
dir.create(dirname(summary_plot_path),recursive=TRUE,showWarnings=FALSE)
fig_w<-6+n_cat*0.95;fig_h<-2.6+n_cat*0.58
suppressWarnings(ggsave(summary_plot_path,combo,width=fig_w,height=fig_h,dpi=170,bg='white'))

# ------------------------------------------------------------------ #
# Alternative "merged" figure: same data, one fused panel instead of two
# side-by-side cards. The significance matrix and the AUC ranking share a
# single continuous coordinate system — bars are an annotation track
# attached flush to the matrix's right edge on the exact same row axis,
# separated by a thin rule instead of a gap, so it reads as one object
# rather than two panels glued together. ggnewscale gives the matrix tiles
# and the bars independent fill scales (and legends) within that one plot.
# Kept alongside the original two-panel Summary_Plot, not a replacement.
# ------------------------------------------------------------------ #
sig_m<-copy(sig)
merge_df<-copy(overview)
merge_df[,RowNum:=match(DataName,lvl_asc)];merge_df[,ColNum:=match(DataName,lvl_desc)]

# Layout: bar track first (left), significance matrix second (right) —
# reversed from a plain left-to-right "matrix then bars" reading order.
bar_x0<-1;bar_span<-3.6;gap<-1.9
col_shift<-bar_x0+bar_span+gap
bar_scale<-function(a)bar_x0+(a/maxv)*bar_span
merge_df[,BarEnd:=bar_scale(AUC)];merge_df[,ColPlot:=ColNum+col_shift]
sig_m[,ColPlot:=ColNum+col_shift]
chance_x<-bar_scale(0.5)
grid_x<-bar_scale(scales::pretty_breaks(3)(c(0,maxv)));grid_x<-grid_x[grid_x>bar_x0]
divider_x<-bar_x0+bar_span+gap/2

p_merge<-ggplot()+
  geom_rect(data=data.frame(pos=stripe_pos),inherit.aes=FALSE,
            aes(xmin=0.4,xmax=col_shift+n_cat+0.6,ymin=pos-0.5,ymax=pos+0.5),fill=stripe)+
  geom_vline(xintercept=grid_x,colour=grid_col,linewidth=0.4)+
  geom_vline(xintercept=chance_x,linetype='dashed',colour=muted,linewidth=0.5)+
  geom_vline(xintercept=divider_x,colour=grid_col,linewidth=0.9)+
  geom_tile(data=sig_m,aes(ColPlot,RowNum,fill=Stars),width=0.86,height=0.86,colour=NA)+
  geom_text(data=sig_m,aes(ColPlot,RowNum,label=Stars,colour=TextCol),fontface='bold',size=3.0,vjust=-0.05)+
  geom_text(data=sig_m,aes(ColPlot,RowNum,label=Plabel,colour=TextCol),size=1.75,vjust=1.6)+
  scale_colour_identity()+
  scale_fill_manual(values=star_cols,breaks=c('ns','*','**','***'),name='DeLong p (BH-adj.)',
                     labels=c('ns (>=.05)','* (<.05)','** (<.01)','*** (<.001)'))+
  geom_tile(data=merge_df,aes(x=ColPlot,y=RowNum),width=0.86,height=0.86,fill=muted,colour=NA)+
  ggnewscale::new_scale_fill()+
  geom_rect(data=merge_df,aes(xmin=bar_x0,xmax=BarEnd,ymin=RowNum-0.3,ymax=RowNum+0.3,fill=Method),
            colour='white',linewidth=0.4)+
  geom_point(data=merge_df,aes(x=bar_x0,y=RowNum,fill=Method),shape=21,size=6,colour='white',
             stroke=0.5,show.legend=FALSE)+
  geom_text(data=merge_df,aes(x=bar_x0,y=RowNum,label=Rank),colour='white',size=2.2,fontface='bold')+
  geom_text(data=merge_df,aes(x=BarEnd,y=RowNum,label=sprintf('%.2f',AUC)),hjust=-0.15,size=3.0,
            colour=ink,fontface='bold')+
  scale_fill_manual(values=pal_method,breaks=names(pal_method),name='Method')+
  annotate('text',x=bar_x0,y=n_cat+0.9,label='AUC',colour=ink2,size=3.1,fontface='bold',hjust=0)+
  scale_x_continuous(breaks=col_shift+(1:n_cat),labels=lvl_desc,expand=expansion(add=c(0.3,1.2)))+
  scale_y_continuous(breaks=1:n_cat,labels=lvl_asc,expand=expansion(add=c(0.6,1.1)))+
  coord_cartesian(clip='off')+
  labs(title='LAMR polygenic score comparison — merged view',
       subtitle='One fused panel: AUC ranking (bar track, left) attached to the lower-triangle DeLong significance matrix (stars + BH-adjusted p, right), same row order throughout',
       caption=sprintf('LAMR cohort: N = %s (cases = %s, controls = %s). DeLong test BH-adjusted across %d pairwise comparisons.',
                        format(n_ind,big.mark=','),format(n_case,big.mark=','),format(n_ctrl,big.mark=','),nrow(dl)),
       x=NULL,y=NULL)+
  theme_minimal(base_size=12)+
  theme(axis.text.x=element_text(angle=40,hjust=1,colour=ink,size=9),
        axis.text.y=element_text(colour=ink,size=10,face='bold'),
        axis.ticks=element_blank(),panel.grid=element_blank(),
        plot.title=element_text(face='bold',size=16,colour=ink,margin=margin(b=2)),
        plot.subtitle=element_text(size=10.5,colour=ink2,margin=margin(b=8)),
        plot.caption=element_text(hjust=0,size=8.5,colour=muted,margin=margin(t=10)),
        legend.position='bottom',
        plot.background=element_rect(fill=card,colour=grid_col,linewidth=0.5),
        panel.background=element_rect(fill=card,colour=NA),
        plot.margin=margin(10,14,10,10))

merged_plot_path<-file.path(dirname(out),'LAMR_auc_delong_merged.png')
fig_w2<-4.6+(n_cat+5.9)*0.62;fig_h2<-2.8+n_cat*0.62
suppressWarnings(ggsave(merged_plot_path,p_merge,width=fig_w2,height=fig_h2,dpi=170,bg='white'))

# ------------------------------------------------------------------ #
# Clean redesign: a dot-and-interval AUC plot (point = AUC, whiskers =
# 95% CI from the DeLong SE — sqrt(var(roc)), the same variance
# roc.test(method='delong') uses for the pairwise tests) next to a
# decluttered lower-triangle significance heatmap — colour alone carries
# the ns/*/**/*** tier, no per-cell p-values. Two clearly separate panels,
# not fused, minimal chrome, sentence-case labels, no bold. A second,
# matrix-free alternative annotates each model with a compact-letter
# display instead (multcompView): models sharing a letter are not
# significantly different.
# ------------------------------------------------------------------ #
clean_df<-copy(overview)
clean_df[,CI_L:=AUC-1.96*AUC_SE_DeLong];clean_df[,CI_U:=AUC+1.96*AUC_SE_DeLong]
clean_df[,label:=factor(DataName,levels=lvl_asc)]
auc_x_max<-max(clean_df$CI_U)*1.08

# Panel A here is the original bar chart (same look as Summary_Plot's p_bar
# — coloured bars, rank badges, chance line) with a 95% CI whisker
# (AUC ± 1.96 × DeLong SE) added on top of each bar, per PI request.
bar_df2<-copy(overview);bar_df2[,label:=factor(DataName,levels=lvl_asc)]
bar_df2[,CI_L:=AUC-1.96*AUC_SE_DeLong];bar_df2[,CI_U:=AUC+1.96*AUC_SE_DeLong]
maxv2<-max(bar_df2$CI_U)

p_dotA<-ggplot(bar_df2,aes(x=label,y=AUC))+
  geom_rect(data=data.frame(pos=stripe_pos),inherit.aes=FALSE,
            aes(xmin=pos-0.5,xmax=pos+0.5,ymin=-Inf,ymax=Inf),fill=stripe)+
  geom_col(aes(fill=Method),width=0.62,colour='white',linewidth=0.6)+
  geom_errorbar(aes(ymin=CI_L,ymax=CI_U),width=0.22,linewidth=0.6,colour=ink)+
  geom_hline(yintercept=0.5,linetype='dashed',colour=muted,linewidth=0.5)+
  annotate('text',x=0.58,y=0.5,label='chance',colour=muted,size=2.8,vjust=1.3,hjust=0.5,fontface='italic')+
  geom_point(aes(y=-0.05*maxv2,fill=Method),shape=21,size=7.5,colour='white',stroke=0.6,show.legend=FALSE)+
  geom_text(aes(y=-0.05*maxv2,label=Rank),colour='white',size=2.5,fontface='bold')+
  geom_label(aes(y=CI_U,label=sprintf('%.2f',AUC)),hjust=-0.12,size=3.4,colour=ink,
             fill='white',linewidth=0,label.padding=unit(0.16,'lines'),fontface='bold')+
  coord_flip(clip='off')+
  scale_y_continuous(limits=c(-0.1*maxv2,maxv2*1.2),expand=c(0,0),
                      breaks=scales::pretty_breaks(4),labels=scales::label_number(accuracy=0.01))+
  scale_fill_manual(values=pal_method)+
  labs(title='AUC ranking',subtitle='Bars = AUC, whiskers = 95% CI (AUC ± 1.96 × DeLong SE), numbered by rank',x=NULL,y='AUC',fill='Method')+
  theme_minimal(base_size=12)+
  theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
        panel.grid.major.x=element_line(colour=grid_col),
        axis.text.y=element_text(colour=ink,size=10,margin=margin(r=4),face='bold'),
        axis.ticks=element_blank(),
        plot.title=element_text(face='bold',size=13,colour=ink),
        plot.subtitle=element_text(size=9.5,colour=ink2,face='italic'),
        plot.margin=margin(8,28,8,8),legend.position='bottom')+
  card_theme

tier_cols<-c(ns='#f0efec','*'='#9ec5f4','**'='#3987e5','***'='#104281')
sig_clean<-copy(sig)
sig_clean[,GlyphCol:=ifelse(Stars%in%c('**','***'),'#ffffff',ink)]

p_matB<-ggplot(sig_clean,aes(Col,Row))+
  geom_tile(aes(fill=Stars),width=0.92,height=0.92,colour='white',linewidth=0.7)+
  geom_text(aes(label=Stars,colour=GlyphCol),size=2.9)+
  scale_colour_identity()+
  scale_fill_manual(values=tier_cols,breaks=c('ns','*','**','***'),name='Significance',
                     labels=c('ns','p < .05','p < .01','p < .001'))+
  labs(title='Pairwise significance',subtitle='Lower triangle only, BH-adjusted DeLong tests',x=NULL,y=NULL)+
  coord_fixed()+
  theme_minimal(base_size=12)+
  theme(axis.text.x=element_text(angle=40,hjust=1,colour=ink,size=9),
        axis.text.y=element_text(colour=ink,size=10),
        axis.ticks=element_blank(),panel.grid=element_blank(),panel.border=element_blank(),
        plot.title=element_text(size=12,colour=ink),
        plot.subtitle=element_text(size=9,colour=ink2),
        legend.position='bottom')

clean_caption<-sprintf('Cohort N = %s (cases = %s, controls = %s). %d BH-adjusted pairwise DeLong comparisons.',
                        format(n_ind,big.mark=','),format(n_case,big.mark=','),format(n_ctrl,big.mark=','),nrow(dl))

combo_clean<-(p_dotA+p_matB+plot_layout(widths=c(1,1),guides='collect'))+plot_annotation(
  caption=clean_caption,
  theme=theme(plot.caption=element_text(hjust=0,size=8.5,colour=muted,margin=margin(t=10))))&
  theme(legend.position='bottom')

clean_plot_path<-file.path(dirname(out),'LAMR_auc_delong_clean.png')
fig_w_clean<-6+n_cat*0.82;fig_h_clean<-2.3+n_cat*0.55
suppressWarnings(ggsave(clean_plot_path,combo_clean,width=fig_w_clean,height=fig_h_clean,dpi=170,bg='white'))

# --- Optional alternative: compact letter display instead of the matrix ---
p_named<-setNames(dl$DeLong_P_BH,paste(dl$Model_A,dl$Model_B,sep='-'))
cld<-multcompView::multcompLetters(p_named,threshold=.05)$Letters
cld_df<-data.table(Result_ID=names(cld),CLD=unname(cld))
clean_df2<-merge(clean_df,cld_df,by='Result_ID')
clean_df2[,label:=factor(DataName,levels=lvl_asc)]
cld_x_max<-auc_x_max+0.045

p_cld<-ggplot(clean_df2,aes(x=label,y=AUC,colour=Method))+
  geom_blank()+
  geom_hline(yintercept=0.5,linetype='dashed',colour=muted,linewidth=0.5)+
  annotate('text',x=0.6,y=0.5,label='chance',colour=muted,size=2.8,vjust=1.4,hjust=0.5)+
  geom_errorbar(aes(ymin=CI_L,ymax=CI_U),width=0.18,linewidth=0.7)+
  geom_point(size=2.7)+
  geom_text(aes(y=CI_U,label=sprintf('%.2f',AUC)),hjust=-0.3,size=3.2,colour=ink,show.legend=FALSE)+
  geom_text(aes(y=auc_x_max,label=CLD),hjust=0,size=3.2,colour=ink2,fontface='italic',show.legend=FALSE)+
  coord_flip(clip='off')+
  scale_y_continuous(limits=c(0.5,cld_x_max),expand=c(0,0),breaks=scales::pretty_breaks(5))+
  scale_colour_manual(values=pal_method)+
  labs(title='AUC by model',
       subtitle='95% CI (AUC ± 1.96 × DeLong SE). Models sharing a letter are not significantly different (BH-adjusted, α = .05)',
       x=NULL,y='AUC',colour='Method',caption=clean_caption)+
  theme_minimal(base_size=12)+
  theme(panel.grid.major.x=element_blank(),panel.grid.minor=element_blank(),
        panel.grid.major.y=element_line(colour=grid_col,linewidth=0.35),
        panel.border=element_blank(),
        axis.text.y=element_text(colour=ink,size=10),
        axis.ticks=element_blank(),
        plot.title=element_text(size=12,colour=ink),
        plot.subtitle=element_text(size=9,colour=ink2),
        plot.caption=element_text(hjust=0,size=8.5,colour=muted,margin=margin(t=10)),
        plot.margin=margin(8,34,8,8),legend.position='bottom')

cld_plot_path<-file.path(dirname(out),'LAMR_auc_cld.png')
fig_w_cld<-10.2;fig_h_cld<-2.0+n_cat*0.5
suppressWarnings(ggsave(cld_plot_path,p_cld,width=fig_w_cld,height=fig_h_cld,dpi=170,bg='white'))

wb<-createWorkbook('prsice2snakemake');title<-createStyle(textDecoration='bold',fontSize=15,fontColour='#17365D');section<-createStyle(textDecoration='bold',fgFill='#D9EAF7');n4<-createStyle(numFmt='0.0000');sci<-createStyle(numFmt='0.00E+00');ints<-createStyle(numFmt='#,##0')
addWorksheet(wb,'Overview');freezePane(wb,'Overview',firstActiveRow=5);writeData(wb,'Overview','LAMR PRSice and PRS-CSx Results',1,1);addStyle(wb,'Overview',title,1,1);writeData(wb,'Overview',paste('Generated:',format(Sys.time(),'%Y-%m-%d %H:%M %Z')),2,1);writeDataTable(wb,'Overview',overview,startRow=4,tableStyle='TableStyleMedium2');setColWidths(wb,'Overview',1:ncol(overview),'auto');setColWidths(wb,'Overview',which(names(overview)%in%c('Training_Data','AUC_95CI','Nagelkerke_R2_95CI','Liability_Adjusted_R2_95CI')),38);addStyle(wb,'Overview',n4,5:(4+nrow(overview)),which(names(overview)%in%c('AUC','Nagelkerke_R2','Liability_Adjusted_R2','Coefficient','Standard_Error')),gridExpand=TRUE);addStyle(wb,'Overview',sci,5:(4+nrow(overview)),which(names(overview)=='P_value'),gridExpand=TRUE);addStyle(wb,'Overview',ints,5:(4+nrow(overview)),which(names(overview)%in%c('SNPs','Individuals','Cases','Controls')),gridExpand=TRUE)
addWorksheet(wb,'DeLong');freezePane(wb,'DeLong',firstActiveRow=5);writeData(wb,'DeLong','Paired DeLong AUC Comparisons',1,1);addStyle(wb,'DeLong',title,1,1);writeData(wb,'DeLong',sprintf('All %d comparisons use explicitly ID-matched individuals; BH adjusts across all tests.',nrow(dl)),2,1);writeDataTable(wb,'DeLong',dl,startRow=4,tableStyle='TableStyleMedium4');setColWidths(wb,'DeLong',1:ncol(dl),'auto');setColWidths(wb,'DeLong',which(names(dl)%in%c('Training_Data_A','Training_Data_B')),35);addStyle(wb,'DeLong',n4,5:(4+nrow(dl)),which(names(dl)%in%c('AUC_A','AUC_B','AUC_Difference_A_minus_B','Difference_95CI_Lower','Difference_95CI_Upper')),gridExpand=TRUE);addStyle(wb,'DeLong',sci,5:(4+nrow(dl)),which(names(dl)%in%c('DeLong_P','DeLong_P_BH')),gridExpand=TRUE)
addWorksheet(wb,'Summary_Plot');writeData(wb,'Summary_Plot','AUC Ranking and DeLong Significance Matrix',1,1);addStyle(wb,'Summary_Plot',title,1,1);insertImage(wb,'Summary_Plot',summary_plot_path,startRow=3,startCol=1,width=fig_w,height=fig_h,units='in')
addWorksheet(wb,'Summary_Plot_Merged');writeData(wb,'Summary_Plot_Merged','AUC Ranking Fused Into the DeLong Significance Matrix',1,1);addStyle(wb,'Summary_Plot_Merged',title,1,1);insertImage(wb,'Summary_Plot_Merged',merged_plot_path,startRow=3,startCol=1,width=fig_w2,height=fig_h2,units='in')
addWorksheet(wb,'Summary_Plot_Clean');writeData(wb,'Summary_Plot_Clean','Clean Redesign: AUC Dot Plot and Significance Matrix',1,1);addStyle(wb,'Summary_Plot_Clean',title,1,1);insertImage(wb,'Summary_Plot_Clean',clean_plot_path,startRow=3,startCol=1,width=fig_w_clean,height=fig_h_clean,units='in')
addWorksheet(wb,'Summary_Plot_CLD');writeData(wb,'Summary_Plot_CLD','Clean Redesign: AUC Dot Plot with Compact Letter Display',1,1);addStyle(wb,'Summary_Plot_CLD',title,1,1);insertImage(wb,'Summary_Plot_CLD',cld_plot_path,startRow=3,startCol=1,width=fig_w_cld,height=fig_h_cld,units='in')
for(i in 1:nrow(m)){x<-m[i];sh<-x$Sheet;addWorksheet(wb,sh);freezePane(wb,sh,firstActiveRow=4);writeData(wb,sh,paste(x$Result_ID,'details'),1,1);addStyle(wb,sh,title,1,1);z<-details[[x$Result_ID]];writeDataTable(wb,sh,z,startRow=3,tableStyle='TableStyleMedium2');setColWidths(wb,sh,1,28);setColWidths(wb,sh,2,85);if(nzchar(x$Coefficients)&&file.exists(x$Coefficients)){co<-fread(x$Coefficients);co[,Ancestry:=c(hisp_nolamr_metal='AMR',eurfin='EUR',wang='EAS')[BASE]];co<-co[,.(Ancestry,BASE,COEFFICIENT,MEAN,SD)];st<-nrow(z)+6;writeData(wb,sh,'Learned standardized-score coefficients',st,1);addStyle(wb,sh,section,st,1:5,gridExpand=TRUE);writeDataTable(wb,sh,co,startRow=st+1,tableStyle='TableStyleMedium4');addStyle(wb,sh,n4,(st+2):(st+1+nrow(co)),3:5,gridExpand=TRUE)}}
dir.create(dirname(out),recursive=TRUE,showWarnings=FALSE);saveWorkbook(wb,out,overwrite=TRUE);writeLines(c('DONE: LAMR requested PRS report',paste('Timestamp:',format(Sys.time(),'%Y-%m-%dT%H:%M:%SZ',tz='UTC')),paste('Workbook:',out),paste('Results:',nrow(overview)),paste('Paired DeLong comparisons:',nrow(dl))),done);cat(sprintf('Wrote %s (%d results, %d DeLong comparisons)\n',out,nrow(overview),nrow(dl)))
