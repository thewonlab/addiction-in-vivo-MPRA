script_arg <- grep('^--file=',commandArgs(FALSE),value=TRUE)[1]
root <- dirname(dirname(normalizePath(sub('^--file=','',script_arg))))
.libPaths(c(file.path(root,'code/siletti_R_library'),.libPaths()))
library(pheatmap);library(grid)
src <- file.path(root,'tables/siletti/merged_neurons_anatomical_regions_20261110')
out <- file.path(root,'plots/regenerated');dir.create(out,recursive=TRUE,showWarnings=FALSE)
types <- c('Astrocyte','Neuron','Oligodendrocyte lineage','Microglia');slug <- function(x)gsub(' ','_',tolower(x))
zs <- setNames(lapply(types,function(ct)as.matrix(read.delim(file.path(src,paste0(slug(ct),'_within_celltype_z.tsv')),row.names=1,check.names=FALSE))),types)
stopifnot(all(vapply(zs,nrow,integer(1))==162),all(vapply(zs,function(z)'DRD2'%in%rownames(z),logical(1))))
limit <- max(vapply(zs,function(z)max(abs(z)),numeric(1)));pal<-colorRampPalette(c('#313695','#74ADD1','#FFFFBF','#F46D43','#A50026'))(100)
manifest <- read.delim(file.path(src,'source_group_merge_manifest.tsv'),check.names=FALSE)
region_map <- unique(manifest[c('anatomical_region','division')]);stopifnot(!anyDuplicated(region_map$anatomical_region))
divisions <- sort(unique(region_map$division))
ann_colors <- list('Cell type'=setNames(c('#40A58B','#597E97','#E5C567','#967EB2'),types),'Anatomical division'=setNames(hcl.colors(length(divisions),'Dark 3'),divisions))
write.table(data.frame(level=c(rep('Cell type',4),rep('Anatomical division',length(divisions))),label=c(types,divisions),color=c(ann_colors[[1]],ann_colors[[2]])),file.path(src,'plot_annotation_colors.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
plots <- list()
for(ct in types){
 z <- zs[[ct]];stopifnot(all(is.finite(z)),max(abs(rowMeans(z)))<1e-10,all(abs(apply(z,1,sd)-1)<1e-10 | apply(z,1,sd)==0))
 division <- region_map$division[match(colnames(z),region_map$anatomical_region)];stopifnot(!anyNA(division))
 ac <- data.frame('Anatomical division'=factor(division,levels=divisions),'Cell type'=factor(rep(ct,ncol(z)),levels=types),check.names=FALSE,row.names=colnames(z))
 local_colors <- lapply(names(ac),function(n)ann_colors[[n]][unique(as.character(ac[[n]]))]);names(local_colors)<-names(ac)
 p <- pheatmap(z,scale='none',cluster_rows=TRUE,cluster_cols=TRUE,
  clustering_distance_cols='euclidean',treeheight_col=50,
  clustering_distance_rows='euclidean',clustering_method='average',
  annotation_col=ac,annotation_colors=local_colors,annotation_names_col=TRUE,
  drop_levels=TRUE,border_color=NA,show_colnames=TRUE,
  fontsize=9,fontsize_row=7,fontsize_col=6,angle_col=90,treeheight_row=40,
  color=pal,breaks=seq(-limit,limit,length.out=101),
  main=paste0('Siletti | ',ct,' | 162 Siletti genes incl. DRD2\n',ncol(z),' region-cell-type combinations; gene Z across regions within this cell type'),silent=TRUE)
 plots[[ct]]<-p
 write.table(data.frame(gene=rownames(z)[p$tree_row$order]),file.path(src,paste0(slug(ct),'_gene_order.tsv')),sep='\t',quote=FALSE,row.names=FALSE)
 write.table(data.frame(anatomical_region=colnames(z)[p$tree_col$order]),file.path(src,paste0(slug(ct),'_region_order.tsv')),sep='\t',quote=FALSE,row.names=FALSE)
}
draw <- function(p){grid.newpage();pushViewport(viewport(y=.53,height=.93));grid.draw(p$gtable);popViewport();grid.text('All official raw-matrix neurons = Neuron; dissections pooled within official anatomical divisions.\nRaw counts and library totals pooled within donor before CPM and log2(1+CPM); equal donor mean.\nWithin-gene Z across regions of each cell type; Euclidean / average clustering. Whole-brain neurons and Bergmann glia included; eligibility assessed after final region pooling.',x=.03,y=.018,just=c('left','bottom'),gp=gpar(fontsize=9))}
for(ct in types){stem<-file.path(out,paste0('siletti_',slug(ct),'_merged_regions_within_celltype_z'));cairo_pdf(paste0(stem,'.pdf'),width=17,height=22);draw(plots[[ct]]);dev.off();png(paste0(stem,'.png'),width=17,height=22,units='in',res=170,type='cairo');draw(plots[[ct]]);dev.off()}
cairo_pdf(file.path(out,'siletti_merged_regions_within_celltype_z_pages.pdf'),width=17,height=22);for(p in plots)draw(p);dev.off()
combined <- function(){grid.newpage();grid.text('Siletti | Merged neurons and anatomical regions | 162 pleiotropic genes',y=.985,gp=gpar(fontsize=22,fontface='bold'));pushViewport(viewport(y=.51,height=.92,layout=grid.layout(1,4)));for(i in seq_along(types)){pushViewport(viewport(layout.pos.row=1,layout.pos.col=i));grid.draw(plots[[i]]$gtable);popViewport()};popViewport();grid.text('Raw-count pooling within donor; equal-donor mean log2(1+CPM). Within-gene, within-cell-type Z across anatomical regions. Shared color scale; independent Euclidean / average row and column clustering.',x=.02,y=.02,just='left',gp=gpar(fontsize=11))}
cairo_pdf(file.path(out,'siletti_merged_regions_within_celltype_z_combined.pdf'),width=52,height=22);combined();dev.off();png(file.path(out,'siletti_merged_regions_within_celltype_z_combined.png'),width=52,height=22,units='in',res=150,type='cairo');combined();dev.off()
# Provenance stays with the local tables.
writeLines(c('PASS: 162 genes including DRD2 in every panel.',paste('Shared Z color limit:',limit),'PDF heatmap cells and text are vector.','Reference style: original pheatmap palette, two annotation bars, anatomical colors, 17x22 inch pages; independent average/Euclidean row and column clustering.'),file.path(src,'plot_validation.txt'))
cat('PASS:',out,'\n')
