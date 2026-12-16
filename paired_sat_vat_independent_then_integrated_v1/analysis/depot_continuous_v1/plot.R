library(grid)
library(svglite)
d=read.csv("association.csv")
keys=c("ADAPTIVE_THERMOGENESIS","OXIDATIVE_PHOSPHORYLATION","INSULIN_RECEPTOR_SIGNALING_PATHWAY","FATTY_ACID_METABOLISM","FATTY_ACID_BIOSYNTHETIC_PROCESS","LIPID_CATABOLIC_PROCESS","ADIPOGENESIS","FAT_CELL_DIFFERENTIATION","EXTRACELLULAR_MATRIX_ORGANIZATION","INTEGRIN_CELL_SURFACE_INTERACTIONS","LAMININ_INTERACTIONS","NCAM1_INTERACTIONS","CELL_CELL_ADHESION","NEURON_CELL_CELL_ADHESION","REGULATION_OF_AXON_GUIDANCE","INFLAMMATORY_RESPONSE","TNFA_SIGNALING_VIA_NFKB","HYPOXIA","P53_PATHWAY")
labels=c("Adaptive thermogenesis","Oxidative phosphorylation","Insulin receptor signalling","Fatty acid metabolism","Fatty acid synthesis","Lipid catabolism","Adipogenesis","Fat cell differentiation","ECM organization","Integrin interactions","Laminin interactions","NCAM1 interactions","Cell-cell adhesion","Neuronal cell-cell adhesion","Regulation of axon guidance","Inflammatory response","TNF-alpha via NF-kB","Hypoxia","p53 pathway")
d$key=sub("^[A-Z]+_","",d$term)
stopifnot(setequal(keys,d$key))
ink="#182538"
txt=function(s,x,y,size=12,b=FALSE,j="centre",col=ink)grid.text(s,x,y,just=c(j,"centre"),default.units="native",gp=gpar(fontfamily="Arial",fontface=if(b)2 else 1,fontsize=size,col=col))
boxx=function(x,y,w,h,col)grid.rect(x,y,w,h,default.units="native",gp=gpar(col=NA,fill=col))
ramp=colorRamp(c("#185487","#77B0D6","#F8F9F9","#EEAA90","#B33239"))
colors=function(k)rgb(ramp((k/.30+1)/2),maxColorValue=255)
draw=function(dep){
 grid.newpage();pushViewport(viewport(xscale=c(0,830),yscale=c(643,0)))
 txt(paste(dep," |  Marker programs and pathway scores"),16,19,16,TRUE,"left")
 yy=112+24*(0:18)+6*((1:19>3)+(1:19>8)+(1:19>11)+(1:19>15))
 txt(labels,205,yy,11.8,FALSE,"right")
 for(i in 1:3){
  pr=c("NTN1/PIEZO2","NRCAM/TBX15","SAA1/SCD")[i]
  a=d[d$program==pr&d$depot==dep,];a=a[match(keys,a$key),]
  xx=246+204*(i-1)+c(0,64,128)
  txt(paste(pr,if(i==1)"ASC" else "adipocyte"),xx[2],47,12.5,TRUE)
  txt(c("Cohort 1","Cohort 2","Joint"),xx,71,10.8,TRUE)
  for(k in 1:3){
   suf=c("C1","C2","Joint")[k]
   n=unique(a[[paste0("n_",suf)]])
   stopifnot(length(n)==1)
   txt(paste0("n = ",n),xx[k],88,10)
   v=a[[paste0("median_",suf)]]
   q=a[[paste0("q_",suf)]]
   stopifnot(all(abs(v)<=.3))
   boxx(xx[k],yy,62.8,22.8,colors(v))
   for(j in seq_along(v))txt(paste0(sprintf("%.3f",v[j]),if(q[j]<.05)"*" else ""),xx[k],yy[j],10.5,q[j]<.05,col=if(abs(v[j])>.22)"white" else ink)
  }
 }
 txt("Median partial rho",16,605,11,TRUE,"left")
 boxx(seq(145,315,length.out=201),605,1.2,9,colors(seq(-.3,.3,length.out=201)))
 txt(c("-0.30","0","0.30"),c(145,230,315),623,10)
 popViewport()
}
for(dep in c("SAT","VAT")){
 for(scale in c(1.4,5)){
 ragg::agg_png(paste0(dep,if(scale<2)"_view" else "",".png"),width=830/72,height=643/72,units="in",res=72*scale)
 draw(dep);dev.off()}
 svglite(paste0(dep,".svg"),width=830/72,height=643/72,bg="white")
 draw(dep);dev.off()
}
