source("plot.R")
delta=read.csv("difference.csv")
delta$key=sub("^[A-Z]+_","",delta$term)
ord=c(1,2,7,4,3,9,10)
gkey=c(keys[ord],"INFLAMMATORY_RESPONSE","COMPLEMENT","EPITHELIAL_MESENCHYMAL_TRANSITION","INTERFERON_ALPHA_RESPONSE","INTERFERON_GAMMA_RESPONSE","MYOGENESIS")
glabel=c(labels[ord],"Inflammatory response","Complement","Epithelial-mesenchymal transition","Interferon alpha response","Interferon gamma response","Myogenesis")
pr=c("NTN1/PIEZO2","NRCAM/TBX15","SAA1/SCD")
draw2=function(mode){
 g=mode=="Fig3g";diff=mode=="Supp7d"
 nm=if(g)glabel else labels
 x0=if(g)260 else 223
 ww=if(g)44 else if(diff)83 else 52
 W=x0+ww*(if(diff)3 else 6)+15
 H=if(g)509 else 568
 lim=if(g)3 else if(diff).20 else .30
 yy=seq(66,H-65,length.out=length(nm))
 pushViewport(viewport(xscale=c(0,W),yscale=c(H,0)))
 txt(nm,x0-9,yy,if(g)15.5 else 15,FALSE,"right")
 for(i in 1:3){
  x=x0+(i-1)*(if(diff)1 else 2)*ww+4*(i-1)
  if(g){
   b=read.csv(paste0("../fig3_depot_v1/summary/",c("Adipocyte","Stromal_ASC","Myeloid_DC")[i],"_pathways.csv"))
   b=b[match(gkey,sub("^[A-Z]+_","",b$Term)),]
   head=c("Adipocyte","Stromal/ASC","Myeloid/DC")[i]
  }else{
   head=pr[i];b=delta[delta$program==head,];b=b[match(keys,b$key),]
  }
  txt(head,x+if(diff)ww/2 else ww,14,if(diff)10.7 else if(g)13.2 else 13.5,TRUE)
  for(k in 1:(if(diff)1 else 2)){
   xx=x+(k-.5)*ww
   if(g){
    val=b[[paste0("NES_",k)]];q=b[[paste0("FDR.q.val_",k)]]
    subhead=paste0("C",k)
   }else if(diff){
    val=b$median_Joint;q=b$q_global_Joint
    subhead=paste0("n = ",unique(b$n_Joint))
   }else{
    subhead=c("SAT","VAT")[k]
    z=d[d$program==head & d$depot==subhead,];z=z[match(keys,z$key),]
    val=z$median_Joint;q=z$q_Joint
   }
   stopifnot(length(q)==length(nm),all(is.finite(val)),max(abs(val))<=lim)
   txt(subhead,xx,36,14,TRUE)
   boxx(xx,yy,ww-1.5,diff(yy)[1]-1.5,colors(val*.30/lim))
   for(j in seq_along(yy)){
    mark=if(q[j]<.05)"*" else ""
    if(!g&&!diff&&k==2&&b$q_global_Joint[j]<.05)
     grid.rect(x+ww,yy[j],2*ww-1,diff(yy)[1]-1,default.units="native",gp=gpar(fill=NA,col="black",lwd=2.35))
    if(diff)mark=paste0(sprintf("%.3f",val[j]),mark)
    if(nchar(mark)>0)txt(mark,xx,yy[j]+if(mark=="*")3 else 0,if(diff)14 else 19,TRUE,col=if(abs(val[j])>.57*lim)"white" else ink)
   }
  }
 }
 y=H-32
 txt(if(g)"NES (VAT vs SAT)" else if(diff)"Median change in rho" else "Median partial rho",x0-12,y,14,TRUE,"right")
 boxx(seq(x0+10,W-25,length.out=255),y,(W-x0)/240,11,colors(seq(-.3,.3,length.out=255)))
 txt(c(paste0("-",lim),"0",lim),seq(x0+10,W-25,length.out=3),y+19,13)
 popViewport()
}
for(mode in c("Fig3g","Fig3h","Supp7d")){
 W=switch(mode,Fig3g=539,Fig3h=550,Supp7d=487);H=if(mode=="Fig3g")509 else 568
 for(s in c(1,5)){
 ragg::agg_png(paste0(mode,if(s==1)"_view" else "",".png"),width=W/72,height=H/72,units="in",res=72*s)
 grid.newpage();draw2(mode);dev.off()}
 svglite(paste0(mode,".svg"),width=W/72,height=H/72,bg="white")
 grid.newpage();draw2(mode);dev.off()
}
for(dep in c("SAT","VAT")){
 for(fmt in c("png","svg")){
 f=paste0("Supp7",if(dep=="SAT")"b" else "c",".",fmt)
 if(fmt=="svg")svglite(f,width=590/72,height=710/72,bg="white") else ragg::agg_png(f,width=590/72,height=710/72,units="in",res=360)
 grid.newpage();pushViewport(viewport(xscale=c(0,590),yscale=c(710,0)))
 txt(dep,10,17,19,TRUE,"left")
 yy=seq(96,645,length.out=19)
 txt(labels,222,yy,15,FALSE,"right")
 for(i in 1:3){
  x=246+(i-1)*120
  txt(pr[i],x+38,20,14,TRUE)
  a=d[d$program==pr[i]&d$depot==dep,];a=a[match(keys,a$key),]
  for(k in 1:3){
   suf=c("C1","C2","Joint")[k];xx=x+(k-1)*38
   txt(suf,xx,44,13,TRUE);txt(paste0("n=",unique(a[[paste0("n_",suf)]])),xx,64,12)
   v=a[[paste0("median_",suf)]]
   boxx(xx,yy,36.5,28.5,colors(v))
   for(j in which(a[[paste0("q_",suf)]]<.05))txt("*",xx,yy[j]+3,19,TRUE,col=if(abs(v[j])>.17)"white" else ink)
  }
 }
 txt("Median partial rho",220,677,15,TRUE,"right")
 boxx(seq(241,561,length.out=240),677,1.6,10,colors(seq(-.3,.3,length.out=240)))
 txt(c("-0.30","0","0.30"),c(241,401,561),697,13)
 popViewport();dev.off()
 }
}
