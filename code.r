################################################################################
#research project
library(showtextdb)
library(showtext)
library(stringr)
showtext_auto() #chinese
reads_barplot <- function(data,name){
  #QC barplot
  library(ggplot2)
  color_new = c( "#1597A5","#FFC24B","#FEB3AE",'#FFFFB3','#BC80BD',
                 '#B3DE69','#FDB462','#80B1D3', '#FB8072', "#FCCDEA",
                 '#8DD3C7',"#374E55CC", "#DF8F44CC", "#00A1D5CC","#B24745CC",
                 "#79AF97CC","#6A6599CC","#80796BCC",'lightgreen','red',
                 'purple','tomato3','orange3','green','hotpink3',
                 'honeydew1','grey8','tomato1','yellow','blue')
  diffsize = mean(as.numeric(as.character(data$reads)))/mean(as.numeric(as.character(data$otu)))
  dataframe = data.frame(name=rep(data$name,2),
                         reads=c(as.numeric(data$reads),as.numeric(data$otu)*diffsize),
                         group=c(rep(c("reads","otu"),each=nrow(data))))
  g <- ggplot(dataframe)+
    geom_bar(aes(factor(name,levels=unique(as.character(name))),reads,fill=group),
             position='dodge', stat='identity',width = 0.8)+
    # geom_errorbar(aes(factor(name),#group=name,
    #                   ymin=reads*0.95,ymax=reads*1.05),
    #               position = position_dodge(width = 0.8),
    #               width=0,cex=1)
    scale_fill_manual(values = color_new[1:2])+
    labs(x='sample',
         y='Reads Number')+
    theme(legend.position = 'right',
          axis.text.x = element_text(family = "serif",angle = -90, hjust = 1,size=10),
          axis.text.y = element_text(family = "serif"),
          axis.title = element_text(family = "serif"),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          legend.text = element_text(family = "serif",face = "italic"),
          #panel.border = element_rect(size=2,fill = 'transparent'),
          axis.text = element_text(color='black'))+
    scale_y_continuous(expand = c(0,0),
                       sec.axis = sec_axis(~./diffsize,
                                           name = 'OTU number'))
  ggsave(paste(name,".reads_otu.png",sep = ""), g, dpi = 300, height = 6,width = 9)
}

Alpha_diversity_index <- function(data,base=exp(1)){
  #data: sample and otu dataframe
  library(vegan)
  library(stringr)
  for(i in 1:ncol(data)){
    data[,i] = str_trim(data[,i])
  }
  data_tmp = t(apply(data,1,as.numeric))
  colnames(data_tmp) = colnames(data)
  data = t(rrarefy(t(data_tmp),min(colSums(data_tmp))))
  data = t(data)
  N0 =  rowSums(data > 0)
  est <- estimateR(data)
  obs <- est[1,]
  Chao1 = est[2,]
  ACE = est[4,]
  Shannon <- diversity(data,index='shannon',base=base)
  Simpson <- diversity(data,index='simpson')
  Pielow <- Shannon/log(obs,base)
  goods_coverage <- 1- rowSums(data==1)/rowSums(data)
  result <- data.frame(obs,Chao1,ACE,Shannon,Simpson,Pielow,goods_coverage)
  return(result)
}

rarecurve_plot <- function(data,sample,name,flag=TRUE){
  #rarecurve plot
  library(ggplot2)
  library(vegan)
  if(flag){
    ssum = apply(data,2,sum)
    ssum_min = min(ssum)
    ddd = round(t(apply(data,1,function(x)x*ssum_min/as.numeric(ssum))))
    data = t(ddd)
  }else{
    data = t(data)
  }
  raredata = rarecurve(data, step = 200,col=rainbow(12),tidy=TRUE)
  raredata$newcolor = sample$group[match(raredata$Site,sample[,1])]
  group = sample[match(raredata$Site,sample[,1]),2]
  raredata$group=group
  g <- ggplot(raredata, aes(Sample, Species,group=Site,color=group)) +
    geom_line(linewidth=0.5) +
    #   guides(color=guide_legend(override.aes=list(size=3)))+
    labs(x = 'Reads Number', y = 'Observed', color = NULL) +
    guides(col = guide_legend(nrow = 24))+
    theme(panel.grid = element_blank(), 
          legend.key.size = unit(0.2, 'cm'), #change legend key size
          legend.key.height = unit(0.2, 'cm'), #change legend key height
          legend.key.width = unit(0.2, 'cm'),
          legend.direction = "horizontal",
          
          #legend.position = "none",
          #legend.key.size = unit(2, 'mm'),
          #legend.title = element_text(size=3),
          #legend.text = element_text(size=3),
          #legend.position = "bottom",
          #legend.title = element_blank(),
          #legend.box = "horizontal",
          legend.text = element_text(colour="black", size=40),
          text = element_text(family = "serif",size=40),
          panel.background = element_rect(fill = 'transparent', color = 'black'), 
          legend.key = element_blank())  #element_rect(fill = 'transparent')
  #  scale_fill_manual(values=colorRampPalette(colors = c("blue","black","red"))(150))
  #   geom_vline(xintercept = min(rowSums(reads)),linetype = 2) +
  #   scale_size(guide=FALSE)+
  #   scale_x_continuous(breaks = seq(0, 30000, 5000), labels = as.character(seq(0, 30000, 5000)))
  ggsave(paste(name,"rarecurve.png",sep = "_"), g, dpi = 300, height = 6,width = 9)
}

rankabundance_plot <- function(data,sample,name){
  #rank abundance
  ranklist = abundance = group = c()
  library(ggplot2)
  library(stringr)
  color_new = c("#374E55CC", "#DF8F44CC", "#00A1D5CC","#B24745CC","#79AF97CC",
                "#6A6599CC","#80796BCC","#00A087FF", "#4DBBD5AA", '#BC80BD','#80796BCC')
  for(i in 1:ncol(data0)){
    tmp_reads = as.numeric(as.character(data0[,i]))
    tmp_reads = tmp_reads[tmp_reads>0]
    ranklist = c(ranklist,1:length(tmp_reads))
    abundance = c(abundance,sort(tmp_reads,decreasing = TRUE))
    group = c(group,rep(str_trim(as.character(sample[i,2])),length(tmp_reads)))
  }
  rank_data = data.frame(abundance,rank=ranklist,group)
  #  windowsFonts(Times_New_Roman=windowsFont("Times New Roman"))
  g <- ggplot(rank_data,aes(rank,abundance,color=group))+ #
    geom_line()+
    scale_colour_manual(values=color_new[1:length(unique(group))])+
    labs(x="Reads rank",y="Abundance",title = "Rank abundance",color=NULL)+
    theme(panel.grid = element_blank(),
          legend.position = "none",
          text = element_text(family = "serif",size=20),
          axis.title.y = element_text(family = "serif",size=20,margin = margin(0,0.01,0,0,'cm')),
          axis.text.x = element_text(family = "serif",size=20,color = "black"),
          axis.text.y = element_text(family = "serif",size=20,color = "black"),
          axis.title.x = element_text(family = "serif",size=20,margin = margin(0.01,0,0,0,'cm')),
          plot.title=element_text(hjust=0.5,color="black"),
          panel.background = element_rect(fill = "transparent",
                                          color = "black",linewidth = 1.5),
          legend.key = element_rect(fill="transparent"))
  #    scale_y_continuous(breaks = 0:-3,labels=c('100','10','1','0.1'),limits = c(-3,0))+
  #    scale_x_continuous(breaks = seq(0,15,3))
  ggsave(paste(name,"_rankabundance",".png",sep = ""), g, dpi = 300, height = 6,width = 9)
}

venn_plot <- function(data,sample,name){
  library(VennDiagram)
  #Sys.setlocale(category = "LC_ALL", locale = "en_US.UTF-8")
  #windowsFonts(myfont = windowsFont("simsunb"))
  #if (!require(showtext)) install.packages("showtext") 
  color_new = c("#374E55CC", "#DF8F44CC", "#00A1D5CC","#B24745CC","#79AF97CC",
                "#6A6599CC","#80796BCC","#00A087FF", "#4DBBD5AA", '#BC80BD','#80796BCC')
  groupname = unique(sample[,2])
  venndata = list()
  for(i in 1:length(groupname)){
    sid = as.character(sample[sample[,2]==groupname[i],1])
    sdata = data0[,sid,drop=FALSE]
    snum = apply(sdata,1,function(x)return(sum(x,na.rm = TRUE)))
    sdata = sdata[snum!=0,]
    venndata[[i]] = as.character(rownames(sdata))
  }
  names(venndata) = groupname
  #font_add("myfont", "C:/Windows/Fonts/simsunb.ttf") 
  #showtext_auto() 
  # set1 <- c("集合一", "集合二", "集合三")  
  # set2 <- c("集合二", "集合三", "集合四")  
  # x = list(set1, set2)
  # names(x) = c("合一","合")
  # # 绘制韦恩图  
  # venn.diagram(x, category.names = c("集合1", "集合2"), fill = c("#FF0000", "#00FF00"), output = TRUE, filename = "venn_diagram_with_chinese.png")
  
  png(filename = paste0(name,"_venndiagram.png"),width = 1500,height = 1000,res=150)
  p <- venn.diagram(
    x = venndata,
    category.names = groupname,#c("a","b","c"),#
    filename = NULL,
    #    output=TRUE,
    #    imagetype="png" ,  # 类型（tiff png svg）
    #height = 1000 ,   # 高度
    #width = 1000 ,   # 宽度
    resolution = 400,  # 分辨率
    compression = "lzw",  # 压缩算法
    # 圈
    lwd = 5,  # 圈线条粗细 1 2 3 4 5
    lty = 1,  # 线条类型, 1 实线, 2 虚线, blank 无线条
    fill = color_new[1:length(groupname)],  # 填充色
    #  col = c("red", 'green', 'blue'),  # 线条色
    # 数字 number
    cex = 1.5,  # 数字大小
    #  fontface = "bold",  # 加粗
    fontfamily = "serif",  # 字体family = "myfont"
    # 标签 category
    cat.cex = 1.5,# 字体大小
    cat.col = "black", #c("red", 'green', 'blue'),  # 字体色
    #  cat.fontface = "bold",  # 加粗
    cat.default.pos = "outer",  # 位置, outer 内 text 外
    cat.pos = rep(0, length(groupname)),  # 位置，用圆的度数
    cat.dist = rep(0.04,length(groupname)),  # 位置，离圆的距离
    cat.fontfamily = "myfont"  # 字体
    #  rotation = 1  # 1 2 3 旋转确定大打头数据集
  )
  grid.draw(p)
  dev.off()
}

heatmap_plot <- function(data,sample,description=NULL,num=50,name){
  library(ComplexHeatmap)
  library(ggplotify)
  color_new = c( "#1597A5","#FFC24B","#FEB3AE",'#FFFFB3','#BC80BD',
                 '#B3DE69','#FDB462','#80B1D3', '#FB8072', "#FCCDEA",
                 '#8DD3C7',"#374E55CC", "#DF8F44CC", "#00A1D5CC","#B24745CC",
                 "#79AF97CC","#6A6599CC","#80796BCC",'lightgreen','red',
                 'purple','tomato3','orange3','green','hotpink3',
                 'honeydew1','grey8','tomato1','yellow','blue')
  rnum = apply(data,1,sum)
  dmatrix = data[order(rnum,decreasing = TRUE),]
  if(nrow(dmatrix)<num){
    num = nrow(dmatrix)
  }
  dmatrix = dmatrix[1:num,]
  sample = sample[match(colnames(dmatrix),as.character(sample[,1])),]
  sample = sample[order(as.character(sample[,2])),]
  dmatrix = dmatrix[,as.character(sample[,1])]
  if(!is.null(description)){
    dname = as.character(description[rownames(dmatrix),2])
    if(sum(duplicated(dname))>0){
      dmatrix = dmatrix[!duplicated(dname),]
      dname = dname[!duplicated(dname)]
      rownames(dmatrix) = dname
    }
  }
  colnum = length(unique(sample[,2]))
  annotation_col = data.frame(Group = sample[,2])
  rownames(annotation_col) = as.character(sample[,1])
  anno_colors = list(group=color_new[1:colnum])
  #  annotation_row = data.frame(GeneClass = factor(rep(c("Path1", "Path2", "Path3"), c(10, 4, 6))))
  #  rownames(annotation_row) = paste("Gene", 1:20, sep = "")
  #  ann_colors = list( Time = c("white", "firebrick"), CellType = c(CT1 = "#1B9E77", CT2 = "#D95F02"),   
  #                     GeneClass = c(Path1 = "#7570B3", Path2 = "#E7298A", Path3 = "#66A61E"))
  #  pheatmap(test,     annotation_col = annotation_col,     annotation_row = annotation_row,     annotation_colors = ann_colors)
  #  png(filename = paste0(name,"_heatmap.png"),width = 1500,height = 1000,res=150)
  g <- ComplexHeatmap::pheatmap(dmatrix, cluster_rows = FALSE,cluster_cols =FALSE,scale = "column",
                                row_names_side="right",angle_col = "90",heatmap_legend_param = list(size=20),
                                fontsize = 25,#fontsize_number=20,#cellwidth = 30,left=5,
                                #fontsize_row = 25,  fontsize_col = 18, treeheight_row = 100,
                                number_color = "white",legend_labels = NA,name="value",
                                fontfamily= "serif", #legend_param = list(title = NULL),
                                annotation_col = annotation_col,annotation_colors =anno_colors,
                                col = colorRampPalette(colors = c("blue","white","red"))(25))
  p <- as.ggplot(g)
  ggsave(paste0(name,"_heatmap.png",sep = ""), p, dpi = 300, height = 6,width = 12)
  # dev.off()
}

corr_plot <- function(data,name){
  library(corrplot)
  library(ggplot2)
  result = cor(data)
  result = round(result,2)
  png(filename = paste0(name,"_corrplot.png"),width = 2500,height = 2000,res=150)
  corrplot(result,method = "ellipse", order = 'AOE',tl.cex=1, diag = FALSE)
  dev.off()
}

abundance_plot <- function(data,sample,num=10,name){
  library(ggplot2)
  library(stringr)
  color_new = c( "#1597A5","#FFC24B","#FEB3AE",'#FFFFB3','#BC80BD',
                 '#B3DE69','#FEB4F1','#80B1D3', '#FB8072', "#80796BCC",
                 '#8DD3C7',"#374E55CC", "#DF8F44CC", "#00A1D5CC","#B24745CC",
                 "#79AF97CC","#6A6599CC","#FCCDEA",'lightgreen','red',
                 'purple','tomato3','orange3','green','hotpink3',
                 'honeydew1','grey8','tomato1','yellow','blue')
  rnum = apply(data,1,sum)
  dmatrix = data[order(rnum,decreasing = TRUE),]
  if(nrow(dmatrix)<num){
    num = nrow(dmatrix)
  }else{
    other = apply(dmatrix[(num+1):nrow(dmatrix),],2,function(x){return(sum(x,na.rm = TRUE))})
    dmatrix = rbind(dmatrix[1:num,],as.numeric(other))
    rownames(dmatrix)[nrow(dmatrix)] = "Others"
  }
  idlist = group = taxonomy = reads = c()
  for(i in 1:nrow(dmatrix)){
    idlist = c(idlist,colnames(dmatrix))
    group = c(group,as.character(sample[,2]))
    taxonomy = c(taxonomy,rep(rownames(dmatrix)[i],ncol(dmatrix)))
    reads = c(reads,as.numeric(as.character(dmatrix[i,])))
  }
  
  dataframe = data.frame(idlist,reads,taxonomy,group)
  g<- ggplot(dataframe, aes(idlist, weight = reads, fill = taxonomy)) +
    geom_bar(width = 0.5, position = 'fill') +
    theme_classic()+
    labs( y = 'Relative abundance (%)',x="") + 
    scale_fill_manual(values=color_new[1:nrow(dmatrix)])+
    scale_y_continuous(expand = c(0,0),breaks = seq(0,1,by=0.25),labels = seq(0,100,by=25)) +
    theme(text = element_text(size=30),
          axis.text.x = element_text(family = "serif",angle = -90, hjust = 1),
          axis.text.y = element_text(family = "serif"),
          axis.title = element_text(family = "serif"),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          legend.text = element_text(family = "serif",face = "italic"),
          plot.title=element_text(family = "serif",hjust=0.5,color="black"),
          axis.line = element_line(color="black",linewidth =1))+facet_grid(.~group,scales = "free")
  ggsave(paste(name,"_abundance.png",sep = ""), g, dpi = 300, height = 6,width = 9)
  
}

Alpha_plot <- function(data,sample,name){
  #rain plot
  #data: chao1 value and sample type class;
  #name: output plot name
  library(ggplot2)
  library(gghalves)
  library(stringr)
  windowsFonts(A=windowsFont("Times New Roman"),
               B=windowsFont("Arial"))
  color_new = c("#8491B4FF", "#00A087FF", "#4DBBD5FF", '#BC80BD', '#FCCDE5',
                '#B3DE69','#FDB462','#80B1D3', '#FB8072', '#FFFFB3',
                '#8DD3C7',"#374E55CC", "#DF8F44CC", "#00A1D5CC","#B24745CC",
                "#79AF97CC","#6A6599CC","#80796BCC",'lightgreen','red',
                'purple','tomato3','orange3','green','hotpink3',
                'honeydew1','grey8','tomato1','yellow','blue')
  tdata = data[,c("Chao1","Shannon","Simpson")]
  group = str_trim(as.character(sample[,2]))
  for(i in 1:3){
    tmpdata = tdata[,i]
    tindex = which(!is.na(tmpdata))
    tmpdata = tmpdata[tindex]
    tmpgroup = group[tindex]
    dataframe = data.frame(tmpdata,tmpgroup)
    num = length(unique(tmpgroup))
    colnames(dataframe) = c(colnames(tdata)[i],"Group")
    if(num==2){
      pvalue = wilcox.test(dataframe[,1]~dataframe[,2],data=dataframe)$p.value
    }else{
      pvalue = kruskal.test(dataframe[,1]~dataframe[,2],data=dataframe)$p.value
    }
    pvalue = round(pvalue,3)
    p <- ggplot(dataframe,aes(x= Group, y = dataframe[,1],fill=Group,color=Group))+
      #scale_fill_manual(values = color_new[1:num])+
      scale_colour_manual(values = color_new[1:num])+
      geom_half_violin(position=position_nudge(x=0.1,y=0), #小提琴图
                       side='R',adjust=1.2,trim=F,color=NA,alpha=0.5) +
      geom_half_point(position=position_nudge(x=-0.35,y=0),size =3, #添加散点图
                      shape =19,range_scale = 0.5,alpha=0.5)+
      geom_boxplot(outlier.shape = NA, #隐藏离群点； #添加箱线图
                   width =0.1,alpha=0.5)+
      coord_flip()+
      ggtitle(paste0(colnames(tdata)[i],"(pvalue=",pvalue,")"))+
      theme_bw()+theme(panel.grid=element_blank())+
      theme(#text = element_text(size=150),
            axis.ticks.length=unit(-0.25, "cm"), 
            axis.title.y = element_blank(),
            axis.title.x = element_blank(),
            legend.position = "NULL",
            plot.title = element_text(hjust = 0.5),
            axis.text.x = element_text(margin=unit(c(0.5,0.5,0.5,0.5), "cm")), 
            axis.text.y = element_text(margin=unit(c(0.5,0.5,0.5,0.5), "cm")) )+
      theme(text=element_text(family="A",size=50))
    ggsave(paste0(name,"_",colnames(tdata)[i],".png"), p, dpi = 300, height = 6,width = 9)
  }
}

Beta_analysis <- function(data,sample,name){
  #plot pcoa
  #data: sample and otu dataframe
  #sample: sample list and groups, the first column is sample list, and 2-n is group
  #name: output name prefix
  library(vegan)
  library(ggplot2)
  library(ggprism)
  data = t(data)
  distance = vegdist(data,method="bray")
  pcoa = cmdscale(distance,k=2,eig=TRUE)
  pc12 <- pcoa$points[,1:2]
  pc <- round(pcoa$eig/sum(pcoa$eig)*100,digits=2)
  pc12 <- as.data.frame(pc12)
  pc12$samples <- row.names(pc12)
  colnames(sample) <- c("samples","group")
  df <- merge(pc12,sample,by="samples")
  color_new = c( "#1597A5","#FFC24B","#FEB3AE",'#BC80BD','#FFFFB3',
                '#B3DE69','#FDB462','#80B1D3', '#FB8072', "#FCCDE",
                '#8DD3C7',"#374E55CC", "#DF8F44CC", "#00A1D5CC","#B24745CC",
                "#79AF97CC","#6A6599CC","#80796BCC",'lightgreen','red',
                'purple','tomato3','orange3','green','hotpink3',
                'honeydew1','grey8','tomato1','yellow','blue')
  num = length(unique(sort(sample[,2])))
  p<-ggplot(data=df,aes(x=V1,y=V2,color=group,shape=group))+
    theme_bw()+
    geom_point(size=1.8)+
    stat_ellipse(aes(fill=group),geom="polygon",level=0.95,alpha=0.1,show.legend=TRUE)+
    theme(panel.grid = element_blank())+
    geom_vline(xintercept = 0,lty="dashed")+
    geom_hline(yintercept = 0,lty="dashed")+
    #geom_text(aes(label=samples, y=V2+0.03,x=V1+0.03,  vjust=0),size=3.5)+
    #guides(color=guide_legend(title=NULL))+
    labs(x=paste0("PC1 ",pc[1],"%"),
         y=paste0("PC2 ",pc[2],"%"))+
    scale_color_manual(values = color_new[1:num]) +
    scale_fill_manual(values = color_new[1:num])+
    theme(text = element_text(size=25),
          axis.title.x=element_text(size=25),
          axis.title.y=element_text(size=25,angle=90),
          axis.text.y=element_text(size=25),
          axis.text.x=element_text(size=25),
          panel.grid=element_blank())
  ggsave(paste(name,".PCoA.png",sep = ""), p, dpi = 300, height = 6,width = 9)
  df_anosim <- anosim(distance,df$group,permutations = 999)
  #df_anosim <- anosim(t(data),df$group,permutations = 999)
  df1<-data.frame(x=df_anosim$class.vec,y=df_anosim$dis.rank)
  g <- ggplot(df1,aes(x=x,y=y))+
    stat_boxplot(geom = "errorbar", width=0.1,size=0.8)+#添加误差线,注意位置，放到最后则这条先不会被箱体覆盖
    geom_boxplot(aes(fill=x), outlier.colour="white",size=0.5)+
    theme(text = element_text(size=25),
          panel.background =element_blank(), 
          axis.line=element_line(),
          legend.position="none")+
    scale_fill_manual(values=color_new[1:(num+1)])+ #指定颜色
    ggtitle("Bray-Curtis Anosim")+
    # theme_prism(palette = "candy_bright",
    #             base_fontface = "plain",
    #             base_family = "serif", 
    #             base_size = 14,  
    #             base_line_size = 0.8, 
    #             axis_text_angle = 45)+
    theme(legend.position = 'none')+
    labs(x = paste("R=",round(df_anosim$statistic,2),", ","p=", round(df_anosim$signif,2)),
         y = "Rank of Distance (Bray_Curtis)")
  ggsave(paste(name,".Anosim.png",sep = ""), g, dpi = 300, height = 6,width = 9)
  anosim_res = c(round(df_anosim$statistic,2),round(df_anosim$signif,2))
  MRPP <- mrpp(distance,df$group,permutations = 999)
  MRPP_res = c(round(MRPP$A,2),round(MRPP$Pvalue,2))
  Adonis <- adonis2(distance~group,data=df,distance = "bray",permutations = 999)
  Adonis_res = c(round(Adonis$R2[1],2),round(Adonis$`Pr(>F)`[1],2))
  result = data.frame(Anosim=anosim_res,MRPP=MRPP_res,Adonis=Adonis_res)
  rownames(result) = c("statistic",'pvalue')
  write.csv(result,file=paste(name,".beta.csv",sep=""),quote = FALSE)
}

LEfSe_analysis <- function(dataV,sampleV,taxonomy1,name){
  #plot LDA
  #data: sample and otu dataframe
  #sample: sample list and groups, the first column is sample list, and 2-n is group
  #name: output name prefix
  library(tidyverse)
  library(magrittr)
  library(ggplot2)
  library(microbiomeMarker)
  library(phyloseq)
  dataV %<>% as.matrix() 
  colnames(sampleV)[2] = "Group"
  sampleV %<>% as.data.frame()
  taxonomy1 %<>% as.matrix()
  color_new = c( "#1597A5","#FFC24B","#FEB3AE",'#FFFFB3','#BC80BD',
                 '#B3DE69','#FDB462','#80B1D3', '#FB8072', "#FCCDE",
                 '#8DD3C7',"#374E55CC", "#DF8F44CC", "#00A1D5CC","#B24745CC",
                 "#79AF97CC","#6A6599CC","#80796BCC",'lightgreen','red',
                 'purple','tomato3','orange3','green','hotpink3',
                 'honeydew1','grey8','tomato1','yellow','blue')
  num = length(unique(sort(sampleV[,2])))
  physeq <- phyloseq(
    otu_table(dataV,taxa_are_rows=TRUE), tax_table(taxonomy1), sample_data(sampleV)
  )
  set.seed(42)
  phydata <- normalize(physeq, method = "rarefy")
  # data <- phyloseq::subset_taxa(
  #   data,Kingdom %in% c("d__Bacteria")
  # )
  adj <- tax_table(phydata) %>% apply(.,2,function(x) length(unique(x))) %>% sum
  lefse <- run_lefse(
    phydata,  
    norm = "CPM",
    group = "Group",
    multigrp_strat = FALSE,
    wilcoxon_cutoff = 0.05, # 筛选阈值根据自己数据设置。
    kw_cutoff = 0.05, # 筛选阈值根据自己数据设置,此处进行bonferroni校正。
    bootstrap_n = 30, # LDA的bootstrap迭代次数。
    lda_cutoff = 2 # 筛选阈值根据自己数据设置。
  ) # 此函数没有提供差异检验p值校正参数，可以自己校正。
  lefse %>% marker_table() -> res.diff
  write.table(data.frame(res.diff),file=paste(name,'_LeFSe.txt',sep = ""),sep = "\t",quote = FALSE)
  
  if(length(res.diff)>0){
    #    args(plot_ef_dot)
    #png(paste0(name,"_dot.png"),width = 1500,height = 800,res = 150)
    g <- plot_ef_dot(lefse,max_label_len = max(str_length(res.diff$feature)))+
      theme(text = element_text(family = "serif",color="black",size=25))+
      scale_color_manual(values = 1:num)
    ggsave(paste0(name,"_dot.png"), g, dpi = 300, height = 6,width = 9)
    #dev.off()
    table_new = lefse@marker_table
    table_new$ef_lda[table_new$enrich_group==unique(sort(sampleV[,2]))[2]] = -table_new$ef_lda[table_new$enrich_group==unique(sort(sampleV[,2]))[2]]
    lefse@marker_table <- table_new
    g <- plot_ef_bar(lefse,max_label_len = max(str_length(res.diff$feature)))+
      theme(text = element_text(family = "serif",color="black",size=25))+
      scale_color_manual(values = 1:num)
    ggsave(paste0(name,"_bar.png"), g, dpi = 300, height = 6,width = 9)
  }
}

all_elements_same <- function(x) {
  all(x == x[1])
}


abundance_tree <- function(data,sample,name){
  #data: sample and otu dataframe;
  #sample: sample list and groups, the first column is sample list, and 2-n is group
  #name: output name prefix
  library(ggplot2)
  library(ggtree)
  #  library(ggdendro)
  #  library(tidyverse)
  library(stringr)
  library(ggbiplot)
  #tree
  dis_bray <- vegan::vegdist(t(data), method = 'bray')
  tree <- hclust(dis_bray, method = 'average')
  tree <- ape::as.phylo(tree)
  gindex = grep('[Gg]roup',colnames(sample))
  for(i in gindex){
    group <- split(sample[,1], sample[,i])
    if(nrow(data)<=13){
      p <- ggtree(groupOTU(tree, group), aes(color = group), size = 1) + 
        geom_tippoint(size = 2, show.legend = FALSE) +  #添加节点
        geom_tiplab(hjust = -0.1, show.legend = FALSE,size=1.5,color='black',align=TRUE,offset=0) +  #添加名称
        theme_tree2() +  
        xlim_tree(0.30)
    }else{
      p <- ggtree(groupOTU(tree, group), aes(color = group), size = 1) + 
        geom_tippoint(size = 2, show.legend = FALSE) +  #添加节点
        geom_tiplab(hjust = 0.5, show.legend = FALSE,size=5.5,color='black',align=TRUE,offset=0) +  #添加名称
        theme_tree2() +  
        xlim_tree(0.20)
    }
    #在聚类树的右侧添加分类群丰度的堆叠柱形图
    if(nrow(data)>15){
      lcount = apply(data,1,function(x)return(sum(x,na.rm = TRUE)))
      data = data[order(lcount,decreasing = TRUE),]
      other = apply(data[16:nrow(data),],2,function(x)return(sum(x,na.rm = TRUE)))
      taxo = rbind(data[1:15,],as.numeric(other))
      rownames(taxo)[16] = "others"
    }else{
      taxo = data
    }
    taxo1 = apply(taxo,2,function(x)return(x/sum(x,na.rm = TRUE)))
    taxo = data.frame(taxo1)
    taxo = data.frame(taxo)
    colnames(taxo) = colnames(taxo1)
    taxo$taxonomy <- factor(rownames(taxo), levels = rev(rownames(taxo)))
    taxo <- reshape2::melt(taxo, id = 'taxonomy')
    taxo <- taxo[c(2, 3, 1)]
    col_new = c('gray', '#CCEBC5', '#BC80BD', '#FCCDE5', '#B3DE69',
                '#FDB462','#80B1D3', '#FB8072', '#BEBADA', '#FFFFB3',
                '#8DD3C7',"#374E55CC", "#DF8F44CC", "#00A1D5CC","#B24745CC",
                "#79AF97CC","#6A6599CC","#80796BCC",'lightgreen','red',
                'purple','tomato3','orange3','green','hotpink3',
                'honeydew1','grey8','tomato1','yellow','blue')
    p2 <- p + 
      geom_facet(panel = 'Relative abundance (%)', data = taxo, geom = geom_bar, 
                 mapping = aes(x = 100 * value, fill = taxonomy), color = 'gray30', 
                 orientation = 'y', width = 0.8, stat = 'identity')+   #绘制分类群丰度堆叠图
      theme(text = element_text(size=40))+
      scale_fill_manual(values = col_new[1:nrow(data)])+
      guides(col=guide_legend())
    #facet_widths(p2, widths = c(1, 2))  
    ggsave(paste(name,"_",colnames(sample)[i],".png",sep = ""), p2, dpi = 300, height = 6,width = 9)
  }
}

a=aggregate(.~taxonomy[,7],data0,function(x){return(sum(x,na.rm = TRUE))}) #7
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
data00 = a[,!duplicated(colnames(a))]
abundance_tree(data00,sample0,name="results_file/07_abundance/sample_species") #data must have rownames
a=aggregate(.~taxonomy[,6],data0,function(x){return(sum(x,na.rm = TRUE))}) #7
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
data00 = a[,!duplicated(colnames(a))]
abundance_tree(data00,sample0,name="results_file/07_abundance/sample_genus") #data must have rownames
a=aggregate(.~taxonomy[,5],data0,function(x){return(sum(x,na.rm = TRUE))}) #7
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
data00 = a[,!duplicated(colnames(a))]
abundance_tree(data00,sample0,name="results_file/07_abundance/sample_family") #data must have rownames


library(xlsx)
file1 = read.delim("20230713_combine_result.txt",header=TRUE,quote = "",check.names=FALSE)
file2 = read.delim("20230725_combine_result.txt",header=TRUE,quote = "",check.names=FALSE)
file3 = read.delim("20230808_combine_result.txt",header=TRUE,quote = "",check.names=FALSE)
file4 = read.delim("20230901_combine_result.txt",header=TRUE,quote = "",check.names=FALSE)
file5 = read.delim("20230928_combine_result.txt",header=TRUE,quote = "",check.names=FALSE)
file6 = read.delim("20231129_combine_result.txt",header=TRUE,quote = "",check.names=FALSE)
file7 = read.delim("20231212_combine_result.txt",header=TRUE,quote = "",check.names=FALSE)
file8 = read.delim("20240305_combine_result.txt",header=TRUE,quote = "",check.names=FALSE)
file9 = read.delim("20240507_combine_result.txt",header=TRUE,quote = "",check.names=FALSE)
file10 = read.delim("20240620_combine_result.txt",header=TRUE,quote = "",check.names=FALSE)
file11 = read.delim("20240731_combine_result.txt",header=TRUE,quote = "",check.names=FALSE)
file12 = read.delim("20240905_combine_result.txt",header=TRUE,quote = "",check.names=FALSE)

mergef = merge(file1,file2,by="taxid",all = TRUE)
mergef = merge(mergef ,file3,by="taxid",all = TRUE)
mergef = merge(mergef ,file4,by="taxid",all = TRUE)
mergef = merge(mergef ,file5,by="taxid",all = TRUE)
mergef = merge(mergef ,file6,by="taxid",all = TRUE)
mergef = merge(mergef ,file7,by="taxid",all = TRUE)
mergef = merge(mergef ,file8,by="taxid",all = TRUE)
mergef = merge(mergef ,file9,by="taxid",all = TRUE)
mergef = merge(mergef ,file10,by="taxid",all = TRUE)
mergef = merge(mergef ,file11,by="taxid",all = TRUE)
mergef = merge(mergef ,file12,by="taxid",all = TRUE)

taxonomy = rbind(file1[,c("taxid","taxonomy")],
                 file2[,c("taxid","taxonomy")],
                 file3[,c("taxid","taxonomy")],
                 file4[,c("taxid","taxonomy")],
                 file5[,c("taxid","taxonomy")],
                 file6[,c("taxid","taxonomy")],
                 file7[,c("taxid","taxonomy")],
                 file8[,c("taxid","taxonomy")],
                 file9[,c("taxid","taxonomy")],
                 file10[,c("taxid","taxonomy")],
                 file11[,c("taxid","taxonomy")],
                 file12[,c("taxid","taxonomy")])
taxonomy = taxonomy[!duplicated(taxonomy$taxid),]
mergef = mergef[,!grepl("taxonomy",colnames(mergef))]

labelinfo = read.xlsx("groupinfo.xlsx",sheetIndex=1,header=TRUE,check.names=FALSE)
labelinfo = labelinfo[!is.na(labelinfo$new_ID),]
idlist = intersect(as.character(labelinfo$preID),colnames(mergef))
labelinfo = labelinfo[match(idlist,labelinfo$preID),]
mergefile = mergef[,c("taxid",idlist)]
mergefile[is.na(mergefile)] = 0
colnames(mergefile) = c("taxid",as.character(labelinfo$new_ID))
count = apply(mergefile[,-c(1)],1,function(x)return(sum(as.numeric(x))))
mergefile = mergefile[count!=0,]
taxonomy = taxonomy[match(mergefile$taxid,taxonomy$taxid),]
mergefile = data.frame(mergefile,taxonomy=as.character(taxonomy$taxonomy))
rownames(mergefile) = as.character(mergefile$taxid)
colnames(mergefile) = c("taxid",as.character(labelinfo$new_ID),"taxonomy")

taxonomy = data.frame(Kingdom=NA,Phylum=NA,Class=NA,
                      Order=NA,Family=NA,Genus=NA,Species=NA)
for(i in 1:nrow(mergefile)){
  tmptax = rep(NA,7)
  tmp = strsplit(as.character(mergefile[i,ncol(mergefile)]),";")[[1]]
  for(j in tmp){
    temp = substr(j,1,3)
    if(temp=="d__"){
      tmptax[1]=gsub("d__","",j)
    }else if(temp=="p__"){
      tmptax[2]=gsub("p__","",j)
    }else if(temp=="c__"){
      tmptax[3]=gsub("c__","",j)
    }else if(temp=="o__"){
      tmptax[4]=gsub("o__","",j)
    }else if(temp=="f__"){
      tmptax[5]=gsub("f__","",j)
    }else if(temp=="g__"){
      tmptax[6]=gsub("g__","",j)
    }else if(temp=="s__"){
      tmptax[7]=gsub("s__","",j)
    }
  }
  taxonomy = rbind(taxonomy,tmptax)
}
taxonomy = taxonomy[-1,]
rownames(taxonomy) = as.character(mergefile$taxid)
data = mergefile[,-c(1,ncol(mergefile))]
sample = labelinfo[,c("new_ID","Group2","Group1","Group")]
colnames(sample)[1] = c('Samples')
write.xlsx(sample,file="results_file/01_data/sample.xlsx",sheetName = "sample",row.names = FALSE)
write.csv(mergefile,file="results_file/01_data/data.csv",quote=FALSE)
write.table(data,file="results_file/02_reads/total_reads.txt",sep = "\t",quote=FALSE)
aaa = mergefile
rownames(aaa) = paste0("OTU",1:nrow(aaa))
write.table(aaa[,-c(1,ncol(aaa))],file="results_file/02_reads/data_otu.txt",sep = "\t",quote=FALSE)

data = mergefile[,-1]
rownames(data) = as.character(mergefile[,1])
data0 = data[,-ncol(data)]
res = Alpha_diversity_index(data0)
res[is.na(res[,3]),3] = res[is.na(res[,3]),2]
group1 = read.xlsx("groupinfo.xlsx",sheetIndex=4,header=TRUE,check.names=FALSE)
res1 = res[c(as.character(group1[,1]),as.character(group1[,2])),]
sample1 = sample[match(c(as.character(group1[,1]),as.character(group1[,2])),sample$Samples),]
sample1 = sample1[,c(1,4)]
Alpha_plot(res1,sample1,name="results_file/04_alpha_diversity/QN_HY")
group2 = read.xlsx("groupinfo.xlsx",sheetIndex=5,header=TRUE,check.names=FALSE)
idlist = c(as.character(group2[,1]),as.character(group2[,2]))
idlist = idlist[!is.na(idlist)]
res1 = res[idlist,]
sample1 = sample[match(idlist,sample$Samples),]
sample1 = sample1[,c(1,4)]
Alpha_plot(res1,sample1,name="results_file/04_alpha_diversity/QN_QY")
group3 = read.xlsx("groupinfo.xlsx",sheetIndex=6,header=TRUE,check.names=FALSE)
idlist = c(as.character(group3[,1]),as.character(group3[,2]))
idlist = idlist[!is.na(idlist)]
res1 = res[idlist,]
sample1 = sample[match(idlist,sample$Samples),]
sample1 = sample1[,c(1,4)]
Alpha_plot(res1,sample1,name="results_file/04_alpha_diversity/HN_HY")
write.csv(res,file="results_file/04_alpha_diversity/alpha.csv",quote = FALSE)


# idgroup = rep("Pre-NI",nrow(sample))
# idgroup[grep("Pre-I",sample$Samples)] = "Pre-I"
# idgroup[grep("Post-NI",sample$Samples)] = "Post-NI"
# idgroup[grep("Post-I",sample$Samples)] = "Post-I"
sample0 = data.frame(ID=sample$Samples,group=sample$Group)
rarecurve_plot(data0,sample0,"results_file/03_summary/sample")
rankabundance_plot(data0,sample0,"results_file/03_summary/sample")
venn_plot(data0,sample0,name="results_file/03_summary/sample")


#data0 = data0[,!grepl(".1",colnames(data0),fixed = TRUE)]
#sample = sample[!duplicated(sample[,1]),]
rownames(sample0) = sample0[,1]
a=aggregate(.~taxonomy[,2],data0,function(x){return(sum(x,na.rm = TRUE))}) #2,5,6
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
a = a[,!duplicated(colnames(a))]
heatmap_plot(a,sample0,num=50,name="results_file/03_summary/sample_Phylum")
corr_plot(a,"results_file/03_summary/sample_Phylum")
abundance_plot(a,sample0,num=10,name="results_file/03_summary/sample_Phylum")
a=aggregate(.~taxonomy[,5],data0,function(x){return(sum(x,na.rm = TRUE))}) #2,5,6
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
a = a[,!duplicated(colnames(a))]
heatmap_plot(a,sample0,num=50,name="results_file/03_summary/sample_Family")
corr_plot(a,"results_file/03_summary/sample_Family")
abundance_plot(a,sample0,num=10,name="results_file/03_summary/sample_Family")
a=aggregate(.~taxonomy[,6],data0,function(x){return(sum(x,na.rm = TRUE))}) #2,5,6
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
a = a[,!duplicated(colnames(a))]
heatmap_plot(a,sample0,num=50,name="results_file/03_summary/sample_Genus")
corr_plot(a,"results_file/03_summary/sample_Genus")
abundance_plot(a,sample0,num=10,name="results_file/03_summary/sample_Genus")
a=aggregate(.~taxonomy[,7],data0,function(x){return(sum(x,na.rm = TRUE))}) #7
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
a = a[,!duplicated(colnames(a))]
heatmap_plot(a,sample0,num=50,name="results_file/03_summary/sample_Species")
corr_plot(a,"results_file/03_summary/sample_Species")
abundance_plot(a,sample0,num=10,name="results_file/03_summary/sample_Species")


########################
a=aggregate(.~taxonomy[,7],data0,function(x){return(sum(x,na.rm = TRUE))}) #7
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
data00 = a[,!duplicated(colnames(a))]
Beta_analysis(data00,sample0,name="results_file/05_beta_diversity/sample")
idlist = c(as.character(group1[,1]),as.character(group1[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample0[idlist,]
data_new = data00[,idlist]
cnum = apply(data_new,1,sum)
data_new = data_new[cnum!=0,]
deseq_analysis(data_new,sample_new,name="results_file/05_beta_diversity/QN_HY")
idlist = c(as.character(group2[,1]),as.character(group2[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample0[idlist,]
data_new = data00[,idlist]
cnum = apply(data_new,1,sum)
data_new = data_new[cnum!=0,]
deseq_analysis(data_new,sample_new,name="results_file/05_beta_diversity/QN_QY")
idlist = c(as.character(group3[,1]),as.character(group3[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample0[idlist,]
data_new = data00[,idlist]
cnum = apply(data_new,1,sum)
data_new = data_new[cnum!=0,]
deseq_analysis(data_new,sample_new,name="results_file/05_beta_diversity/HN_HY")


#Genus
a=aggregate(.~taxonomy[,6],data0,function(x){return(sum(x,na.rm = TRUE))}) #7
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
data00 = a[,!duplicated(colnames(a))]
Beta_analysis(data00,sample0,name="results_file/05_beta_diversity/Genus/sample")
idlist = c(as.character(group1[,1]),as.character(group1[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample0[idlist,]
data_new = data00[,idlist]
cnum = apply(data_new,1,sum)
data_new = data_new[cnum!=0,]
deseq_analysis(data_new,sample_new,name="results_file/05_beta_diversity/Genus/QN_HY")
idlist = c(as.character(group2[,1]),as.character(group2[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample0[idlist,]
data_new = data00[,idlist]
cnum = apply(data_new,1,sum)
data_new = data_new[cnum!=0,]
deseq_analysis(data_new,sample_new,name="results_file/05_beta_diversity/Genus/QN_QY")
idlist = c(as.character(group3[,1]),as.character(group3[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample0[idlist,]
data_new = data00[,idlist]
cnum = apply(data_new,1,sum)
data_new = data_new[cnum!=0,]
deseq_analysis(data_new,sample_new,name="results_file/05_beta_diversity/Genus/HN_HY")

#Family
a=aggregate(.~taxonomy[,5],data0,function(x){return(sum(x,na.rm = TRUE))}) #7
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
data00 = a[,!duplicated(colnames(a))]
Beta_analysis(data00,sample0,name="results_file/05_beta_diversity/Family/sample")
idlist = c(as.character(group1[,1]),as.character(group1[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample0[idlist,]
data_new = data00[,idlist]
cnum = apply(data_new,1,sum)
data_new = data_new[cnum!=0,]
deseq_analysis(data_new,sample_new,name="results_file/05_beta_diversity/Family/QN_HY")
idlist = c(as.character(group2[,1]),as.character(group2[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample0[idlist,]
data_new = data00[,idlist]
cnum = apply(data_new,1,sum)
data_new = data_new[cnum!=0,]
deseq_analysis(data_new,sample_new,name="results_file/05_beta_diversity/Family/QN_QY")
idlist = c(as.character(group3[,1]),as.character(group3[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample0[idlist,]
data_new = data00[,idlist]
cnum = apply(data_new,1,sum)
data_new = data_new[cnum!=0,]
deseq_analysis(data_new,sample_new,name="results_file/05_beta_diversity/Family/HN_HY")


#####################################
a=aggregate(.~taxonomy[,7],data0,function(x){return(sum(x,na.rm = TRUE))}) #7
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
data_species = a[,!duplicated(colnames(a))]
a=aggregate(.~taxonomy[,6],data0,function(x){return(sum(x,na.rm = TRUE))}) #7
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
data_genus = a[,!duplicated(colnames(a))]
#HN_HY
idlist = c(as.character(group3[,1]),as.character(group3[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample0[idlist,]
data_new = data0[,idlist]
cnum = apply(data_new,1,sum)
data_new = data_new[cnum!=0,]
taxonomy_new = taxonomy[cnum!=0,]
diff_micr = read.xlsx("results_file/06_lefse/diff.xlsx",sheetIndex = 1,header = TRUE)
diff_micr = diff_micr[,1:6]
diff_micr_s = diff_micr[diff_micr[,2]=="s",,drop=FALSE]
diff_micr_g = diff_micr[diff_micr[,2]=="g",,drop=FALSE]

#microbime
data_micro = rbind(data_genus[diff_micr_g[,1],],
                   data_species[12,,drop=FALSE])
pvalue = round(c(diff_micr_g[,5],diff_micr_s[,5]),3)
labelinfo = read.xlsx("groupinfo.xlsx",sheetIndex=1,header=TRUE,check.names=FALSE)
labelinfo = labelinfo[,c("ID","new_ID")]
sample0$ID_old = labelinfo$ID[match(sample0$ID,labelinfo$new_ID)]
sample_bak = sample0

data_ec = read.delim("./annotation/EC_metagenome_out/pred_metagenome_unstrat_descrip.tsv",sep = "\t",header = TRUE,quote = "")
rownames(data_ec) = as.character(data_ec[,1])
descrition_ec = data_ec[,1:2]
data_ec = data_ec[,-c(1:2)]
name = intersect(sample0$ID_old,colnames(data_ec))
data_ec = data_ec[,name]
colnames(data_ec) = sample0$ID
data_ko = read.delim("./annotation/KO_metagenome_out/pred_metagenome_unstrat_descrip.tsv",sep = "\t",header = TRUE,quote = "")
rownames(data_ko) = as.character(data_ko[,1])
descrition_ko = data_ko[,1:2]
data_ko = data_ko[,-c(1:2)]
name = intersect(sample0$ID_old,colnames(data_ko))
data_ko = data_ko[,name]
colnames(data_ko) = sample0$ID
data_pathway = read.delim("./annotation/pathways_out/path_abun_unstrat_descrip.tsv",sep = "\t",header = TRUE,quote = "")
rownames(data_pathway) = as.character(data_pathway[,1])
descrition_pathway = data_pathway[,1:2]
data_pathway = data_pathway[,-c(1:2)]
name = intersect(sample0$ID_old,colnames(data_pathway))
data_pathway = data_pathway[,name]
colnames(data_pathway) = sample0$ID

grep("RuMP",descrition_pathway$description) #113
grep("pyrimidine ribonucleotides de novo biosynthesis",descrition_pathway$description) #292
grep("sucrose invertase",descrition_pathway$description) #194
grep("L-1,2",descrition_pathway$description) #236
grep("pentose phosphate pathway",descrition_pathway$description) #101 77
grep("D-fructuronate degradation",descrition_pathway$description) #259

grep("Allantoinase",descrition_ec$description) #1105
grep("Acylaminoacyl-peptidase",descrition_ec$description) #1029
grep("4-hydroxy-2-oxoglutarate",descrition_ko$description)#800
meta_data = rbind(data_pathway[c(101,113,194,236,259,292),],
                  data_ec[c(1029,1105),],data_ko[800,,drop=FALSE])
namelist = as.character(c(descrition_pathway[c(101,113,194,236,259,292),2],descrition_ec[c(1029,1105),2],descrition_ko[800,2]))
rownames(meta_data) = namelist
meta_data = meta_data[,colnames(data_micro)]


library(ComplexHeatmap)
for(i in 1:nrow(data_micro)){
  ptmp = rtmp=c()
  for(j in 1:nrow(meta_data)){
    tmp = cor.test(as.numeric(data_micro[i,idlist]),as.numeric(meta_data[j,idlist]))
    ptmp = c(ptmp,tmp$p.value)
    rtmp = c(rtmp,round(as.numeric(tmp$estimate),3))
  }
  if(i==1){
    pres = data.frame(a=ptmp)
    rres = data.frame(a=rtmp)
  }else{
    pres = cbind(pres,ptmp)
    rres = cbind(rres,rtmp)
  }
}
dmatrix = matrix(NA, nrow = 9, ncol = 6)
dmatrix[pres<=0.001] = "***"
dmatrix[pres>0.001 & pres<=0.01] = "**"
dmatrix[pres>0.01 & pres<0.05] = "*"
dmatrix[is.na(dmatrix)] = ""
dmatrix1 = rres
rownames(dmatrix1) = rownames(meta_data)
colnames(dmatrix1) = rownames(data_micro)
rownames(dmatrix1)[9] = "2-dehydro-3-deoxyphosphogluconate aldolase"
dmatrix1 = t(dmatrix1)
dmatrix = t(dmatrix)
colnames(dmatrix1) <- gsub("(.{29})", "\\1\n", colnames(dmatrix1))
png(filename = paste("HN_HY.heatmap",".png",sep = ""),width = 1500,height = 1000,res=150)
ht <- ComplexHeatmap::pheatmap(dmatrix1, cluster_rows = FALSE,cluster_cols =FALSE,scale = "none",
                         row_names_side="left",display_numbers = dmatrix,angle_col = "90",
                         #colnames = new_colnames,
                         fontsize = 15,fontsize_number=20,#cellwidth = 30,left=5,
                         fontsize_row = 25,fontface_row  = "italic",  fontsize_col = 18, treeheight_row = 80,
                         number_color = "white",legend_labels = NA,name="cor",
                         fontfamily= "serif", #legend_param = list(title = NULL),
                         col = colorRampPalette(colors = c("blue","lightblue","red"))(20))
star_legend <- Legend(labels = c("*:pvalue<0.05","**:pvalue<0.01","***:pvalue<0.001"), #legend_gp = gpar(col = "black"),
                      title = NULL, type = "grid", pch = 8)
draw(ht, annotation_legend_list = list(star_legend),
     annotation_legend_side = "right")  
dev.off()


#QN_HY
idlist = c(as.character(group1[,1]),as.character(group1[,2]))
idlist = idlist[!is.na(idlist)]
diff_micr = read.xlsx("results_file/06_lefse/diff.xlsx",sheetIndex = 2,header = TRUE)
diff_micr = diff_micr[,1:6]
diff_micr_s = diff_micr[diff_micr[,2]=="s",,drop=FALSE]
diff_micr_g = diff_micr[diff_micr[,2]=="g",,drop=FALSE]
data_micro = rbind(data_genus[diff_micr_g[,1],],
                   data_species[diff_micr_s[,1],,drop=FALSE])

for(i in 1:nrow(data_micro)){
  ptmp = rtmp=c()
  for(j in 1:nrow(meta_data)){
    tmp = cor.test(as.numeric(data_micro[i,idlist]),as.numeric(meta_data[j,idlist]))
    ptmp = c(ptmp,tmp$p.value)
    rtmp = c(rtmp,round(as.numeric(tmp$estimate),3))
  }
  if(i==1){
    pres = data.frame(a=ptmp)
    rres = data.frame(a=rtmp)
  }else{
    pres = cbind(pres,ptmp)
    rres = cbind(rres,rtmp)
  }
}
dmatrix = matrix(NA, nrow = 9, ncol = 11)
dmatrix[pres<=0.001] = "***"
dmatrix[pres>0.001 & pres<=0.01] = "**"
dmatrix[pres>0.01 & pres<0.05] = "*"
dmatrix[is.na(dmatrix)] = ""
dmatrix1 = rres
rownames(dmatrix1) = rownames(meta_data)
colnames(dmatrix1) = rownames(data_micro)
rownames(dmatrix1)[9] = "2-dehydro-3-deoxyphosphogluconate aldolase"
dmatrix1 = t(dmatrix1)
dmatrix = t(dmatrix)
colnames(dmatrix1) <- gsub("(.{29})", "\\1\n", colnames(dmatrix1))
png(filename = paste("QN_HY.heatmap",".png",sep = ""),width = 1500,height = 1000,res=150)
ht <- ComplexHeatmap::pheatmap(dmatrix1, cluster_rows = FALSE,cluster_cols =FALSE,scale = "none",
                               row_names_side="left",display_numbers = dmatrix,angle_col = "90",
                               #colnames = new_colnames,
                               fontsize = 15,fontsize_number=20,#cellwidth = 30,left=5,
                               fontsize_row = 25,fontface_row  = "italic",  fontsize_col = 18, treeheight_row = 80,
                               number_color = "white",legend_labels = NA,name="cor",
                               fontfamily= "serif", #legend_param = list(title = NULL),
                               col = colorRampPalette(colors = c("blue","lightblue","red"))(20))
star_legend <- Legend(labels = c("*:pvalue<0.05","**:pvalue<0.01","***:pvalue<0.001"), #legend_gp = gpar(col = "black"),
                      title = NULL, type = "grid", pch = 8)
draw(ht, annotation_legend_list = list(star_legend),
     annotation_legend_side = "right")  
dev.off()


#QN_QY
idlist = c(as.character(group2[,1]),as.character(group2[,2]))
idlist = idlist[!is.na(idlist)]
diff_micr = read.xlsx("results_file/06_lefse/diff.xlsx",sheetIndex = 3,header = TRUE)
diff_micr = diff_micr[,1:6]
diff_micr_s = diff_micr[diff_micr[,2]=="s",,drop=FALSE]
diff_micr_g = diff_micr[diff_micr[,2]=="g",,drop=FALSE]
data_micro = rbind(data_genus[diff_micr_g[,1],],
                   data_species[diff_micr_s[,1],,drop=FALSE])

for(i in 1:nrow(data_micro)){
  ptmp = rtmp=c()
  for(j in 1:nrow(meta_data)){
    tmp = cor.test(as.numeric(data_micro[i,idlist]),as.numeric(meta_data[j,idlist]))
    ptmp = c(ptmp,tmp$p.value)
    rtmp = c(rtmp,round(as.numeric(tmp$estimate),3))
  }
  if(i==1){
    pres = data.frame(a=ptmp)
    rres = data.frame(a=rtmp)
  }else{
    pres = cbind(pres,ptmp)
    rres = cbind(rres,rtmp)
  }
}
dmatrix = matrix(NA, nrow = 9, ncol = 7)
dmatrix[pres<=0.001] = "***"
dmatrix[pres>0.001 & pres<=0.01] = "**"
dmatrix[pres>0.01 & pres<0.05] = "*"
dmatrix[is.na(dmatrix)] = ""
dmatrix1 = rres
rownames(dmatrix1) = rownames(meta_data)
colnames(dmatrix1) = rownames(data_micro)
rownames(dmatrix1)[9] = "2-dehydro-3-deoxyphosphogluconate aldolase"
dmatrix1 = t(dmatrix1)
dmatrix = t(dmatrix)
colnames(dmatrix1) <- gsub("(.{29})", "\\1\n", colnames(dmatrix1))
png(filename = paste("QN_QY.heatmap",".png",sep = ""),width = 1500,height = 1000,res=150)
ht <- ComplexHeatmap::pheatmap(dmatrix1, cluster_rows = FALSE,cluster_cols =FALSE,scale = "none",
                               row_names_side="left",display_numbers = dmatrix,angle_col = "90",
                               #colnames = new_colnames,
                               fontsize = 15,fontsize_number=20,#cellwidth = 30,left=5,
                               fontsize_row = 25,fontface_row  = "italic",  fontsize_col = 18, treeheight_row = 80,
                               number_color = "white",legend_labels = NA,name="cor",
                               fontfamily= "serif", #legend_param = list(title = NULL),
                               col = colorRampPalette(colors = c("blue","lightblue","red"))(20))
star_legend <- Legend(labels = c("*:pvalue<0.05","**:pvalue<0.01","***:pvalue<0.001"), #legend_gp = gpar(col = "black"),
                      title = NULL, type = "grid", pch = 8)
draw(ht, annotation_legend_list = list(star_legend),
     annotation_legend_side = "right")  
dev.off()






idlist = c(as.character(group1[,1]),as.character(group1[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample0[idlist,]
data_new = data0[,idlist]
cnum = apply(data_new,1,sum)
data_new = data_new[cnum!=0,]
taxonomy_new = taxonomy[cnum!=0,]
LEfSe_analysis(data_new,sample_new,taxonomy_new,name="results_file/06_lefse/QN_HY")
idlist = c(as.character(group2[,1]),as.character(group2[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample0[idlist,]
data_new = data0[,idlist]
cnum = apply(data_new,1,sum)
data_new = data_new[cnum!=0,]
taxonomy_new = taxonomy[cnum!=0,]
LEfSe_analysis(data_new,sample_new,taxonomy_new,name="results_file/06_lefse/QN_QY")
idlist = c(as.character(group3[,1]),as.character(group3[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample0[idlist,]
data_new = data0[,idlist]
cnum = apply(data_new,1,sum)
data_new = data_new[cnum!=0,]
taxonomy_new = taxonomy[cnum!=0,]
LEfSe_analysis(data_new,sample_new,taxonomy_new,name="results_file/06_lefse/HN_HY")


a=aggregate(.~taxonomy[,7],data0,function(x){return(sum(x,na.rm = TRUE))}) #7
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
data00 = a[,!duplicated(colnames(a))]
abundance_tree(data00,sample0,name="results_file/07_abundance/sample_species") #data must have rownames
a=aggregate(.~taxonomy[,6],data0,function(x){return(sum(x,na.rm = TRUE))}) #7
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
data00 = a[,!duplicated(colnames(a))]
abundance_tree(data00,sample0,name="results_file/07_abundance/sample_genus") #data must have rownames
a=aggregate(.~taxonomy[,5],data0,function(x){return(sum(x,na.rm = TRUE))}) #7
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
data00 = a[,!duplicated(colnames(a))]
abundance_tree(data00,sample0,name="results_file/07_abundance/sample_family") #data must have rownames






abundance_plot <- function(data,sample,num=10,name){
  library(ggplot2)
  library(stringr)
  color_new = c( "#1597A5","#FFC24B","#FEB3AE",'#FFFFB3','#BC80BD',
                 '#B3DE69','#FEB4F1','#80B1D3', '#FB8072', "#80796BCC",
                 '#8DD3C7',"#374E55CC", "#DF8F44CC", "#00A1D5CC","#B24745CC",
                 "#79AF97CC","#6A6599CC","#FCCDEA",'lightgreen','red',
                 'purple','tomato3','orange3','green','hotpink3',
                 'honeydew1','grey8','tomato1','yellow','blue')
  rnum = apply(data,1,sum)
  dmatrix = data[order(rnum,decreasing = TRUE),]
  if(nrow(dmatrix)<num){
    num = nrow(dmatrix)
  }else{
    other = apply(dmatrix[(num+1):nrow(dmatrix),],2,function(x){return(sum(x,na.rm = TRUE))})
    dmatrix = rbind(dmatrix[1:num,],as.numeric(other))
    rownames(dmatrix)[nrow(dmatrix)] = "Others"
  }
  idlist = group = taxonomy = reads = c()
  for(i in 1:nrow(dmatrix)){
    idlist = c(idlist,colnames(dmatrix))
    group = c(group,as.character(sample[,2]))
    taxonomy = c(taxonomy,rep(rownames(dmatrix)[i],ncol(dmatrix)))
    reads = c(reads,as.numeric(as.character(dmatrix[i,])))
  }
  
  dataframe = data.frame(idlist,reads,taxonomy,group)
  g<- ggplot(dataframe, aes(idlist, weight = reads, fill = taxonomy)) +
    geom_bar(width = 0.8, position = 'fill') +
    theme_classic()+
    labs( y = 'Relative abundance (%)',x="") + 
    scale_fill_manual(values=color_new[1:nrow(dmatrix)])+
    scale_y_continuous(expand = c(0,0),breaks = seq(0,1,by=0.25),labels = seq(0,100,by=25)) +
    theme(text = element_text(size=50),
          axis.text.x = element_text(family = "serif",angle = -90, hjust = 1),
          axis.text.y = element_text(family = "serif"),
          axis.title = element_text(family = "serif"),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          legend.text = element_text(family = "serif",face = "italic"),
          plot.title=element_text(family = "serif",hjust=0.5,color="black"),
          axis.line = element_line(color="black",linewidth =1))+facet_grid(.~group,scales = "free")
  ggsave(paste(name,"_abundance.png",sep = ""), g, dpi = 300, height = 6,width = 9)
  
}

idlist = c(as.character(group1[,1]),as.character(group1[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample0[idlist,]
data_new = data0[,idlist]
cnum = apply(data_new,1,sum)
data_new = data_new[cnum!=0,]
taxonomy_new = taxonomy[cnum!=0,]

sample_new0 = data.frame(ID=sample_new[,1],group=rep(paste0("S",1:5),times=2))
a=aggregate(.~taxonomy_new[,2],data_new,function(x){return(sum(x,na.rm = TRUE))}) #2,5,6
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
a = a[,!duplicated(colnames(a))]
abundance_plot(a,sample_new0,num=15,name="results_file/03_summary/QN_HY/QN_HY_Phylum")
a=aggregate(.~taxonomy_new[,6],data_new,function(x){return(sum(x,na.rm = TRUE))}) #2,5,6
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
a = a[,!duplicated(colnames(a))]
abundance_plot(a,sample_new0,num=15,name="QN_HY_Genus")
a=aggregate(.~taxonomy_new[,7],data_new,function(x){return(sum(x,na.rm = TRUE))}) #2,5,6
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
a = a[,!duplicated(colnames(a))]
abundance_plot(a,sample_new0,num=15,name="QN_HY_Species")


idlist = c(as.character(group2[,1]),as.character(group2[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample0[idlist,]
data_new = data0[,idlist]
cnum = apply(data_new,1,sum)
data_new = data_new[cnum!=0,]
taxonomy_new = taxonomy[cnum!=0,]

sample_new0 = data.frame(ID=sample_new[,1],group=c(rep("Pre-NI",11),rep("Pre-I",7)))
a=aggregate(.~taxonomy_new[,2],data_new,function(x){return(sum(x,na.rm = TRUE))}) #2,5,6
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
a = a[,!duplicated(colnames(a))]
abundance_plot(a,sample_new0,num=15,name="QN_QY_Phylum")
a=aggregate(.~taxonomy_new[,6],data_new,function(x){return(sum(x,na.rm = TRUE))}) #2,5,6
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
a = a[,!duplicated(colnames(a))]
abundance_plot(a,sample_new0,num=15,name="QN_QY_Genus")
a=aggregate(.~taxonomy_new[,7],data_new,function(x){return(sum(x,na.rm = TRUE))}) #2,5,6
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
a = a[,!duplicated(colnames(a))]
abundance_plot(a,sample_new0,num=15,name="QN_QY_Species")


idlist = c(as.character(group3[,1]),as.character(group3[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample0[idlist,]
data_new = data0[,idlist]
cnum = apply(data_new,1,sum)
data_new = data_new[cnum!=0,]
taxonomy_new = taxonomy[cnum!=0,]

sample_new0 = data.frame(ID=sample_new[,1],group=c(rep("Post-NI",7),rep("Post-I",7)))
a=aggregate(.~taxonomy_new[,2],data_new,function(x){return(sum(x,na.rm = TRUE))}) #2,5,6
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
a = a[,!duplicated(colnames(a))]
abundance_plot(a,sample_new0,num=15,name="HN_HY_Phylum")
a=aggregate(.~taxonomy_new[,6],data_new,function(x){return(sum(x,na.rm = TRUE))}) #2,5,6
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
a = a[,!duplicated(colnames(a))]
abundance_plot(a,sample_new0,num=15,name="HN_HY_Genus")
a=aggregate(.~taxonomy_new[,7],data_new,function(x){return(sum(x,na.rm = TRUE))}) #2,5,6
a = a[!is.na(a[,1]),]
rownames(a) = as.character(a[,1])
a = a[,-1]
a = a[,!duplicated(colnames(a))]
abundance_plot(a,sample_new0,num=15,name="HN_HY_Species")


deseq_ana <- function(counts,sample,descrition=NULL,name){
  #the differential otu analysis and plot
  #data: sample and otu dataframe;
  #sample: sample list and groups, the first column is sample list, and 2-n is group
  #name: output name prefix
  library(edgeR)
  coldata = sample[match(colnames(counts),as.character(sample[,1])),1:2]
  colnames(coldata) = c("sample","condition")
  DGElist <- DGEList(counts = counts+1,group = coldata$condition)
  keep <- filterByExpr(DGElist)
  if(sum(keep)>20){
    DGElist <- DGElist[keep,,keep.lib.sizes = FALSE]
  }
  DGElist <- calcNormFactors(DGElist)
  # pdf(file = paste(name,"MDA.pdf",sep = "_"), width = 12, height = 9);
  # plotMDS(DGElist) 
  # dev.off()
  design <- model.matrix(~coldata$condition)
  DGElist <- estimateDisp(DGElist,design)
  # pdf(file = paste(name,"CBV.pdf",sep = "_"), width = 12, height = 9);
  # plotBCV(DGElist)
  # dev.off()
  fit <- glmFit(DGElist,design)
  lrt <- glmLRT(fit,coef=2)
  results <- as.data.frame(topTags(lrt,n = nrow(DGElist$counts)))
  if(!is.null(descrition)){
    results$Descrition = as.character(descrition$description[match(rownames(results),descrition[,1])])
  }
  write.table(results, paste(name,"deg_result.txt",sep = "_"), sep = '/', col.names = NA, quote = FALSE)
  result_sign <-subset(results, PValue < 0.05)
  if(nrow(result_sign)>0){
    write.table(result_sign,file = paste(name,"deg_result_sig.txt",sep = "_"),col.names = NA,sep = "/") 
    return(result_sign)
  }else{
    return(0)
  }
}

pcoa_ana <- function(counts1,sample1,name){
  #pcoa plot
  #data: counts dataframe;
  #sample: sample list and groups, the first column is sample list, and 2-n is group
  #name: output name prefix
  library(ggbiplot)
  sample1 = sample1[match(colnames(counts1),as.character(sample1[,1])),]
  colnames(sample1)[1:2] = c("sample","condition")
  flagc = apply(counts1,1,function(x){if(all(x)==x[1])return(FALSE)else{return(TRUE)}})
  counts_new = counts1[flagc,]
  data.pca = prcomp(t(counts_new),scale. = TRUE)
  g <- ggbiplot(data.pca, obs.scale = 1, var.scale = 1,choices = 1:2, groups = sample1[,2],
                ellipse = TRUE, circle = TRUE,var.axes = FALSE)+
    theme(text = element_text(size = 50))
  ggsave(paste(name,"pcoA.png",sep = "_"), g, dpi = 300, height = 6,width = 9)
}

boxplot_factor <- function(data_sign,sample1,descrition=NULL,num=10,name){
  #data: significant factor dataframe
  #sample: sample list and groups, the first column is sample list, and 2-n is group
  #name: output name prefix
  library(ggplot2)
  data_sign = data_sign[,as.character(sample1[,1]),drop=FALSE]
  data_sign_trim = apply(data_sign,1,function(x)return(x/sum(x,na.rm = TRUE)))
  data_sign = t(data_sign_trim)
  if(nrow(data_sign)>10){
    data_sign = data_sign[1:10,]
  }
  if(!is.null(descrition)){
    dname = as.character(descrition[rownames(data_sign),2])
    data_sign = data_sign[!duplicated(dname),]
    dname = dname[!duplicated(dname)]
    rownames(data_sign) = dname
  }
  abundance = c()
  samples = c()
  sname = c()
  for(i in 1:nrow(data_sign)){
    abundance = c(abundance,as.numeric(as.character(data_sign[i,])))
    samples = c(samples,as.character(sample1[,2]))
    sname = c(sname,rep(rownames(data_sign)[i],ncol(data_sign)))
  }
#  sname <- gsub("(.{22})", "\\1\n", sname)
  targetdata = data.frame(abundance=abundance,samples=samples,sname=sname)
  targetdata = unique(targetdata)
  
  p<-ggplot(targetdata, aes(x=sname, y=abundance, fill=samples)) +
    geom_boxplot(position=position_dodge(1),outliers = FALSE)+
    scale_y_continuous(expand=c(0,0))+
    #    coord_cartesian(ylim = c(-0.01,0.6))+
    theme_classic()+
    coord_flip() + 
    labs(x="", y = "abundance",title = "")+
    theme(text = element_text(family = "serif",color="black",size=50),
          axis.text.x = element_text(family = "serif",color="black",angle=0,hjust = 0,margin = margin(t = 12)),
          axis.text.y = element_text(family = "serif",color="black",),
          #    text = element_text(family = "serif"),
          axis.title.y = element_text(family = "serif",angle = 90, hjust = 0.5),
          axis.title.x = element_text(family = "serif",angle = 0, hjust = 0.5),
          axis.line = element_line(color="black",linewidth =1))
  #  scale_fill_manual(values=color_new[1:3])+
  #  geom_dotplot(binaxis = "y", stackdir = "center",position = position_dodge(1))
  ggsave(paste(name,"sign_boxplot.png",sep = "_"), p, dpi = 300, height = 6,width = 11)
  
}

barplot_factor <- function(data_sign,sample,descrition=descrition,num=20,name){
  #data: reads data matrix
  #sample: sample list and group
  #name: output name prefix
  library(ggplot2)
  library(stringr)
  color_new = c( "#1597A5","#FFC24B","#FEB3AE",'#FFFFB3','#BC80BD',
                 '#B3DE69','#FDB462','#80B1D3', '#FB8072', "#FCCDEA",
                 '#8DD3C7',"#374E55CC", "#DF8F44CC", "#00A1D5CC","#B24745CC",
                 "#79AF97CC","#6A6599CC","#80796BCC",'lightgreen','red',
                 'purple','tomato3','orange3','green','hotpink3',
                 'honeydew1','grey8','tomato1','yellow','blue')
  sample = sample[match(colnames(data_sign),as.character(sample[,1])),]
  if(nrow(data_sign)>20){
    data_trim = data_sign[1:20,]
  }else{
    data_trim = data_sign
  }
  if(!is.null(descrition)){
    dname = as.character(descrition[rownames(data_trim),2])
    data_trim = data_trim[!duplicated(dname),]
    dname = dname[!duplicated(dname)]
    rownames(data_trim) = dname
  }
  sname = reads = group = nsd = c()
  groupn = length(unique(as.character(sample[,2])))
  for(i in 1:nrow(data_trim)){
    tmpdata = as.numeric(as.character(data_trim[i,]))
    tmpres = aggregate(tmpdata~sample[,2],FUN = function(x)return(c(mean(x),sd(x))))
    sname = c(sname,rep(rownames(data_trim)[i],groupn))
    group = c(group,as.character(tmpres[,1]))
    reads = c(reads,as.numeric(as.character(tmpres$tmpdata[,1])))
    nsd = c(nsd,as.numeric(as.character(tmpres$tmpdata[,2])))
  }
   
#  sname <- gsub("(.{30})", "\\1\n", sname)
  sname = str_wrap(sname, width = 60)
  dataframe = data.frame(sname=sname,
                         reads=reads,
                         group=group,
                         nsd = nsd)
#  df$sname <- str_wrap(df$sname, width = 40)
  g <- ggplot(dataframe,aes(x=sname,y=reads,fill=group))+
    geom_bar(position='dodge', stat='identity',width = 0.8)+
    geom_errorbar(aes(ymin=reads,ymax=reads*1.1),stat = "identity",
                  position = position_dodge(0.8),width=0.2,cex=0.5)+
    #    geom_line(aes(group = group), color = "gray", linetype = "dashed") 
    scale_fill_manual(values = color_new[1:groupn])+
    coord_flip() + 
    labs(x='',y='')+
    theme(text = element_text(size=50),
          legend.position = 'right',
          axis.text.x = element_text(family = "serif",angle = 0, hjust = 1),
          axis.text.y = element_text(family = "serif",lineheight = 0.2),
          axis.title = element_text(family = "serif"),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          legend.text = element_text(family = "serif",face = "italic"),
          #panel.border = element_rect(size=2,fill = 'transparent'),
          axis.text = element_text(color='black'))
  ggsave(paste(name,"_barplot.png",sep = ""), g, dpi = 300, height = 7,width = 9)
}

ballplot <- function(result_sign,num=18,name){
  #data: differential analysis result
  #name: output name prefix
  library(ggplot2)
  result_sign = result_sign[!duplicated(result_sign$Descrition),]
  result_sign = result_sign[order(result_sign$PValue,-result_sign$logCPM),]
  if(nrow(result_sign)>num){
    result_sign = result_sign[1:20,]
  }
  result_sign$Descrition = str_wrap(result_sign$Descrition, width = 60)
  g <- ggplot(result_sign,aes(x=logCPM,y=Descrition)) +
    labs(x="logCPM",y="Description") + 
    labs(title="") +
    theme(text = element_text(size=50),
          axis.text.y = element_text(lineheight = 0.2))+
    geom_point(aes(size=logCPM,color=-log(PValue))) +
    scale_color_gradient(low = "red",high="green",name="-log(pvalue)")
#  scale_y_discrete(labels=function(x) str_wrap(x,width = 60))
  ggsave(paste(name,"_ballplot.png",sep = ""), g, dpi = 300, height = 7,width = 9)
  
}

heatmap_plot <- function(data,sample,description=NULL,num=50,name){
  library(ComplexHeatmap)
  library(ggplotify)
  color_new = c( "#1597A5","#FFC24B",'#FFFFB3','#BC80BD',"#FEB3AE",
                 '#B3DE69','#FDB462','#80B1D3', '#FB8072', "#FCCDEA",
                 '#8DD3C7',"#374E55CC", "#DF8F44CC", "#00A1D5CC","#B24745CC",
                 "#79AF97CC","#6A6599CC","#80796BCC",'lightgreen','red',
                 'purple','tomato3','orange3','green','hotpink3',
                 'honeydew1','grey8','tomato1','yellow','blue')
  rnum = apply(data,1,sum)
  dmatrix = data[order(rnum,decreasing = TRUE),]
  if(nrow(dmatrix)<num){
    num = nrow(dmatrix)
  }
  dmatrix = dmatrix[1:num,]
  sample = sample[match(colnames(dmatrix),as.character(sample[,1])),]
  sample = sample[order(as.character(sample[,2])),]
  dmatrix = dmatrix[,as.character(sample[,1])]
  if(!is.null(description)){
    dname = as.character(description[rownames(dmatrix),2])
    dmatrix = dmatrix[!duplicated(dname),]
    dname = dname[!duplicated(dname)]
    rownames(dmatrix) = dname
  }
  colnum = length(unique(sample[,2]))
  annotation_col = data.frame(Group = sample[,2])
  rownames(annotation_col) = as.character(sample[,1])
  anno_colors = list(group=color_new[1:colnum])
  
  # annotation_col <- columnAnnotation(
  #   Group = sample[,2],
  #   annotation_legend_param = list(
  #     title_gp = gpar(fontsize = 20) 
  #   )
  # )
#  print(annotation_col)
  #  annotation_row = data.frame(GeneClass = factor(rep(c("Path1", "Path2", "Path3"), c(10, 4, 6))))
  #  rownames(annotation_row) = paste("Gene", 1:20, sep = "")
  #  ann_colors = list( Time = c("white", "firebrick"), CellType = c(CT1 = "#1B9E77", CT2 = "#D95F02"),   
  #                     GeneClass = c(Path1 = "#7570B3", Path2 = "#E7298A", Path3 = "#66A61E"))
  #  pheatmap(test,     annotation_col = annotation_col,     annotation_row = annotation_row,     annotation_colors = ann_colors)
  #  png(filename = paste0(name,"_heatmap.png"),width = 1500,height = 1000,res=150)
  # g <- ComplexHeatmap::pheatmap(dmatrix, cluster_rows = FALSE,cluster_cols =FALSE,#scale = "column",
  #                               fontsize = 20,annotation_col = annotation_col,annotation_colors =anno_colors)
  g <- ComplexHeatmap::pheatmap(dmatrix, cluster_rows = FALSE,cluster_cols =FALSE,scale = "column",
                                row_names_side="right",angle_col = "90",
                                fontsize = 40,fontsize_number=30,#cellwidth = 30,left=5,
                                fontsize_row = 35,  fontsize_col = 35, treeheight_row = 30,
                                number_color = "white",legend_labels = NA,name="value",
                                heatmap_legend_param = list(
                                  title_gp = gpar(fontsize = 20),labels_gp = gpar(fontsize = 20)),
                                fontfamily= "serif", #legend_param = list(title = NULL),
                                annotation_col = annotation_col,annotation_colors =anno_colors,
                                col = colorRampPalette(colors = c("blue","white","red"))(30))
  p <- as.ggplot(g)
  ggsave(paste0(name,"_heatmap.png",sep = ""), p, dpi = 300, height = 9,width = 12)
  # dev.off()
}

library(xlsx)
library(R.utils)
labelinfo = read.xlsx("groupinfo.xlsx",sheetIndex=1,header=TRUE,check.names=FALSE)
labelinfo = labelinfo[,c("ID","new_ID")]
sample0$ID_old = labelinfo$ID[match(sample0$ID,labelinfo$new_ID)]

sample_bak = sample0

#EC
data = read.delim("./annotation/EC_metagenome_out/pred_metagenome_unstrat_descrip.tsv",sep = "\t",header = TRUE,quote = "")
rownames(data) = as.character(data[,1])
descrition = data[,1:2]
counts = data[,-c(1:2)]

name = intersect(sample0$ID_old,colnames(counts))
counts = counts[,name]
colnames(counts) = sample0$ID
csum = apply(counts,1,sum)
counts = counts[csum!=0,]
descrition = descrition[csum!=0,]
sample = sample0[,1:2]
pcoa_ana(counts,sample,name="results_file/08_annotation/EC/EC")

idlist = c(as.character(group1[,1]),as.character(group1[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample[match(idlist,sample$ID),]
count_new = counts[,sample_new$ID]
csum = apply(count_new,1,sum)
count_new = count_new[csum!=0,]
descrition_new = descrition[csum!=0,]
result_sign1 = deseq_ana(count_new,sample_new,descrition = descrition_new,name="results_file/08_annotation/EC/QN_HY/QN_HY")
data_sign1 = count_new[rownames(result_sign1),]
boxplot_factor(data_sign1,sample_new,descrition=descrition_new,num=8,name="results_file/08_annotation/EC/QN_HY/QN_HY")
barplot_factor(data_sign1,sample_new,descrition=descrition_new,num=20,name="results_file/08_annotation/EC/QN_HY/QN_HY")
ballplot(result_sign1,num=20,name="results_file/08_annotation/EC/QN_HY/QN_HY")
heatmap_plot(data_sign1,sample_new,description = descrition_new,num=50,name="results_file/08_annotation/EC/QN_HY/QN_HY")

idlist = c(as.character(group2[,1]),as.character(group2[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample[match(idlist,sample$ID),]
count_new = counts[,sample_new$ID]
csum = apply(count_new,1,sum)
count_new = count_new[csum!=0,]
descrition_new = descrition[csum!=0,]
result_sign2 = deseq_ana(count_new,sample_new,descrition = descrition_new,name="results_file/08_annotation/EC/QN_QY/QN_QY")
data_sign2 = count_new[rownames(result_sign2),]
boxplot_factor(data_sign2,sample_new,descrition=descrition_new,num=8,name="results_file/08_annotation/EC/QN_QY/QN_QY")
barplot_factor(data_sign2,sample_new,descrition=descrition_new,num=20,name="results_file/08_annotation/EC/QN_QY/QN_QY")
ballplot(result_sign2,num=20,name="results_file/08_annotation/EC/QN_QY/QN_QY")
heatmap_plot(data_sign2,sample_new,description = descrition_new,num=50,name="results_file/08_annotation/EC/QN_QY/QN_QY")

idlist = c(as.character(group3[,1]),as.character(group3[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample[match(idlist,sample$ID),]
count_new = counts[,sample_new$ID]
csum = apply(count_new,1,sum)
count_new = count_new[csum!=0,]
descrition_new = descrition[csum!=0,]
result_sign3 = deseq_ana(count_new,sample_new,descrition = descrition_new,name="results_file/08_annotation/EC/HN_HY/HN_HY")
data_sign3 = count_new[rownames(result_sign3),]
boxplot_factor(data_sign3,sample_new,descrition=descrition_new,num=8,name="results_file/08_annotation/EC/HN_HY/HN_HY")
barplot_factor(data_sign3,sample_new,descrition=descrition_new,num=20,name="results_file/08_annotation/EC/HN_HY/HN_HY")
ballplot(result_sign3,num=20,name="results_file/08_annotation/EC/HN_HY/HN_HY")
heatmap_plot(data_sign3,sample_new,description = descrition_new,num=50,name="results_file/08_annotation/EC/HN_HY/HN_HY")

factorlist = unique(c(rownames(result_sign1),rownames(result_sign2),
                      rownames(result_sign3)))
data_sign_total = counts[factorlist,]
descrition_total = descrition[factorlist,]
barplot_factor(data_sign_total,sample,descrition=descrition_total,num=20,name="results_file/08_annotation/EC/Total")
heatmap_plot(data_sign_total,sample,description = descrition_total,num=50,name="results_file/08_annotation/EC/Total")


#pathway
data = read.delim("annotation/pathways_out/path_abun_unstrat_descrip.tsv",sep = "\t",header = TRUE,quote="")
rownames(data) = as.character(data[,1])
descrition = data[,1:2]
counts = data[,-c(1:2)]

name = intersect(sample0$ID_old,colnames(counts))
counts = counts[,name]
colnames(counts) = sample0$ID
csum = apply(counts,1,sum)
counts = counts[csum!=0,]
descrition = descrition[csum!=0,]
sample = sample0[,1:2]
pcoa_ana(counts,sample,name="results_file/08_annotation/Pathway/Pathway")

idlist = c(as.character(group1[,1]),as.character(group1[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample[match(idlist,sample$ID),]
count_new = counts[,sample_new$ID]
csum = apply(count_new,1,sum)
count_new = count_new[csum!=0,]
descrition_new = descrition[csum!=0,]
result_sign1 = deseq_ana(count_new,sample_new,descrition = descrition_new,name="results_file/08_annotation/Pathway/QN_HY/QN_HY")
data_sign1 = count_new[rownames(result_sign1),]
boxplot_factor(data_sign1,sample_new,descrition=descrition_new,num=8,name="results_file/08_annotation/Pathway/QN_HY/QN_HY")
barplot_factor(data_sign1,sample_new,descrition=descrition_new,num=20,name="results_file/08_annotation/Pathway/QN_HY/QN_HY")
ballplot(result_sign1,num=20,name="results_file/08_annotation/Pathway/QN_HY/QN_HY")
heatmap_plot(data_sign1,sample_new,description = descrition_new,num=50,name="results_file/08_annotation/Pathway/QN_HY/QN_HY")

idlist = c(as.character(group2[,1]),as.character(group2[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample[match(idlist,sample$ID),]
count_new = counts[,sample_new$ID]
csum = apply(count_new,1,sum)
count_new = count_new[csum!=0,]
descrition_new = descrition[csum!=0,]
result_sign2 = deseq_ana(count_new,sample_new,descrition = descrition_new,name="results_file/08_annotation/Pathway/QN_QY/QN_QY")
data_sign2 = count_new[rownames(result_sign2),]
boxplot_factor(data_sign2,sample_new,descrition=descrition_new,num=8,name="results_file/08_annotation/Pathway/QN_QY/QN_QY")
barplot_factor(data_sign2,sample_new,descrition=descrition_new,num=20,name="results_file/08_annotation/Pathway/QN_QY/QN_QY")
ballplot(result_sign2,num=20,name="results_file/08_annotation/Pathway/QN_QY/QN_QY")
heatmap_plot(data_sign2,sample_new,description = descrition_new,num=50,name="results_file/08_annotation/Pathway/QN_QY/QN_QY")

idlist = c(as.character(group3[,1]),as.character(group3[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample[match(idlist,sample$ID),]
count_new = counts[,sample_new$ID]
csum = apply(count_new,1,sum)
count_new = count_new[csum!=0,]
descrition_new = descrition[csum!=0,]
result_sign3 = deseq_ana(count_new,sample_new,descrition = descrition_new,name="results_file/08_annotation/Pathway/HN_HY/HN_HY")
data_sign3 = count_new[rownames(result_sign3),]
boxplot_factor(data_sign3,sample_new,descrition=descrition_new,num=8,name="results_file/08_annotation/Pathway/HN_HY/HN_HY")
barplot_factor(data_sign3,sample_new,descrition=descrition_new,num=20,name="results_file/08_annotation/Pathway/HN_HY/HN_HY")
ballplot(result_sign3,num=20,name="results_file/08_annotation/Pathway/HN_HY/HN_HY")
heatmap_plot(data_sign3,sample_new,description = descrition_new,num=50,name="results_file/08_annotation/Pathway/HN_HY/HN_HY")

factorlist = unique(c(rownames(result_sign1),rownames(result_sign2),
                      rownames(result_sign3)))
data_sign_total = counts[factorlist,]
descrition_total = descrition[factorlist,]
barplot_factor(data_sign_total,sample,descrition=descrition_total,num=20,name="results_file/08_annotation/Pathway/Total")
heatmap_plot(data_sign_total,sample,description = descrition_total,num=50,name="results_file/08_annotation/Pathway/Total")


#KO
data = read.delim("annotation/KO_metagenome_out/pred_metagenome_unstrat_descrip.tsv",sep = "\t",header = TRUE,quote="")
rownames(data) = as.character(data[,1])
descrition = data[,1:2]
counts = data[,-c(1:2)]
name = intersect(sample0$ID_old,colnames(counts))
counts = counts[,name]
colnames(counts) = sample0$ID
csum = apply(counts,1,sum)
counts = counts[csum!=0,]
descrition = descrition[csum!=0,]
sample = sample0[,1:2]
pcoa_ana(counts,sample,name="results_file/08_annotation/KO/KO")

idlist = c(as.character(group1[,1]),as.character(group1[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample[match(idlist,sample$ID),]
count_new = counts[,sample_new$ID]
csum = apply(count_new,1,sum)
count_new = count_new[csum!=0,]
descrition_new = descrition[csum!=0,]
result_sign1 = deseq_ana(count_new,sample_new,descrition = descrition_new,name="results_file/08_annotation/KO/QN_HY/QN_HY")
data_sign1 = count_new[rownames(result_sign1),]
boxplot_factor(data_sign1,sample_new,descrition=descrition_new,num=8,name="results_file/08_annotation/KO/QN_HY/QN_HY")
barplot_factor(data_sign1,sample_new,descrition=descrition_new,num=20,name="results_file/08_annotation/KO/QN_HY/QN_HY")
ballplot(result_sign1,num=20,name="results_file/08_annotation/KO/QN_HY/QN_HY")
heatmap_plot(data_sign1,sample_new,description = descrition_new,num=50,name="results_file/08_annotation/KO/QN_HY/QN_HY")

idlist = c(as.character(group2[,1]),as.character(group2[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample[match(idlist,sample$ID),]
count_new = counts[,sample_new$ID]
csum = apply(count_new,1,sum)
count_new = count_new[csum!=0,]
descrition_new = descrition[csum!=0,]
result_sign2 = deseq_ana(count_new,sample_new,descrition = descrition_new,name="results_file/08_annotation/KO/QN_QY/QN_QY")
data_sign2 = count_new[rownames(result_sign2),]
boxplot_factor(data_sign2,sample_new,descrition=descrition_new,num=8,name="results_file/08_annotation/KO/QN_QY/QN_QY")
barplot_factor(data_sign2,sample_new,descrition=descrition_new,num=20,name="results_file/08_annotation/KO/QN_QY/QN_QY")
ballplot(result_sign2,num=20,name="results_file/08_annotation/KO/QN_QY/QN_QY")
heatmap_plot(data_sign2,sample_new,description = descrition_new,num=50,name="results_file/08_annotation/KO/QN_QY/QN_QY")

idlist = c(as.character(group3[,1]),as.character(group3[,2]))
idlist = idlist[!is.na(idlist)]
sample_new = sample[match(idlist,sample$ID),]
count_new = counts[,sample_new$ID]
csum = apply(count_new,1,sum)
count_new = count_new[csum!=0,]
descrition_new = descrition[csum!=0,]
result_sign3 = deseq_ana(count_new,sample_new,descrition = descrition_new,name="results_file/08_annotation/KO/HN_HY/HN_HY")
data_sign3 = count_new[rownames(result_sign3),]
boxplot_factor(data_sign3,sample_new,descrition=descrition_new,num=8,name="results_file/08_annotation/KO/HN_HY/HN_HY")
barplot_factor(data_sign3,sample_new,descrition=descrition_new,num=20,name="results_file/08_annotation/KO/HN_HY/HN_HY")
ballplot(result_sign3,num=20,name="results_file/08_annotation/KO/HN_HY/HN_HY")
heatmap_plot(data_sign3,sample_new,description = descrition_new,num=50,name="results_file/08_annotation/KO/HN_HY/HN_HY")

factorlist = unique(c(rownames(result_sign1),rownames(result_sign2),
                      rownames(result_sign3)))
data_sign_total = counts[factorlist,]
descrition_total = descrition[factorlist,]
barplot_factor(data_sign_total,sample,descrition=descrition_total,num=20,name="results_file/08_annotation/KO/Total")
heatmap_plot(data_sign_total,sample,description = descrition_total,num=50,name="results_file/08_annotation/KO/Total")




library(xlsx)
data = read.csv("results_file/01_data/data.csv",row.names = 1,header = TRUE,check.names = FALSE)
metadata = read.xlsx("results_file/01_data/sample.xlsx",row.names = 1,sheetIndex = 1)
metadata1 = data.frame(ID=rownames(metadata),Group=metadata$Group)
rownames(metadata1) = rownames(metadata)
metadata = metadata1

group1 = read.xlsx("groupinfo.xlsx",sheetIndex=4,header=TRUE,check.names=FALSE) #Pre-NI vs Post-I
tmpsample = c(as.character(group1[,1]),as.character(group1[,2]))
tmpsample = tmpsample[!is.na(tmpsample)]
metadata1 = metadata[match(tmpsample,metadata$ID),]
data1 = data[,c("taxid",as.character(metadata1$ID),"taxonomy")]
lsum = apply(data1[,-c(1,ncol(data1))],1,sum)
data1 = data1[lsum!=0,]

group2 = read.xlsx("groupinfo.xlsx",sheetIndex=5,header=TRUE,check.names=FALSE) #Pre-NI vs Pre-I
tmpsample = c(as.character(group2[,1]),as.character(group2[,2]))
tmpsample = tmpsample[!is.na(tmpsample)]
metadata2 = metadata[match(tmpsample,metadata$ID),]
data2 = data[,c("taxid",as.character(metadata2$ID),"taxonomy")]
lsum = apply(data2[,-c(1,ncol(data2))],1,sum)
data2 = data2[lsum!=0,]

group3 = read.xlsx("groupinfo.xlsx",sheetIndex=6,header=TRUE,check.names=FALSE) #Post-NI vs Post-I
tmpsample = c(as.character(group3[,1]),as.character(group3[,2]))
tmpsample = tmpsample[!is.na(tmpsample)]
metadata3 = metadata[match(tmpsample,metadata$ID),]
data3 = data[,c("taxid",as.character(metadata3$ID),"taxonomy")]
lsum = apply(data3[,-c(1,ncol(data3))],1,sum)
data3 = data3[lsum!=0,]


#pre-NI vs post-I
data = data1
metadata = metadata1
name = "preNI_postI"

#pre-I vs pre-NI
data = data2
metadata = metadata2
name = "preNI_I"

#Post-I vs Post-NI
data = data3
metadata = metadata3
name = "PostNI_I"

Maaslin_analysis_fun <- function(data,metadata,output,name){
  ########################################################
  #Maaslin2 analysis
  ########################################################
  library(Maaslin2)
  library(ggplot2)
  library(ggprism)
  library(ggrepel)
  library(showtext) 
  library(dplyr)
  library(extrafont)
  showtext_auto()
#  font_import()
#  font_import(pattern = "Times New Roman", prompt = FALSE)  
  loadfonts(device = "win") 
  color_new = c( "#1597A5","#FFC24B","#FEB3AE",'#FFFFB3','#BC80BD',
                 '#B3DE69','#FDB462','#80B1D3', '#FB8072', "#FCCDE",
                 '#8DD3C7',"#374E55CC", "#DF8F44CC", "#00A1D5CC","#B24745CC",
                 "#79AF97CC","#6A6599CC","#80796BCC",'lightgreen','red',
                 'purple','tomato3','orange3','green','hotpink3',"#00BFA5","#EC7063",
                 'honeydew1','grey8','tomato1','yellow','blue')
  taxonomy = data.frame(Kingdom=NA,Phylum=NA,Class=NA,
                        Order=NA,Family=NA,Genus=NA,Species=NA)
  for(i in 1:nrow(data)){
    tmptax = rep(NA,7)
    tmp = strsplit(as.character(data[i,ncol(data)]),";")[[1]]
    for(j in tmp){
      temp = substr(j,1,3)
      if(temp=="d__"){
        tmptax[1]=j#gsub("d__","",j)
      }else if(temp=="p__"){
        tmptax[2]=j
      }else if(temp=="c__"){
        tmptax[3]=j
      }else if(temp=="o__"){
        tmptax[4]=j
      }else if(temp=="f__"){
        tmptax[5]=j
      }else if(temp=="g__"){
        tmptax[6]=j
      }else if(temp=="s__"){
        tmptax[7]=j
      }
    }
    taxonomy = rbind(taxonomy,tmptax)
  }
  taxonomy = taxonomy[-1,]
  rownames(taxonomy) = as.character(data$taxid)
  
  data0 = data[,-c(1,ncol(data))]
  meta = metadata
  result = list()
  output_dir = paste0(output,"/maaslin2")
  dir.create(output_dir)
  for(i in 1:6){
    target=aggregate(.~taxonomy[,i+1],data0,function(x){return(sum(x,na.rm = TRUE))})
    target = target[!is.na(target[,1]),]
    rownames(target) = as.character(target[,1])
    target = target[,-1]
    target = target[,!duplicated(colnames(target))]
    output_tmp = paste0(output,"/maaslin2/class",i)
    dir.create(output_tmp)
    fit_data <- Maaslin2(
      input_data = target,          # 特征表
      input_metadata = meta,            # 元数据
      output = output_tmp,                  # 输出目录
      fixed_effects = c("Group"), # 固定效应变量。"Group"是我们关注的主要变量
      random_effects = NULL,                # 随机效应变量（如批次效应），无则设为NULL
      normalization = "TSS",                # 标准化方法 (TSS, CSS, RLE, NONE)
      transform = "LOG",                    # 数据转换方法 (LOG, LOG2, LOG10, AST, NONE)
      analysis_method = "LM",               # 统计模型 (LM: 线性模型, NEGATIVE_BINOMIAL: 负二项模型)
      correction = "BH",                    # 多重检验校正方法 (BH, BY, FDR, Bonferroni)
      plot_heatmap = TRUE,                  # 是否生成热图
      plot_scatter = TRUE                   # 是否生成散点图
    )
    result[[i]] <- fit_data$results
  }
  result_total = Reduce(rbind,result)
  result_total$feature = gsub("__ ","__",gsub("  "," ",gsub("\\."," ",as.character(result_total$feature))))
  # sigdata <- result_total %>% mutate(DEG = case_when(pval > 0.05 ~ "insignificant",
  #                                                    pval < 0.05 ~ "significant"))
  
  sigdata <- result_total %>% mutate(DEG = case_when(pval < 0.05 & coef > 0 ~ "Positive",
                                                     pval < 0.05 & coef < 0 ~ "Negative",
                                                     TRUE ~ "Insignificant"))
  
  # g<-ggplot(sigdata, aes(x =coef, y=pval, colour=DEG)) +  
  #   geom_point(alpha=0.85, size=1.5) +  
  #   scale_color_manual(values=c("#6d8bc3","#EC7063")) +  
  #   xlim(c(min(sigdata$coef), max(sigdata$coef))) + ylim(c(1,0)) +
  #   geom_vline(xintercept=c(-1,1),lty=4,col="black",lwd=0.8)+  
  #   geom_hline(yintercept = 0.01, lty=4,col="black",lwd=0.8) +   
  #   labs(x="coef", y="pval") +  #ggtitle("data") +   
  #   theme(plot.title = element_text(hjust = 0.5),legend.position="right",legend.title = element_blank())+  
  #   theme_prism(border = T)
  # ggsave(paste0(output,"/volcano.png"), g, dpi = 300, height = 6,width = 9)
  
  sigdata$label <- ifelse(sigdata$pval < 0.01 ,sigdata$feature,"")
  grouplist = unique(meta$Group)
  group1 = unique(sigdata$value)
  group2 = setdiff(grouplist,group1)
  g<-ggplot(sigdata, aes(x =coef, y=pval, colour=DEG)) +  geom_point(alpha=0.85, size=1.5) +
    scale_color_manual(values=c('black',"#00BFA5",'#e3716e')) +
    #xlim(c(min(sigdata$coef), max(sigdata$coef))) +
    ylim(c(1,0)) +  geom_vline(xintercept=c(-1,1),lty=4,col="black",lwd=0.8) +
    geom_hline(yintercept = 0.05, lty=4,col="black",lwd=0.8) +
    labs(x="coef", y="pval") +ggtitle(paste0("Volcano (",group1," vs ",group2,")")) +   theme_prism(border = T)+
    theme(text = element_text(size=50,family = "serif"),
          plot.title = element_text(hjust = 0.5),legend.position="right",
          legend.title = element_blank())+
    geom_label_repel(data = sigdata, aes(label = label,colour = DEG),size = 5,box.padding = unit(0.5, "lines"),
                     point.padding = unit(0.8, "lines"),segment.color = "black",show.legend = FALSE, max.overlaps = 10000)
    
  ggsave(paste0(output,"/",name,"_volcano.png"), g, dpi = 300, height = 6,width = 9)

  dt <- sigdata %>% filter(DEG != "Insignificant")
  dt <- dt[order(dt$coef,decreasing = TRUE),]
  dt$feature <- factor(dt$feature,levels = dt$feature)
  dt$lab <- ifelse(dt$coef < 0,group2 ,group1)
  dt$lab <- factor(dt$lab, levels = c(group1, group2))
  g <- ggplot(dt, aes(x = feature, y = coef, fill = lab)) +  geom_bar(stat = "identity") +  coord_flip() +  
    scale_fill_manual(values = c('#e3716e',"#00BFA5")) +  
    labs(x = "", y = "Coef",fill = "Enriched group") +  
    geom_hline(yintercept = 0, lty=4,col="black",lwd=0.8) +  
    theme_minimal() +  theme(text = element_text(size=50,family = "serif"),
                             panel.border = element_rect(color = "black", fill = NA, size = 1),
                             plot.title = element_text(hjust = 0.5),
                             panel.background = element_blank(),
                             panel.grid.major.x = element_blank(), 
                             panel.grid.minor.x = element_blank(), 
                             panel.grid.major.y = element_blank(), 
                             panel.grid.minor.y = element_blank())
  ggsave(paste0(output,"/",name,"_barplot.png"), g, dpi = 300, height = 6,width = 9)
  
  dt$neg_log10_p <- -log10(dt$pval)
  g <- ggplot(dt, aes(x = feature, y = coef, size = neg_log10_p, color = lab)) +
    geom_point(alpha = 0.8) +  
    scale_fill_manual(values = c('#e3716e',"#00BFA5"))+
    labs(x = "",y = "Coef",size = "-log10(pvalue)",colour = "Enriched group") +
    coord_flip()+
    theme_minimal() +
    theme(
      text = element_text(hjust = 0.5, size = 40,family="serif"),
      legend.position = "right",
      axis.line = element_line(color = "black", size = 0.5),
      panel.background = element_blank())
  ggsave(paste0(output,"/",name,"_dot.png"), g, dpi = 300, height = 6,width = 9)
  write.table(dt,file=paste0(output,"/",name,"_maaslin2.txt"),sep="\t",quote = FALSE,row.names=FALSE)
}


#PCoA plot
PCoA_plot <- function(data,sample,name){
  ########################################################
  #PCoA plot
  ########################################################
  library(vegan)
  library(ggplot2)
  library(ggprism)
  taxonomy = data.frame(Kingdom=NA,Phylum=NA,Class=NA,
                        Order=NA,Family=NA,Genus=NA,Species=NA)
  for(i in 1:nrow(data)){
    tmptax = rep(NA,7)
    tmp = strsplit(as.character(data[i,ncol(data)]),";")[[1]]
    for(j in tmp){
      temp = substr(j,1,3)
      if(temp=="d__"){
        tmptax[1]=j#gsub("d__","",j)
      }else if(temp=="p__"){
        tmptax[2]=j
      }else if(temp=="c__"){
        tmptax[3]=j
      }else if(temp=="o__"){
        tmptax[4]=j
      }else if(temp=="f__"){
        tmptax[5]=j
      }else if(temp=="g__"){
        tmptax[6]=j
      }else if(temp=="s__"){
        tmptax[7]=j
      }
    }
    taxonomy = rbind(taxonomy,tmptax)
  }
  taxonomy = taxonomy[-1,]
  rownames(taxonomy) = as.character(data$taxid)
  
  data0 = data[,-c(1,ncol(data))]
  
  target=aggregate(.~taxonomy[,6],data0,function(x){return(sum(x,na.rm = TRUE))})
  target = target[!is.na(target[,1]),]
  rownames(target) = as.character(target[,1])
  target = target[,-1]
  target = target[,!duplicated(colnames(target))]
  
  
  target = t(target)
  distance = vegdist(target,method="bray")
  pcoa = cmdscale(distance,k=2,eig=TRUE)
  pc12 <- pcoa$points[,1:2]
  pc <- round(pcoa$eig/sum(pcoa$eig)*100,digits=2)
  pc12 <- as.data.frame(pc12)
  pc12$samples <- row.names(pc12)
  colnames(sample) <- c("samples","group")
  df <- merge(pc12,sample,by="samples")
  color_new = c( "#1597A5","#FFC24B","#FEB3AE",'#BC80BD','#FFFFB3',
                 '#B3DE69','#FDB462','#80B1D3', '#FB8072', "#FCCDE",
                 '#8DD3C7',"#374E55CC", "#DF8F44CC", "#00A1D5CC","#B24745CC",
                 "#79AF97CC","#6A6599CC","#80796BCC",'lightgreen','red',
                 'purple','tomato3','orange3','green','hotpink3',
                 'honeydew1','grey8','tomato1','yellow','blue')
  color_new = c('gray', '#CCEBC5', '#BC80BD', '#FCCDE5', '#B3DE69',
              '#FDB462','#80B1D3', '#FB8072', '#BEBADA', '#FFFFB3',
              '#8DD3C7',"#374E55CC", "#DF8F44CC", "#00A1D5CC","#B24745CC",
              "#79AF97CC","#6A6599CC","#80796BCC",'lightgreen','red',
              'purple','tomato3','orange3','green','hotpink3',
              'honeydew1','grey8','tomato1','yellow','blue')
  num = length(unique(sort(sample[,2])))
  p<-ggplot(data=df,aes(x=V1,y=V2,color=group,shape=group))+
    theme_bw()+
    geom_point(size=1.8)+
    stat_ellipse(aes(fill=group),geom="polygon",level=0.95,alpha=0.1,show.legend=TRUE)+
    theme(panel.grid = element_blank())+
    geom_vline(xintercept = 0,lty="dashed")+
    geom_hline(yintercept = 0,lty="dashed")+
    #geom_text(aes(label=samples, y=V2+0.03,x=V1+0.03,  vjust=0),size=3.5)+
    #guides(color=guide_legend(title=NULL))+
    labs(x=paste0("PC1 ",pc[1],"%"),
         y=paste0("PC2 ",pc[2],"%"))+
#    scale_color_manual(values = color_new[1:num]) +
    scale_fill_manual(values = color_new[1:num])+
    theme(text = element_text(size=50),
          axis.title.y=element_text(angle=90),
          panel.grid=element_blank())
  ggsave(paste(name,".PCoA.png",sep = ""), p, dpi = 300, height = 6,width = 9)
}


#Anosim plot
Anosim_plot <- function(data,sample,name){
  ########################################################
  #Anosim plot
  ########################################################
  library(vegan)
  library(ggplot2)
  library(ggprism)
  # color_new = c( "#1597A5","#FFC24B","#FEB3AE",'#BC80BD','#FFFFB3',
  #                '#B3DE69','#FDB462','#80B1D3', '#FB8072', "#FCCDE",
  #                '#8DD3C7',"#374E55CC", "#DF8F44CC", "#00A1D5CC","#B24745CC",
  #                "#79AF97CC","#6A6599CC","#80796BCC",'lightgreen','red',
  #                'purple','tomato3','orange3','green','hotpink3',
  #                'honeydew1','grey8','tomato1','yellow','blue')
  # color_new = c('gray', '#CCEBC5', '#BC80BD', '#FCCDE5', '#B3DE69',
  #               '#FDB462','#80B1D3', '#FB8072', '#BEBADA', '#FFFFB3',
  #               '#8DD3C7',"#374E55CC", "#DF8F44CC", "#00A1D5CC","#B24745CC",
  #               "#79AF97CC","#6A6599CC","#80796BCC",'lightgreen','red',
  #               'purple','tomato3','orange3','green','hotpink3',
  #               'honeydew1','grey8','tomato1','yellow','blue')
  color_new = c('#FFFFB3','#FB8072','#B3DE69',"#1597A5",'#BC80BD')
  taxonomy = data.frame(Kingdom=NA,Phylum=NA,Class=NA,
                        Order=NA,Family=NA,Genus=NA,Species=NA)
  for(i in 1:nrow(data)){
    tmptax = rep(NA,7)
    tmp = strsplit(as.character(data[i,ncol(data)]),";")[[1]]
    for(j in tmp){
      temp = substr(j,1,3)
      if(temp=="d__"){
        tmptax[1]=j#gsub("d__","",j)
      }else if(temp=="p__"){
        tmptax[2]=j
      }else if(temp=="c__"){
        tmptax[3]=j
      }else if(temp=="o__"){
        tmptax[4]=j
      }else if(temp=="f__"){
        tmptax[5]=j
      }else if(temp=="g__"){
        tmptax[6]=j
      }else if(temp=="s__"){
        tmptax[7]=j
      }
    }
    taxonomy = rbind(taxonomy,tmptax)
  }
  taxonomy = taxonomy[-1,]
  rownames(taxonomy) = as.character(data$taxid)
  
  data0 = data[,-c(1,ncol(data))]
  
  target=aggregate(.~taxonomy[,6],data0,function(x){return(sum(x,na.rm = TRUE))})
  target = target[!is.na(target[,1]),]
  rownames(target) = as.character(target[,1])
  target = target[,-1]
  target = target[,!duplicated(colnames(target))]
  target = t(target)
  distance = vegdist(target,method="bray")
  groupnew = sample$group[match(rownames(target),sample$samples)]
  df_anosim <- anosim(distance,groupnew,permutations = 999)
  num = length(unique(sort(sample[,2])))
  df1<-data.frame(x=df_anosim$class.vec,y=df_anosim$dis.rank)
  g <- ggplot(df1,aes(x=x,y=y))+
    stat_boxplot(geom = "errorbar", width=0.1,linewidth=0.8)+
    geom_boxplot(aes(fill=x), outlier.colour="white",size=0.5)+
    theme(text = element_text(size=50),
          panel.background =element_blank(), 
          axis.line=element_line(),
          legend.position="none")+
    scale_fill_manual(values=color_new[1:c(num+1)])+ #指定颜色
    ggtitle("Bray-Curtis Anosim")+
    # theme_prism(palette = "candy_bright",
    #             base_fontface = "plain",
    #             base_family = "serif", 
    #             base_size = 14,  
    #             base_line_size = 0.8, 
    #             axis_text_angle = 45)+
    theme(legend.position = 'none')+
    labs(x = paste("R=",round(df_anosim$statistic,2),", ","p=", round(df_anosim$signif,2)),
         y = "Rank of Distance (Bray_Curtis)")
  ggsave(paste(name,".Anosim.png",sep = ""), g, dpi = 300, height = 6,width = 9)
}

#PreNI vs PreI
sample1 = sample[sample$group=="Pre-NI" | sample$group=="Pre-I",]
target1 = target[as.character(sample1$samples),]
distance = vegdist(target1,method="bray")
df_anosim <- anosim(distance,sample1$group,permutations = 999)
df1<-data.frame(x=df_anosim$class.vec,y=df_anosim$dis.rank)
g <- ggplot(df1,aes(x=x,y=y))+
  stat_boxplot(geom = "errorbar", width=0.1,linewidth=0.8)+
  geom_boxplot(aes(fill=x), outlier.colour="white",size=0.5)+
  theme(text = element_text(size=50),
        panel.background =element_blank(), 
        axis.line=element_line(),
        legend.position="none")+
  scale_fill_manual(values=c('#FFFFB3',"#1597A5",'#BC80BD'))+ #指定颜色
  ggtitle("Bray-Curtis Anosim")+
  # theme_prism(palette = "candy_bright",
  #             base_fontface = "plain",
  #             base_family = "serif", 
  #             base_size = 14,  
  #             base_line_size = 0.8, 
  #             axis_text_angle = 45)+
  theme(legend.position = 'none')+
  labs(x = paste("R=",round(df_anosim$statistic,2),", ","p=", round(df_anosim$signif,2)),
       y = "Rank of Distance (Bray_Curtis)")
ggsave(paste(name,".preNI-I.Anosim.png",sep = ""), g, dpi = 300, height = 6,width = 9)


#PostNI vs PostI
sample1 = sample[sample$group=="Post-NI" | sample$group=="Post-I",]
target1 = target[as.character(sample1$samples),]
distance = vegdist(target1,method="bray")
df_anosim <- anosim(distance,sample1$group,permutations = 999)
df1<-data.frame(x=df_anosim$class.vec,y=df_anosim$dis.rank)
g <- ggplot(df1,aes(x=x,y=y))+
  stat_boxplot(geom = "errorbar", width=0.1,linewidth=0.8)+
  geom_boxplot(aes(fill=x), outlier.colour="white",size=0.5)+
  theme(text = element_text(size=50),
        panel.background =element_blank(), 
        axis.line=element_line(),
        legend.position="none")+
  scale_fill_manual(values=c('#FFFFB3','#FB8072','#B3DE69'))+ #指定颜色
  ggtitle("Bray-Curtis Anosim")+
  # theme_prism(palette = "candy_bright",
  #             base_fontface = "plain",
  #             base_family = "serif", 
  #             base_size = 14,  
  #             base_line_size = 0.8, 
  #             axis_text_angle = 45)+
  theme(legend.position = 'none')+
  labs(x = paste("R=",round(df_anosim$statistic,2),", ","p=", round(df_anosim$signif,2)),
       y = "Rank of Distance (Bray_Curtis)")
ggsave(paste(name,".PostNI-I.Anosim.png",sep = ""), g, dpi = 300, height = 6,width = 9)


#PreNI vs PostI
sample1 = sample[sample$group=="Pre-NI" | sample$group=="Post-I",]
target1 = target[as.character(sample1$samples),]
distance = vegdist(target1,method="bray")
df_anosim <- anosim(distance,sample1$group,permutations = 999)
df1<-data.frame(x=df_anosim$class.vec,y=df_anosim$dis.rank)
g <- ggplot(df1,aes(x=x,y=y))+
  stat_boxplot(geom = "errorbar", width=0.1,linewidth=0.8)+
  geom_boxplot(aes(fill=x), outlier.colour="white",size=0.5)+
  theme(text = element_text(size=50),
        panel.background =element_blank(), 
        axis.line=element_line(),
        legend.position="none")+
  scale_fill_manual(values=c('#FFFFB3','#FB8072','#BC80BD'))+ #指定颜色
  ggtitle("Bray-Curtis Anosim")+
  # theme_prism(palette = "candy_bright",
  #             base_fontface = "plain",
  #             base_family = "serif", 
  #             base_size = 14,  
  #             base_line_size = 0.8, 
  #             axis_text_angle = 45)+
  theme(legend.position = 'none')+
  labs(x = paste("R=",round(df_anosim$statistic,2),", ","p=", round(df_anosim$signif,2)),
       y = "Rank of Distance (Bray_Curtis)")
ggsave(paste(name,".preNI-postI.Anosim.png",sep = ""), g, dpi = 300, height = 6,width = 9)
