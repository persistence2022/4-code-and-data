function moment_figure(root,output)
if ~isfolder(output),mkdir(output);end
ink=[23 53 74]/255;teal=[0 119 124]/255;orange=[183 66 17]/255;
muted=[99 121 134]/255;pale=[230 238 242]/255;font='Times New Roman';
d=fullfile(root,'results','rotations');
x=readtable(fullfile(d,'moment_ratios.csv'),TextType='string',VariableNamingRule='preserve');
z=readtable(fullfile(d,'moment_scale_by_template.csv'),TextType='string',VariableNamingRule='preserve');
q=readtable(fullfile(d,'moment_scale_counts.csv'),TextType='string',VariableNamingRule='preserve');
assert(height(x)==1344&&height(z)==16&&height(q)==20);
colors=[ink;teal];markers={'o','d'};pattern={'-','--'};cl={'Legs','Braces'};
base=x.UnitStatus=="switch";same=x.Ratio100=="switch";alt=x.FrobeniusStatus=="switch";
assert(isequal([sum(base) sum(same) sum(alt) sum(x.Orthogonal)],[190 513 539 392]));
f=canvas();a=panel(1);
plot(a,[0 0],[0 100],':','Color',muted,'LineWidth',.75)
mat=zeros(4,2);tot=zeros(3,2);y=zeros(8,2);gap=zeros(8,3);
levels=[50 75 90 100 110 125 150 200];
for j=1:2
 sel=x.MemberClass==j;v=log10(sort(x.OriginalRatio(sel)));assert(height(v)==672)
 h(j)=stairs(a,[v(1);v],(0:672)'/6.72,pattern{j},'Color',colors(j,:),'LineWidth',1.05);
 m=log10(median(x.OriginalRatio(sel)));
 plot(a,m,50,markers{j},'MarkerSize',4.7,'MarkerFaceColor','w','MarkerEdgeColor',colors(j,:),'LineWidth',.95)
 b=q(q.MemberClass==j & q.Contrast=="UnitStatus",:);
 mat(:,j)=[b.below;b.("switch");b.above;b.floor];
 tot(:,j)=[sum(sel&base);sum(sel&same);sum(sel&alt)];
 for k=1:numel(levels)
  y(k,j)=sum(sel&x.(['Ratio' num2str(levels(k))])=="switch");
 end
 b=sortrows(z(z.MemberClass==j,:),'Template');
 gap=gap+(2*j-3)*[b.Original b.EqualPeak b.EqualFrobenius];
end
axis(a,[-3.5 2.5 0 105]);set(a,'XTick',-3:2,'YTick',0:25:100)
xy(a,'log_{10} (interior / peak end moment)','Cumulative share (%)');lab(a,h,cl);clear h
a=panel(2);h=pairbar(a,mat);
axis(a,[.45 4.55 0 430]);set(a,'XTick',1:4,'XTickLabel',{'Below','Inside','Above','Excluded'},'YTick',0:100:400)
indices(a,mat);xy(a,'Window position at unit amplitude','Fields (of 672)');lab(a,h,cl);clear h
a=panel(3);
plot(a,[1 1],[0 300],':','Color',muted,'LineWidth',.75)
for j=1:2
 h(j)=plot(a,levels/100,y(:,j),pattern{j},'Color',colors(j,:),'LineWidth',.87,'Marker',markers{j},'MarkerSize',3.75,'MarkerFaceColor',colors(j,:),'MarkerEdgeColor','w');
end
text(a,1.015,294,'259','FontName',font,'FontSize',8.3,'HorizontalAlignment','left','Color',teal)
text(a,.977,217,'254','FontName',font,'FontSize',8.3,'HorizontalAlignment','right','Color',ink)
axis(a,[.44 2.06 -12 315]);set(a,'XTick',.5:.25:2,'YTick',0:75:300)
xy(a,'Prescribed interior / peak end moment','Switching fields (of 672)');lab(a,h,cl);clear h
a=panel(4);
h=pairbar(a,tot);axis(a,[.45 3.55 0 326]);set(a,'XTick',1:3,'XTickLabel',{'Original','Peak','Frobenius'},'YTick',0:75:300)
indices(a,tot);xy(a,'Reference for moment scaling','Switching fields (of 672)');lab(a,h,cl);clear h
a=panel(5);
plot(a,[.48 8.52],[0 0],'-','Color',muted,'LineWidth',.65)
for i=1:8
 plot(a,[i i],gap(i,1:2),'-','Color',[158 179 190]/255,'LineWidth',1.3)
end
h(1)=plot(a,1:8,gap(:,1),'o','LineWidth',.85,'Color',teal,'MarkerSize',4,'MarkerFaceColor',teal);
h(2)=plot(a,1:8,gap(:,2),'s','LineWidth',.85,'Color',orange,'MarkerSize',4.6,'MarkerFaceColor','w');
axis(a,[.48 8.52 -34 40]);set(a,'XTick',1:8,'YTick',-30:15:30)
xy(a,'Geometry template','Switch count difference');lab(a,h,{'Original','Peak'});clear h
a=panel(6);
jonly=x.ReleasePattern==110;
both=x.ReleasePattern==10000110;
sub=[jonly both&x.Orthogonal==0 both&x.Orthogonal==1];
n=sum(sub,1);assert(isequal(n,[196 84 392])&&all(sum(sub,2)==(x.MemberClass==2)));
bcounts=[sum(sub&base,1);sum(sub&same,1)]';
g=100*bcounts./n';
h=bar(a,1:3,g,.90,'EdgeColor','none');h(1).FaceColor=teal;
h(2).FaceColor=[1 .83 .70];h(2).EdgeColor=orange;h(2).LineWidth=.58;
axis(a,[.45 3.55 0 87]);set(a,'XTick',1:3,'XTickLabel',{'One end','Two, mixed','Two, orthog.'},'YTick',0:20:80);
for i=1:3
 for j=1:2
  text(a,i+.145*(2*j-3),g(i,j)+4,sprintf('%.1f',g(i,j)),'Color',ink,'FontName',font,'FontSize',8.1,'HorizontalAlignment','center');
 end
end
xy(a,'Released ends and moment orientation','Switching braces (%)');lab(a,h,{'Original','Peak'});
saveplate(f,'FigS11')


 function f=canvas()
  f=figure('Units','centimeters','Position',[1 1 17.4 17.9],'Visible','off','Color','w','Renderer','painters','InvertHardcopy','off','DefaultAxesFontName',font,'DefaultTextFontName',font);
 end
 function a=panel(n)
  pos=[.078+.482*mod(n-1,2) .731-.329*floor((n-1)/2) .401 .214];
  a=axes('Parent',f,'Position',pos,'Box','off','FontName',font,'FontSize',8.25,'LineWidth',.62,'TickDir','out','TickLength',[.010 .010],'XColor',ink,'YColor',ink,'GridColor',pale,'GridAlpha',1,'YGrid','on','Layer','bottom','TickLabelInterpreter','none');
  hold(a,'on');
  text(a,0,1.096,['(' char(96+n) ')'],'Units','normalized','HorizontalAlignment','left','VerticalAlignment','middle','FontName',font,'FontSize',11,'FontWeight','bold','Color','k','Clipping','off');
 end
 function xy(a,str1,str2)
  xlabel(a,str1,'FontName',font,'FontSize',9,'Color',ink);ylabel(a,str2,'FontName',font,'FontSize',9,'Color',ink)
  a.XTickLabelRotation=0;
 end
 function lab(a,h,words)
  obj=legend(a,h,words,'FontName',font,'FontSize',8.25,'TextColor',ink,'Orientation','horizontal','Location','none','Box','off','AutoUpdate','off','Interpreter','none');
  obj.ItemTokenSize=[11 6];obj.Units='normalized';drawnow;
  side=a.Position;tmp=obj.Position;tmp(1)=side(1)+side(3)-tmp(3)+.001;tmp(2)=side(2)+side(4)*1.096-tmp(4)*.5;obj.Position=tmp;
 end
 function h=pairbar(a,mat)
  h=bar(a,1:size(mat,1),mat,.90,'EdgeColor','none');h(1).FaceColor=ink;h(2).FaceColor=teal;
 end
 function indices(a,mat)
  ran=diff(a.YLim);
  for ii=1:size(mat,1)
   for jj=1:2
    text(a,ii+.145*(2*jj-3),mat(ii,jj)+.05*ran,num2str(mat(ii,jj)),'Color',ink,'FontName',font,'FontSize',8.1,'HorizontalAlignment','center');
   end
  end
 end
 function saveplate(f,id)
  f.PaperUnits='centimeters';p=f.Position;f.PaperSize=p(3:4);f.PaperPosition=[0 0 p(3:4)];f.PaperPositionMode='manual';
  uistack(findall(f,'Type','legend'),'top');drawnow;
  print(f,fullfile(output,[id '.pdf']),'-dpdf','-painters');
  print(f,fullfile(output,[id '.emf']),'-dmeta','-painters');
  f.Name=id;f.NumberTitle='off';f.FileName='';savefig(f,fullfile(output,[id '.fig']));close(f);
 end
end
