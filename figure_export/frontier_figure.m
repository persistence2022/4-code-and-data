function frontier_figure(root,output)
if ~isfolder(output),mkdir(output);end
ink=[23 53 74]/255;teal=[0 119 124]/255;orange=[183 66 17]/255;
muted=[90 110 124]/255;pale=[230 238 242]/255;font='Times New Roman';
d=fullfile(root,'results','towers');
a=readtable(fullfile(d,'mass_capacity.csv'));t=readtable(fullfile(d,'frontiers.csv'));
assert(height(a)==152&&height(t)==42&&sum(a.Efficient)==57)
f=figure('Units','centimeters','Position',[1 1 17.4 16.55],'Visible','off','Color','w','Renderer','painters','InvertHardcopy','off','DefaultAxesFontName',font,'DefaultTextFontName',font);
ax=panel(1);sel=t.Feasible>1;u=t(sel,:);n=height(u);assert(n==14);
for k=1:n
 plot(ax,[k k],log2([u.Efficient(k) u.Feasible(k)]),'-','LineWidth',1,'Color',[.64 .73 .77])
end
h(1)=plot(ax,1:n,log2(u.Feasible),'o','Color',ink,'MarkerSize',6.8,'LineWidth',.9);
h(2)=plot(ax,1:n,log2(u.Efficient),'d','Color',teal,'MarkerFaceColor',teal,'MarkerSize',3.6,'LineWidth',.7);
axis(ax,[.35 n+.65 -.38 6.65]);
set(ax,'XTick',1:n,'XTickLabel',string(u.CaseIndex),'YTick',0:6,'YTickLabel',string(2.^(0:6)))
xy(ax,'Case','Assignments');lab(ax,h,{'Feasible','Nondominated'});clear h
ax=panel(2);w=t(t.ParentGain==1,:);assert(isequal(w.CaseIndex,[16 20 24 30 34]'));
x=(w.BestMass_kg-w.ParentMass_kg)/1000;
y=100*(w.BestLower./w.ParentLower-1);
plot(ax,[0 0],[-.52 10.3],':','Color',muted,'LineWidth',.9);
for k=1:5
 if x(k)<0,c=teal;mk='o';else,c=orange;mk='d';end
 plot(ax,x(k),y(k),mk,'MarkerFaceColor',c,'MarkerEdgeColor',c,'MarkerSize',4.3);
end
xx=[-1.90,1.11,-2.67,.24,-5.52];yy=[3.6,2.37,8.98,1.26,1.9];
for k=1:5
 if k==1||k==2||k==4
  plot(ax,[x(k) xx(k)+.11],[y(k)+.24 yy(k)-.42],'-','Color',muted,'LineWidth',.55)
 end
 text(ax,xx(k),yy(k),num2str(w.CaseIndex(k)),'Color',ink,'FontName',font,'FontSize',8.35,'FontWeight','bold')
end
axis(ax,[-5.9 1.86 -.52 10.3]);set(ax,'XTick',-5:1:1,'YTick',0:2:10)
h(1)=plot(ax,nan,nan,'o','MarkerFaceColor',teal,'Color',teal,'MarkerSize',4.3);
h(2)=plot(ax,nan,nan,'d','MarkerFaceColor',orange,'Color',orange,'MarkerSize',4.3);
xy(ax,'Mass change from best parent (t)','Increase in limit (%)');lab(ax,h,{'Lighter','Heavier'});clear h
cases=[16 20 24 34];
windows=[.505 .543 -.24 2.35;1.40 1.56 -.28 2.72;.825 1.37 -.26 3.4;2.05 2.107 -.67 9.32];
xt={.51:.01:.54,1.40:.04:1.56,.9:.1:1.3,2.05:.01:2.10};
yt={0:.5:2,0:.5:2.5,0:1:3,0:2:8};
for k=1:4
 ax=panel(k+2);w=a(a.CaseIndex==cases(k),:);
 z=w(w.Efficient==1,:);other=w(w.Efficient==0,:);parents=w(w.Parent==1,:);
 assert(all(diff(z.Lower)>0));
 h(1)=stairs(ax,[windows(k,1);z.Lower],[z.AddedMass_kg;z.AddedMass_kg(end)]/1000,'-','LineWidth',1.05,'Color',teal);
 h(2)=plot(ax,other.Lower,other.AddedMass_kg/1000,'o','Color',muted,'MarkerSize',3.2,'MarkerFaceColor','w','LineWidth',.72);
 plot(ax,z.Lower,z.AddedMass_kg/1000,'o','MarkerFaceColor',teal,'MarkerEdgeColor',teal,'MarkerSize',3.4);
 h(3)=plot(ax,parents.Lower,parents.AddedMass_kg/1000,'d','Color',orange,'MarkerSize',7.75,'LineWidth',1);
 axis(ax,windows(k,:));set(ax,'XTick',xt{k},'YTick',yt{k})
 xy(ax,['Amplitude limit in case ' num2str(cases(k))],'Added mass (t)');
 lab(ax,h,{'Minimum','Dominated','Parent'});clear h
end
id='FigS12';
f.PaperUnits='centimeters';p=f.Position;f.PaperSize=p(3:4);f.PaperPosition=[0 0 p(3:4)];f.PaperPositionMode='manual';
uistack(findall(f,'Type','legend'),'top');drawnow;
print(f,fullfile(output,[id '.pdf']),'-dpdf','-painters');
print(f,fullfile(output,[id '.emf']),'-dmeta','-painters');
f.Name=id;f.NumberTitle='off';f.FileName='';savefig(f,fullfile(output,[id '.fig']));close(f);
 function aa=panel(no)
  pos=[.078+.482*mod(no-1,2) .731-.329*floor((no-1)/2) .401 .214];
  aa=axes('Parent',f,'Position',pos,'Box','off','FontName',font,'FontSize',8.25,'LineWidth',.62,'TickDir','out','TickLength',[.010 .010],'XColor',ink,'YColor',ink,'GridColor',pale,'GridAlpha',1,'YGrid','on','Layer','bottom','TickLabelInterpreter','none');
  hold(aa,'on');
  text(aa,0,1.096,['(' char(96+no) ')'],'Units','normalized','HorizontalAlignment','left','VerticalAlignment','middle','FontName',font,'FontSize',11,'FontWeight','bold','Color','k','Clipping','off');
 end
 function xy(aa,str1,str2)
  xlabel(aa,str1,'FontName',font,'FontSize',9,'Color',ink);ylabel(aa,str2,'FontName',font,'FontSize',9,'Color',ink)
  aa.XTickLabelRotation=0;
 end
 function lab(aa,hnd,words)
  obj=legend(aa,hnd,words,'FontName',font,'FontSize',8.2,'TextColor',ink,'Orientation','horizontal','Location','none','Box','off','AutoUpdate','off','Interpreter','none');
  obj.ItemTokenSize=[10 6];obj.Units='normalized';drawnow;
  side=aa.Position;tmp=obj.Position;tmp(1)=side(1)+side(3)-tmp(3)+.001;tmp(2)=side(2)+side(4)*1.096-tmp(4)*.5;obj.Position=tmp;
 end
end
