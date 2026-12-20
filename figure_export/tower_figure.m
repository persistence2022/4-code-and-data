function tower_figure(root,output)
if ~isfolder(output),mkdir(output);end
ink=[23 53 74]/255;teal=[0 119 124]/255;orange=[183 66 17]/255;
muted=[99 121 134]/255;pale=[230 238 242]/255;font='Times New Roman';
d=fullfile(root,'results','towers');
read=@(name)readtable(fullfile(d,[name '.csv']),TextType='string',VariableNamingRule='preserve');
x=read('directional_radius');q=read('geometry_limits');w=read('radius_changes');
r=read('rotation_traces');cross=read('unit_crossings');
assert(height(x)==152&&height(q)==42&&height(w)==243&&height(cross)==4)
assert(sum(x.AtUnit=="pass")==104 && sum(q.FullPass1)==29)
f=canvas();a=panel(1);
plot(a,[1 1],[-4 104],':','Color',muted,'LineWidth',.75);
cc=[ink;teal];ls={'-','--'};mk={'o','d'};
for j=1:2
 if j==1,v=x.Lower;else,v=q.HighestLimit;end
 n=length(v);
 h(j)=stairs(a,[0;sort(v);2.55],100*[n:-1:0 0]'/n,ls{j},'Color',cc(j,:),'LineWidth',1.02);

end
plot(a,[1.035 1.245],[70 81],'-','Color',muted,'LineWidth',.57)
text(a,1.26,87,'104 of 152','FontSize',8.2,'FontName',font,'Color',ink);
text(a,1.26,77,'29 of 42','FontSize',8.2,'FontName',font,'Color',teal);
axis(a,[0 2.55 -4 104]);set(a,'XTick',0:.5:2.5,'YTick',0:25:100);
xy(a,'Amplitude multiplier','Retained (%)');lab(a,h,{'152 designs','42 geometries'});clear h
a=panel(2);
m=42-[sum(q.SelectedPass1) sum(q.FullPass1);sum(q.SelectedPass2) sum(q.FullPass2)];
h=pairbar(a,m);axis(a,[.45 2.55 0 43]);set(a,'XTick',1:2,'XTickLabel',{'Unit','Double'},'YTick',0:10:40);
indices(a,m);xy(a,'Amplitude in a11','Violations (of 42)');lab(a,h,{'Two members','All members'});clear h
a=panel(3);
list=unique(w.CaseIndex);
plus=histcounts(w.CaseIndex(w.Direction=="rise"),[list-.5;max(list)+.5])';
minus=histcounts(w.CaseIndex(w.Direction=="fall"),[list-.5;max(list)+.5])';
assert(sum(plus)==118&&sum(minus)==125);
n=length(list);
h(1)=bar(a,1:n,plus,.67,'EdgeColor','none','FaceColor',teal);
h(2)=bar(a,1:n,-minus,.67,'EdgeColor','none','FaceColor',orange);
axis(a,[.45 n+.55 -69 110]);set(a,'XTick',1:n,'XTickLabel',string(list),'YTick',-50:25:100);
for i=1:n
 if plus(i)>0,number(a,i,plus(i)+9,num2str(plus(i)),teal);end
 if minus(i)>0,number(a,i,-minus(i)-9,num2str(minus(i)),orange);end
end
xy(a,'Case','One-group comparisons');lab(a,h,{'Higher limit','Lower limit'});clear h
a=panel(4);

delta=.5*(w.UpperShift+w.LowerShift);
for j=1:2
 if j==1,sel=delta>0;co=teal;else,sel=delta<0;co=orange;end
 h(j)=plot(a,w.AddedMass_kg(sel)*.001,log10(abs(delta(sel))),mk{j},'Color',co,'LineWidth',.75,'MarkerSize',3.4);
end
for i=[10 24]
 j=w.CaseIndex==i & (w.LightAtUnit~=w.HeavyAtUnit);
 assert(sum(j)==1);
 xx=w.AddedMass_kg(j)*.001;yy=log10(abs(delta(j)));
 if i==10,yy2=.32;xx2=1.70;else,yy2=.32;xx2=xx;end
 plot(a,[xx xx2],[yy+.14 yy2],'-','Color',muted,'LineWidth',.65);
 text(a,xx2+.075,yy2,['Case ' num2str(i)],'Color',ink,'FontName',font,'FontSize',8.15,'HorizontalAlignment','left');
end
axis(a,[-.2 5.43 -6.1 .77]);set(a,'XTick',0:1:5,'YTick',-6:1:0)
xy(a,'Mass added in one group (t)','log_{10} |change in limit|');lab(a,h,{'Higher limit','Lower limit'});clear h
for column=1:2
 a=panel(4+column);ids=[10 24];ci=ids(column);
 tau=1.00000001;
 plot(a,[0 360],[tau tau],'--','Color',orange,'LineWidth',.82)
 for j=1:2
  typ=["Light" "Heavy"];
  sel=r.CaseIndex==ci & r.MassRank==typ(j);
  v=cross(cross.CaseIndex==ci & cross.MassRank==typ(j),:);
  assert(sum(sel)==361&&height(v)==1)
  h(j)=plot(a,r.Phi_deg(sel),r.Interaction(sel),ls{j},'Color',cc(j,:),'LineWidth',1.06);
  plot(a,v.Phi_deg,v.Rotated,mk{j},'MarkerSize',3.9,'MarkerEdgeColor',cc(j,:),'MarkerFaceColor',cc(j,:),'LineWidth',.82)
  number(a,v.Phi_deg,v.Rotated+(3-2*j)*(.0079*(ci==10)-.0102*(ci==24)),sprintf('%.4f',v.Rotated),cc(j,:));
  labels{j}=sprintf('%d %c %d',v.Diameter_mm,char(215),v.Thickness_mm);
 end
 if ci==10,axis(a,[0 360 .917 1.015]);set(a,'YTick',.92:.02:1);else,axis(a,[0 360 .906 1.034]);set(a,'YTick',.92:.02:1.02);end
 set(a,'XTick',0:60:360);
 xy(a,['Relative rotation (' char(176) ')'],sprintf('Interaction in case %d',ci));
 lab(a,h,labels);clear h
end
saveplate(f,'Fig13')
 function number(a,x,y,lab,col)
  text(a,x,y,lab,'Color',col,'FontSize',8.15,'FontName',font,'HorizontalAlignment','center');
 end


 function f=canvas()
  f=figure('Units','centimeters','Position',[1 1 17.4 16.8],'Visible','off','Color','w','Renderer','painters','InvertHardcopy','off','DefaultAxesFontName',font,'DefaultTextFontName',font);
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
