function quantitative_figures(root,output,which)
if nargin<3,which=[5 11 12];end
if ~isfolder(output),mkdir(output);end
ink=[23 53 74]/255; teal=[0 119 124]/255; orange=[183 66 17]/255;
muted=[99 121 134]/255; linecol=[182 201 209]/255; pale=[230 238 242]/255;
font='Times New Roman';k=fullfile(root,'results','rotations');d=fullfile(root,'results','combinations');
if ismember(5,which)
 c=readtable(fullfile(k,'classification.csv'),TextType='string');
 c=c(c.Cohort=="general"&c.Amplification==1,:);
 t=readtable(fullfile(k,'class_counts.csv'),TextType='string');
 t=t(t.Cohort=="general"&t.Amplification==1,:);
 x=readtable(fullfile(k,'window_data.csv'),TextType='string');
 z=readtable(fullfile(k,'class_transitions.csv'),TextType='string');
 z=z(z.Start_g==1&z.End_g==1,:);
 assert(height(t)==2&&height(x)==712&&height(c)==2688&&height(z)==16)
 f=canvas();a=panel(1);
 lo=sqrt(x.EntryLower.*x.EntryUpper);hi=sqrt(x.ExitLower.*x.ExitUpper);
 plot(a,[-2 3.5],[-2 3.5],'--','Color',muted,'LineWidth',.65);
 for j=1:2
  if j==1,m='o';cl=ink;else,m='d';cl=teal;end
  v=x.Class==j; hh(j)=plot(a,log10(lo(v)),log10(hi(v)),m,'MarkerEdgeColor',cl,'MarkerSize',2.6,'LineWidth',.55);
 end
 axis(a,[-2 3.45 -2 3.45]);set(a,'XTick',-2:3,'YTick',-2:3);
 xy(a,'log_{10} entry amplitude','log_{10} exit amplitude')
 lab(a,hh,{'Legs','Braces'});clear hh
 a=panel(2);
 [v,b]=curve(x.EntryUpper,x.ExitLower,3.05);
 [u,r]=curve(x.EntryLower,x.ExitUpper,3.05);
 h1=stairs(a,u,r,'Color',linecol,'LineWidth',1.45);
 h2=stairs(a,v,b,'Color',ink,'LineWidth',.78);
 axis(a,[0 3.05 0 240]);set(a,'XTick',0:.5:3,'YTick',0:50:200);
 for xx=[.755 1 2]
  yy=sum(x.EntryUpper<xx & x.ExitLower>xx);
  plot(a,xx,yy,'o','MarkerFaceColor',orange,'Color',orange,'MarkerSize',3.6);
  dx=.06;dy=11;if xx==.755,dx=-.30;dy=13;end
  text(a,xx+dx,yy+dy,num2str(yy),'FontName',font,'FontSize',8.25,'Color',orange,'HorizontalAlignment','left','FontWeight','bold');
 end
 xy(a,'Quadratic moment amplitude','Switching fields (of 1,344)');lab(a,[h1 h2],{'Outer count','Inner count'})
 a=panel(3);tc=zeros(8,2);
 for j=1:2
  for i=1:8
   tc(i,j)=sum(c.Amplitude==j&c.Template==i&c.FullCircle=="both");
  end
 end
 assert(isequal(sum(tc),[190 84]));
 hh=amplitude_bars(a,tc);axis(a,[.45 8.55 0 40]);set(a,'XTick',1:8,'YTick',0:10:40);
 xy(a,'Geometry template','Switching fields (of 168)');lab(a,hh,{'Unit amplitude','Double'});clear hh
 a=panel(4);names=["J" "both" "R" "band"];M=zeros(4);
 for i=1:4
  for j=1:4
   n=z.Fields(z.Start_class==names(i)&z.End_class==names(j));M(i,j)=n;
   weight=log10(1+n)/log10(1+max(z.Fields));
   cc=weight*teal+(1-weight)*[.965 .978 .98];tc=ink;lum=((cc+.055)/1.055).^2.4*[.2126 .7152 .0722].';if lum<.178,tc=[1 1 1];elseif lum<.35,tc=[0 0 0];end
   patch(a,j+[-.49 .49 .49 -.49],i+[-.48 -.48 .48 .48],cc,'EdgeColor','none');
   text(a,j,i,num2str(n),'FontName',font,'FontSize',9,'FontWeight','bold','Color',tc,'HorizontalAlignment','center');
  end
 end
 assert(sum(M,'all')==1344)
 axis(a,[.5 4.5 .5 4.5]);set(a,'XTick',1:4,'YTick',1:4,'YDir','reverse','XTickLabel',{'J only','Both','R only','Band'},'YTickLabel',{'J only','Both','R only','Band'},'YGrid','off','TickLength',[0 0]);
 xy(a,'Control at double amplitude','Control at unit amplitude')
 a=panel(5);v=[t.AtPlus120,t.AtMinus120,t.AtThree,t.Both].';
 hh=amplitude_bars(a,v);axis(a,[.5 4.5 0 220]);set(a,'XTick',1:4,'XTickLabel',{'+120°','−120°','Both','Full circle'},'YTick',0:50:200);
 indices(a,v);xy(a,'Rotations added to 0°','Switching fields (of 1,344)');lab(a,hh,{'Unit amplitude','Double'});clear hh
 a=panel(6);u=zeros(3,2);
 for j=1:2
  sub=c(c.Amplitude==j,:);new=sub.JointAtZero=="pass"&sub.JointAnyRotation=="violation";
  u(:,j)=[sum(sub.JointAtZero=="violation");sum(new & sub.FullCircle=="both");sum(new & sub.FullCircle~="both")];
 end
 assert(all(sum(u)==t.AnyRotationViolations.'));
 hh=amplitude_bars(a,u);axis(a,[.5 3.5 0 56]);set(a,'XTick',1:3,'XTickLabel',{'At 0°','New, switch','New, no switch'},'YTick',0:10:50);
 indices(a,u);xy(a,'Relation to the unrotated field','Fields above the joint threshold');lab(a,hh,{'Unit amplitude','Double'});clear hh
 saveplate(f,'Fig05')
end
if ismember(11,which)
 s=readtable(fullfile(d,'section_combinations.csv'),TextType='string');
 t=readtable(fullfile(d,'case_summary.csv'),TextType='string');
 e=readtable(fullfile(d,'one_group_edges.csv'),TextType='string');
 b=readtable(fullfile(d,'section_bounds.csv'),TextType='string');
 f=canvas();a=panel(1);
 t=t(t.Transition=="gained_pass",:);n=height(t);
 v=100*t.Feasible./t.Designs;
 bar(a,1:n,v,.68,'FaceColor',teal,'EdgeColor','none');axis(a,[.4 n+.6 0 65]);
 for i=1:n
  str=compose("%d/%d",t.Feasible(i),t.Designs(i));
  text(a,i,v(i)+2,str,'VerticalAlignment','middle','HorizontalAlignment','left','Rotation',90,'FontName',font,'FontSize',8,'Color',ink)
 end
 set(a,'XTick',1:n,'XTickLabel',string(t.CaseIndex),'YTick',0:20:60)
 xy(a,'Gain case','Feasible combinations (%)')
 a=panel(2);
 vals=zeros(2);outcomes=["pass","violation"];
 for i=1:2
  for j=1:2
   vals(i,j)=sum(e.From==outcomes(i)&e.To==outcomes(j));
  end
 end
 assert(sum(vals,'all')==841)
 h=bar(a,1:2,vals,'stacked','BarWidth',.56,'EdgeColor','none');h(1).FaceColor=teal;h(2).FaceColor=orange;h(2).EdgeColor=ink;h(2).LineWidth=.55;
 for i=1:2
  for j=1:2
   text(a,i,sum(vals(i,1:j))-.5*vals(i,j),num2str(vals(i,j)),'HorizontalAlignment','center','Color','w','FontName',font,'FontSize',8.25,'FontWeight','bold');
  end
 end
 axis(a,[.5 2.5 0 600]);set(a,'XTick',[1 2],'XTickLabel',{'Pass','Violation'},'YTick',0:150:600)
 xy(a,'Before one group moves to a11','One-group comparisons');lab(a,h,{'Pass after','Violation after'});
 a=panel(3);t=s(s.CaseIndex==34,:);v=t.Status=="pass";
 assert(height(t)==128&&sum(v)==52)
 u=t.GroupsAtA11+(2*double(v)-1)*.105;
 for j=[2 1]
  if j==1,sel=v;cc=teal;m='o';else,sel=~v;cc=orange;m='s';end
  hh(j)=plot(a,u(sel),t.Mass_kg(sel)/1000,m,'Color',cc,'MarkerSize',3.4,'LineWidth',.65);
 end
 [best,i]=min(t.Mass_kg(v));ids=find(v);assert(t.Mask(ids(i))==9);
 y=best/1000;plot(a,2.105,y,'d','MarkerSize',5,'MarkerFaceColor',ink,'MarkerEdgeColor',ink);
 plot(a,[2.16 2.48 3.9],[y-.2 656.95 656.95],'-','Color',ink,'LineWidth',.7);
 text(a,4.05,656.95,compose("%.3f t",y),'FontName',font,'FontSize',8.5,'Color',ink);
 axis(a,[-.39 7.4 656 669.35]);set(a,'XTick',0:7,'YTick',656:3:668)
 xy(a,'Groups at their a11 sections','Member mass in case 34 (t)');lab(a,hh,{'Pass','Violation'});clear hh
 a=panel(4);t=e(e.CaseIndex==34,:);v=zeros(7,2);
 for i=1:7
  w=t(t.Group==i+1,:);assert(height(w)==64)
  v(i,:)=[sum(w.From=="violation"&w.To=="pass") -sum(w.From=="pass"&w.To=="violation")];
 end
 for j=1:2
  if j==1,cc=teal;else,cc=orange;end
  hh(j)=bar(a,2:8,v(:,j),.61,'FaceColor',cc,'EdgeColor','none');
  for i=1:7
   u=v(i,j);if u==0,continue;end
   text(a,i+1,u+3.4*sign(u),num2str(abs(u)),'HorizontalAlignment','center','Color',cc,'FontName',font,'FontSize',8.25,'FontWeight','bold');
  end
 end
 axis(a,[1.45 8.55 -20 60]);set(a,'XTick',2:8,'YTick',[-15 0 15 30 45 60],'YTickLabel',{'−15','0','15','30','45','60'});
 xy(a,'Group switched to a11 in case 34','Passes gained or lost (of 64)');lab(a,hh,{'Gain','Loss'});clear hh
 a=panel(5);w=b(b.CaseIndex==34,:);names=["MemberEndStabilityEnvelope","S1Fatigue"];masks=[0,9,11,127];
 plot(a,[.6 4.4],[1 1]*1.00000001,'--','Color',muted,'LineWidth',.75);
 for j=1:2
  if j==1,cc=orange;m='s';else,cc=ink;m='o';end
  for i=1:numel(masks)
   q=w(w.Mask==masks(i)&w.Constraint==names(j),:);assert(height(q)==1)
   x=i+.095*(2*j-3);
   plot(a,[x x],[q.Lower q.Upper],'-','Color',cc,'LineWidth',1.3)
   plot(a,x+[-.053 .053],[1 1]*q.Lower,'-','Color',cc,'LineWidth',.8)
   plot(a,x+[-.053 .053],[1 1]*q.Upper,'-','Color',cc,'LineWidth',.8)
   hh(j)=plot(a,x,(q.Lower+q.Upper)/2,m,'Color',cc,'MarkerSize',4,'MarkerFaceColor',cc);
  end
 end
 axis(a,[.6 4.4 .985 1.020]);set(a,'XTick',1:4,'XTickLabel',{'None','2, 5','2, 3, 5','All seven'},'YTick',[.99 1 1.01 1.02]);
 xy(a,'Groups at their a11 sections in case 34','Demand ratio');lab(a,hh,{'Endpoint','Fatigue'});clear hh
 a=panel(6);
 fine=readtable(fullfile(d,'fatigue_resolution.csv'),TextType='string');
 q=fine(fine.CaseIndex==34,:);masks=[31 63;95 127];
 plot(a,[.72 2.28],[1 1]*1.00000001,'--','Color',muted,'LineWidth',.75);
 for i=1:2
  if i==1,cc=orange;m='s';else,cc=teal;m='o';end
  v=zeros(1,2);
  for j=1:2
   u=q(q.Mask==masks(i,j),:);assert(height(u)==1);v(j)=(u.FatigueHi+u.FatigueLo)*.5;
  end
  hh(i)=plot(a,[1 2],v,'-','Color',cc,'LineWidth',1.15,'Marker',m,'MarkerSize',4,'MarkerFaceColor',cc);
 end
 axis(a,[.72 2.28 .986 1.012]);set(a,'XTick',[1 2],'XTickLabel',{'a10 section','a11 section'},'YTick',[.99 .995 1 1.005 1.01])
 xy(a,'Group 7 in case 34','Fatigue ratio');lab(a,hh,{'Group 8 at a10','Group 8 at a11'});clear hh
 saveplate(f,'Fig11')
end
if ismember(12,which)
 q=fullfile(root,'results','structural_contrasts');o=fullfile(root,'results','ordered');
 v=readtable(fullfile(q,'fixed_designs.csv'),TextType='string');
 u=readtable(fullfile(q,'template_effects.csv'),TextType='string');
 x=readtable(fullfile(q,'exact_bootstrap_distribution.csv'),TextType='string');
 r=readtable(fullfile(q,'comparison.csv'),TextType='string');
 l=readtable(fullfile(o,'mass_order.csv'),TextType='string');
 y=readtable(fullfile(o,'popped.csv'),TextType='string');
 s=readtable(fullfile(d,'section_combinations.csv'),TextType='string');
 assert(height(s)==340 && height(v)==139 && height(l)==48 && height(y)==148);
 f=canvas();a=panel(1);cond=v(v.OtherSeven=="pass",:);cls=["pass","violation"];
 assert(height(cond)==125)
 for i=1:2
  for j=1:2
   n=sum(cond.Spatial==cls(i)&cond.Endpoint==cls(j));
   if i==j
    if i==1,cc=teal;else,cc=ink;end
    tc=[1 1 1];
   else,cc=[1 .928 .86];tc=ink;end
   patch(a,j+[-.494 .494 .494 -.494],i+[-.487 -.487 .487 .487],cc,'EdgeColor','none');
   text(a,j,i,num2str(n),'FontName',font,'FontSize',11,'FontWeight','bold','Color',tc,'HorizontalAlignment','center');
  end
 end
 axis(a,[.5 2.5 .5 2.5]);set(a,'XTick',1:2,'YTick',1:2,'YDir','reverse','XTickLabel',{'Pass','Fail'},'YTickLabel',{'Pass','Fail'},'YGrid','off','TickLength',[0 0]);
 xy(a,'Endpoint check','Spatial check')
 a=panel(2);nm=["a11-a10","a11-a01"];z=zeros(8,2);
 for j=1:2
  b=sortrows(u(u.Contrast==nm(j),:),'Template');z(:,j)=b.Net;assert(all(b.Losses==0))
 end
 assert(isequal(sum(z),[10 23]));
 hh=pairbar(a,z);axis(a,[.45 8.55 0 5.1]);set(a,'XTick',1:8,'YTick',0:5)
 xy(a,'Geometry template','Gains (of six geometries)');lab(a,hh,{'a11 vs a10','a11 vs a01'});clear hh
 a=panel(3);
 for j=1:2
  b=sortrows(x(x.Contrast==nm(j),:),'Difference_pp');
  assert(sum(b.OrderedResampleCount)==8^8)
  if j==1,cc=ink;m='o';else,cc=teal;m='d';end
  hh(j)=plot(a,b.Difference_pp,100*b.Probability,'LineStyle','none','Marker',m,'MarkerSize',3.2,'MarkerFaceColor',cc,'MarkerEdgeColor',cc,'LineWidth',.5);
 end
 axis(a,[-1.6 69 -.55 12]);set(a,'XTick',0:10:60,'YTick',0:3:12);
 xy(a,'Paired change in pass rate (pp)','Resampling probability (%)');lab(a,hh,{'a11 vs a10','a11 vs a01'});clear hh
 a=panel(4);z=zeros(6,2);
 for i=2:7
  b=l(l.ChangedGroups==i,:);z(i-1,:)=[sum(b.AllNew),sum(b.NewChecks)];
 end
 assert(isequal(sum(z),[270 90]));
 hh=pairbar(a,z);axis(a,[.45 6.55 0 145]);set(a,'XTick',1:6,'XTickLabel',string(2:7),'YTick',0:30:120)
 indices(a,z);xy(a,'Groups with two section choices','New structural analyses');lab(a,hh,{'Exhaustive','Mass order'});clear hh
 a=panel(5);b=sortrows(s(s.CaseIndex==34,:),{'Mass_kg','Mask'});yy=y(y.CaseIndex==34,:);
 assert(all(yy.Mask==b.Mask(1:height(yy))) && height(yy)==29);
 w=b.Status=="pass";idx=(1:height(b)).';mass=b.Mass_kg/1e3;
 k=find(w,1);ms=r.SingleMass_kg(r.Geometry==34);
 if isstring(ms),ms=str2double(ms);end
 [gap,iz]=min(abs(mass-ms/1e3));assert(gap<1e-7);
 plot(a,[k k],[656 mass(k)],':','Color',orange,'LineWidth',.9);
 hh(1)=plot(a,idx(~w),mass(~w),'x','Color',muted,'MarkerSize',3.1,'LineWidth',.55);
 hh(2)=plot(a,idx(w),mass(w),'o','Color',teal,'MarkerFaceColor',teal,'MarkerSize',2.6,'LineWidth',.5);
 plot(a,[k iz],mass([k iz]),'d','Color',orange,'MarkerFaceColor',orange,'MarkerSize',5.3);
 text(a,k-6,mass(k)+1.55,'First pass','Color',orange,'FontName',font,'FontSize',8.6,'HorizontalAlignment','center');
 text(a,iz-9,mass(iz)+.25,'Best single','Color',orange,'FontName',font,'FontSize',8.6,'HorizontalAlignment','right');
 axis(a,[-1.5 130 656 669]);set(a,'XTick',[1 29 64 96 128],'YTick',656:3:668)
 xy(a,'Mass rank in case 34','Mass (t)');lab(a,hh,{'Fail','Pass'});clear hh
 a=panel(6);mm=sum(r.Minima);counts=readtable(fullfile(q,'ordered_counts.csv'));
 nc=[0 sum(r.SingleChecks) sum(r.SortedChecks) sum(counts.BelowIncumbent) sum(r.AllChecks)];ny=[sum(r.ParentGap_kg==0) sum(r.SingleGap_kg==0) mm mm mm];
 assert(isequal(nc,[0 21 90 196 270])&&isequal(ny,[39 41 42 42 42]));
 words={'Parents','Single restorations','Mass order','Parent bound','Exhaustive'};cc=[ink;ink;teal;orange;ink];markers={'s','^','d','v','o'};
 for j=1:5
  plot(a,nc(j),ny(j),markers{j},'Color',cc(j,:),'MarkerSize',5.2,'MarkerFaceColor',cc(j,:),'LineWidth',.6)
  dx=[9 8 0 0 2];dy=[0 0 .34 -.37 .34];hal={'left','left','center','center','right'};
  text(a,nc(j)+dx(j),ny(j)+dy(j),words{j},'FontSize',8.45,'FontName',font,'Color',cc(j,:),'HorizontalAlignment',hal{j});
 end
 axis(a,[-9 284 38.65 42.7]);set(a,'XTick',[0 21 90 196 270],'YTick',39:42)
 xy(a,'New structural analyses','Paired minima recovered (of 42)')
 saveplate(f,'Fig12')
end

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
 function h=amplitude_bars(a,mat)
  h=pairbar(a,mat);h(1).FaceColor=teal;h(2).FaceColor=[1 .83 .70];h(2).EdgeColor=orange;h(2).LineWidth=.58;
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
 function [pts,cnt]=curve(low,high,xmax)
  pts=unique([0;low(low<xmax);high(high<xmax);xmax]);
  cnt=sum((low<=pts.')&(high>pts.'),1);
 end
 function saveplate(f,id)
  f.PaperUnits='centimeters';p=f.Position;f.PaperSize=p(3:4);f.PaperPosition=[0 0 p(3:4)];f.PaperPositionMode='manual';
  uistack(findall(f,'Type','legend'),'top');drawnow;
  print(f,fullfile(output,[id '.pdf']),'-dpdf','-painters');
  print(f,fullfile(output,[id '.emf']),'-dmeta','-painters');
  f.Name=id;f.NumberTitle='off';f.FileName='';savefig(f,fullfile(output,[id '.fig']));close(f);
 end
end
