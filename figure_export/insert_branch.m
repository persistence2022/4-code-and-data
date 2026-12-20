function insert_branch(ax)
ink = [23 53 74]/255;
teal = [0 119 124]/255;
orange = [203 83 29]/255;
slate = [99 121 134]/255;
coords=[.015 .0125 .970 .195;.015 .340 .4575 .320;.5275 .340 .4575 .320;.015 .7925 .970 .195];
names={'Field selection + screening',{'Strict violation','Reject'},{'Otherwise','Run BR check'},'Joint decision on C1, C2 and C5'};
colors=[teal;orange;slate;teal];
hold(ax,'on');
set(ax,'XLim',[0 1],'YLim',[0 1],'YDir','normal','XDir','normal','Visible','off');
for i=1:4
    p=coords(i,:);c=colors(i,:);
    rectangle(ax,'Position',[p(1),1-p(2)-p(4),p(3),p(4)],'FaceColor',.92+.08*c,'EdgeColor',c,'LineWidth',.8,'Tag',sprintf('Flow.frame%d',i));
    text(ax,p(1)+p(3)/2,1-p(2)-p(4)/2,names{i},'HorizontalAlignment','center','VerticalAlignment','middle','FontName','Times New Roman','FontSize',8.4,'FontWeight','normal','Interpreter','none','Color',ink,'Tag',sprintf('Flow.label%d',i));
end
for j=1:2
    x=[.24375 .75625];x=x(j);c=colors(j+1,:);
    for span=[.2075 .660;.340 .7925]
        y1=1-span(1);y2=1-span(2)+.003;
        line(ax,[x x],[y1 y2+.034],'Color',c,'LineWidth',.9,'Tag','Flow.stem');
        patch(ax,[x-.012 x+.012 x],[y2+.052 y2+.052 y2],c,'EdgeColor','none','Tag','Flow.tip');
    end
end
end
