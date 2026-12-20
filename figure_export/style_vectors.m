function style_vectors(sourceRoot,outputRoot,selected)
if nargin<3, selected=strings(0);end
sourceRoot=string(sourceRoot);outputRoot=string(outputRoot);
assert(~strcmpi(char(java.io.File(sourceRoot).getCanonicalPath()),char(java.io.File(outputRoot).getCanonicalPath())))
ink=[23 53 74]/255; teal=[0 119 124]/255; orange=[183 66 17]/255; slate=[69 95 112]/255;
for section=["Main","Supplementary"]
    ff=dir(fullfile(sourceRoot,section,'*.fig')); dest=fullfile(outputRoot,section);
    if ~isfolder(dest),mkdir(dest);end
    for i=1:numel(ff)
        [~,id]=fileparts(string(ff(i).name));
        if ~isempty(selected)&&~any(id==selected),continue;end
        assert(~isfile(fullfile(dest,id+".fig")),'Use a fresh output folder.')
        f=openfig(fullfile(ff(i).folder,ff(i).name),'new','invisible');
        safe=onCleanup(@()close(f));
        f.Renderer='painters';f.InvertHardcopy='off';f.Color='white';
        f.Name=char(id);f.NumberTitle='off';f.FileName='';
        f.Units='centimeters';wh=f.Position(3:4);
        f.PaperUnits='centimeters';f.PaperSize=wh;
        f.PaperPosition=[0 0 wh];f.PaperPositionMode='manual';
        axesList=findall(f,'type','axes'); tags="";
        if id=="FigS16",delete(findall(f,'Type','legend'));end
        for ax=axesList'
            ts=findall(ax,'type','text');inset='';
            for t=ts'
                if ischar(t.String)&&~isempty(regexp(t.String,'^\([a-i]\)$','once'))
                    inset=t.String(2);tags=tags+inset;
                    t.FontName='Times New Roman';t.FontSize=11;t.FontWeight='bold';t.Color=ink;
                end
            end
            assert(numel(inset)==1 && (isempty(ax.Title.String) || isequal(ax.Title.String,['(' inset ')'])))
            ax.FontName='Times New Roman';ax.LineWidth=.70;
            ax.XColor=ink;ax.YColor=ink;
            ax.GridColor=[.865 .902 .918];ax.GridAlpha=1;
            ax.XLabel.Color=ink;ax.YLabel.Color=ink;
            for h=ax.Children'
                if strcmp(h.Type,'hggroup'),continue;end
                for att={'Color','MarkerEdgeColor','MarkerFaceColor','EdgeColor','FaceColor'}
                    key=att{1};
                    if ~isprop(h,key),continue;end
                    original=h.(key);
                    if isnumeric(original)&&numel(original)==3
                        rgb=round(255*reshape(original,1,3));
                        if isequal(rgb,[99 121 134]) || isequal(rgb,[90 110 124])
                            h.(key)=slate;
                        end
                    end
                end
                switch h.Type
                    case 'constantline'
                        h.LineWidth=.8;
                    case 'bar'
                        h.LineWidth=.55;
                    case {'line','stair','stem'}
                        if strcmp(h.LineStyle,'none')
                            if h.LineWidth<.7,h.LineWidth=.65;end
                        elseif h.LineWidth>=1 && h.LineWidth<=1.45
                            h.LineWidth=1.2;
                        elseif h.LineWidth>=.56 && h.LineWidth<1
                            h.LineWidth=.8;
                        end
                end
                if isprop(h,'DisplayName')
                    key=string(h.DisplayName);
                    if id=="Fig04"&&inset=='c'&&strcmp(h.Type,'scatter')
                        if key=="a10",h.Marker='s';h.MarkerFaceColor=orange;
                        elseif key=="a11",h.Marker='o';h.MarkerFaceColor=teal;end
                    end
                    if id=="Fig05"&&inset=='f'&&strcmp(h.Type,'line')
                        if key=="Group 8 at a10",h.LineStyle='--';h.Marker='s';
                        elseif key=="Group 8 at a11",h.LineStyle='-';h.Marker='o';end
                    end
                end
            end
            if id=="FigS10" && inset=='b'
                ax.XTickLabel=strrep(ax.XTickLabel,'Not pass','Fail');
                ax.YTickLabel=strrep(ax.YTickLabel,'Not pass','Fail');
            end
            if id=="FigS11" && inset=='f'
                ax.XTickLabel=strrep(ax.XTickLabel,'Two, orthog.','Two, orthogonal');
            end
            if id=="FigS11" && any(inset=='ac')
                g=ax.Legend;g.Units='normalized';pos=g.Position;
                g.ItemTokenSize=[23 6];pos(1)=pos(1)-.052;pos(3)=pos(3)+.052;g.Position=pos;
            end
            if id=="FigS15" && inset=='a'
                assert(isequal(ax.XTick(:)',1:9))
                assert(isequal(str2double(string(ax.XTickLabel(:)))',[0 .25 .5 .75 1 1.5 2 2.5 3]))
            end
            if id=="FigS16"
                ln=findobj(ax,'type','line');rgb=vertcat(ln.Color);
                [~,idx]=min(sum((reshape(rgb,[],1,3)-reshape([teal;orange;[112 83 160]/255],1,3,3)).^2,3),[],1);
                assert(numel(unique(idx))==3)
                where='northwest';if any(inset=='hi'),where='northeast';elseif inset=='d',where='southwest';end
                g=legend(ax,ln(idx),{'0°','90°','180°'},'Location',where,'Orientation','vertical',...
                    'Box','off','FontName','Times New Roman','FontSize',8.1,'AutoUpdate','off');
                g.ItemTokenSize=[17 6];g.TextColor=ink;
            end
        end
        assert(isequal(sort(char(tags)),char(97:96+numel(axesList))))
        legs=findall(f,'Type','legend');
        for g=legs',g.TextColor=ink;g.FontName='Times New Roman';end
        if ~isempty(legs),uistack(legs,'top');end
        drawnow;
        print(f,fullfile(dest,id+".pdf"),'-dpdf','-painters')
        print(f,fullfile(dest,id+".emf"),'-dmeta','-painters')
        savefig(f,fullfile(dest,id+".fig"))
        fprintf('%s  %d panels  %d legends  %.2f x %.2f cm\n',id,numel(axesList),numel(legs),wh)
        clear safe
    end
end
end
