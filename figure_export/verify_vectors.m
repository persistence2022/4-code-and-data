function verify_vectors(sourceRoot,outputRoot)
for section=["Main","Supplementary"]
 fs=dir(fullfile(sourceRoot,section,'*.fig'));
 for j=1:numel(fs)
    orig=openfig(fullfile(fs(j).folder,fs(j).name),'new','invisible');
    ss=onCleanup(@()close(orig));
    edit=openfig(fullfile(outputRoot,section,fs(j).name),'new','invisible');
    aa=onCleanup(@()close(edit));
    [x,id]=panels(orig); [y,jd]=panels(edit);
    assert(isequal(id,jd))
    count=0;
    for n=1:numel(x)
       assert(isequaln(x(n).XLim,y(n).XLim)&&isequaln(x(n).YLim,y(n).YLim))
       assert(isequaln(x(n).XTick,y(n).XTick)&&isequaln(x(n).YTick,y(n).YTick))
       count=count+compare(x(n),y(n));
    end
    fprintf('%s %s %d plotted objects checked\n',fs(j).name,id,count)
    clear ss aa
 end
end
end

function [h,tags]=panels(f)
h=findall(f,'type','axes'); tags='';
for ax=h'
    for t=findall(ax,'type','text')'
        if ischar(t.String)&&~isempty(regexp(t.String,'^\([a-i]\)$','once'))
            tags(end+1)=t.String(2);
        end
    end
end
assert(numel(tags)==numel(h));[tags,id]=sort(tags);h=h(id);
end

function count=compare(a,b)
x=a.Children;y=b.Children;
assert(numel(x)==numel(y));count=0;
if numel(x)>50 && all(strcmp(get(x,'type'),'patch')) && all(strcmp(get(y,'type'),'patch'))
    keys={'Vertices','Faces','FaceVertexCData'};
    assert(isequaln(get(x,keys),get(y,keys)));count=numel(x);return
end
for i=1:numel(x)
    assert(strcmp(x(i).Type,y(i).Type))
    if strcmp(x(i).Type,'hggroup')
        count=count+compare(x(i),y(i));
    elseif ~strcmp(x(i).Type,'text')
        for k={'XData','YData','ZData','CData','Data','BinEdges','BinCounts','Value','Vertices','Faces'}
            if isprop(x(i),k{1})
                if strcmp(k{1},'CData') && strcmp(x(i).Type,'bar') && isnumeric(x(i).FaceColor)
                    continue
                end
                assert(isequaln(x(i).(k{1}),y(i).(k{1})),['Changed ' k{1}])
            end
        end
        count=count+1;
    end
end
end
