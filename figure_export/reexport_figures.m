function reexport_figures(sourceDirectory, outputDirectory)
arguments
    sourceDirectory (1,1) string
    outputDirectory (1,1) string
end
if ~isfolder(outputDirectory),mkdir(outputDirectory);end
files=dir(fullfile(sourceDirectory,'*.fig'));
for k=1:numel(files)
    f=openfig(fullfile(files(k).folder,files(k).name),'invisible');
    guard=onCleanup(@()close(f));f.Renderer='painters';f.InvertHardcopy='off';
    f.Units='centimeters';p=f.Position;
    f.PaperUnits='centimeters';f.PaperSize=p(3:4);
    f.PaperPosition=[0 0 p(3:4)];f.PaperPositionMode='manual';
    uistack(findall(f,'Type','legend'),'top');drawnow;
    [~,name]=fileparts(files(k).name);
    print(f,fullfile(outputDirectory,name+".pdf"),'-dpdf','-painters');
    print(f,fullfile(outputDirectory,name+".emf"),'-dmeta','-painters');
    f.FileName='';savefig(f,fullfile(outputDirectory,name+".fig"));
    clear guard;
end
end
