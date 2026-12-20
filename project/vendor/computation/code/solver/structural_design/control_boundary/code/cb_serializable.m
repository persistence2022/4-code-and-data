function out=cb_serializable(value)
if issparse(value)
 [i,j,v]=find(value);out=struct('SparseSize',size(value),'Row',i,'Column',j,'Value',v);
elseif istable(value)
 out=struct('TableVariables',{value.Properties.VariableNames},'Rows',cb_serializable(table2struct(value)));
elseif isstruct(value)
 out=value;fields=fieldnames(value);
 for k=1:numel(value)
  for j=1:numel(fields),out(k).(fields{j})=cb_serializable(value(k).(fields{j}));end
 end
elseif iscell(value)
 out=cellfun(@cb_serializable,value,UniformOutput=false);
else,out=value;
end
end
