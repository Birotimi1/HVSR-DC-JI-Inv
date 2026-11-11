load('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/DATA/sta_datapack.mat');
fid = fopen('/expanse/lustre/projects/syu127/brotimi/HVSR-Joint-Inversion/Codes/Mod5_HBI/real_data_inversion/batch_30k/station_list.txt','w');
for i = 1:length(sta)
    if isfield(sta(i).hvsr,'f') && ~isempty(sta(i).hvsr.f)
        fprintf(fid,'%s\n',sta(i).name);
    end
end
fclose(fid);
fprintf('Wrote %d stations\n', i);
exit
